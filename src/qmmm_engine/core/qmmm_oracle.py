"""Electrostatic-Embedding QM/MM Oracle using PySCF / GPU4PySCF with Gaussian-blurred MM charges."""

from __future__ import annotations

from dataclasses import dataclass
import gc
import os
import numpy as np
from scipy.special import erf
from ase import Atoms
from pyscf import dft, gto, qmmm as pyscf_qmmm, scf

from ..config import QMOracleConfig
from .film_builder import AmorphousFilm
from .potentials import estimate_mm_charges


HARTREE_TO_EV = 27.211386245988
BOHR_TO_ANGSTROM = 0.529177210903
HARTREE_PER_BOHR_TO_EV_PER_A = HARTREE_TO_EV / BOHR_TO_ANGSTROM
HEAVY_ECP_ELEMENTS = {"Sn", "Hf", "Zr", "Ta", "Ru", "Mo", "In", "Sb"}


@dataclass
class QMMMPartition:
    """Spatial partition of an AmorphousFilm into a QM reactive core and damped MM bath."""

    qm_atoms: Atoms
    qm_indices: np.ndarray
    mm_coords_angstrom: np.ndarray
    mm_charges_e: np.ndarray
    mm_radii_angstrom: np.ndarray
    center_angstrom: np.ndarray


@dataclass
class QMMMResult:
    qm_energy_hartree: float
    qmmm_energy_hartree: float
    env_shift_ev: float
    converged: bool
    homo_lumo_gap_ev: float | None = None
    qm_forces_ev_a: np.ndarray | None = None
    mulliken_charges: np.ndarray | None = None


def partition_qmmm_region(
    film: AmorphousFilm,
    center_angstrom: np.ndarray,
    qm_radius_angstrom: float = 7.5,
    mm_cutoff_angstrom: float = 18.0,
    mm_charge_blur_angstrom: float = 0.85,
    target_cluster_id: int | None = None,
) -> QMMMPartition:
    """Extract whole clusters/molecules inside the QM zone (preventing broken covalent bonds)
    and wrap surrounding MM atoms via minimum-image convention around center_angstrom.
    """
    pos = film.atoms.get_positions().copy()
    cell = film.atoms.cell.lengths() if np.any(film.atoms.pbc) else None
    center = np.asarray(center_angstrom, dtype=float)

    # Minimum-image displacement relative to center
    disp = pos - center
    if cell is not None:
        for ax in range(3):
            disp[:, ax] -= cell[ax] * np.round(disp[:, ax] / cell[ax])
    shifted_pos = center + disp
    dists = np.linalg.norm(disp, axis=1)

    # Whole-cluster inclusion rule to avoid slicing covalent Sn-O or C-C bonds
    if target_cluster_id is not None:
        qm_cids = {int(target_cluster_id)}
    else:
        near_mask = dists <= qm_radius_angstrom
        qm_cids = {int(c) for c in film.cluster_ids[near_mask] if c >= 0}
        if not qm_cids and len(film.cage_centers_angstrom) > 0:
            cage_disp = film.cage_centers_angstrom - center
            if cell is not None:
                for ax in range(3):
                    cage_disp[:, ax] -= cell[ax] * np.round(cage_disp[:, ax] / cell[ax])
            qm_cids = {int(np.argmin(np.linalg.norm(cage_disp, axis=1)))}

    qm_mask = np.isin(film.cluster_ids, list(qm_cids))
    # Also include tiny ambient H2O/CO2 molecules strictly within qm_radius_angstrom
    ambient_near = (film.cluster_ids == -1) & (dists <= min(qm_radius_angstrom, 4.5))
    qm_mask = qm_mask | ambient_near

    mm_mask = (~qm_mask) & (dists <= mm_cutoff_angstrom)

    qm_indices = np.where(qm_mask)[0]
    mm_indices = np.where(mm_mask)[0]

    syms = film.atoms.get_chemical_symbols()
    qm_atoms = Atoms(
        symbols=[syms[i] for i in qm_indices],
        positions=shifted_pos[qm_indices],
    )

    all_charges = estimate_mm_charges(film.atoms, film.roles)
    mm_charges = all_charges[mm_indices].copy()
    if len(mm_charges) > 0:
        # Neutralize finite MM shell so net external charge does not bias IP/EA
        mm_charges -= mm_charges.mean()

    mm_radii = np.full(len(mm_indices), mm_charge_blur_angstrom, dtype=float)

    return QMMMPartition(
        qm_atoms=qm_atoms,
        qm_indices=qm_indices,
        mm_coords_angstrom=shifted_pos[mm_indices],
        mm_charges_e=mm_charges,
        mm_radii_angstrom=mm_radii,
        center_angstrom=center,
    )


class QMMMOracle:
    """Runs vacuum QM and Gaussian-blurred Electrostatic QM/MM via PySCF or GPU4PySCF."""

    def __init__(self, cfg: QMOracleConfig) -> None:
        self.cfg = cfg
        self._use_gpu = False
        if cfg.backend in ("gpu4pyscf", "auto"):
            try:
                import cupy
                import gpu4pyscf  # noqa: F401
                if cupy.cuda.runtime.getDeviceCount() > 0:
                    self._use_gpu = True
                elif cfg.backend == "gpu4pyscf":
                    raise RuntimeError("No CUDA-capable GPU detected (getDeviceCount() == 0).")
            except Exception as exc:
                if cfg.backend == "gpu4pyscf":
                    raise RuntimeError(
                        f"Explicit backend='gpu4pyscf' requested, but GPU initialization failed: {exc}"
                    ) from exc
                self._use_gpu = False

    @property
    def active_backend(self) -> str:
        return "gpu4pyscf" if self._use_gpu else "pyscf"

    def _build_mol(self, atoms: Atoms, charge: int = 0, spin: int = 0, basis_override: str | None = None) -> gto.Mole:
        basis_name = basis_override or self.cfg.basis
        syms = atoms.get_chemical_symbols()
        pos = atoms.get_positions()
        atom_spec = [(syms[i], tuple(float(v) for v in pos[i])) for i in range(len(syms))]

        ecp_dict = {}
        if "def2" in basis_name.lower():
            for s in set(syms):
                if s in HEAVY_ECP_ELEMENTS:
                    ecp_dict[s] = basis_name

        mol = gto.Mole()
        mol.atom = atom_spec
        mol.charge = int(charge)
        mol.spin = int(spin)
        mol.basis = basis_name
        if ecp_dict:
            mol.ecp = ecp_dict
        mol.max_memory = int(os.environ.get("PYSCF_MAX_MEMORY", "16000"))
        mol.verbose = 0
        mol.build()
        return mol

    def _make_mf(
        self,
        mol: gto.Mole,
        method_override: str | None = None,
        use_density_fit: bool = False,
    ):
        method = (method_override or self.cfg.method).upper()
        is_open = mol.spin != 0
        if method in ("HF", "RHF", "UHF"):
            mf = scf.UHF(mol) if is_open else scf.RHF(mol)
        else:
            mf = dft.UKS(mol) if is_open else dft.RKS(mol)
            if "PBE0" in method:
                mf.xc = "PBE0"
            elif "WB97X" in method:
                mf.xc = "wB97X-D"
            elif "PBE" in method:
                mf.xc = "PBE"
            else:
                mf.xc = "PBE0"

        if use_density_fit and not self._use_gpu:
            mf = mf.density_fit()

        if self._use_gpu:
            mf = mf.to_gpu()
            if use_density_fit:
                mf = mf.density_fit()

        mf.max_cycle = self.cfg.max_scf_cycles
        if mol.natm >= 40:
            mf.conv_tol = 1e-6
            mf.level_shift = 0.25 if is_open else 0.10
            if is_open:
                mf.damp = 0.25
        else:
            mf.conv_tol = 1e-7
        return mf

    def _attach_mm_charges(
        self,
        mf,
        partition: QMMMPartition,
        dielectric_eps: float | None = None,
    ):
        mm_charges = partition.mm_charges_e
        if dielectric_eps is not None and dielectric_eps > 1.0:
            # Electronic Continuum Correction (ECC): screen bare MM point charges by 1/eps_inf
            # while PCM provides the self-consistent electronic polarization response.
            mm_charges = mm_charges / float(dielectric_eps)

        if self._use_gpu:
            from gpu4pyscf.qmmm import itrf as gpu_qmmm
            mf_emb = gpu_qmmm.mm_charge(
                mf,
                partition.mm_coords_angstrom,
                mm_charges,
                radii=partition.mm_radii_angstrom,
                unit="Angstrom",
            )
            if mf_emb.mm_mol.charge_model == "gaussian":
                def _gaussian_energy_nuc() -> float:
                    mol = mf_emb.mol
                    mm_mol = mf_emb.mm_mol
                    nuc = float(mol.energy_nuc())
                    coords = mm_mol.atom_coords()
                    charges = mm_mol.atom_charges()
                    expnts = np.sqrt(mm_mol.get_zetas())
                    for j in range(mol.natm):
                        q2 = float(mol.atom_charge(j))
                        if q2 == 0.0:
                            continue
                        r = np.linalg.norm(mol.atom_coord(j) - coords, axis=1)
                        nuc += q2 * float((charges * erf(expnts * r) / r).sum())
                    return nuc

                mf_emb.energy_nuc = _gaussian_energy_nuc
            if dielectric_eps is not None and dielectric_eps > 1.0:
                mf_emb = mf_emb.PCM()
                mf_emb.with_solvent.method = "C-PCM"
                mf_emb.with_solvent.eps = float(dielectric_eps)
            return mf_emb

        mf_emb = pyscf_qmmm.mm_charge(
            mf,
            partition.mm_coords_angstrom,
            mm_charges,
            radii=partition.mm_radii_angstrom,
            unit="Angstrom",
        )
        if dielectric_eps is not None and dielectric_eps > 1.0:
            mf_emb = mf_emb.PCM()
            mf_emb.with_solvent.method = "C-PCM"
            mf_emb.with_solvent.eps = float(dielectric_eps)
        return mf_emb

    def _run_scf(self, mf, dm0=None) -> tuple[float, object]:
        if dm0 is not None:
            try:
                e = float(mf.kernel(dm0=dm0))
            except Exception:
                e = float(mf.kernel())
        else:
            e = float(mf.kernel())
        if not mf.converged:
            if self._use_gpu and mf.mol.natm >= 40:
                # Avoid 2+ hour 2nd-order GPU Newton stalls on 200-atom cages; use damped level-shifted DIIS
                mf.level_shift = 0.50
                mf.damp = 0.40
                mf.max_cycle = max(int(mf.max_cycle), 160)
                try:
                    e = float(mf.kernel(dm0=mf.make_rdm1()))
                except Exception:
                    e = float(mf.kernel())
            else:
                mf = mf.newton()
                e = float(mf.kernel())
        return e, mf

    def evaluate_single_point(
        self,
        atoms: Atoms,
        charge: int = 0,
        spin: int = 0,
        basis_override: str | None = None,
        method_override: str | None = None,
        use_density_fit: bool = False,
        dm0=None,
    ) -> tuple[float, bool, object]:
        """Run a vacuum single-point SCF calculation, returning (energy_ha, converged, mf)."""
        mol = self._build_mol(atoms, charge=charge, spin=spin, basis_override=basis_override)
        mf = self._make_mf(mol, method_override=method_override, use_density_fit=use_density_fit)
        e_vac, mf = self._run_scf(mf, dm0=dm0)
        return e_vac, bool(mf.converged), mf

    def evaluate_embedded_only(
        self,
        partition: QMMMPartition,
        charge: int = 0,
        spin: int = 0,
        basis_override: str | None = None,
        method_override: str | None = None,
        use_density_fit: bool = False,
        dielectric_eps: float | None = None,
        dm0=None,
    ) -> tuple[float, bool, object]:
        """Run only the MM-embedded QM/MM SCF (ideal for multi-pocket averaging with cached vacuum)."""
        mol = self._build_mol(partition.qm_atoms, charge=charge, spin=spin, basis_override=basis_override)
        mf = self._make_mf(mol, method_override=method_override, use_density_fit=use_density_fit)
        if len(partition.mm_coords_angstrom) > 0:
            mf = self._attach_mm_charges(mf, partition, dielectric_eps=dielectric_eps)
        e_qmmm, mf = self._run_scf(mf, dm0=dm0)
        return e_qmmm, bool(mf.converged), mf

    def evaluate_embedded(
        self,
        partition: QMMMPartition,
        charge: int = 0,
        spin: int = 0,
        basis_override: str | None = None,
        method_override: str | None = None,
        compute_forces: bool = False,
        use_density_fit: bool = False,
        dielectric_eps: float | None = None,
    ) -> QMMMResult:
        """Compute vacuum QM energy, MM-embedded QM/MM energy, and optional analytical forces."""
        mol = self._build_mol(partition.qm_atoms, charge=charge, spin=spin, basis_override=basis_override)

        # 1. Vacuum reference
        mf_vac = self._make_mf(mol, method_override=method_override, use_density_fit=use_density_fit)
        e_vac, mf_vac = self._run_scf(mf_vac)

        # 2. Gaussian-blurred Electrostatic QM/MM (with optional C-PCM electronic dielectric screening)
        if len(partition.mm_coords_angstrom) > 0:
            dm_init = None
            try:
                dm_init = mf_vac.make_rdm1()
            except Exception:
                dm_init = None
            mf_emb = self._make_mf(mol, method_override=method_override, use_density_fit=use_density_fit)
            mf_emb = self._attach_mm_charges(mf_emb, partition, dielectric_eps=dielectric_eps)
            e_qmmm, mf_emb = self._run_scf(mf_emb, dm0=dm_init)
            converged = bool(mf_vac.converged and mf_emb.converged)
            active_mf = mf_emb
        else:
            e_qmmm = e_vac
            converged = bool(mf_vac.converged)
            active_mf = mf_vac

        forces_ev_a = None
        if compute_forces:
            grad_ha_bohr = active_mf.nuc_grad_method().kernel()
            forces_ev_a = -np.asarray(grad_ha_bohr, dtype=float) * HARTREE_PER_BOHR_TO_EV_PER_A

        gap_ev = None
        try:
            mo_energy = active_mf.mo_energy
            mo_occ = active_mf.mo_occ
            e_arr = mo_energy[0] if isinstance(mo_energy, (tuple, list)) or np.ndim(mo_energy) == 2 else mo_energy
            occ_arr = mo_occ[0] if isinstance(mo_occ, (tuple, list)) or np.ndim(mo_occ) == 2 else mo_occ
            occ_idx = np.where(np.asarray(occ_arr) > 0.5)[0]
            virt_idx = np.where(np.asarray(occ_arr) <= 0.5)[0]
            if len(occ_idx) > 0 and len(virt_idx) > 0:
                gap_ev = float((e_arr[virt_idx[0]] - e_arr[occ_idx[-1]]) * HARTREE_TO_EV)
        except Exception:
            gap_ev = None

        return QMMMResult(
            qm_energy_hartree=e_vac,
            qmmm_energy_hartree=e_qmmm,
            env_shift_ev=(e_qmmm - e_vac) * HARTREE_TO_EV,
            converged=converged,
            homo_lumo_gap_ev=gap_ev,
            qm_forces_ev_a=forces_ev_a,
        )

    def compute_vertical_ip_ea(
        self,
        partition: QMMMPartition,
        basis_override: str | None = None,
        method_override: str | None = None,
    ) -> dict[str, float]:
        """Compute Vertical Ionization Potential (IP) and Electron Affinity (EA) in vacuum vs. film."""
        res_0 = self.evaluate_embedded(partition, charge=0, spin=0, basis_override=basis_override, method_override=method_override)
        res_p = self.evaluate_embedded(partition, charge=+1, spin=1, basis_override=basis_override, method_override=method_override)
        res_m = self.evaluate_embedded(partition, charge=-1, spin=1, basis_override=basis_override, method_override=method_override)

        return {
            "vip_vacuum_ev": (res_p.qm_energy_hartree - res_0.qm_energy_hartree) * HARTREE_TO_EV,
            "vip_qmmm_ev": (res_p.qmmm_energy_hartree - res_0.qmmm_energy_hartree) * HARTREE_TO_EV,
            "vea_vacuum_ev": (res_0.qm_energy_hartree - res_m.qm_energy_hartree) * HARTREE_TO_EV,
            "vea_qmmm_ev": (res_0.qmmm_energy_hartree - res_m.qmmm_energy_hartree) * HARTREE_TO_EV,
        }

    def scan_bond_cleavage(
        self,
        partition: QMMMPartition,
        anchor_idx: int,
        leaving_group_indices: list[int],
        charge: int = 0,
        spin: int = 0,
        stretch_distances_angstrom: tuple[float, ...] = (0.0, 0.4, 0.9, 1.5, 2.2),
        basis_override: str | None = None,
        method_override: str | None = None,
    ) -> dict[str, object]:
        """Rigidly translate a leaving ligand group along the anchor->leaving bond vector
        to compute vacuum vs. condensed-phase QM/MM bond-cleavage activation profile.
        """
        base_atoms = partition.qm_atoms.copy()
        pos0 = base_atoms.get_positions()
        bond_vec = pos0[leaving_group_indices[0]] - pos0[anchor_idx]
        bond_len0 = float(np.linalg.norm(bond_vec))
        unit_vec = bond_vec / max(bond_len0, 1e-8)

        vac_energies: list[float] = []
        qmmm_energies: list[float] = []
        bond_lengths: list[float] = []

        for delta in stretch_distances_angstrom:
            shifted = base_atoms.copy()
            s_pos = shifted.get_positions()
            for idx in leaving_group_indices:
                s_pos[idx] += delta * unit_vec
            shifted.set_positions(s_pos)

            step_part = QMMMPartition(
                qm_atoms=shifted,
                qm_indices=partition.qm_indices,
                mm_coords_angstrom=partition.mm_coords_angstrom,
                mm_charges_e=partition.mm_charges_e,
                mm_radii_angstrom=partition.mm_radii_angstrom,
                center_angstrom=partition.center_angstrom,
            )
            res = self.evaluate_embedded(
                step_part,
                charge=charge,
                spin=spin,
                basis_override=basis_override,
                method_override=method_override,
            )
            vac_energies.append(res.qm_energy_hartree)
            qmmm_energies.append(res.qmmm_energy_hartree)
            bond_lengths.append(round(bond_len0 + delta, 3))

        vac_rel_ev = [(e - vac_energies[0]) * HARTREE_TO_EV for e in vac_energies]
        qmmm_rel_ev = [(e - qmmm_energies[0]) * HARTREE_TO_EV for e in qmmm_energies]

        return {
            "bond_lengths_a": bond_lengths,
            "vacuum_rel_ev": [round(v, 4) for v in vac_rel_ev],
            "qmmm_rel_ev": [round(v, 4) for v in qmmm_rel_ev],
            "barrier_vacuum_ev": round(max(vac_rel_ev), 4),
            "barrier_qmmm_ev": round(max(qmmm_rel_ev), 4),
            "environment_barrier_shift_ev": round(max(qmmm_rel_ev) - max(vac_rel_ev), 4),
            "dissociation_delta_e_vac_ev": round(vac_rel_ev[-1], 4),
            "dissociation_delta_e_qmmm_ev": round(qmmm_rel_ev[-1], 4),
            "environment_delta_e_shift_ev": round(qmmm_rel_ev[-1] - vac_rel_ev[-1], 4),
        }
