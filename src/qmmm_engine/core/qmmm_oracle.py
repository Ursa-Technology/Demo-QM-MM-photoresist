"""Electrostatic-Embedding QM/MM Oracle using PySCF / GPU4PySCF with whole-cluster neutral
Gaussian-blurred MM charges and C-PCM optical dielectric screening.
"""

from __future__ import annotations

from dataclasses import dataclass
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
COULOMB_EV_A_PER_E2 = 14.39964547842567  # e^2 / (4*pi*eps0) in eV*A (== V*A/e)
HEAVY_ECP_ELEMENTS = {"Sn", "Hf", "Zr", "Ta", "Ru", "Mo", "In", "Sb"}


@dataclass
class QMMMPartition:
    """Spatial partition of an AmorphousFilm into a whole-cluster QM core and
    whole-cluster neutral damped MM bath.
    """

    qm_atoms: Atoms
    qm_indices: np.ndarray
    mm_coords_angstrom: np.ndarray
    mm_charges_e: np.ndarray
    mm_radii_angstrom: np.ndarray
    center_angstrom: np.ndarray
    cavity_potential_v: float = 0.0


@dataclass
class QMMMResult:
    qm_energy_hartree: float
    qmmm_energy_hartree: float
    env_shift_ev: float
    converged: bool
    homo_lumo_gap_ev: float | None = None
    qm_forces_ev_a: np.ndarray | None = None
    mulliken_charges: np.ndarray | None = None
    cavity_potential_v: float = 0.0


def _min_image(disp: np.ndarray, cell: np.ndarray | None) -> np.ndarray:
    if cell is None:
        return disp
    out = disp.copy()
    for ax in range(3):
        if cell[ax] > 0.0:
            out[..., ax] -= cell[ax] * np.round(out[..., ax] / cell[ax])
    return out


def compute_cavity_potential_v(
    center_angstrom: np.ndarray,
    mm_coords_angstrom: np.ndarray,
    mm_charges_e: np.ndarray,
    mm_radii_angstrom: np.ndarray | None = None,
) -> float:
    """Compute the static MM electrostatic potential (in Volts) at center_angstrom."""
    if len(mm_charges_e) == 0:
        return 0.0
    r = np.linalg.norm(mm_coords_angstrom - np.asarray(center_angstrom, dtype=float), axis=1)
    valid = r > 1e-6
    if not np.any(valid):
        return 0.0
    r_v = r[valid]
    q_v = mm_charges_e[valid]
    if mm_radii_angstrom is not None and len(mm_radii_angstrom) == len(mm_charges_e):
        sig = np.maximum(mm_radii_angstrom[valid], 1e-3)
        factor = erf(r_v / sig) / r_v
    else:
        factor = 1.0 / r_v
    return float(COULOMB_EV_A_PER_E2 * np.sum(q_v * factor))


def _group_ambient_molecules(cluster_ids: np.ndarray, roles: list[str]) -> list[np.ndarray]:
    """Group interstitial ambient H2O / CO2 atoms (cluster_id == -1) into whole molecules."""
    amb_idx = np.where(cluster_ids < 0)[0]
    mols: list[np.ndarray] = []
    ptr = 0
    while ptr < len(amb_idx):
        i0 = amb_idx[ptr]
        r0 = roles[i0] if i0 < len(roles) else ""
        if (
            r0 in ("h2o", "co2")
            and ptr + 2 < len(amb_idx)
            and roles[amb_idx[ptr + 1]] == r0
            and roles[amb_idx[ptr + 2]] == r0
        ):
            mols.append(amb_idx[ptr : ptr + 3])
            ptr += 3
        else:
            mols.append(amb_idx[ptr : ptr + 1])
            ptr += 1
    return mols


def partition_qmmm_region(
    film: AmorphousFilm,
    center_angstrom: np.ndarray,
    qm_radius_angstrom: float = 7.5,
    mm_cutoff_angstrom: float = 18.0,
    mm_charge_blur_angstrom: float = 0.85,
    target_cluster_id: int | None = None,
) -> QMMMPartition:
    """Extract whole clusters/molecules inside the QM zone and include surrounding MM
    clusters WHOLE (wrapped consistently per cluster center, never sliced at the spherical
    cutoff) with exact per-cluster neutrality (sum q = 0 per cage and per H2O/CO2).

    Eliminates cut-boundary surface-dipole artifacts (+6 V spurious cavity shifts).
    """
    pos = film.atoms.get_positions().copy()
    cell = film.atoms.cell.lengths() if np.any(film.atoms.pbc) else None
    center = np.asarray(center_angstrom, dtype=float)
    syms = film.atoms.get_chemical_symbols()
    all_charges = estimate_mm_charges(film.atoms, film.roles)
    cids = film.cluster_ids

    n_cages = len(film.cage_centers_angstrom)
    cage_disps = (
        _min_image(film.cage_centers_angstrom - center, cell)
        if n_cages > 0
        else np.empty((0, 3), dtype=float)
    )
    cage_dists = np.linalg.norm(cage_disps, axis=1) if n_cages > 0 else np.empty(0, dtype=float)

    # 1. Select whole QM clusters
    if target_cluster_id is not None:
        qm_cids = {int(target_cluster_id)}
    else:
        atom_disp = _min_image(pos - center, cell)
        atom_dists = np.linalg.norm(atom_disp, axis=1)
        near_mask = atom_dists <= qm_radius_angstrom
        qm_cids = {int(c) for c in cids[near_mask] if c >= 0}
        if not qm_cids and n_cages > 0:
            qm_cids = {int(np.argmin(cage_dists))}

    qm_indices_list: list[int] = []
    qm_pos_list: list[np.ndarray] = []

    # Wrap each QM cluster consistently relative to its own cage center
    for cid in sorted(qm_cids):
        idx = np.where(cids == cid)[0]
        if len(idx) == 0:
            continue
        if 0 <= cid < n_cages:
            c_ref = film.cage_centers_angstrom[cid]
            c_wrapped = center + cage_disps[cid]
            rel = _min_image(pos[idx] - c_ref, cell)
            w_pos = c_wrapped + rel
        else:
            w_pos = center + _min_image(pos[idx] - center, cell)
        qm_indices_list.extend(idx.tolist())
        qm_pos_list.append(w_pos)

    # Whole interstitial ambient molecules (H2O/CO2): assign to QM (if very close and no target_cluster_id)
    # or to MM (whole & individually neutral if within mm_cutoff_angstrom)
    amb_mols = _group_ambient_molecules(cids, film.roles)
    mm_pos_list: list[np.ndarray] = []
    mm_q_list: list[np.ndarray] = []

    for mol_idx in amb_mols:
        anchor = pos[mol_idx[0]]
        a_disp = _min_image(anchor - center, cell)
        a_dist = float(np.linalg.norm(a_disp))
        rel = _min_image(pos[mol_idx] - anchor, cell)
        w_pos = (center + a_disp) + rel
        if target_cluster_id is None and a_dist <= min(qm_radius_angstrom, 4.5):
            qm_indices_list.extend(mol_idx.tolist())
            qm_pos_list.append(w_pos)
        elif a_dist > 4.5 and a_dist <= mm_cutoff_angstrom:
            q_mol = all_charges[mol_idx].copy()
            if len(q_mol) > 0:
                q_mol -= q_mol.mean()
            mm_pos_list.append(w_pos)
            mm_q_list.append(q_mol)

    # 2. Include surrounding non-QM cages WHOLE when cage center <= mm_cutoff_angstrom
    mm_cage_ids = [
        cid for cid in range(n_cages)
        if cid not in qm_cids and float(cage_dists[cid]) <= mm_cutoff_angstrom
    ]
    # Fallback for small test boxes where cutoff < nearest cage spacing: include nearest whole neighbor cage
    if not mm_cage_ids and not mm_pos_list and n_cages > len(qm_cids):
        other_cids = [cid for cid in range(n_cages) if cid not in qm_cids]
        nearest_cid = min(other_cids, key=lambda c: float(cage_dists[c]))
        mm_cage_ids = [nearest_cid]

    for cid in mm_cage_ids:
        idx = np.where(cids == cid)[0]
        if len(idx) == 0:
            continue
        c_ref = film.cage_centers_angstrom[cid]
        c_wrapped = center + cage_disps[cid]
        rel = _min_image(pos[idx] - c_ref, cell)
        w_pos = c_wrapped + rel
        q_cage = all_charges[idx].copy()
        if len(q_cage) > 0:
            q_cage -= q_cage.mean()
        mm_pos_list.append(w_pos)
        mm_q_list.append(q_cage)

    qm_indices = np.array(qm_indices_list, dtype=int)
    qm_positions = np.vstack(qm_pos_list) if qm_pos_list else np.empty((0, 3), dtype=float)
    qm_atoms = Atoms(
        symbols=[syms[i] for i in qm_indices],
        positions=qm_positions,
    )

    if mm_pos_list:
        mm_coords = np.vstack(mm_pos_list)
        mm_charges = np.concatenate(mm_q_list)
    else:
        mm_coords = np.empty((0, 3), dtype=float)
        mm_charges = np.empty(0, dtype=float)

    mm_radii = np.full(len(mm_charges), mm_charge_blur_angstrom, dtype=float)
    v_cav = compute_cavity_potential_v(center, mm_coords, mm_charges, mm_radii)

    return QMMMPartition(
        qm_atoms=qm_atoms,
        qm_indices=qm_indices,
        mm_coords_angstrom=mm_coords,
        mm_charges_e=mm_charges,
        mm_radii_angstrom=mm_radii,
        center_angstrom=center,
        cavity_potential_v=round(v_cav, 4),
    )


class QMMMOracle:
    """Runs vacuum QM and polarizable C-PCM + Gaussian-blurred whole-cluster Electrostatic QM/MM
    via PySCF or GPU4PySCF.
    """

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

    def _resolve_dielectric_eps(self, dielectric_eps: float | None) -> float | None:
        if dielectric_eps is not None:
            return float(dielectric_eps) if float(dielectric_eps) > 1.0 else None
        if self.cfg.enable_pcm_screening and float(self.cfg.dielectric_eps) > 1.0:
            return float(self.cfg.dielectric_eps)
        return None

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
        mf.chkfile = None
        if mol.natm >= 40:
            mf.conv_tol = 1e-6
            mf.level_shift = 0.25 if is_open else 0.10
            if is_open:
                mf.damp = 0.25
        else:
            mf.conv_tol = 1e-7
        return mf

    def _attach_pcm(self, mf, eps: float):
        """Attach C-PCM optical dielectric reaction field to mf."""
        mf_pcm = mf.PCM()
        mf_pcm.with_solvent.method = "C-PCM"
        mf_pcm.with_solvent.eps = float(eps)
        if mf_pcm.mol.natm >= 40:
            mf_pcm.with_solvent.lebedev_order = 17
        return mf_pcm

    def _attach_mm_charges(
        self,
        mf,
        partition: QMMMPartition,
        dielectric_eps: float | None = None,
    ):
        eff_eps = self._resolve_dielectric_eps(dielectric_eps)
        mm_charges = partition.mm_charges_e
        if eff_eps is not None:
            # Attach C-PCM electronic polarization reaction field BEFORE MM charges,
            # and apply Electronic Continuum Correction (ECC: 1/eps_opt) to bare MM charges
            # to avoid double-counting electronic screening.
            mf = self._attach_pcm(mf, eff_eps)
            mm_charges = mm_charges / float(eff_eps)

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
            return mf_emb

        mf_emb = pyscf_qmmm.mm_charge(
            mf,
            partition.mm_coords_angstrom,
            mm_charges,
            radii=partition.mm_radii_angstrom,
            unit="Angstrom",
        )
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
        """Run only the MM + C-PCM embedded QM/MM SCF (ideal for multi-pocket averaging)."""
        mol = self._build_mol(partition.qm_atoms, charge=charge, spin=spin, basis_override=basis_override)
        mf = self._make_mf(mol, method_override=method_override, use_density_fit=use_density_fit)
        if len(partition.mm_coords_angstrom) > 0:
            mf = self._attach_mm_charges(mf, partition, dielectric_eps=dielectric_eps)
        else:
            eff_eps = self._resolve_dielectric_eps(dielectric_eps)
            if eff_eps is not None:
                mf = self._attach_pcm(mf, eff_eps)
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
        """Compute vacuum QM energy, polarizable MM-embedded QM/MM energy, and optional forces."""
        mol = self._build_mol(partition.qm_atoms, charge=charge, spin=spin, basis_override=basis_override)

        # 1. Vacuum reference
        mf_vac = self._make_mf(mol, method_override=method_override, use_density_fit=use_density_fit)
        e_vac, mf_vac = self._run_scf(mf_vac)

        # 2. C-PCM + Gaussian-blurred Whole-Cluster Electrostatic QM/MM
        eff_eps = self._resolve_dielectric_eps(dielectric_eps)
        if len(partition.mm_coords_angstrom) > 0 or eff_eps is not None:
            dm_init = None
            try:
                dm_init = mf_vac.make_rdm1()
            except Exception:
                dm_init = None
            mf_emb = self._make_mf(mol, method_override=method_override, use_density_fit=use_density_fit)
            if len(partition.mm_coords_angstrom) > 0:
                mf_emb = self._attach_mm_charges(mf_emb, partition, dielectric_eps=dielectric_eps)
            elif eff_eps is not None:
                mf_emb = self._attach_pcm(mf_emb, eff_eps)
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
            cavity_potential_v=partition.cavity_potential_v,
        )

    def compute_vertical_ip_ea(
        self,
        partition: QMMMPartition,
        basis_override: str | None = None,
        method_override: str | None = None,
        use_density_fit: bool = False,
        dielectric_eps: float | None = None,
    ) -> dict[str, float]:
        """Compute Vertical Ionization Potential (IP) and Electron Affinity (EA) in vacuum vs. film."""
        res_0 = self.evaluate_embedded(
            partition, charge=0, spin=0, basis_override=basis_override,
            method_override=method_override, use_density_fit=use_density_fit, dielectric_eps=dielectric_eps,
        )
        res_p = self.evaluate_embedded(
            partition, charge=+1, spin=1, basis_override=basis_override,
            method_override=method_override, use_density_fit=use_density_fit, dielectric_eps=dielectric_eps,
        )
        res_m = self.evaluate_embedded(
            partition, charge=-1, spin=1, basis_override=basis_override,
            method_override=method_override, use_density_fit=use_density_fit, dielectric_eps=dielectric_eps,
        )

        vip_vac = (res_p.qm_energy_hartree - res_0.qm_energy_hartree) * HARTREE_TO_EV
        vip_qmmm = (res_p.qmmm_energy_hartree - res_0.qmmm_energy_hartree) * HARTREE_TO_EV
        vea_vac = (res_0.qm_energy_hartree - res_m.qm_energy_hartree) * HARTREE_TO_EV
        vea_qmmm = (res_0.qmmm_energy_hartree - res_m.qmmm_energy_hartree) * HARTREE_TO_EV
        return {
            "vip_vacuum_ev": vip_vac,
            "vip_qmmm_ev": vip_qmmm,
            "vea_vacuum_ev": vea_vac,
            "vea_qmmm_ev": vea_qmmm,
            "gap_vacuum_ev": vip_vac - vea_vac,
            "gap_qmmm_ev": vip_qmmm - vea_qmmm,
            "cavity_potential_v": partition.cavity_potential_v,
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
        dielectric_eps: float | None = None,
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
                cavity_potential_v=partition.cavity_potential_v,
            )
            res = self.evaluate_embedded(
                step_part,
                charge=charge,
                spin=spin,
                basis_override=basis_override,
                method_override=method_override,
                dielectric_eps=dielectric_eps,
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
