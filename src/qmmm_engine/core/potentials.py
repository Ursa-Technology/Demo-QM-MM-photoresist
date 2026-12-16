"""MM / MLIP potential backends and first-principles / role-calibrated partial-charge estimators."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Protocol
import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes


# Fallback Pauling/DFT-aligned partial charge priors (used only when DFT cache is absent;
# balanced so [(BuSn)12O14(OH)6](OH)2 is ~neutral before per-cluster zeroing with neutral butyl arms)
_PARTIAL_CHARGE_BY_ROLE = {
    "core_sn": +1.30,
    "core_o": -0.75,
    "ligand_c": -0.11,
    "ligand_h": +0.051,
    "counterion_O": -0.95,
    "counterion_H": +0.35,
    "h2o_O": -0.82,
    "h2o_H": +0.41,
    "co2_C": +0.70,
    "co2_O": -0.35,
}

DEFAULT_DFT_CHARGE_CACHE = Path("artifacts/dft_mm_charges_cache.json")


def compute_dft_partial_charges(
    atoms: Atoms,
    roles: list[str] | None = None,
    method: str = "PBE0",
    basis: str = "def2-svp",
    species_key: str | None = None,
    cache_path: Path | str | None = DEFAULT_DFT_CHARGE_CACHE,
    use_density_fit: bool = True,
) -> np.ndarray:
    """Compute first-principles PBE0/def2-svp Meta-Lowdin / Mulliken partial atomic charges
    on a neutral molecule or relaxed BuSn12 cage, optionally caching role-averaged and
    per-atom charges to JSON for use in estimate_mm_charges().
    """
    from pyscf import dft, gto
    from pyscf.lo import orth

    heavy_ecp = {"Sn", "Hf", "Zr", "Ta", "Ru", "Mo", "In", "Sb"}
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    atom_spec = [(syms[i], tuple(float(v) for v in pos[i])) for i in range(len(syms))]

    mol = gto.Mole()
    mol.atom = atom_spec
    mol.charge = 0
    mol.spin = 0
    mol.basis = basis
    if "def2" in basis.lower():
        ecp = {s: basis for s in set(syms) if s in heavy_ecp}
        if ecp:
            mol.ecp = ecp
    mol.max_memory = int(os.environ.get("PYSCF_MAX_MEMORY", "32000"))
    mol.verbose = 0
    mol.build()

    mf = dft.RKS(mol, xc=method)
    if use_density_fit:
        mf = mf.density_fit()
    mf.chkfile = None
    mf.max_cycle = 120
    if mol.natm >= 40:
        mf.conv_tol = 1e-6
        mf.level_shift = 0.10
    mf.kernel()

    dm = mf.make_rdm1()
    # Meta-Lowdin population analysis (basis-set stable & well-defined with ECPs); fallback to Mulliken
    try:
        s1e = mf.get_ovlp()
        c_orth = orth.orth_ao(mol, "meta_lowdin", s=s1e)
        c_inv = np.linalg.inv(c_orth)
        dm_orth = c_inv @ dm @ c_inv.T
        pop = np.zeros(mol.natm, dtype=float)
        ao_slices = mol.aoslice_by_atom()
        for ia in range(mol.natm):
            p0, p1 = ao_slices[ia, 2], ao_slices[ia, 3]
            pop[ia] = float(np.trace(dm_orth[p0:p1, p0:p1]))
        charges = np.asarray(mol.atom_charges(), dtype=float) - pop
        scheme = "meta_lowdin"
    except Exception:
        _, charges = mf.mulliken_pop(verbose=0)
        charges = np.asarray(charges, dtype=float)
        scheme = "mulliken"

    # Enforce exact cluster neutrality
    if len(charges) > 0:
        charges = charges - charges.mean()

    if cache_path is not None:
        cp = Path(cache_path)
        cache_data: dict[str, object] = {}
        if cp.exists():
            try:
                cache_data = json.loads(cp.read_text(encoding="utf-8"))
            except Exception:
                cache_data = {}
        role_means = dict(cache_data.get("role_charges", {}))
        if roles is not None and len(roles) == len(charges):
            buckets: dict[str, list[float]] = {}
            for sym, role, q in zip(syms, roles, charges):
                key = f"{role}_{sym}" if role else sym
                if key:
                    buckets.setdefault(key, []).append(float(q))
            for k, vals in buckets.items():
                role_means[k] = round(float(np.mean(vals)), 5)
        cache_data["method"] = f"{method}/{basis}"
        cache_data["scheme"] = scheme
        cache_data["role_charges"] = role_means
        if species_key:
            species_map = dict(cache_data.get("species_charges", {}))
            species_map[species_key] = [round(float(q), 5) for q in charges]
            cache_data["species_charges"] = species_map
        cp.parent.mkdir(parents=True, exist_ok=True)
        cp.write_text(json.dumps(cache_data, indent=2), encoding="utf-8")

    return charges


def load_cached_dft_charges(cache_path: Path | str | None = DEFAULT_DFT_CHARGE_CACHE) -> dict[str, object] | None:
    """Load cached first-principles DFT partial charges if present on disk."""
    if cache_path is None:
        return None
    cp = Path(cache_path)
    if not cp.exists():
        return None
    try:
        return json.loads(cp.read_text(encoding="utf-8"))
    except Exception:
        return None


def estimate_mm_charges(
    atoms: Atoms,
    roles: list[str] | None = None,
    dft_charge_cache: dict[str, object] | Path | str | None = DEFAULT_DFT_CHARGE_CACHE,
) -> np.ndarray:
    """Estimate partial atomic charges (in elementary charge e) for MM electrostatic embedding.

    Prefers cached first-principles PBE0/def2-svp partial charges (per-species or per-role)
    when available, falling back to role-aware Pauling priors. Enforces exact per-cluster
    charge neutrality whenever cluster_id metadata is present.
    """
    cache_obj: dict[str, object] | None = None
    if isinstance(dft_charge_cache, dict):
        cache_obj = dft_charge_cache
    elif dft_charge_cache is not None:
        cache_obj = load_cached_dft_charges(dft_charge_cache)

    role_table = dict(_PARTIAL_CHARGE_BY_ROLE)
    species_map: dict[str, list[float]] = {}
    if cache_obj:
        if isinstance(cache_obj.get("role_charges"), dict):
            for k, v in cache_obj["role_charges"].items():
                role_table[str(k)] = float(v)
        if isinstance(cache_obj.get("species_charges"), dict):
            species_map = {str(k): list(v) for k, v in cache_obj["species_charges"].items()}

    syms = atoms.get_chemical_symbols()
    charges = np.zeros(len(syms), dtype=float)
    for i, sym in enumerate(syms):
        role = roles[i] if roles is not None and i < len(roles) else ""
        role_sym_key = f"{role}_{sym}" if role else ""
        if role_sym_key in role_table:
            charges[i] = role_table[role_sym_key]
        elif role in ("counterion", "h2o", "co2"):
            charges[i] = role_table.get(role_sym_key, 0.0)
        elif role in role_table and not (role == "core_o" and sym == "H"):
            charges[i] = role_table[role]
        else:
            charges[i] = {"Sn": 1.30, "O": -0.75, "N": -0.45, "C": -0.11, "H": 0.09, "F": -0.22, "S": 0.80}.get(sym, 0.0)

    # Apply exact per-atom DFT species template charges for matching whole clusters (e.g. 198-atom BuSn12-OH)
    busn_q = species_map.get("busn12_OH")
    if "cluster_id" in atoms.arrays and len(charges) > 0:
        cids = atoms.arrays["cluster_id"]
        for cid in np.unique(cids):
            if cid >= 0:
                m = np.where(cids == cid)[0]
                if busn_q is not None and len(m) == len(busn_q):
                    charges[m] = np.asarray(busn_q, dtype=float)
                charges[m] -= charges[m].mean()
        # Neutralize contiguous 3-atom interstitial H2O/CO2 molecules individually
        amb_idx = np.where(cids < 0)[0]
        if len(amb_idx) > 0 and roles is not None:
            i_ptr = 0
            while i_ptr < len(amb_idx):
                idx0 = amb_idx[i_ptr]
                r0 = roles[idx0]
                if r0 in ("h2o", "co2") and i_ptr + 2 < len(amb_idx) and roles[amb_idx[i_ptr + 1]] == r0 and roles[amb_idx[i_ptr + 2]] == r0:
                    mol_ids = amb_idx[i_ptr : i_ptr + 3]
                    charges[mol_ids] -= charges[mol_ids].mean()
                    i_ptr += 3
                else:
                    i_ptr += 1
    elif len(charges) > 0:
        if busn_q is not None and len(charges) == len(busn_q):
            charges = np.asarray(busn_q, dtype=float)
        charges -= charges.mean()
    return charges


class AnalyticalRepulsionCalculator(Calculator):
    """Lightweight soft-core Lennard-Jones / steric repulsion ASE Calculator
    for CPU-only smoke testing and initial steric clash relaxation when MACE is absent.
    """

    implemented_properties = ["energy", "forces"]

    def __init__(self, r_cut: float = 4.5, **kwargs) -> None:
        super().__init__(**kwargs)
        self.r_cut = r_cut

    def calculate(self, atoms: Atoms | None = None, properties=None, system_changes=all_changes):
        super().calculate(atoms, properties or ["energy"], system_changes)
        pos = self.atoms.get_positions()
        n = len(pos)
        energy = 0.0
        forces = np.zeros((n, 3), dtype=float)
        if n <= 1:
            self.results = {"energy": 0.0, "forces": forces}
            return

        # Vectorized pairwise repulsion for non-bonded steric overlap (r < 2.1 A)
        diff = pos[:, None, :] - pos[None, :, :]
        if np.any(self.atoms.pbc):
            cell = np.diag(self.atoms.cell.lengths())
            for ax in range(3):
                diff[:, :, ax] -= cell[ax, ax] * np.round(diff[:, :, ax] / cell[ax, ax])

        dist = np.linalg.norm(diff, axis=-1)
        np.fill_diagonal(dist, np.inf)

        # Exclude intra-cluster covalent bonds when cluster_id array is present
        inter_mask = np.ones((n, n), dtype=bool)
        if "cluster_id" in self.atoms.arrays:
            cids = self.atoms.arrays["cluster_id"]
            same_cluster = (cids[:, None] >= 0) & (cids[:, None] == cids[None, :])
            inter_mask = ~same_cluster
        else:
            inter_mask = dist > 1.75

        mask = inter_mask & (dist < 2.2) & (dist > 0.2)
        if np.any(mask):
            r_m = dist[mask]
            # Smooth soft repulsive wall E = 0.5 * k * (2.2 - r)^2
            k = 8.0
            energy = float(0.5 * np.sum(k * (2.2 - r_m) ** 2) * 0.5)
            inv_r = np.zeros_like(dist)
            inv_r[mask] = k * (2.2 - dist[mask]) / dist[mask]
            forces = np.sum(diff * inv_r[:, :, None], axis=1)

        self.results = {"energy": energy, "forces": forces}


class PotentialBackend(Protocol):
    name: str

    def get_calculator(self) -> Calculator:
        ...


class SurrogatePotential:
    """Selects MACE on GPU environments or AnalyticalRepulsionCalculator on CPU."""

    def __init__(self, backend: str = "auto") -> None:
        self.backend = backend
        self.name = "analytical_fallback"
        if backend in ("auto", "mace"):
            try:
                import mace  # noqa: F401
                self.name = "mace"
            except ImportError:
                if backend == "mace":
                    raise ImportError("mace-torch requested but not installed.")
                self.name = "analytical_fallback"

    def get_calculator(self) -> Calculator:
        if self.name == "mace":
            from mace.calculators import mace_mp
            return mace_mp(model="medium", default_dtype="float32")
        return AnalyticalRepulsionCalculator()
