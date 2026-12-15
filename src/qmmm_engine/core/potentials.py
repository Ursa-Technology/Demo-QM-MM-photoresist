"""MM / MLIP potential backends and fast partial-charge estimators."""

from __future__ import annotations

from typing import Protocol
import numpy as np
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes


# Pauling electronegativity & formal partial charge priors for fast CPU electrostatic bath
_PARTIAL_CHARGE_BY_ROLE = {
    "core_sn": +0.85,
    "core_o": -0.68,
    "ligand_c": -0.08,
    "ligand_h": +0.05,
    "counterion_O": -0.95,
    "counterion_H": +0.25,
    "h2o_O": -0.82,
    "h2o_H": +0.41,
    "co2_C": +0.70,
    "co2_O": -0.35,
}


def estimate_mm_charges(atoms: Atoms, roles: list[str] | None = None) -> np.ndarray:
    """Estimate partial atomic charges (in elementary charge e) for MM electrostatic embedding.

    Uses role-aware calibrated charges locally, and can be swapped cleanly for AIMNet2
    predicted neural charges on GPU nodes.
    """
    syms = atoms.get_chemical_symbols()
    charges = np.zeros(len(syms), dtype=float)
    for i, sym in enumerate(syms):
        role = roles[i] if roles is not None and i < len(roles) else ""
        if role in ("counterion", "h2o", "co2"):
            key = f"{role}_{sym}"
            charges[i] = _PARTIAL_CHARGE_BY_ROLE.get(key, 0.0)
        elif role in _PARTIAL_CHARGE_BY_ROLE:
            charges[i] = _PARTIAL_CHARGE_BY_ROLE[role]
        else:
            charges[i] = {"Sn": 0.85, "O": -0.65, "N": -0.45, "C": -0.05, "H": 0.08}.get(sym, 0.0)
    # Enforce global charge neutrality to prevent spurious periodic/QM monopole drift
    if len(charges) > 0:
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
