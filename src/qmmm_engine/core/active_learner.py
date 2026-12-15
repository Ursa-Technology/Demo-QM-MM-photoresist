"""Uncertainty-driven Active Learning collector for QM/MM-to-MLIP training data."""

from __future__ import annotations

from dataclasses import dataclass, asdict
import json
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io import write as ase_write


@dataclass
class LabeledSnapshot:
    snapshot_id: str
    event_type: str
    charge: int
    spin: int
    qm_energy_hartree: float
    qmmm_energy_hartree: float
    env_shift_ev: float
    n_qm_atoms: int
    n_mm_charges: int
    force_uncertainty_ev_a: float


class ActiveLearner:
    """Monitors MLIP committee force variance and exports high-uncertainty QM/MM snapshots."""

    def __init__(self, output_dir: str | Path, uncertainty_threshold_ev_a: float = 0.12) -> None:
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.threshold = uncertainty_threshold_ev_a
        self.metadata_path = self.output_dir / "snapshots_metadata.jsonl"
        self.frames_path = self.output_dir / "qmmm_training_frames.extxyz"

    def compute_committee_uncertainty(self, committee_forces: list[np.ndarray]) -> float:
        """Compute max per-atom force std (eV/A) across an ensemble of MLIP models."""
        if len(committee_forces) < 2:
            return float("inf")
        stacked = np.stack(committee_forces, axis=0)  # (K, N, 3)
        per_atom_std = np.sqrt(np.sum(np.var(stacked, axis=0), axis=-1))
        return float(np.max(per_atom_std))

    def should_query_qmmm(self, committee_forces: list[np.ndarray]) -> tuple[bool, float]:
        unc = self.compute_committee_uncertainty(committee_forces)
        return (unc >= self.threshold), unc

    def record_snapshot(self, qm_atoms: Atoms, record: LabeledSnapshot) -> None:
        """Append labeled geometry (extxyz) and scalar QM/MM targets (jsonl)."""
        atoms_copy = qm_atoms.copy()
        atoms_copy.info["snapshot_id"] = record.snapshot_id
        atoms_copy.info["qmmm_energy_ha"] = record.qmmm_energy_hartree
        atoms_copy.info["env_shift_ev"] = record.env_shift_ev
        atoms_copy.info["charge"] = record.charge
        atoms_copy.info["spin"] = record.spin
        ase_write(self.frames_path, atoms_copy, format="extxyz", append=True)
        with self.metadata_path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(asdict(record)) + "\n")
