"""Batch QM/MM training-data generator for GPU/HPC clusters (Active Learning dataset builder)."""

from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np

from qmmm_engine.config import load_config
from qmmm_engine.core.active_learner import ActiveLearner, LabeledSnapshot
from qmmm_engine.core.film_builder import build_busn12_cluster, pack_amorphous_film
from qmmm_engine.core.qmmm_oracle import QMMMOracle, partition_qmmm_region
from qmmm_engine.triggers.euv_cascade import EUVCascadeTrigger


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate labeled QM/MM snapshots for MLIP fine-tuning.")
    parser.add_argument("--config", type=str, default="configs/busn12_euv.yaml")
    parser.add_argument("--n-snapshots", type=int, default=20)
    parser.add_argument("--out-dir", type=str, default="artifacts/training_data")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    cfg = load_config(args.config)
    rng = np.random.default_rng(args.seed)

    cluster, roles = build_busn12_cluster(include_counterions=True)
    film = pack_amorphous_film(
        cluster,
        roles,
        n_cages=cfg.system.n_cages_film,
        target_density_g_cm3=cfg.system.target_density_g_cm3,
        h2o_fraction=cfg.system.ambient_h2o_fraction,
        co2_fraction=cfg.system.ambient_co2_fraction,
        seed=args.seed,
    )

    trigger = EUVCascadeTrigger(cfg.euv_trigger)
    box_nm = tuple(d / 10.0 for d in film.atoms.cell.lengths())
    events = trigger.sample_events(box_nm=box_nm, rng=rng)
    oracle = QMMMOracle(cfg.qm_oracle)
    learner = ActiveLearner(args.out_dir, uncertainty_threshold_ev_a=cfg.mlip_surrogate.uncertainty_force_threshold_ev_a)

    n_run = min(args.n_snapshots, len(events))
    print(f"Running {n_run} QM/MM oracle queries on backend={cfg.qm_oracle.backend} ({cfg.qm_oracle.method}/{cfg.qm_oracle.basis})...")

    for idx in range(n_run):
        ev = events[idx]
        center_a = ev.position_nm * 10.0
        part = partition_qmmm_region(
            film,
            center_angstrom=center_a,
            qm_radius_angstrom=cfg.qm_oracle.qm_radius_angstrom,
            mm_cutoff_angstrom=cfg.qm_oracle.mm_cutoff_angstrom,
            mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
        )
        spin = 1 if ev.charge_delta != 0 else 0
        res = oracle.evaluate_embedded(part, charge=ev.charge_delta, spin=spin)
        learner.record_snapshot(
            part.qm_atoms,
            LabeledSnapshot(
                snapshot_id=f"{cfg.experiment_name}_{idx:05d}",
                event_type=ev.event_type,
                charge=ev.charge_delta,
                spin=spin,
                qm_energy_hartree=res.qm_energy_hartree,
                qmmm_energy_hartree=res.qmmm_energy_hartree,
                env_shift_ev=res.env_shift_ev,
                n_qm_atoms=len(part.qm_atoms),
                n_mm_charges=len(part.mm_coords_angstrom),
                force_uncertainty_ev_a=float("inf"),
            ),
        )
        print(f"[{idx+1}/{n_run}] {ev.event_type}: E_qmmm={res.qmmm_energy_hartree:.4f} Ha, env_shift={res.env_shift_ev:+.3f} eV")

    print(f"Saved training shards to {Path(args.out_dir).resolve()}")


if __name__ == "__main__":
    main()
