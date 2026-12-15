"""End-to-end pipeline runner (supports fast CPU 'smoke' mode and full 'production' mode)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np
from ase import Atoms

from qmmm_engine.benchmarks.busn12 import score_busn12_validation
from qmmm_engine.config import load_config
from qmmm_engine.core.calibration import BayesianProcessCalibrator
from qmmm_engine.core.film_builder import build_busn12_cluster, build_molecule_from_smiles, pack_amorphous_film
from qmmm_engine.core.kmc_engine import StochasticKMC
from qmmm_engine.core.potentials import SurrogatePotential
from qmmm_engine.core.qmmm_oracle import QMMMOracle, partition_qmmm_region
from qmmm_engine.triggers.euv_cascade import EUVCascadeTrigger


def main() -> None:
    parser = argparse.ArgumentParser(description="Run QM/MM EUV photoresist benchmark pipeline.")
    parser.add_argument("--config", type=str, default="configs/busn12_euv.yaml")
    parser.add_argument("--mode", choices=["smoke", "production"], default="smoke")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    cfg = load_config(args.config)
    rng = np.random.default_rng(args.seed)

    # 1. Build cluster & amorphous solid film
    cluster, roles = build_busn12_cluster(include_counterions=True)
    n_cages = 8 if args.mode == "smoke" else cfg.system.n_cages_film
    film = pack_amorphous_film(
        cluster,
        roles,
        n_cages=n_cages,
        target_density_g_cm3=cfg.system.target_density_g_cm3,
        h2o_fraction=cfg.system.ambient_h2o_fraction,
        co2_fraction=cfg.system.ambient_co2_fraction,
        seed=args.seed,
    )
    pot = SurrogatePotential(cfg.mlip_surrogate.backend)
    film.atoms.calc = pot.get_calculator()
    from ase.optimize import FIRE
    FIRE(film.atoms, logfile=None).run(fmax=0.8, steps=20)
    film_energy = float(film.atoms.get_potential_energy())

    print(
        f"[1/4 Film] Built {n_cages}-cage BuSn12 amorphous film ({len(film.atoms)} atoms, "
        f"density={film.density_g_cm3:.2f} g/cm3, backend={pot.name}, E_steric={film_energy:.3f} eV)"
    )

    # 2. Electrostatic QM/MM Oracle check
    oracle = QMMMOracle(cfg.qm_oracle)
    if args.mode == "smoke":
        # Fast CPU verification on a closed-shell Sn(IV) vertex analog inside real MM film field
        frag = build_molecule_from_smiles("C[Sn](O)(O)O", seed=args.seed)
        part = partition_qmmm_region(
            film,
            center_angstrom=film.cage_centers_angstrom[0],
            qm_radius_angstrom=4.0,
            mm_cutoff_angstrom=12.0,
            mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
        )
        part.qm_atoms = Atoms(
            symbols=frag.get_chemical_symbols(),
            positions=frag.get_positions() + film.cage_centers_angstrom[0],
        )
        ip_ea = oracle.compute_vertical_ip_ea(part, basis_override="def2-svp", method_override="HF")
    else:
        part = partition_qmmm_region(
            film,
            center_angstrom=film.cage_centers_angstrom[0],
            qm_radius_angstrom=cfg.qm_oracle.qm_radius_angstrom,
            mm_cutoff_angstrom=cfg.qm_oracle.mm_cutoff_angstrom,
            mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
        )
        ip_ea = oracle.compute_vertical_ip_ea(part)

    print(
        f"[2/4 QM/MM] VIP(vac={ip_ea['vip_vacuum_ev']:.2f} eV -> film={ip_ea['vip_qmmm_ev']:.2f} eV) | "
        f"VEA(vac={ip_ea['vea_vacuum_ev']:.2f} eV -> film={ip_ea['vea_qmmm_ev']:.2f} eV)"
    )

    # 3. EUV Cascade Trigger + 3D KMC Percolation (low vs high dose)
    trigger = EUVCascadeTrigger(cfg.euv_trigger)
    kmc = StochasticKMC(cfg.kmc)
    events_low = trigger.sample_events(box_nm=cfg.kmc.box_nm, rng=rng, dose_mj_cm2=15.0)
    events_high = trigger.sample_events(box_nm=cfg.kmc.box_nm, rng=rng, dose_mj_cm2=45.0)

    res_low = kmc.run_exposure_and_peb(
        events_low,
        dose_mj_cm2=15.0,
        half_pitch_nm=cfg.euv_trigger.half_pitch_nm,
        ambient_h2o_fraction=cfg.system.ambient_h2o_fraction,
        ambient_co2_fraction=cfg.system.ambient_co2_fraction,
        seed=args.seed,
    )
    res_high = kmc.run_exposure_and_peb(
        events_high,
        dose_mj_cm2=45.0,
        half_pitch_nm=cfg.euv_trigger.half_pitch_nm,
        ambient_h2o_fraction=cfg.system.ambient_h2o_fraction,
        ambient_co2_fraction=cfg.system.ambient_co2_fraction,
        seed=args.seed + 1,
    )
    scorecard = score_busn12_validation(res_low, res_high)
    print(f"[3/4 KMC] Scorecard: {json.dumps(scorecard)}")

    # 4. Bayesian Lab Calibration sanity check (5 synthetic partner points)
    raw_doses = np.array([15.0, 22.0, 30.0, 38.0, 45.0])
    lab_doses = raw_doses * 1.06 + 1.2
    cal = BayesianProcessCalibrator().fit(raw_doses, lab_doses)
    pred = cal.predict(np.array([28.0, 50.0]))
    print(
        f"[4/4 Calibration] Unseen dose predictions: mean={np.round(pred.mean, 2).tolist()}, "
        f"std={np.round(pred.std, 2).tolist()}"
    )

    out_path = Path("artifacts") / f"{cfg.experiment_name}_{args.mode}_summary.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps({"ip_ea": ip_ea, "scorecard": scorecard}, indent=2), encoding="utf-8")
    print(f"Summary saved -> {out_path}")


if __name__ == "__main__":
    main()
