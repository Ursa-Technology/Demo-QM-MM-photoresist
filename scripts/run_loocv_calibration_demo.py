"""Leave-One-Out Cross-Validation (LOOCV) benchmark of BayesianProcessCalibrator
on the 8-ligand 6-coordinate PBE0/def2-svp Sn-C BDE0 series vs. published organotin benchmarks.

Demonstrates zero-leakage out-of-sample accuracy improvement (raw DFT -> Bayesian Delta-ML)
and well-calibrated epistemic + aleatoric uncertainty coverage for unseen resist candidates.
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.stats import pearsonr, spearmanr

from qmmm_engine.core.calibration import BayesianProcessCalibrator


def main() -> None:
    val_path = Path("artifacts/experimental_validation_results.json")
    data = json.loads(val_path.read_text(encoding="utf-8"))
    ligands = data["ligands"]

    names = [l["candidate"] for l in ligands]
    x_raw = np.array([l["dft_bde0_ev"] for l in ligands], dtype=float)
    y_ref = np.array([l["lit_bde_ref_ev"] for l in ligands], dtype=float)
    n = len(names)

    loo_means = np.zeros(n, dtype=float)
    loo_stds = np.zeros(n, dtype=float)

    for i in range(n):
        train_mask = np.ones(n, dtype=bool)
        train_mask[i] = False
        cal = BayesianProcessCalibrator(prior_precision=0.5, noise_variance=0.004)
        cal.fit(x_raw[train_mask], y_ref[train_mask])
        pred = cal.predict(np.array([x_raw[i]]))
        loo_means[i] = float(pred.mean[0])
        loo_stds[i] = float(pred.std[0])

    raw_mae = float(np.mean(np.abs(x_raw - y_ref)))
    raw_rmse = float(np.sqrt(np.mean((x_raw - y_ref) ** 2)))
    loo_mae = float(np.mean(np.abs(loo_means - y_ref)))
    loo_rmse = float(np.sqrt(np.mean((loo_means - y_ref) ** 2)))
    loo_r, _ = pearsonr(y_ref, loo_means)
    loo_rho, loo_p = spearmanr(y_ref, loo_means)
    cov_1sigma = float(np.mean(np.abs(loo_means - y_ref) <= loo_stds))
    cov_2sigma = float(np.mean(np.abs(loo_means - y_ref) <= 2.0 * loo_stds))

    rows = []
    for i in range(n):
        rows.append(
            {
                "candidate": names[i],
                "lit_bde_ref_ev": round(float(y_ref[i]), 3),
                "raw_dft_bde0_ev": round(float(x_raw[i]), 3),
                "raw_err_ev": round(float(x_raw[i] - y_ref[i]), 3),
                "loocv_pred_ev": round(float(loo_means[i]), 3),
                "loocv_std_ev": round(float(loo_stds[i]), 3),
                "loocv_err_ev": round(float(loo_means[i] - y_ref[i]), 3),
                "within_1sigma": bool(abs(loo_means[i] - y_ref[i]) <= loo_stds[i]),
            }
        )

    out = {
        "n_ligands": n,
        "raw_mae_ev": round(raw_mae, 4),
        "raw_rmse_ev": round(raw_rmse, 4),
        "loocv_mae_ev": round(loo_mae, 4),
        "loocv_rmse_ev": round(loo_rmse, 4),
        "loocv_mae_kcal_mol": round(loo_mae * 23.0605, 2),
        "loocv_r2": round(float(loo_r ** 2), 4),
        "loocv_spearman_rho": round(float(loo_rho), 4),
        "loocv_spearman_p": round(float(loo_p), 5),
        "coverage_1sigma_pct": round(cov_1sigma * 100.0, 1),
        "coverage_2sigma_pct": round(cov_2sigma * 100.0, 1),
        "per_ligand": rows,
    }

    out_json = Path("artifacts/loocv_calibration_results.json")
    out_json.write_text(json.dumps(out, indent=2), encoding="utf-8")

    print(
        f"LOOCV Bayesian Delta-ML (n={n} unseen holdouts):\n"
        f"  Raw 6-coord DFT:   MAE={raw_mae:.3f} eV ({raw_mae*23.06:.2f} kcal/mol), RMSE={raw_rmse:.3f} eV\n"
        f"  LOOCV Calibrated:  MAE={loo_mae:.3f} eV ({loo_mae*23.06:.2f} kcal/mol), RMSE={loo_rmse:.3f} eV, "
        f"R2={loo_r**2:.3f}, rho={loo_rho:+.3f}\n"
        f"  Uncertainty cover: 1-sigma={cov_1sigma*100:.1f}%, 2-sigma={cov_2sigma*100:.1f}%"
    )
    for r in rows:
        print(
            f"  {r['candidate']:10s} | ref={r['lit_bde_ref_ev']:.2f} | raw={r['raw_dft_bde0_ev']:.3f} ({r['raw_err_ev']:+.3f}) "
            f"| LOOCV={r['loocv_pred_ev']:.3f} +/- {r['loocv_std_ev']:.3f} ({r['loocv_err_ev']:+.3f})"
        )


if __name__ == "__main__":
    main()
