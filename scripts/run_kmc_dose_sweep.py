"""Run 4: Close the Multiscale Loop — Map QM/MM barriers directly into 3D KMC ReactionRates,
sweep EUV dose 5 -> 50 mJ/cm2 to pinpoint the ~18% butyl-loss gelation cliff (E0) and
non-zero LER window, and render partner-ready figures.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np

from qmmm_engine.config import load_config
from qmmm_engine.core.kmc_engine import ReactionRates, StochasticKMC
from qmmm_engine.triggers.euv_cascade import EUVCascadeTrigger


def load_qmmm_barriers(ensemble_summary_path: Path, single_pocket_path: Path) -> list[dict[str, object]]:
    """Load QM/MM barrier records from Run 2 ensemble summary (preferred) or Run 1 single-pocket JSON."""
    if ensemble_summary_path.exists():
        data = json.loads(ensemble_summary_path.read_text(encoding="utf-8"))
        out = []
        for l in data.get("ligands", []):
            out.append(
                {
                    "candidate": l["candidate"],
                    "source": str(ensemble_summary_path),
                    "hole_barrier_ev": float(l["hole_barrier_qmmm_ev"]["mean"]),
                    "dea_barrier_ev": float(l["dea_barrier_qmmm_ev"]["mean"]),
                    "vea_qmmm_ev": float(l["vea_qmmm_ev"]["mean"]),
                    "bde_neutral_ev": float(l["bde_neutral_ev"]),
                }
            )
        if out:
            return out

    if single_pocket_path.exists():
        raw = json.loads(single_pocket_path.read_text(encoding="utf-8"))
        out = []
        for r in raw:
            dea_b = float(r["dea_barrier_qmmm_ev"])
            # When only DEA barrier was computed (Run 1), use DEA barrier as hole proxy
            out.append(
                {
                    "candidate": r["candidate"],
                    "source": str(single_pocket_path),
                    "hole_barrier_ev": dea_b,
                    "dea_barrier_ev": dea_b,
                    "vea_qmmm_ev": float(r["vea_qmmm_ev"]),
                    "bde_neutral_ev": 2.6,
                }
            )
        if out:
            return out

    raise FileNotFoundError(
        f"No QM/MM barrier inputs found at {ensemble_summary_path} or {single_pocket_path}."
    )


def interpolate_e0(doses: list[float], gel_fracs: list[float], threshold: float = 0.5) -> float | None:
    """Estimate Dose-to-Gel E0 (dose where gel fraction crosses threshold)."""
    for i in range(len(doses) - 1):
        g0, g1 = gel_fracs[i], gel_fracs[i + 1]
        if g0 <= threshold <= g1 and g1 > g0:
            frac = (threshold - g0) / (g1 - g0)
            return round(doses[i] + frac * (doses[i + 1] - doses[i]), 2)
    return None


def interpolate_gel_cliff_butyl_loss(butyl_losses: list[float], gel_fracs: list[float], threshold: float = 0.5) -> float | None:
    for i in range(len(butyl_losses) - 1):
        g0, g1 = gel_fracs[i], gel_fracs[i + 1]
        if g0 <= threshold <= g1 and g1 > g0:
            frac = (threshold - g0) / (g1 - g0)
            return round(butyl_losses[i] + frac * (butyl_losses[i + 1] - butyl_losses[i]), 4)
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 4: QM/MM -> 3D KMC dose sweep (5-50 mJ/cm2) & pitch plots.")
    parser.add_argument("--config", type=str, default="configs/busn12_euv.yaml")
    parser.add_argument("--ensemble-json", type=str, default="artifacts/ensemble_screening_summary.json")
    parser.add_argument("--single-json", type=str, default="artifacts/ligand_screening_pbe0_def2svp.json")
    parser.add_argument("--n-seeds", type=int, default=4, help="Monte Carlo seeds per dose for mean +/- std.")
    parser.add_argument("--out-json", type=str, default="artifacts/kmc_dose_sweep_results.json")
    parser.add_argument("--out-fig-cliff", type=str, default="artifacts/fig_run4_dose_sweep_gel_ler.png")
    parser.add_argument("--out-fig-ligands", type=str, default="artifacts/fig_run4_ligand_dose_comparison.png")
    args = parser.parse_args()

    cfg = load_config(args.config)
    ligands = load_qmmm_barriers(Path(args.ensemble_json), Path(args.single_json))
    doses = [5.0, 8.0, 10.0, 12.0, 15.0, 18.0, 20.0, 22.0, 25.0, 28.0, 30.0, 34.0, 38.0, 42.0, 46.0, 50.0]

    trigger = EUVCascadeTrigger(cfg.euv_trigger)

    # Pre-sample photon/electron cascades per (dose, seed) so all ligands see identical incident shot noise
    cascades: dict[tuple[float, int], list] = {}
    for d in doses:
        for s in range(args.n_seeds):
            rng = np.random.default_rng(1000 + int(d * 10) + s)
            cascades[(d, s)] = trigger.sample_events(box_nm=cfg.kmc.box_nm, rng=rng, dose_mj_cm2=d)

    all_curves: dict[str, dict[str, object]] = {}
    for lig in ligands:
        name = str(lig["candidate"])
        rates = ReactionRates.from_qmmm_barriers(
            hole_barrier_ev=float(lig["hole_barrier_ev"]),
            dea_barrier_ev=float(lig["dea_barrier_ev"]),
            vea_qmmm_ev=float(lig["vea_qmmm_ev"]),
            bde_neutral_ev=float(lig["bde_neutral_ev"]),
        )
        kmc = StochasticKMC(cfg.kmc, rates=rates)
        print(
            f"[KMC:{name}] QM/MM rates -> p_hole={rates.p_cleave_per_hole:.3f}, "
            f"p_dea={rates.p_cleave_per_dea:.3f}, chain_gain={rates.thermal_radical_chain_gain:.3f}",
            flush=True,
        )

        sweep_rows = []
        for d in doses:
            gels, bls, qys, lers, mbs = [], [], [], [], []
            outgas_last = {}
            for s in range(args.n_seeds):
                res = kmc.run_exposure_and_peb(
                    cascades[(d, s)],
                    dose_mj_cm2=d,
                    half_pitch_nm=cfg.euv_trigger.half_pitch_nm,
                    ambient_h2o_fraction=cfg.system.ambient_h2o_fraction,
                    ambient_co2_fraction=cfg.system.ambient_co2_fraction,
                    seed=42 + s,
                )
                gels.append(res.gel_fraction)
                bls.append(res.butyl_loss_fraction)
                qys.append(res.quantum_yield_sn_c)
                lers.append(res.line_edge_roughness_3sigma_nm)
                mbs.append(res.microbridge_count)
                outgas_last = res.outgassing_fractions
            sweep_rows.append(
                {
                    "dose_mj_cm2": d,
                    "gel_mean": round(float(np.mean(gels)), 4),
                    "gel_std": round(float(np.std(gels)), 4),
                    "butyl_loss_mean": round(float(np.mean(bls)), 4),
                    "quantum_yield_mean": round(float(np.mean(qys)), 3),
                    "ler_3sigma_mean_nm": round(float(np.mean(lers)), 3),
                    "ler_3sigma_std_nm": round(float(np.std(lers)), 3),
                    "microbridge_mean": round(float(np.mean(mbs)), 2),
                    "outgassing_fractions": outgas_last,
                }
            )

        gel_means = [r["gel_mean"] for r in sweep_rows]
        bl_means = [r["butyl_loss_mean"] for r in sweep_rows]
        e0_50 = interpolate_e0(doses, gel_means, threshold=0.5)
        cliff_bl = interpolate_gel_cliff_butyl_loss(bl_means, gel_means, threshold=0.5)
        e0_20 = interpolate_e0(doses, gel_means, threshold=0.2)
        e0_80 = interpolate_e0(doses, gel_means, threshold=0.8)
        e0_70 = interpolate_e0(doses, gel_means, threshold=0.7)
        if e0_20 and e0_80 and e0_80 > e0_20:
            contrast_gamma = round(float(0.6 / np.log10(e0_80 / e0_20)), 2)
        elif e0_20 and e0_70 and e0_70 > e0_20:
            contrast_gamma = round(float(0.5 / np.log10(e0_70 / e0_20)), 2)
        else:
            contrast_gamma = None
        # Active window LER (where 0.25 <= gel <= 0.70)
        active_lers = [r["ler_3sigma_mean_nm"] for r in sweep_rows if 0.20 <= r["gel_mean"] <= 0.72 and r["ler_3sigma_mean_nm"] > 0]
        all_curves[name] = {
            "qmmm_input": lig,
            "kmc_rates": {
                "p_cleave_per_hole": rates.p_cleave_per_hole,
                "p_cleave_per_dea": rates.p_cleave_per_dea,
                "thermal_radical_chain_gain": rates.thermal_radical_chain_gain,
            },
            "e0_dose_mj_cm2": e0_50,
            "gel_cliff_butyl_loss_fraction": cliff_bl,
            "contrast_gamma": contrast_gamma,
            "mean_quantum_yield_sn_c": round(float(np.mean([r["quantum_yield_mean"] for r in sweep_rows])), 3),
            "active_window_ler_3sigma_nm": round(float(np.mean(active_lers)), 3) if active_lers else 0.0,
            "sweep": sweep_rows,
        }
        print(
            f"[KMC:{name}] E0(gel=0.5)={e0_50} mJ/cm2 | Cliff butyl-loss={cliff_bl} | "
            f"Phi={all_curves[name]['mean_quantum_yield_sn_c']:.2f} | "
            f"Active LER(3σ)={all_curves[name]['active_window_ler_3sigma_nm']:.2f} nm",
            flush=True,
        )

    out_path = Path(args.out_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(all_curves, indent=2), encoding="utf-8")

    # Render partner-ready pitch plots
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Pick flagship curve (n_butyl if available, else first ligand)
    primary_name = "n_butyl" if "n_butyl" in all_curves else next(iter(all_curves))
    primary = all_curves[primary_name]
    rows = primary["sweep"]
    d_arr = np.array([r["dose_mj_cm2"] for r in rows])
    gel_arr = np.array([r["gel_mean"] for r in rows])
    gel_err = np.array([r["gel_std"] for r in rows])
    bl_arr = np.array([r["butyl_loss_mean"] * 100.0 for r in rows])
    ler_arr = np.array([r["ler_3sigma_mean_nm"] for r in rows])
    ler_err = np.array([r["ler_3sigma_std_nm"] for r in rows])

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0), dpi=200)

    # Panel A: Gel Fraction vs Butyl Loss (%) showing ~18% ARCNL/LBNL percolation cliff
    ax = axes[0]
    ax.errorbar(bl_arr, gel_arr, yerr=gel_err, fmt="o-", color="#1f4e79", lw=2.2, capsize=3, label=f"QM/MM → 3D KMC ({primary_name})")
    ax.axvline(18.0, color="#c0392b", ls="--", lw=1.8, label="Published BuSn₁₂ ~18% Gelation Cliff")
    ax.axhline(0.5, color="gray", ls=":", lw=1.2)
    ax.set_xlabel("Ligand Loss Fraction (%)")
    ax.set_ylabel("Insoluble Gel Fraction")
    ax.set_title(f"A. Percolation Cliff (Φ = {primary['mean_quantum_yield_sn_c']:.2f}, E₀ = {primary['e0_dose_mj_cm2']} mJ/cm²)")
    ax.set_ylim(-0.03, 1.05)
    ax.legend(frameon=False, fontsize=9)
    ax.grid(alpha=0.25)

    # Panel B: Dose-to-Gel Contrast Curve & Stochastic LER (3sigma) Tradeoff
    ax2 = axes[1]
    l1 = ax2.errorbar(d_arr, gel_arr, yerr=gel_err, fmt="o-", color="#1f4e79", lw=2.2, capsize=3, label="Gel Fraction (Contrast Curve)")
    ax2.set_xlabel("EUV Exposure Dose (mJ/cm²)")
    ax2.set_ylabel("Insoluble Gel Fraction", color="#1f4e79")
    ax2.tick_params(axis="y", labelcolor="#1f4e79")
    ax2.set_ylim(-0.03, 1.05)
    ax2.grid(alpha=0.25)

    ax2_r = ax2.twinx()
    l2 = ax2_r.errorbar(d_arr, ler_arr, yerr=ler_err, fmt="s--", color="#d95f02", lw=2.0, capsize=3, label="3σ LER (nm)")
    ax2_r.set_ylabel("Line-Edge Roughness 3σ (nm)", color="#d95f02")
    ax2_r.tick_params(axis="y", labelcolor="#d95f02")
    ax2.set_title(f"B. Contrast Curve & Stochastic LER (14 nm HP, γ = {primary['contrast_gamma']})")
    lines = [l1, l2]
    ax2.legend(lines, [l.get_label() for l in lines], loc="center right", frameon=False, fontsize=9)

    fig.tight_layout()
    fig.savefig(args.out_fig_cliff, bbox_inches="tight")
    plt.close(fig)

    # Figure 2: Multi-Ligand Dose-to-Gel Comparison
    fig2, axc = plt.subplots(figsize=(8.2, 5.0), dpi=200)
    cmap = plt.get_cmap("tab10")
    for idx, (nm, data) in enumerate(all_curves.items()):
        rws = data["sweep"]
        axc.plot(
            [r["dose_mj_cm2"] for r in rws],
            [r["gel_mean"] for r in rws],
            "o-", lw=2.0, color=cmap(idx % 10),
            label=f"{nm} (E₀={data['e0_dose_mj_cm2']} mJ/cm², Φ={data['mean_quantum_yield_sn_c']:.1f})",
        )
    axc.axhline(0.5, color="gray", ls="--", lw=1.2)
    axc.set_xlabel("EUV Exposure Dose (mJ/cm²)")
    axc.set_ylabel("Insoluble Gel Fraction")
    axc.set_title("QM/MM-Parameterized 3D KMC Contrast Curves Across Tin-Oxo Ligands")
    axc.set_ylim(-0.03, 1.05)
    axc.legend(frameon=False, fontsize=8.5, loc="lower right")
    axc.grid(alpha=0.25)
    fig2.tight_layout()
    fig2.savefig(args.out_fig_ligands, bbox_inches="tight")
    plt.close(fig2)

    print(f"Saved KMC sweep -> {out_path}, {args.out_fig_cliff}, {args.out_fig_ligands}")


if __name__ == "__main__":
    main()
