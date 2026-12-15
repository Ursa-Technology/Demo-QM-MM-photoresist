"""Aggregate Run 2 ensemble screening outputs across all 8 ligands, compute Spearman/Pearson
correlation against published experimental EUV sensitivity ranks, and render publication plots.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr


def main() -> None:
    parser = argparse.ArgumentParser(description="Aggregate Run 2 ensemble screening results & plot.")
    parser.add_argument("--in-dir", type=str, default="artifacts/ensemble_screening")
    parser.add_argument("--out-json", type=str, default="artifacts/ensemble_screening_summary.json")
    parser.add_argument("--out-md", type=str, default="artifacts/RUN2_ENSEMBLE_SUMMARY.md")
    parser.add_argument("--out-fig", type=str, default="artifacts/fig_run2_ligand_ensemble_correlation.png")
    args = parser.parse_args()

    in_dir = Path(args.in_dir)
    records = []
    for path in sorted(in_dir.glob("ligand_*.json")):
        records.append(json.loads(path.read_text(encoding="utf-8")))

    if not records:
        raise FileNotFoundError(f"No ligand_*.json files found in {in_dir}")

    # Sort by experimental sensitivity rank (lowest -> highest)
    records.sort(key=lambda r: r["exp_sensitivity_rank"])

    exp_ranks = np.array([r["exp_sensitivity_rank"] for r in records], dtype=float)
    bde0 = np.array([r["vacuum"]["bde_neutral_asymp_ev"] for r in records], dtype=float)
    bde_hole = np.array([r["vacuum"]["bde_hole_asymp_ev"] for r in records], dtype=float)
    bde_dea = np.array([r["vacuum"]["bde_dea_asymp_ev"] for r in records], dtype=float)
    ea_hole_qmmm = np.array([r["ensemble_qmmm"]["hole_barrier_ev"]["mean"] for r in records], dtype=float)
    ea_dea_qmmm = np.array([r["ensemble_qmmm"]["dea_barrier_ev"]["mean"] for r in records], dtype=float)
    # Combined cleavage score: lower barrier -> higher sensitivity
    min_ea_qmmm = np.minimum(ea_hole_qmmm, ea_dea_qmmm)

    correlations = {}
    if len(records) >= 3:
        for label, arr in [
            ("bde_neutral_vs_exp_rank", -bde0),
            ("bde_hole_vs_exp_rank", -bde_hole),
            ("bde_dea_vs_exp_rank", -bde_dea),
            ("qmmm_hole_barrier_vs_exp_rank", -ea_hole_qmmm),
            ("qmmm_dea_barrier_vs_exp_rank", -ea_dea_qmmm),
            ("qmmm_min_barrier_vs_exp_rank", -min_ea_qmmm),
        ]:
            rho, pval = spearmanr(arr, exp_ranks)
            correlations[label] = {"spearman_rho": round(float(rho), 4), "p_value": round(float(pval), 4)}

    summary = {
        "n_ligands": len(records),
        "correlations": correlations,
        "ligands": [
            {
                "candidate": r["candidate"],
                "smiles": r["smiles"],
                "exp_sensitivity_rank": r["exp_sensitivity_rank"],
                "n_pockets": r["n_pockets_completed"],
                "bde_neutral_ev": r["vacuum"]["bde_neutral_asymp_ev"],
                "bde_hole_ev": r["vacuum"]["bde_hole_asymp_ev"],
                "hole_asymp_channel": r["vacuum"]["hole_asymp_channel"],
                "bde_dea_ev": r["vacuum"]["bde_dea_asymp_ev"],
                "dea_asymp_channel": r["vacuum"]["dea_asymp_channel"],
                "vip_vac_ev": r["vacuum"]["vip_ev"],
                "vip_qmmm_ev": r["ensemble_qmmm"]["vip_ev"],
                "vea_vac_ev": r["vacuum"]["vea_ev"],
                "vea_qmmm_ev": r["ensemble_qmmm"]["vea_ev"],
                "hole_barrier_vac_ev": r["vacuum"]["hole_barrier_ev"],
                "hole_barrier_qmmm_ev": r["ensemble_qmmm"]["hole_barrier_ev"],
                "dea_barrier_vac_ev": r["vacuum"]["dea_barrier_ev"],
                "dea_barrier_qmmm_ev": r["ensemble_qmmm"]["dea_barrier_ev"],
            }
            for r in records
        ],
    }

    Path(args.out_json).write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Write Markdown summary
    md_lines = [
        "# Run 2: Multi-Pocket Solid-Film QM/MM Ensemble Screening Summary",
        "",
        "| Ligand | Exp Rank (1=low, 8=high) | BDE₀ (eV) | BDE(+1) (eV) | BDE(-1) (eV) | VEA film (eV) | Ea(+1) film (eV) | Ea(-1) film (eV) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for l in summary["ligands"]:
        md_lines.append(
            f"| `{l['candidate']}` | {l['exp_sensitivity_rank']} | {l['bde_neutral_ev']:.3f} | "
            f"{l['bde_hole_ev']:.3f} | {l['bde_dea_ev']:.3f} | "
            f"{l['vea_qmmm_ev']['mean']:+.3f} ± {l['vea_qmmm_ev']['std']:.3f} | "
            f"{l['hole_barrier_qmmm_ev']['mean']:.3f} ± {l['hole_barrier_qmmm_ev']['std']:.3f} | "
            f"{l['dea_barrier_qmmm_ev']['mean']:.3f} ± {l['dea_barrier_qmmm_ev']['std']:.3f} |"
        )
    if correlations:
        md_lines.extend(["", "## Rank Correlations vs. Published Experimental EUV Sensitivity", ""])
        for k, v in correlations.items():
            md_lines.append(f"- **{k}**: Spearman ρ = `{v['spearman_rho']:+.3f}` (p = `{v['p_value']:.4f}`)")
    Path(args.out_md).write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # Render partner-ready 2-panel figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = [l["candidate"] for l in summary["ligands"]]
    x = np.arange(len(names))

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=200)

    # Panel A: Vacuum vs Solid-Film VEA & Sn-C Cleavage Barriers (mean +/- sigma)
    ax = axes[0]
    w = 0.35
    ax.bar(
        x - w / 2,
        [l["hole_barrier_qmmm_ev"]["mean"] for l in summary["ligands"]],
        yerr=[l["hole_barrier_qmmm_ev"]["std"] for l in summary["ligands"]],
        width=w, capsize=4, label="QM/MM +1 Hole Ea (mean ± σ)", color="#2b5c8f", alpha=0.9,
    )
    ax.bar(
        x + w / 2,
        [l["dea_barrier_qmmm_ev"]["mean"] for l in summary["ligands"]],
        yerr=[l["dea_barrier_qmmm_ev"]["std"] for l in summary["ligands"]],
        width=w, capsize=4, label="QM/MM -1 DEA Ea (mean ± σ)", color="#d95f02", alpha=0.9,
    )
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=30, ha="right")
    ax.set_ylabel("Condensed-Phase Sn–C Cleavage Barrier (eV)")
    ax.set_title("A. Amorphous Solid-Film QM/MM Cleavage Barriers (16 Pockets)")
    ax.legend(frameon=False, fontsize=9)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Correlation vs Experimental Sensitivity Rank
    ax2 = axes[1]
    ax2.errorbar(
        exp_ranks,
        bde0,
        fmt="o-", color="#1b9e77", lw=2, markersize=7, label="Homolytic BDE₀ (relaxed fragments)",
    )
    ax2.errorbar(
        exp_ranks,
        [l["dea_barrier_qmmm_ev"]["mean"] for l in summary["ligands"]],
        yerr=[l["dea_barrier_qmmm_ev"]["std"] for l in summary["ligands"]],
        fmt="s--", color="#d95f02", lw=2, markersize=7, capsize=4, label="Solid-Film QM/MM DEA Ea (-1)",
    )
    ax2.errorbar(
        exp_ranks,
        [l["hole_barrier_qmmm_ev"]["mean"] for l in summary["ligands"]],
        yerr=[l["hole_barrier_qmmm_ev"]["std"] for l in summary["ligands"]],
        fmt="^:", color="#2b5c8f", lw=2, markersize=7, capsize=4, label="Solid-Film QM/MM Hole Ea (+1)",
    )
    for i, nm in enumerate(names):
        ax2.annotate(nm, (exp_ranks[i], bde0[i]), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=8)
    rho_bde = correlations.get("bde_neutral_vs_exp_rank", {}).get("spearman_rho", float("nan"))
    ax2.set_xlabel("Published Experimental EUV Sensitivity Rank (1 = Lowest, 8 = Highest)")
    ax2.set_ylabel("Bond Dissociation / Cleavage Energy (eV)")
    ax2.set_title(f"B. QM/MM vs. Experimental Tin-Oxo EUV Sensitivity (ρ = {rho_bde:+.2f})")
    ax2.legend(frameon=False, fontsize=8.5)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(args.out_fig, bbox_inches="tight")
    print(f"Saved summary -> {args.out_json}, {args.out_md}, {args.out_fig}")


if __name__ == "__main__":
    main()
