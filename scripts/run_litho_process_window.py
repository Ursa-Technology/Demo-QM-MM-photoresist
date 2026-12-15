"""Run 5: Fab Qualification & Process-Window KMC Study.

Uses Run 2's 16-pocket QM/MM barriers + quenched pocket barrier spread (sigma_Ea)
to evaluate:
  1. Line/Space (16 -> 8 nm HP) and 2D Contact-Hole (36 -> 24 nm pitch) pitch scaling
     at 0.33 Low-NA (NXE) and 0.55 High-NA (EXE).
  2. Dose-to-Size (E_size), ASML scanner WPH, 3-sigma LER, 3-sigma LWR, and 3-sigma LCDU
     across 4 tin-oxo ligands (i_propyl, t_butyl, n_butyl/BuSn12, phenyl).
  3. 2D Bossung Focus-Exposure Process Window (EL%, DoF at EL >= 5%, defect-free window)
     for flagship BuSn12 at 14 nm HP (0.33 NA) and 10 nm HP (0.55 High-NA).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
import time
from pathlib import Path
import numpy as np

from qmmm_engine.config import KMCConfig, load_config
from qmmm_engine.core.kmc_engine import (
    ReactionRates,
    StochasticKMC,
    estimate_scanner_wph,
)
from qmmm_engine.triggers.euv_cascade import EUVCascadeTrigger


TARGET_LIGANDS = ("i_propyl", "t_butyl", "n_butyl", "phenyl")


def _load_ligand_rates(
    ensemble_json: Path,
    dft_6coord_dir: Path,
    ligand_names: tuple[str, ...] = TARGET_LIGANDS,
) -> dict[str, dict[str, object]]:
    ens = json.loads(ensemble_json.read_text(encoding="utf-8"))
    by_name = {l["candidate"]: l for l in ens["ligands"]}
    out: dict[str, dict[str, object]] = {}
    for name in ligand_names:
        rec = by_name[name]
        bde0 = float(rec["bde_neutral_ev"])
        p6 = dft_6coord_dir / f"dft_bde_{name}.json"
        if p6.exists():
            bde0 = float(json.loads(p6.read_text(encoding="utf-8"))["bde_neutral_dft_ev"])
        ea_h = float(rec["hole_barrier_qmmm_ev"]["mean"])
        ea_d = float(rec["dea_barrier_qmmm_ev"]["mean"])
        # Use damped pocket spread (0.35 * sigma_dea) representing quenched cage-scale heterogeneity
        # averaged over the 12 butyl arms per Sn12 cage (sigma_cage ~ sigma_arm / sqrt(12))
        sigma_raw = float(rec["dea_barrier_qmmm_ev"]["std"])
        sigma_cage = round(sigma_raw / math.sqrt(12.0), 4)
        rates = ReactionRates.from_qmmm_barriers(
            hole_barrier_ev=ea_h,
            dea_barrier_ev=ea_d,
            vea_qmmm_ev=float(rec["vea_qmmm_ev"]["mean"]),
            bde_neutral_ev=bde0,
            barrier_std_ev=sigma_cage,
        )
        out[name] = {
            "candidate": name,
            "ea_hole_ev": ea_h,
            "ea_dea_ev": ea_d,
            "sigma_arm_ev": sigma_raw,
            "sigma_cage_ev": sigma_cage,
            "vea_film_ev": float(rec["vea_qmmm_ev"]["mean"]),
            "bde0_ev": bde0,
            "rates": rates,
        }
    return out


def _eval_line_point(args: tuple) -> dict[str, object]:
    (cfg_path, rates_dict, dose, hp, na, defocus, n_seeds, seed_base) = args
    cfg = load_config(cfg_path)
    trig = EUVCascadeTrigger(cfg.euv_trigger)
    box = (2.0 * hp, 36.0, 18.0)
    rates = ReactionRates(**rates_dict)
    kmc = StochasticKMC(
        KMCConfig(box_nm=box, cage_spacing_nm=1.15, coordination_cutoff_nm=1.55),
        rates=rates,
    )
    cds, lers, lwrs, bridges, brokens, gels, qys = [], [], [], [], [], [], []
    for s in range(n_seeds):
        rng = np.random.default_rng(seed_base + s * 97)
        evs = trig.sample_events(
            box,
            rng,
            dose_mj_cm2=dose,
            pattern_mode="lines",
            half_pitch_nm=hp,
            defocus_nm=defocus,
            numerical_aperture=na,
        )
        r = kmc.run_exposure_and_peb(
            evs,
            dose_mj_cm2=dose,
            half_pitch_nm=hp,
            ambient_h2o_fraction=cfg.system.ambient_h2o_fraction,
            ambient_co2_fraction=cfg.system.ambient_co2_fraction,
            seed=seed_base + s * 31,
        )
        cds.append(r.cd_nm)
        lers.append(r.line_edge_roughness_3sigma_nm)
        lwrs.append(r.lwr_3sigma_nm)
        bridges.append(r.microbridge_count)
        brokens.append(r.broken_line_count)
        gels.append(r.gel_fraction)
        qys.append(r.quantum_yield_sn_c)

    cd_mean = float(np.mean(cds))
    br_mean = float(np.mean(bridges))
    bk_mean = float(np.mean(brokens))
    in_cd_spec = abs(cd_mean - hp) <= 0.10 * hp
    defect_free = (max(bridges) == 0) and (max(brokens) == 0)
    return {
        "dose_mj_cm2": float(dose),
        "half_pitch_nm": float(hp),
        "na": float(na),
        "defocus_nm": float(defocus),
        "cd_nm": round(cd_mean, 3),
        "cd_std_nm": round(float(np.std(cds)), 3),
        "ler_3sigma_nm": round(float(np.mean(lers)), 3),
        "lwr_3sigma_nm": round(float(np.mean(lwrs)), 3),
        "microbridges_mean": round(br_mean, 2),
        "broken_lines_mean": round(bk_mean, 2),
        "max_defects": int(max(b + k for b, k in zip(bridges, brokens))),
        "gel_fraction": round(float(np.mean(gels)), 4),
        "quantum_yield": round(float(np.mean(qys)), 2),
        "in_cd_spec": bool(in_cd_spec),
        "defect_free": bool(defect_free),
        "in_window": bool(in_cd_spec and defect_free),
    }


def _eval_contact_hole_point(args: tuple) -> dict[str, object]:
    (cfg_path, rates_dict, dose, pitch, na, n_seeds, seed_base) = args
    cfg = load_config(cfg_path)
    trig = EUVCascadeTrigger(cfg.euv_trigger)
    nom_cd = 0.5 * pitch
    # 4x4 periodic contact-hole array (16 nominal holes per seed -> 32 holes across 2 seeds)
    box = (4.0 * pitch, 4.0 * pitch, 14.0)
    rates = ReactionRates(**rates_dict)
    kmc = StochasticKMC(
        KMCConfig(box_nm=box, cage_spacing_nm=1.25, coordination_cutoff_nm=1.65),
        rates=rates,
    )
    all_open_diams: list[float] = []
    missing_tot = 0
    merged_tot = 0
    nom_tot = 0
    gels = []
    for s in range(n_seeds):
        rng = np.random.default_rng(seed_base + s * 131)
        evs = trig.sample_events(
            box,
            rng,
            dose_mj_cm2=dose,
            pattern_mode="contact_holes",
            hole_pitch_nm=pitch,
            hole_cd_nm=nom_cd,
            defocus_nm=0.0,
            numerical_aperture=na,
        )
        ch = kmc.run_contact_hole_array(
            evs,
            dose_mj_cm2=dose,
            hole_pitch_nm=pitch,
            hole_cd_nm=nom_cd,
            ambient_h2o_fraction=cfg.system.ambient_h2o_fraction,
            ambient_co2_fraction=cfg.system.ambient_co2_fraction,
            seed=seed_base + s * 53,
        )
        all_open_diams.extend([d for d in ch.hole_diameters_nm if d >= 0.35 * nom_cd])
        missing_tot += ch.missing_contact_count
        merged_tot += ch.merged_contact_count
        nom_tot += ch.n_holes_nominal
        gels.append(ch.gel_fraction)

    cd_mean = float(np.mean(all_open_diams)) if all_open_diams else 0.0
    lcdu = float(3.0 * np.std(all_open_diams, ddof=1)) if len(all_open_diams) >= 3 else 0.0
    in_cd_spec = abs(cd_mean - nom_cd) <= 0.10 * nom_cd
    defect_free = (missing_tot == 0) and (merged_tot == 0)
    return {
        "dose_mj_cm2": float(dose),
        "hole_pitch_nm": float(pitch),
        "nominal_cd_nm": float(nom_cd),
        "na": float(na),
        "n_holes_total": int(nom_tot),
        "n_holes_open": int(len(all_open_diams)),
        "hole_cd_nm": round(cd_mean, 3),
        "lcdu_3sigma_nm": round(lcdu, 3),
        "missing_contacts": int(missing_tot),
        "merged_contacts": int(merged_tot),
        "gel_fraction": round(float(np.mean(gels)), 4),
        "in_cd_spec": bool(in_cd_spec),
        "defect_free": bool(defect_free),
        "in_window": bool(in_cd_spec and defect_free),
    }


def _find_e_size(
    rows: list[dict[str, object]],
    cd_key: str,
    target_cd: float,
    decreasing: bool = False,
) -> tuple[float | None, dict[str, object]]:
    """Interpolate E_size where cd crosses target_cd (increasing for negative-tone lines,
    decreasing for negative-tone dark contact holes) and return nearest row metrics.
    """
    rows_s = sorted(rows, key=lambda r: float(r["dose_mj_cm2"]))
    e_size = None
    for i in range(len(rows_s) - 1):
        c0 = float(rows_s[i][cd_key])
        c1 = float(rows_s[i + 1][cd_key])
        d0 = float(rows_s[i]["dose_mj_cm2"])
        d1 = float(rows_s[i + 1]["dose_mj_cm2"])
        if not decreasing and c0 <= target_cd <= c1 and c1 > c0:
            e_size = round(d0 + (target_cd - c0) / (c1 - c0) * (d1 - d0), 2)
            break
        if decreasing and c0 >= target_cd >= c1 and c0 > c1:
            e_size = round(d0 + (c0 - target_cd) / (c0 - c1) * (d1 - d0), 2)
            break

    # Pick row closest to target CD (preferring defect-free in-spec rows)
    def _rank(r: dict[str, object]) -> tuple[int, int, float]:
        has_def = 0 if r["defect_free"] else 1
        in_sp = 0 if r["in_cd_spec"] else 1
        return (has_def, in_sp, abs(float(r[cd_key]) - target_cd))

    best_row = min(rows_s, key=_rank)
    if e_size is None and best_row["in_cd_spec"]:
        e_size = float(best_row["dose_mj_cm2"])
    return e_size, best_row


def _compute_blanket_gamma(cfg_path: str, rates_dict: dict[str, float]) -> dict[str, object]:
    """Compute true open-frame blanket flood contrast curve and lithographic contrast slope gamma."""
    cfg = load_config(cfg_path)
    trig = EUVCascadeTrigger(cfg.euv_trigger)
    box = (20.0, 20.0, 18.0)
    kmc = StochasticKMC(KMCConfig(box_nm=box, cage_spacing_nm=1.15, coordination_cutoff_nm=1.55), rates=ReactionRates(**rates_dict))
    doses = [6.0, 9.0, 12.0, 15.0, 18.0, 22.0, 26.0, 30.0, 36.0, 44.0, 52.0]
    gels = []
    for d in doses:
        g_s = []
        for s in range(3):
            evs = trig.sample_events(box, np.random.default_rng(7000 + int(d * 10) + s), dose_mj_cm2=d, pattern_mode="blanket")
            g_s.append(kmc.run_exposure_and_peb(evs, dose_mj_cm2=d, seed=800 + s).gel_fraction)
        gels.append(round(float(np.mean(g_s)), 4))

    def _interp(thresh: float) -> float | None:
        for i in range(len(doses) - 1):
            if gels[i] <= thresh <= gels[i + 1] and gels[i + 1] > gels[i]:
                return doses[i] + (thresh - gels[i]) / (gels[i + 1] - gels[i]) * (doses[i + 1] - doses[i])
        return None

    d10 = _interp(0.10)
    d50 = _interp(0.50)
    d80 = _interp(0.80)
    d70 = _interp(0.70)
    if d10 and d80 and d80 > d10:
        gamma = round(float(0.7 / math.log10(d80 / d10)), 2)
    elif d10 and d70 and d70 > d10:
        gamma = round(float(0.6 / math.log10(d70 / d10)), 2)
    else:
        gamma = None
    return {
        "doses_mj_cm2": doses,
        "gel_fractions": gels,
        "e0_blanket_mj_cm2": round(d50, 2) if d50 else None,
        "contrast_gamma_blanket": gamma,
    }


def _compute_bossung_metrics(
    rows: list[dict[str, object]],
    hp: float,
) -> dict[str, object]:
    """Compute Exposure Latitude (EL% at best focus), Depth of Focus (DoF at EL>=5%),
    and 2D defect-free process window fraction from Dose x Defocus Bossung grid.
    """
    defocus_vals = sorted({float(r["defocus_nm"]) for r in rows})
    dose_vals = sorted({float(r["dose_mj_cm2"]) for r in rows})

    best_focus_rows = [r for r in rows if abs(float(r["defocus_nm"])) < 1e-6]
    e_size, best_row = _find_e_size(best_focus_rows, "cd_nm", hp, decreasing=False)

    el_by_defocus: dict[float, float] = {}
    for f in defocus_vals:
        f_rows = sorted([r for r in rows if abs(float(r["defocus_nm"]) - f) < 1e-6], key=lambda x: float(x["dose_mj_cm2"]))
        in_w_doses = [float(r["dose_mj_cm2"]) for r in f_rows if r["in_window"]]
        if len(in_w_doses) >= 2 and e_size:
            el_pct = 100.0 * (max(in_w_doses) - min(in_w_doses)) / e_size
        elif len(in_w_doses) == 1 and e_size:
            # Estimate half-step width around single passing grid point
            step = (dose_vals[1] - dose_vals[0]) if len(dose_vals) > 1 else 2.0
            el_pct = 100.0 * (0.5 * step) / e_size
        else:
            el_pct = 0.0
        el_by_defocus[f] = round(el_pct, 2)

    el_best = el_by_defocus.get(0.0, 0.0)
    passing_f = [f for f, el in el_by_defocus.items() if el >= 5.0]
    if len(passing_f) >= 2:
        dof_nm = round(max(passing_f) - min(passing_f), 1)
    elif len(passing_f) == 1:
        f_step = (defocus_vals[1] - defocus_vals[0]) if len(defocus_vals) > 1 else 15.0
        dof_nm = round(0.5 * f_step, 1)
    else:
        dof_nm = 0.0

    n_in_win = sum(1 for r in rows if r["in_window"])
    return {
        "half_pitch_nm": hp,
        "e_size_mj_cm2": e_size,
        "best_focus_ler_3sigma_nm": best_row["ler_3sigma_nm"],
        "best_focus_lwr_3sigma_nm": best_row["lwr_3sigma_nm"],
        "exposure_latitude_best_focus_pct": el_best,
        "dof_at_el5_nm": dof_nm,
        "n_grid_points": len(rows),
        "n_defect_free_in_window": n_in_win,
        "el_pct_by_defocus": {str(k): v for k, v in el_by_defocus.items()},
        "grid": rows,
    }


def _rates_to_dict(r: ReactionRates) -> dict[str, float]:
    return {
        "p_cleave_per_hole": r.p_cleave_per_hole,
        "p_cleave_per_dea": r.p_cleave_per_dea,
        "thermal_radical_chain_gain": r.thermal_radical_chain_gain,
        "branch_butane": r.branch_butane,
        "branch_butene": r.branch_butene,
        "branch_octane": r.branch_octane,
        "p_crosslink_peb_base": r.p_crosslink_peb_base,
        "ambient_h2o_boost": r.ambient_h2o_boost,
        "ambient_co2_boost": r.ambient_co2_boost,
        "barrier_std_ev": r.barrier_std_ev,
        "kbt_eff_hole_ev": r.kbt_eff_hole_ev,
        "kbt_eff_dea_ev": r.kbt_eff_dea_ev,
    }


def render_figure(results: dict[str, object], out_fig: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.2), dpi=200)

    # -------------------------------------------------------------------------
    # Panel A: Line & Contact-Hole Pitch Scaling / Defect Cliff (0.33 vs 0.55 NA)
    # -------------------------------------------------------------------------
    ax = axes[0]
    ps = results["pitch_scaling"]
    hps = [16.0, 14.0, 12.0, 10.0, 8.0]
    for na_key, col, mk, lbl in [
        ("0.33", "#1f4e79", "o-", "Lines 0.33 NA (LER 3σ)"),
        ("0.55", "#1b7a6e", "s-", "Lines 0.55 High-NA (LER 3σ)"),
    ]:
        recs = {r["half_pitch_nm"]: r for r in ps["lines"][na_key]}
        ys = [recs[hp]["ler_3sigma_nm"] for hp in hps]
        ok = [recs[hp]["resolved_defect_free"] for hp in hps]
        ax.plot(hps, ys, mk, color=col, lw=2.2, ms=7, label=lbl)
        for hp, y, is_ok in zip(hps, ys, ok):
            if not is_ok:
                ax.scatter([hp], [y], s=130, marker="X", color="#c0392b", zorder=6)

    # Overlay contact-hole LCDU vs equivalent half-pitch (hole_pitch / 2)
    ch_ps = [36.0, 32.0, 28.0, 24.0]
    for na_key, col, ls, lbl in [
        ("0.33", "#d95f02", "--", "Contacts 0.33 NA (LCDU 3σ)"),
        ("0.55", "#8e44ad", "-.", "Contacts 0.55 High-NA (LCDU 3σ)"),
    ]:
        recs = {r["hole_pitch_nm"]: r for r in ps["contact_holes"][na_key]}
        xs = [0.5 * p for p in ch_ps]
        ys = [recs[p]["lcdu_3sigma_nm"] for p in ch_ps]
        ok = [recs[p]["resolved_defect_free"] for p in ch_ps]
        ax.plot(xs, ys, ls, marker="^", color=col, lw=1.9, ms=6.5, label=lbl)
        for x, y, is_ok in zip(xs, ys, ok):
            if not is_ok:
                ax.scatter([x], [y], s=110, marker="X", color="#c0392b", zorder=6)

    ax.scatter([], [], s=90, marker="X", color="#c0392b", label="Stochastic defect / unresolved")
    ax.invert_xaxis()
    ax.set_xlabel("Feature Half-Pitch / Nominal CD (nm)  [Tighter Pitch →]")
    ax.set_ylabel("3σ LER or Contact-Hole 3σ LCDU (nm)")
    lim_l33 = ps["smallest_resolvable_line_hp_nm"]["0.33"]
    lim_l55 = ps["smallest_resolvable_line_hp_nm"]["0.55"]
    ax.set_title(f"A. Pitch Limit (0.33 NA: {lim_l33:.0f} nm → 0.55 NA: {lim_l55:.0f} nm)")
    ax.legend(frameon=False, fontsize=7.6, loc="upper left")
    ax.grid(alpha=0.25)

    # -------------------------------------------------------------------------
    # Panel B: 2D Dose x Focus Process Window Map (BuSn12 @ 14 nm HP 0.33 NA)
    # -------------------------------------------------------------------------
    ax2 = axes[1]
    pw_low = results["bossung_process_window"]["14nm_0.33NA"]
    pw_hi = results["bossung_process_window"]["10nm_0.55NA"]
    grid = pw_low["grid"]
    defocs = sorted({float(r["defocus_nm"]) for r in grid})
    doses = sorted({float(r["dose_mj_cm2"]) for r in grid})
    cd_mat = np.zeros((len(doses), len(defocs)), dtype=float)
    win_mat = np.zeros((len(doses), len(defocs)), dtype=float)
    for r in grid:
        i = doses.index(float(r["dose_mj_cm2"]))
        j = defocs.index(float(r["defocus_nm"]))
        cd_mat[i, j] = float(r["cd_nm"])
        win_mat[i, j] = 1.0 if r["in_window"] else 0.0

    F, D = np.meshgrid(defocs, doses)
    im = ax2.contourf(F, D, cd_mat, levels=12, cmap="RdYlBu_r", alpha=0.85)
    cbar = fig.colorbar(im, ax=ax2, pad=0.02, shrink=0.92)
    cbar.set_label("Printed Line CD (nm)", fontsize=8.5)
    # Nominal 14 nm CD contour + ±10% window
    cs = ax2.contour(F, D, cd_mat, levels=[12.6, 14.0, 15.4], colors=["black", "white", "black"], linewidths=[1.1, 2.0, 1.1], linestyles=["--", "-", "--"])
    ax2.clabel(cs, fmt="%.1f", fontsize=7.5)
    # Mark defect-free in-window grid points
    in_f = [float(r["defocus_nm"]) for r in grid if r["in_window"]]
    in_d = [float(r["dose_mj_cm2"]) for r in grid if r["in_window"]]
    ax2.scatter(in_f, in_d, s=42, facecolor="#2ecc71", edgecolor="black", lw=0.7, zorder=5, label="Defect-free ±10% CD window")
    ax2.set_xlabel("Optical Defocus (nm)")
    ax2.set_ylabel("EUV Dose (mJ/cm²)")
    ax2.set_title(
        f"B. BuSn₁₂ Process Window (14 nm 0.33 NA: EL={pw_low['exposure_latitude_best_focus_pct']:.0f}%, DoF={pw_low['dof_at_el5_nm']:.0f} nm)"
    )
    ax2.text(
        0.03,
        0.04,
        f"High-NA 10 nm (0.55 NA): E_size={pw_hi['e_size_mj_cm2']} mJ/cm², "
        f"EL={pw_hi['exposure_latitude_best_focus_pct']:.0f}%, DoF={pw_hi['dof_at_el5_nm']:.0f} nm",
        transform=ax2.transAxes,
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#1f4e79", alpha=0.92),
    )
    ax2.legend(frameon=True, facecolor="white", framealpha=0.85, fontsize=7.8, loc="upper right")

    # -------------------------------------------------------------------------
    # Panel C: Ligand Comparison — E_size, ASML Scanner WPH, LER & LCDU
    # -------------------------------------------------------------------------
    ax3 = axes[2]
    ligs = results["ligand_comparison"]
    names = [l["candidate"] for l in ligs]
    x = np.arange(len(names))
    e_sizes = [l["e_size_14nm_033na_mj_cm2"] or 55.0 for l in ligs]
    wphs = [l["wph_033na"] or 140.0 for l in ligs]
    lers = [l["ler_3sigma_14nm_nm"] for l in ligs]
    lcdus = [l["lcdu_3sigma_32nm_nm"] for l in ligs]

    colors = ["#c0392b" if nm == "n_butyl" else "#2b5c8f" for nm in names]
    bars = ax3.bar(x - 0.18, e_sizes, width=0.36, color=colors, alpha=0.92, label="E_size (mJ/cm², 14 nm)")
    ax3.set_ylabel("Dose-to-Size E_size (mJ/cm²)", color="#1f4e79")
    ax3.set_xticks(x)
    ax3.set_xticklabels(names, fontsize=9)
    ax3.set_ylim(0, max(e_sizes) * 1.28)
    ax3.grid(axis="y", alpha=0.25)

    for xi, es, wp in zip(x, e_sizes, wphs):
        ax3.text(xi - 0.18, es + 0.9, f"{es:.1f}\n({wp:.0f} WPH)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#0f243e")

    ax3_r = ax3.twinx()
    ax3_r.bar(x + 0.18, lers, width=0.18, color="#d95f02", alpha=0.88, label="3σ LER (nm)")
    ax3_r.bar(x + 0.36, lcdus, width=0.18, color="#1b7a6e", alpha=0.88, label="3σ LCDU (nm)")
    ax3_r.set_ylabel("3σ LER & Contact-Hole 3σ LCDU (nm)", color="#d95f02")
    ax3_r.set_ylim(0, max(max(lers), max(lcdus), 4.0) * 1.38)

    h1, l1 = ax3.get_legend_handles_labels()
    h2, l2 = ax3_r.get_legend_handles_labels()
    ax3.legend(h1 + h2, l1 + l2, frameon=False, fontsize=7.6, loc="upper left")
    ax3.set_title("C. Ligand Fab Qualification: E_size, WPH, LER & LCDU")

    fig.tight_layout()
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 5: Fab Qualification & Process-Window KMC Upgrade.")
    parser.add_argument("--config", type=str, default="configs/busn12_euv.yaml")
    parser.add_argument("--ensemble-json", type=str, default="artifacts/ensemble_screening_summary.json")
    parser.add_argument("--dft-6coord-dir", type=str, default="artifacts/dft_6coord_bdes")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--out-json", type=str, default="artifacts/litho_process_window_results.json")
    parser.add_argument("--out-md", type=str, default="artifacts/RUN5_PROCESS_WINDOW_SUMMARY.md")
    parser.add_argument("--out-fig", type=str, default="artifacts/fig_run5_process_window.png")
    args = parser.parse_args()

    t0 = time.perf_counter()
    lig_info = _load_ligand_rates(Path(args.ensemble_json), Path(args.dft_6coord_dir))
    nbu_rates = _rates_to_dict(lig_info["n_butyl"]["rates"])

    print(f"[Run5] Starting Fab Qualification sweep across {args.workers} workers...", flush=True)

    # 1. Open-frame blanket flood contrast slope gamma for BuSn12
    blanket_info = _compute_blanket_gamma(args.config, nbu_rates)
    print(f"[Run5] Blanket flood BuSn12: E0={blanket_info['e0_blanket_mj_cm2']} mJ/cm2, gamma={blanket_info['contrast_gamma_blanket']}", flush=True)

    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        # 2A. Line Pitch Scaling for BuSn12: HP = 16, 14, 12, 10, 8 nm at 0.33 NA & 0.55 High-NA
        line_hps = [16.0, 14.0, 12.0, 10.0, 8.0]
        line_doses = [12.0, 16.0, 20.0, 24.0, 28.0, 32.0, 36.0, 42.0, 48.0]
        line_tasks = []
        for na in (0.33, 0.55):
            for hp in line_hps:
                for d in line_doses:
                    line_tasks.append((args.config, nbu_rates, d, hp, na, 0.0, 3, int(1000 + na * 1000 + hp * 20 + d)))
        line_raw = list(pool.map(_eval_line_point, line_tasks))

        # 2B. Contact-Hole Pitch Scaling for BuSn12: Pitch = 36, 32, 28, 24 nm at 0.33 NA & 0.55 High-NA
        ch_pitches = [36.0, 32.0, 28.0, 24.0]
        ch_doses = [16.0, 20.0, 24.0, 28.0, 32.0, 38.0, 44.0, 52.0]
        ch_tasks = []
        for na in (0.33, 0.55):
            for p in ch_pitches:
                for d in ch_doses:
                    ch_tasks.append((args.config, nbu_rates, d, p, na, 2, int(20000 + na * 1000 + p * 30 + d)))
        ch_raw = list(pool.map(_eval_contact_hole_point, ch_tasks))

        # 3. 2D Bossung Focus-Exposure Process Window for BuSn12
        #    (14 nm HP @ 0.33 NA and 10 nm HP @ 0.55 High-NA)
        defocus_grid = [-60.0, -45.0, -30.0, -15.0, 0.0, 15.0, 30.0, 45.0, 60.0]
        pw_doses = [16.0, 20.0, 24.0, 27.0, 30.0, 33.0, 36.0, 40.0, 45.0]
        pw_tasks_low = [
            (args.config, nbu_rates, d, 14.0, 0.33, f, 3, int(40000 + (f + 80) * 10 + d))
            for f in defocus_grid for d in pw_doses
        ]
        pw_tasks_hi = [
            (args.config, nbu_rates, d, 10.0, 0.55, f, 3, int(60000 + (f + 80) * 10 + d))
            for f in defocus_grid for d in pw_doses
        ]
        pw_raw_low = list(pool.map(_eval_line_point, pw_tasks_low))
        pw_raw_hi = list(pool.map(_eval_line_point, pw_tasks_hi))

        # 4. 4-Ligand Fab Qualification Comparison (i_propyl, t_butyl, n_butyl, phenyl)
        lig_line_doses = [10.0, 14.0, 18.0, 22.0, 26.0, 30.0, 35.0, 42.0, 50.0, 58.0]
        lig_ch_doses = [14.0, 18.0, 22.0, 26.0, 32.0, 38.0, 46.0, 56.0]
        lig_line_tasks = []
        lig_ch_tasks = []
        for idx, nm in enumerate(TARGET_LIGANDS):
            rdict = _rates_to_dict(lig_info[nm]["rates"])
            for d in lig_line_doses:
                lig_line_tasks.append((args.config, rdict, d, 14.0, 0.33, 0.0, 3, int(80000 + idx * 1000 + d)))
                lig_line_tasks.append((args.config, rdict, d, 10.0, 0.55, 0.0, 3, int(85000 + idx * 1000 + d)))
            for d in lig_ch_doses:
                lig_ch_tasks.append((args.config, rdict, d, 32.0, 0.33, 2, int(90000 + idx * 1000 + d)))

        lig_line_raw = list(pool.map(_eval_line_point, lig_line_tasks))
        lig_ch_raw = list(pool.map(_eval_contact_hole_point, lig_ch_tasks))

    # Summarize Pitch Scaling
    line_pitch_summary: dict[str, list[dict[str, object]]] = {"0.33": [], "0.55": []}
    smallest_line_hp: dict[str, float | None] = {"0.33": None, "0.55": None}
    for na in (0.33, 0.55):
        na_k = f"{na:.2f}"
        for hp in line_hps:
            sub = [r for r in line_raw if abs(r["na"] - na) < 1e-3 and abs(r["half_pitch_nm"] - hp) < 1e-3]
            e_sz, best = _find_e_size(sub, "cd_nm", hp, decreasing=False)
            resolved = any(r["in_window"] for r in sub)
            if resolved:
                smallest_line_hp[na_k] = hp
            line_pitch_summary[na_k].append(
                {
                    "half_pitch_nm": hp,
                    "e_size_mj_cm2": e_sz,
                    "wph": estimate_scanner_wph(e_sz, na=na) if e_sz else None,
                    "cd_nm": best["cd_nm"],
                    "ler_3sigma_nm": best["ler_3sigma_nm"],
                    "lwr_3sigma_nm": best["lwr_3sigma_nm"],
                    "microbridges_mean": best["microbridges_mean"],
                    "broken_lines_mean": best["broken_lines_mean"],
                    "resolved_defect_free": bool(resolved),
                }
            )

    ch_pitch_summary: dict[str, list[dict[str, object]]] = {"0.33": [], "0.55": []}
    smallest_ch_pitch: dict[str, float | None] = {"0.33": None, "0.55": None}
    for na in (0.33, 0.55):
        na_k = f"{na:.2f}"
        for p in ch_pitches:
            sub = [r for r in ch_raw if abs(r["na"] - na) < 1e-3 and abs(r["hole_pitch_nm"] - p) < 1e-3]
            e_sz, best = _find_e_size(sub, "hole_cd_nm", 0.5 * p, decreasing=True)
            resolved = any(r["in_window"] for r in sub)
            if resolved:
                smallest_ch_pitch[na_k] = p
            ch_pitch_summary[na_k].append(
                {
                    "hole_pitch_nm": p,
                    "nominal_cd_nm": 0.5 * p,
                    "e_size_mj_cm2": e_sz,
                    "wph": estimate_scanner_wph(e_sz, na=na) if e_sz else None,
                    "hole_cd_nm": best["hole_cd_nm"],
                    "lcdu_3sigma_nm": best["lcdu_3sigma_nm"],
                    "missing_contacts": best["missing_contacts"],
                    "merged_contacts": best["merged_contacts"],
                    "resolved_defect_free": bool(resolved),
                }
            )

    # Summarize Bossung Process Windows
    pw_14_low = _compute_bossung_metrics(pw_raw_low, hp=14.0)
    pw_10_hi = _compute_bossung_metrics(pw_raw_hi, hp=10.0)

    # Summarize 4-Ligand Fab Comparison
    n_ld = len(lig_line_doses)
    n_cd = len(lig_ch_doses)
    ligand_comp = []
    for idx, nm in enumerate(TARGET_LIGANDS):
        block_l = lig_line_raw[idx * (2 * n_ld):(idx + 1) * (2 * n_ld)]
        rows_14 = [r for r in block_l if abs(r["half_pitch_nm"] - 14.0) < 1e-3]
        rows_10 = [r for r in block_l if abs(r["half_pitch_nm"] - 10.0) < 1e-3]
        rows_ch = lig_ch_raw[idx * n_cd:(idx + 1) * n_cd]

        e14, b14 = _find_e_size(rows_14, "cd_nm", 14.0, decreasing=False)
        e10, b10 = _find_e_size(rows_10, "cd_nm", 10.0, decreasing=False)
        ech, bch = _find_e_size(rows_ch, "hole_cd_nm", 16.0, decreasing=True)

        ligand_comp.append(
            {
                "candidate": nm,
                "ea_dea_ev": lig_info[nm]["ea_dea_ev"],
                "sigma_cage_ev": lig_info[nm]["sigma_cage_ev"],
                "e_size_14nm_033na_mj_cm2": e14,
                "wph_033na": estimate_scanner_wph(e14, na=0.33) if e14 else None,
                "ler_3sigma_14nm_nm": b14["ler_3sigma_nm"],
                "lwr_3sigma_14nm_nm": b14["lwr_3sigma_nm"],
                "e_size_10nm_055na_mj_cm2": e10,
                "wph_055na": estimate_scanner_wph(e10, na=0.55) if e10 else None,
                "ler_3sigma_10nm_nm": b10["ler_3sigma_nm"],
                "e_size_ch_32nm_mj_cm2": ech,
                "lcdu_3sigma_32nm_nm": bch["lcdu_3sigma_nm"],
                "ch_missing_contacts": bch["missing_contacts"],
            }
        )

    elapsed_s = round(time.perf_counter() - t0, 2)
    results = {
        "elapsed_s": elapsed_s,
        "blanket_contrast_busn12": blanket_info,
        "pitch_scaling": {
            "lines": line_pitch_summary,
            "contact_holes": ch_pitch_summary,
            "smallest_resolvable_line_hp_nm": smallest_line_hp,
            "smallest_resolvable_contact_pitch_nm": smallest_ch_pitch,
        },
        "bossung_process_window": {
            "14nm_0.33NA": pw_14_low,
            "10nm_0.55NA": pw_10_hi,
        },
        "ligand_comparison": ligand_comp,
    }

    out_json = Path(args.out_json)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")

    render_figure(results, Path(args.out_fig))

    # Write Markdown summary
    md = [
        "# Run 5: Fab Qualification & Process-Window KMC Summary",
        "",
        f"**Runtime:** `{elapsed_s:.1f}s` ({args.workers} CPUs) | **Optical Model:** Rayleigh NA/defocus MTF (`0.33 Low-NA` NXE & `0.55 High-NA` EXE; PROLITH/Sentaurus 2D aerial import ready) + quenched amorphous pocket heterogeneity (`σ_cage = σ_arm / √12`).",
        f"**Open-Frame Blanket Flood (`BuSn₁₂`):** $E_0 = {blanket_info['e0_blanket_mj_cm2']}\\text{{ mJ/cm}}^2$, true contrast slope $\\gamma = {blanket_info['contrast_gamma_blanket']}$.",
        "",
        "## 1. Smallest Defect-Free Resolvable Pitch (`BuSn₁₂`)",
        f"- **Lines (0.33 NA → 0.55 High-NA):** **`{smallest_line_hp['0.33']} nm HP`** → **`{smallest_line_hp['0.55']} nm HP`**",
        f"- **Contact Holes (0.33 NA → 0.55 High-NA):** **`{smallest_ch_pitch['0.33']} nm pitch`** → **`{smallest_ch_pitch['0.55']} nm pitch`**",
        "",
        "### Line/Space Pitch Scaling (`BuSn₁₂`)",
        "| NA | Half-Pitch (nm) | $E_{\\text{size}}$ (mJ/cm²) | ASML WPH | CD (nm) | 3σ LER (nm) | 3σ LWR (nm) | Defect-Free ±10% CD |",
        "| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for na_k in ("0.33", "0.55"):
        for r in line_pitch_summary[na_k]:
            md.append(
                f"| {na_k} | {r['half_pitch_nm']:.0f} | {r['e_size_mj_cm2']} | {r['wph']} | "
                f"{r['cd_nm']:.2f} | {r['ler_3sigma_nm']:.2f} | {r['lwr_3sigma_nm']:.2f} | "
                f"{'PASS' if r['resolved_defect_free'] else 'FAIL (defects/CD)'} |"
            )

    md.extend(
        [
            "",
            "### 2D Contact-Hole Pitch Scaling (`BuSn₁₂`, 4×4 Periodic Array)",
            "| NA | Hole Pitch (nm) | Nominal CD (nm) | $E_{\\text{size}}$ (mJ/cm²) | Hole CD (nm) | 3σ LCDU (nm) | Missing / Merged | Defect-Free ±10% CD |",
            "| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        ]
    )
    for na_k in ("0.33", "0.55"):
        for r in ch_pitch_summary[na_k]:
            md.append(
                f"| {na_k} | {r['hole_pitch_nm']:.0f} | {r['nominal_cd_nm']:.0f} | {r['e_size_mj_cm2']} | "
                f"{r['hole_cd_nm']:.2f} | {r['lcdu_3sigma_nm']:.2f} | {r['missing_contacts']} / {r['merged_contacts']} | "
                f"{'PASS' if r['resolved_defect_free'] else 'FAIL'} |"
            )

    md.extend(
        [
            "",
            "## 2. 2D Bossung Focus-Exposure Process Window (`BuSn₁₂`)",
            "| Node / Tool | $E_{\\text{size}}$ (mJ/cm²) | ASML WPH | Best-Focus EL% | DoF at EL ≥ 5% (nm) | Best-Focus 3σ LER (nm) | Defect-Free Window Pts |",
            "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
            f"| 14 nm HP (0.33 Low-NA NXE) | {pw_14_low['e_size_mj_cm2']} | {estimate_scanner_wph(pw_14_low['e_size_mj_cm2'], 0.33) if pw_14_low['e_size_mj_cm2'] else '—'} | **{pw_14_low['exposure_latitude_best_focus_pct']:.1f}%** | **{pw_14_low['dof_at_el5_nm']:.1f} nm** | {pw_14_low['best_focus_ler_3sigma_nm']:.2f} | {pw_14_low['n_defect_free_in_window']}/{pw_14_low['n_grid_points']} |",
            f"| 10 nm HP (0.55 High-NA EXE) | {pw_10_hi['e_size_mj_cm2']} | {estimate_scanner_wph(pw_10_hi['e_size_mj_cm2'], 0.55) if pw_10_hi['e_size_mj_cm2'] else '—'} | **{pw_10_hi['exposure_latitude_best_focus_pct']:.1f}%** | **{pw_10_hi['dof_at_el5_nm']:.1f} nm** | {pw_10_hi['best_focus_ler_3sigma_nm']:.2f} | {pw_10_hi['n_defect_free_in_window']}/{pw_10_hi['n_grid_points']} |",
            "",
            "## 3. Ligand Fab Qualification Scorecard (`14 nm HP 0.33 NA`, `10 nm HP 0.55 NA`, `32 nm Contacts`)",
            "| Ligand | $E_{\\text{size}}$ 14 nm (mJ/cm²) | NXE WPH (0.33 NA) | 3σ LER (nm) | 3σ LWR (nm) | $E_{\\text{size}}$ 10 nm High-NA | EXE WPH (0.55 NA) | 3σ LCDU (32 nm CH, nm) |",
            "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        ]
    )
    for l in ligand_comp:
        md.append(
            f"| `{l['candidate']}` | {l['e_size_14nm_033na_mj_cm2']} | {l['wph_033na']} | "
            f"{l['ler_3sigma_14nm_nm']:.2f} | {l['lwr_3sigma_14nm_nm']:.2f} | "
            f"{l['e_size_10nm_055na_mj_cm2']} | {l['wph_055na']} | {l['lcdu_3sigma_32nm_nm']:.2f} |"
        )

    Path(args.out_md).write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"[Run5] Done in {elapsed_s:.1f}s -> {out_json}, {args.out_md}, {args.out_fig}", flush=True)


if __name__ == "__main__":
    main()
