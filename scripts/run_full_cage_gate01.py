"""Run 3 (Flagship Gate 0/1): Full ~198-210 atom [(BuSn)12O14(OH)6]X2 cage optimization (MACE)
and PBE0/def2-svp Vacuum vs. 64-Cage Amorphous Solid-Film QM/MM across counterions
(OH-, OAc-, OTf-) and ambient H2O/CO2.
"""

from __future__ import annotations

import argparse
import gc
import json
import time
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io import read as ase_read, write as ase_write
from ase.optimize import LBFGS

from qmmm_engine.config import load_config
from qmmm_engine.core.film_builder import build_busn12_cluster, build_molecule_from_smiles, pack_amorphous_film
from qmmm_engine.core.potentials import AnalyticalRepulsionCalculator
from qmmm_engine.core.qmmm_oracle import HARTREE_TO_EV, QMMMOracle, QMMMPartition, partition_qmmm_region


VARIANTS: list[dict[str, object]] = [
    {"name": "OH", "counterion_smiles": "[OH-]", "add_ambient_qm": False, "label": "[(BuSn)12O14(OH)6](OH)2"},
    {"name": "OAc", "counterion_smiles": "CC(=O)[O-]", "add_ambient_qm": False, "label": "[(BuSn)12O14(OH)6](OAc)2"},
    {"name": "OTf", "counterion_smiles": "O=S(=O)([O-])C(F)(F)F", "add_ambient_qm": False, "label": "[(BuSn)12O14(OH)6](OTf)2"},
    {"name": "OH_H2O_CO2", "counterion_smiles": "[OH-]", "add_ambient_qm": True, "label": "[(BuSn)12O14(OH)6](OH)2 + H2O/CO2"},
]


def build_busn12_with_counterion(
    counterion_smiles: str,
    add_ambient_qm: bool = False,
    seed: int = 42,
) -> tuple[Atoms, list[str]]:
    """Build full [(BuSn)12O14(OH)6]X2 cage with specified monoanionic counterion X-
    and optional adjacent H2O + CO2 molecules in the QM region.
    """
    core, roles = build_busn12_cluster(include_counterions=False)
    pos = core.get_positions() - core.get_positions().mean(axis=0)
    syms = list(core.get_chemical_symbols())
    pos_list = [p.copy() for p in pos]
    role_list = list(roles)

    ci = build_molecule_from_smiles(counterion_smiles, seed=seed)
    ci_syms = ci.get_chemical_symbols()
    ci_pos = ci.get_positions() - ci.get_positions().mean(axis=0)
    # Orient negatively charged O atom toward the axial pole of the Sn12 cage
    o_indices = [i for i, s in enumerate(ci_syms) if s == "O"]
    anchor_o = ci_pos[o_indices[0]] if o_indices else np.zeros(3)

    for z_sign in (+1.0, -1.0):
        shifted_ci = ci_pos - anchor_o
        # Shift so the entire counterion lies outward from z=0 along z_sign (collision-free)
        if z_sign > 0:
            z_min = float(np.min(shifted_ci[:, 2]))
            shifted_ci = shifted_ci + np.array([0.0, 0.0, -z_min])
        else:
            shifted_ci = shifted_ci * np.array([1.0, 1.0, -1.0])
            z_max = float(np.max(shifted_ci[:, 2]))
            shifted_ci = shifted_ci + np.array([0.0, 0.0, -z_max])
        if counterion_smiles == "[OH-]":
            z_offset = 4.65
        elif "F" in counterion_smiles:
            z_offset = 6.60
        else:
            z_offset = 5.80
        shifted_ci = shifted_ci + np.array([0.0, 0.0, z_sign * z_offset])
        syms.extend(ci_syms)
        pos_list.extend([p for p in shifted_ci])
        role_list.extend(["counterion"] * len(ci_syms))

    if add_ambient_qm:
        # Place 1 H2O and 1 CO2 near equatorial pocket rim (collision-free, ~6.8 A radial distance)
        h2o = build_molecule_from_smiles("O", seed=seed + 11)
        h2o_pos = h2o.get_positions() + np.array([6.8, 1.5, 2.2])
        syms.extend(h2o.get_chemical_symbols())
        pos_list.extend([p for p in h2o_pos])
        role_list.extend(["h2o"] * len(h2o))

        co2 = build_molecule_from_smiles("O=C=O", seed=seed + 17)
        co2_pos = co2.get_positions() + np.array([-6.8, -1.5, -2.2])
        syms.extend(co2.get_chemical_symbols())
        pos_list.extend([p for p in co2_pos])
        role_list.extend(["co2"] * len(co2))

    atoms = Atoms(symbols=syms, positions=np.array(pos_list, dtype=float))
    atoms.center(vacuum=8.0)
    return atoms, role_list


def relax_cage_geometry(atoms: Atoms, variant_name: str, max_steps: int = 50, fmax: float = 0.08) -> tuple[Atoms, str]:
    """Optimize full BuSn12 cage via MACE-MP (with safe fallback to AnalyticalRepulsionCalculator)."""
    relaxed = atoms.copy()
    relaxed.pbc = False
    backend_used = "analytical_fallback"
    try:
        import torch
        from mace.calculators import mace_mp
        device = "cuda" if torch.cuda.is_available() else "cpu"
        print(f"[FullCage:{variant_name}] Relaxing {len(relaxed)} atoms with MACE-MP on {device}...", flush=True)
        calc = mace_mp(model="medium", default_dtype="float32", device=device)
        relaxed.calc = calc
        opt = LBFGS(relaxed, logfile=None)
        opt.run(fmax=fmax, steps=max_steps)
        backend_used = f"mace_mp({device})"
        print(f"[FullCage:{variant_name}] MACE relaxation complete (E={relaxed.get_potential_energy():.3f} eV).", flush=True)
        relaxed.calc = None
        del calc
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    except Exception as exc:
        print(f"[FullCage:{variant_name}] MACE unavailable ({exc}); using AnalyticalRepulsionCalculator.", flush=True)
        relaxed.calc = AnalyticalRepulsionCalculator()
        opt = LBFGS(relaxed, logfile=None)
        opt.run(fmax=0.2, steps=30)
    relaxed.calc = None
    return relaxed, backend_used


def find_one_equatorial_butyl_arm(atoms: Atoms, roles: list[str]) -> tuple[int, list[int]]:
    """Find an equatorial Sn atom and its entire 13-atom n-butyl (-C4H9) ligand."""
    pos = atoms.get_positions()
    center = pos.mean(axis=0)
    syms = atoms.get_chemical_symbols()

    sn_indices = [i for i, r in enumerate(roles) if r == "core_sn"]
    # Pick Sn closest to equatorial plane (smallest |z - z_center|)
    sn_idx = min(sn_indices, key=lambda i: abs(pos[i, 2] - center[2]))

    c_nbrs = [
        i for i, s in enumerate(syms)
        if s == "C" and roles[i] == "ligand_c" and np.linalg.norm(pos[i] - pos[sn_idx]) < 2.6
    ]
    if not c_nbrs:
        raise ValueError("No equatorial Sn-C butyl bond found on BuSn12 cage.")
    c0 = min(c_nbrs, key=lambda i: np.linalg.norm(pos[i] - pos[sn_idx]))

    visited = {c0}
    queue = [c0]
    while queue:
        curr = queue.pop(0)
        for j, s in enumerate(syms):
            if j == sn_idx or j in visited or roles[j] not in ("ligand_c", "ligand_h"):
                continue
            cutoff = 1.85 if s == "C" else 1.35
            if np.linalg.norm(pos[j] - pos[curr]) < cutoff:
                visited.add(j)
                queue.append(j)
    return sn_idx, [c0] + sorted(i for i in visited if i != c0)


def run_variant(
    variant: dict[str, object],
    cfg,
    oracle: QMMMOracle,
    method: str,
    basis: str,
    n_cages_film: int,
    max_opt_steps: int,
    out_dir: Path,
    seed: int,
    dielectric_eps: float | None = 2.3,
) -> dict[str, object]:
    vname = str(variant["name"])
    t0 = time.perf_counter()

    cage, roles = build_busn12_with_counterion(
        str(variant["counterion_smiles"]),
        add_ambient_qm=bool(variant["add_ambient_qm"]),
        seed=seed,
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    xyz_path = out_dir / f"relaxed_busn12_{vname}.xyz"
    if xyz_path.exists():
        cage_opt = ase_read(xyz_path)
        opt_backend = "cached_mace_mp"
        print(f"[FullCage:{vname}] Loaded cached relaxed geometry -> {xyz_path}", flush=True)
    else:
        cage_opt, opt_backend = relax_cage_geometry(cage, vname, max_steps=max_opt_steps)
        ase_write(xyz_path, cage_opt)

    # Pack into 64-cage solid film with matching density + steric clash relaxation
    film = pack_amorphous_film(
        cage_opt,
        roles,
        n_cages=n_cages_film,
        target_density_g_cm3=cfg.system.target_density_g_cm3,
        h2o_fraction=cfg.system.ambient_h2o_fraction,
        co2_fraction=cfg.system.ambient_co2_fraction,
        seed=seed,
    )
    from ase.optimize import FIRE
    film.atoms.calc = AnalyticalRepulsionCalculator()
    FIRE(film.atoms, logfile=None).run(fmax=0.6, steps=25)
    film.atoms.calc = None
    part = partition_qmmm_region(
        film,
        center_angstrom=film.cage_centers_angstrom[0],
        qm_radius_angstrom=cfg.qm_oracle.qm_radius_angstrom,
        mm_cutoff_angstrom=cfg.qm_oracle.mm_cutoff_angstrom,
        mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
        target_cluster_id=0,
    )
    # Keep exact whole-cage QM atoms (excluding any extra random interstitials unless variant requested them)
    c0_mask = film.cluster_ids == 0
    c0_indices = np.where(c0_mask)[0]
    if len(c0_indices) != len(part.qm_atoms):
        # Rebuild clean partition with exact cluster 0 in QM and everything else within cutoff in MM
        part = partition_qmmm_region(
            film,
            center_angstrom=film.cage_centers_angstrom[0],
            qm_radius_angstrom=1.0,
            mm_cutoff_angstrom=cfg.qm_oracle.mm_cutoff_angstrom,
            mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
            target_cluster_id=0,
        )

    print(
        f"[FullCage:{vname}] QM atoms={len(part.qm_atoms)} | MM charges={len(part.mm_coords_angstrom)} "
        f"| V_cav={part.cavity_potential_v:+.4f} V | Film={len(film.atoms)} atoms ({film.density_g_cm3:.2f} g/cm3) "
        f"| backend={oracle.active_backend} | {method}/{basis} (RI-DF, C-PCM eps={dielectric_eps})",
        flush=True,
    )

    ckpt_path = out_dir / f"full_cage_{vname}_ckpt.json"
    ckpt: dict[str, dict] = {}
    if ckpt_path.exists():
        try:
            ckpt = json.loads(ckpt_path.read_text(encoding="utf-8"))
            print(f"[FullCage:{vname}] Loaded checkpoint ({sorted(ckpt.keys())}) -> {ckpt_path}", flush=True)
        except Exception:
            ckpt = {}

    def _save_ckpt() -> None:
        ckpt_path.write_text(json.dumps(ckpt, indent=2), encoding="utf-8")

    def _eval_cached(key: str, step_part: QMMMPartition, charge: int, spin: int) -> dict[str, object]:
        if key in ckpt:
            print(f"[FullCage:{vname}] Reusing cached stage '{key}'", flush=True)
            return ckpt[key]
        r = oracle.evaluate_embedded(
            step_part,
            charge=charge,
            spin=spin,
            basis_override=basis,
            method_override=method,
            use_density_fit=True,
            dielectric_eps=dielectric_eps,
        )
        rec = {
            "qm_energy_hartree": r.qm_energy_hartree,
            "qmmm_energy_hartree": r.qmmm_energy_hartree,
            "env_shift_ev": r.env_shift_ev,
            "converged": r.converged,
            "homo_lumo_gap_ev": r.homo_lumo_gap_ev,
        }
        ckpt[key] = rec
        _save_ckpt()
        return rec

    # 1. Full-cage Neutral (0), Photoionized (+1), and Electron-Attached (-1) in Vacuum vs. 64-Cage Film
    res_0 = _eval_cached("neutral", part, charge=0, spin=0)
    print(
        f"[FullCage:{vname}] Neutral(0): E_vac={res_0['qm_energy_hartree']:.6f} Ha | "
        f"E_qmmm={res_0['qmmm_energy_hartree']:.6f} Ha | shift={res_0['env_shift_ev']:+.4f} eV | gap={res_0['homo_lumo_gap_ev']} eV",
        flush=True,
    )
    res_p = _eval_cached("cation", part, charge=+1, spin=1)
    print(
        f"[FullCage:{vname}] Cation(+1): E_vac={res_p['qm_energy_hartree']:.6f} Ha | "
        f"E_qmmm={res_p['qmmm_energy_hartree']:.6f} Ha | shift={res_p['env_shift_ev']:+.4f} eV",
        flush=True,
    )
    res_m = _eval_cached("anion", part, charge=-1, spin=1)
    print(
        f"[FullCage:{vname}] Anion(-1):  E_vac={res_m['qm_energy_hartree']:.6f} Ha | "
        f"E_qmmm={res_m['qmmm_energy_hartree']:.6f} Ha | shift={res_m['env_shift_ev']:+.4f} eV",
        flush=True,
    )

    vip_vac = (res_p["qm_energy_hartree"] - res_0["qm_energy_hartree"]) * HARTREE_TO_EV
    vip_qmmm = (res_p["qmmm_energy_hartree"] - res_0["qmmm_energy_hartree"]) * HARTREE_TO_EV
    vea_vac = (res_0["qm_energy_hartree"] - res_m["qm_energy_hartree"]) * HARTREE_TO_EV
    vea_qmmm = (res_0["qmmm_energy_hartree"] - res_m["qmmm_energy_hartree"]) * HARTREE_TO_EV

    # 2. Full-cage equatorial Sn-C(butyl) stretch in +1 (hole) and -1 (DEA) states
    qm_roles = [film.roles[int(i)] for i in part.qm_indices]
    sn_idx, leaving = find_one_equatorial_butyl_arm(part.qm_atoms, qm_roles)
    print(f"[FullCage:{vname}] Stretching equatorial Sn({sn_idx})-Butyl({len(leaving)} atoms)...", flush=True)

    def _stretch_scan(tag: str, charge: int, spin: int, e_vac_0: float, e_qmmm_0: float) -> dict[str, object]:
        base_atoms = part.qm_atoms.copy()
        pos0 = base_atoms.get_positions()
        bond_vec = pos0[leaving[0]] - pos0[sn_idx]
        r0 = float(np.linalg.norm(bond_vec))
        u = bond_vec / max(r0, 1e-8)

        vac_e = [e_vac_0]
        qmmm_e = [e_qmmm_0]
        lengths = [round(r0, 3)]
        for delta in (0.8, 1.8):
            shifted = base_atoms.copy()
            s_pos = shifted.get_positions()
            for idx in leaving:
                s_pos[idx] += delta * u
            shifted.set_positions(s_pos)
            sp = QMMMPartition(
                qm_atoms=shifted,
                qm_indices=part.qm_indices,
                mm_coords_angstrom=part.mm_coords_angstrom,
                mm_charges_e=part.mm_charges_e,
                mm_radii_angstrom=part.mm_radii_angstrom,
                center_angstrom=part.center_angstrom,
            )
            r = _eval_cached(f"{tag}_{delta:.1f}", sp, charge=charge, spin=spin)
            vac_e.append(r["qm_energy_hartree"])
            qmmm_e.append(r["qmmm_energy_hartree"])
            lengths.append(round(r0 + delta, 3))
            print(
                f"[FullCage:{vname}] {tag} +{delta:.1f}A: dE_vac={(r['qm_energy_hartree']-e_vac_0)*HARTREE_TO_EV:+.4f} eV | "
                f"dE_qmmm={(r['qmmm_energy_hartree']-e_qmmm_0)*HARTREE_TO_EV:+.4f} eV",
                flush=True,
            )

        vac_rel = [(e - vac_e[0]) * HARTREE_TO_EV for e in vac_e]
        qmmm_rel = [(e - qmmm_e[0]) * HARTREE_TO_EV for e in qmmm_e]
        return {
            "bond_lengths_a": lengths,
            "vacuum_rel_ev": [round(v, 4) for v in vac_rel],
            "qmmm_rel_ev": [round(v, 4) for v in qmmm_rel],
            "barrier_vacuum_ev": round(max(vac_rel), 4),
            "barrier_qmmm_ev": round(max(qmmm_rel), 4),
            "env_barrier_shift_ev": round(max(qmmm_rel) - max(vac_rel), 4),
            "delta_e_vac_ev": round(vac_rel[-1], 4),
            "delta_e_qmmm_ev": round(qmmm_rel[-1], 4),
            "env_delta_e_shift_ev": round(qmmm_rel[-1] - vac_rel[-1], 4),
        }

    hole_scan = _stretch_scan("hole", +1, 1, res_p["qm_energy_hartree"], res_p["qmmm_energy_hartree"])
    dea_scan = _stretch_scan("dea", -1, 1, res_m["qm_energy_hartree"], res_m["qmmm_energy_hartree"])

    result = {
        "variant": vname,
        "label": variant["label"],
        "counterion_smiles": variant["counterion_smiles"],
        "add_ambient_qm": variant["add_ambient_qm"],
        "opt_backend": opt_backend,
        "qm_backend": oracle.active_backend,
        "method": method,
        "basis": basis,
        "n_qm_atoms": int(len(part.qm_atoms)),
        "n_mm_charges": int(len(part.mm_coords_angstrom)),
        "cavity_potential_v": part.cavity_potential_v,
        "dielectric_eps": dielectric_eps,
        "n_film_atoms": int(len(film.atoms)),
        "film_density_g_cm3": round(film.density_g_cm3, 3),
        "converged": {"neutral": res_0["converged"], "cation": res_p["converged"], "anion": res_m["converged"]},
        "homo_lumo_gap_qmmm_ev": round(res_0["homo_lumo_gap_ev"], 4) if res_0["homo_lumo_gap_ev"] is not None else None,
        "vip_vacuum_ev": round(vip_vac, 4),
        "vip_qmmm_ev": round(vip_qmmm, 4),
        "vip_env_shift_ev": round(vip_qmmm - vip_vac, 4),
        "vea_vacuum_ev": round(vea_vac, 4),
        "vea_qmmm_ev": round(vea_qmmm, 4),
        "vea_env_shift_ev": round(vea_qmmm - vea_vac, 4),
        "hole_sn_c_scan": hole_scan,
        "dea_sn_c_scan": dea_scan,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }

    out_json = out_dir / f"full_cage_{vname}.json"
    out_json.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(f"[FullCage:{vname}] Saved -> {out_json} (total {result['elapsed_s']:.1f}s)", flush=True)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 3: Full 198-210 atom BuSn12 cage Gate 0/1 study.")
    parser.add_argument("--config", type=str, default="configs/busn12_euv.yaml")
    parser.add_argument("--method", type=str, default="PBE0")
    parser.add_argument("--basis", type=str, default="def2-svp")
    parser.add_argument("--backend", type=str, default="auto", choices=["auto", "pyscf", "gpu4pyscf"])
    parser.add_argument("--variant-index", type=int, default=-1, help="0=OH, 1=OAc, 2=OTf, 3=OH_H2O_CO2; -1=all")
    parser.add_argument("--n-cages-film", type=int, default=64)
    parser.add_argument("--max-opt-steps", type=int, default=50)
    parser.add_argument("--dielectric-eps", type=float, default=2.25, help="Optical dielectric eps for C-PCM + ECC screening (<=1 disables).")
    parser.add_argument("--out-dir", type=str, default="artifacts/full_cage_gate01")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    cfg = load_config(args.config)
    cfg.qm_oracle.backend = args.backend
    oracle = QMMMOracle(cfg.qm_oracle)

    targets = [VARIANTS[args.variant_index]] if args.variant_index >= 0 else VARIANTS
    out_dir = Path(args.out_dir)

    for v in targets:
        run_variant(
            variant=v,
            cfg=cfg,
            oracle=oracle,
            method=args.method,
            basis=args.basis,
            n_cages_film=args.n_cages_film,
            max_opt_steps=args.max_opt_steps,
            out_dir=out_dir,
            seed=args.seed,
            dielectric_eps=args.dielectric_eps if args.dielectric_eps > 1.0 else None,
        )


if __name__ == "__main__":
    main()
