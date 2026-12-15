"""Gold-Standard Dielectric QM/MM Verification Gate (embers):
1. Computes & caches first-principles PBE0/def2-svp Meta-Lowdin MM partial charges for H2O, CO2,
   and relaxed BuSn12-OH (artifacts/dft_mm_charges_cache.json).
2. Verifies whole-cluster neutral MM shell eliminates the +6 V cut-boundary artifact
   (|cavity_potential_v| < 1.5 V across 8 amorphous pockets in a 64-cage film).
3. Verifies textbook solid-state dielectric physics on methyl_sn (8 pockets) AND the full
   198-atom BuSn12-OH cage:
     - VIP_qmmm < VIP_vacuum
     - VEA_qmmm > VEA_vacuum
     - (VIP_qmmm - VEA_qmmm) < (VIP_vacuum - VEA_vacuum)
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io import read as ase_read

from qmmm_engine.config import load_config
from qmmm_engine.core.film_builder import build_busn12_cluster, build_molecule_from_smiles, pack_amorphous_film
from qmmm_engine.core.potentials import (
    AnalyticalRepulsionCalculator,
    DEFAULT_DFT_CHARGE_CACHE,
    compute_dft_partial_charges,
)
from qmmm_engine.core.qmmm_oracle import QMMMOracle, partition_qmmm_region


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify whole-cluster neutral MM + C-PCM dielectric physics.")
    parser.add_argument("--config", type=str, default="configs/busn12_euv.yaml")
    parser.add_argument("--backend", type=str, default="auto", choices=["auto", "pyscf", "gpu4pyscf"])
    parser.add_argument("--eps", type=float, default=2.25)
    parser.add_argument("--n-pockets", type=int, default=8)
    parser.add_argument("--skip-full-cage", action="store_true")
    parser.add_argument("--out-json", type=str, default="artifacts/dielectric_qmmm_verification.json")
    args = parser.parse_args()

    t0 = time.perf_counter()
    cfg = load_config(args.config)
    cfg.qm_oracle.backend = args.backend
    cfg.qm_oracle.enable_pcm_screening = True
    cfg.qm_oracle.dielectric_eps = args.eps

    # 1. Calibrate & cache first-principles PBE0/def2-svp partial charges (H2O, CO2, and relaxed BuSn12-OH)
    cache_path = DEFAULT_DFT_CHARGE_CACHE
    h2o = build_molecule_from_smiles("O", seed=42)
    co2 = build_molecule_from_smiles("O=C=O", seed=43)
    q_h2o = compute_dft_partial_charges(h2o, roles=["h2o"] * len(h2o), species_key="h2o", cache_path=cache_path)
    q_co2 = compute_dft_partial_charges(co2, roles=["co2"] * len(co2), species_key="co2", cache_path=cache_path)
    print(f"[Charges] PBE0/def2-svp H2O={np.round(q_h2o, 3).tolist()} | CO2={np.round(q_co2, 3).tolist()}", flush=True)

    # Load MACE-relaxed BuSn12-OH cage if available for building the 64-cage film
    cluster_base, roles = build_busn12_cluster(include_counterions=True)
    xyz_oh = Path("artifacts/full_cage_gate01_cpu/relaxed_busn12_OH.xyz")
    if xyz_oh.exists():
        cage_oh = ase_read(xyz_oh)
        print(f"[Film] Loaded relaxed 198-atom BuSn12-OH from {xyz_oh}", flush=True)
    else:
        cage_oh = cluster_base

    if not args.skip_full_cage:
        q_cage = compute_dft_partial_charges(
            cage_oh,
            roles=roles if len(roles) == len(cage_oh) else None,
            species_key="busn12_OH",
            cache_path=cache_path,
        )
        print(f"[Charges] PBE0/def2-svp BuSn12-OH (198 atoms) cached -> {cache_path} (sum={q_cage.sum():.2e})", flush=True)

    # Pack 64-cage amorphous film & relax steric clashes
    film = pack_amorphous_film(
        cage_oh,
        roles,
        n_cages=64,
        target_density_g_cm3=cfg.system.target_density_g_cm3,
        h2o_fraction=cfg.system.ambient_h2o_fraction,
        co2_fraction=cfg.system.ambient_co2_fraction,
        seed=42,
    )
    from ase.optimize import FIRE
    film.atoms.calc = AnalyticalRepulsionCalculator()
    FIRE(film.atoms, logfile=None).run(fmax=0.6, steps=25)
    film.atoms.calc = None

    oracle = QMMMOracle(cfg.qm_oracle)
    print(f"[Verify] Backend={oracle.active_backend} | C-PCM eps={args.eps} | Film={len(film.atoms)} atoms", flush=True)

    # 2. Check cavity_potential_v across pockets & evaluate methyl_sn vertical IP/EA
    me_sn = build_molecule_from_smiles("C[Sn](O)(O)O", seed=42)
    pocket_ids = np.linspace(0, 63, args.n_pockets, dtype=int)
    me_pockets = []
    for cid in pocket_ids:
        part = partition_qmmm_region(
            film,
            center_angstrom=film.cage_centers_angstrom[int(cid)],
            qm_radius_angstrom=6.0,
            mm_cutoff_angstrom=18.0,
            mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
            target_cluster_id=int(cid),
        )
        part_me = partition_qmmm_region(
            film,
            center_angstrom=film.cage_centers_angstrom[int(cid)],
            qm_radius_angstrom=6.0,
            mm_cutoff_angstrom=18.0,
            mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
            target_cluster_id=int(cid),
        )
        part_me.qm_atoms = Atoms(
            symbols=me_sn.get_chemical_symbols(),
            positions=me_sn.get_positions() + film.cage_centers_angstrom[int(cid)],
        )
        ipea = oracle.compute_vertical_ip_ea(part_me, method_override="PBE0", basis_override="def2-svp", use_density_fit=True)
        rec = {
            "cage_id": int(cid),
            "n_mm_charges": int(len(part.mm_charges_e)),
            "mm_net_charge": round(float(np.sum(part.mm_charges_e)), 10),
            "cavity_potential_v": round(part.cavity_potential_v, 4),
            "vip_vacuum_ev": round(ipea["vip_vacuum_ev"], 4),
            "vip_qmmm_ev": round(ipea["vip_qmmm_ev"], 4),
            "vip_shift_ev": round(ipea["vip_qmmm_ev"] - ipea["vip_vacuum_ev"], 4),
            "vea_vacuum_ev": round(ipea["vea_vacuum_ev"], 4),
            "vea_qmmm_ev": round(ipea["vea_qmmm_ev"], 4),
            "vea_shift_ev": round(ipea["vea_qmmm_ev"] - ipea["vea_vacuum_ev"], 4),
            "gap_vacuum_ev": round(ipea["gap_vacuum_ev"], 4),
            "gap_qmmm_ev": round(ipea["gap_qmmm_ev"], 4),
            "gap_renorm_ev": round(ipea["gap_qmmm_ev"] - ipea["gap_vacuum_ev"], 4),
        }
        me_pockets.append(rec)
        print(
            f"[methyl_sn:cage {cid:2d}] V_cav={rec['cavity_potential_v']:+.3f} V | "
            f"VIP {rec['vip_vacuum_ev']:.2f}->{rec['vip_qmmm_ev']:.2f} ({rec['vip_shift_ev']:+.2f}) | "
            f"VEA {rec['vea_vacuum_ev']:+.2f}->{rec['vea_qmmm_ev']:+.2f} ({rec['vea_shift_ev']:+.2f}) | "
            f"Gap {rec['gap_vacuum_ev']:.2f}->{rec['gap_qmmm_ev']:.2f} eV",
            flush=True,
        )

    v_cavs = [p["cavity_potential_v"] for p in me_pockets]
    me_summary = {
        "n_pockets": len(me_pockets),
        "cavity_potential_mean_v": round(float(np.mean(v_cavs)), 4),
        "cavity_potential_max_abs_v": round(float(np.max(np.abs(v_cavs))), 4),
        "vip_vacuum_ev": me_pockets[0]["vip_vacuum_ev"],
        "vip_qmmm_mean_ev": round(float(np.mean([p["vip_qmmm_ev"] for p in me_pockets])), 4),
        "vip_shift_mean_ev": round(float(np.mean([p["vip_shift_ev"] for p in me_pockets])), 4),
        "vea_vacuum_ev": me_pockets[0]["vea_vacuum_ev"],
        "vea_qmmm_mean_ev": round(float(np.mean([p["vea_qmmm_ev"] for p in me_pockets])), 4),
        "vea_shift_mean_ev": round(float(np.mean([p["vea_shift_ev"] for p in me_pockets])), 4),
        "gap_vacuum_ev": me_pockets[0]["gap_vacuum_ev"],
        "gap_qmmm_mean_ev": round(float(np.mean([p["gap_qmmm_ev"] for p in me_pockets])), 4),
        "gap_renorm_mean_ev": round(float(np.mean([p["gap_renorm_ev"] for p in me_pockets])), 4),
        "gate_pass": {
            "cavity_potential_lt_1p5v": bool(float(np.max(np.abs(v_cavs))) < 1.5),
            "vip_lowered": bool(float(np.mean([p["vip_shift_ev"] for p in me_pockets])) < -0.5),
            "vea_raised": bool(float(np.mean([p["vea_shift_ev"] for p in me_pockets])) > 0.5),
            "gap_narrowed": bool(float(np.mean([p["gap_renorm_ev"] for p in me_pockets])) < -1.0),
        },
        "pockets": me_pockets,
    }

    # 3. Full 198-atom BuSn12-OH cage vertical IP/EA verification
    full_cage_res = None
    if not args.skip_full_cage:
        part_oh = partition_qmmm_region(
            film,
            center_angstrom=film.cage_centers_angstrom[0],
            qm_radius_angstrom=cfg.qm_oracle.qm_radius_angstrom,
            mm_cutoff_angstrom=18.0,
            mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
            target_cluster_id=0,
        )
        print(
            f"[FullCage:OH] Running 198-atom VIP/VEA | MM={len(part_oh.mm_charges_e)} whole-cage atoms "
            f"| V_cav={part_oh.cavity_potential_v:+.4f} V | C-PCM eps={args.eps}...",
            flush=True,
        )
        ipea_oh = oracle.compute_vertical_ip_ea(
            part_oh, method_override="PBE0", basis_override="def2-svp", use_density_fit=True
        )
        full_cage_res = {
            "variant": "OH",
            "n_qm_atoms": int(len(part_oh.qm_atoms)),
            "n_mm_charges": int(len(part_oh.mm_charges_e)),
            "cavity_potential_v": round(part_oh.cavity_potential_v, 4),
            "vip_vacuum_ev": round(ipea_oh["vip_vacuum_ev"], 4),
            "vip_qmmm_ev": round(ipea_oh["vip_qmmm_ev"], 4),
            "vip_shift_ev": round(ipea_oh["vip_qmmm_ev"] - ipea_oh["vip_vacuum_ev"], 4),
            "vea_vacuum_ev": round(ipea_oh["vea_vacuum_ev"], 4),
            "vea_qmmm_ev": round(ipea_oh["vea_qmmm_ev"], 4),
            "vea_shift_ev": round(ipea_oh["vea_qmmm_ev"] - ipea_oh["vea_vacuum_ev"], 4),
            "gap_vacuum_ev": round(ipea_oh["gap_vacuum_ev"], 4),
            "gap_qmmm_ev": round(ipea_oh["gap_qmmm_ev"], 4),
            "gap_renorm_ev": round(ipea_oh["gap_qmmm_ev"] - ipea_oh["gap_vacuum_ev"], 4),
            "gate_pass": {
                "cavity_potential_lt_1p5v": bool(abs(part_oh.cavity_potential_v) < 1.5),
                "vip_lowered": bool(ipea_oh["vip_qmmm_ev"] < ipea_oh["vip_vacuum_ev"]),
                "vea_raised": bool(ipea_oh["vea_qmmm_ev"] > ipea_oh["vea_vacuum_ev"]),
                "gap_narrowed": bool(ipea_oh["gap_qmmm_ev"] < ipea_oh["gap_vacuum_ev"]),
            },
        }
        print(
            f"[FullCage:OH] DONE | V_cav={full_cage_res['cavity_potential_v']:+.3f} V | "
            f"VIP {full_cage_res['vip_vacuum_ev']:.2f}->{full_cage_res['vip_qmmm_ev']:.2f} ({full_cage_res['vip_shift_ev']:+.2f} eV) | "
            f"VEA {full_cage_res['vea_vacuum_ev']:+.2f}->{full_cage_res['vea_qmmm_ev']:+.2f} ({full_cage_res['vea_shift_ev']:+.2f} eV) | "
            f"Gap {full_cage_res['gap_vacuum_ev']:.2f}->{full_cage_res['gap_qmmm_ev']:.2f} eV",
            flush=True,
        )

    out = {
        "backend": oracle.active_backend,
        "dielectric_eps": args.eps,
        "dft_charge_cache": str(cache_path),
        "methyl_sn_8pockets": me_summary,
        "full_cage_busn12_oh": full_cage_res,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[Verify] Saved -> {args.out_json} ({out['elapsed_s']:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
