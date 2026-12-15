"""Fast Solid-Film Ligand Screener: computes condensed-phase QM/MM VEA & Sn-C cleavage
profiles across candidate resist ligands without waiting for MACE retraining.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
import numpy as np
from ase import Atoms

from qmmm_engine.config import load_config
from qmmm_engine.core.film_builder import build_busn12_cluster, build_molecule_from_smiles, pack_amorphous_film
from qmmm_engine.core.qmmm_oracle import QMMMOracle, QMMMPartition, partition_qmmm_region


DEFAULT_CANDIDATES = {
    "methyl_sn": "C[Sn](O)(O)O",
    "ethyl_sn": "CC[Sn](O)(O)O",
    "allyl_sn": "C=CC[Sn](O)(O)O",
}


def find_sn_carbon_leaving_group(atoms: Atoms) -> tuple[int, list[int]]:
    """Identify the Sn atom and all atoms belonging to the attached organic substituent."""
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    sn_idx = syms.index("Sn")

    # Find carbon bonded to Sn
    c_nbrs = [
        i for i, s in enumerate(syms)
        if s == "C" and np.linalg.norm(pos[i] - pos[sn_idx]) < 2.6
    ]
    if not c_nbrs:
        raise ValueError("No Sn-C bond found in candidate molecule.")
    c0 = c_nbrs[0]

    # BFS from c0 without crossing back through sn_idx to collect the entire leaving alkyl/allyl group
    visited = {c0}
    queue = [c0]
    while queue:
        curr = queue.pop(0)
        for j, s in enumerate(syms):
            if j == sn_idx or j in visited:
                continue
            cutoff = 1.85 if s in ("C", "O") else 1.35
            if np.linalg.norm(pos[j] - pos[curr]) < cutoff:
                visited.add(j)
                queue.append(j)
    return sn_idx, [c0] + sorted(i for i in visited if i != c0)


def main() -> None:
    parser = argparse.ArgumentParser(description="Screen candidate EUV resist ligands inside solid-film QM/MM.")
    parser.add_argument("--config", type=str, default="configs/busn12_euv.yaml")
    parser.add_argument("--method", type=str, default="PBE0", help="DFT functional (use HF for fast CPU smoke).")
    parser.add_argument("--basis", type=str, default="def2-svp")
    parser.add_argument(
        "--backend",
        type=str,
        default="auto",
        choices=["auto", "pyscf", "gpu4pyscf"],
        help="QM backend ('auto' uses gpu4pyscf if a CUDA GPU is visible, else pyscf CPU).",
    )
    parser.add_argument("--out", type=str, default="artifacts/ligand_screening_results.json")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    cfg = load_config(args.config)
    cfg.qm_oracle.backend = args.backend
    cluster, roles = build_busn12_cluster(include_counterions=True)
    film = pack_amorphous_film(
        cluster,
        roles,
        n_cages=8,
        target_density_g_cm3=cfg.system.target_density_g_cm3,
        seed=args.seed,
    )
    base_part = partition_qmmm_region(
        film,
        center_angstrom=film.cage_centers_angstrom[0],
        qm_radius_angstrom=4.5,
        mm_cutoff_angstrom=14.0,
        mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
    )
    oracle = QMMMOracle(cfg.qm_oracle)
    print(
        f"[Screener] method={args.method} basis={args.basis} backend={oracle.active_backend} "
        f"mm_charges={len(base_part.mm_coords_angstrom)}",
        flush=True,
    )

    results = []
    t_all = time.perf_counter()
    for name, smiles in DEFAULT_CANDIDATES.items():
        t0 = time.perf_counter()
        print(f"[Screener] Running {name} ({smiles})...", flush=True)
        cand = build_molecule_from_smiles(smiles, seed=args.seed)
        cand_atoms = Atoms(
            symbols=cand.get_chemical_symbols(),
            positions=cand.get_positions() + film.cage_centers_angstrom[0],
        )
        part = QMMMPartition(
            qm_atoms=cand_atoms,
            qm_indices=base_part.qm_indices,
            mm_coords_angstrom=base_part.mm_coords_angstrom,
            mm_charges_e=base_part.mm_charges_e,
            mm_radii_angstrom=base_part.mm_radii_angstrom,
            center_angstrom=base_part.center_angstrom,
        )
        ip_ea = oracle.compute_vertical_ip_ea(part, basis_override=args.basis, method_override=args.method)
        sn_idx, leaving = find_sn_carbon_leaving_group(cand_atoms)
        scan_dea = oracle.scan_bond_cleavage(
            part,
            anchor_idx=sn_idx,
            leaving_group_indices=leaving,
            charge=-1,
            spin=1,
            stretch_distances_angstrom=(0.0, 0.8, 1.8),
            basis_override=args.basis,
            method_override=args.method,
        )
        elapsed_s = round(time.perf_counter() - t0, 2)
        entry = {
            "candidate": name,
            "smiles": smiles,
            "method": args.method,
            "basis": args.basis,
            "backend": oracle.active_backend,
            "vip_vacuum_ev": round(ip_ea["vip_vacuum_ev"], 3),
            "vip_qmmm_ev": round(ip_ea["vip_qmmm_ev"], 3),
            "vea_vacuum_ev": round(ip_ea["vea_vacuum_ev"], 3),
            "vea_qmmm_ev": round(ip_ea["vea_qmmm_ev"], 3),
            "dea_barrier_vac_ev": scan_dea["barrier_vacuum_ev"],
            "dea_barrier_qmmm_ev": scan_dea["barrier_qmmm_ev"],
            "dea_delta_e_vac_ev": scan_dea["dissociation_delta_e_vac_ev"],
            "dea_delta_e_qmmm_ev": scan_dea["dissociation_delta_e_qmmm_ev"],
            "env_delta_e_shift_ev": scan_dea["environment_delta_e_shift_ev"],
            "elapsed_s": elapsed_s,
        }
        results.append(entry)
        print(
            f"[Screener] Finished {name} in {elapsed_s:.1f}s | "
            f"VEA(qmmm)={entry['vea_qmmm_ev']:+.3f} eV | "
            f"DEA_dE(qmmm)={entry['dea_delta_e_qmmm_ev']:+.4f} eV",
            flush=True,
        )

    # Lower DEA cleavage barrier and more negative dissociation delta-E = higher sensitivity
    results.sort(key=lambda r: (r["dea_barrier_qmmm_ev"], r["dea_delta_e_qmmm_ev"]))
    print(f"[Screener] Total wall time: {time.perf_counter() - t_all:.1f}s", flush=True)
    print(json.dumps(results, indent=2), flush=True)

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
