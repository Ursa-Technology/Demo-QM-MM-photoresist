"""Run 2: Multi-pocket solid-film QM/MM ensemble screening across 8 experimental tin-oxo
photoresist ligands (both +1 hole ionization and -1 DEA channels, 6-point Sn-C stretch,
and relaxed fragment asymptotes E(Sn.) + E(R.)).

Supports SLURM job-array parallelism via --ligand-index (0..7) and per-pocket checkpointing.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
import numpy as np
from ase import Atoms
from rdkit import Chem
from rdkit.Chem import AllChem

from qmmm_engine.config import load_config
from qmmm_engine.core.film_builder import build_busn12_cluster, build_molecule_from_smiles, pack_amorphous_film
from qmmm_engine.core.qmmm_oracle import HARTREE_TO_EV, QMMMOracle, QMMMPartition, partition_qmmm_region


# Published experimental tin-oxo cage EUV resist substituent series (ARCNL / Brainard / Ober / Zhang)
# Relative experimental sensitivity rank (1 = lowest sensitivity / highest E0, 8 = highest sensitivity / lowest E0)
LIGAND_SERIES: list[dict[str, object]] = [
    {
        "name": "methyl",
        "smiles": "C[Sn](O)(O)O",
        "radical_smiles": "[CH3]",
        "exp_sensitivity_rank": 2,
        "exp_note": "Strong sp3 Sn-C bond, unstable CH3 radical (low EUV sensitivity)",
    },
    {
        "name": "ethyl",
        "smiles": "CC[Sn](O)(O)O",
        "radical_smiles": "C[CH2]",
        "exp_sensitivity_rank": 3,
        "exp_note": "Primary ethyl radical",
    },
    {
        "name": "n_butyl",
        "smiles": "CCCC[Sn](O)(O)O",
        "radical_smiles": "CCC[CH2]",
        "exp_sensitivity_rank": 4,
        "exp_note": "BuSn12 open-source benchmark (E0 ~ 20-30 mJ/cm2)",
    },
    {
        "name": "i_propyl",
        "smiles": "CC(C)[Sn](O)(O)O",
        "radical_smiles": "C[CH]C",
        "exp_sensitivity_rank": 5,
        "exp_note": "Secondary radical stabilization lowers E0 vs n-butyl",
    },
    {
        "name": "t_butyl",
        "smiles": "CC(C)(C)[Sn](O)(O)O",
        "radical_smiles": "C[C](C)C",
        "exp_sensitivity_rank": 7,
        "exp_note": "Tertiary radical + steric strain -> high EUV sensitivity",
    },
    {
        "name": "allyl",
        "smiles": "C=CC[Sn](O)(O)O",
        "radical_smiles": "C=C[CH2]",
        "exp_sensitivity_rank": 8,
        "exp_note": "Resonance-stabilized allyl radical -> highest EUV sensitivity",
    },
    {
        "name": "benzyl",
        "smiles": "c1ccccc1C[Sn](O)(O)O",
        "radical_smiles": "c1ccccc1[CH2]",
        "exp_sensitivity_rank": 6,
        "exp_note": "Resonance-stabilized benzyl radical (strong cleavage, lower volatility)",
    },
    {
        "name": "phenyl",
        "smiles": "c1ccccc1[Sn](O)(O)O",
        "radical_smiles": "[c]1ccccc1",
        "exp_sensitivity_rank": 1,
        "exp_note": "Strong sp2 Sn-C(aryl) bond -> least sensitive (highest E0)",
    },
]

STRETCH_GRID = (0.0, 0.35, 0.70, 1.10, 1.60, 2.30)


def build_radical_fragment(smiles: str, seed: int = 42) -> Atoms:
    """Build a 3D relaxed fragment geometry from a radical SMILES string using RDKit."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid radical SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=seed)
    try:
        AllChem.UFFOptimizeMolecule(mol, maxIters=300)
    except Exception:
        pass
    conf = mol.GetConformer()
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    pos = np.array(
        [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
         for i in range(mol.GetNumAtoms())],
        dtype=float,
    )
    pos -= pos.mean(axis=0)
    return Atoms(symbols=syms, positions=pos)


def find_sn_carbon_leaving_group(atoms: Atoms) -> tuple[int, list[int]]:
    """Identify the Sn atom and all atoms belonging to the attached organic substituent."""
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    sn_idx = syms.index("Sn")

    c_nbrs = [
        i for i, s in enumerate(syms)
        if s == "C" and np.linalg.norm(pos[i] - pos[sn_idx]) < 2.6
    ]
    if not c_nbrs:
        raise ValueError("No Sn-C bond found in candidate molecule.")
    c0 = c_nbrs[0]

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


def make_stretched_geometries(
    base_atoms: Atoms,
    anchor_idx: int,
    leaving_indices: list[int],
    stretch_grid: tuple[float, ...],
) -> tuple[list[Atoms], list[float]]:
    pos0 = base_atoms.get_positions()
    bond_vec = pos0[leaving_indices[0]] - pos0[anchor_idx]
    bond_len0 = float(np.linalg.norm(bond_vec))
    unit_vec = bond_vec / max(bond_len0, 1e-8)

    geoms: list[Atoms] = []
    lengths: list[float] = []
    for delta in stretch_grid:
        shifted = base_atoms.copy()
        s_pos = shifted.get_positions()
        for idx in leaving_indices:
            s_pos[idx] += delta * unit_vec
        shifted.set_positions(s_pos)
        geoms.append(shifted)
        lengths.append(round(bond_len0 + delta, 3))
    return geoms, lengths


def summarize_metric(vals: list[float]) -> dict[str, float]:
    arr = np.asarray(vals, dtype=float)
    return {
        "mean": round(float(np.mean(arr)), 4),
        "std": round(float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0, 4),
        "min": round(float(np.min(arr)), 4),
        "max": round(float(np.max(arr)), 4),
    }


def run_ligand_ensemble(
    spec: dict[str, object],
    film,
    cfg,
    oracle: QMMMOracle,
    n_pockets: int,
    method: str,
    basis: str,
    seed: int,
    out_file: Path,
    use_df: bool = False,
    six_coord: bool = False,
    dielectric_eps: float | None = None,
) -> dict[str, object]:
    name = str(spec["name"])
    smiles = str(spec["smiles"])
    rad_smiles = str(spec["radical_smiles"])
    t_start = time.perf_counter()

    print(
        f"[Ensemble:{name}] Building molecule ({smiles}, six_coord={six_coord}, eps={dielectric_eps}) & relaxed fragments...",
        flush=True,
    )
    if six_coord:
        from run_capped_pi_bdes import build_planar_radical, build_six_coord_sn_core, build_six_coord_sn_parent
        cand = build_six_coord_sn_parent(smiles, seed=seed)
        sn_frag = build_six_coord_sn_core()
        r_frag = build_planar_radical(name, rad_smiles, seed=seed)
    else:
        cand = build_molecule_from_smiles(smiles, seed=seed)
        sn_frag = build_radical_fragment("[Sn](O)(O)O", seed=seed)
        r_frag = build_radical_fragment(rad_smiles, seed=seed)
    sn_idx, leaving = find_sn_carbon_leaving_group(cand)
    stretched_geoms, bond_lengths = make_stretched_geometries(cand, sn_idx, leaving, STRETCH_GRID)

    # 1. Vacuum reference energies (computed once per ligand, reused across all pockets!)
    e_vac_0, _, mf_vac_0 = oracle.evaluate_single_point(cand, charge=0, spin=0, basis_override=basis, method_override=method, use_density_fit=use_df)
    dm_vac_0 = mf_vac_0.make_rdm1()

    vac_hole_e: list[float] = []
    vac_hole_dms: list[object] = []
    dm_prev = None
    for g in stretched_geoms:
        e_h, _, mf_h = oracle.evaluate_single_point(g, charge=+1, spin=1, basis_override=basis, method_override=method, use_density_fit=use_df, dm0=dm_prev)
        vac_hole_e.append(e_h)
        dm_prev = mf_h.make_rdm1()
        vac_hole_dms.append(dm_prev)

    vac_dea_e: list[float] = []
    vac_dea_dms: list[object] = []
    dm_prev = None
    for g in stretched_geoms:
        e_d, _, mf_d = oracle.evaluate_single_point(g, charge=-1, spin=1, basis_override=basis, method_override=method, use_density_fit=use_df, dm0=dm_prev)
        vac_dea_e.append(e_d)
        dm_prev = mf_d.make_rdm1()
        vac_dea_dms.append(dm_prev)

    # Relaxed fragment asymptote energies (neutral homolytic, +1 hole, -1 DEA)
    e_sn_rad, _, _ = oracle.evaluate_single_point(sn_frag, charge=0, spin=1, basis_override=basis, method_override=method, use_density_fit=use_df)
    e_sn_cat, _, _ = oracle.evaluate_single_point(sn_frag, charge=+1, spin=0, basis_override=basis, method_override=method, use_density_fit=use_df)
    e_sn_ani, _, _ = oracle.evaluate_single_point(sn_frag, charge=-1, spin=0, basis_override=basis, method_override=method, use_density_fit=use_df)

    e_r_rad, _, _ = oracle.evaluate_single_point(r_frag, charge=0, spin=1, basis_override=basis, method_override=method, use_density_fit=use_df)
    e_r_cat, _, _ = oracle.evaluate_single_point(r_frag, charge=+1, spin=0, basis_override=basis, method_override=method, use_density_fit=use_df)
    e_r_ani, _, _ = oracle.evaluate_single_point(r_frag, charge=-1, spin=0, basis_override=basis, method_override=method, use_density_fit=use_df)

    bde_neutral_asymp_ev = (e_sn_rad + e_r_rad - e_vac_0) * HARTREE_TO_EV
    # Lowest +1 dissociation channel: Sn+ + R. vs Sn. + R+
    e_hole_ch_sn = (e_sn_cat + e_r_rad - vac_hole_e[0]) * HARTREE_TO_EV
    e_hole_ch_r = (e_sn_rad + e_r_cat - vac_hole_e[0]) * HARTREE_TO_EV
    bde_hole_asymp_ev = min(e_hole_ch_sn, e_hole_ch_r)
    hole_channel = "Sn+ + R." if e_hole_ch_sn <= e_hole_ch_r else "Sn. + R+"

    # Lowest -1 dissociation channel: Sn- + R. vs Sn. + R-
    e_dea_ch_sn = (e_sn_ani + e_r_rad - vac_dea_e[0]) * HARTREE_TO_EV
    e_dea_ch_r = (e_sn_rad + e_r_ani - vac_dea_e[0]) * HARTREE_TO_EV
    bde_dea_asymp_ev = min(e_dea_ch_sn, e_dea_ch_r)
    dea_channel = "Sn- + R." if e_dea_ch_sn <= e_dea_ch_r else "Sn. + R-"

    vip_vac_ev = (vac_hole_e[0] - e_vac_0) * HARTREE_TO_EV
    vea_vac_ev = (e_vac_0 - vac_dea_e[0]) * HARTREE_TO_EV
    vac_hole_rel = [(e - vac_hole_e[0]) * HARTREE_TO_EV for e in vac_hole_e]
    vac_dea_rel = [(e - vac_dea_e[0]) * HARTREE_TO_EV for e in vac_dea_e]

    print(
        f"[Ensemble:{name}] Vacuum done ({time.perf_counter()-t_start:.1f}s) | "
        f"BDE_0={bde_neutral_asymp_ev:.3f} eV | BDE(+1)={bde_hole_asymp_ev:.3f} eV ({hole_channel}) | "
        f"BDE(-1)={bde_dea_asymp_ev:.3f} eV ({dea_channel})",
        flush=True,
    )

    # Load existing pocket checkpoints if present
    pockets_done: dict[int, dict[str, object]] = {}
    if out_file.exists():
        try:
            prev = json.loads(out_file.read_text(encoding="utf-8"))
            for p in prev.get("pockets", []):
                pockets_done[int(p["pocket_id"])] = p
        except Exception:
            pockets_done = {}

    # 2. Sample n_pockets amorphous local pockets from the 64-cage film
    pocket_indices = np.linspace(0, len(film.cage_centers_angstrom) - 1, n_pockets, dtype=int)
    rng = np.random.default_rng(seed + 100)

    for p_idx_num, cage_id in enumerate(pocket_indices):
        if p_idx_num in pockets_done:
            print(f"[Ensemble:{name}] Pocket {p_idx_num+1}/{n_pockets} (cage {cage_id}) already cached.", flush=True)
            continue

        tp = time.perf_counter()
        center = film.cage_centers_angstrom[int(cage_id)]
        base_part = partition_qmmm_region(
            film,
            center_angstrom=center,
            qm_radius_angstrom=4.5,
            mm_cutoff_angstrom=14.0,
            mm_charge_blur_angstrom=cfg.qm_oracle.mm_charge_blur_angstrom,
            target_cluster_id=int(cage_id),
        )
        # Random SO(3) rotation of the candidate inside each amorphous pocket
        q_mat, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        if np.linalg.det(q_mat) < 0:
            q_mat[:, 0] *= -1

        def _place_in_pocket(g: Atoms) -> QMMMPartition:
            rot_pos = g.get_positions() @ q_mat.T + center
            return QMMMPartition(
                qm_atoms=Atoms(symbols=g.get_chemical_symbols(), positions=rot_pos),
                qm_indices=base_part.qm_indices,
                mm_coords_angstrom=base_part.mm_coords_angstrom,
                mm_charges_e=base_part.mm_charges_e,
                mm_radii_angstrom=base_part.mm_radii_angstrom,
                center_angstrom=center,
            )

        # Embedded neutral
        e_emb_0, conv_0, _ = oracle.evaluate_embedded_only(
            _place_in_pocket(cand),
            charge=0,
            spin=0,
            basis_override=basis,
            method_override=method,
            use_density_fit=use_df,
            dielectric_eps=dielectric_eps,
        )

        # Embedded +1 hole 6-point stretch
        emb_hole_e: list[float] = []
        hole_convs: list[bool] = []
        dm_h = None
        for g in stretched_geoms:
            e_h, c_h, mf_h = oracle.evaluate_embedded_only(
                _place_in_pocket(g),
                charge=+1,
                spin=1,
                basis_override=basis,
                method_override=method,
                use_density_fit=use_df,
                dielectric_eps=dielectric_eps,
                dm0=dm_h,
            )
            emb_hole_e.append(e_h)
            hole_convs.append(c_h)
            dm_h = mf_h.make_rdm1()

        # Embedded -1 DEA 6-point stretch
        emb_dea_e: list[float] = []
        dea_convs: list[bool] = []
        dm_d = None
        for g in stretched_geoms:
            e_d, c_d, mf_d = oracle.evaluate_embedded_only(
                _place_in_pocket(g),
                charge=-1,
                spin=1,
                basis_override=basis,
                method_override=method,
                use_density_fit=use_df,
                dielectric_eps=dielectric_eps,
                dm0=dm_d,
            )
            emb_dea_e.append(e_d)
            dea_convs.append(c_d)
            dm_d = mf_d.make_rdm1()

        hole_rel = [(e - emb_hole_e[0]) * HARTREE_TO_EV for e in emb_hole_e]
        dea_rel = [(e - emb_dea_e[0]) * HARTREE_TO_EV for e in emb_dea_e]

        pocket_rec = {
            "pocket_id": p_idx_num,
            "cage_id": int(cage_id),
            "n_mm_charges": int(len(base_part.mm_coords_angstrom)),
            "all_converged": bool(conv_0 and all(hole_convs) and all(dea_convs)),
            "vip_qmmm_ev": round((emb_hole_e[0] - e_emb_0) * HARTREE_TO_EV, 4),
            "vea_qmmm_ev": round((e_emb_0 - emb_dea_e[0]) * HARTREE_TO_EV, 4),
            "hole_rel_ev": [round(v, 4) for v in hole_rel],
            "hole_barrier_qmmm_ev": round(max(hole_rel), 4),
            "hole_delta_e_qmmm_ev": round(hole_rel[-1], 4),
            "dea_rel_ev": [round(v, 4) for v in dea_rel],
            "dea_barrier_qmmm_ev": round(max(dea_rel), 4),
            "dea_delta_e_qmmm_ev": round(dea_rel[-1], 4),
            "elapsed_s": round(time.perf_counter() - tp, 2),
        }
        pockets_done[p_idx_num] = pocket_rec
        print(
            f"[Ensemble:{name}] Pocket {p_idx_num+1}/{n_pockets} done ({pocket_rec['elapsed_s']:.1f}s) | "
            f"VEA={pocket_rec['vea_qmmm_ev']:+.3f} eV | "
            f"Ea(+1)={pocket_rec['hole_barrier_qmmm_ev']:.3f} eV | "
            f"Ea(-1)={pocket_rec['dea_barrier_qmmm_ev']:.3f} eV",
            flush=True,
        )

        # Checkpoint after every pocket so preempted embers runs resume cleanly
        ordered_pockets = [pockets_done[k] for k in sorted(pockets_done)]
        payload = _assemble_payload(
            spec, method, basis, oracle.active_backend, bond_lengths,
            vip_vac_ev, vea_vac_ev, vac_hole_rel, vac_dea_rel,
            bde_neutral_asymp_ev, bde_hole_asymp_ev, hole_channel,
            bde_dea_asymp_ev, dea_channel, ordered_pockets, time.perf_counter() - t_start,
        )
        out_file.parent.mkdir(parents=True, exist_ok=True)
        out_file.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    ordered_pockets = [pockets_done[k] for k in sorted(pockets_done)]
    final_payload = _assemble_payload(
        spec, method, basis, oracle.active_backend, bond_lengths,
        vip_vac_ev, vea_vac_ev, vac_hole_rel, vac_dea_rel,
        bde_neutral_asymp_ev, bde_hole_asymp_ev, hole_channel,
        bde_dea_asymp_ev, dea_channel, ordered_pockets, time.perf_counter() - t_start,
    )
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out_file.write_text(json.dumps(final_payload, indent=2), encoding="utf-8")
    return final_payload


def _assemble_payload(
    spec, method, basis, backend, bond_lengths,
    vip_vac_ev, vea_vac_ev, vac_hole_rel, vac_dea_rel,
    bde_neutral_asymp_ev, bde_hole_asymp_ev, hole_channel,
    bde_dea_asymp_ev, dea_channel, pockets, total_elapsed_s,
) -> dict[str, object]:
    return {
        "candidate": spec["name"],
        "smiles": spec["smiles"],
        "radical_smiles": spec["radical_smiles"],
        "exp_sensitivity_rank": spec["exp_sensitivity_rank"],
        "exp_note": spec["exp_note"],
        "method": method,
        "basis": basis,
        "backend": backend,
        "bond_lengths_a": bond_lengths,
        "n_pockets_completed": len(pockets),
        "vacuum": {
            "vip_ev": round(vip_vac_ev, 4),
            "vea_ev": round(vea_vac_ev, 4),
            "hole_rel_ev": [round(v, 4) for v in vac_hole_rel],
            "hole_barrier_ev": round(max(vac_hole_rel), 4),
            "hole_delta_e_ev": round(vac_hole_rel[-1], 4),
            "dea_rel_ev": [round(v, 4) for v in vac_dea_rel],
            "dea_barrier_ev": round(max(vac_dea_rel), 4),
            "dea_delta_e_ev": round(vac_dea_rel[-1], 4),
            "bde_neutral_asymp_ev": round(bde_neutral_asymp_ev, 4),
            "bde_hole_asymp_ev": round(bde_hole_asymp_ev, 4),
            "hole_asymp_channel": hole_channel,
            "bde_dea_asymp_ev": round(bde_dea_asymp_ev, 4),
            "dea_asymp_channel": dea_channel,
        },
        "ensemble_qmmm": {
            "vip_ev": summarize_metric([p["vip_qmmm_ev"] for p in pockets]),
            "vea_ev": summarize_metric([p["vea_qmmm_ev"] for p in pockets]),
            "hole_barrier_ev": summarize_metric([p["hole_barrier_qmmm_ev"] for p in pockets]),
            "hole_delta_e_ev": summarize_metric([p["hole_delta_e_qmmm_ev"] for p in pockets]),
            "dea_barrier_ev": summarize_metric([p["dea_barrier_qmmm_ev"] for p in pockets]),
            "dea_delta_e_ev": summarize_metric([p["dea_delta_e_qmmm_ev"] for p in pockets]),
            "env_hole_barrier_shift_ev": summarize_metric(
                [p["hole_barrier_qmmm_ev"] - max(vac_hole_rel) for p in pockets]
            ),
            "env_dea_barrier_shift_ev": summarize_metric(
                [p["dea_barrier_qmmm_ev"] - max(vac_dea_rel) for p in pockets]
            ),
        },
        "total_elapsed_s": round(total_elapsed_s, 2),
        "pockets": pockets,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 2: 16-pocket x 8-ligand QM/MM ensemble screening.")
    parser.add_argument("--config", type=str, default="configs/busn12_euv.yaml")
    parser.add_argument("--method", type=str, default="PBE0")
    parser.add_argument("--basis", type=str, default="def2-svp")
    parser.add_argument("--backend", type=str, default="auto", choices=["auto", "pyscf", "gpu4pyscf"])
    parser.add_argument("--n-pockets", type=int, default=16)
    parser.add_argument("--ligand-index", type=int, default=-1, help="0..7 for SLURM array; -1 runs all 8.")
    parser.add_argument("--use-density-fit", action="store_true", help="Enable RI/density-fitting for speedup.")
    parser.add_argument("--six-coord", action="store_true", help="Use sterically saturated 6-coord R-Sn(OH)3(H2O)2 + planar sp2 radicals.")
    parser.add_argument("--dielectric-eps", type=float, default=0.0, help="Optical dielectric eps for C-PCM + ECC screening (<=1 disables).")
    parser.add_argument("--out-dir", type=str, default="artifacts/ensemble_screening")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    cfg = load_config(args.config)
    cfg.qm_oracle.backend = args.backend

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
    if args.dielectric_eps > 1.0 or args.six_coord:
        from ase.optimize import FIRE
        from qmmm_engine.core.potentials import AnalyticalRepulsionCalculator
        film.atoms.calc = AnalyticalRepulsionCalculator()
        FIRE(film.atoms, logfile=None).run(fmax=0.6, steps=25)
        film.atoms.calc = None
    oracle = QMMMOracle(cfg.qm_oracle)
    eps_val = args.dielectric_eps if args.dielectric_eps > 1.0 else None
    print(
        f"[Ensemble] Film={cfg.system.n_cages_film} cages ({len(film.atoms)} atoms, "
        f"{film.density_g_cm3:.2f} g/cm3) | backend={oracle.active_backend} | "
        f"{args.method}/{args.basis} | n_pockets={args.n_pockets} | df={args.use_density_fit} "
        f"| six_coord={args.six_coord} | eps={eps_val}",
        flush=True,
    )

    out_dir = Path(args.out_dir)
    if args.ligand_index >= 0:
        targets = [LIGAND_SERIES[args.ligand_index]]
    else:
        targets = LIGAND_SERIES

    for spec in targets:
        out_file = out_dir / f"ligand_{spec['name']}.json"
        run_ligand_ensemble(
            spec=spec,
            film=film,
            cfg=cfg,
            oracle=oracle,
            n_pockets=args.n_pockets,
            method=args.method,
            basis=args.basis,
            seed=args.seed,
            out_file=out_file,
            use_df=args.use_density_fit,
            six_coord=args.six_coord,
            dielectric_eps=eps_val,
        )


if __name__ == "__main__":
    main()
