"""Fix #1: Sterically saturated 6-coordinate Sn(IV)-oxo vertex BDEs (R-Sn(OH)3(H2O)2)
with explicit planar sp2 starting geometries for conjugated radicals (allyl., benzyl.).

Eliminates the 4-coordinate R-Sn(OH)3 intramolecular pi-Sn chelation artifact while
reproducing the real octahedral Sn coordination environment of the BuSn12 cage.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
import numpy as np
from ase import Atoms

from qmmm_engine.core.film_builder import build_molecule_from_smiles
from qmmm_engine.core.qmmm_oracle import HARTREE_TO_EV

from relax_ligand_bdes import relax_dft, sp_dft
from screen_ensemble import LIGAND_SERIES, build_radical_fragment, find_sn_carbon_leaving_group


def build_planar_radical(name: str, rad_smiles: str, seed: int = 42) -> Atoms:
    """Build explicit planar sp2 conjugated geometries for allyl. and benzyl. radicals,
    and standard RDKit geometries for saturated/aryl radicals.
    """
    if name == "allyl":
        # Exact symmetric C2v planar allyl radical (C-C = 1.385 A, C-C-C = 124 deg)
        syms = ["C", "C", "C", "H", "H", "H", "H", "H"]
        pos = np.array(
            [
                [0.000, 0.000, 0.000],     # central C2
                [-1.225, 0.650, 0.000],    # C1
                [1.225, 0.650, 0.000],     # C3
                [0.000, -1.090, 0.000],    # H on C2
                [-2.140, 0.070, 0.000],    # H1a
                [-1.260, 1.735, 0.000],    # H1b
                [2.140, 0.070, 0.000],     # H3a
                [1.260, 1.735, 0.000],     # H3b
            ],
            dtype=float,
        )
        return Atoms(symbols=syms, positions=pos)

    if name == "benzyl":
        # Build toluene, remove 1 methyl H, and flatten the CH2 group into the ring plane (sp2)
        tol = build_molecule_from_smiles("Cc1ccccc1", seed=seed)
        syms = tol.get_chemical_symbols()
        pos = tol.get_positions()
        # Find methyl C (only C with 3 H neighbors)
        c_indices = [i for i, s in enumerate(syms) if s == "C"]
        me_c = None
        me_hs = []
        for ci in c_indices:
            hs = [j for j, s in enumerate(syms) if s == "H" and np.linalg.norm(pos[j] - pos[ci]) < 1.25]
            if len(hs) == 3:
                me_c = ci
                me_hs = hs
                break
        if me_c is not None:
            # Find ipso ring C and ring plane normal
            ipso = min([i for i in c_indices if i != me_c], key=lambda i: np.linalg.norm(pos[i] - pos[me_c]))
            ortho = sorted([i for i in c_indices if i not in (me_c, ipso)], key=lambda i: np.linalg.norm(pos[i] - pos[ipso]))[:2]
            v1 = pos[ortho[0]] - pos[ipso]
            v2 = pos[ortho[1]] - pos[ipso]
            normal = np.cross(v1, v2)
            normal /= max(np.linalg.norm(normal), 1e-8)
            axis = pos[me_c] - pos[ipso]
            axis /= max(np.linalg.norm(axis), 1e-8)
            inplane = np.cross(normal, axis)
            inplane /= max(np.linalg.norm(inplane), 1e-8)
            # Shorten C(ipso)-CH2 to 1.40 A (conjugated) and place 2 planar H atoms at 120 deg
            new_pos = pos.copy()
            new_pos[me_c] = pos[ipso] + 1.40 * axis
            new_pos[me_hs[0]] = new_pos[me_c] + 1.08 * (0.5 * axis + 0.866 * inplane)
            new_pos[me_hs[1]] = new_pos[me_c] + 1.08 * (0.5 * axis - 0.866 * inplane)
            keep = [i for i in range(len(syms)) if i != me_hs[2]]
            return Atoms(symbols=[syms[i] for i in keep], positions=new_pos[keep])

    return build_radical_fragment(rad_smiles, seed=seed)


def build_six_coord_sn_parent(smiles: str, seed: int = 42) -> Atoms:
    """Build octahedral 6-coordinate R-Sn(OH)3(H2O)2 vertex model matching the steric
    saturation of Sn centers in [(BuSn)12O14(OH)6]2+ so pi-ligands cannot fold onto Sn.
    """
    base = build_molecule_from_smiles(smiles, seed=seed)
    sn_idx, leaving = find_sn_carbon_leaving_group(base)
    pos = base.get_positions().copy()
    syms = list(base.get_chemical_symbols())

    # Align Sn at origin, leaving carbon along +z
    sn_pos = pos[sn_idx].copy()
    pos -= sn_pos
    c0_vec = pos[leaving[0]]
    z_axis = c0_vec / max(np.linalg.norm(c0_vec), 1e-8)

    # Rotate so Sn-C points along +z
    ref = np.array([1.0, 0.0, 0.0]) if abs(z_axis[0]) < 0.85 else np.array([0.0, 1.0, 0.0])
    x_axis = np.cross(ref, z_axis)
    x_axis /= np.linalg.norm(x_axis)
    y_axis = np.cross(z_axis, x_axis)
    rot = np.vstack([x_axis, y_axis, z_axis])
    pos = pos @ rot.T

    # Keep Sn + organic leaving group (shifted outward along +z), rebuild ideal octahedral O3(H2O)2 cap
    new_syms = ["Sn"]
    new_pos = [np.zeros(3)]
    for idx in leaving:
        new_syms.append(syms[idx])
        p = pos[idx].copy()
        # Ensure allyl/benzyl atoms point strictly away from the Sn cap (z > 1.5 A)
        if p[2] < 1.5:
            p[2] = 3.0 - p[2]
        new_pos.append(p)

    # 3 equatorial OH ligands in z = -0.35 A plane at 120 deg intervals (Sn-O = 2.02 A)
    for k in range(3):
        ang = 2.0 * np.pi * k / 3.0
        o_p = np.array([1.99 * np.cos(ang), 1.99 * np.sin(ang), -0.35])
        h_p = o_p + np.array([0.65 * np.cos(ang), 0.65 * np.sin(ang), -0.72])
        new_syms.extend(["O", "H"])
        new_pos.extend([o_p, h_p])

    # 2 trans/lower H2O donors completing 6-coordinate octahedral shell (z = -1.95 A)
    for k in range(2):
        ang = np.pi / 3.0 + np.pi * k
        o_p = np.array([1.15 * np.cos(ang), 1.15 * np.sin(ang), -1.95])
        t = np.array([-np.sin(ang), np.cos(ang), 0.0])
        h1 = o_p + np.array([0.45 * np.cos(ang), 0.45 * np.sin(ang), -0.60]) + 0.60 * t
        h2 = o_p + np.array([0.45 * np.cos(ang), 0.45 * np.sin(ang), -0.60]) - 0.60 * t
        new_syms.extend(["O", "H", "H"])
        new_pos.extend([o_p, h1, h2])

    return Atoms(symbols=new_syms, positions=np.array(new_pos, dtype=float))


def build_six_coord_sn_core() -> Atoms:
    """Build [Sn(OH)3(H2O)2]. core radical matching build_six_coord_sn_parent."""
    syms = ["Sn"]
    pos = [np.zeros(3)]
    for k in range(3):
        ang = 2.0 * np.pi * k / 3.0
        o_p = np.array([1.99 * np.cos(ang), 1.99 * np.sin(ang), -0.35])
        h_p = o_p + np.array([0.65 * np.cos(ang), 0.65 * np.sin(ang), -0.72])
        syms.extend(["O", "H"])
        pos.extend([o_p, h_p])
    for k in range(2):
        ang = np.pi / 3.0 + np.pi * k
        o_p = np.array([1.15 * np.cos(ang), 1.15 * np.sin(ang), -1.95])
        t = np.array([-np.sin(ang), np.cos(ang), 0.0])
        h1 = o_p + np.array([0.45 * np.cos(ang), 0.45 * np.sin(ang), -0.60]) + 0.60 * t
        h2 = o_p + np.array([0.45 * np.cos(ang), 0.45 * np.sin(ang), -0.60]) - 0.60 * t
        syms.extend(["O", "H", "H"])
        pos.extend([o_p, h1, h2])
    return Atoms(symbols=syms, positions=np.array(pos, dtype=float))


def ensure_capped_core(out_dir: Path, method: str, basis: str) -> dict[str, float]:
    cache_path = out_dir / "sn_6coord_core_relaxed.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))
    core = build_six_coord_sn_core()
    e_rad, eq = relax_dft(core, charge=0, spin=1, method=method, basis=basis, maxsteps=35)
    e_cat, _ = relax_dft(eq, charge=+1, spin=0, method=method, basis=basis, maxsteps=30)
    e_ani, _ = relax_dft(eq, charge=-1, spin=0, method=method, basis=basis, maxsteps=30)
    data = {"e_sn_rad_ha": e_rad, "e_sn_cat_ha": e_cat, "e_sn_ani_ha": e_ani}
    tmp = cache_path.with_suffix(f".tmp.{time.time_ns()}")
    tmp.write_text(json.dumps(data, indent=2), encoding="utf-8")
    tmp.replace(cache_path)
    return data


def main() -> None:
    parser = argparse.ArgumentParser(description="Fix #1: 6-coordinate Sn vertex DFT-relaxed BDEs.")
    parser.add_argument("--ligand-index", type=int, default=-1)
    parser.add_argument("--method", type=str, default="PBE0")
    parser.add_argument("--basis", type=str, default="def2-svp")
    parser.add_argument("--out-dir", type=str, default="artifacts/dft_6coord_bdes")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sn_core = ensure_capped_core(out_dir, args.method, args.basis)

    targets = [LIGAND_SERIES[args.ligand_index]] if args.ligand_index >= 0 else LIGAND_SERIES
    for spec in targets:
        t0 = time.perf_counter()
        name = str(spec["name"])
        smiles = str(spec["smiles"])
        rad_smiles = str(spec["radical_smiles"])
        print(f"[6Coord-BDE:{name}] Relaxing 6-coord parent & planar radical...", flush=True)

        parent0 = build_six_coord_sn_parent(smiles, seed=args.seed)
        r0 = build_planar_radical(name, rad_smiles, seed=args.seed)

        e_p0, p_eq = relax_dft(parent0, charge=0, spin=0, method=args.method, basis=args.basis, maxsteps=35)
        e_p_cat = sp_dft(p_eq, charge=+1, spin=1, method=args.method, basis=args.basis)
        e_p_ani = sp_dft(p_eq, charge=-1, spin=1, method=args.method, basis=args.basis)

        e_r_rad, r_eq = relax_dft(r0, charge=0, spin=1, method=args.method, basis=args.basis, maxsteps=40)
        e_r_cat, _ = relax_dft(r_eq, charge=+1, spin=0, method=args.method, basis=args.basis, maxsteps=30)
        e_r_ani, _ = relax_dft(r_eq, charge=-1, spin=0, method=args.method, basis=args.basis, maxsteps=30)

        bde_0 = (sn_core["e_sn_rad_ha"] + e_r_rad - e_p0) * HARTREE_TO_EV
        h_sn = (sn_core["e_sn_cat_ha"] + e_r_rad - e_p_cat) * HARTREE_TO_EV
        h_r = (sn_core["e_sn_rad_ha"] + e_r_cat - e_p_cat) * HARTREE_TO_EV
        bde_hole = min(h_sn, h_r)
        hole_ch = "Sn+ + R." if h_sn <= h_r else "Sn. + R+"

        d_sn = (sn_core["e_sn_ani_ha"] + e_r_rad - e_p_ani) * HARTREE_TO_EV
        d_r = (sn_core["e_sn_rad_ha"] + e_r_ani - e_p_ani) * HARTREE_TO_EV
        bde_dea = min(d_sn, d_r)
        dea_ch = "Sn- + R." if d_sn <= d_r else "Sn. + R-"

        rec = {
            "candidate": name,
            "model": "R-Sn(OH)3(H2O)2 (6-coord octahedral cap)",
            "smiles": smiles,
            "radical_smiles": rad_smiles,
            "exp_sensitivity_rank": spec["exp_sensitivity_rank"],
            "method": args.method,
            "basis": args.basis,
            "vip_vac_dft_ev": round((e_p_cat - e_p0) * HARTREE_TO_EV, 4),
            "vea_vac_dft_ev": round((e_p0 - e_p_ani) * HARTREE_TO_EV, 4),
            "bde_neutral_dft_ev": round(bde_0, 4),
            "bde_neutral_dft_kcal": round(bde_0 * 23.0605, 2),
            "bde_hole_dft_ev": round(bde_hole, 4),
            "hole_channel": hole_ch,
            "bde_dea_dft_ev": round(bde_dea, 4),
            "dea_channel": dea_ch,
            "elapsed_s": round(time.perf_counter() - t0, 2),
        }
        out_file = out_dir / f"dft_bde_{name}.json"
        out_file.write_text(json.dumps(rec, indent=2), encoding="utf-8")
        print(
            f"[6Coord-BDE:{name}] Done ({rec['elapsed_s']:.1f}s) | "
            f"BDE0={rec['bde_neutral_dft_ev']:.3f} eV ({rec['bde_neutral_dft_kcal']:.1f} kcal/mol) | "
            f"BDE(+1)={rec['bde_hole_dft_ev']:.3f} eV ({hole_ch}) | "
            f"BDE(-1)={rec['bde_dea_dft_ev']:.3f} eV ({dea_ch})",
            flush=True,
        )


if __name__ == "__main__":
    main()
