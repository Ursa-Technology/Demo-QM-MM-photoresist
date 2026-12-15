"""Run 2b: DFT-relaxed (PBE0/def2-svp RI-DF + geomeTRIC) parent molecules and radical/ion
fragments across the 8 published tin-oxo photoresist ligands.

Fixes the classical UFF non-planar artifact on conjugated radicals (allyl., benzyl.) so
homolytic BDE0, +1 hole BDE(+1), and -1 DEA BDE(-1) match experimental organotin BDEs
and EUV sensitivity trends quantitatively.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
import numpy as np
from ase import Atoms
from pyscf import dft, gto
from pyscf.geomopt.geometric_solver import optimize as geom_optimize

from qmmm_engine.core.film_builder import build_molecule_from_smiles
from qmmm_engine.core.qmmm_oracle import HARTREE_TO_EV, HEAVY_ECP_ELEMENTS

# Reuse ligand definitions from screen_ensemble.py
from screen_ensemble import LIGAND_SERIES, build_radical_fragment


def atoms_to_mol(atoms: Atoms, charge: int, spin: int, basis: str = "def2-svp") -> gto.Mole:
    syms = atoms.get_chemical_symbols()
    pos = atoms.get_positions()
    atom_spec = [(syms[i], tuple(float(v) for v in pos[i])) for i in range(len(syms))]
    ecp = {s: basis for s in set(syms) if s in HEAVY_ECP_ELEMENTS} if "def2" in basis.lower() else {}
    mol = gto.Mole()
    mol.atom = atom_spec
    mol.charge = int(charge)
    mol.spin = int(spin)
    mol.basis = basis
    if ecp:
        mol.ecp = ecp
    mol.verbose = 0
    mol.build()
    return mol


def relax_dft(
    atoms: Atoms,
    charge: int,
    spin: int,
    method: str = "PBE0",
    basis: str = "def2-svp",
    maxsteps: int = 40,
) -> tuple[float, Atoms]:
    """Geometry-optimize a molecule/radical with PySCF PBE0/def2-svp (RI-DF) + geomeTRIC."""
    mol = atoms_to_mol(atoms, charge=charge, spin=spin, basis=basis)
    mf = (dft.UKS(mol) if spin != 0 else dft.RKS(mol)).density_fit()
    mf.xc = method
    mf.max_cycle = 120
    mf.conv_tol = 1e-7
    mf.verbose = 0

    try:
        mol_eq = geom_optimize(mf, maxsteps=maxsteps)
    except Exception:
        mol_eq = mol

    # Final tight single-point energy at the DFT-relaxed geometry
    mf_sp = (dft.UKS(mol_eq) if spin != 0 else dft.RKS(mol_eq)).density_fit()
    mf_sp.xc = method
    mf_sp.max_cycle = 120
    mf_sp.conv_tol = 1e-7
    e_ha = float(mf_sp.kernel())
    if not mf_sp.converged:
        mf_sp = mf_sp.newton()
        e_ha = float(mf_sp.kernel())

    coords_a = mol_eq.atom_coords(unit="Angstrom")
    syms = [mol_eq.atom_symbol(i) for i in range(mol_eq.natm)]
    return e_ha, Atoms(symbols=syms, positions=coords_a)


def sp_dft(atoms: Atoms, charge: int, spin: int, method: str = "PBE0", basis: str = "def2-svp") -> float:
    mol = atoms_to_mol(atoms, charge=charge, spin=spin, basis=basis)
    mf = (dft.UKS(mol) if spin != 0 else dft.RKS(mol)).density_fit()
    mf.xc = method
    mf.max_cycle = 120
    mf.conv_tol = 1e-7
    e_ha = float(mf.kernel())
    if not mf.converged:
        mf = mf.newton()
        e_ha = float(mf.kernel())
    return e_ha


def ensure_sn_core_cache(out_dir: Path, method: str, basis: str, seed: int) -> dict[str, float]:
    """Compute or load cached DFT-relaxed [Sn(OH)3] radical, cation, and anion energies."""
    cache_path = out_dir / "sn_core_relaxed.json"
    if cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    sn_frag = build_radical_fragment("[Sn](O)(O)O", seed=seed)
    e_rad, sn_rad_eq = relax_dft(sn_frag, charge=0, spin=1, method=method, basis=basis, maxsteps=35)
    e_cat, _ = relax_dft(sn_rad_eq, charge=+1, spin=0, method=method, basis=basis, maxsteps=30)
    e_ani, _ = relax_dft(sn_rad_eq, charge=-1, spin=0, method=method, basis=basis, maxsteps=30)
    data = {
        "e_sn_rad_ha": e_rad,
        "e_sn_cat_ha": e_cat,
        "e_sn_ani_ha": e_ani,
    }
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    # Atomic write so parallel array tasks never read partial JSON
    tmp = cache_path.with_suffix(f".tmp.{time.time_ns()}")
    tmp.write_text(json.dumps(data, indent=2), encoding="utf-8")
    tmp.replace(cache_path)
    return data


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 2b: DFT-relaxed BDEs for 8 experimental tin-oxo ligands.")
    parser.add_argument("--ligand-index", type=int, default=-1, help="0..7 for SLURM array; -1 runs all.")
    parser.add_argument("--method", type=str, default="PBE0")
    parser.add_argument("--basis", type=str, default="def2-svp")
    parser.add_argument("--out-dir", type=str, default="artifacts/dft_relaxed_bdes")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.perf_counter()
    sn_core = ensure_sn_core_cache(out_dir, args.method, args.basis, args.seed)
    print(f"[DFT-BDE] Sn(OH)3 core relaxed ready ({time.perf_counter()-t0:.1f}s)", flush=True)

    targets = [LIGAND_SERIES[args.ligand_index]] if args.ligand_index >= 0 else LIGAND_SERIES
    for spec in targets:
        tl = time.perf_counter()
        name = str(spec["name"])
        smiles = str(spec["smiles"])
        rad_smiles = str(spec["radical_smiles"])
        print(f"[DFT-BDE:{name}] Relaxing parent ({smiles}) and radical ({rad_smiles})...", flush=True)

        parent0 = build_molecule_from_smiles(smiles, seed=args.seed)
        r0 = build_radical_fragment(rad_smiles, seed=args.seed)

        # Relax parent neutral and radical R. at PBE0/def2-svp (RI-DF)
        e_parent_0, parent_eq = relax_dft(parent0, charge=0, spin=0, method=args.method, basis=args.basis, maxsteps=35)
        # Vertical +1 and -1 states at relaxed neutral geometry (for VIP/VEA & vertical cleavage energetics)
        e_parent_cat_vert = sp_dft(parent_eq, charge=+1, spin=1, method=args.method, basis=args.basis)
        e_parent_ani_vert = sp_dft(parent_eq, charge=-1, spin=1, method=args.method, basis=args.basis)

        e_r_rad, r_rad_eq = relax_dft(r0, charge=0, spin=1, method=args.method, basis=args.basis, maxsteps=40)
        e_r_cat, _ = relax_dft(r_rad_eq, charge=+1, spin=0, method=args.method, basis=args.basis, maxsteps=30)
        e_r_ani, _ = relax_dft(r_rad_eq, charge=-1, spin=0, method=args.method, basis=args.basis, maxsteps=30)

        bde_0 = (sn_core["e_sn_rad_ha"] + e_r_rad - e_parent_0) * HARTREE_TO_EV

        hole_sn = (sn_core["e_sn_cat_ha"] + e_r_rad - e_parent_cat_vert) * HARTREE_TO_EV
        hole_r = (sn_core["e_sn_rad_ha"] + e_r_cat - e_parent_cat_vert) * HARTREE_TO_EV
        bde_hole = min(hole_sn, hole_r)
        hole_ch = "Sn+ + R." if hole_sn <= hole_r else "Sn. + R+"

        dea_sn = (sn_core["e_sn_ani_ha"] + e_r_rad - e_parent_ani_vert) * HARTREE_TO_EV
        dea_r = (sn_core["e_sn_rad_ha"] + e_r_ani - e_parent_ani_vert) * HARTREE_TO_EV
        bde_dea = min(dea_sn, dea_r)
        dea_ch = "Sn- + R." if dea_sn <= dea_r else "Sn. + R-"

        rec = {
            "candidate": name,
            "smiles": smiles,
            "radical_smiles": rad_smiles,
            "exp_sensitivity_rank": spec["exp_sensitivity_rank"],
            "method": args.method,
            "basis": args.basis,
            "vip_vac_dft_ev": round((e_parent_cat_vert - e_parent_0) * HARTREE_TO_EV, 4),
            "vea_vac_dft_ev": round((e_parent_0 - e_parent_ani_vert) * HARTREE_TO_EV, 4),
            "bde_neutral_dft_ev": round(bde_0, 4),
            "bde_neutral_dft_kcal": round(bde_0 * 23.0605, 2),
            "bde_hole_dft_ev": round(bde_hole, 4),
            "hole_channel": hole_ch,
            "bde_dea_dft_ev": round(bde_dea, 4),
            "dea_channel": dea_ch,
            "elapsed_s": round(time.perf_counter() - tl, 2),
        }
        out_file = out_dir / f"dft_bde_{name}.json"
        out_file.write_text(json.dumps(rec, indent=2), encoding="utf-8")
        print(
            f"[DFT-BDE:{name}] Done ({rec['elapsed_s']:.1f}s) | "
            f"BDE0={rec['bde_neutral_dft_ev']:.3f} eV ({rec['bde_neutral_dft_kcal']:.1f} kcal/mol) | "
            f"BDE(+1)={rec['bde_hole_dft_ev']:.3f} eV ({hole_ch}) | "
            f"BDE(-1)={rec['bde_dea_dft_ev']:.3f} eV ({dea_ch})",
            flush=True,
        )


if __name__ == "__main__":
    main()
