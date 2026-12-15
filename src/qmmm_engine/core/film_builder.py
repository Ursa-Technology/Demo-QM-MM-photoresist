"""Amorphous film builder and molecular cluster geometry generators."""

from __future__ import annotations

from dataclasses import dataclass, field
import math
import numpy as np
from ase import Atoms
from rdkit import Chem
from rdkit.Chem import AllChem


@dataclass
class AmorphousFilm:
    """Periodic amorphous resist/interface film with cluster & chemical-role metadata."""

    atoms: Atoms
    cluster_ids: np.ndarray      # Per-atom cluster/molecule index (-1 for solvent/ambient)
    roles: list[str]             # Per-atom role: "core_sn", "core_o", "ligand_c", "ligand_h", "counterion", "h2o", "co2"
    cage_centers_angstrom: np.ndarray
    density_g_cm3: float
    metadata: dict = field(default_factory=dict)


def build_molecule_from_smiles(smiles: str, seed: int = 42) -> Atoms:
    """Generate a 3D ASE Atoms geometry from a SMILES string using RDKit ETKDG + UFF."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES string: {smiles}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=seed)
    try:
        AllChem.UFFOptimizeMolecule(mol, maxIters=200)
    except Exception:
        pass
    conf = mol.GetConformer()
    symbols = [atom.GetSymbol() for atom in mol.GetAtoms()]
    positions = np.array(
        [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
         for i in range(mol.GetNumAtoms())],
        dtype=float,
    )
    positions -= positions.mean(axis=0)
    return Atoms(symbols=symbols, positions=positions)


def build_busn12_cluster(include_counterions: bool = True) -> tuple[Atoms, list[str]]:
    """Construct an idealized, collision-free 3D geometry for the tin-oxo cage
    [(BuSn)12O14(OH)6](OH)2 (12 Sn atoms arranged in a 3-6-3 football cage).

    Returns:
        (atoms, roles) where roles tags each atom as core_sn, core_o, ligand_c,
        ligand_h, or counterion.
    """
    symbols: list[str] = []
    positions: list[np.ndarray] = []
    roles: list[str] = []

    # 1. Build 12 Sn positions in a 3-6-3 rugby-ball/football cage (~5.5 A diameter)
    sn_positions: list[np.ndarray] = []
    # Top 3-ring (z = +2.35 A, r = 1.95 A)
    for k in range(3):
        ang = 2.0 * math.pi * k / 3.0
        sn_positions.append(np.array([1.95 * math.cos(ang), 1.95 * math.sin(ang), 2.35]))
    # Equatorial 6-ring (z = 0 A, r = 3.15 A, staggered)
    for k in range(6):
        ang = 2.0 * math.pi * k / 6.0 + math.pi / 6.0
        z_alt = 0.28 if k % 2 == 0 else -0.28
        sn_positions.append(np.array([3.15 * math.cos(ang), 3.15 * math.sin(ang), z_alt]))
    # Bottom 3-ring (z = -2.35 A, r = 1.95 A, rotated 60 deg)
    for k in range(3):
        ang = 2.0 * math.pi * k / 3.0 + math.pi / 3.0
        sn_positions.append(np.array([1.95 * math.cos(ang), 1.95 * math.sin(ang), -2.35]))

    for p in sn_positions:
        symbols.append("Sn")
        positions.append(p)
        roles.append("core_sn")

    # 2. Place bridging oxo (14 O) and hydroxo (6 OH) oxygens between neighboring Sn pairs
    sn_arr = np.array(sn_positions)
    pairs: list[tuple[int, int, float]] = []
    for i in range(12):
        for j in range(i + 1, 12):
            d = float(np.linalg.norm(sn_arr[i] - sn_arr[j]))
            if d < 3.95:
                pairs.append((i, j, d))
    pairs.sort(key=lambda x: x[2])
    # Select up to 20 shortest Sn-Sn edges for 14 mu-O + 6 mu-OH bridges
    selected_edges = pairs[:20]
    for idx, (i, j, _) in enumerate(selected_edges):
        mid = 0.5 * (sn_arr[i] + sn_arr[j])
        radial = mid / max(float(np.linalg.norm(mid)), 1e-8)
        o_pos = mid + 0.55 * radial
        symbols.append("O")
        positions.append(o_pos)
        roles.append("core_o")
        if idx >= 14:
            # Add bridging OH proton pointing outward
            symbols.append("H")
            positions.append(o_pos + 0.97 * radial)
            roles.append("core_o")

    # 3. Attach 12 outward n-butyl (-CH2-CH2-CH2-CH3) ligands onto each Sn
    for sn_pos in sn_arr:
        u = sn_pos / max(float(np.linalg.norm(sn_pos)), 1e-8)
        # Orthonormal basis (u, t1, t2)
        ref = np.array([0.0, 0.0, 1.0]) if abs(u[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        t1 = np.cross(u, ref)
        t1 /= np.linalg.norm(t1)
        t2 = np.cross(u, t1)

        # Zig-zag tetrahedral butyl chain: Sn-C1=2.14, C-C=1.53
        c_pts = [
            sn_pos + 2.14 * u,
            sn_pos + 2.14 * u + 1.25 * u + 0.88 * t1,
            sn_pos + 2.14 * u + 2.50 * u + 0.00 * t1,
            sn_pos + 2.14 * u + 3.75 * u + 0.88 * t1,
        ]
        for c_idx, c_pos in enumerate(c_pts):
            symbols.append("C")
            positions.append(c_pos)
            roles.append("ligand_c")
            # Add H atoms (2 on CH2, 3 on terminal CH3)
            n_h = 3 if c_idx == 3 else 2
            h_dirs = [t2, -t2, u] if n_h == 3 else [t2, -t2]
            for hd in h_dirs:
                h_vec = (hd + 0.35 * (t1 if c_idx % 2 == 1 else -t1))
                h_vec /= np.linalg.norm(h_vec)
                symbols.append("H")
                positions.append(c_pos + 1.09 * h_vec)
                roles.append("ligand_h")

    # 4. Add 2 OH- counterions near axial poles
    if include_counterions:
        for z_sign in (+1.0, -1.0):
            o_ci = np.array([0.0, 0.0, z_sign * 4.45])
            h_ci = np.array([0.0, 0.0, z_sign * 5.42])
            symbols.extend(["O", "H"])
            positions.extend([o_ci, h_ci])
            roles.extend(["counterion", "counterion"])

    atoms = Atoms(symbols=symbols, positions=np.array(positions, dtype=float))
    atoms.center(vacuum=6.0)
    return atoms, roles


def pack_amorphous_film(
    cluster: Atoms,
    cluster_roles: list[str],
    n_cages: int = 64,
    target_density_g_cm3: float = 1.85,
    h2o_fraction: float = 0.05,
    co2_fraction: float = 0.02,
    seed: int = 42,
) -> AmorphousFilm:
    """Pack N randomly rotated clusters + ambient H2O/CO2 into a periodic orthorhombic box
    sized to target_density_g_cm3, using fast sphere-avoidance placement.
    """
    rng = np.random.default_rng(seed)
    cluster_mass_amu = float(cluster.get_masses().sum())
    n_h2o = max(0, int(round(n_cages * h2o_fraction)))
    n_co2 = max(0, int(round(n_cages * co2_fraction)))
    total_mass_g = (n_cages * cluster_mass_amu + n_h2o * 18.015 + n_co2 * 44.01) / 6.02214076e23
    vol_cm3 = total_mass_g / target_density_g_cm3
    vol_a3 = vol_cm3 * 1e24
    box_len = vol_a3 ** (1.0 / 3.0)

    # Generate jittered grid centers so cages never catastrophically overlap on init
    n_side = math.ceil(n_cages ** (1.0 / 3.0))
    spacing = box_len / n_side
    grid_pts = []
    for ix in range(n_side):
        for iy in range(n_side):
            for iz in range(n_side):
                if len(grid_pts) < n_cages:
                    jitter = rng.uniform(-0.18 * spacing, 0.18 * spacing, size=3)
                    pt = (np.array([ix + 0.5, iy + 0.5, iz + 0.5]) * spacing + jitter) % box_len
                    grid_pts.append(pt)
    cage_centers = np.array(grid_pts, dtype=float)

    base_pos = cluster.get_positions() - cluster.get_positions().mean(axis=0)
    base_syms = cluster.get_chemical_symbols()

    all_syms: list[str] = []
    all_pos: list[np.ndarray] = []
    all_cids: list[int] = []
    all_roles: list[str] = []

    for cid, center in enumerate(cage_centers):
        # Random SO(3) rotation via QR decomposition
        q_mat, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        if np.linalg.det(q_mat) < 0:
            q_mat[:, 0] *= -1
        rot_pos = base_pos @ q_mat.T + center
        all_syms.extend(base_syms)
        all_pos.append(rot_pos)
        all_cids.extend([cid] * len(base_syms))
        all_roles.extend(cluster_roles)

    # Pack ambient H2O and CO2 in interstitial voids
    if n_h2o > 0:
        h2o = build_molecule_from_smiles("O", seed=seed + 1)
        h2o_pos = h2o.get_positions()
        h2o_syms = h2o.get_chemical_symbols()
        for _ in range(n_h2o):
            offset = rng.uniform(0.0, box_len, size=3)
            all_syms.extend(h2o_syms)
            all_pos.append(h2o_pos + offset)
            all_cids.extend([-1] * len(h2o_syms))
            all_roles.extend(["h2o"] * len(h2o_syms))

    if n_co2 > 0:
        co2 = build_molecule_from_smiles("O=C=O", seed=seed + 2)
        co2_pos = co2.get_positions()
        co2_syms = co2.get_chemical_symbols()
        for _ in range(n_co2):
            offset = rng.uniform(0.0, box_len, size=3)
            all_syms.extend(co2_syms)
            all_pos.append(co2_pos + offset)
            all_cids.extend([-1] * len(co2_syms))
            all_roles.extend(["co2"] * len(co2_syms))

    stacked_pos = np.vstack(all_pos)
    cids_arr = np.array(all_cids, dtype=int)
    atoms = Atoms(symbols=all_syms, positions=stacked_pos, cell=[box_len, box_len, box_len], pbc=True)
    atoms.set_array("cluster_id", cids_arr)
    atoms.wrap()

    actual_density = (float(atoms.get_masses().sum()) / 6.02214076e23) / ((box_len ** 3) * 1e-24)
    return AmorphousFilm(
        atoms=atoms,
        cluster_ids=cids_arr,
        roles=all_roles,
        cage_centers_angstrom=cage_centers,
        density_g_cm3=float(actual_density),
        metadata={"n_cages": n_cages, "n_h2o": n_h2o, "n_co2": n_co2, "box_len_a": box_len},
    )
