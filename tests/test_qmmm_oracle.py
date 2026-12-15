import numpy as np
from ase import Atoms

from qmmm_engine.config import QMOracleConfig
from qmmm_engine.core.film_builder import build_busn12_cluster, build_molecule_from_smiles, pack_amorphous_film
from qmmm_engine.core.qmmm_oracle import QMMMOracle, partition_qmmm_region


def test_qmmm_partition_preserves_whole_clusters():
    cluster, roles = build_busn12_cluster(include_counterions=True)
    film = pack_amorphous_film(cluster, roles, n_cages=8, target_density_g_cm3=1.85, seed=11)
    part = partition_qmmm_region(
        film,
        center_angstrom=film.cage_centers_angstrom[0],
        qm_radius_angstrom=6.0,
        mm_cutoff_angstrom=16.0,
        mm_charge_blur_angstrom=0.85,
        target_cluster_id=0,
    )
    assert len(part.qm_atoms) == len(cluster)
    assert len(part.mm_coords_angstrom) > 0
    assert abs(float(np.sum(part.mm_charges_e))) < 1e-8
    assert np.allclose(part.mm_radii_angstrom, 0.85)


def test_pyscf_gaussian_blurred_qmmm_runs_and_shifts_energy():
    # Fast real PySCF DFT/HF embedding test on a small Sn-fragment inside real MM charges
    cluster, roles = build_busn12_cluster(include_counterions=True)
    film = pack_amorphous_film(cluster, roles, n_cages=8, target_density_g_cm3=1.85, seed=11)
    part = partition_qmmm_region(
        film,
        center_angstrom=film.cage_centers_angstrom[0],
        qm_radius_angstrom=6.0,
        mm_cutoff_angstrom=12.0,
        mm_charge_blur_angstrom=0.85,
        target_cluster_id=0,
    )
    h2o = build_molecule_from_smiles("O")
    part.qm_atoms = Atoms(
        symbols=h2o.get_chemical_symbols(),
        positions=h2o.get_positions() + film.cage_centers_angstrom[0],
    )
    # Break radial symmetry slightly so external field induces a clean shift
    part.mm_charges_e = np.array([+0.5, -0.5, +0.4, -0.4], dtype=float)
    part.mm_coords_angstrom = np.array(
        [
            film.cage_centers_angstrom[0] + [3.2, 0.0, 0.0],
            film.cage_centers_angstrom[0] + [-3.2, 0.0, 0.0],
            film.cage_centers_angstrom[0] + [0.0, 3.5, 0.0],
            film.cage_centers_angstrom[0] + [0.0, -3.5, 0.0],
        ]
    )
    part.mm_radii_angstrom = np.full(4, 0.85)

    oracle = QMMMOracle(QMOracleConfig(backend="pyscf", method="HF", basis="sto-3g"))
    res = oracle.evaluate_embedded(part, charge=0, spin=0, compute_forces=True)
    assert res.converged is True
    assert abs(res.env_shift_ev) > 1e-4
    assert res.qm_forces_ev_a is not None
    assert res.qm_forces_ev_a.shape == (len(part.qm_atoms), 3)
    assert np.all(np.isfinite(res.qm_forces_ev_a))


def test_qmmm_bond_cleavage_scan():
    cluster, roles = build_busn12_cluster(include_counterions=True)
    film = pack_amorphous_film(cluster, roles, n_cages=8, target_density_g_cm3=1.85, seed=11)
    part = partition_qmmm_region(
        film,
        center_angstrom=film.cage_centers_angstrom[0],
        qm_radius_angstrom=4.5,
        mm_cutoff_angstrom=12.0,
        mm_charge_blur_angstrom=0.85,
        target_cluster_id=0,
    )
    frag = build_molecule_from_smiles("C[Sn](O)(O)O")
    part.qm_atoms = Atoms(
        symbols=frag.get_chemical_symbols(),
        positions=frag.get_positions() + film.cage_centers_angstrom[0],
    )
    syms = part.qm_atoms.get_chemical_symbols()
    sn_idx = syms.index("Sn")
    c_idx = syms.index("C")
    leaving = [c_idx] + [i for i, s in enumerate(syms) if s == "H" and np.linalg.norm(part.qm_atoms.positions[i] - part.qm_atoms.positions[c_idx]) < 1.3]

    oracle = QMMMOracle(QMOracleConfig(backend="pyscf", method="HF", basis="sto-3g"))
    scan = oracle.scan_bond_cleavage(
        part,
        anchor_idx=sn_idx,
        leaving_group_indices=leaving,
        charge=0,
        spin=0,
        stretch_distances_angstrom=(0.0, 0.8),
    )
    assert len(scan["bond_lengths_a"]) == 2
    assert scan["barrier_qmmm_ev"] > 0.0


def test_whole_cluster_mm_cavity_potential_and_dielectric_ip_ea_renormalization(tmp_path):
    """Gold-standard physics gate:
    1. Whole-cluster neutral MM shell eliminates the +6 V cut-boundary artifact (|V_cav| < 1.5 V).
    2. C-PCM + whole-cluster MM lowers VIP (VIP_qmmm < VIP_vac), raises VEA (VEA_qmmm > VEA_vac),
       and narrows the solid-state transport gap (VIP_qmmm - VEA_qmmm < VIP_vac - VEA_vac).
    3. First-principles DFT partial charges cache cleanly and preserve exact neutrality.
    """
    from qmmm_engine.core.potentials import compute_dft_partial_charges, estimate_mm_charges

    # 1. Whole-cluster neutral MM shell cavity potential across pockets in a 27-cage (3x3x3) film
    cluster, roles = build_busn12_cluster(include_counterions=True)
    film = pack_amorphous_film(cluster, roles, n_cages=27, target_density_g_cm3=1.85, seed=42)
    v_cavs = []
    for cid in range(6):
        part = partition_qmmm_region(
            film,
            center_angstrom=film.cage_centers_angstrom[cid],
            qm_radius_angstrom=6.0,
            mm_cutoff_angstrom=18.0,
            mm_charge_blur_angstrom=0.85,
            target_cluster_id=cid,
        )
        assert abs(float(np.sum(part.mm_charges_e))) < 1e-8
        assert abs(part.cavity_potential_v) < 1.5, f"Spurious cavity potential: {part.cavity_potential_v} V"
        v_cavs.append(part.cavity_potential_v)
    assert abs(float(np.mean(v_cavs))) < 0.8

    # 2. Dielectric IP/EA & band-gap renormalization on a small polar molecule inside real whole-cluster MM
    part0 = partition_qmmm_region(
        film,
        center_angstrom=film.cage_centers_angstrom[0],
        qm_radius_angstrom=6.0,
        mm_cutoff_angstrom=18.0,
        mm_charge_blur_angstrom=0.85,
        target_cluster_id=0,
    )
    probe = build_molecule_from_smiles("O")
    part0.qm_atoms = Atoms(
        symbols=probe.get_chemical_symbols(),
        positions=probe.get_positions() + film.cage_centers_angstrom[0],
    )
    oracle = QMMMOracle(
        QMOracleConfig(
            backend="pyscf",
            method="PBE0",
            basis="def2-svp",
            enable_pcm_screening=True,
            dielectric_eps=2.25,
        )
    )
    ipea = oracle.compute_vertical_ip_ea(part0, use_density_fit=True)
    assert ipea["vip_qmmm_ev"] < ipea["vip_vacuum_ev"] - 0.5
    assert ipea["vea_qmmm_ev"] > ipea["vea_vacuum_ev"] + 0.5
    assert ipea["gap_qmmm_ev"] < ipea["gap_vacuum_ev"] - 1.0

    # 3. First-principles DFT partial charges + JSON cache round-trip
    cache_file = tmp_path / "dft_charges.json"
    q_h2o = compute_dft_partial_charges(
        probe,
        roles=["h2o", "h2o", "h2o"],
        method="PBE0",
        basis="def2-svp",
        species_key="h2o",
        cache_path=cache_file,
    )
    assert cache_file.exists()
    assert abs(float(np.sum(q_h2o))) < 1e-8
    syms = probe.get_chemical_symbols()
    assert q_h2o[syms.index("O")] < -0.2
    q_loaded = estimate_mm_charges(probe, roles=["h2o", "h2o", "h2o"], dft_charge_cache=cache_file)
    assert abs(float(np.sum(q_loaded))) < 1e-8
    assert q_loaded[syms.index("O")] < -0.2


