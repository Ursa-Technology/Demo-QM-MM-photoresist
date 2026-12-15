import numpy as np
from qmmm_engine.core.film_builder import (
    build_busn12_cluster,
    build_molecule_from_smiles,
    pack_amorphous_film,
)
from qmmm_engine.core.potentials import SurrogatePotential, estimate_mm_charges


def test_busn12_cluster_stoichiometry_and_geometry():
    atoms, roles = build_busn12_cluster(include_counterions=True)
    syms = atoms.get_chemical_symbols()
    assert syms.count("Sn") == 12
    assert syms.count("C") == 48
    assert syms.count("O") == 22  # 14 mu-O + 6 mu-OH + 2 OH- counterions
    assert len(atoms) == len(roles)

    # Ensure no unphysical atomic overlaps (< 0.85 A)
    dists = atoms.get_all_distances()
    np.fill_diagonal(dists, np.inf)
    assert float(np.min(dists)) > 0.85


def test_smiles_builder_works_for_cmp_and_ambient():
    bta = build_molecule_from_smiles("c1ccc2[nH]nnc2c1")
    assert len(bta) == 14
    h2o = build_molecule_from_smiles("O")
    assert len(h2o) == 3


def test_pack_amorphous_film_density_and_charges():
    cluster, roles = build_busn12_cluster(include_counterions=True)
    film = pack_amorphous_film(cluster, roles, n_cages=8, target_density_g_cm3=1.85, seed=7)
    assert abs(film.density_g_cm3 - 1.85) < 0.08
    assert len(film.cage_centers_angstrom) == 8

    charges = estimate_mm_charges(film.atoms, film.roles)
    assert abs(float(np.sum(charges))) < 1e-8

    pot = SurrogatePotential("analytical_fallback")
    film.atoms.calc = pot.get_calculator()
    energy = film.atoms.get_potential_energy()
    assert np.isfinite(energy)
