"""Short-range order: Crystal.correlations() and
displacement_correlations() with dc.Neighbourhood. Checked against an
independent count in NumPy (random and ordered alloys) and against crystals
whose displacement correlations are known exactly (+1, -1).

    DIFFUSE_PYTHON_PATH=<build>/python pytest tests/python/test_wp3_correlations.py
"""

from __future__ import annotations

import numpy as np
import pytest

from test_crystal_save_export import NICKEL

FCC_SITES = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])   # as in nickel.cell


@pytest.fixture
def dc(suite):
    import diffuse
    return diffuse


def fcc(dc, names_per_site, n=6, shift=None):
    """An fcc crystal of n^3 cells in DISCUS's order (site fastest, then
    x, y, z), names per site, optional displacement per atom (lattice units)."""
    cells = np.array([(x, y, z) for z in range(n) for y in range(n) for x in range(n)], float)
    pos = (cells[:, None, :] + FCC_SITES[None, :, :]).reshape(-1, 3)
    if shift is not None:
        pos = pos + shift
    names = np.tile(np.asarray(names_per_site), n ** 3)
    return dc.make_crystal((3.6, 3.6, 3.6, 90, 90, 90), names, pos, cells=(n, n, n),
                           b_iso=0.5)


def alpha_numpy(names, i, j, a, b):
    """Warren-Cowley alpha as chem corr occ defines it, from pairs (i, j)."""
    ia, ib = names[i] == a, names[i] == b
    ja, jb = names[j] == a, names[j] == b
    use = (ia | ib) & (ja | jb)
    aa = np.sum(use & ia & ja)
    ab = np.sum(use & ((ia & jb) | (ib & ja)))
    n = use.sum()
    theta = (2 * aa + ab) / (2 * n)
    return (aa / n - theta ** 2) / (theta * (1 - theta)), n


def vector_pairs(n, s1, s2, d):
    """Atom indices (i, j) for a site vector in an fcc crystal of n^3 cells
    in DISCUS's order, with periodic boundaries."""
    c = np.array([(x, y, z) for z in range(n) for y in range(n) for x in range(n)])
    t = (c + np.asarray(d)) % n
    i = (s1 - 1) + 4 * (c[:, 0] + n * (c[:, 1] + n * c[:, 2]))
    j = (s2 - 1) + 4 * (t[:, 0] + n * (t[:, 1] + n * t[:, 2]))
    return i, j


def test_random_alloy_matches_numpy(dc):
    """Distance and vector neighbourhoods give the alpha of a direct count."""
    ni = dc.read_structure(NICKEL, supercell=(8, 8, 8))
    alloy = ni.replace("NI", "AU", 0.4, seed=11)
    N = dc.Neighbourhood
    nbs = [N.by_distance((0.5, 0.5, 0), 0.1), N.by_distance((1, 0, 0), 0.1),
           N.by_vectors((1, 2, (0, 0, 0))), N.by_vectors((1, 1, (1, 0, 0)))]
    c = alloy.correlations(nbs, "NI", "AU")
    names = alloy.atoms()[0]
    # distances: the pairs of neighbours()
    for k, d in ((0, 3.5234 / 2 ** 0.5), (1, 3.5234)):
        nb = alloy.neighbours(d + 0.05, d - 0.05)
        al, n = alpha_numpy(names, nb.i, nb.j, "NI", "AU")
        assert c.alpha[k] == pytest.approx(al, abs=1e-9)
        assert c.pairs[k] == n
    # vectors: by index arithmetic (DISCUS also counts them backwards, which
    # doubles every count and leaves alpha as it is)
    for k, (s1, s2, d) in ((2, (1, 2, (0, 0, 0))), (3, (1, 1, (1, 0, 0)))):
        i, j = vector_pairs(8, s1, s2, d)
        al, n = alpha_numpy(names, i, j, "NI", "AU")
        assert c.alpha[k] == pytest.approx(al, abs=1e-9)
        assert c.pairs[k] in (n, 2 * n)
    assert np.all(np.abs(c.alpha) < 0.1)                     # random
    np.testing.assert_allclose(c.p_aa + c.p_ab + c.p_bb, 1, atol=2e-4)


def test_ordered_alloy(dc):
    """L1_0 CuAu: Cu layers (sites 1, 4: z = 0) and Au layers (sites 2, 3:
    z = 1/2). Nearest neighbours within the layers (Cu-Cu and Au-Au):
    alpha = +1; between the layers: -1. Pairs of one kind only (Cu-Cu)
    carry no information: DISCUS gives 0."""
    cr = fcc(dc, ["CU", "AU", "AU", "CU"])
    N = dc.Neighbourhood
    c = cr.correlations([N.by_vectors((1, 4, (0, 0, 0)), (2, 3, (0, 0, 0))),
                         N.by_vectors((1, 2, (0, 0, 0))),
                         N.by_vectors((1, 4, (0, 0, 0)))], "CU", "AU")
    np.testing.assert_allclose(c.alpha, [1.0, -1.0, 0.0], atol=1e-9)
    np.testing.assert_allclose(c.p_ab, [0.0, 1.0, 0.0])
    np.testing.assert_allclose(c.p_aa, [0.5, 0.0, 1.0])
    assert c.as_dict()[c.labels[1]] == pytest.approx(-1.0)


def test_displacement_correlations_exact(dc):
    """Sites 1 and 4 of a cell share one random displacement (+1), or
    move opposite to each other (-1); sites 1 and 2 are independent (about
    0)."""
    rng = np.random.default_rng(3)
    n = 6
    d = rng.normal(scale=0.02, size=(n ** 3, 3))
    for sign, expect in ((1, 1.0), (-1, -1.0)):
        shift = np.zeros((n ** 3, 4, 3))
        shift[:, 0] = d
        shift[:, 3] = sign * d
        shift[:, 1] = rng.normal(scale=0.02, size=(n ** 3, 3))
        cr = fcc(dc, ["CU"] * 4, n, shift.reshape(-1, 3))
        N = dc.Neighbourhood
        r = cr.displacement_correlations([N.by_vectors((1, 4, (0, 0, 0))),
                                          N.by_vectors((1, 4, (0, 0, 0)),
                                                       direction=((1, 0, 0), (1, 0, 0))),
                                          N.by_vectors((1, 2, (0, 0, 0)))])
        assert r.correlation[0] == pytest.approx(expect, abs=1e-6)
        assert r.correlation[1] == pytest.approx(expect, abs=1e-6)
        assert abs(r.correlation[2]) < 0.15
        assert (r.pairs > 0).all()


def test_thermal_snapshot_matches_numpy(dc):
    """A thermal snapshot: the correlations DISCUS gives equal those
    computed in NumPy from the displacements (each site's mean removed);
    independent displacements give about 0. Needs the DISCUS fix for
    "all directions", which used to divide by the projected instead of
    the full displacement."""
    n = 8
    ni = dc.read_structure(NICKEL, supercell=(n, n, n))
    hot = ni.thermal_displacements(seed=5)
    N = dc.Neighbourhood
    r = hot.displacement_correlations([N.by_vectors((1, 2, (0, 0, 0))),
                                       N.by_vectors((1, 2, (0, 0, 0)), direction=(1, 0, 0)),
                                       N.by_vectors((1, 1, (1, 0, 0)), direction=(0, 1, 0))])
    u = (hot.positions() - ni.positions()).reshape(-1, 4, 3)
    u = (u - u.mean(axis=0)).reshape(-1, 3)
    for k, (s1, s2, d, axis) in enumerate([(1, 2, (0, 0, 0), None), (1, 2, (0, 0, 0), 0),
                                           (1, 1, (1, 0, 0), 1)]):
        i, j = vector_pairs(n, s1, s2, d)
        if s1 != s2:                       # DISCUS also counts the vector backwards
            i, j = np.concatenate([i, j]), np.concatenate([j, i])
        if axis is None:
            ref = np.sum(u[i] * u[j]) / np.sqrt(np.sum(u[i] ** 2) * np.sum(u[j] ** 2))
        else:
            ref = np.sum(u[i, axis] * u[j, axis]) / np.sqrt(np.sum(u[i, axis] ** 2) *
                                                            np.sum(u[j, axis] ** 2))
        assert r.correlation[k] == pytest.approx(ref, abs=1e-6)
    assert np.all(np.abs(r.correlation) < 0.1)


def test_errors(dc):
    cr = fcc(dc, ["CU", "AU", "AU", "CU"], n=2)
    N = dc.Neighbourhood
    nb = N.by_vectors((1, 2, (0, 0, 0)))
    with pytest.raises(ValueError, match="different"):
        cr.correlations(nb, "CU", "CU")
    with pytest.raises(ValueError, match="no atom type"):
        cr.correlations(nb, "CU", "AG")
    with pytest.raises(ValueError, match="site 5"):
        cr.correlations(N.by_vectors((1, 5, (0, 0, 0))), "CU", "AU")
    with pytest.raises(ValueError):
        N.by_vectors((1, 2, (0.5, 0, 0)))
    with pytest.raises(ValueError):
        N.by_distance((1, 0), 0.1)
    with pytest.raises(TypeError):
        cr.correlations(["x"], "CU", "AU")


def test_plots(dc):
    import matplotlib
    matplotlib.use("Agg")
    cr = fcc(dc, ["CU", "AU", "AU", "CU"], n=3)
    N = dc.Neighbourhood
    nbs = [N.by_vectors((1, 4, (0, 0, 0))), N.by_distance((0.5, 0.5, 0))]
    c = cr.correlations(nbs, "CU", "AU")
    c.plot()
    assert "CU-AU" in repr(c)
    r = cr.thermal_displacements(seed=1).displacement_correlations(nbs[:1])
    r.plot()
    assert repr(r)


# ---------------------------------------------------------- average structure
@pytest.mark.parametrize("per_type", [False, True])
def test_average_structure_matches_numpy(dc, per_type):
    """chem aver against the mean and spread of the positions per site
    (and type), and the occupancy per site."""
    n = 6
    ni = dc.read_structure(NICKEL, supercell=(n, n, n))
    cr = ni.replace("NI", "AU", 0.3, seed=5).thermal_displacements(seed=2)
    av = cr.average_structure(per_type=per_type)
    names = cr.atoms()[0].reshape(-1, 4)
    ideal = ni.positions().reshape(-1, 4, 3)
    frac = (cr.positions().reshape(-1, 4, 3) - ideal) + FCC_SITES     # within one cell
    assert len(av) == 8
    for row in range(len(av)):
        site, name = av.site[row] - 1, av.names[row]
        on = names[:, site] == name
        x = frac[on, site] if per_type else frac[:, site]
        np.testing.assert_allclose(av.position[row], x.mean(axis=0), atol=1e-9)
        np.testing.assert_allclose(av.sigma[row], x.std(axis=0), atol=1e-9)
        assert av.occupancy[row] == pytest.approx(on.mean(), abs=1e-12)


def test_average_structure_ordered_and_to_crystal(dc):
    """An ideal supercell gives its unit cell back exactly; to_crystal()
    builds it, with occupancies and B from the spread."""
    cr = fcc(dc, ["CU", "AU", "AU", "CU"], n=4)
    av = cr.average_structure()
    np.testing.assert_allclose(av.position, FCC_SITES, atol=1e-12)
    np.testing.assert_allclose(av.sigma, 0, atol=1e-12)
    np.testing.assert_allclose(av.occupancy, 1)
    assert av.names.tolist() == ["CU", "AU", "AU", "CU"]
    ni = dc.read_structure(NICKEL, supercell=(6, 6, 6))
    alloy = ni.replace("NI", "AU", 0.25, seed=1).thermal_displacements(seed=1)
    av = alloy.average_structure()
    unit = av.to_crystal()
    names, xyz = unit.atoms()
    assert unit.natoms == 8 and sorted(set(names)) == ["AU", "NI"]
    np.testing.assert_allclose(xyz, av.position, atol=1e-9)
    _n, b, occ = unit.atom_types()
    assert np.all(b > 0) and np.all((occ > 0) & (occ < 1))
    import matplotlib
    matplotlib.use("Agg")
    av.plot()
    assert "occ" in repr(av)


def test_many_distance_neighbourhoods(dc):
    """Several distance neighbourhoods in one call. DISCUS never enlarged
    the arrays of distance definitions, so a second one wrote past their
    end (heap corruption, a crash some calls later); fixed in
    chem_set_neig. Each result equals the same neighbourhood on its own."""
    ni = dc.read_structure(NICKEL, supercell=(6, 6, 6))
    alloy = ni.replace("NI", "AU", 0.5, seed=2)
    N = dc.Neighbourhood
    shells = [(0.5, 0.5, 0), (1, 0, 0), (1, 0.5, 0.5), (1, 1, 0), (1.5, 0.5, 0)]
    nbs = [N.by_vectors((1, 2, (0, 0, 0)))] + [N.by_distance(s) for s in shells]
    for _ in range(5):
        together = alloy.correlations(nbs, "NI", "AU")
    alone = [alloy.correlations([nb], "NI", "AU").alpha[0] for nb in nbs]
    np.testing.assert_allclose(together.alpha, alone, atol=1e-12)
    assert (together.pairs > 0).all()
