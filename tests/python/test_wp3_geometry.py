"""Geometry in the crystal's metric: metric tensors, reciprocal lattice,
to_reciprocal / to_direct / cross / project / length / angle, find_atoms,
symmetry_operations and site_symmetry.

Each is checked against the DISCUS command that does the same (d2r, r2d,
vprod, project, find env, wyckoff: the numbers in res[] and env[]) and,
where there is one, against an independent calculation (ASE, gemmi, brute
force).

    DIFFUSE_PYTHON_PATH=<build>/python pytest tests/python/test_wp3_geometry.py
"""

from __future__ import annotations

import numpy as np
import pytest


@pytest.fixture
def dc(suite):
    import diffuse
    return diffuse


TRICLINIC = (5.1, 6.2, 7.3, 81.0, 97.0, 103.0)


def triclinic(dc, cells=(3, 3, 3)):
    return dc.crystal_from_sites(TRICLINIC, "P1", [dc.Site("O", 0.1, 0.2, 0.3)], supercell=cells)


def anatase(dc, cells=(2, 2, 2)):
    return dc.crystal_from_sites(
        lattice=(3.7852, 3.7852, 9.5139, 90, 90, 90), space_group="I41/amd", origin_choice=1,
        sites=[dc.Site("TI4+", 0, 0, 0), dc.Site("O2-", 0, 0, 0.20806)], supercell=cells)


def res(dc, command: str) -> np.ndarray:
    """Run a DISCUS command in the discus menu and read res[1..res[0]]."""
    s = dc.session()
    s.run(f"discus\n{command}\nexit\n")
    n = int(round(s.value("res[0]")))
    return np.array([s.value(f"res[{i}]") for i in range(1, n + 1)])


def vec(v) -> str:
    return ", ".join(repr(float(x)) for x in v)


U = np.array([1.0, -2.0, 0.5])
V = np.array([0.3, 1.0, 2.0])


# ------------------------------------------------------------------ metric
def test_metric_tensors_and_reciprocal_lattice(dc):
    """G against the Cartesian lattice vectors, G* = G^-1, and the
    reciprocal lattice against ASE (which has no 2 pi either)."""
    from ase.cell import Cell
    cr = triclinic(dc)
    a = cr.lattice_vectors()
    assert np.allclose(cr.metric_tensor(), a @ a.T, atol=1e-12)
    assert np.allclose(cr.metric_tensor() @ cr.reciprocal_metric_tensor(), np.eye(3), atol=1e-12)
    assert np.isclose(np.sqrt(np.linalg.det(cr.metric_tensor())), cr.volume)
    assert np.allclose(a @ cr.reciprocal_vectors().T, np.eye(3), atol=1e-12)
    ase_rec = Cell.fromcellpar(TRICLINIC).reciprocal()
    assert np.allclose(cr.reciprocal_lattice(), Cell(ase_rec).cellpar(), atol=1e-10)


def test_metric_against_discus_d2r(dc):
    """d2r with unit vectors gives the columns of G; r2d those of G*."""
    cr = triclinic(dc)
    cr.atoms()                                  # DISCUS holds this crystal
    for i, e in enumerate(np.eye(3)):
        assert np.allclose(res(dc, f"d2r {vec(e)}")[:3], cr.metric_tensor()[:, i], rtol=1e-6)
        assert np.allclose(res(dc, f"r2d {vec(e)}")[:3], cr.reciprocal_metric_tensor()[:, i],
                           rtol=1e-6, atol=1e-12)


# ----------------------------------------------------------------- vectors
def test_to_reciprocal_and_back(dc):
    cr = triclinic(dc)
    cr.atoms()
    assert np.allclose(cr.to_reciprocal(U), res(dc, f"d2r {vec(U)}")[:3], rtol=1e-6)
    assert np.allclose(cr.to_direct(U), res(dc, f"r2d {vec(U)}")[:3], rtol=1e-6)
    many = np.array([U, V, U + V])
    assert cr.to_reciprocal(many).shape == (3, 3)
    assert np.allclose(cr.to_direct(cr.to_reciprocal(many)), many)
    # d2r's second result: the vector divided by both lengths
    h = cr.to_reciprocal(U)
    scaled = h / (cr.length(U) * cr.length(h, "reciprocal"))
    assert np.allclose(scaled, res(dc, f"d2r {vec(U)}")[3:], rtol=1e-6)


def test_length_and_angle(dc):
    cr = triclinic(dc)
    a, b, c, al, be, ga = TRICLINIC
    assert np.isclose(cr.length([0, 0, 1]), c)
    assert np.allclose(cr.length(np.eye(3)), [a, b, c])
    assert np.isclose(cr.angle([0, 1, 0], [0, 0, 1]), al)
    assert np.isclose(cr.angle([1, 0, 0], [0, 1, 0]), ga)
    ar = cr.reciprocal_lattice()
    assert np.isclose(cr.length([1, 0, 0], "reciprocal"), ar[0])
    assert np.isclose(cr.angle([1, 0, 0], [0, 0, 1], "reciprocal"), ar[4])
    # Cartesian check: d(hkl) = 1 / |h|
    h = np.array([1, 2, -1])
    g = h @ cr.reciprocal_vectors()
    assert np.isclose(cr.length(h, "reciprocal"), np.linalg.norm(g))
    with pytest.raises(ValueError):
        cr.angle([0, 0, 0], [1, 0, 0])


@pytest.mark.parametrize("space", ["ddd", "rrd", "drr", "rdd", "rrr"])
def test_cross_against_discus_vprod(dc, space):
    cr = triclinic(dc)
    cr.atoms()
    assert np.allclose(cr.cross(U, V, space), res(dc, f"vprod {vec(U)}, {vec(V)}, {space}"),
                       rtol=1e-6, atol=1e-10)


def test_cross_cartesian(dc):
    """For direct u and v: Cartesian (u x v) equals the result in Cartesian."""
    cr = triclinic(dc)
    a = cr.lattice_vectors()
    w = cr.cross(U, V)
    assert np.allclose(w @ a, np.cross(U @ a, V @ a))
    # reciprocal result: the components along a*, b*, c*
    assert np.allclose(cr.cross(U, V, "ddr") @ cr.reciprocal_vectors(), np.cross(U @ a, V @ a))
    assert np.allclose(cr.cross(np.array([U, V]), np.array([V, U])), [w, -w])


@pytest.mark.parametrize("space", ["dddd", "rrrr", "drdr", "rddd"])
def test_project_against_discus(dc, space):
    """The perpendicular part and the angle agree with DISCUS's project."""
    cr = triclinic(dc)
    cr.atoms()
    r = res(dc, f"project {vec(U)}, {vec(V)}, {space}")
    p = cr.project(U, V, space)
    assert np.allclose(p.perpendicular, r[3:6], rtol=1e-6, atol=1e-10)
    assert np.isclose(p.angle, r[6], atol=1e-5)
    # u = parallel + perpendicular, parallel along v, perpendicular normal to v
    q = cr.project(U, V)
    assert np.allclose(q.parallel + q.perpendicular, U)
    assert np.isclose(cr.angle(q.parallel, V), 180.0, atol=1e-5)   # u.v < 0 here
    assert np.isclose(np.einsum("i,ij,j", q.perpendicular, cr.metric_tensor(), V), 0, atol=1e-10)


@pytest.mark.parametrize("space", ["dddd", "rrrr", "drdr", "rddd"])
def test_discus_project_parallel_part(dc, space):
    """Fixed DISCUS bug (Dec 2026, metric.f90, do_proj): the parallel part
    was v / (u.v) / (v.v) instead of v (u.v) / (v.v)."""
    cr = triclinic(dc)
    cr.atoms()
    r = res(dc, f"project {vec(U)}, {vec(V)}, {space}")
    assert np.allclose(r[:3], cr.project(U, V, space).parallel, rtol=1e-6, atol=1e-10)


def test_vector_input_checks(dc):
    cr = triclinic(dc)
    with pytest.raises(ValueError, match="3 components"):
        cr.to_reciprocal([1, 2])
    with pytest.raises(ValueError, match="space"):
        cr.cross(U, V, "dd")
    with pytest.raises(ValueError, match="space"):
        cr.project(U, V, "dxdd")
    assert np.allclose(cr.cross(U, V, "reciprocal"), cr.cross(U, V, "rrr"))


# ------------------------------------------------------------- find_atoms
def discus_find(dc, names: str, center, rmin, rmax):
    """find env in DISCUS: atom numbers (0-based) and distances."""
    d = res(dc, f"find env, {names}, {vec(center)}, {rmin!r}, {rmax!r}")
    s = dc.session()
    lines = "\n".join(f"i[{k + 1}] = env[{k + 1}]" for k in range(len(d)))
    s.run(f"discus\n{lines}\nexit\n")
    idx = np.array([int(round(s.value(f"i[{k + 1}]"))) - 1 for k in range(len(d))], int)
    return idx, d


def same_set(a_idx, a_d, b_idx, b_d):
    """The same (atom, distance) pairs, whatever the order of equal distances."""
    a = sorted(zip(np.round(a_d, 5).tolist(), a_idx.tolist()))
    b = sorted(zip(np.round(b_d, 5).tolist(), b_idx.tolist()))
    return a == b


@pytest.mark.parametrize("center", [(0, 0, 0), (0.5, 0.5, 0.5), (1.3, 0.7, 1.9), (0.05, 1.95, 0.1)])
def test_find_atoms_against_discus(dc, center):
    cr = anatase(dc)
    found = cr.find_atoms(center, rmax=3.2)
    idx, d = discus_find(dc, "all", center, 0.0, 3.2)
    assert len(found) == len(idx) > 0
    assert same_set(found.index, found.distance, idx, d)
    assert np.all(np.diff(found.distance) >= 0)
    # positions and vectors are consistent with the distances
    assert np.allclose(np.linalg.norm(found.vector, axis=1), found.distance)
    assert np.allclose((found.position - found.center) @ cr.lattice_vectors(), found.vector)


def test_find_atoms_by_name_and_shell(dc):
    cr = anatase(dc)
    octa = cr.find_atoms((0, 0, 0), rmax=2.1, atoms="O2-")
    assert octa.counts() == {"O2-": 6}
    assert np.allclose(np.sort(octa.distance), [1.934] * 4 + [1.979] * 2, atol=2e-3)
    idx, d = discus_find(dc, "O2-", (0, 0, 0), 1.95, 4.0)
    shell = cr.find_atoms((0, 0, 0), rmin=1.95, rmax=4.0, atoms="O2-")
    assert same_set(shell.index, shell.distance, idx, d)
    assert np.all(shell.names == "O2-")


def test_find_atoms_periodic_and_finite(dc):
    """Across the boundary, periodic; without periodic boundaries the atoms
    of the other side are missing (DISCUS: set mode, ..., crystal)."""
    cr = anatase(dc)
    corner = cr.positions().min(axis=0) - 0.01      # the crystal runs from -1 to 1
    periodic = cr.find_atoms(corner, rmax=3.0)
    finite = cr.find_atoms(corner, rmax=3.0, periodic=False)
    assert len(finite) < len(periodic)
    assert set(finite.index) <= set(periodic.index)
    # brute force without periodic boundaries
    xyz = cr.positions()
    d = np.linalg.norm((xyz - corner) @ cr.lattice_vectors(), axis=1)
    assert sorted(np.flatnonzero(d <= 3.0)) == sorted(finite.index.tolist())


def test_find_atoms_images_larger_than_crystal(dc):
    """A radius larger than the crystal finds periodic images of one atom
    several times, at the right distances."""
    cr = triclinic(dc, cells=(1, 1, 1))
    found = cr.find_atoms((0.1, 0.2, 0.3), rmax=8.0)
    assert np.all(found.index == 0)
    # every lattice vector shorter than 8 A, and zero
    n = np.mgrid[-3:4, -3:4, -3:4].reshape(3, -1).T
    lengths = np.sort(cr.length(n))
    assert np.allclose(found.distance, lengths[lengths <= 8.0])


def test_find_atoms_nanoparticle(dc):
    """cut() leaves vacancies (VOID) outside the sphere: never found."""
    cr = anatase(dc, cells=(4, 4, 3)).cut("sphere", radius=6.0)
    names, xyz = cr.atoms()
    real = names != "VOID"
    center = xyz[np.flatnonzero(real)[0]]
    found = cr.find_atoms(center, rmax=4.0, periodic=False)
    d = np.linalg.norm((xyz - center) @ cr.lattice_vectors(), axis=1)
    assert sorted(found.index.tolist()) == sorted(np.flatnonzero((d <= 4.0) & real).tolist())
    assert len(found) > 5 and "VOID" not in found.counts()


def test_find_atoms_checks(dc):
    cr = anatase(dc)
    with pytest.raises(ValueError):
        cr.find_atoms((0, 0, 0), rmax=1.0, rmin=2.0)
    with pytest.raises(ValueError, match="one point"):
        cr.find_atoms([(0, 0, 0), (1, 1, 1)], rmax=1.0)


# --------------------------------------------------------------- symmetry
GROUPS = [
    # lattice, space group, origin, positions with (multiplicity, point group)
    ((3.7852, 3.7852, 9.5139, 90, 90, 90), "I41/amd", 1,
     [((0, 0, 0), 4, "-4 2 m"), ((0, 0, 0.20806), 8, "m m 2"), ((0.1, 0.2, 0.3), 32, "1"),
      ((0, 0.25, 0.3), 16, "m")]),
    ((3.524, 3.524, 3.524, 90, 90, 90), "Fm-3m", 1,
     [((0, 0, 0), 4, "m -3 m"), ((0.25, 0.25, 0.25), 8, "-4 3 m"), ((0.11, 0.23, 0.37), 192, "1"), ((0.1, 0.2, 0.3), 96, "m")]),
    ((3.21, 3.21, 5.21, 90, 90, 120), "P63/mmc", 1,
     [((1 / 3, 2 / 3, 0.25), 2, "-6 m 2"), ((0, 0, 0), 2, "-3 m 1"), ((0.11, 0.23, 0.37), 24, "1"), ((0.1, 0.2, 0.3), 12, "m")]),
    ((5.0, 6.0, 7.0, 90, 100, 90), "P21/c", 1,
     [((0, 0, 0), 2, "-1"), ((0.1, 0.2, 0.3), 4, "1")]),
]


def build(dc, lattice, group, origin):
    return dc.crystal_from_sites(lattice, group, [dc.Site("O", 0.11, 0.23, 0.37)],
                                 origin_choice=origin)


@pytest.mark.parametrize("lattice, group, origin, sites", GROUPS, ids=[g[1] for g in GROUPS])
def test_symmetry_operations_against_gemmi(dc, lattice, group, origin, sites):
    """The operations DISCUS uses are those of the space group (gemmi),
    each once, up to lattice translations."""
    gemmi = pytest.importorskip("gemmi")
    cr = build(dc, lattice, group, origin)
    ops = cr.symmetry_operations()
    assert np.allclose(ops[0], np.eye(4))
    ref = gemmi.find_spacegroup_by_name(group)
    gops = list(ref.operations())
    assert len(ops) == len(gops)

    def key(rot, tr):
        return (tuple(np.rint(rot).astype(int).ravel()), tuple(np.round(np.mod(tr, 1.0), 4) % 1.0))

    ours = {key(m[:3, :3], m[:3, 3]) for m in ops}
    theirs = {key(np.array(o.rot) / o.DEN, np.array(o.tran) / o.DEN) for o in gops}
    assert ours == theirs
    text = cr.symmetry_operations(as_text=True)
    assert text[0] == "x, y, z" and len(text) == len(ops)


@pytest.mark.parametrize("lattice, group, origin, sites", GROUPS, ids=[g[1] for g in GROUPS])
def test_site_symmetry_against_discus_wyckoff(dc, lattice, group, origin, sites):
    cr = build(dc, lattice, group, origin)
    ops = cr.symmetry_operations()
    for pos, mult, point in sites:
        site = cr.site_symmetry(pos)
        assert site.multiplicity == mult, (group, pos)
        assert site.point_group == point, (group, pos)
        assert site.group_order == len(ops)
        assert site.special == (mult < len(ops))
        r = res(dc, f"wyckoff {vec(pos)}")
        assert int(r[0]) == mult and int(r[1]) == len(site.operations) and int(r[2]) == len(ops)
        assert (site.operations + 1).tolist() == r[3:].astype(int).tolist()
        # each operation, with its lattice translation, keeps the position
        p4 = np.append(site.position, 1.0)
        for m in site.matrices:
            assert np.allclose(m @ p4, p4, atol=1e-5)
        # and the orbit has `multiplicity` distinct positions in the cell
        images = np.mod(np.einsum("nij,j->ni", ops, p4)[:, :3] + 1e-6, 1.0)
        assert len(np.unique(np.round(images, 4), axis=0)) == mult


def test_site_symmetry_first_cell_and_fixed(dc):
    cr = anatase(dc)
    site = cr.site_symmetry((1.5, 2.0, 0.20806))
    assert np.allclose(site.position, (0.5, 0.0, 0.20806))
    assert site.fixed == ("1/2", "0", "z")
    assert site.lattice_translation.any()
    general = cr.site_symmetry((0.1, 0.2, 0.3))
    assert general.fixed == ("x", "y", "z") and not general.special
    assert general.operations_xyz() == ["x, y, z"]
    assert "special" in repr(site) and "general" in repr(general)


def test_site_symmetry_of_a_crystal_made_from_arrays(dc):
    """make_crystal records the space group: the operations are there too."""
    cr = dc.make_crystal((4.0, 4.0, 4.0, 90, 90, 90), ["NI"], [(0, 0, 0)], space_group="Pm-3m")
    assert len(cr.symmetry_operations()) == 48
    assert cr.site_symmetry((0, 0, 0)).point_group == "m -3 m"
    assert cr.site_symmetry((0.5, 0.5, 0)).multiplicity == 3
