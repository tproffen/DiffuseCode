"""Analysing a crystal: neighbours(), coordination(), bond_lengths(),
bond_angles() and bond_valence(). Each is checked against DISCUS's own chem
commands (env counts, blen, bang, bval: same numbers, same histogram) and
against an independent NumPy calculation (brute-force neighbour search).

    DIFFUSE_PYTHON_PATH=<build>/python pytest tests/python/test_wp3_chem.py
"""

from __future__ import annotations

import re

import numpy as np
import pytest

from test_crystal_save_export import CUO, NICKEL
from test_wp3_structures import ANATASE


@pytest.fixture
def dc(suite):
    import diffuse
    return diffuse


def anatase(dc, cells=(4, 4, 2)):
    """Anatase as refined (Horn et al. 1972), not the 1924 file."""
    return dc.crystal_from_sites(
        lattice=(3.7852, 3.7852, 9.5139, 90, 90, 90), space_group="I41/amd", origin_choice=1,
        sites=[dc.Site("TI4+", 0, 0, 0), dc.Site("O2-", 0, 0, 0.20806)], supercell=cells)


def brute_force(cr, rmin, rmax):
    """All pairs (i, j, d) with rmin <= d <= rmax in a periodic supercell,
    by minimum image (the supercell is more than 2 rmax wide)."""
    xyz = cr.positions()
    cells = np.array(cr.supercell, float)
    lat = cr.lattice_vectors()
    diff = xyz[None, :, :] - xyz[:, None, :]
    diff -= np.round(diff / cells) * cells
    d = np.linalg.norm(diff @ lat, axis=2)
    i, j = np.nonzero((d >= rmin) & (d <= rmax) & ~np.eye(len(xyz), dtype=bool))
    return i, j, d[i, j]


def run_chem(dc, cr, commands: str) -> str:
    cr.atoms()                                          # loads it
    return dc.session().run(f"discus\nchem\n  set mode, quick, period\n{commands}\nexit\nexit\n")


_BLEN = re.compile(r"(\S+)\(\d+\)\s+-\s+(\S+)\(\d+\)\s+: d =\s*([-\d.]+) \+-\s*([-\d.]+) A "
                   r"\(Min =\s*([-\d.]+), Max =\s*([-\d.]+)\)\s*\(Pairs =\s*(\d+)\)")
_BANG = re.compile(r"(\S+)\(\d+\)\s+-\s+(\S+)\(\d+\)\s+: a =\s*([-\d.]+) \+-\s*([-\d.]+) Deg "
                   r"\(Min =\s*([-\d.]+), Max =\s*([-\d.]+)\)")


# ------------------------------------------------------------------ neighbours
@pytest.mark.parametrize("path, cells, rmax", [(ANATASE, (4, 4, 2), 3.5), (CUO, (4, 4, 4), 3.2)])
def test_neighbours_match_brute_force(dc, path, cells, rmax):
    """The same pairs and distances as a minimum-image search in NumPy
    (anatase: tetragonal; CuO: monoclinic)."""
    cr = dc.read_structure(path, supercell=cells)
    nb = cr.neighbours(rmax, 0.5)
    i, j, d = brute_force(cr, 0.5, rmax)
    ours = sorted(zip(nb.i.tolist(), nb.j.tolist(), np.round(nb.distance, 6).tolist()))
    ref = sorted(zip(i.tolist(), j.tolist(), np.round(d, 6).tolist()))
    assert ours == ref
    np.testing.assert_allclose(np.linalg.norm(nb.vector, axis=1), nb.distance, atol=1e-9)
    assert (nb.counts() >= 0).all() and nb.counts().sum() == len(nb)


def test_neighbours_selection_and_errors(dc):
    cr = anatase(dc)
    nb = cr.neighbours(2.1, center="TI4+", neighbour="O2-")
    names = cr.atoms()[0]
    assert set(nb.center_names) == {"TI4+"} and set(nb.neighbour_names) == {"O2-"}
    counts = nb.counts()
    assert (counts[names == "TI4+"] == 6).all() and (counts[names == "O2-"] == -1).all()
    with pytest.raises(ValueError):
        cr.neighbours(1.0, 2.0)
    with pytest.raises(ValueError):
        cr.neighbours(2.0, center="XX")


def test_coordination(dc):
    ni = dc.read_structure(NICKEL, supercell=(3, 3, 3))
    c = ni.coordination(2.6)
    assert c.as_dict()[("NI", "all")] == (12.0, 0.0)
    assert c.fractions[-1, 12] == 1.0
    ana = anatase(dc).coordination(2.1)
    d = ana.as_dict()
    assert d[("TI4+", "O2-")] == (6.0, 0.0) and d[("O2-", "TI4+")] == (3.0, 0.0)
    assert d[("TI4+", "TI4+")] == (0.0, 0.0)


def test_coordination_finite_crystal(dc):
    """Without periodic boundaries, atoms on the faces of the block lose
    neighbours; atoms inside keep all 12."""
    ni = dc.read_structure(NICKEL, supercell=(3, 3, 3))
    c = ni.coordination(2.6, periodic=False)
    i, j, d = brute_force(ni, 0.0, 2.6)              # periodic reference
    assert c.number.max() == 12 and c.number.min() < 12
    xyz = ni.positions()
    inner = np.all((xyz > xyz.min(axis=0) + 0.1) & (xyz < xyz.max(axis=0) - 0.1), axis=1)
    assert inner.sum() > 0
    assert (c.number[inner] == 12).all()
    # no pair crosses the boundary
    nb = ni.neighbours(2.6, periodic=False)
    np.testing.assert_allclose(nb.vector @ np.linalg.inv(ni.lattice_vectors()),
                               xyz[nb.j] - xyz[nb.i], atol=1e-9)
    assert len(nb) < len(i)


# ------------------------------------------------------------ bond lengths
@pytest.mark.parametrize("path, cells", [(ANATASE, (4, 4, 2)), (CUO, (3, 3, 3))])
def test_bond_lengths_match_chem_blen(dc, path, cells, tmp_path):
    """Same mean, sigma, min, max, number per pair and the same histogram as
    "chem blen all, all". Needs two DISCUS fixes: the minimum was always 0,
    and do_find_env left res[] (the distances blen reads) unsorted while it
    sorted the neighbour list, which mixed up the pairs of atom types."""
    cr = dc.read_structure(path, supercell=cells)
    bl = cr.bond_lengths(rmin=1.5, rmax=4.0, bins=250)
    out = run_chem(dc, cr, f"  set blen, 1.5, 4.0\n  set bin, 250\n  blen all, all, {tmp_path}/b.xy")
    ref = {(a, b): (tuple(map(float, rest[:4])), int(rest[4]))
           for a, b, *rest in _BLEN.findall(out) if int(rest[4]) > 0}
    ours = bl.as_dict()
    assert set(ours) == set(ref)
    for key, (m, s, lo, hi, n) in ours.items():
        assert ref[key][0] == pytest.approx((m, s, lo, hi), abs=1.5e-3)
        assert ref[key][1] == n
        assert lo > 1.5                                 # was always 0 in DISCUS
    data = np.loadtxt(tmp_path / "b.xy")
    np.testing.assert_allclose(data[:, 0], bl.r, atol=1e-4)
    np.testing.assert_array_equal(data[:, 1], bl.histogram)


def test_bond_lengths_anatase(dc):
    bl = anatase(dc).bond_lengths("TI4+", "O2-", rmax=2.1)
    m, s, lo, hi, n = bl.as_dict()[("TI4+", "O2-")]
    # four equatorial bonds at sqrt((a/2)^2 + (c*z - c/8 ...)), two apical at c*z
    assert hi == pytest.approx(9.5139 * 0.20806, abs=1e-9)
    assert n == 6 * 128 and bl.histogram.sum() == n
    assert lo == pytest.approx(1.9338, abs=1e-3)


# ------------------------------------------------------------- bond angles
def test_bond_angles_match_chem_bang(dc, tmp_path):
    cr = dc.read_structure(ANATASE, supercell=(4, 4, 2))
    ba = cr.bond_angles("TI4+", "O2-", rmin=0.5, rmax=2.2, range=(0.5, 180.5), bins=180)
    out = run_chem(dc, cr, "  set blen, 0.5, 2.2\n  set bang, 0.5, 180.5\n  set bin, 180\n"
                           f"  bang TI4+, O2-, O2-, {tmp_path}/a.xy")
    ref = {(a, b): tuple(map(float, rest)) for a, b, *rest in _BANG.findall(out)}
    m, s, lo, hi, n = ba.as_dict()[("O2-", "O2-")]
    assert ref[("O2-", "O2-")] == pytest.approx((m, s, lo, hi), abs=1.5e-3)
    assert n == 128 * 6 * 5
    data = np.loadtxt(tmp_path / "a.xy")
    np.testing.assert_allclose(data[:, 0], ba.angle, atol=1e-3)
    np.testing.assert_array_equal(data[:, 1], ba.histogram)


def test_bond_angles_octahedron(dc):
    """An ideal octahedron: 12 angles of 90 and 3 of 180 degrees per centre,
    each counted from both ends."""
    cr = dc.make_crystal((10, 10, 10, 90, 90, 90), ["TI", "O", "O", "O", "O", "O", "O"],
                         [[.5, .5, .5], [.7, .5, .5], [.3, .5, .5], [.5, .7, .5], [.5, .3, .5],
                          [.5, .5, .7], [.5, .5, .3]])
    ba = cr.bond_angles("TI", "O", rmax=2.5)
    assert sorted(np.round(ba.angles).tolist()) == [90.0] * 24 + [180.0] * 6
    assert set(ba.center.tolist()) == {0}


# ------------------------------------------------------------- bond valence
def test_bond_valence_table(dc):
    from diffuse.chem import bond_valence_table
    t = bond_valence_table()
    assert t[("Ti", 4, "O", -2)][0][:3] == (1.815, 0.37, "a")
    assert len(t) > 1000


def test_bond_valence_anatase(dc):
    bv = anatase(dc).bond_valence(2.5)
    d = bv.as_dict()
    # R0 = 1.815, B = 0.37 (Brown & Altermatt 1985): 4 x 1.934 A and 2 x 1.979 A
    assert d["TI4+"][0] == pytest.approx(4.18, abs=0.01) and d["TI4+"][1] < 1e-9
    assert d["O2-"][0] == pytest.approx(d["TI4+"][0] / 2, abs=1e-9)
    assert bv.parameters[("TI4+", "O2-")][:2] == (1.815, 0.37)
    assert bv.global_instability_index == pytest.approx(np.sqrt((0.18 ** 2 + 2 * 0.09 ** 2) / 3), abs=0.005)
    # by hand from the bond lengths
    bl = anatase(dc).bond_lengths("TI4+", "O2-", rmax=2.5).neighbours
    ti = bl.i == 0
    assert bv.sums[0] == pytest.approx(np.exp((1.815 - bl.distance[ti]) / 0.37).sum(), abs=1e-12)


def test_bond_valence_matches_chem_bval(dc):
    """DISCUS's "chem bval" (its own table, Ti4+-O2-: the same R0 and B)
    gives the same sums. It failed for every atom before the fix (an error
    flag set before the element lookup was never cleared; the neighbour's
    element was taken from the centre atom; anion centres found no
    parameters)."""
    cr = dc.read_structure(ANATASE, supercell=(4, 4, 2))
    bv = cr.bond_valence(2.1)
    names = cr.atoms()[0]
    for atom in (int(np.flatnonzero(names == "TI4+")[0]), int(np.flatnonzero(names == "O2-")[0])):
        out = run_chem(dc, cr, f"  bval atom, {atom + 1}, 2.1")
        value = float(re.search(r"Bond valence sum for \S+\s*:\s*([\d.]+)", out).group(1))
        assert value == pytest.approx(bv.sums[atom], abs=1e-4)


def test_bond_valence_options(dc):
    cr = dc.make_crystal((10, 10, 10, 90, 90, 90), ["NA", "CL"], [[0, 0, 0], [0.28, 0, 0]])
    with pytest.raises(ValueError, match="oxidation"):
        cr.bond_valence(3.0)
    bv = cr.bond_valence(3.0, oxidation_states={"NA": 1, "CL": -1}, periodic=False)
    assert bv.sums[0] == pytest.approx(np.exp((2.15 - 2.8) / 0.37), abs=1e-12)
    bv2 = cr.bond_valence(3.0, oxidation_states={"NA": 1, "CL": -1}, params={("Na", "Cl"): (2.0, 0.4)},
                          periodic=False)
    assert bv2.sums[1] == pytest.approx(np.exp((2.0 - 2.8) / 0.4), abs=1e-12)
    assert bv2.parameters[("NA", "CL")] == (2.0, 0.4, "given")


def test_plots(dc):
    import matplotlib
    matplotlib.use("Agg")
    cr = anatase(dc, (2, 2, 1))
    cr.neighbours(3.0).plot()
    cr.coordination(2.1).plot()
    cr.bond_lengths(rmax=3.0).plot()
    cr.bond_angles("TI4+", "O2-", rmax=2.1).plot()
    cr.bond_valence(2.5).plot()
    for r in (cr.neighbours(3.0), cr.coordination(2.1), cr.bond_lengths(rmax=3.0),
              cr.bond_angles("TI4+", "O2-", rmax=2.1), cr.bond_valence(2.5)):
        assert repr(r)
