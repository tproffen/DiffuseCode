"""WP3, stage B of the asymmetric unit: ``dc.Structure`` (build, CIF in
and out through gemmi) and ``Crystal.find_symmetry()`` through spglib.

References: DISCUS reading the golden ``.cell`` files (the structure found
by spglib must build the same unit cell, up to an origin shift), gemmi
reading the CIF that ``to_cif`` writes, and the anisotropic anatase test
structure (tensors turned into the new cell).

    DIFFUSE_PYTHON_PATH=<build>/python pytest tests/python/test_wp3_structure_symmetry.py
"""

from __future__ import annotations

import sys

import numpy as np
import pytest

from test_wp3_adp_molecules import ANATASE_ANIS, U_O, U_TI
from test_wp3_structures import ANATASE, STRUCTURES, assert_same_sites, sites, wrap

ANATASE_LATTICE = (3.785, 3.785, 9.514, 90, 90, 90)
# Two goldens have more symmetry than their file says (the atoms sit on
# the extra mirrors): spglib finds the supergroup.
SUPERGROUP = {"cmm2_scat": "Cmmm", "p4mm": "P4/mmm"}


@pytest.fixture
def dc(suite):
    import diffuse
    return diffuse


def same_up_to_shift(a, b, tol=1e-4):
    """Two lists of (name, xyz) are the same unit cell after one origin shift."""
    assert len(a) == len(b), f"{len(a)} atoms vs {len(b)}"
    name0, x0 = b[0]
    for name, x in a:
        if name != name0:
            continue
        shift = np.subtract(x0, x)
        moved = [(n, np.mod(np.add(y, shift), 1.0)) for n, y in a]
        try:
            assert_same_sites(moved, b, tol=tol)
            return
        except AssertionError:
            continue
    raise AssertionError("no origin shift maps one unit cell onto the other")


def distances(crystal, rmax=5.0):
    """Sorted interatomic distances (name pair, distance) up to rmax in the
    periodic crystal of one unit cell: the same for two descriptions of one
    structure, whatever their origin, axis order or handedness."""
    names, xyz = crystal.atoms()
    rows = crystal.lattice_vectors()
    shifts = np.array([[i, j, k] for i in range(-3, 4) for j in range(-3, 4) for k in range(-3, 4)])
    out = []
    for a in range(len(names)):
        d = (np.mod(xyz, 1.0)[None, :, :] + shifts[:, None, :] - np.mod(xyz[a], 1.0)) @ rows
        r = np.linalg.norm(d, axis=2)
        for s, b in zip(*np.nonzero((r > 1e-6) & (r < rmax))):
            out.append((tuple(sorted((names[a], names[b]))), round(float(r[s, b]), 4)))
    return sorted(out)


def anatase_structure(dc):
    return dc.Structure(ANATASE_LATTICE, "I41/amd",
                        [dc.Site("TI", 0, 0, 0, u=U_TI, label="Ti1"),
                         dc.Site("O", 0, 0, 0.2081, u=U_O, label="O1")])


# ------------------------------------------------------------------ Structure
def test_build_is_crystal_from_sites(dc):
    s = anatase_structure(dc)
    cr = s.build((2, 2, 2))
    assert cr.natoms == 96 and cr.space_group == "I 41/a m d"
    assert [x.label for x in cr.asymmetric_unit()] == ["Ti1", "O1"]
    assert "I41/amd" in repr(s)


def test_from_cif(dc):
    pytest.importorskip("gemmi")
    s = dc.Structure.from_cif(ANATASE)
    assert s.space_group == "I41/amd" and s.origin_choice == 1
    assert [x.label for x in s.sites] == ["Ti1", "O1"]
    assert s.build(1).natoms == 12


def test_to_cif_round_trip(dc, tmp_path):
    """to_cif -> from_cif gives the same structure; gemmi expands the
    written CIF to the unit cell DISCUS builds."""
    gemmi = pytest.importorskip("gemmi")
    s = anatase_structure(dc)
    path = tmp_path / "anatase.cif"
    text = s.to_cif(path)
    assert path.read_text() == text
    back = dc.Structure.from_cif(text)
    assert back.space_group == s.space_group and back.lattice == pytest.approx(s.lattice)
    for a, b in zip(back.sites, s.sites):
        assert (a.name, a.label) == (b.name, b.label)
        assert a.position == pytest.approx(b.position)
        assert a.u == pytest.approx(b.u)
    st = gemmi.read_small_structure(str(path))
    ref = [(site.type_symbol.upper(), np.array(site.fract.tolist()))
           for site in st.get_all_unit_cell_sites()]
    assert_same_sites(sites(s.build(1)), ref)


def test_to_cif_origin_choice_2(dc):
    pytest.importorskip("gemmi")
    si = dc.Structure((5.431,) * 3 + (90,) * 3, "Fd-3m", [dc.Site("SI", 0.125, 0.125, 0.125, b=0.5)],
                      origin_choice=2)
    back = dc.Structure.from_cif(si.to_cif())
    assert back.origin_choice == 2
    assert back.build(1).natoms == 8
    assert back.sites[0].b == pytest.approx(0.5)


def test_to_cif_refuses_other_settings(dc):
    pytest.importorskip("gemmi")
    s = dc.Structure((6, 5, 7, 90, 90, 90), "Pnma", [dc.Site("CA", 0.25, 0.1, 0.3)], setting="bac")
    with pytest.raises(dc.DiffuseError, match="setting"):
        s.to_cif()


def test_bad_structure(dc):
    with pytest.raises(ValueError, match="lattice"):
        dc.Structure((1, 2, 3), "P1", [])
    with pytest.raises(ValueError, match="Site"):
        dc.Structure((1, 1, 1, 90, 90, 90), "P1", [("O", 0, 0, 0)])


# -------------------------------------------------------------- find_symmetry
@pytest.mark.parametrize("path, spcgr, natoms", STRUCTURES, ids=lambda v: getattr(v, "stem", None))
def test_find_symmetry_of_golden_structures(dc, path, spcgr, natoms):
    """The space group of each golden file (or the supergroup its atoms
    really have), and the same structure built back: the same interatomic
    distances (spglib may move the origin or reorder the axes)."""
    pytest.importorskip("spglib")
    want = distances(dc.read_structure(path))
    cr = dc.read_structure(path, supercell=(2, 2, 2))
    found = cr.find_symmetry()
    assert found.space_group == SUPERGROUP.get(path.stem, spcgr)
    assert sorted(found.lattice[:3]) == pytest.approx(sorted(cr.lattice[:3]))
    rebuilt = found.build(1)
    assert rebuilt.natoms == natoms
    assert distances(rebuilt) == want


def test_find_symmetry_of_a_p1_crystal(dc):
    """Anatase given atom by atom in P1 (make_crystal) is I41/amd again,
    with two sites."""
    pytest.importorskip("spglib")
    ref = dc.read_structure(ANATASE, supercell=(3, 3, 2))
    names, xyz = ref.atoms()
    p1 = dc.make_crystal(ref.lattice, names, xyz, cells=(3, 3, 2), b_iso=0.5)
    assert p1.space_group.replace(" ", "") == "P1"
    found = p1.find_symmetry()
    assert found.space_group == "I41/amd" and found.origin_choice == 1
    assert sorted(s.name for s in found.sites) == ["O2-", "TI4+"]
    assert all(s.b == pytest.approx(0.5) for s in found.sites)
    same_up_to_shift(sites(dc.read_structure(ANATASE)), sites(found.build(1)))


def test_find_symmetry_of_an_ase_crystal(dc):
    """Silicon from ASE: Fd-3m in origin choice 1 (spglib's standard)."""
    pytest.importorskip("spglib")
    from ase.build import bulk
    cr = dc.from_ase(bulk("Si", "diamond", a=5.431, cubic=True) * (2, 2, 2), b_iso=0.4)
    found = cr.find_symmetry()
    assert found.space_group == "Fd-3m" and len(found.sites) == 1
    assert found.lattice == pytest.approx((5.431,) * 3 + (90.0,) * 3)
    assert found.build((2, 2, 2)).natoms == cr.natoms


def test_find_symmetry_keeps_tensors(dc, tmp_path):
    """Anisotropic anatase: the tensors of the sites found, expanded again
    by DISCUS, are the tensors of the original crystal, atom type by atom
    type."""
    pytest.importorskip("spglib")
    f = tmp_path / "anatase_anis.cell"
    f.write_text(ANATASE_ANIS)
    cr = dc.read_structure(f, supercell=(2, 2, 2))
    names, _ = cr.atoms()
    want = {n: {tuple(r) for r in cr.adps()[names == n].round(8).tolist()} for n in ("TI", "O")}
    found = cr.find_symmetry()
    rebuilt = found.build((2, 2, 2))
    names2, _ = rebuilt.atoms()
    got = {n: {tuple(r) for r in rebuilt.adps()[names2 == n].round(8).tolist()} for n in ("TI", "O")}
    assert got == want
    assert want["TI"] == {tuple(U_TI)}


def test_find_symmetry_turns_tensors_with_the_cell(dc):
    """A tetragonal crystal given with a and c swapped (b unique axis along
    a): spglib's standard cell puts the four-fold axis along c, and the
    tensor turns with it."""
    pytest.importorskip("spglib")
    u = (0.004, 0.004, 0.009, 0.0, 0.0, 0.0)          # U33 along the four-fold axis
    std = dc.crystal_from_sites((3.0, 3.0, 5.0, 90, 90, 90), "P4/mmm",
                                [dc.Site("FE", 0, 0, 0, u=u)], supercell=(2, 2, 2))
    names, xyz = std.atoms()
    # the same crystal described with the axes c, b, a
    swapped = dc.make_crystal((5.0, 3.0, 3.0, 90, 90, 90), names, xyz[:, ::-1], cells=(2, 2, 2),
                              u_aniso={"FE": (0.009, 0.004, 0.004, 0.0, 0.0, 0.0)})
    found = swapped.find_symmetry()
    assert found.space_group == "P4/mmm"
    assert found.lattice == pytest.approx((3.0, 3.0, 5.0, 90, 90, 90))
    assert found.sites[0].u == pytest.approx(u, abs=1e-10)


def test_find_symmetry_without_spglib(dc, monkeypatch):
    cr = dc.crystal_from_sites((3.5, 3.5, 3.5, 90, 90, 90), "Fm-3m", [dc.Site("NI", 0, 0, 0)])
    monkeypatch.setitem(sys.modules, "spglib", None)
    with pytest.raises(ImportError, match="spglib"):
        cr.find_symmetry()


def test_find_symmetry_leaves_out_vacancies(dc):
    pytest.importorskip("spglib")
    dc.seed(3)
    cr = dc.crystal_from_sites((3.6, 3.6, 3.6, 90, 90, 90), "Fm-3m",
                               [dc.Site("CU", 0, 0, 0, occupancy=0.9)], supercell=3,
                               occupancy="apply")
    assert "VOID" in cr.composition(include_vacancies=True)
    found = cr.find_symmetry()
    assert all(s.name == "CU" for s in found.sites)


def test_find_symmetry_with_a_tensor_per_atom(dc):
    """Anatase in P1 with every atom's own (rotated) tensor: DISCUS makes
    one atom type per tensor, but the atoms of one site are still one site."""
    pytest.importorskip("spglib")
    anatase = anatase_structure(dc).build((2, 2, 2))
    names, xyz = anatase.atoms()
    p1 = dc.make_crystal(anatase.lattice, names, xyz, cells=(2, 2, 2), u_aniso=anatase.adps())
    assert len(p1.atom_types()[0]) == 3                 # O: two tensors, two types
    found = p1.find_symmetry()
    assert found.space_group == "I41/amd" and len(found.sites) == 2
    assert {s.u for s in found.sites} <= {tuple(U_TI), tuple(U_O), (U_O[1], U_O[0]) + tuple(U_O[2:])}
