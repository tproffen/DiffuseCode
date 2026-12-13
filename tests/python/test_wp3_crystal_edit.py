"""Changing a crystal: cut(), replace(), remove(), thermal_displacements(),
transform(), snapshot() and restore(). Each is checked against DISCUS doing
the same in a macro (same seed: identical arrays) and against an
independent calculation (distances, counts, mean square displacements).

    DIFFUSE_PYTHON_PATH=<build>/python pytest tests/python/test_wp3_crystal_edit.py
"""

from __future__ import annotations

import gc

import numpy as np
import pytest

from test_crystal_save_export import ANISO, CMM2, HEXAGONAL, NICKEL, made_crystal
from test_wp3_structures import ANATASE


@pytest.fixture
def dc(suite):
    import diffuse
    return diffuse


def state(dc):
    """Everything about the crystal DISCUS holds now, straight from the C
    interface (no Crystal involved, so nothing is loaded first)."""
    c = dc.session()._c
    pos, types, prop, mole = c.atoms()
    names, b, occ = c.atom_types()
    uij, _prin, index = c.adps()
    mtype, mchar, mlen, mflat = c.molecules()
    lattice, spcgr, cells, per_cell = c.cell()
    # b, occ: of the atom types; type 0 (vacancies) has none to compare
    return dict(pos=pos, types=types, prop=prop, mole=mole, names=names.tolist(), b=b[1:],
                occ=occ[1:],
                adps=uij[index - 1] if len(uij) else np.zeros((len(pos), 6)),
                mtype=mtype, mchar=mchar, mlen=mlen, mflat=mflat,
                lattice=np.array(lattice), spcgr=spcgr, cells=cells, per_cell=per_cell)


def assert_same(a, b, atol=1e-9):
    assert a.keys() == b.keys()
    for key in a:
        if isinstance(a[key], np.ndarray):
            assert a[key].shape == b[key].shape, key
            np.testing.assert_allclose(b[key], a[key], atol=atol, err_msg=key)
        else:
            assert b[key] == a[key], key


def of(dc, crystal):
    """State of ``crystal``: load it (if needed), then read DISCUS."""
    crystal.natoms and crystal.composition()          # loads it
    return state(dc)


def by_macro(dc, path, supercell, commands, seed=None):
    """What DISCUS gives for ``commands`` on a freshly read crystal."""
    dc.read_structure(path, supercell=supercell)
    if seed is not None:
        dc.session().seed(seed)
    dc.session().run(f"discus\n{commands}\nexit\n")
    dc.session().current_crystal = None
    return state(dc)


def storage_entries(dc):
    dc.session().run("discus\n  storage\n    show\n  exit\nexit\n")
    return [line.split(":", 1)[1].strip() for line in dc.session().last_output.splitlines()
            if "Internal file" in line]


# ------------------------------------------------------------------ snapshot
@pytest.mark.parametrize("make", [
    lambda dc: made_crystal(dc, (3, 2, 2), u_aniso=ANISO),   # anisotropic supercell, molecules
    lambda dc: dc.read_structure(CMM2, supercell=(2, 2, 1)),  # molecules from a .cell file
    lambda dc: dc.read_structure(HEXAGONAL, supercell=(3, 3, 2)),  # rotated tensors
    lambda dc: dc.read_structure(ANATASE, supercell=(4, 4, 2)),
], ids=["made-anisotropic", "molecules", "hexagonal", "anatase"])
def test_snapshot_round_trip(dc, make):
    """A snapshot loads back exactly: positions, types, B, occupancy,
    per-atom tensors, property flags, molecules, cell. (Unlike a saved and
    re-read .stru file, see test_save_anisotropic_supercell.)"""
    cr = make(dc)
    ref = state(dc)
    snap = cr.snapshot()
    dc.read_structure(NICKEL)                     # DISCUS now holds another crystal
    assert_same(ref, of(dc, snap))
    dc.read_structure(NICKEL)
    assert_same(ref, of(dc, snap))                # and again: the entry stays


def test_snapshot_of_a_crystal_with_vacancies(dc):
    """Vacancies stay vacancies through repeated storage round trips (and
    file round trips). Before the fix in reduce_atoms (discus_reduce.f90),
    a crystal read back from storage or a .stru file turned its vacancies
    into a new atom type 'VOID' on the next save and read."""
    cr = dc.read_structure(NICKEL, supercell=3).remove([0, 1, 2, 3, 4])
    ref = state(dc)
    a = cr.snapshot()
    b = a.snapshot()                       # saved from a crystal read from storage
    c = b.snapshot()
    for crystal in (a, b, c):
        dc.read_structure(CMM2)
        assert_same(ref, of(dc, crystal))
    assert c.atom_types()[0].tolist() == ["NI"]


def test_vacancies_survive_stru_files(dc, tmp_path):
    """Vacancies stay vacancies through repeated .stru file round trips.
    Before the fix in prep_anis, reading a file with vacancies set B of
    type 0 to 1; the next save wrote the vacancies with Biso 1, and reading
    that file made them a new atom type 'VOID' (types VOID, NI, VOID)."""
    cr = dc.read_structure(NICKEL, supercell=3).remove([0, 1, 2])
    once = dc.read_structure(cr.save(tmp_path / "a.stru"))
    once.composition()
    assert dc.session()._c.atom_types()[1].tolist() == [0.0, 0.2]   # B of type 0 stays 0
    twice = dc.read_structure(once.save(tmp_path / "b.stru"))
    assert twice.composition(include_vacancies=True) == {"VOID": 3, "NI": 105}
    assert dc.session()._c.atom_types()[0].tolist() == ["VOID", "NI"]
    assert (tmp_path / "b.stru").read_text() == (tmp_path / "a.stru").read_text()


def test_vacancies_with_b_in_old_stru_files(dc, tmp_path):
    """A 'VOID' atom in a .stru file is a vacancy (type 0) whatever its B
    and occupancy, so files saved before the prep_anis fix (vacancies with
    Biso 1) read back right too (atom_get_type)."""
    cr = dc.read_structure(NICKEL, supercell=3).remove([0, 1, 2])
    text = cr.save(tmp_path / "a.stru").read_text()
    lines = [ln.replace("0.000000,       0,", "1.000000,       0,", 1)
             if ln.startswith("VOID") else ln for ln in text.splitlines(keepends=True)]
    assert sum("1.000000,       0," in ln for ln in lines if ln.startswith("VOID")) == 3
    (tmp_path / "old.stru").write_text("".join(lines))
    old = dc.read_structure(tmp_path / "old.stru")
    assert old.composition(include_vacancies=True) == {"VOID": 3, "NI": 105}
    assert dc.session()._c.atom_types()[0].tolist() == ["VOID", "NI"]
    assert np.array_equal(old.positions(), cr.positions())


def test_snapshot_keeps_properties_set_from_python(dc):
    cr = dc.read_structure(NICKEL, supercell=2)
    marked = cr.set_property("temp", atoms=[0, 5])
    snap = marked.snapshot()
    dc.read_structure(CMM2)
    flags = snap.properties()
    assert flags[0] & 128 and flags[5] & 128 and not flags[1] & 128


def test_restore_undoes_an_inplace_change(dc):
    cr = dc.read_structure(NICKEL, supercell=3)
    ref = state(dc)
    before = cr.snapshot()
    cr.thermal_displacements(seed=4, inplace=True)
    cr.remove([0, 1, 2], inplace=True)
    assert cr.composition(include_vacancies=True)["VOID"] == 3
    assert cr.restore(before) is cr
    assert_same(ref, of(dc, cr))
    assert cr.composition() == {"NI": 108}
    # the snapshot is still usable, and independent of cr
    cr.remove("NI", inplace=True)
    assert before.composition() == {"NI": 108}


def test_new_crystal_leaves_the_original(dc):
    """inplace=False: the original stays as it was, also for calculations."""
    cr = dc.read_structure(NICKEL, supercell=4)
    ref = state(dc)
    powder = dc.powder(cr, method="debye", qmax=6).intensity
    ball = cr.cut("sphere", radius=5)
    assert ball is not cr and ball.natoms == cr.natoms
    assert_same(ref, of(dc, cr))
    np.testing.assert_allclose(dc.powder(cr, method="debye", qmax=6).intensity, powder,
                               rtol=1e-12)
    assert ball.composition()["NI"] < cr.composition()["NI"]


def test_inplace_changes_the_crystal(dc):
    cr = dc.read_structure(NICKEL, supercell=4)
    assert cr.cut("sphere", radius=5, inplace=True) is cr
    n = cr.composition()["NI"]
    dc.read_structure(CMM2)
    assert cr.composition()["NI"] == n < 256
    assert "in DISCUS memory" in repr(cr)


def test_storage_is_freed(dc):
    cr = dc.read_structure(NICKEL, supercell=2)
    before = set(storage_entries(dc))
    tmp = cr.snapshot()
    name = tmp._stored.name
    assert name in storage_entries(dc)
    copy = tmp.remove([0])                 # shares nothing with tmp's entry
    del tmp
    gc.collect()
    keep = cr.snapshot()                   # the next entry frees the unused ones
    entries = set(storage_entries(dc))
    assert name not in entries
    assert copy._stored.name in entries and keep._stored.name in entries
    del copy, keep
    gc.collect()
    cr.snapshot()
    assert len(set(storage_entries(dc)) - before) == 1


def test_entry_shared_by_copies_stays(dc):
    """set_property(inplace=False) on an edited crystal shares its entry;
    the entry stays while either uses it."""
    ball = dc.read_structure(NICKEL, supercell=3).cut("sphere", radius=4)
    marked = ball.set_property("temp", atoms=[0])
    assert marked._stored is ball._stored
    n = ball.composition()["NI"]
    del ball
    gc.collect()
    dc.read_structure(NICKEL).snapshot()
    assert marked.composition()["NI"] == n


def test_reset_makes_stored_crystals_unusable(dc):
    snap = dc.read_structure(NICKEL).snapshot()
    dc.session().reset()
    with pytest.raises(dc.DiffuseError, match="reset"):
        snap.composition()


def test_restore_needs_a_crystal(dc):
    with pytest.raises(TypeError):
        dc.read_structure(NICKEL).restore("x")


# ----------------------------------------------------------------------- cut
@pytest.mark.parametrize("kwargs, macro", [
    (dict(shape="sphere", radius=7), "boundary sphere, 7.0"),
    (dict(shape="sphere", radius=6, center=(0.5, 0.5, 0.5), keep="outside", thickness=2),
     "boundary sphere, 6.0, centx:0.5, centy:0.5, centz:0.5, thick:2.0, keep:outside"),
    (dict(shape="sphere", radius=6, center="com"), "boundary sphere, 6.0, center:com"),
    (dict(shape="ellipsoid", diameters=(16, 12, 8)), "boundary ellipsoid, 16.0, 12.0, 8.0"),
    (dict(shape="cylinder", radius=5, half_height=6, axis=(1, 1, 0)),
     "boundary cylinder, 5.0, 6.0, axis:[1,1,0,d]"),
    (dict(shape="planes", hkl=(1, 1, 0), distance=4), "boundary hkl, 1, 1, 0, 4.0"),
    (dict(shape="form", hkl=(1, 1, 1), distance=6), "boundary form, 1, 1, 1, 6.0"),
    (dict(shape="cubeoct", distance=6), "boundary form, cubeoct, 6.0"),
], ids=["sphere", "sphere-options", "sphere-com", "ellipsoid", "cylinder", "plane", "form",
        "cubeoct"])
def test_cut_equals_discus(dc, kwargs, macro):
    ref = by_macro(dc, NICKEL, 6, f"  surface\n    {macro}\n  exit")
    cut = dc.read_structure(NICKEL, supercell=6).cut(**kwargs)
    assert_same(ref, of(dc, cut))


def test_cut_sphere_keeps_the_atoms_inside(dc):
    """Independent check: the atoms kept are those within the radius."""
    cr = dc.read_structure(NICKEL, supercell=8)
    dist = np.linalg.norm(cr.cartesian(), axis=1)
    ball = cr.cut("sphere", radius=9.3)
    kept = ball.atoms()[0] != "VOID"
    assert np.array_equal(kept, dist <= 9.3)
    flags = ball.properties()
    assert np.all(flags[~kept] & 8) and not np.any(flags[kept] & 8)   # OUTSIDE
    assert np.any(flags[kept] & 16)                                   # EXTERNAL surface


def test_cut_planes_accumulate(dc):
    """Several planes cut together: a slab |x| <= 1 cell, by hand and in DISCUS."""
    planes = [(1, 0, 0), (-1, 0, 0)]
    ref = by_macro(dc, NICKEL, 6, "  surface\n"
                   "    boundary hkl, 1, 0, 0, 3.6, accum:init, exec:hold\n"
                   "    boundary hkl, -1, 0, 0, 3.6, accum:add, exec:run\n  exit")
    cr = dc.read_structure(NICKEL, supercell=6)
    x = cr.cartesian()[:, 0]
    slab = cr.cut("planes", hkl=planes, distance=3.6)
    assert_same(ref, of(dc, slab))
    kept = slab.atoms()[0] != "VOID"
    assert np.array_equal(kept, np.abs(x) <= 3.6 + 1e-9)


def test_cut_powder_pattern(dc):
    """A nanoparticle's Debye pattern: the same from the method and from DISCUS."""
    ball = dc.read_structure(NICKEL, supercell=6).cut("sphere", radius=7)
    got = dc.powder(ball, method="debye", qmax=8).intensity
    by_macro(dc, NICKEL, 6, "  surface\n    boundary sphere, 7.0\n  exit")
    from diffuse.crystal import Crystal
    s = dc.session()
    held = Crystal(None, None, s._c.crystal_size()[0], s._c.cell()[0])
    s.current_crystal = held
    np.testing.assert_allclose(dc.powder(held, method="debye", qmax=8).intensity, got,
                               rtol=1e-12)


@pytest.mark.parametrize("kwargs", [
    dict(shape="cube", radius=3), dict(shape="sphere"), dict(shape="sphere", radius=-1),
    dict(shape="sphere", radius=3, keep="middle"), dict(shape="sphere", radius=3, center="mid"),
    dict(shape="planes"), dict(shape="planes", hkl=(0, 0, 0)), dict(shape="ellipsoid"),
    dict(shape="cylinder", radius=3), dict(shape="cylinder", radius=3, half_height=2, axis=(0, 0, 0)),
])
def test_cut_bad_arguments(dc, kwargs):
    with pytest.raises(ValueError):
        dc.read_structure(NICKEL).cut(**kwargs)


# ------------------------------------------------------------------- replace
def test_replace_equals_discus(dc):
    ref = by_macro(dc, NICKEL, 6, "  replace NI, CU, all, 0.3", seed=11)
    alloy = dc.read_structure(NICKEL, supercell=6).replace("NI", "CU", 0.3, seed=11)
    assert_same(ref, of(dc, alloy))
    again = dc.read_structure(NICKEL, supercell=6).replace("NI", "CU", 0.3, seed=11)
    assert np.array_equal(again.atoms()[0], alloy.atoms()[0])
    counts = alloy.composition()
    assert counts["CU"] + counts["NI"] == 864
    assert abs(counts["CU"] / 864 - 0.3) < 0.05
    assert alloy.atom_types()[1].tolist() == pytest.approx([0.2, 0.2])  # B of the old atoms


def test_replace_on_a_site(dc):
    """Only atoms on one site of the unit cell (0-based, DISCUS's site 5)."""
    ref = by_macro(dc, ANATASE, (2, 2, 2), "  replace O2-, F, 5, 1.0")
    cr = dc.read_structure(ANATASE, supercell=(2, 2, 2))
    got = cr.replace("O2-", "F", site=4)
    assert_same(ref, of(dc, got))
    per_cell = dc.session()._c.cell()[3]
    changed = np.flatnonzero(got.atoms()[0] == "F")
    assert len(changed) == 8 and np.all(changed % per_cell == 4)


def test_replace_with_b_iso_and_vacancies(dc):
    cr = dc.read_structure(NICKEL, supercell=3)
    pt = cr.replace("NI", "PT", 0.5, seed=3, b_iso=0.45)
    names, b, _occ = pt.atom_types()
    assert names.tolist() == ["NI", "PT"] and b.tolist() == pytest.approx([0.2, 0.45])
    voids = cr.replace("NI", "VOID", 0.2, seed=3)
    kept = voids.atoms()[0] != "VOID"
    flags = voids.properties()
    assert np.all(flags[kept] & 1) and not np.any(flags[~kept] & 1)
    with pytest.raises(ValueError, match="already"):
        pt.replace("NI", "PT", b_iso=0.9)


def test_replace_b_iso_in_calculations(dc):
    """Calculations use the new type's B: the same Debye pattern as the same
    atoms made with B per name. The random choice is DISCUS's own: the same
    atoms as the macro without b_iso."""
    cr = dc.read_structure(NICKEL, supercell=3)
    pt = cr.replace("NI", "PT", 0.5, seed=3, b_iso=0.45)
    names, xyz = pt.atoms()
    got = dc.powder(pt, method="debye", qmax=8).intensity
    ref = dc.make_crystal(pt.lattice, names, xyz, b_iso={"NI": 0.2, "PT": 0.45},
                          cells=(3, 3, 3), space_group="Fm-3m")
    np.testing.assert_allclose(dc.powder(ref, method="debye", qmax=8).intensity, got,
                               rtol=1e-12)
    plain = by_macro(dc, NICKEL, 3, "  replace NI, PT, all, 0.5", seed=3)
    assert np.array_equal(plain["types"], np.where(names == "PT", 2, 1))


def test_replace_b_iso_tensors(dc):
    """Replaced atoms get the new type's tensor (set by DISCUS's replace and
    by dc_set_atom_types), so adps(), thermal displacements and a reload
    from DISCUS's memory follow the new B."""
    pt = dc.read_structure(NICKEL, supercell=6).replace("NI", "PT", 0.5, seed=3, b_iso=0.45)
    names = pt.atoms()[0]
    u = pt.adps()
    np.testing.assert_allclose(u[names == "PT", :3], 0.45 / (8 * np.pi ** 2), rtol=1e-6)
    np.testing.assert_allclose(u[names == "NI", :3], 0.2 / (8 * np.pi ** 2), rtol=1e-6)
    np.testing.assert_allclose(u[:, 3:], 0, atol=1e-12)
    hot = pt.thermal_displacements(seed=4)
    du = hot.cartesian() - pt.cartesian()
    for name, b in (("PT", 0.45), ("NI", 0.2)):
        np.testing.assert_allclose((du[names == name] ** 2).mean(), b / (8 * np.pi ** 2), rtol=0.1)
    shell = dc.read_structure(NICKEL, supercell=3).replace(None, "AU", atoms=[0, 1, 2], b_iso=0.8)
    np.testing.assert_allclose(shell.adps()[:3, :3], 0.8 / (8 * np.pi ** 2), rtol=1e-6)


def _atom_tensors(dc):
    uij, _prin, index = dc.session()._c.adps()
    return uij[index - 1]


def test_discus_replace_sets_tensors(dc):
    """Fixed DISCUS bug (do_replace, set_replaced_adps): 'replace' changed an
    atom's type but left it the displacement tensor of the atom it replaced.
    Plain macros, no Python work-around: single atoms with a new B, and
    replacement by name into an existing type."""
    f = 8 * np.pi ** 2
    dc.read_structure(NICKEL, supercell=3)
    s = dc.session()
    s.run("discus\n  replace 1, AU, 0.8\nexit\n")
    u = _atom_tensors(dc)
    np.testing.assert_allclose(u[0, :3] * f, 0.8, rtol=1e-6)
    np.testing.assert_allclose(u[1:, :3] * f, 0.2, rtol=1e-6)
    s.seed(3)
    s.run("discus\n  replace NI, AU, all, 0.3\nexit\n")
    types, u = s._c.atoms()[1], _atom_tensors(dc)
    assert 10 < np.count_nonzero(types == 2) < 100
    np.testing.assert_allclose(u[types == 2, :3] * f, 0.8, rtol=1e-6)
    np.testing.assert_allclose(u[types == 1, :3] * f, 0.2, rtol=1e-6)
    np.testing.assert_allclose(u[:, 3:], 0, atol=1e-12)
    s.current_crystal = None


def test_discus_replace_anisotropic_tensors(dc, tmp_path):
    """Replaced atoms of an anisotropic type get that type's tensor, turned by
    their own symmetry operation; a new type made by 'replace' takes B and
    U_ij of the type it replaces (the rotated O tensors of anatase stay)."""
    from test_wp3_adp_molecules import ANATASE_ANIS, U_TI
    f = tmp_path / "anatase_anis.cell"
    f.write_text(ANATASE_ANIS)
    s = dc.session()
    dc.read_structure(f, supercell=(4, 4, 2))
    types0, u0 = s._c.atoms()[1], _atom_tensors(dc)
    assert len(np.unique(np.round(u0[types0 == 2], 6), axis=0)) == 2   # rotated O tensors
    s.run("discus\n  replace O, S, all, 1.0\nexit\n")
    np.testing.assert_allclose(_atom_tensors(dc), u0, atol=1e-9)
    assert s._c.atom_types()[0].tolist() == ["VOID", "TI", "O", "S"]
    dc.read_structure(f, supercell=(4, 4, 2))
    s.seed(5)
    s.run("discus\n  replace O, TI, all, 0.5\nexit\n")
    types, u = s._c.atoms()[1], _atom_tensors(dc)
    now_ti = (types0 == 2) & (types == 1)
    assert 50 < np.count_nonzero(now_ti) < 200
    np.testing.assert_allclose(u[now_ti], np.broadcast_to(U_TI, u[now_ti].shape), atol=1e-9)
    np.testing.assert_allclose(u[types == 2], u0[types == 2], atol=1e-12)
    s.current_crystal = None


def test_replace_selected_atoms(dc):
    """atoms=: exactly those atoms (fraction 1), through dc_set_atom_types."""
    cr = dc.read_structure(NICKEL, supercell=4)
    surface = cr.cut("sphere", radius=6)
    sel = surface.select("NI", present="external")
    shell = surface.replace("NI", "PT", atoms=sel, b_iso=0.5)
    names = shell.atoms()[0]
    assert np.array_equal(names == "PT", sel)
    assert np.array_equal(shell.positions(), surface.positions())
    # the same by index, through DISCUS's own 'replace <index>,<atom>,<B>'
    idx = np.flatnonzero(sel)
    lines = "\n".join(f"  replace {i + 1}, PT, 0.5" for i in idx)
    held = surface.snapshot()
    held.composition()
    dc.session().run(f"discus\n{lines}\nexit\n")
    c = dc.session()._c
    names_ref = c.atom_types()[0][c.atoms()[1]]
    b_ref = dict(zip(c.atom_types()[0][1:], c.atom_types()[1][1:]))
    prop_ref = c.atoms()[2]
    dc.session().current_crystal = None
    # (type numbers may differ: DISCUS numbers types by first appearance when
    # it reads a crystal back from storage)
    assert np.array_equal(shell.atoms()[0], names_ref)
    assert dict(zip(*shell.atom_types()[:2])) == pytest.approx(b_ref)
    assert np.array_equal(shell.properties(), prop_ref)


def test_replace_selected_fraction_and_any_name(dc):
    cr = dc.read_structure(ANATASE, supercell=(3, 3, 2))
    mask = np.zeros(cr.natoms, bool)
    mask[:100] = True
    a = cr.replace(None, "VOID", 0.5, atoms=mask, seed=5)
    b = cr.replace(None, "VOID", 0.5, atoms=mask, seed=5)
    gone = a.atoms()[0] == "VOID"
    assert np.array_equal(gone, b.atoms()[0] == "VOID")
    assert not gone[100:].any() and 25 < gone[:100].sum() < 75


@pytest.mark.parametrize("args, kwargs, error", [
    (("NI", "CU", 0), {}, ValueError), (("NI", "CU", 1.5), {}, ValueError),
    (("XX", "CU"), {}, ValueError), (("NI", "TOOLONG"), {}, ValueError),
    ((None, "CU"), {}, ValueError), (("NI", "CU"), dict(site=7), ValueError),
    (("NI", "CU"), dict(site=0, atoms=[0]), ValueError),
    (("NI", "VOID"), dict(b_iso=0.1), ValueError),
])
def test_replace_bad_arguments(dc, args, kwargs, error):
    with pytest.raises(error):
        dc.read_structure(NICKEL).replace(*args, **kwargs)


# -------------------------------------------------------------------- remove
def test_remove_atoms_equals_discus(dc):
    ref = by_macro(dc, NICKEL, 3, "  remove 3, 7\n  remove 20")
    got = dc.read_structure(NICKEL, supercell=3).remove([2, 3, 4, 5, 6, 19])
    assert_same(ref, of(dc, got))
    assert got.natoms == 108 and got.composition(include_vacancies=True)["VOID"] == 6


def test_remove_by_name_and_mask(dc):
    cr = dc.read_structure(ANATASE, supercell=(2, 2, 2))
    no_o = cr.remove("O2-")
    assert no_o.composition() == {"TI4+": 32}
    mask = np.arange(cr.natoms) % 3 == 0
    holes = cr.remove(mask)
    assert np.array_equal(holes.atoms()[0] == "VOID", mask)


def test_remove_molecules_equals_discus(dc):
    ref = by_macro(dc, CMM2, (2, 2, 1), "  remove 2, 3, mole\n  remove 6, mole")
    cr = dc.read_structure(CMM2, supercell=(2, 2, 1))
    got = cr.remove(molecules=[1, 2, 5])
    assert_same(ref, of(dc, got))
    mtypes, mols = got.molecules()
    names = got.atoms()[0]
    for i in (1, 2, 5):
        assert mtypes[i] == 0 and np.all(names[mols[i]] == "VOID")
    mask = np.zeros(len(mtypes), bool)
    mask[[1, 2, 5]] = True
    assert_same(ref, of(dc, cr.remove(molecules=mask)))


def test_remove_bad_arguments(dc):
    cr = dc.read_structure(CMM2)
    with pytest.raises(ValueError):
        cr.remove()
    with pytest.raises(ValueError):
        cr.remove([0], molecules=[0])
    with pytest.raises(IndexError):
        cr.remove(molecules=[999])
    with pytest.raises(IndexError):
        cr.remove([10 ** 6])


# ------------------------------------------------------------------- thermal
def test_thermal_equals_discus(dc):
    ref = by_macro(dc, ANATASE, (3, 3, 2), "  ther all", seed=21)
    got = dc.read_structure(ANATASE, supercell=(3, 3, 2)).thermal_displacements(seed=21)
    assert_same(ref, of(dc, got))


def test_thermal_mean_square_isotropic(dc):
    """<u_x^2> = B / 8 pi^2 along each axis (Ni, B = 0.2)."""
    cr = dc.read_structure(NICKEL, supercell=12)
    hot = cr.thermal_displacements(seed=1)
    du = hot.cartesian() - cr.cartesian()
    msd = (du ** 2).mean(axis=0)
    np.testing.assert_allclose(msd, 0.2 / (8 * np.pi ** 2), rtol=0.05)


def test_thermal_mean_square_anisotropic(dc):
    """Each atom follows its own tensor: Cu U = (0.008, 0.03, 0.01)."""
    cr = made_crystal(dc, (6, 6, 6), u_aniso=ANISO)
    hot = cr.thermal_displacements(seed=2)
    du = hot.cartesian() - cr.cartesian()
    cu = cr.atoms()[0] == "CU"
    np.testing.assert_allclose((du[cu] ** 2).mean(axis=0), [0.008, 0.03, 0.01], rtol=0.1)


def test_thermal_two_d(dc):
    """'2d': no displacement along an axis with one unit cell."""
    cr = dc.read_structure(NICKEL, supercell=(6, 6, 1))
    du = cr.thermal_displacements(seed=3, two_d=True).positions() - cr.positions()
    assert np.all(np.abs(du[:, 2]) < 1e-12) and np.any(np.abs(du[:, 0]) > 1e-3)


# ----------------------------------------------------------------- transform
PRIMITIVE = [[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]


def test_transform_equals_discus(dc):
    ref = by_macro(dc, NICKEL, 2, "  tran\n    reset\n    sel all\n    incl all\n    anew 0, 0.5, 0.5\n    bnew 0.5, 0, 0.5\n"
                   "    cnew 0.5, 0.5, 0\n    onew 0.25, 0, 0\n    run\n  exit\n  spacegroup P1")
    got = dc.read_structure(NICKEL, supercell=2).transform(PRIMITIVE, origin=(0.25, 0, 0))
    assert_same(ref, of(dc, got))


def test_transform_keeps_distances(dc):
    """Same atoms: all distances unchanged; the new lattice follows from the matrix."""
    cr = dc.read_structure(ANATASE, supercell=(2, 2, 1))
    m = np.array([[1, 1, 0], [-1, 1, 0], [0, 0, 1]], float)
    new = cr.transform(m, origin=(0.5, 0, 0))
    a, c = cr.lattice[0], cr.lattice[2]
    assert new.lattice == pytest.approx((a * 2 ** 0.5, a * 2 ** 0.5, c, 90, 90, 90), abs=1e-6)
    assert new.space_group.replace(" ", "") == "P1" and new.natoms == cr.natoms
    old_xyz, new_xyz = cr.cartesian(), new.cartesian()
    d_old = np.linalg.norm(old_xyz[:, None] - old_xyz[None], axis=-1)
    d_new = np.linalg.norm(new_xyz[:, None] - new_xyz[None], axis=-1)
    np.testing.assert_allclose(d_new, d_old, atol=1e-9)
    # fractional coordinates: x_new = (x_old - origin) M^-1
    np.testing.assert_allclose(new.positions(), (cr.positions() - [0.5, 0, 0]) @ np.linalg.inv(m),
                               atol=1e-9)


@pytest.mark.parametrize("path, supercell, matrix", [
    (NICKEL, 2, PRIMITIVE),
    (ANATASE, (2, 2, 1), [[1, 1, 0], [-1, 1, 0], [0, 0, 1]]),
    (HEXAGONAL, (2, 2, 2), [[1, 0, 0], [1, 2, 0], [0, 0, 1]]),   # orthohexagonal
], ids=["fcc-primitive", "anatase-rotated", "hexagonal-orthohexagonal"])
def test_transform_loads_again_with_the_same_powder_pattern(dc, path, supercell, matrix):
    """A transformed crystal loads again from DISCUS's memory (this needed the
    fix in tran_op that resets each atom's symmetry-operation number), and
    its Debye pattern (distances and B only) is that of the original."""
    cr = dc.read_structure(path, supercell=supercell)
    ref = dc.powder(cr, method="debye", qmax=8).intensity
    new = cr.transform(matrix)
    held = state(dc)
    dc.read_structure(CMM2)
    assert_same(held, of(dc, new))
    np.testing.assert_allclose(dc.powder(new, method="debye", qmax=8).intensity, ref,
                               rtol=1e-9)


def test_transform_a_cut_crystal(dc):
    """Vacancies move with the other atoms."""
    ball = dc.read_structure(NICKEL, supercell=4).cut("sphere", radius=5)
    prim = ball.transform(PRIMITIVE)
    assert np.array_equal(prim.atoms()[0], ball.atoms()[0])
    np.testing.assert_allclose(prim.positions(), ball.positions() @ np.linalg.inv(PRIMITIVE),
                               atol=1e-9)


def test_transform_primitive_cell(dc):
    p = dc.read_structure(NICKEL, supercell=2).transform(PRIMITIVE)
    a = 3.5234 / 2 ** 0.5
    assert p.lattice == pytest.approx((a, a, a, 60, 60, 60), abs=1e-6)


@pytest.mark.parametrize("matrix", [np.eye(2), [[1, 0, 0], [2, 0, 0], [0, 0, 1]]])
def test_transform_bad_matrix(dc, matrix):
    with pytest.raises(ValueError):
        dc.read_structure(NICKEL).transform(matrix)


# ------------------------------------------------------------- loading again
def by_name(st):
    """A state with atom names per atom instead of type numbers (DISCUS
    numbers types by first appearance when it reads a crystal back)."""
    st = dict(st)
    names = np.array(st.pop("names"))
    st["atom_names"] = names[st.pop("types")].tolist()
    b, occ = st.pop("b"), st.pop("occ")
    st["b_by_name"] = sorted(zip(names[1:].tolist(), b.round(6).tolist(), occ.round(6).tolist()))
    return st


@pytest.mark.parametrize("edit", [
    lambda cr: cr.cut("sphere", radius=6),
    lambda cr: cr.cut("planes", hkl=[(0, 0, 1), (0, 0, -1)], distance=4, thickness=1.5),
    lambda cr: cr.replace("TI4+", "ZR4+", 0.4, seed=1, b_iso=0.6),
    lambda cr: cr.replace("O2-", "VOID", 0.1, seed=2),
    lambda cr: cr.remove(np.arange(0, 300, 7)),
    lambda cr: cr.thermal_displacements(seed=3),
    lambda cr: cr.transform([[1, 1, 0], [-1, 1, 0], [0, 0, 1]]),
], ids=["cut-sphere", "cut-slab", "replace", "replace-void", "remove", "thermal", "transform"])
def test_edited_crystal_loads_again(dc, edit):
    """Every edit of anisotropic anatase loads again from DISCUS's memory as
    it was made: positions, names, B, occupancy, tensors, flags."""
    new = edit(dc.read_structure(ANATASE, supercell=(4, 4, 2)))
    made = by_name(state(dc))
    dc.read_structure(NICKEL)
    assert_same(made, by_name(of(dc, new)))


# ------------------------------------------------------------------- chains
def test_chain_of_edits(dc):
    """Cut, alloy, vacancies, displacements: each a new crystal; the earlier
    ones stay as they were and load again."""
    cr = dc.read_structure(NICKEL, supercell=6)
    ball = cr.cut("sphere", radius=8)
    alloy = ball.replace("NI", "CU", 0.5, seed=1)
    holes = alloy.remove(alloy.select("CU") & (np.arange(cr.natoms) % 7 == 0))
    hot = holes.thermal_displacements(seed=2)
    counts = [c.composition() for c in (cr, ball, alloy, holes, hot)]
    assert counts[0] == {"NI": 864}
    assert counts[1]["NI"] == counts[2]["NI"] + counts[2]["CU"]
    assert counts[3]["CU"] < counts[2]["CU"] and counts[3] == counts[4]
    np.testing.assert_array_equal(ball.positions(), cr.positions())
    assert np.any(hot.positions() != holes.positions())
