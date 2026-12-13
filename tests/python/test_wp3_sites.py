"""WP3: a crystal from an asymmetric unit and a space group, from Python.

``dc.crystal_from_sites`` passes the sites to DISCUS (``dc_set_cell``), which
expands them with its own symmetry code, as ``read cell`` does for a file.
References:

* DISCUS reading the same structure from its ``.cell`` file: identical
  arrays (positions, types, B, occupancy, tensors, symmetry operation per
  atom) and identical powder, Fourier and PDF results;
* gemmi's symmetry operations applied to the same sites;
* the anisotropic anatase test structure of ``test_wp3_adp_molecules``.

    DIFFUSE_PYTHON_PATH=<build>/python pytest tests/python/test_wp3_sites.py
"""

from __future__ import annotations

import numpy as np
import pytest

from test_wp3_adp_molecules import ANATASE_ANIS, U_O, U_TI
from test_wp3_structures import (ANATASE, STRUCTURES, assert_same_sites, gemmi_expand,
                                 parse_cell, sites, wrap)

# The golden .cell structures without molecules (crystal_from_sites takes atoms only)
ATOMS_ONLY = [s for s in STRUCTURES if s[0].stem != "cmm2_scat"]
NICKEL = [s[0] for s in STRUCTURES if s[0].stem == "ni"][0]
CUO = [s[0] for s in STRUCTURES if s[0].stem == "cuo"][0]
ANATASE_LATTICE = (3.785, 3.785, 9.514, 90, 90, 90)


@pytest.fixture
def dc(suite):
    import diffuse
    return diffuse


def snapshot(dc):
    """Everything the C interface gives about the crystal DISCUS holds."""
    core = dc.session()._c
    pos, types, prop, mole = core.atoms()
    names, b_iso, occ = core.atom_types()
    uij, _prin, index = core.adps()
    return dict(cell=core.cell(), pos=pos, types=types, prop=prop, names=names,
                b_iso=b_iso, occ=occ, anis=core.type_anis(), isym=core.atom_symmetry(),
                adps=uij[index - 1] if len(uij) else None)


def rebuild(dc, crystal, supercell):
    """crystal_from_sites from the asymmetric unit DISCUS reports for a
    crystal read from a file; sites share a type where the file's do."""
    asym = crystal.asymmetric_unit()
    ntypes = len(crystal.atom_types()[0])
    return dc.crystal_from_sites(crystal.lattice, crystal.space_group, asym,
                                 supercell=supercell, merge_types=ntypes < len(asym),
                                 occupancy="clear")


def assert_same_crystal(got, ref):
    assert got["cell"] == ref["cell"]
    for key in ("pos", "types", "prop", "names", "b_iso", "occ", "anis", "isym"):
        np.testing.assert_array_equal(got[key], ref[key], err_msg=key)
    if ref["adps"] is None:
        assert got["adps"] is None
    else:                    # the tensors made from B may differ in the last bit
        np.testing.assert_allclose(got["adps"], ref["adps"], rtol=1e-13, atol=1e-18)


# ----------------------------------------------------------- against read cell
@pytest.mark.parametrize("path, spcgr, natoms", ATOMS_ONLY, ids=lambda v: getattr(v, "stem", None))
def test_same_crystal_as_read_cell(dc, path, spcgr, natoms):
    """File -> asymmetric_unit() -> crystal_from_sites: the same crystal,
    array for array, as DISCUS reading the file."""
    from_file = dc.read_structure(path, supercell=(2, 3, 2))
    ref = snapshot(dc)
    made = rebuild(dc, from_file, (2, 3, 2))
    assert made.natoms == from_file.natoms == 12 * natoms
    assert made.space_group == from_file.space_group
    assert_same_crystal(snapshot(dc), ref)


@pytest.mark.parametrize("path, spcgr, natoms", ATOMS_ONLY, ids=lambda v: getattr(v, "stem", None))
def test_asymmetric_unit_is_the_file(dc, path, spcgr, natoms):
    """asymmetric_unit() gives back the sites written in the .cell file."""
    _spcgr, asym = parse_cell(path)
    got = dc.read_structure(path).asymmetric_unit()
    assert [s.name for s in got] == [name for name, _ in asym]
    for site, (_name, xyz) in zip(got, asym):
        assert np.allclose(wrap(site.position - xyz), 0, atol=1e-6)
        assert np.all((site.position >= 0) & (site.position < 1))


@pytest.mark.parametrize("path, spcgr, natoms", ATOMS_ONLY, ids=lambda v: getattr(v, "stem", None))
def test_expansion_matches_gemmi(dc, path, spcgr, natoms):
    """Sites given from Python, expanded by DISCUS = gemmi's expansion."""
    _spcgr, asym = parse_cell(path)
    cr = dc.read_structure(path)
    made = dc.crystal_from_sites(cr.lattice, spcgr, [dc.Site(n, *x) for n, x in asym])
    assert made.natoms == natoms
    assert_same_sites(sites(made), gemmi_expand(spcgr, asym))


@pytest.mark.parametrize("path", [NICKEL, CUO], ids=lambda p: p.stem)
def test_same_calculations_as_read_cell(dc, path):
    """Powder (Debye), Fourier plane and PDF equal those of the file (to
    the rounding of DISCUS's parallel sums, which may change between runs)."""
    from_file = dc.read_structure(path, supercell=(3, 3, 3))
    made = rebuild(dc, from_file, (3, 3, 3))
    kw = dict(qmin=1.0, qmax=6.0, dq=0.01, radiation="xray")
    pa, pb = dc.powder(from_file, **kw), dc.powder(made, **kw)
    np.testing.assert_allclose(pb.intensity, pa.intensity, rtol=1e-12)
    kw = dict(ll=(0, 0, 0), lr=(4, 0, 0), ul=(0, 4, 0), npoints=(41, 41))
    fa, fb = dc.fourier(from_file, **kw), dc.fourier(made, **kw)
    np.testing.assert_allclose(fb.intensity, fa.intensity, rtol=1e-12, atol=1e-14 * fa.intensity.max())
    kw = dict(rmax=8.0, dr=0.02)
    ga, gb = dc.pdf(from_file, **kw), dc.pdf(made, **kw)
    np.testing.assert_allclose(gb.G, ga.G, rtol=1e-12, atol=1e-14)


# ------------------------------------------------------------------- tensors
def anatase_sites(dc, u_ti=U_TI, u_o=U_O):
    return [dc.Site("Ti", 0, 0, 0, u=u_ti, label="Ti1"), dc.Site("O", 0, 0, 0.2081, u=u_o)]


def test_anisotropic_same_as_read_cell(dc, tmp_path):
    """Tensors given once per site, rotated by DISCUS for each equivalent
    atom, exactly as for the .cell file with the same tensors."""
    f = tmp_path / "anatase_anis.cell"
    f.write_text(ANATASE_ANIS)
    dc.read_structure(f, supercell=(4, 4, 2))
    ref = snapshot(dc)
    made = dc.crystal_from_sites(ANATASE_LATTICE, "I41/amd", anatase_sites(dc),
                                 supercell=(4, 4, 2))
    got = snapshot(dc)
    np.testing.assert_array_equal(got["pos"], ref["pos"])
    np.testing.assert_array_equal(got["isym"], ref["isym"])
    np.testing.assert_allclose(got["adps"], ref["adps"], atol=1e-12)
    names, _ = made.atoms()
    o_swapped = [U_O[1], U_O[0]] + U_O[2:]
    assert {tuple(r) for r in made.adps()[names == "O"].round(6)} == {tuple(U_O), tuple(o_swapped)}


def test_tensor_against_site_symmetry_is_refused(dc):
    """Ti on -4m2 needs U11 = U22: DISCUS's Wyckoff check refuses the
    tensor, with DISCUS's own error text and the site in the message."""
    bad = (0.002, 0.006, 0.006, 0.0, 0.0, 0.0)
    with pytest.raises(dc.DiffuseError, match="(?s)Invalid anisotropic ADPs.*Wyckoff"):
        dc.crystal_from_sites(ANATASE_LATTICE, "I41/amd", anatase_sites(dc, u_ti=bad))
    # an allowed tensor on the same site is taken
    ok = (0.006, 0.006, 0.002, 0.0, 0.0, 0.0)
    assert dc.crystal_from_sites(ANATASE_LATTICE, "I41/amd", anatase_sites(dc, u_ti=ok)).natoms == 12


# ------------------------------------------------------------------- the API
def test_asymmetric_unit_round_trip_with_labels(dc):
    sites_ = anatase_sites(dc)
    cr = dc.crystal_from_sites(ANATASE_LATTICE, "I41/amd", sites_, supercell=(2, 2, 2))
    asym = cr.asymmetric_unit()
    assert [s.name for s in asym] == ["TI", "O"]
    assert [s.label for s in asym] == ["Ti1", None]
    assert asym[1].position == pytest.approx([0, 0, 0.2081])
    assert asym[0].u == pytest.approx(U_TI) and asym[1].u == pytest.approx(U_O)


def test_composition(dc):
    cr = dc.crystal_from_sites(ANATASE_LATTICE, "I41/amd", anatase_sites(dc), supercell=(2, 2, 2))
    assert cr.composition() == {"TI": 32, "O": 64}
    assert cr.composition(fractions=True) == pytest.approx({"TI": 1 / 3, "O": 2 / 3})


def test_composition_adds_types_of_one_name(dc):
    """bgamma: two oxygen sites, two types, one name."""
    path = [s[0] for s in STRUCTURES if s[0].stem == "bgamma"][0]
    cr = dc.read_structure(path)
    assert cr.composition() == {"AL": 4, "O": 8}


def test_types_one_per_site_or_merged(dc):
    two_o = [dc.Site("Al", 0, 0.6792, 0.25, b=0.1), dc.Site("O", 0, 0.2943, 0.25, b=0.1),
             dc.Site("O", 0, 0.0834, 0.25, b=0.1)]
    lattice = (2.868, 12.232, 3.695, 90, 90, 90)
    assert len(dc.crystal_from_sites(lattice, "Cmcm", two_o).atom_types()[0]) == 3
    assert len(dc.crystal_from_sites(lattice, "Cmcm", two_o, merge_types=True).atom_types()[0]) == 2


def test_supercell_is_centred_as_read_cell(dc):
    cr = dc.crystal_from_sites((3.52, 3.52, 3.52, 90, 90, 90), "Fm-3m", [dc.Site("Ni", 0, 0, 0)],
                               supercell=(4, 3, 1))
    _names, xyz = cr.atoms()
    assert cr.natoms == 48
    assert xyz.min(axis=0) == pytest.approx([-2, -1, 0])


def test_origin_choice(dc):
    """Fd-3m: Si at 8a is (0,0,0) in origin choice 1, (1/8,1/8,1/8) in 2;
    both give the diamond structure (8 atoms)."""
    lattice = (5.431, 5.431, 5.431, 90, 90, 90)
    one = dc.crystal_from_sites(lattice, "Fd-3m", [dc.Site("Si", 0, 0, 0)])
    two = dc.crystal_from_sites(lattice, "Fd-3m", [dc.Site("Si", 1 / 8, 1 / 8, 1 / 8)],
                                origin_choice=2)
    assert one.natoms == two.natoms == 8
    shift = [(n, np.mod(x - 1 / 8, 1.0)) for n, x in sites(one)]   # origin 2 = origin 1 - 1/8
    assert_same_sites(shift, sites(two))


def test_orthorhombic_setting(dc):
    """Pnma given in the setting bac (Pmnb): DISCUS swaps a and b."""
    lattice = (6.0, 5.0, 7.0, 90, 90, 90)
    # Wyckoff 4c of Pnma is (x, 1/4, z); in the setting bac the mirror is normal to a
    assert dc.crystal_from_sites(lattice, "Pnma", [dc.Site("Ca", 0.1, 0.25, 0.3)]).natoms == 4
    assert dc.crystal_from_sites(lattice, "Pnma", [dc.Site("Ca", 0.25, 0.1, 0.3)],
                                 setting="bac").natoms == 4
    assert dc.crystal_from_sites(lattice, "Pnma", [dc.Site("Ca", 0.1, 0.25, 0.3)],
                                 setting="bac").natoms == 8


def test_occupancy_modes(dc):
    lattice = (3.6, 3.6, 3.6, 90, 90, 90)
    alloy = [dc.Site("Cu", 0, 0, 0, b=0.5, occupancy=0.75)]
    keep = dc.crystal_from_sites(lattice, "Fm-3m", alloy, supercell=4)
    assert keep.atom_types()[2] == pytest.approx([0.75])
    clear = dc.crystal_from_sites(lattice, "Fm-3m", alloy, supercell=4, occupancy="clear")
    assert clear.atom_types()[2] == pytest.approx([1.0])
    dc.seed(11)
    apply = dc.crystal_from_sites(lattice, "Fm-3m", alloy, supercell=6, occupancy="apply")
    comp = apply.composition(include_vacancies=True)
    assert comp["CU"] + comp["VOID"] == 864 and 0.6 < comp["CU"] / 864 < 0.9
    # reloading after another crystal gives the same vacancies
    _names, _xyz = apply.atoms()
    types_before = dc.session()._c.atoms()[1].copy()
    dc.read_structure(NICKEL)
    assert apply.composition(include_vacancies=True) == comp
    np.testing.assert_array_equal(dc.session()._c.atoms()[1], types_before)


def test_reloads_when_another_structure_was_read(dc):
    made = dc.crystal_from_sites(ANATASE_LATTICE, "I41/amd", anatase_sites(dc), supercell=2)
    adps = made.adps().copy()
    dc.read_structure(NICKEL)
    np.testing.assert_array_equal(made.adps(), adps)
    assert made.label == "sites"


def test_crystal_from_cif_same_as_read_structure(dc):
    pytest.importorskip("gemmi")
    ref = dc.read_structure(ANATASE, supercell=(3, 3, 2))
    want = snapshot(dc)
    made = dc.crystal_from_cif(ANATASE, supercell=(3, 3, 2))
    got = snapshot(dc)
    assert made.natoms == ref.natoms == 216
    assert made.space_group == ref.space_group
    for key in ("pos", "types", "names", "isym"):
        np.testing.assert_array_equal(got[key], want[key], err_msg=key)
    assert [s.label for s in made.asymmetric_unit()] == ["Ti1", "O1"]


def test_crystal_from_cif_text_and_anisotropic(dc):
    pytest.importorskip("gemmi")
    text = """data_test
_cell_length_a 3.785
_cell_length_b 3.785
_cell_length_c 9.514
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'I 41/a m d'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
Ti1 Ti 0 0 0 0.00467
O1 O 0 0 0.2081 0.00533
loop_
_atom_site_aniso_label
_atom_site_aniso_U_11
_atom_site_aniso_U_22
_atom_site_aniso_U_33
_atom_site_aniso_U_12
_atom_site_aniso_U_13
_atom_site_aniso_U_23
Ti1 0.004 0.004 0.006 0 0 0
O1 0.003 0.008 0.005 0 0 0
"""
    made = dc.crystal_from_cif(text, supercell=(4, 4, 2))
    got = snapshot(dc)
    dc.crystal_from_sites(ANATASE_LATTICE, "I41/amd", anatase_sites(dc), supercell=(4, 4, 2))
    ref = snapshot(dc)
    assert made.natoms == 384
    np.testing.assert_array_equal(got["pos"], ref["pos"])
    np.testing.assert_allclose(got["adps"], ref["adps"], atol=1e-12)


# -------------------------------------------------------------------- errors
@pytest.mark.parametrize("kwargs, match", [
    (dict(sites=[]), "non-empty"),
    (dict(lattice=(1, 2, 3)), "lattice"),
    (dict(supercell=(0, 1, 1)), "supercell"),
    (dict(origin_choice=3), "origin_choice"),
    (dict(setting="xyz"), "setting"),
    (dict(occupancy="random"), "occupancy"),
])
def test_bad_arguments(dc, kwargs, match):
    args = dict(lattice=ANATASE_LATTICE, space_group="I41/amd", sites=anatase_sites(dc))
    args.update(kwargs)
    with pytest.raises(ValueError, match=match):
        dc.crystal_from_sites(**args)


def test_bad_sites(dc):
    with pytest.raises(ValueError, match="b or u"):
        dc.Site("O", 0, 0, 0, b=0.5, u=0.01)
    with pytest.raises(ValueError, match="4 characters"):
        dc.Site("OXYGEN", 0, 0, 0)
    with pytest.raises(ValueError, match="six values"):
        dc.Site("O", 0, 0, 0, u=(0.1, 0.2))


def test_discus_errors(dc):
    with pytest.raises(dc.DiffuseError, match="Q 99"):
        dc.crystal_from_sites(ANATASE_LATTICE, "Q 99", anatase_sites(dc))
    with pytest.raises(dc.DiffuseError):            # two sites on one position
        dc.crystal_from_sites(ANATASE_LATTICE, "I41/amd",
                              [dc.Site("Ti", 0, 0, 0), dc.Site("O", 0, 0, 1e-7)])
    with pytest.raises(dc.DiffuseError):            # a setting of a tetragonal group
        dc.crystal_from_sites(ANATASE_LATTICE, "I41/amd", anatase_sites(dc), setting="cab")
    # a rounded duplicate is accepted with a smaller tolerance
    cr = dc.crystal_from_sites((5, 5, 5, 90, 90, 90), "P1",
                               [dc.Site("Ti", 0, 0, 0), dc.Site("O", 0, 0, 1e-5)],
                               tolerance=1e-6)
    assert cr.natoms == 2


def test_crystal_from_cif_origin_choice_2_from_operations(dc):
    """A CIF listing the operations of Fd-3m in origin choice 2: Si at
    (1/8, 1/8, 1/8) gives diamond (8 atoms), not 16."""
    gemmi = pytest.importorskip("gemmi")
    ops = gemmi.find_spacegroup_by_name("F d -3 m:2").operations()
    text = "data_si\n" + "".join(f"_cell_length_{x} 5.431\n" for x in "abc") \
        + "".join(f"_cell_angle_{x} 90\n" for x in ("alpha", "beta", "gamma")) \
        + "_symmetry_space_group_name_H-M 'F d -3 m'\nloop_\n_space_group_symop_operation_xyz\n" \
        + "".join(op.triplet() + "\n" for op in ops) \
        + "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n" \
        + "Si1 0.125 0.125 0.125\n"
    assert dc.crystal_from_cif(text).natoms == 8


CU_HALF = """\
title Cu, half occupied (test)
spcgr Fm-3m
cell 3.615, 3.615, 3.615, 90.0, 90.0, 90.0
scat  Cu
adp   0.5
occ   0.5
atoms
Cu   0.0, 0.0, 0.0, 0.5
"""


def test_read_cell_default_clears_occupancy(dc, tmp_path):
    """read cell without occupancy: sets the occupancies to 1, as
    crystal_from_sites(occupancy="clear")."""
    f = tmp_path / "cu_half.cell"
    f.write_text(CU_HALF)
    dc.run_macro("discus\n  read\n    cell cu_half.cell, 2, 2, 2\nexit\n", cwd=tmp_path)
    assert dc.session()._c.atom_types()[2][1] == 1.0


def test_read_cell_explicit_clear_clears_occupancy(dc, tmp_path):
    """'occupancy:clear' given explicitly clears the occupancies too (before
    the fix in readcell_supercell only a missing option did), and 'keep'
    keeps them."""
    f = tmp_path / "cu_half.cell"
    f.write_text(CU_HALF)
    dc.run_macro("discus\n  read\n    cell cu_half.cell, 2, 2, 2, occupancy:clear\nexit\n",
                 cwd=tmp_path)
    assert dc.session()._c.atom_types()[2][1] == 1.0
    dc.run_macro("discus\n  read\n    cell cu_half.cell, 2, 2, 2, occupancy:keep\nexit\n",
                 cwd=tmp_path)
    assert dc.session()._c.atom_types()[2][1] == 0.5
