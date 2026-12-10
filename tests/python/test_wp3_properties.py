"""Atom properties: Crystal.properties(), select(), set_property() and
make_crystal(properties=), each checked against DISCUS doing the same
(its property menu, its own selection, boundary, save and read).

    DIFFUSE_PYTHON_PATH=<build>/python pytest tests/python/test_wp3_properties.py
"""

from __future__ import annotations

import itertools

import numpy as np
import pytest

from test_wp3_structures import T

CMM2 = T / "01.Simulation/cmm2_scat.cell"            # molecules
NICKEL = T / "03.Pair_Distribution_Function/ni.cell"
CUO = T / "02.Calculation_Scattering/cuo.cell"        # two atom types

BITS = [1, 2, 4, 8, 16, 32, 64, 128]                 # NORMAL ... TEMP


@pytest.fixture
def dc(suite):
    import diffuse
    return diffuse


def discus_props(dc):
    """Property flags of the crystal DISCUS holds, straight from the C interface."""
    return dc.session()._c.atoms()[2].astype(int)


def surface_normals(dc, atoms):
    """DISCUS's surface vector surf[i, 1..3] of the given atoms (0-based)."""
    result = []
    for i in atoms:
        dc.run_macro("discus\n" + "".join(f"  r[{k}] = surf[{i + 1},{k}]\n" for k in (1, 2, 3))
                     + "exit")
        result.append([dc.session().value(f"r[{k}]") for k in (1, 2, 3)])
    return result


def nanoparticle(dc):
    """A nickel sphere cut by DISCUS: outside atoms (type 0) and an external
    surface, as boundary marks them."""
    cr = dc.read_structure(NICKEL, supercell=(6, 6, 6))
    dc.run_macro("discus\n  surface\n    set distance, external, all, 1.5\n"
                 "    boundary sphere, 5.0\n  exit\nexit")
    dc.session().current_crystal = None    # DISCUS changed the crystal: no reload of cr
    return cr


# --- reading ----------------------------------------------------------------------

def test_property_enum(dc):
    assert [int(p) for p in dc.Property] == BITS
    assert dc.Property["OUTSIDE"] == 8


def test_ordinary_crystal_is_normal(dc):
    cr = dc.read_structure(NICKEL, supercell=(2, 2, 2))
    assert set(cr.properties()) == {1}


def test_molecule_bit_follows_molecules(dc):
    cr = dc.read_structure(CMM2, supercell=(2, 2, 1))
    flags = cr.properties()
    _types, mols = cr.molecules()
    in_mol = np.zeros(cr.natoms, bool)
    in_mol[np.concatenate(mols)] = True
    assert ((flags & dc.Property.MOLECULE) != 0).tolist() == in_mol.tolist()
    assert in_mol.any()


def test_properties_after_boundary(dc):
    """boundary clears NORMAL and sets OUTSIDE for the atoms it removes (type
    0), and EXTERNAL near the surface; properties() reports what DISCUS holds."""
    nanoparticle(dc)
    flags = discus_props(dc)
    types = dc.session()._c.atoms()[1]
    outside = (flags & dc.Property.OUTSIDE) != 0
    assert outside.tolist() == (types == 0).tolist()
    assert ((flags[outside] & dc.Property.NORMAL) == 0).all()
    assert ((flags & dc.Property.EXTERNAL) != 0).any()


# --- selection: the same as DISCUS's check_select_status ------------------------------

def mixed_crystal(dc):
    """CuO 3 x 3 x 3 with every settable property on some atoms."""
    cr = dc.read_structure(CUO, supercell=(3, 3, 3))
    rng = np.random.default_rng(5)
    flags = cr.properties()
    for bit in (4, 8, 16, 32, 64, 128):
        flags[rng.random(cr.natoms) < 0.3] |= bit
    dc.session()._c.set_properties(flags)
    dc.session().current_crystal = None
    return cr, flags


def test_select_matches_discus(dc):
    _cr, flags = mixed_crystal(dc)
    c = dc.session()._c
    rng = np.random.default_rng(11)
    cases = [(bit, bit) for bit in BITS] + [(bit, 0) for bit in BITS]
    for _ in range(40):
        mask = int(rng.integers(1, 256))
        cases.append((mask, int(rng.integers(0, 256)) & mask))
    for mask, values in cases:
        python = (flags & mask) == values
        assert python.tolist() == c.select_atoms(mask, values).tolist(), (mask, values)


def test_select_method(dc):
    cr, flags = mixed_crystal(dc)
    cr._properties = flags                       # what mixed_crystal gave DISCUS
    dc.session().current_crystal = cr
    sel = cr.select(present=["external", dc.Property.TEMP], absent="outside")
    assert sel.tolist() == ((flags & (16 | 128 | 8)) == (16 | 128)).tolist()
    names = cr.atoms()[0]
    sel_cu = cr.select("CU2+", present="domain")
    assert sel_cu.tolist() == ((names == "CU2+") & ((flags & 4) != 0)).tolist()
    assert cr.select().all()
    with pytest.raises(ValueError, match="both present and absent"):
        cr.select(present="temp", absent="temp")
    with pytest.raises(ValueError, match="unknown property"):
        cr.select(present="purple")


# --- setting: the same as DISCUS's property menu ---------------------------------------

@pytest.mark.parametrize("prop", ["domain", "outside", "internal", "ligand", "temp"])
def test_set_property_atoms_like_discus(dc, prop):
    """set_property gives the same flags as "property / set <prop> atoms i, j"."""
    dc.read_structure(CUO, supercell=(3, 3, 3))
    dc.run_macro(f"discus\n  property\n    set {prop}, atoms, 5, 20\n  exit\nexit")
    reference = discus_props(dc)
    cr = dc.read_structure(CUO, supercell=(3, 3, 3))
    mine = cr.set_property(prop, atoms=np.arange(4, 20))
    assert mine.properties().tolist() == reference.tolist()


def test_set_property_types_like_discus(dc):
    """By atom name: "property / set temp types CU2+"."""
    dc.read_structure(CUO, supercell=(3, 3, 3))
    dc.run_macro("discus\n  property\n    set temp, types, CU2+\n  exit\nexit")
    reference = discus_props(dc)
    cr = dc.read_structure(CUO, supercell=(3, 3, 3))
    assert cr.set_property("temp", atoms="cu2+").properties().tolist() == reference.tolist()


def test_clear_property_like_discus(dc):
    dc.read_structure(CUO, supercell=(3, 3, 3))
    dc.run_macro("discus\n  property\n    set ligand, atoms, all\n"
                 "    clear ligand, atoms, 3, 9\n  exit\nexit")
    reference = discus_props(dc)
    cr = dc.read_structure(CUO, supercell=(3, 3, 3)).set_property("ligand")
    cleared = cr.set_property("ligand", atoms=np.arange(2, 9), value=False)
    assert cleared.properties().tolist() == reference.tolist()


def test_set_external_gives_discus_surface_normals(dc):
    """EXTERNAL also sets the local surface normal, as "set external" does."""
    nanoparticle(dc)
    inside = np.flatnonzero((discus_props(dc) & 8) == 0)
    atoms = inside[::11].tolist()                  # atoms of the particle, some at its surface
    dc.run_macro("discus\n  property\n" +
                 "".join(f"    set external, atoms, {i + 1}\n" for i in atoms) + "  exit\nexit")
    reference = discus_props(dc), surface_normals(dc, atoms)
    nanoparticle(dc)
    flags = discus_props(dc)
    flags[atoms] |= 16
    dc.session()._c.set_properties(flags)
    assert discus_props(dc).tolist() == reference[0].tolist()
    assert surface_normals(dc, atoms) == reference[1]
    assert any(any(v) for v in reference[1])       # DISCUS found surface normals


def test_normal_and_molecule_cannot_be_set(dc):
    cr = dc.read_structure(NICKEL, supercell=(2, 2, 2))
    for prop in ("normal", dc.Property.MOLECULE, ["temp", "normal"]):
        with pytest.raises(ValueError, match="cannot be set"):
            cr.set_property(prop)
    flags = cr.properties()
    flags[0] = 0                                   # the C function refuses it too
    with pytest.raises(dc.DiffuseError):
        dc.crystal._apply_properties(flags)


def test_atoms_argument(dc):
    cr = dc.read_structure(CUO, supercell=(2, 2, 2))
    n = cr.natoms
    mask = np.zeros(n, bool)
    mask[[1, 3]] = True
    for atoms in (mask, [1, 3], np.array([1, 3]), (1, 3)):
        assert ((cr.set_property("temp", atoms=atoms).properties() & 128) != 0).tolist() \
            == mask.tolist()
    with pytest.raises(IndexError):
        cr.set_property("temp", atoms=[n])
    with pytest.raises(ValueError, match="one value per atom"):
        cr.set_property("temp", atoms=np.ones(n + 1, bool))
    with pytest.raises(ValueError, match="no atoms named"):
        cr.set_property("temp", atoms="XX")


# --- new crystal or in place, and keeping the properties ----------------------------------

def test_new_crystal_by_default(dc):
    cr = dc.read_structure(NICKEL, supercell=(2, 2, 2))
    marked = cr.set_property("temp", atoms=[0])
    assert marked is not cr
    assert set(cr.properties()) == {1}                 # the original, loaded again
    assert marked.properties()[0] == 1 + 128
    same = cr.set_property("domain", atoms=[1], inplace=True)
    assert same is cr and cr.properties()[1] == 1 + 4


def test_properties_survive_reload(dc):
    """Properties set from Python come back when DISCUS loads the crystal
    again from its file or arrays, after holding another one."""
    from_file = dc.read_structure(NICKEL, supercell=(3, 3, 3)).set_property("outside", atoms=[2, 5])
    xyz = np.array([[0, 0, 0], [0.5, 0.5, 0.5]])
    from_arrays = dc.make_crystal((4, 4, 4, 90, 90, 90), ["NA", "CL"], xyz,
                                  properties=[0, 64 + 128])
    assert from_arrays.properties().tolist() == [1, 1 + 64 + 128]
    dc.read_structure(CUO, supercell=(2, 2, 2))        # something else in between
    expected = np.ones(from_file.natoms, int)
    expected[[2, 5]] |= 8
    assert from_file.properties().tolist() == expected.tolist()
    assert from_arrays.properties().tolist() == [1, 1 + 64 + 128]


def test_make_crystal_properties_checked(dc):
    xyz = np.array([[0, 0, 0], [0.5, 0.5, 0.5]])
    with pytest.raises(ValueError, match="one integer per atom"):
        dc.make_crystal((4, 4, 4, 90, 90, 90), ["NA", "CL"], xyz, properties=[8])
    with pytest.raises(ValueError, match="not properties"):
        dc.make_crystal((4, 4, 4, 90, 90, 90), ["NA", "CL"], xyz, properties=[256, 0])


def test_properties_saved_and_read_back(dc, tmp_path):
    cr = dc.read_structure(CUO, supercell=(2, 2, 2))
    marked = cr.set_property(["temp", "ligand"], atoms="O2-")
    path = marked.save(tmp_path / "marked.stru")
    again = dc.read_structure(path)
    assert again.properties().tolist() == marked.properties().tolist()


def test_combinations_of_set_and_clear(dc):
    """Every pair of settable properties, set then one cleared."""
    cr = dc.read_structure(NICKEL, supercell=(2, 2, 2))
    for a, b in itertools.combinations(["domain", "outside", "internal", "ligand", "temp"], 2):
        both = cr.set_property([a, b], atoms=[0, 1])
        one = both.set_property(b, atoms=[0, 1], value=False)
        bit = int(dc.Property[a.upper()])
        assert one.properties()[:3].tolist() == [1 + bit, 1 + bit, 1]
