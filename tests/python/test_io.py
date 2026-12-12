"""dc.io: one reader and writer for every file format.

Every reader is checked against DISCUS doing the same from the file
(the same arrays), every writer by reading back what it wrote; and
Crystal.save() against the discus_suite binary's own ``save``.

    DIFFUSE_PYTHON_PATH=<build>/python pytest tests/python/test_io.py
"""

from __future__ import annotations

import os
import shutil
import subprocess

import numpy as np
import pytest

from test_crystal_save_export import CMM2, CUO, HEXAGONAL, NICKEL, assert_same, snapshot
from test_wp3_structures import ANATASE, REPO, STRUCTURES, T, assert_same_sites, element, sites

SHELX = T / "01.Simulation/Original/cmm2_export.ins"
RMC6F = T / "01.Simulation/Original/cmm2_export.rmc6f"


@pytest.fixture
def dc(suite):
    import diffuse
    return diffuse


def by_hand(dc, tmp_path, file, command, *, supercell=None):
    """DISCUS's import run by hand, then the file it wrote read."""
    shutil.copy(file, tmp_path / file.name)
    dc.run_macro(f"discus\n  {command}, {file.name}\nexit", cwd=tmp_path)
    made = [p for p in tmp_path.iterdir() if p.suffix in (".cell", ".stru")]
    assert len(made) == 1
    return dc.read_structure(made[0], supercell=supercell)


# -------------------------------------------------------------- the table
def test_formats_table(dc):
    table = dc.io.formats()
    names = [f.name for f in table]
    assert names[:4] == ["cell", "cif", "stru", "nexus"]
    assert all(f.read or f.write for f in table)
    text = str(table)
    assert text.splitlines()[0].split()[:3] == ["name", "suffixes", "read"]
    assert len(text.splitlines()) == len(table) + 1
    assert table._repr_html_().count("<tr>") == len(table) + 1


# ------------------------------------------------------ DISCUS's own readers
@pytest.mark.parametrize("path, supercell", [(ANATASE, (2, 2, 1)), (CUO, (1, 2, 2)), (CMM2, None)],
                         ids=["cif", "cell", "cell-unit"])
def test_read_native_same_as_read_structure(dc, path, supercell):
    ref = snapshot(dc, dc.read_structure(path, supercell=supercell))
    cr = dc.io.read(path, supercell=supercell)
    assert cr.label == path.name
    assert_same(ref, snapshot(dc, cr))


@pytest.mark.parametrize("suffix", [".stru", ".h5"])
def test_read_saved_file(dc, tmp_path, suffix):
    cr = dc.read_structure(CMM2, supercell=(2, 2, 1))
    ref = snapshot(dc, cr)
    back = dc.io.read(dc.io.write(cr, tmp_path / f"cmm2{suffix}"))
    assert_same(ref, snapshot(dc, back))


# ------------------------------------------------------------ DISCUS import
@pytest.mark.parametrize("supercell", [None, (2, 2, 2)])
def test_read_shelx_same_as_import(dc, tmp_path, supercell):
    """SHELX: DISCUS's import makes a .cell file; reading it gives the same
    crystal as dc.io.read, including the supercell."""
    ref = snapshot(dc, by_hand(dc, tmp_path, SHELX, "import shelx", supercell=supercell))
    cr = dc.io.read(SHELX, supercell=supercell)
    assert cr.label == SHELX.name and cr.space_group.replace(" ", "") == "Cmm2"
    assert_same(ref, snapshot(dc, cr))


def test_read_shelx_labels(dc, tmp_path):
    cr = dc.io.read(SHELX, names="labels")
    assert sorted(set(cr.atoms()[0])) == ["H", "O"]       # labels O and H in this file
    with pytest.raises(ValueError, match="sfac"):
        dc.io.read(SHELX, names="symbols")


def test_read_rmcprofile_same_as_import(dc, tmp_path):
    ref = snapshot(dc, by_hand(dc, tmp_path, RMC6F, "import rmcprofile"))
    cr = dc.io.read(RMC6F)
    assert cr.natoms == 324
    assert_same(ref, snapshot(dc, cr))


def test_read_rmcprofile_sorted_into_unit_cells(dc):
    cr = dc.io.read(RMC6F, sort=True)
    lattice, _spcgr, cells, per_cell = dc.session()._c.cell()
    assert cr.natoms == 324 and tuple(cells) == (3, 3, 3) and per_cell == 12
    assert lattice[:3] == pytest.approx((10, 10, 10))


def test_imported_crystal_is_read_again_when_used(dc):
    """A Crystal from an import remembers the format and options: after
    another structure was read, it is imported again, the same."""
    cr = dc.io.read(RMC6F, sort=True)
    ref = snapshot(dc, cr)
    dc.read_structure(NICKEL)
    dc.powder(cr, qmax=3)                     # loads cr again
    assert dc.session().current_crystal is cr
    assert_same(ref, snapshot(dc, cr))


LAMMPS_TRICLINIC = """ITEM: TIMESTEP
100
ITEM: NUMBER OF ATOMS
4
ITEM: BOX BOUNDS xy xz yz pp pp pp
0.0 4.0 0.0
0.0 4.0 0.0
0.0 4.0 0.0
ITEM: ATOMS id type xs ys zs
1 1 0.0 0.0 0.0
2 2 0.5 0.5 0.0
3 2 0.5 0.0 0.5
4 2 0.0 0.5 0.5
"""
LAMMPS_ORTHOGONAL = LAMMPS_TRICLINIC.replace("BOX BOUNDS xy xz yz pp pp pp", "BOX BOUNDS pp pp pp") \
    .replace("0.0 4.0 0.0\n", "0.0 4.0\n")
AU3CU = [("AU", (0, 0, 0)), ("CU", (0.5, 0.5, 0)), ("CU", (0.5, 0, 0.5)), ("CU", (0, 0.5, 0.5))]


def test_read_lammps_triclinic_box(dc, tmp_path):
    """Fixed DISCUS bug: the title of the .stru file was never set."""
    (tmp_path / "au3cu.lammpstrj").write_text(LAMMPS_TRICLINIC)
    cr = dc.io.read(tmp_path / "au3cu.lammpstrj", names=["AU", "CU"])
    assert cr.lattice == pytest.approx((4, 4, 4, 90, 90, 90))
    assert_same_sites(AU3CU, sites(cr))


def test_read_lammps_orthogonal_box(dc, tmp_path):
    """Fixed DISCUS bug: only triclinic boxes (BOX BOUNDS xy xz yz) were read."""
    (tmp_path / "au3cu.lammpstrj").write_text(LAMMPS_ORTHOGONAL)
    cr = dc.io.read(tmp_path / "au3cu.lammpstrj", names=["AU", "CU"])
    assert cr.lattice == pytest.approx((4, 4, 4, 90, 90, 90))
    assert_same_sites(AU3CU, sites(cr))


def test_read_lammps_bad_names(dc, tmp_path):
    (tmp_path / "x.lammpstrj").write_text(LAMMPS_TRICLINIC)
    with pytest.raises(ValueError, match="atom names"):
        dc.io.read(tmp_path / "x.lammpstrj", names=["GOLDEN", "CU"])


def cmaker_text():
    """A CrystalMaker atom list in the fixed columns DISCUS reads
    (cmaker2discus): the header line after 'Elmt' is skipped."""
    lines = ["Unit cell",
             f"  a =  {3.25:10.7f}    b = {3.25:10.7f}     c = {5.2:10.7f}",
             f"  al = {90:10.7f}   be = {90:10.7f}    ga = {120:10.7f}",
             "", "List all 2 atoms", "Elmt Label   x           y           z", "-" * 48]
    lines += [f"{e:2s}{lab:10s}{x:12.7f}{y:12.7f}{z:12.7f}"
              for e, lab, x, y, z in [("ZN", "Zn1", 1 / 3, 2 / 3, 0), ("O", "O1", 1 / 3, 2 / 3, 0.38)]]
    return "\n".join(lines) + "\n"


def test_read_cmaker(dc, tmp_path):
    """Fixed DISCUS bug: the lengths were read twice, the angles never."""
    (tmp_path / "zno.txt").write_text(cmaker_text())
    cr = dc.io.read(tmp_path / "zno.txt", format="cmaker")
    assert cr.lattice == pytest.approx((3.25, 3.25, 5.2, 90, 90, 120))
    assert_same_sites([("ZN", (1 / 3, 2 / 3, 0)), ("O", (1 / 3, 2 / 3, 0.38))], sites(cr))


def test_read_cmaker_bad_file_is_an_error(dc, tmp_path):
    """Fixed DISCUS bug: a line it could not read stopped the program."""
    (tmp_path / "bad.txt").write_text(cmaker_text().replace(f"{3.25:10.7f}", "  x.y.z   ", 1))
    with pytest.raises(dc.MacroError, match="CrystalMaker"):
        dc.io.read(tmp_path / "bad.txt", format="cmaker")


# ---------------------------------------------------------------------- xyz
@pytest.mark.parametrize("path, supercell", [(ANATASE, (2, 2, 1)), (HEXAGONAL, (3, 3, 2)),
                                             (CUO, (2, 1, 2))],
                         ids=["anatase", "anisotropic", "monoclinic"])
def test_xyz_round_trip(dc, tmp_path, path, supercell):
    """Extended xyz keeps names, positions, B, occupancy, tensors, the unit
    cells and the space group; the calculations are the same."""
    cr = dc.read_structure(path, supercell=supercell)
    names, xyz = cr.atoms()
    tnames, b, occ = cr.atom_types()
    types = dc.session()._c.atoms()[1]
    adps = cr.adps()
    p_ref = dc.powder(cr, qmax=6).intensity
    out = dc.io.write(cr, tmp_path / "crystal.xyz")
    assert out.read_text().splitlines()[0].strip() == str(cr.natoms)
    back = dc.io.read(out)
    assert back.label == "crystal.xyz" and back.supercell == supercell
    assert back.space_group == cr.space_group
    assert back.lattice == pytest.approx(cr.lattice, abs=1e-6)
    bnames, bxyz = back.atoms()
    btnames, bb, bocc = back.atom_types()
    btypes = dc.session()._c.atoms()[1]
    assert bnames.tolist() == names.tolist()
    np.testing.assert_allclose(bxyz, xyz, atol=1e-6)
    np.testing.assert_allclose(bb[btypes - 1], b[types - 1], atol=1e-6)
    np.testing.assert_allclose(bocc[btypes - 1], occ[types - 1], atol=1e-6)
    np.testing.assert_allclose(back.adps(), adps, atol=1e-7)
    np.testing.assert_allclose(dc.powder(back, qmax=6).intensity, p_ref, rtol=1e-6)


def test_xyz_written_file_is_extended_xyz(dc, tmp_path):
    ase_io = pytest.importorskip("ase.io")
    cr = dc.read_structure(NICKEL, supercell=2)
    atoms = ase_io.read(dc.io.write(cr, tmp_path / "ni.xyz"))
    assert len(atoms) == 32 and set(atoms.get_chemical_symbols()) == {"Ni"}
    np.testing.assert_allclose(atoms.cell.cellpar(), [2 * cr.a] * 3 + [90] * 3, atol=1e-6)


PLAIN = """3
water, Cartesian coordinates in A
O2-   0.000  0.000  0.000
H1+   0.757  0.586  0.000
H1+  -0.757  0.586  0.000
"""


def test_plain_xyz_with_lattice(dc, tmp_path):
    (tmp_path / "w.xyz").write_text(PLAIN)
    cr = dc.io.read(tmp_path / "w.xyz", lattice=(10, 10, 10, 90, 90, 90), b_iso=0.5)
    assert cr.atoms()[0].tolist() == ["O2-", "H1+", "H1+"]
    np.testing.assert_allclose(cr.cartesian()[1], [0.757, 0.586, 0], atol=1e-9)
    assert set(cr.atom_types()[1]) == {0.5}


def test_plain_xyz_auto_box(dc, tmp_path):
    (tmp_path / "w.xyz").write_text(PLAIN)
    cr = dc.io.read(tmp_path / "w.xyz", box="auto", padding=4)
    assert cr.lattice == pytest.approx((1.514 + 8, 0.586 + 8, 8, 90, 90, 90))
    frac = cr.positions()
    assert frac.min() >= 0 and frac.max() <= 1
    d = cr.cartesian() - cr.cartesian()[0]
    np.testing.assert_allclose(d[2], [-0.757, 0.586, 0], atol=1e-9)


def test_plain_xyz_frames(dc, tmp_path):
    second = PLAIN.replace("0.586", "0.600")
    (tmp_path / "w.xyz").write_text(PLAIN + second)
    last = dc.io.read(tmp_path / "w.xyz", box="auto")
    first = dc.io.read(tmp_path / "w.xyz", box="auto", frame=0)
    assert last.lattice[1] == pytest.approx(10.6) and first.lattice[1] == pytest.approx(10.586)
    with pytest.raises(ValueError, match="2 frame"):
        dc.io.read(tmp_path / "w.xyz", box="auto", frame=5)


@pytest.mark.parametrize("text, kwargs, error, match", [
    (PLAIN, {}, ValueError, "lattice="),
    (PLAIN, {"box": "auto", "lattice": (5, 5, 5, 90, 90, 90)}, ValueError, "lattice="),
    (PLAIN, {"box": "tight"}, ValueError, "'auto'"),
    (PLAIN.replace("3\n", "4\n", 1), {"box": "auto"}, Exception, "4 atoms"),
    (PLAIN.replace("0.757  0.586", "x y"), {"box": "auto"}, Exception, "atom 2"),
    (PLAIN, {"box": "auto", "names": ["O"]}, TypeError, "names"),
])
def test_plain_xyz_errors(dc, tmp_path, text, kwargs, error, match):
    (tmp_path / "w.xyz").write_text(text)
    with pytest.raises(error, match=match):
        dc.io.read(tmp_path / "w.xyz", **kwargs)


# ---------------------------------------------------------------- ASE, VASP
def test_read_vasp_written_by_ase(dc, tmp_path):
    ase_io = pytest.importorskip("ase.io")
    from ase.build import bulk
    ase_io.write(str(tmp_path / "POSCAR"), bulk("Cu", "fcc", a=3.61, cubic=True) * (2, 2, 2),
                 format="vasp", direct=True)
    cr = dc.io.read(tmp_path / "POSCAR", b_iso=0.6)
    assert cr.natoms == 32 and set(cr.atoms()[0]) == {"CU"}
    assert cr.lattice == pytest.approx((7.22, 7.22, 7.22, 90, 90, 90))


def test_vasp_export_read_back(dc, tmp_path):
    """Fixed DISCUS bug: the line of element symbols was missing (VASP 4
    layout), and atoms of several types with one name came out of order.
    A CIF in P1 gives one type per atom: the hardest case for the order."""
    cr = dc.read_structure(ANATASE, supercell=(1, 2, 2))
    p1 = dc.read_structure(cr.export(tmp_path / "p1.cif"))
    assert len(p1.atom_types()[0]) > 2
    for crystal in (cr, p1):
        lines = dc.io.write(crystal, tmp_path / "POSCAR").read_text().splitlines()
        assert lines[5].split() == ["Ti", "O"]
        back = dc.io.read(tmp_path / "POSCAR")
        cells = np.array(crystal.supercell or dc.session()._c.cell()[2]) if crystal is cr else 1
        names, xyz = crystal.atoms()
        assert_same_sites([(element(n), np.mod(x / cells, 1)) for n, x in zip(names, xyz)],
                          [(element(n), np.mod(x, 1)) for n, x in zip(*back.atoms())],
                          names=element)


def test_ase_format_both_ways(dc, tmp_path):
    pytest.importorskip("ase.io")
    cr = dc.read_structure(NICKEL, supercell=2)
    out = dc.io.write(cr, tmp_path / "ni.json", format="ase")
    back = dc.io.read(out, format="ase", b_iso=0.3)
    assert back.natoms == 32
    assert back.lattice == pytest.approx((2 * cr.a, 2 * cr.a, 2 * cr.a, 90, 90, 90), abs=1e-6)
    out = dc.io.write(cr, tmp_path / "ni.data", format="ase", ase_format="proteindatabank")
    assert "CRYST1" in out.read_text()


# ------------------------------------------------------------------- write
def test_write_dispatches_to_save_and_export(dc, tmp_path):
    cr = dc.read_structure(CUO, supercell=(2, 2, 1))
    assert dc.io.write(cr, tmp_path / "a.stru").read_text() == \
        cr.save(tmp_path / "b.stru").read_text()
    assert "Version 6f" in dc.io.write(cr, tmp_path / "a.rmc6f").read_text()
    with pytest.raises(ValueError, match="rmc7"):
        dc.io.write(cr, tmp_path / "a.rmc6f", version=7)
    seven = dc.io.write(cr, tmp_path / "a.rmc7")
    assert seven.name == "a.rmc7" and seven.is_file()
    assert dc.io.read(seven).natoms == cr.natoms
    assert dc.io.write(cr, tmp_path / "cuo_atoms_01.txt", format="scatty").is_file()


@pytest.mark.parametrize("call, error, match", [
    (lambda dc, cr, d: dc.io.write(cr, d / "x.cell"), ValueError, "read, not written"),
    (lambda dc, cr, d: dc.io.write(cr, d / "x.unknown"), ValueError, "format"),
    (lambda dc, cr, d: dc.io.write(cr, d / "x.xyz", version=6), TypeError, "xyz"),
    (lambda dc, cr, d: dc.io.write(cr, d / "x.stru", version=6), TypeError, "save"),
    (lambda dc, cr, d: dc.io.write(cr, d / "x.xyz", format="pdb"), ValueError, "unknown format"),
    (lambda dc, cr, d: dc.io.read(d / "none.cif"), FileNotFoundError, "none"),
    (lambda dc, cr, d: dc.io.read(dc.io.write(cr, d / "y_atoms_01.txt", format="scatty"),
                                  format="scatty"), ValueError, "written, not read"),
    (lambda dc, cr, d: dc.io.read(SHELX, sort=True), TypeError, "names"),
    (lambda dc, cr, d: dc.io.read(dc.io.write(cr, d / "y.xyz"), supercell=2), ValueError,
     "supercell"),
])
def test_bad_calls(dc, tmp_path, call, error, match):
    cr = dc.read_structure(NICKEL)
    with pytest.raises(error, match=match):
        call(dc, cr, tmp_path)


def test_read_structure_takes_the_new_formats(dc):
    assert dc.read_structure(SHELX, supercell=2).natoms == 96
    with pytest.raises(dc.DiffuseError, match="unsupported"):
        dc.read_structure(REPO / "README.md")


# ------------------------------------------- save against the legacy binary
def _discus_suite():
    import importlib.util
    spec = importlib.util.spec_from_file_location("_runner", REPO / "tools" / "run_legacy_tests.py")
    runner = importlib.util.module_from_spec(spec)
    import sys
    sys.modules.setdefault("_runner", runner)
    spec.loader.exec_module(runner)
    return runner.find_exe(None)


@pytest.mark.parametrize("path", [s[0] for s in STRUCTURES], ids=lambda p: p.stem)
def test_save_matches_the_binary(dc, tmp_path, path):
    """WP3's 'done when': the file Crystal.save() writes is the file the
    discus_suite program writes for the same structure, byte for byte."""
    exe = _discus_suite()
    if exe is None:
        pytest.skip("discus_suite not found (set DISCUS_SUITE)")
    shutil.copy(path, tmp_path / path.name)
    (tmp_path / "save.mac").write_text(
        f"discus\nread\ncell {path.name}, 2, 2, 1\nsave\noutfile binary.stru\nwrite all\n"
        "run\nexit\nexit\nexit\n")
    env = dict(os.environ, DISPLAY="")
    run = subprocess.run([str(exe), "-macro", "save.mac"], cwd=tmp_path, env=env,
                         stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=120)
    assert (tmp_path / "binary.stru").is_file(), run.stdout[-2000:]
    ours = dc.read_structure(path, supercell=(2, 2, 1)).save(tmp_path / "python.stru")
    assert ours.read_bytes() == (tmp_path / "binary.stru").read_bytes()


# --------------------------------------------------------------- vacancies
def test_xyz_with_and_without_vacancies(dc, tmp_path):
    """A nanoparticle cut from a supercell: without its vacancies the file
    holds the particle (one cell, P1); with them, the whole supercell.
    Both give the same PDF."""
    particle = dc.read_structure(NICKEL, supercell=6).cut("sphere", radius=6.0)
    names = particle.atoms()[0]
    g = dc.pdf(particle, rmax=10).G
    small = dc.io.read(dc.io.write(particle, tmp_path / "small.xyz"))
    assert small.natoms == int((names != "VOID").sum()) and small.supercell == (1, 1, 1)
    full = dc.io.read(dc.io.write(particle, tmp_path / "full.xyz", vacancies=True))
    assert full.natoms == particle.natoms and full.supercell == (6, 6, 6)
    assert full.atoms()[0].tolist() == names.tolist()
    for back in (small, full):
        np.testing.assert_allclose(dc.pdf(back, rmax=10).G, g, atol=1e-4 * np.abs(g).max())


def test_make_crystal_void_is_a_vacancy(dc):
    cr = dc.make_crystal((4, 4, 4, 90, 90, 90), ["NI", "VOID", "NI", "NI"],
                         [[0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5]])
    _pos, types, prop, _mole = dc.session()._c.atoms()
    assert types.tolist() == [1, 0, 1, 1] and prop.tolist() == [1, 0, 1, 1]
    assert cr.atom_types()[0].tolist() == ["NI"]
    assert cr.atoms()[0].tolist() == ["NI", "VOID", "NI", "NI"]
    assert len(cr.to_ase()) == 3
    kept = cr.to_ase(vacancies=True)
    assert kept.get_chemical_symbols() == ["Ni", "X", "Ni", "Ni"]
    back = dc.from_ase(kept)
    assert dc.session()._c.atoms()[1].tolist() == [1, 0, 1, 1] and back.natoms == 4
    with pytest.raises(ValueError, match="not VOID"):
        dc.make_crystal((4, 4, 4, 90, 90, 90), ["VOID"], [[0, 0, 0]])
