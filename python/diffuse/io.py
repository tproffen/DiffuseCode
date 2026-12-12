"""Reading and writing crystal structure files: ``dc.io``.

One place for every file format the package knows::

    import diffuse as dc

    cr = dc.io.read("cuo.ins", supercell=(4, 4, 4))     # SHELX, through DISCUS's import
    dc.io.write(cr, "cuo_444.xyz")                      # extended xyz
    dc.io.formats()                                     # what each format reads and keeps

:func:`read` picks the reader from the file suffix (or ``format=``):
DISCUS's own readers (``.cell``, ``.cif``, ``.stru``, ``.h5``), DISCUS's
``import`` for SHELX, RMCProfile, LAMMPS and CrystalMaker files, ASE for
VASP and any other format ASE reads, and a reader of its own for xyz.
:func:`write` calls :meth:`Crystal.save` or :meth:`Crystal.export`, or
writes xyz (or any ASE format). :func:`diffuse.read_structure` is
``dc.io.read`` without the format options.
"""

from __future__ import annotations

import os
import shutil
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ._session import DiffuseError, session

__all__ = ["FileFormat", "FormatTable", "formats", "read", "write"]


@dataclass(frozen=True)
class FileFormat:
    """One entry of :func:`formats`."""

    name: str
    """The value for ``format=``."""
    suffixes: tuple[str, ...]
    """File suffixes recognised without ``format=``."""
    read: str
    """How it is read (empty: not read)."""
    write: str
    """How it is written (empty: not written)."""
    keeps: str
    """What a crystal keeps in this format."""


_FORMATS = (
    FileFormat("cell", (".cell",), "DISCUS read cell", "",
               "asymmetric unit + space group: types, B, occupancy, tensors, molecules"),
    FileFormat("cif", (".cif",), "DISCUS read cell", "DISCUS export cif",
               "read: the asymmetric unit (see also crystal_from_cif); written: every atom "
               "in P1, U_iso"),
    FileFormat("stru", (".stru",), "DISCUS read stru", "DISCUS save",
               "everything: types, B, occupancy, tensors, properties, molecules, unit cells"),
    FileFormat("nexus", (".h5", ".hdf5"), "DISCUS read stru", "DISCUS save, format nexus",
               "as .stru, binary (also read by RMCProfile, Yell, Scatty)"),
    FileFormat("shelx", (".ins", ".res"), "DISCUS import shelx", "DISCUS export shelx",
               "asymmetric unit + space group, anisotropic U; occupancies are not read"),
    FileFormat("rmcprofile", (".rmc6f", ".rmc7", ".cssr"), "DISCUS import rmcprofile",
               "DISCUS export rmcprofile", "every atom, elements only (no charges, no B)"),
    FileFormat("lammps", (".lammpstrj",), "DISCUS import lammps", "",
               "a LAMMPS dump (id type xs ys zs): positions; names from names=, "
               "otherwise Q001, Q002 ..."),
    FileFormat("cmaker", (), "DISCUS import cmaker", "",
               "a CrystalMaker atom list: names and positions, in P1"),
    FileFormat("vasp", (".vasp", ".poscar"), "ASE", "DISCUS export vasp",
               "every atom: elements and positions (files named POSCAR or CONTCAR too)"),
    FileFormat("scatty", (), "", "DISCUS export scatty",
               "unit cell, box of cells, sites; the file ends in _atoms_01.txt"),
    FileFormat("xyz", (".xyz", ".extxyz"), "diffuse (plain), ASE (extended)",
               "diffuse (extended xyz)",
               "written: names, B, occupancy, tensors, unit cell, space group; "
               "plain xyz: names and positions only"),
    FileFormat("ase", (), "ASE", "ASE",
               "whatever the ASE format holds: elements and positions at least"),
)
_BY_NAME = {f.name: f for f in _FORMATS}
_BY_SUFFIX = {s: f.name for f in _FORMATS for s in f.suffixes}
_NAMED = {"POSCAR": "vasp", "CONTCAR": "vasp"}

# Options each reader takes (beyond path, format and supercell)
_READ_OPTIONS = {
    "shelx": {"names"},
    "rmcprofile": {"sort"},
    "lammps": {"names"},
    "xyz": {"lattice", "box", "padding", "b_iso", "occupancy", "frame"},
    "vasp": {"b_iso", "occupancy"},
    "ase": {"b_iso", "occupancy", "frame", "ase_format"},
}
# DISCUS import: the subcommand and the suffix the input copy needs
_IMPORT = {"shelx": "shelx", "rmcprofile": "rmcprofile", "lammps": "lammps",
           "cmaker": "cmaker"}


class FormatTable(list):
    """The list of :class:`FileFormat` returned by :func:`formats`, shown as
    a table."""

    _COLUMNS = ("name", "suffixes", "read", "write", "keeps")

    def _rows(self):
        for f in self:
            yield (f.name, " ".join(f.suffixes), f.read or "-", f.write or "-", f.keeps)

    def __str__(self) -> str:
        rows = [self._COLUMNS, *self._rows()]
        widths = [max(len(r[i]) for r in rows) for i in range(4)]
        return "\n".join("  ".join(c.ljust(w) for c, w in zip(r[:4], widths)) + "  " + r[4]
                         for r in rows)

    def _repr_html_(self) -> str:
        from html import escape
        head = "".join(f"<th style='text-align:left'>{c}</th>" for c in self._COLUMNS)
        body = "".join("<tr>" + "".join(f"<td style='text-align:left'>{escape(c)}</td>"
                                        for c in r) + "</tr>" for r in self._rows())
        return f"<table><tr>{head}</tr>{body}</table>"


def formats() -> FormatTable:
    """The file formats :func:`read` and :func:`write` handle.

    Returns
    -------
    FormatTable
        A list of :class:`FileFormat` (name, suffixes, how it is read and
        written, what a crystal keeps in it); it prints as a table, and
        shows as one in a notebook.

    Examples
    --------
    >>> import diffuse as dc
    >>> [f.name for f in dc.io.formats()][:4]
    ['cell', 'cif', 'stru', 'nexus']
    """
    return FormatTable(_FORMATS)


def _format_of(path: Path, format: str | None, what: str) -> str:
    if format is not None:
        name = format.lower()
        if name not in _BY_NAME:
            raise ValueError(f"unknown format {format!r}; one of {', '.join(_BY_NAME)}")
        return name
    name = _NAMED.get(path.name.upper()) or _BY_SUFFIX.get(path.suffix.lower())
    if name is None:
        raise ValueError(f"cannot tell the format of {path.name!r} from its name: use "
                         f"format= (one of {', '.join(_BY_NAME)}), or format='ase' "
                         f"for a format ASE {what}s")
    return name


# ---------------------------------------------------------------------- read
def read(path, format: str | None = None, *, supercell=None, **options):
    """Read a crystal structure file.

    Parameters
    ----------
    path : str or os.PathLike
        The file. Its suffix picks the format (see :func:`formats`).
    format : str, optional
        Instead of the suffix: ``"cell"``, ``"cif"``, ``"stru"``,
        ``"nexus"``, ``"shelx"``, ``"rmcprofile"``, ``"lammps"``,
        ``"cmaker"``, ``"vasp"``, ``"xyz"`` or ``"ase"`` (any format ASE
        reads; ``ase_format=`` names it if ASE cannot tell).
    supercell : int or tuple of 3 int, optional
        Number of unit cells along a, b and c, for formats that hold a unit
        cell (``cell``, ``cif``, ``shelx``; or a ``.stru`` file taken as one
        unit cell). Files holding a whole crystal are read as they are.
    **options
        Options of some formats:

        * ``shelx``: ``names="sfac"`` (default; atom names from SFAC) or
          ``"labels"`` (the atom labels of the file).
        * ``rmcprofile``: ``sort=True`` breaks the crystal into unit cells
          (DISCUS ``sort:discus``).
        * ``lammps``: ``names``, the atom name of each LAMMPS atom type, in
          order (default Q001, Q002 ...).
        * ``xyz``: ``lattice=(a, b, c, alpha, beta, gamma)`` for a plain xyz
          file, or ``box="auto"`` to put the atoms (a molecule, a
          nanoparticle) in an orthogonal P1 box with ``padding`` Å (default
          5) around them; ``b_iso``, ``occupancy`` as for
          :func:`diffuse.make_crystal`; ``frame`` (default the last) of a
          file with several.
        * ``vasp``, ``ase``: ``b_iso``, ``occupancy``; ``ase``: ``frame``,
          ``ase_format``.

    Returns
    -------
    Crystal
        The structure, now held by DISCUS.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist.
    ValueError
        If the format cannot be told, or an option does not fit it.
    MacroError
        If DISCUS cannot read the file.

    See Also
    --------
    write, formats, diffuse.crystal_from_cif

    Examples
    --------
    >>> import diffuse as dc
    >>> cr = dc.io.read("cuo.ins", supercell=4)  # doctest: +SKIP
    >>> np = dc.io.read("particle.xyz", box="auto", b_iso=0.5)  # doctest: +SKIP
    """
    from .crystal import _read_with_discus
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(path)
    fmt = _format_of(path, format, "read")
    if not _BY_NAME[fmt].read:
        raise ValueError(f"{fmt} files can be written, not read")
    unknown = set(options) - _READ_OPTIONS.get(fmt, set())
    if unknown:
        allowed = sorted(_READ_OPTIONS.get(fmt, ()))
        raise TypeError(f"{fmt} takes no option {', '.join(sorted(unknown))}"
                        + (f" (it takes {', '.join(allowed)})" if allowed else ""))
    supercell = _supercell(supercell)

    if fmt in ("cell", "cif", "stru", "nexus"):
        return _read_with_discus(path, supercell, kind="stru" if fmt in ("stru", "nexus") else "cell")
    if fmt in _IMPORT:
        return _import(path, fmt, supercell, options)
    if supercell is not None:
        raise ValueError(f"{fmt} files hold a whole crystal: supercell= does not apply")
    if fmt == "xyz":
        crystal = _read_xyz(path, **options)
    else:
        crystal = _read_ase(path, "vasp" if fmt == "vasp" else options.pop("ase_format", None),
                            **options)
    crystal.path = path            # for its label; it is loaded again from its arrays
    return crystal


def _supercell(supercell):
    if supercell is None:
        return None
    if isinstance(supercell, (int, np.integer)):
        supercell = (int(supercell),) * 3
    supercell = tuple(int(n) for n in supercell)
    if len(supercell) != 3 or min(supercell) < 1:
        raise ValueError(f"supercell must be three positive integers, not {supercell}")
    return supercell


def _import(path: Path, fmt: str, supercell, options: dict):
    """DISCUS's ``import``: convert to a .cell or .stru file, then read that."""
    from .crystal import _read_with_discus
    words = [f"import {_IMPORT[fmt]}"]
    suffix = path.suffix.lower()
    if fmt == "shelx":
        names = options.get("names", "sfac")
        if names not in ("sfac", "labels"):
            raise ValueError("names must be 'sfac' or 'labels'")
        words.append("names:chem" if names == "sfac" else "names:shelx")
        suffix = suffix if suffix in (".ins", ".res") else ".ins"
    elif fmt == "rmcprofile":
        if options.get("sort"):
            words.append("sort:discus")
        suffix = suffix if suffix in (".rmc6f", ".rmc7", ".cssr") else ".rmc6f"
    elif fmt == "lammps":
        names = options.get("names")
        if names is not None:
            names = [str(n).strip() for n in names]
            if not names or any(not n or len(n) > 4 or set(n) & set(',[]"\' ') for n in names):
                raise ValueError("names must be atom names of up to 4 characters")
            words.append(f"atom:[{','.join(names)}]")
        suffix = ".out"
    elif fmt == "cmaker":
        suffix = ".txt"
    s = session()
    folder = s.workdir / "import"
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir()
    shutil.copy(path, folder / ("structure" + suffix))
    words.insert(1, "structure" + suffix)
    s.run(f"discus\n  {', '.join(words)}\nexit\n", cwd=folder)
    made = [p for p in folder.iterdir() if p.suffix in (".cell", ".stru")]
    if len(made) != 1:
        raise DiffuseError(f"DISCUS's import {fmt} wrote no structure for {path.name}")
    kind = "cell" if made[0].suffix == ".cell" else "stru"
    crystal = _read_with_discus(made[0], supercell, kind=kind)
    crystal.path = path
    crystal._read_as = {"format": fmt, **options}
    return crystal


def _read_xyz(path: Path, *, lattice=None, box=None, padding: float = 5.0,
              b_iso=0.0, occupancy=1.0, frame: int = -1):
    """xyz: extended xyz (a Lattice= in the comment line) through ASE, plain
    xyz with a reader of our own (DISCUS names such as O2- are kept)."""
    lines = path.read_text().splitlines()
    if len(lines) < 2:
        raise DiffuseError(f"{path.name} is not an xyz file (fewer than two lines)")
    if "lattice=" in lines[1].lower():
        if lattice is not None or box is not None:
            raise ValueError(f"{path.name} gives its own lattice: leave out lattice= and box=")
        return _read_ase(path, "extxyz", b_iso=b_iso, occupancy=occupancy, frame=frame)

    frames, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        try:
            n = int(lines[i].split()[0])
        except ValueError:
            raise DiffuseError(f"{path.name}, line {i + 1}: expected the number of atoms") from None
        block = lines[i + 2:i + 2 + n]
        if len(block) < n:
            raise DiffuseError(f"{path.name}: {n} atoms announced in line {i + 1}, "
                               f"{len(block)} found")
        frames.append(block)
        i += 2 + n
    if not frames:
        raise DiffuseError(f"{path.name} holds no atoms")
    try:
        block = frames[frame]
    except IndexError:
        raise ValueError(f"{path.name} has {len(frames)} frame(s), not frame {frame}") from None
    names, xyz = [], []
    for k, line in enumerate(block):
        w = line.split()
        try:
            xyz.append([float(v) for v in w[1:4]])
        except (ValueError, IndexError):
            raise DiffuseError(f"{path.name}: atom {k + 1} is not 'name x y z': {line!r}") from None
        names.append(w[0].upper())
    xyz = np.array(xyz, dtype=float).reshape(-1, 3)

    from .crystal import make_crystal
    if (lattice is None) == (box is None):
        raise ValueError(f"{path.name} is a plain xyz file without a cell: give "
                         "lattice=(a, b, c, alpha, beta, gamma) or box='auto'")
    if box is not None:
        if box != "auto":
            raise ValueError("box must be 'auto'")
        lo, hi = xyz.min(axis=0), xyz.max(axis=0)
        size = np.maximum(hi - lo + 2 * float(padding), 1.0)
        lattice = (*size, 90.0, 90.0, 90.0)
        frac = (xyz - lo + float(padding)) / size
    else:
        lattice = tuple(float(v) for v in lattice)
        if len(lattice) != 6:
            raise ValueError("lattice must be (a, b, c, alpha, beta, gamma)")
        frac = xyz @ np.linalg.inv(_lattice_vectors(lattice))
    return make_crystal(lattice, names, frac, b_iso=b_iso, occupancy=occupancy)


def _lattice_vectors(lattice) -> np.ndarray:
    """Rows a, b, c in the orientation of Crystal.lattice_vectors()."""
    from .crystal import Crystal
    return Crystal(path=None, supercell=(1, 1, 1), natoms=0,
                   lattice=tuple(lattice)).lattice_vectors()


def _read_ase(path: Path, ase_format, *, b_iso=0.0, occupancy=1.0, frame: int = -1):
    """Through ASE; the DISCUS details our xyz writer adds are used if present."""
    try:
        import ase.io
    except ImportError as exc:      # pragma: no cover - ASE is a dependency
        raise ImportError("reading this format needs ASE (pip install ase)") from exc
    from .crystal import from_ase, make_crystal
    atoms = ase.io.read(str(path), index=frame, format=ase_format)
    if atoms.cell.rank != 3:
        raise DiffuseError(f"{path.name} holds no cell with three lattice vectors")
    arrays, info = atoms.arrays, atoms.info
    if "discus_cells" not in info:
        return from_ase(atoms, b_iso=b_iso, occupancy=occupancy)
    # written by dc.io.write: unit cells, B, occupancy, space group
    cells = np.array([int(v) for v in np.ravel(info["discus_cells"])])
    if "discus_lattice" in info:             # exact: the cell vectors carry rounding
        lattice = np.array([float(v) for v in np.ravel(info["discus_lattice"])])
    else:
        lattice = atoms.cell.cellpar()
        lattice[:3] /= cells
    names = [str(n) for n in arrays["discus_names"]] if "discus_names" in arrays else \
        [s.upper() for s in atoms.get_chemical_symbols()]
    frac = atoms.get_scaled_positions(wrap=False) * cells
    space_group = str(info.get("discus_space_group", "P1"))
    if len(atoms) % int(np.prod(cells)):        # vacancies left out: one cell, P1
        lattice[:3] *= cells
        frac /= cells
        cells, space_group = np.ones(3, dtype=int), "P1"
    u = arrays.get("discus_u_aniso")
    return make_crystal(tuple(lattice), names, frac, space_group=space_group,
                        b_iso=arrays.get("discus_b_iso", b_iso),
                        occupancy=arrays.get("discus_occupancy", occupancy),
                        u_aniso=None if u is None or not np.any(u) else u,
                        cells=tuple(int(c) for c in cells))


# --------------------------------------------------------------------- write
def write(crystal, path, format: str | None = None, **options) -> Path:
    """Write a crystal to a file.

    Parameters
    ----------
    crystal : Crystal
    path : str or os.PathLike
        The file. Its suffix picks the format (see :func:`formats`).
    format : str, optional
        Instead of the suffix: ``"stru"``, ``"nexus"`` (:meth:`Crystal.save`),
        ``"cif"``, ``"shelx"``, ``"rmcprofile"``, ``"vasp"``, ``"scatty"``
        (:meth:`Crystal.export`), ``"xyz"`` or ``"ase"`` (any format ASE
        writes; ``ase_format=`` names it if ASE cannot tell from the name).
    **options
        Passed to :meth:`Crystal.export` (for example ``space_group``,
        ``version``, ``site``, SHELX options); ``xyz`` and ``ase``:
        ``vacancies=True`` keeps vacancies (``"VOID"``, as after
        :meth:`Crystal.cut`) as dummy atoms ``X`` (default: left out);
        ``ase``: ``ase_format``.

    Returns
    -------
    pathlib.Path
        The file written.

    Notes
    -----
    The xyz file is extended xyz: the whole crystal as the cell, the atom
    names, B, occupancy and displacement tensors per atom, and the unit
    cell, the number of unit cells and the space group, so :func:`read`
    gives back the same crystal. Programs that read plain xyz take the
    first four columns. Without its vacancies (the default) a crystal
    reads back as one cell in P1 if the atoms no longer fill the unit
    cells evenly.

    Examples
    --------
    >>> dc.io.write(cr, "anatase.xyz")  # doctest: +SKIP
    >>> dc.io.write(cr, "anatase.rmc6f", version=7)  # doctest: +SKIP
    """
    from .crystal import _output_path
    path = _output_path(path)
    fmt = _format_of(path, format, "write")
    info = _BY_NAME[fmt]
    if not info.write:
        raise ValueError(f"{fmt} files can be read, not written")
    if fmt in ("stru", "nexus"):
        if options:
            raise TypeError(f"save takes no options ({', '.join(sorted(options))})")
        return crystal.save(path, format=fmt)
    if fmt in ("cif", "shelx", "rmcprofile", "vasp", "scatty"):
        return crystal.export(path, format=fmt, **options)
    vacancies = bool(options.pop("vacancies", False)) if fmt in ("xyz", "ase") else False
    if fmt == "xyz":
        if options:
            raise TypeError(f"xyz takes only vacancies, not {', '.join(sorted(options))}")
        return _write_ase(crystal, path, "extxyz", vacancies)
    ase_format = options.pop("ase_format", None)
    if options:
        raise TypeError(f"ase takes only ase_format and vacancies, not "
                        f"{', '.join(sorted(options))}")
    return _write_ase(crystal, path, ase_format, vacancies)


def _write_ase(crystal, path: Path, ase_format, vacancies: bool = False) -> Path:
    import ase.io
    from .crystal import _cells_now, _ensure_loaded
    atoms = crystal.to_ase(vacancies=vacancies)
    _ensure_loaded(crystal)
    names = crystal.atoms()[0]
    _tnames, b, occ = crystal.atom_types()
    types = session()._c.atoms()[1]
    keep = np.ones(len(names), bool) if vacancies else names != "VOID"
    if ase_format == "extxyz":
        b0 = np.concatenate([[0.0], np.asarray(b, dtype=float)])      # index 0: VOID
        occ0 = np.concatenate([[1.0], np.asarray(occ, dtype=float)])
        atoms.set_array("discus_b_iso", b0[types[keep]])
        atoms.set_array("discus_occupancy", occ0[types[keep]])
        atoms.info["discus_cells"] = np.array(crystal.supercell or _cells_now(), dtype=int)
        atoms.info["discus_lattice"] = np.array(crystal.lattice, dtype=float)
        atoms.info["discus_space_group"] = crystal.space_group.replace(" ", "")
    else:
        del atoms.arrays["discus_names"], atoms.arrays["discus_u_aniso"]
    path.unlink(missing_ok=True)
    ase.io.write(str(path), atoms, format=ase_format)
    return path
