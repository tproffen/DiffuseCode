"""Reading structures into DISCUS."""

from __future__ import annotations

import enum
import os
import shutil
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from ._session import DiffuseError, session

# Crystal.save: DISCUS's own formats, by file suffix
_SAVE_FORMATS = {".stru": "stru", ".h5": "nexus", ".hdf5": "nexus"}
# Crystal.export: other programs' formats (DISCUS "export"), by file suffix
_EXPORT_FORMATS = {".cif": "cif", ".ins": "shelx", ".rmc6f": "rmcprofile", ".rmc7": "rmcprofile",
                   ".vasp": "vasp", ".poscar": "vasp"}
_EXPORT_SUFFIX = {"cif": ".cif", "shelx": ".ins", "rmcprofile": ".rmc6f"}  # DISCUS adds these


def _output_path(path) -> Path:
    """An absolute output path whose name DISCUS's command line can take."""
    path = Path(path).expanduser().resolve()
    if any(ch in path.name for ch in ',"\'' ) or not path.name.strip():
        raise ValueError(f"DISCUS cannot write a file named {path.name!r} "
                         "(no commas or quotes in the name)")
    if not path.parent.is_dir():
        raise FileNotFoundError(f"folder {path.parent} does not exist")
    return path


class Property(enum.IntFlag):
    """DISCUS's per-atom properties, one bit each (``cr_prop``).

    :meth:`Crystal.properties` returns them as integers per atom; test a
    property with ``flags & dc.Property.OUTSIDE``. Methods that take
    properties also accept their names as strings (``"outside"``).

    DISCUS sets NORMAL for every real atom and clears it, for example, for
    atoms that DISCUS's ``boundary`` (a cut) puts outside; MOLECULE
    marks atoms in a molecule. Both follow from what DISCUS does and cannot
    be set from Python. The others can (:meth:`Crystal.set_property`).
    """

    NORMAL = 1          #: a real atom of the crystal
    MOLECULE = 2        #: in a molecule
    DOMAIN = 4          #: in a domain
    OUTSIDE = 8         #: outside a boundary (a cut)
    EXTERNAL = 16       #: at an external surface
    INTERNAL = 32       #: at an internal surface
    LIGAND = 64         #: part of a ligand
    TEMP = 128          #: a temporary mark, free for the user


_SETTABLE = (Property.DOMAIN | Property.OUTSIDE | Property.EXTERNAL | Property.INTERNAL
             | Property.LIGAND | Property.TEMP)
_ALL_PROPERTIES = 0xFF   # the bits DISCUS's selections look at (MAXPROP = 8)


def _property_bits(props) -> int:
    """One or several properties (Property, name or int, or a sequence of
    them) as one integer of bits."""
    if props is None:
        return 0
    if isinstance(props, (str, Property, int, np.integer)):
        props = [props]
    bits = 0
    for p in props:
        if isinstance(p, str):
            try:
                p = Property[p.strip().upper()]
            except KeyError:
                names = ", ".join(m.name.lower() for m in Property)
                raise ValueError(f"unknown property {p!r}; known: {names}") from None
        p = int(p)
        if p < 0 or p & ~_ALL_PROPERTIES:
            raise ValueError(f"not a property: {p}")
        bits |= p
    return bits


@dataclass(eq=False)
class Crystal:
    """A structure loaded into DISCUS. Create it with :func:`read_structure`
    (from a file), :func:`make_crystal` (from arrays) or :func:`from_ase`.

    DISCUS holds one structure at a time. A ``Crystal`` remembers how it was
    made, so a calculation on an older ``Crystal`` loads it again first.

    Attributes
    ----------
    path : pathlib.Path or None
        The structure file it was read from (None if made from arrays).
    supercell : tuple of int or None
        Number of unit cells along a, b and c, or None for a ``.stru`` file
        read as it is.
    natoms : int
        Number of atoms in the whole crystal.
    lattice : tuple of float
        ``(a, b, c, alpha, beta, gamma)`` in Å and degrees.
    space_group : str
        Space group symbol as DISCUS uses it, for example ``"F m -3 m"``.
    """

    path: Path | None
    supercell: tuple[int, int, int] | None
    natoms: int
    lattice: tuple[float, float, float, float, float, float]  # a, b, c, alpha, beta, gamma
    space_group: str = "P1"
    _atoms: tuple[np.ndarray, np.ndarray] | None = field(default=None, repr=False)
    _types: tuple[np.ndarray, np.ndarray, np.ndarray] | None = field(default=None, repr=False)
    _arrays: dict | None = field(default=None, repr=False)   # how make_crystal made it
    _properties: np.ndarray | None = field(default=None, repr=False)  # set from Python
    _stored: object | None = field(default=None, repr=False)  # editing._Stored: kept in DISCUS
    _read_as: dict | None = field(default=None, repr=False)  # dc.io.read format and options

    @property
    def label(self) -> str:
        """The file name, ``"sites"`` for a crystal made by
        :func:`crystal_from_sites`, or ``"arrays"``."""
        if self.path is not None:
            return self.path.name
        return "sites" if (self._arrays or {}).get("kind") == "sites" else "arrays"

    def __repr__(self) -> str:
        cell = ", ".join(f"{v:g}" for v in self.lattice)
        sc = f", supercell={self.supercell}" if self.supercell else ""
        kept = ", in DISCUS memory" if self._stored is not None else ""
        return (f"Crystal('{self.label}'{sc}, natoms={self.natoms}, lattice=({cell}), "
                f"space_group='{self.space_group}'{kept})")

    @property
    def a(self) -> float:
        """Lattice parameter a in Å."""
        return self.lattice[0]

    @property
    def volume(self) -> float:
        """Volume of one unit cell in Å^3."""
        a, b, c, al, be, ga = self.lattice
        ca, cb, cg = np.cos(np.radians([al, be, ga]))
        return float(a * b * c * np.sqrt(1 - ca**2 - cb**2 - cg**2 + 2 * ca * cb * cg))

    def atoms(self) -> tuple[np.ndarray, np.ndarray]:
        """Atom names and fractional coordinates.

        Returns
        -------
        names : numpy.ndarray of str, shape (natoms,)
            Atom names as DISCUS uses them, for example ``"TI4+"``.
        xyz : numpy.ndarray of float, shape (natoms, 3)
            Fractional coordinates in units of the unit cell.

        Notes
        -----
        Read straight from DISCUS's arrays (no file). The result is cached
        on the ``Crystal``.
        """
        if self._atoms is None:
            self._read_arrays()
        return self._atoms

    def atom_types(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The atom types: names, isotropic displacement parameters and occupancies.

        Returns
        -------
        names : numpy.ndarray of str, shape (ntypes,)
            Atom type names, for example ``"TI4+"``, in DISCUS's order (the
            names :meth:`atoms` uses).
        b_iso : numpy.ndarray of float, shape (ntypes,)
            Isotropic displacement parameter B in Å^2 (B = 8 pi^2 <u^2>).
        occupancy : numpy.ndarray of float, shape (ntypes,)
            Occupancy of each type.

        Notes
        -----
        Vacancies (DISCUS's type 0, ``"VOID"``) are left out.
        """
        if self._types is None:
            self._read_arrays()
        return self._types

    def adps(self) -> np.ndarray:
        """Anisotropic displacement parameters of every atom.

        Returns
        -------
        numpy.ndarray of float, shape (natoms, 6)
            U11, U22, U33, U23, U13, U12 in Å² (the CIF convention), as
            DISCUS uses them: symmetry-equivalent atoms carry the rotated
            tensor; an isotropic atom has the tensor of its B
            (U = B / 8 pi^2).
        """
        _ensure_loaded(self)
        uij, _prin, index = session()._c.adps()
        if len(uij) == 0:
            return np.zeros((self.natoms, 6))
        return uij[index - 1]

    def molecules(self) -> tuple[np.ndarray, list[np.ndarray]]:
        """The molecules DISCUS holds.

        Returns
        -------
        types : numpy.ndarray of int, shape (nmolecules,)
            Molecule type of each molecule (1, 2, ...).
        atoms : list of numpy.ndarray of int
            For each molecule, its atoms as 0-based indices into
            :meth:`atoms`.
        """
        _ensure_loaded(self)
        mtype, _mchar, mlen, flat = session()._c.molecules()
        bounds = np.concatenate([[0], np.cumsum(mlen)])
        return mtype, [flat[bounds[i]:bounds[i + 1]] - 1 for i in range(len(mlen))]

    def asymmetric_unit(self) -> list:
        """The sites of the asymmetric unit, as DISCUS sees them.

        One :class:`Site` for each orbit of the first unit cell: the atom
        that the space group did not move (DISCUS's symmetry operation 1),
        with the name, B, occupancy and tensor of its atom type.

        Returns
        -------
        list of Site
            Coordinates in the first unit cell (0 <= x < 1). For a crystal
            from :func:`crystal_from_sites` the labels given there are kept
            and the sites come in the same order.

        Notes
        -----
        For a crystal read from a ``.cell`` or ``.cif`` file, or built by
        :func:`crystal_from_sites`, these are the sites DISCUS expanded.
        A crystal from :func:`make_crystal` records no symmetry (every atom
        is its own site), so it returns every atom of the first
        ``atoms per cell`` atoms. A site that became a vacancy in the first
        unit cell (``occupancy="apply"``) is taken from the next cell that
        has an atom there.

        Examples
        --------
        >>> import diffuse as dc
        >>> cr = dc.read_structure("anatase.cif")  # doctest: +SKIP
        >>> [s.name for s in cr.asymmetric_unit()]  # doctest: +SKIP
        ['TI', 'O']
        """
        from .sites import Site
        _ensure_loaded(self)
        core = session()._c
        pos, types, _prop, _mole = core.atoms()
        isym = core.atom_symmetry()
        names, b_iso, occ = core.atom_types()
        anis = core.type_anis()
        per_cell = core.cell()[3] or len(pos)
        labels = None
        if (self._arrays or {}).get("kind") == "sites":
            labels = self._arrays["labels"]
        out = []
        for i in np.flatnonzero(isym[:per_cell] == 1):
            same = np.arange(i, len(pos), per_cell)       # this atom in every cell
            filled = same[types[same] > 0]
            j = int(filled[0]) if len(filled) else int(i)
            t = int(types[j])
            xyz = np.mod(pos[j], 1.0)
            xyz = np.round(xyz, 12) % 1.0            # undo the shift of the supercell
            u = tuple(float(v) for v in anis[t]) if np.any(anis[t][1:]) else None
            label = labels[len(out)] if labels is not None and len(out) < len(labels) else None
            out.append(Site(str(names[t]) if t else "VOID", *xyz,
                            b=None if u is not None else float(b_iso[t]), u=u,
                            occupancy=float(occ[t]), label=label))
        return out

    def find_symmetry(self, *, symprec: float = 1e-3, angle_tolerance: float = -1.0):
        """Find the space group and asymmetric unit of this crystal (spglib).

        For a crystal known atom by atom, for example from ASE, a relaxation
        or :func:`make_crystal` in P1. spglib looks at the whole periodic
        crystal (every unit cell) and returns its standard description:
        the conventional cell, the space group in its standard setting and
        one site per orbit.

        Parameters
        ----------
        symprec : float, optional
            Distance tolerance in Å for two atoms to count as equivalent.
            Default 1e-3.
        angle_tolerance : float, optional
            Angle tolerance in degrees; -1 (default) lets spglib choose.

        Returns
        -------
        Structure
            Lattice, space group (Hermann-Mauguin symbol as DISCUS knows it,
            with the origin choice spglib uses), and per site the name, B or
            the anisotropic tensor (turned into the new cell), and
            occupancy of its atom type. ``structure.build(...)`` gives the
            crystal back from DISCUS.

        Raises
        ------
        ImportError
            If spglib is not installed (``pip install spglib``, or
            ``pip install .[symmetry]``).
        DiffuseError
            If the crystal is not made of whole unit cells (a nanoparticle,
            a crystal with atoms removed), or spglib finds no symmetry.

        Notes
        -----
        Atoms are told apart by name, B and occupancy, not by their tensors,
        which differ between equivalent atoms (DISCUS may hold one atom type
        per tensor). Vacancies
        are left out. The standard cell may be another cell than DISCUS's
        (a conventional cell instead of a primitive one, axes in another
        order) and its origin may differ.

        Examples
        --------
        >>> import diffuse as dc
        >>> from ase.build import bulk
        >>> cr = dc.from_ase(bulk("Si", "diamond", a=5.431, cubic=True) * 2)  # doctest: +SKIP
        >>> cr.find_symmetry()  # doctest: +SKIP
        Structure(lattice=(5.431, 5.431, 5.431, 90, 90, 90), space_group='Fd-3m', sites=[SI])
        """
        from .sites import find_symmetry
        return find_symmetry(self, symprec=symprec, angle_tolerance=angle_tolerance)

    def composition(self, *, fractions: bool = False,
                    include_vacancies: bool = False) -> dict:
        """Atoms per name in the whole crystal.

        Parameters
        ----------
        fractions : bool, optional
            Return fractions of all atoms (summing to 1) instead of counts.
        include_vacancies : bool, optional
            Count vacancies (DISCUS's type 0) under ``"VOID"``. Default:
            left out.

        Returns
        -------
        dict
            ``{name: count}`` (or fraction), in DISCUS's order of atom types.
            Types with the same name (several sites of one element) are
            added together.

        Examples
        --------
        >>> import diffuse as dc
        >>> cr = dc.read_structure("anatase.cif", supercell=(2, 2, 2))  # doctest: +SKIP
        >>> cr.composition()  # doctest: +SKIP
        {'TI': 32, 'O': 64}
        """
        _ensure_loaded(self)
        core = session()._c
        _pos, types, _prop, _mole = core.atoms()
        names = core.atom_types()[0]
        counts = np.bincount(types, minlength=len(names))
        result: dict = {}
        for t in range(0 if include_vacancies else 1, len(names)):
            if counts[t]:
                key = "VOID" if t == 0 else str(names[t])
                result[key] = result.get(key, 0) + int(counts[t])
        if fractions:
            total = sum(result.values())
            return {k: v / total for k, v in result.items()} if total else result
        return result

    def properties(self) -> np.ndarray:
        """The property flags of every atom.

        Returns
        -------
        numpy.ndarray of int, shape (natoms,)
            Per atom the sum of its :class:`Property` bits, as DISCUS holds
            them: 1 (NORMAL) for an ordinary atom, 3 for one in a molecule,
            8 + 16 for an atom outside a cut but near its surface, ...

        Examples
        --------
        >>> import diffuse as dc
        >>> cr = dc.read_structure("nickel.cell", supercell=(2, 2, 2))  # doctest: +SKIP
        >>> flags = cr.properties()  # doctest: +SKIP
        >>> bool(((flags & dc.Property.NORMAL) != 0).all())  # doctest: +SKIP
        True
        """
        _ensure_loaded(self)
        return session()._c.atoms()[2].astype(int)

    def select(self, names=None, *, present=(), absent=()) -> np.ndarray:
        """Which atoms have the given names and properties.

        Parameters
        ----------
        names : str or sequence of str, optional
            Atom names (``"O"``, ``["TI4+", "O2-"]``); default: all.
        present : property or sequence of properties, optional
            Properties the atoms must have (:class:`Property` or names
            such as ``"external"``).
        absent : property or sequence of properties, optional
            Properties the atoms must not have. Properties in neither list
            are ignored: DISCUS's ``property present / absent / ignore``.

        Returns
        -------
        numpy.ndarray of bool, shape (natoms,)
            A mask over the atoms, usable wherever a method takes
            ``atoms=``.

        Examples
        --------
        >>> surface = cr.select(present="external", absent="outside")  # doctest: +SKIP
        >>> oxygen_inside = cr.select("O2-", absent=dc.Property.OUTSIDE)  # doctest: +SKIP
        """
        need, avoid = _property_bits(present), _property_bits(absent)
        if need & avoid:
            raise ValueError(f"{Property(need & avoid)!r} is both present and absent")
        mask = _atom_mask(self, names) if names is not None else np.ones(self.natoms, bool)
        flags = self.properties()
        return mask & ((flags & (need | avoid)) == need)

    def set_property(self, prop, atoms=None, value: bool = True, *,
                     inplace: bool = False) -> "Crystal":
        """Set or clear a property of some atoms.

        As DISCUS's ``property`` menu (``set`` / ``clear``). An atom that
        becomes EXTERNAL gets its local surface normal the way DISCUS
        works it out, which later steps such as decorating use.

        Parameters
        ----------
        prop : Property, str or sequence of them
            DOMAIN, OUTSIDE, EXTERNAL, INTERNAL, LIGAND or TEMP. NORMAL
            and MOLECULE follow from what DISCUS does and cannot be set.
        atoms : optional
            Which atoms: atom names (str or list of str), a boolean mask
            of length natoms (for example from :meth:`select`), or atom
            indices (0-based). Default: all atoms.
        value : bool, optional
            True sets the property, False clears it. Default True.
        inplace : bool, optional
            Change this crystal instead of returning a new one. Default
            False: this crystal stays as it was.

        Returns
        -------
        Crystal
            The crystal with the new properties (``self`` if ``inplace``).

        Notes
        -----
        The properties belong to the returned ``Crystal``: they come back
        when DISCUS loads it again (from its file or arrays) after working
        on another crystal, and :meth:`save` writes them to ``.stru``.

        Examples
        --------
        >>> marked = cr.set_property("temp", atoms=cr.select("O2-"))  # doctest: +SKIP
        >>> int((marked.properties() & dc.Property.TEMP != 0).sum())  # doctest: +SKIP
        """
        bits = _property_bits(prop)
        if bits & ~int(_SETTABLE):
            raise ValueError(f"{Property(bits & ~int(_SETTABLE))!r} cannot be set: NORMAL and "
                             "MOLECULE follow from what DISCUS does")
        if bits == 0:
            raise ValueError("no property given")
        mask = _atom_mask(self, atoms) if atoms is not None else np.ones(self.natoms, bool)
        flags = self.properties()
        new = flags.copy()
        if value:
            new[mask] |= bits
        else:
            new[mask] &= ~bits
        target = self if inplace else replace(self)
        _apply_properties(new)
        target._properties = new
        session().current_crystal = target
        return target

    def _read_arrays(self) -> None:
        """Fill the caches from DISCUS's crystal arrays (C interface)."""
        _ensure_loaded(self)
        core = session()._c
        pos, types, _prop, _mole = core.atoms()
        names, b_iso, occupancy = core.atom_types()
        if len(pos) != self.natoms:
            raise DiffuseError(f"DISCUS holds {len(pos)} atoms, expected {self.natoms}")
        self._atoms = (names[types], pos)
        self._types = (names[1:], b_iso[1:], occupancy[1:])

    def to_ase(self, vacancies: bool = False):
        """The crystal as an ASE ``Atoms`` object.

        The ASE cell is the whole crystal (the supercell), with periodic
        boundaries; positions are Cartesian, in the orientation of
        :meth:`lattice_vectors`. Element symbols come from the DISCUS atom
        names (``"TI4+"`` becomes ``"Ti"``); the names themselves are kept
        in ``atoms.arrays["discus_names"]``, the displacement tensors of
        :meth:`adps` in ``atoms.arrays["discus_u_aniso"]``.

        Parameters
        ----------
        vacancies : bool, optional
            Keep vacancies (DISCUS's ``"VOID"``, for example after
            :meth:`cut` or :meth:`remove`) as ASE's dummy atom ``"X"``.
            Default False: they are left out.

        Returns
        -------
        ase.Atoms

        See Also
        --------
        from_ase : the way back
        """
        import ase
        names, _xyz = self.atoms()
        cells = np.array(self.supercell or _cells_now(), dtype=float)
        keep = np.ones(len(names), bool) if vacancies else names != "VOID"
        atoms = ase.Atoms(symbols=["X" if n == "VOID" else _element(n) for n in names[keep]],
                          positions=self.cartesian()[keep],
                          cell=self.lattice_vectors() * cells[:, None], pbc=True)
        atoms.set_array("discus_names", np.array(names[keep], dtype="U4"))
        atoms.set_array("discus_u_aniso", self.adps()[keep])
        return atoms

    def positions(self) -> np.ndarray:
        """Fractional coordinates, shape (natoms, 3). See :meth:`atoms`."""
        return self.atoms()[1]

    def lattice_vectors(self) -> np.ndarray:
        """The unit-cell vectors a, b, c as rows, in Å, shape (3, 3).

        Standard orientation: a along x, b in the xy plane, c completing a
        right-handed set.
        """
        a, b, c, al, be, ga = self.lattice
        ca, cb, cg = np.cos(np.radians([al, be, ga]))
        sg = np.sin(np.radians(ga))
        cx = c * cb
        cy = c * (ca - cb * cg) / sg
        cz = np.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
        return np.array([[a, 0.0, 0.0], [b * cg, b * sg, 0.0], [cx, cy, cz]])

    def cartesian(self) -> np.ndarray:
        """Atom positions in Å, shape (natoms, 3), in the orientation of
        :meth:`lattice_vectors`."""
        return self.positions() @ self.lattice_vectors()

    def save(self, path, *, format: str | None = None) -> Path:
        """Save the crystal in DISCUS's own format.

        Everything DISCUS holds about the crystal is written: cell, space
        group, atom types with B, occupancy and anisotropic ADPs, every atom
        with its property flags, molecules, and the number of unit cells.
        :func:`read_structure` reads the file back.

        Parameters
        ----------
        path : str or os.PathLike
            Output file. ``.stru`` (text, the default) or ``.h5`` /
            ``.hdf5`` (DISCUS's NeXus-like binary format, compact for large
            crystals, also read by RMCProfile, Yell and Scatty).
        format : {"stru", "nexus"}, optional
            Instead of the suffix.

        Returns
        -------
        pathlib.Path
            The file written.

        Notes
        -----
        A known DISCUS limitation: atom types that differ only in their
        symmetry-rotated displacement tensors are told apart when saved but
        not when read back (all atoms of a name then get the first type's
        tensor). Crystals with isotropic or unrotated tensors read back
        exactly.

        Examples
        --------
        >>> cr = dc.read_structure("anatase.cif", supercell=(4, 4, 2))  # doctest: +SKIP
        >>> cr.save("anatase_442.stru")  # doctest: +SKIP
        >>> dc.read_structure("anatase_442.stru").natoms  # doctest: +SKIP
        384
        """
        path = _output_path(path)
        fmt = format or _SAVE_FORMATS.get(path.suffix.lower(), "stru")
        if fmt not in ("stru", "nexus"):
            raise ValueError(f"save writes 'stru' or 'nexus' (use export() for {fmt!r})")
        _ensure_loaded(self)
        path.unlink(missing_ok=True)
        lines = ["discus", "  save", "    reset", f"    outfile {path.name}"]
        if fmt == "nexus":
            lines.append("    format nexus")
        lines += ["    write all", "    run", "  exit", "exit"]
        session().run("\n".join(lines), cwd=path.parent)
        if not path.is_file():
            raise DiffuseError(f"DISCUS did not write {path}")
        return path

    def export(self, path, *, format: str | None = None, space_group: str = "P1",
               version: int | None = None, site: str = "average", **shelx) -> Path:
        """Write the crystal for another program (DISCUS ``export``).

        All formats hold every atom of the crystal; the whole crystal is one
        cell (a supercell of 4 x 4 x 2 unit cells is written as one cell of
        that size), except Scatty, which keeps the unit cell and the number
        of cells.

        Parameters
        ----------
        path : str or os.PathLike
            Output file; the suffix picks the format: ``.cif``, ``.ins``
            (SHELX), ``.rmc6f`` (RMCProfile), ``.vasp`` / ``.poscar`` or a
            file named ``POSCAR`` (VASP).
        format : {"cif", "shelx", "rmcprofile", "vasp", "scatty"}, optional
            Instead of the suffix; Scatty needs it (its files end in
            ``_atoms_01.txt``).
        space_group : str, optional
            CIF only: ``"P1"`` (default, every atom listed) or
            ``"original"``, the crystal's space group, meant for a crystal
            of one unit cell. Known DISCUS bug: with ``"original"`` the
            file lists every atom of the unit cell together with the
            symmetry operations, so readers generate too many atoms; use
            ``"P1"`` until this is fixed.
        version : {6, 7}, optional
            RMCProfile file version; default 7 for a file ending in
            ``.rmc7``, otherwise 6 (DISCUS writes version 7 files as
            ``.rmc7``).
        site : {"average", "indiv"}, optional
            Scatty only: sites of the average unit cell, or one per atom.
        **shelx
            SHELX only: ``cycles`` (least-squares cycles), ``force``
            (bool, allow atoms outside the unit cell), ``origin`` ("no",
            "yes" or "shift": move a centre of symmetry to 0,0,0, which
            changes the crystal), ``wavelength`` (a symbol such as
            ``"MOA1"`` or a value in Å).

        Returns
        -------
        pathlib.Path
            The file written.

        Notes
        -----
        CIF files hold isotropic displacement parameters (U_iso). The SHELX
        export has a known DISCUS bug (atoms of the whole unit cell together
        with the space-group symmetry); check the file before using it.

        Examples
        --------
        >>> cr = dc.read_structure("anatase.cif", supercell=(4, 4, 2))  # doctest: +SKIP
        >>> cr.export("anatase.rmc6f")  # doctest: +SKIP
        """
        path = _output_path(path)
        fmt = format or ("vasp" if path.name.upper() == "POSCAR" else
                         _EXPORT_FORMATS.get(path.suffix.lower()))
        if fmt not in ("cif", "shelx", "rmcprofile", "vasp", "scatty"):
            raise ValueError(f"cannot tell the export format of {path.name!r}: use format= "
                             "'cif', 'shelx', 'rmcprofile', 'vasp' or 'scatty'")
        if fmt == "rmcprofile" and version is None:
            version = 7 if path.suffix.lower() == ".rmc7" else 6
        if version is not None and fmt != "rmcprofile":
            raise TypeError("version is an option of the RMCProfile export")
        need = ".rmc7" if fmt == "rmcprofile" and version == 7 else _EXPORT_SUFFIX.get(fmt)
        if need and path.suffix.lower() != need:
            raise ValueError(f"DISCUS writes {fmt} files"
                             + (f" of version {version}" if fmt == "rmcprofile" else "")
                             + f" with the suffix {need}")
        options = []
        if fmt == "cif":
            sg = space_group.replace(" ", "")
            options.append(f"spcgr:{'original' if sg.lower() == 'original' else sg}")
        elif fmt == "rmcprofile":
            if int(version) not in (6, 7):
                raise ValueError("RMCProfile version must be 6 or 7")
            options.append(f"version:{int(version)}")
        elif fmt == "scatty":
            if site not in ("average", "indiv"):
                raise ValueError("site must be 'average' or 'indiv'")
            options.append(f"site:{site}")
        elif fmt == "shelx":
            unknown = set(shelx) - {"cycles", "force", "origin", "wavelength"}
            if unknown:
                raise TypeError(f"unknown SHELX options {sorted(unknown)}")
            if "cycles" in shelx:
                options.append(f"cycle:{int(shelx['cycles'])}")
            if "force" in shelx:
                options.append(f"force:{'yes' if shelx['force'] else 'no'}")
            if "origin" in shelx:
                options.append(f"origin:{shelx['origin']}")
            if "wavelength" in shelx:
                options.append(f"lambda:{shelx['wavelength']}")
        if shelx and fmt != "shelx":
            raise TypeError(f"{sorted(shelx)} are SHELX options, not {fmt}")
        _ensure_loaded(self)
        path.unlink(missing_ok=True)
        command = ", ".join([f"export {fmt}", path.name] + options)
        session().run(f"discus\n  {command}\nexit", cwd=path.parent)
        if not path.is_file():
            raise DiffuseError(f"DISCUS did not write {path}")
        if fmt == "shelx" and shelx.get("origin") in ("yes", "shift"):
            session().current_crystal = None   # DISCUS moved the origin: reload before use
        return path

    def view(self, style: str = "ball", *, scale: float = 1.0, cell: str | None = "crystal",
             show=None, colors: dict | None = None, width: int = 640, height: int = 480,
             background: str = "white"):
        """Show the structure in 3D in a Jupyter notebook (py3Dmol).

        Rotate with the left mouse button, zoom with the wheel, move with the
        right button (or Ctrl + left). Uses ``py3Dmol`` (3Dmol.js), which
        is installed with the package.

        Parameters
        ----------
        style : {"ball", "spacefill", "stick", "ballstick"}
            Small spheres (default), touching spheres, or bonds; bonds are
            drawn between atoms closer than the sum of their covalent radii.
        scale : float
            Size factor for the spheres and sticks, e.g. 3 for a sparse
            model structure whose atoms are far apart.
        cell : {"crystal", "unit"} or None
            Draw the edges of the whole crystal (all unit cells), of one
            unit cell, or nothing.
        show : str or sequence of str, optional
            Only these atom types (DISCUS names such as ``"CU"``), for
            example to see how one kind of atom is ordered.
        colors : dict, optional
            Colours for atom types, e.g. ``{"CU": "orange", "AU": "gold"}``.
            Other atoms are coloured by element (Jmol colours).
        width, height : int
            Size in pixels.
        background : str
            Background colour.

        Returns
        -------
        StructureView
            Displayed when it is the last expression in a notebook cell
            (or call ``.show()``). ``.write_html("file.html")`` saves a page
            that shows the structure in any browser. The py3Dmol view is
            ``.viewer``; other py3Dmol methods (``addLabel``, ``setView`` ...)
            can be called on the StructureView directly, then ``.show()``.

        Notes
        -----
        Fine for tens of thousands of atoms with ``"ball"``; bonds
        (``"stick"``, ``"ballstick"``) get slow for large crystals.
        """
        try:
            import py3Dmol
        except ImportError:
            raise ImportError("Crystal.view() needs py3Dmol, which is installed with "
                              "the diffuse package: pip install py3Dmol") from None
        if style not in _VIEW_STYLES:
            raise ValueError(f"style must be one of {sorted(_VIEW_STYLES)}, not {style!r}")
        if not scale > 0:
            raise ValueError("scale must be positive")
        look = {kind: {k: v * scale for k, v in spec.items()}
                for kind, spec in _VIEW_STYLES[style].items()}
        if cell not in ("crystal", "unit", None):
            raise ValueError(f"cell must be 'crystal', 'unit' or None, not {cell!r}")
        names, frac = self.atoms()
        keep = np.ones(len(names), bool)
        if show is not None:
            wanted = {show.upper()} if isinstance(show, str) else {s.upper() for s in show}
            unknown = wanted - set(names)
            if unknown:
                raise ValueError(f"no atoms of type {sorted(unknown)}; the crystal has {sorted(set(names))}")
            keep = np.isin(names, list(wanted))
        names = names[keep]
        xyz = frac[keep] @ self.lattice_vectors()

        model = [str(len(names)), self.label]
        model += [f"{_element(n)} {x:.5f} {y:.5f} {z:.5f}" for n, (x, y, z) in zip(names, xyz)]
        v = py3Dmol.view(width=width, height=height)
        v.addModel("\n".join(model) + "\n", "xyz")
        v.setStyle({}, look)
        for name, color in (colors or {}).items():
            index = np.nonzero(names == name.upper())[0]
            if len(index):
                spec = {k: dict(s, color=color) for k, s in look.items()}
                v.setStyle({"index": index.tolist()}, spec)
        if cell is not None:
            if cell == "unit":
                lo, n = np.zeros(3), np.ones(3)
            else:          # all unit cells: from floor(min) to floor(max) + 1
                lo = np.floor(frac.min(axis=0) + 1e-6)
                n = np.floor(frac.max(axis=0) + 1e-6) + 1 - lo
            for start, end in _box_edges(lo, n):
                p, q = start @ self.lattice_vectors(), end @ self.lattice_vectors()
                v.addLine({"start": dict(zip("xyz", map(float, p))),
                           "end": dict(zip("xyz", map(float, q))),
                           "color": "black", "dashed": False})
        v.setBackgroundColor(background)
        v.zoomTo()
        return StructureView(v)


class StructureView:
    """A 3D view of a crystal, from :meth:`Crystal.view`.

    Wraps a ``py3Dmol.view`` (in ``viewer``) so that a notebook shows the
    view and nothing else; any other py3Dmol method is passed on to it.
    """

    def __init__(self, viewer):
        self.viewer = viewer

    def show(self):
        """Display the view (in a notebook)."""
        self.viewer.show()

    def write_html(self, path=None, fullpage: bool = True):
        """Save the view as a web page (or return the HTML if ``path`` is
        None). The page loads 3Dmol.js from the internet when opened."""
        return self.viewer.write_html(path, fullpage=fullpage)

    def _ipython_display_(self):
        self.viewer.show()

    def __getattr__(self, name):
        return getattr(self.viewer, name)


_VIEW_STYLES = {
    "ball": {"sphere": {"scale": 0.3}},
    "spacefill": {"sphere": {"scale": 1.0}},
    "stick": {"stick": {"radius": 0.15}},
    "ballstick": {"sphere": {"scale": 0.25}, "stick": {"radius": 0.12}},
}


def _element(name: str) -> str:
    """Element symbol from a DISCUS atom name: 'TI4+' -> 'Ti', 'O2-' -> 'O'."""
    letters = ""
    for ch in name:
        if not ch.isalpha():
            break
        letters += ch
    letters = letters[:2] or "X"
    return letters[0].upper() + letters[1:].lower()


def _box_edges(lo, n):
    """The 12 edges of the box lo .. lo + n, in fractional coordinates."""
    corners = [lo + n * np.array(c) for c in np.ndindex(2, 2, 2)]
    return [(corners[i], corners[j]) for i in range(8) for j in range(i + 1, 8)
            if np.count_nonzero(np.array(np.unravel_index(i, (2, 2, 2)))
                                != np.array(np.unravel_index(j, (2, 2, 2)))) == 1]


def read_structure(path: str | os.PathLike,
                   supercell: tuple[int, int, int] | int | None = None) -> Crystal:
    """Read a structure file into DISCUS.

    The same as :func:`diffuse.io.read` without its format options: the
    suffix picks the format (see :func:`diffuse.io.formats`).

    Parameters
    ----------
    path : str or os.PathLike
        A ``.cif`` or ``.cell`` file (an asymmetric unit: DISCUS applies the
        space group), a ``.stru`` or ``.h5`` file (a whole crystal), or any
        other file :func:`diffuse.io.read` knows by its suffix (SHELX
        ``.ins``/``.res``, RMCProfile ``.rmc6f``, VASP, xyz with a lattice).
    supercell : int or tuple of 3 int, optional
        Number of unit cells along a, b and c; an int means the same along
        all three. Default: 1 x 1 x 1 for ``.cif``/``.cell``, and a ``.stru``
        file is read as it is.

    Returns
    -------
    Crystal
        The structure, now held by DISCUS.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist.
    DiffuseError
        If the file type is not supported.
    MacroError
        If DISCUS cannot read the file.

    Examples
    --------
    >>> import diffuse as dc
    >>> cr = dc.read_structure("anatase.cif", supercell=(10, 10, 4))  # doctest: +SKIP
    >>> cr.natoms  # doctest: +SKIP
    4800
    """
    from . import io as _io
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(path)
    try:
        return _io.read(path, supercell=supercell)
    except ValueError as exc:
        if "cannot tell the format" in str(exc):
            raise DiffuseError(f"unsupported structure file '{path.name}' (see "
                               "dc.io.formats(); dc.io.read takes format=)") from None
        raise


def _read_with_discus(path: Path, supercell, kind: str) -> Crystal:
    """DISCUS ``read cell`` or ``read stru`` on a copy of ``path``.

    ``kind="stru"`` with ``supercell=None`` reads the file as it is;
    otherwise ``read cell`` takes the file as a unit cell and builds the
    supercell (1 x 1 x 1 by default).
    """
    suffix = path.suffix.lower()
    if kind == "stru" and supercell is None:
        command = "stru structure" + suffix
    else:
        nx, ny, nz = supercell or (1, 1, 1)
        command = f"cell structure{suffix}, {nx}, {ny}, {nz}"

    # DISCUS may write files next to the input (a CIF is converted to .stru
    # first), so read a copy in the session's scratch folder.
    s = session()
    inputs = s.workdir / "input"
    shutil.rmtree(inputs, ignore_errors=True)
    inputs.mkdir()
    shutil.copy(path, inputs / ("structure" + suffix))

    s.run(f"discus\n  read\n    {command}\nexit\n", cwd=inputs)
    lattice, space_group, _cells, _per_cell = s._c.cell()
    crystal = Crystal(
        path=path,
        supercell=supercell,
        natoms=s._c.crystal_size()[0],
        lattice=lattice,
        space_group=space_group,
    )
    s.current_crystal = crystal
    return crystal


def make_crystal(lattice, names, positions, *, space_group: str = "P1",
                 b_iso=0.0, occupancy=1.0, u_aniso=None,
                 cells: tuple[int, int, int] = (1, 1, 1), types=None,
                 molecules=None, molecule_types=None, properties=None) -> Crystal:
    """Make a crystal in DISCUS from arrays: every atom, no file.

    Parameters
    ----------
    lattice : sequence of 6 float
        ``(a, b, c, alpha, beta, gamma)`` of one unit cell, in Å and degrees.
    names : sequence of str, length natoms
        DISCUS atom name of each atom (at most 4 characters, for example
        ``"Ni"`` or ``"TI4+"``; DISCUS uses capitals).
    positions : array_like, shape (natoms, 3)
        Fractional coordinates in units of the unit cell; a supercell spans
        e.g. 0 to 4 along a.
    space_group : str, optional
        Space group symbol, recorded for DISCUS (Fourier symmetry, export).
        It is not applied: ``positions`` hold every atom. Default ``"P1"``.
    b_iso : float, dict or array_like, optional
        Isotropic displacement parameter B in Å^2: one value for all atoms,
        one per name (``{"NI": 0.4}``) or one per atom. Default 0.
    occupancy : float, dict or array_like, optional
        Occupancy, given the same ways. Default 1.
    u_aniso : dict or array_like, optional
        Anisotropic displacement parameters U11, U22, U33, U23, U13, U12 in
        Å² (the CIF convention), per name (``{"O": (u11, ..., u12)}``) or per
        atom, shape (natoms, 6). DISCUS then derives B from them. Default:
        isotropic, from ``b_iso``.
    cells : tuple of 3 int, optional
        Number of unit cells along a, b and c that ``positions`` fill;
        atoms per cell = natoms / product(cells). Default (1, 1, 1).
    types : array_like of int, optional
        A label per atom that splits atoms of the same name, B and
        occupancy into separate types (for example by crystallographic
        site, as DISCUS does for the sites of a ``.cell`` file).
    molecules : sequence of sequences of int, optional
        Atoms (0-based indices into ``names``) that form each molecule.
    molecule_types : sequence of int, optional
        Type (1, 2, ...) of each molecule. Default: all type 1.
    properties : array_like of int, optional
        Property flags per atom (sums of :class:`Property` bits), for the
        properties :meth:`Crystal.set_property` can set (DOMAIN, OUTSIDE,
        EXTERNAL, INTERNAL, LIGAND, TEMP); NORMAL is added and MOLECULE
        follows from ``molecules``. Default: none.

    Notes
    -----
    As in DISCUS, an atom type is a name together with its B, occupancy and
    anisotropic ADPs: two oxygen sites with different B are two types, both
    named ``"O"``.
    Types are numbered in the order they first appear. The name ``"VOID"``
    makes a vacancy (DISCUS's type 0), as :meth:`Crystal.remove` does.

    Returns
    -------
    Crystal
        The structure, now held by DISCUS.

    Raises
    ------
    ValueError
        If the arrays do not fit together, or a name is too long.
    DiffuseError
        If DISCUS refuses the crystal (for example an unknown space group).

    Examples
    --------
    >>> import diffuse as dc
    >>> import numpy as np
    >>> fcc = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
    >>> cells = np.array([[i, j, k] for i in range(3) for j in range(3) for k in range(3)])
    >>> xyz = (cells[:, None, :] + fcc[None, :, :]).reshape(-1, 3)
    >>> cr = dc.make_crystal((3.5238, 3.5238, 3.5238, 90, 90, 90), ["NI"] * len(xyz), xyz,
    ...                      space_group="Fm-3m", b_iso=0.4, cells=(3, 3, 3))  # doctest: +SKIP
    >>> cr.natoms  # doctest: +SKIP
    108
    """
    names = np.array([str(n).strip().upper() for n in names])
    xyz = np.asarray(positions, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or len(xyz) != len(names) or len(names) == 0:
        raise ValueError(f"positions must have shape (natoms, 3) with natoms = len(names) > 0, "
                         f"not {xyz.shape} for {len(names)} names")
    lattice = tuple(float(v) for v in lattice)
    if len(lattice) != 6:
        raise ValueError("lattice must be (a, b, c, alpha, beta, gamma)")
    cells = tuple(int(n) for n in cells)
    per_cell, rest = divmod(len(names), int(np.prod(cells)))
    if len(cells) != 3 or min(cells) < 1 or rest or per_cell < 1:
        raise ValueError(f"{len(names)} atoms do not fill {cells} unit cells evenly")
    too_long = sorted({n for n in names if len(n.encode()) > 4})
    if too_long:
        raise ValueError(f"DISCUS atom names have at most 4 characters: {too_long}")

    def per_atom(value, what):
        if isinstance(value, dict):
            value = {str(k).strip().upper(): float(v) for k, v in value.items()}
            missing = sorted(set(names) - set(value))
            if missing:
                raise ValueError(f"{what} has no value for {missing}")
            return np.array([value[n] for n in names])
        value = np.asarray(value, dtype=float)
        if value.ndim == 0:
            return np.full(len(names), float(value))
        if value.shape != (len(names),):
            raise ValueError(f"{what} needs one value, one per name or one per atom, "
                             f"not shape {value.shape}")
        return value

    b_atom, occ_atom = per_atom(b_iso, "b_iso"), per_atom(occupancy, "occupancy")
    if u_aniso is None:
        u_atom = np.zeros((len(names), 6))
    elif isinstance(u_aniso, dict):
        u_aniso = {str(k).strip().upper(): v for k, v in u_aniso.items()}
        u_atom = np.array([u_aniso.get(n, (0.0,) * 6) for n in names], dtype=float)
        if u_atom.shape != (len(names), 6):
            raise ValueError("u_aniso per name needs six values U11, U22, U33, U23, U13, U12")
    else:
        u_atom = np.asarray(u_aniso, dtype=float)
        if u_atom.shape != (len(names), 6):
            raise ValueError(f"u_aniso needs shape (natoms, 6), not {u_atom.shape}")
    if types is None:
        labels = np.zeros(len(names), dtype=int)
    else:
        labels = np.asarray(types)
        if labels.shape != (len(names),):
            raise ValueError(f"types needs one label per atom, not shape {labels.shape}")
    # A type is (name, B, occupancy, U[, label]), numbered in order of first appearance
    # "VOID" is a vacancy: DISCUS's type 0, without the property NORMAL.
    index: dict = {}
    types = np.empty(len(names), dtype=np.int32)
    void = names == "VOID"
    if void.all():
        raise ValueError("a crystal needs at least one atom that is not VOID")
    for i, key in enumerate(zip(names, b_atom, occ_atom, map(tuple, u_atom.tolist()),
                                labels.tolist())):
        types[i] = 0 if void[i] else index.setdefault(key, len(index) + 1)
    keys = list(index)
    mol = None
    if molecules is not None:
        members = [np.asarray(m, dtype=np.int64).reshape(-1) for m in molecules]
        if any(len(m) == 0 for m in members):
            raise ValueError("every molecule needs at least one atom")
        flat = np.concatenate(members) if members else np.zeros(0, np.int64)
        if len(flat) and (flat.min() < 0 or flat.max() >= len(names)):
            raise ValueError("molecule atom indices must be 0 .. natoms-1")
        if len(np.unique(flat)) != len(flat):
            raise ValueError("an atom is in more than one molecule")
        mtypes = np.ones(len(members), np.int32) if molecule_types is None \
            else np.asarray(molecule_types, dtype=np.int32)
        if mtypes.shape != (len(members),) or (len(mtypes) and mtypes.min() < 1):
            raise ValueError("molecule_types needs one type >= 1 per molecule")
        mol = dict(types=mtypes, lengths=np.array([len(m) for m in members], np.int32),
                   atoms=flat + 1)
    elif molecule_types is not None:
        raise ValueError("molecule_types without molecules")
    arrays = dict(lattice=lattice, space_group=space_group, cells=cells, atoms_per_cell=per_cell,
                  names=[k[0] for k in keys], b_iso=np.array([k[1] for k in keys]),
                  occupancy=np.array([k[2] for k in keys]),
                  u_aniso=np.array([k[3] for k in keys]) if u_aniso is not None else None,
                  positions=xyz, types=types,
                  properties=(~void).astype(np.int32),   # 1: a normal atom, 0: a vacancy
                  molecules=mol)
    s = session()
    _send_arrays(arrays)
    lattice, space_group, cells, _per_cell = s._c.cell()
    crystal = Crystal(path=None, supercell=cells, natoms=s._c.crystal_size()[0],
                      lattice=lattice, space_group=space_group, _arrays=arrays)
    s.current_crystal = crystal
    if properties is not None:
        extra = np.asarray(properties)
        if extra.shape != (crystal.natoms,) or not np.issubdtype(extra.dtype, np.integer):
            raise ValueError(f"properties needs one integer per atom ({crystal.natoms})")
        if np.any(extra & ~(int(_SETTABLE) | int(Property.NORMAL) | int(Property.MOLECULE))):
            raise ValueError("properties holds bits that are not properties DISCUS can set")
        flags = s._c.atoms()[2].astype(int)
        flags = (flags & ~int(_SETTABLE)) | (extra & int(_SETTABLE))
        _apply_properties(flags)
        crystal._properties = flags
    return crystal


def from_ase(atoms, *, b_iso=0.0, occupancy=1.0, u_aniso=None,
             space_group: str = "P1") -> Crystal:
    """Make a crystal in DISCUS from an ASE ``Atoms`` object.

    The ASE cell becomes one DISCUS unit cell holding every atom (ASE has no
    space group, so the crystal is P1 unless ``space_group`` says
    otherwise). Atom names are the element symbols in capitals, or
    ``atoms.arrays["discus_names"]`` if present (as :meth:`Crystal.to_ase`
    sets it); ``atoms.arrays["discus_u_aniso"]``, if present and
    ``u_aniso`` is not given, gives the displacement tensors.

    Parameters
    ----------
    atoms : ase.Atoms
        A periodic structure with a cell.
    b_iso, occupancy, u_aniso, space_group
        As for :func:`make_crystal`.

    Returns
    -------
    Crystal

    Examples
    --------
    >>> from ase.build import bulk
    >>> import diffuse as dc
    >>> cr = dc.from_ase(bulk("Cu", "fcc", a=3.61, cubic=True) * (4, 4, 4), b_iso=0.6)  # doctest: +SKIP
    >>> cr.natoms  # doctest: +SKIP
    256
    """
    if not atoms.cell.rank == 3:
        raise ValueError("the ASE structure needs a cell with three lattice vectors")
    if "discus_names" in atoms.arrays:
        names = [str(n) for n in atoms.arrays["discus_names"]]
    else:
        names = ["VOID" if s == "X" else s.upper() for s in atoms.get_chemical_symbols()]
    if u_aniso is None and "discus_u_aniso" in atoms.arrays:
        u_aniso = np.asarray(atoms.arrays["discus_u_aniso"], dtype=float)
    return make_crystal(tuple(atoms.cell.cellpar()), names, atoms.get_scaled_positions(wrap=False),
                        space_group=space_group, b_iso=b_iso, occupancy=occupancy, u_aniso=u_aniso)


def _atom_mask(crystal: Crystal, atoms) -> np.ndarray:
    """Atoms given as names, a boolean mask or 0-based indices, as a
    boolean mask over the atoms of ``crystal``. The one place that reads
    an ``atoms=`` argument."""
    n = crystal.natoms
    if isinstance(atoms, str) or (isinstance(atoms, (list, tuple)) and atoms
                                  and all(isinstance(a, str) for a in atoms)):
        wanted = {atoms.strip().upper()} if isinstance(atoms, str) else \
            {a.strip().upper() for a in atoms}
        names = crystal.atoms()[0]
        known = set(str(x) for x in names)
        if not wanted & known:
            raise ValueError(f"no atoms named {sorted(wanted)}; the crystal has {sorted(known)}")
        return np.isin(names, sorted(wanted))
    arr = np.asarray(atoms)
    if arr.dtype == bool:
        if arr.shape != (n,):
            raise ValueError(f"a mask needs one value per atom ({n}), not shape {arr.shape}")
        return arr.copy()
    if arr.size == 0:
        return np.zeros(n, bool)
    if not np.issubdtype(arr.dtype, np.integer) or arr.ndim > 1:
        raise ValueError("atoms are names, a boolean mask or 0-based indices")
    if arr.min() < -n or arr.max() >= n:
        raise IndexError(f"atom index out of range for {n} atoms")
    mask = np.zeros(n, bool)
    mask[arr] = True
    return mask


def _apply_properties(flags) -> None:
    """Give the atoms DISCUS holds these property flags."""
    s = session()
    s._c.clear_error()
    if not s._c.set_properties(flags):
        raise s._error("DISCUS refused the properties", "")


def _send_arrays(arrays: dict) -> None:
    if arrays.get("kind") == "sites":           # crystal_from_sites: DISCUS expands
        from .sites import _send_sites
        _send_sites(arrays)
        return
    s = session()
    s._c.clear_error()
    ok = s._c.set_crystal(arrays["lattice"], arrays["space_group"], arrays["cells"],
                          arrays["atoms_per_cell"], arrays["names"], arrays["b_iso"],
                          arrays["occupancy"], arrays["positions"], arrays["types"],
                          arrays["properties"], arrays.get("u_aniso"))
    s.current_crystal = None
    if not ok:
        raise s._error("DISCUS refused the crystal", "")
    mol = arrays.get("molecules")
    if mol is not None and not s._c.set_molecules(mol["types"], mol["lengths"], mol["atoms"]):
        raise s._error("DISCUS refused the molecules", "")


def _cells_now() -> tuple[int, int, int]:
    return session()._c.cell()[2]


def _ensure_loaded(crystal: Crystal) -> None:
    """Make ``crystal`` the structure DISCUS holds, loading it again if needed."""
    s = session()
    if s.current_crystal is crystal:
        return
    if crystal._stored is not None:             # edited or a snapshot: DISCUS's memory
        crystal._stored.load()
    elif crystal._arrays is not None:
        _send_arrays(crystal._arrays)
    else:
        from . import io as _io
        fresh = _io.read(crystal.path, supercell=crystal.supercell, **(crystal._read_as or {}))
        if fresh.natoms != crystal.natoms:
            raise DiffuseError(f"{crystal.path.name} now gives {fresh.natoms} atoms, "
                               f"not {crystal.natoms}; has the file changed?")
    if crystal._properties is not None:     # set from Python: not in the file or arrays
        _apply_properties(crystal._properties)
    s.current_crystal = crystal


from . import editing as _editing  # noqa: E402,F401  (adds cut, replace, ... to Crystal)
from . import chem as _chem  # noqa: E402,F401  (adds neighbours, bond_lengths, ... to Crystal)
from . import disorder as _disorder  # noqa: E402,F401  (adds correlations, average_structure ... to Crystal)
from . import geometry as _geometry  # noqa: E402,F401  (adds metric_tensor, find_atoms, site_symmetry ... to Crystal)
