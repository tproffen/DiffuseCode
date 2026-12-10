"""A crystal from an asymmetric unit and a space group, expanded by DISCUS."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ._session import DiffuseError, session

# Occupancy handling, as DISCUS's "read cell ... occupancy:" option
_OCCUPANCY = {"keep": -1, "clear": 0, "apply": 1}
_SETTINGS = ("abc", "bac", "cab", "cba", "bca", "acb")
_U_TO_B = 8.0 * np.pi**2          # B = 8 pi^2 U


@dataclass(frozen=True)
class Site:
    """One site of an asymmetric unit.

    Parameters
    ----------
    name : str
        DISCUS atom name (at most 4 characters, for example ``"O"`` or
        ``"TI4+"``; stored in capitals).
    x, y, z : float
        Fractional coordinates.
    b : float, optional
        Isotropic displacement parameter B in Å². Give ``b`` or ``u``, not
        both. Default 0.
    u : float or sequence of 6 float, optional
        Displacement parameters in Å²: one value is U_iso (B = 8 pi^2 U),
        six values are U11, U22, U33, U23, U13, U12 (the CIF convention).
        DISCUS rotates the tensor for each symmetry-equivalent atom.
    occupancy : float, optional
        Site occupancy. Default 1.
    label : str, optional
        A label of your own (for example the CIF site label). DISCUS does not
        keep labels; :meth:`Crystal.asymmetric_unit` returns them for a
        crystal made by :func:`crystal_from_sites`.

    Examples
    --------
    >>> import diffuse as dc
    >>> dc.Site("O2-", 0, 0, 0.2081, u=(0.003, 0.003, 0.008, 0, 0, 0))  # doctest: +SKIP
    """

    name: str
    x: float
    y: float
    z: float
    b: float | None = None
    u: float | tuple[float, ...] | None = None
    occupancy: float = 1.0
    label: str | None = None

    def __post_init__(self):
        name = str(self.name).strip().upper()
        if not name or len(name.encode()) > 4:
            raise ValueError(f"DISCUS atom names have 1 to 4 characters, not {self.name!r}")
        object.__setattr__(self, "name", name)
        for k in ("x", "y", "z", "occupancy"):
            object.__setattr__(self, k, float(getattr(self, k)))
        if self.b is not None and self.u is not None:
            raise ValueError(f"site {name}: give b or u, not both")
        if self.b is not None:
            object.__setattr__(self, "b", float(self.b))
        if self.u is not None:
            u = np.asarray(self.u, dtype=float).reshape(-1)
            if u.shape not in ((1,), (6,)):
                raise ValueError(f"site {name}: u is U_iso or six values U11 ... U12")
            object.__setattr__(self, "u", float(u[0]) if len(u) == 1 else tuple(u.tolist()))

    @property
    def position(self) -> np.ndarray:
        """``(x, y, z)`` as an array."""
        return np.array([self.x, self.y, self.z])

    @property
    def b_iso(self) -> float:
        """B in Å² as DISCUS gets it (from ``b``, or from a scalar ``u``;
        0 for an anisotropic site: DISCUS derives B from the tensor)."""
        if self.b is not None:
            return self.b
        if isinstance(self.u, float):
            return _U_TO_B * self.u
        return 0.0

    @property
    def u_aniso(self) -> tuple[float, ...] | None:
        """The six tensor components, or None for an isotropic site."""
        return self.u if isinstance(self.u, tuple) else None


def crystal_from_sites(lattice, space_group: str, sites, *, origin_choice: int = 1,
                       setting: str = "abc", supercell=(1, 1, 1), merge_types: bool = False,
                       tolerance: float = 1e-5, occupancy: str = "keep"):
    """Build a crystal from an asymmetric unit and a space group.

    DISCUS applies the space group with its own symmetry code, exactly as
    ``read cell`` does for a ``.cell`` file: each site goes into the first
    unit cell, its equivalent positions are generated (one atom on a special
    position), anisotropic tensors are rotated for each equivalent atom, and
    the unit cell is repeated ``supercell`` times. No file is written.

    Parameters
    ----------
    lattice : sequence of 6 float
        ``(a, b, c, alpha, beta, gamma)`` in Å and degrees.
    space_group : str
        Hermann-Mauguin symbol (``"I41/amd"``, ``"F m -3 m"``, ``"C2/c"``)
        or number as DISCUS knows it. Rhombohedral groups take hexagonal or
        rhombohedral axes from the lattice. Orthorhombic groups may be given
        in another setting by name (for example ``"Pbnm"``).
    sites : sequence of Site
        The asymmetric unit.
    origin_choice : int, optional
        1 or 2, for the groups with two origins (for example ``Fd-3m``).
        Default 1, as DISCUS.
    setting : str, optional
        Axis setting of an orthorhombic group: ``"abc"`` (default),
        ``"bac"``, ``"cab"``, ``"cba"``, ``"bca"`` or ``"acb"``.
    supercell : int or tuple of 3 int, optional
        Unit cells along a, b and c. Default 1 x 1 x 1.
    merge_types : bool, optional
        DISCUS makes each site its own atom type (as for a ``.cell`` file
        without atom types in its header). With True, sites with the same
        name, B, occupancy and tensor share one type. Default False.
    tolerance : float, optional
        Two atoms of different sites closer than this (Å) are an error, as
        in ``read cell`` (a duplicated site, or rounded coordinates).
        Default 1e-5.
    occupancy : {"keep", "clear", "apply"}, optional
        ``"keep"`` (default) keeps the site occupancies; ``"clear"`` sets
        them to 1 (``read cell``'s default); ``"apply"`` removes atoms at
        random, each with probability 1 - occupancy (vacancies, type
        ``"VOID"``), then sets the occupancies to 1.

    Returns
    -------
    Crystal
        The structure, now held by DISCUS.

    Raises
    ------
    ValueError
        If the arguments do not fit together.
    DiffuseError
        If DISCUS refuses the crystal (unknown space group, a non-standard
        setting of a non-orthorhombic group, two sites on one position ...).

    Examples
    --------
    >>> import diffuse as dc
    >>> cr = dc.crystal_from_sites(
    ...     (3.785, 3.785, 9.514, 90, 90, 90), "I41/amd",
    ...     [dc.Site("TI4+", 0, 0, 0, b=0.4), dc.Site("O2-", 0, 0, 0.2081, b=0.6)],
    ...     supercell=(4, 4, 2))  # doctest: +SKIP
    >>> cr.natoms  # doctest: +SKIP
    384
    """
    from .crystal import Crystal

    lattice = tuple(float(v) for v in lattice)
    if len(lattice) != 6:
        raise ValueError("lattice must be (a, b, c, alpha, beta, gamma)")
    sites = list(sites)
    if not sites or not all(isinstance(s, Site) for s in sites):
        raise ValueError("sites must be a non-empty sequence of dc.Site")
    if isinstance(supercell, (int, np.integer)):
        supercell = (int(supercell),) * 3
    cells = tuple(int(n) for n in supercell)
    if len(cells) != 3 or min(cells) < 1:
        raise ValueError(f"supercell must be three positive integers, not {supercell}")
    if origin_choice not in (1, 2):
        raise ValueError(f"origin_choice must be 1 or 2, not {origin_choice!r}")
    setting = str(setting).lower()
    if setting not in _SETTINGS:
        raise ValueError(f"setting must be one of {', '.join(_SETTINGS)}, not {setting!r}")
    if occupancy not in _OCCUPANCY:
        raise ValueError(f"occupancy must be 'keep', 'clear' or 'apply', not {occupancy!r}")
    if not tolerance > 0:
        raise ValueError("tolerance must be positive")

    keys: dict = {}
    types = np.empty(len(sites), dtype=np.int32)
    for i, s in enumerate(sites):
        key = (s.name, s.b_iso, s.occupancy, s.u_aniso) if merge_types else i
        types[i] = keys.setdefault(key, len(keys) + 1)
    first = [sites[list(types).index(t)] for t in range(1, len(keys) + 1)]
    anisotropic = any(s.u_aniso is not None for s in sites)
    arrays = dict(
        kind="sites", lattice=lattice, space_group=str(space_group).strip(),
        origin=int(origin_choice), setting=setting, cells=cells,
        names=[s.name for s in first], b_iso=np.array([s.b_iso for s in first]),
        occupancy=np.array([s.occupancy for s in first]),
        u_aniso=np.array([s.u_aniso or (0.0,) * 6 for s in first]) if anisotropic else None,
        positions=np.array([s.position for s in sites]), types=types,
        tolerance=float(tolerance), occupancy_mode=_OCCUPANCY[occupancy],
        labels=[s.label for s in sites], random_state=None)
    s = session()
    if occupancy == "apply":                 # to build the same crystal again
        arrays["random_state"] = s._c.random_state()
    _send_sites(arrays)
    lattice, space_group, cells, _per_cell = s._c.cell()
    crystal = Crystal(path=None, supercell=cells, natoms=s._c.crystal_size()[0],
                      lattice=lattice, space_group=space_group, _arrays=arrays)
    s.current_crystal = crystal
    return crystal


def _send_sites(arrays: dict) -> None:
    """Let DISCUS build the crystal of ``arrays`` (from crystal_from_sites)."""
    s = session()
    core = s._c
    s.current_crystal = None
    saved = None
    if arrays.get("random_state") is not None:   # "apply": the same vacancies again
        saved = core.random_state()
        core.set_random_state(arrays["random_state"])
    try:
        core.clear_error()
        ok = core.set_cell(arrays["lattice"], arrays["space_group"], arrays["origin"],
                           arrays["setting"], arrays["cells"], arrays["names"],
                           arrays["b_iso"], arrays["occupancy"], arrays["positions"],
                           arrays["types"], arrays.get("u_aniso"), arrays["tolerance"],
                           arrays["occupancy_mode"])
    finally:
        if saved is not None:
            core.set_random_state(saved)
    if not ok:
        raise s._error("DISCUS refused the asymmetric unit", "")


def crystal_from_cif(source, *, block: str | None = None, supercell=(1, 1, 1),
                     occupancy: str = "keep", tolerance: float = 1e-5,
                     merge_types: bool = False):
    """Build a crystal from a CIF: gemmi reads it, DISCUS applies the space group.

    The CIF's asymmetric unit (site names, coordinates, occupancies,
    U_iso or anisotropic U) and space group go to
    :func:`crystal_from_sites`; no file is written.

    Parameters
    ----------
    source : str or os.PathLike
        A CIF file, or the text of a CIF.
    block : str, optional
        Name of the data block; default: the only block, or the first
        block with atom sites.
    supercell, occupancy, tolerance, merge_types
        As for :func:`crystal_from_sites`.

    Returns
    -------
    Crystal

    Raises
    ------
    ImportError
        If gemmi is not installed (``pip install gemmi``).
    DiffuseError
        If the CIF has no space group or no sites, or DISCUS refuses it.

    Notes
    -----
    Atom names are the CIF ``_atom_site_type_symbol`` (in capitals, at most
    4 characters, for example ``"TI4+"``), else the element of the label.
    The space group comes from the CIF's symmetry operations or Hall
    symbol when it lists them (so origin choice 2 is recognised); a CIF
    with only a Hermann-Mauguin symbol is read in origin choice 1, as
    DISCUS does, unless the symbol ends in ``:2``. Rhombohedral groups take
    their axes from the lattice. A site without displacement parameters
    gets B = 0 from the CIF, which DISCUS replaces by its default.

    Examples
    --------
    >>> import diffuse as dc
    >>> cr = dc.crystal_from_cif("anatase.cif", supercell=(4, 4, 2))  # doctest: +SKIP
    """
    return Structure.from_cif(source, block=block).build(
        supercell, occupancy=occupancy, tolerance=tolerance, merge_types=merge_types)


def _read_cif(gemmi, source, block_name):
    """(lattice, space group symbol, origin choice, sites) from a CIF."""
    text = str(source) if not isinstance(source, os.PathLike) else None
    if text is not None and ("\n" in text or text.lstrip().startswith("data_")):
        doc = gemmi.cif.read_string(text)
    else:
        path = Path(source).expanduser()
        if not path.is_file():
            raise FileNotFoundError(path)
        doc = gemmi.cif.read(str(path))
    if block_name is not None:
        blk = doc.find_block(block_name)
        if blk is None:
            raise DiffuseError(f"no data block {block_name!r} in the CIF")
    else:
        found = [b for b in doc if b.find_value("_atom_site_fract_x") is not None
                 or b.find_loop("_atom_site_fract_x")]
        if not found:
            raise DiffuseError("no data block with atom sites in the CIF")
        blk = found[0]
    st = gemmi.make_small_structure_from_block(blk)
    # The space group: from the listed operations or the Hall symbol if the
    # CIF has them, else from the H-M symbol, read with DISCUS's default
    # origin choice 1 unless the symbol says ":2".
    sg = None
    if st.symops:
        sg = gemmi.find_spacegroup_by_ops(gemmi.GroupOps([gemmi.Op(o) for o in st.symops]))
    if sg is None and st.spacegroup_hall:
        sg = gemmi.find_spacegroup_by_ops(gemmi.symops_from_hall(st.spacegroup_hall))
    if sg is None and st.spacegroup_hm:
        hm = st.spacegroup_hm.strip()
        sg = gemmi.find_spacegroup_by_name(hm if ":" in hm else hm + ":1") \
            or gemmi.find_spacegroup_by_name(hm)
    if sg is None and st.spacegroup_number:
        sg = gemmi.find_spacegroup_by_number(st.spacegroup_number)
    if sg is None:
        raise DiffuseError("the CIF has no space group gemmi recognises")
    if not st.sites:
        raise DiffuseError("the CIF has no atom sites")
    origin = 2 if sg.ext == "2" else 1
    c = st.cell
    lattice = (c.a, c.b, c.c, c.alpha, c.beta, c.gamma)
    sites = []
    for site in st.sites:
        name = (site.type_symbol or site.element.name).strip().upper()
        if len(name.encode()) > 4:
            name = site.element.name.upper()
        x, y, z = site.fract.x, site.fract.y, site.fract.z
        if site.aniso.nonzero():
            a = site.aniso
            u = (a.u11, a.u22, a.u33, a.u23, a.u13, a.u12)
            sites.append(Site(name, x, y, z, u=u, occupancy=site.occ, label=site.label))
        else:
            sites.append(Site(name, x, y, z, b=_U_TO_B * site.u_iso, occupancy=site.occ,
                              label=site.label))
    return lattice, sg.short_name(), origin, sites


# ----------------------------------------------------------------------------
# The asymmetric unit as an object
# ----------------------------------------------------------------------------
@dataclass
class Structure:
    """An asymmetric unit: lattice, space group and sites.

    The editable, crystallographic description of a structure, kept in
    Python. :meth:`build` lets DISCUS expand it into a :class:`Crystal`
    (:func:`crystal_from_sites`); :meth:`from_cif` and :meth:`to_cif` read
    and write CIF through gemmi; :meth:`Crystal.find_symmetry` finds it for
    a crystal given atom by atom.

    Parameters
    ----------
    lattice : sequence of 6 float
        ``(a, b, c, alpha, beta, gamma)`` in Å and degrees.
    space_group : str
        Hermann-Mauguin symbol as DISCUS knows it, for example ``"I41/amd"``.
    sites : list of Site
        The asymmetric unit.
    origin_choice : int, optional
        1 (default) or 2.
    setting : str, optional
        Axis setting of an orthorhombic group, default ``"abc"``.

    Examples
    --------
    >>> import diffuse as dc
    >>> s = dc.Structure((3.785, 3.785, 9.514, 90, 90, 90), "I41/amd",
    ...                  [dc.Site("TI4+", 0, 0, 0, b=0.4), dc.Site("O2-", 0, 0, 0.2081, b=0.6)])
    >>> cr = s.build((4, 4, 2))  # doctest: +SKIP
    >>> text = s.to_cif()  # doctest: +SKIP
    """

    lattice: tuple
    space_group: str
    sites: list
    origin_choice: int = 1
    setting: str = "abc"

    def __post_init__(self):
        self.lattice = tuple(float(v) for v in self.lattice)
        if len(self.lattice) != 6:
            raise ValueError("lattice must be (a, b, c, alpha, beta, gamma)")
        self.sites = list(self.sites)
        if not all(isinstance(s, Site) for s in self.sites):
            raise ValueError("sites must be dc.Site objects")
        self.space_group = str(self.space_group).strip()

    def __repr__(self) -> str:
        cell = ", ".join(f"{v:g}" for v in self.lattice)
        extra = f", origin_choice={self.origin_choice}" if self.origin_choice != 1 else ""
        extra += f", setting='{self.setting}'" if self.setting != "abc" else ""
        return (f"Structure(lattice=({cell}), space_group='{self.space_group}'{extra}, "
                f"sites=[{', '.join(s.name for s in self.sites)}])")

    def build(self, supercell=(1, 1, 1), *, merge_types: bool = False,
              tolerance: float = 1e-5, occupancy: str = "keep"):
        """Let DISCUS expand the asymmetric unit into a crystal.

        Parameters
        ----------
        supercell, merge_types, tolerance, occupancy
            As for :func:`crystal_from_sites`.

        Returns
        -------
        Crystal
        """
        return crystal_from_sites(self.lattice, self.space_group, self.sites,
                                  origin_choice=self.origin_choice, setting=self.setting,
                                  supercell=supercell, merge_types=merge_types,
                                  tolerance=tolerance, occupancy=occupancy)

    @classmethod
    def from_cif(cls, source, *, block: str | None = None) -> "Structure":
        """Read the asymmetric unit of a CIF (file or text) through gemmi.

        See :func:`crystal_from_cif` for how the names, displacement
        parameters and the origin choice are taken.

        Returns
        -------
        Structure
        """
        try:
            import gemmi
        except ImportError as err:
            raise ImportError("Structure.from_cif needs gemmi: pip install gemmi") from err
        lattice, space_group, origin, sites = _read_cif(gemmi, source, block)
        return cls(lattice, space_group, sites, origin_choice=origin)

    def to_cif(self, path=None, *, name: str = "diffuse") -> str:
        """Write the asymmetric unit as a CIF, through gemmi.

        Parameters
        ----------
        path : str or os.PathLike, optional
            File to write; the text is returned either way.
        name : str, optional
            The data block name. Default ``"diffuse"``.

        Returns
        -------
        str
            The CIF: cell, space group (H-M symbol, Hall symbol and the
            operations), and per site label, type symbol, coordinates,
            occupancy and U_iso, with the anisotropic U where given.

        Raises
        ------
        ImportError
            If gemmi is not installed.
        DiffuseError
            If gemmi does not know the space group, or the setting is not
            ``"abc"`` (give the space group by its name in that setting).
        """
        try:
            import gemmi
        except ImportError as err:
            raise ImportError("Structure.to_cif needs gemmi: pip install gemmi") from err
        if self.setting != "abc":
            raise DiffuseError("to_cif writes the standard setting only; give the space "
                               "group by its name in the other setting instead")
        sg = _gemmi_spacegroup(gemmi, self.space_group, self.origin_choice)
        st = gemmi.SmallStructure()
        st.name = name
        st.cell = gemmi.UnitCell(*self.lattice)
        st.spacegroup_hm = sg.xhm()
        st.spacegroup_hall = sg.hall
        st.spacegroup_number = sg.number
        used: set = set()
        for i, s in enumerate(self.sites, 1):
            site = gemmi.SmallStructure.Site()
            element = _element_of(s.name)
            label = s.label or f"{element}{i}"
            while label in used:
                label += "_"
            used.add(label)
            site.label = label
            site.type_symbol = s.name[0] + s.name[1:].lower()
            site.element = gemmi.Element(element)
            site.fract = gemmi.Fractional(s.x, s.y, s.z)
            site.occ = s.occupancy
            if s.u_aniso is not None:
                u11, u22, u33, u23, u13, u12 = s.u_aniso
                site.aniso = gemmi.SMat33d(u11, u22, u33, u12, u13, u23)
                site.u_iso = (u11 + u22 + u33) / 3.0       # informative only
            else:
                site.u_iso = s.b_iso / _U_TO_B
            st.add_site(site)
        st.setup_cell_images()
        block = st.make_cif_block()
        ops = block.init_loop("_space_group_symop_", ["operation_xyz"])
        for op in sg.operations():
            ops.add_row([gemmi.cif.quote(op.triplet())])
        text = block.as_string()
        if path is not None:
            Path(path).expanduser().write_text(text)
        return text


def _element_of(name: str) -> str:
    """'TI4+' -> 'Ti'."""
    letters = "".join(ch for ch in name if ch.isalpha())[:2]
    if len(letters) == 2 and letters.title() not in _ELEMENTS:
        letters = letters[0]
    return letters.title()


_ELEMENTS = set("""H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu
Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm
Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np
Pu Am Cm Bk Cf Es Fm Md No Lr D""".split())


def _gemmi_spacegroup(gemmi, symbol: str, origin: int):
    """gemmi's space group for a DISCUS symbol and origin choice."""
    sym = symbol.strip()
    sg = None
    if origin == 2:
        sg = gemmi.find_spacegroup_by_name(sym + ":2")
    if sg is None:
        sg = gemmi.find_spacegroup_by_name(sym if ":" in sym or origin == 2 else sym + ":1") \
            or gemmi.find_spacegroup_by_name(sym)
    if sg is None:
        raise DiffuseError(f"gemmi does not know the space group {symbol!r}")
    return sg


# ----------------------------------------------------------------------------
# Finding the symmetry of a crystal (spglib)
# ----------------------------------------------------------------------------
def _cif_u_to_cart(lattice_rows: np.ndarray, u6) -> np.ndarray:
    """U (CIF convention, on the axes scaled by |a*|, |b*|, |c*|) as a
    Cartesian 3x3 tensor; lattice vectors as rows."""
    a = np.asarray(lattice_rows, dtype=float)
    n = np.diag(np.linalg.norm(np.linalg.inv(a).T, axis=1))
    u11, u22, u33, u23, u13, u12 = u6
    u = np.array([[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]])
    return a.T @ n @ u @ n @ a


def _cart_to_cif_u(lattice_rows: np.ndarray, ucart: np.ndarray) -> tuple:
    a = np.asarray(lattice_rows, dtype=float)
    n_inv = np.diag(1.0 / np.linalg.norm(np.linalg.inv(a).T, axis=1))
    ai = np.linalg.inv(a)
    u = n_inv @ ai.T @ ucart @ ai @ n_inv
    return (u[0, 0], u[1, 1], u[2, 2], u[1, 2], u[0, 2], u[0, 1])


def _cell_parameters(rows: np.ndarray) -> tuple:
    """(a, b, c, alpha, beta, gamma) of lattice vectors (rows), with lengths
    and angles that are equal to rounding made exactly equal, and angles of
    90 and 120 degrees exact (DISCUS compares them exactly)."""
    a, b, c = (float(np.linalg.norm(v)) for v in rows)

    def angle(u, v):
        return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v),
                                                  -1, 1))))
    al, be, ga = angle(rows[1], rows[2]), angle(rows[0], rows[2]), angle(rows[0], rows[1])
    lengths, angles = [a, b, c], [al, be, ga]
    for i in range(3):
        for j in range(i):
            if abs(lengths[i] - lengths[j]) < 1e-8 * lengths[j]:
                lengths[i] = lengths[j]
            if abs(angles[i] - angles[j]) < 1e-6:
                angles[i] = angles[j]
    angles = [90.0 if abs(x - 90) < 1e-6 else 120.0 if abs(x - 120) < 1e-6 else x for x in angles]
    return tuple(lengths) + tuple(angles)


def _spglib_dataset(spglib, cell, symprec, angle_tolerance):
    """spglib's dataset, or None; quiet about spglib's change of error
    handling (2.5: a warning, later: an exception)."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        try:
            return spglib.get_symmetry_dataset(cell, symprec=symprec,
                                               angle_tolerance=angle_tolerance)
        except Exception as err:                    # spglib.error.SpglibError
            if type(err).__name__ == "SpglibError":
                return None
            raise


def find_symmetry(crystal, *, symprec: float = 1e-3, angle_tolerance: float = -1.0) -> Structure:
    """Space group and asymmetric unit of a periodic crystal, found by spglib.

    See :meth:`Crystal.find_symmetry`.
    """
    try:
        import spglib
    except ImportError as err:
        raise ImportError("find_symmetry needs spglib: pip install spglib "
                          "(or pip install .[symmetry])") from err
    from .crystal import _ensure_loaded

    _ensure_loaded(crystal)
    core = session()._c
    pos, types, _prop, _mole = core.atoms()
    names, b_iso, occ = core.atom_types()
    type_anis = core.type_anis()
    _lat, _sg, cells, per_cell = core.cell()
    if len(pos) != int(np.prod(cells)) * per_cell:
        raise DiffuseError("find_symmetry needs a periodic crystal: whole unit cells "
                           f"({len(pos)} atoms in {cells} cells of {per_cell})")
    keep = types > 0                                   # vacancies are left out
    if not np.any(keep):
        raise DiffuseError("the crystal has no atoms")
    uij, _prin, index = core.adps()
    adps = uij[index - 1] if len(uij) else np.zeros((len(pos), 6))
    unit = crystal.lattice_vectors()
    super_rows = unit * np.asarray(cells, dtype=float)[:, None]
    frac = np.mod(pos[keep] / np.asarray(cells, dtype=float), 1.0)
    # Atoms are told apart by name, B and occupancy: DISCUS may give atoms of
    # one site several types (one per tensor), which are equivalent here.
    classes: dict = {}
    of_type = np.array([classes.setdefault((str(names[t]), float(b_iso[t]), float(occ[t])),
                                           len(classes) + 1) for t in range(len(names))])
    numbers = of_type[types[keep]]
    first_type = {c: t for t, c in reversed(list(enumerate(of_type)))}
    aniso_class = {c: bool(np.any(type_anis[of_type == c][:, 1:])) for c in classes.values()}
    data = _spglib_dataset(spglib, (super_rows, frac, numbers), symprec, angle_tolerance)
    if data is None:
        raise DiffuseError("spglib found no symmetry (try a larger symprec)")
    std_rows = np.asarray(data.std_lattice)
    std_pos = np.mod(np.asarray(data.std_positions), 1.0)
    std_types = np.asarray(data.std_types)
    # The orbits of the standardised cell
    std_data = _spglib_dataset(spglib, (std_rows, std_pos, std_types), symprec, angle_tolerance)
    if std_data is None:
        raise DiffuseError("spglib could not analyse its own standard cell")
    reps = sorted(set(int(e) for e in std_data.equivalent_atoms),
                  key=lambda i: (int(std_types[i]), i))
    # Each atom of the standard cell came from an input atom (the same
    # atom of the primitive cell); its tensor turns with the cell.
    to_prim = np.asarray(data.mapping_to_primitive)
    std_to_prim = np.asarray(data.std_mapping_to_primitive)
    rot = np.asarray(data.std_rotation_matrix)
    kept_adps = adps[keep]
    sites = []
    for i in reps:
        cls = int(std_types[i])
        t = first_type[cls]
        x, y, z = (float(v) for v in np.round(std_pos[i], 10) % 1.0)
        if aniso_class[cls]:
            j = int(np.flatnonzero(to_prim == std_to_prim[i])[0])
            ucart = rot @ _cif_u_to_cart(unit, kept_adps[j]) @ rot.T
            u = tuple(float(v) for v in np.round(_cart_to_cif_u(std_rows, ucart), 12))
            sites.append(Site(str(names[t]), x, y, z, u=u, occupancy=float(occ[t])))
        else:
            sites.append(Site(str(names[t]), x, y, z, b=float(b_iso[t]),
                              occupancy=float(occ[t])))
    origin = 2 if str(data.choice) == "2" else 1
    symbol = str(data.international).replace("_", "")
    return Structure(_cell_parameters(std_rows), symbol, sites, origin_choice=origin)
