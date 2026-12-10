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
    try:
        import gemmi
    except ImportError as err:
        raise ImportError("crystal_from_cif needs gemmi: pip install gemmi") from err
    lattice, space_group, origin, sites = _read_cif(gemmi, source, block)
    return crystal_from_sites(lattice, space_group, sites, origin_choice=origin,
                              supercell=supercell, occupancy=occupancy,
                              tolerance=tolerance, merge_types=merge_types)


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
