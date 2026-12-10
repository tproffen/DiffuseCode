"""Changing a crystal: cut, replace, remove, thermal displacements,
transform, and snapshots.

Every change is DISCUS's own command (``surface``/``boundary``, ``replace``,
``remove``, ``ther``, ``tran``), so molecules, property flags and
displacement parameters stay consistent. The result is kept in DISCUS's
internal storage (``save`` to ``internal.<name>``, read back with
``read stru internal.<name>``), which keeps everything DISCUS holds about the
crystal; a ``Crystal`` kept there is loaded again from it, the way other
crystals are loaded again from their file or arrays.

The functions here become methods of :class:`~diffuse.crystal.Crystal`.
"""

from __future__ import annotations

import dataclasses
import itertools
import weakref

import numpy as np

from ._session import DiffuseError, session
from .crystal import Crystal, _atom_mask, _ensure_loaded

_names = itertools.count(1)
_to_free: list[tuple[str, int]] = []    # storage entries no Crystal uses any more


def _free_unused() -> None:
    """Remove storage entries whose crystals are gone. Done here, before
    the next one is stored, rather than in the finalizer: a finalizer can
    run in the middle of another DISCUS call."""
    s = session()
    while _to_free:
        name, generation = _to_free.pop()
        if generation != s._generation:      # already gone with a reset
            continue
        try:
            s.run(f"discus\n  storage\n    remove {name}\n  exit\nexit\n")
        except DiffuseError:
            pass


class _Stored:
    """The crystal DISCUS holds now, kept in DISCUS's internal storage.

    Shared by every ``Crystal`` made from it (``dataclasses.replace`` copies
    the reference); the entry is removed once none of them is left.
    """

    def __init__(self):
        s = session()
        _free_unused()
        self.name = f"internal.py{next(_names):07d}"
        self.generation = s._generation
        s.run("discus\n  save\n    reset\n"
              f"    outfile {self.name}\n    write all\n    run\n  exit\nexit\n")
        weakref.finalize(self, _to_free.append, (self.name, self.generation))

    def load(self) -> None:
        s = session()
        if s._generation != self.generation:
            raise DiffuseError("this crystal was kept in DISCUS's memory, which "
                               "session().reset() cleared; it cannot be loaded again")
        s.current_crystal = None
        s.run(f"discus\n  read\n    stru {self.name}\nexit\n")


def _method(func):
    setattr(Crystal, func.__name__, func)
    return func


def _keep(crystal: Crystal, inplace: bool) -> Crystal:
    """Keep what DISCUS holds now as ``crystal`` (inplace) or as a new
    ``Crystal``; the new one is what DISCUS holds."""
    s = session()
    try:
        stored = _Stored()
    except BaseException:
        s.current_crystal = None
        raise
    lattice, space_group, cells, _per_cell = s._c.cell()
    target = crystal if inplace else dataclasses.replace(crystal)
    target.natoms = s._c.crystal_size()[0]
    target.lattice = lattice
    target.space_group = space_group
    if target.supercell is not None:
        target.supercell = cells
    target._stored = stored
    target._properties = None             # in the storage, with everything else
    target._atoms = target._types = None
    s.current_crystal = target
    return target


def _edit(crystal: Crystal, change, *, inplace: bool, seed: int | None = None) -> Crystal:
    """Load ``crystal``, run ``change()`` on it in DISCUS, keep the result."""
    s = session()
    _ensure_loaded(crystal)
    try:
        if seed is not None:
            s.seed(seed)
        change()
    except BaseException:
        s.current_crystal = None          # DISCUS may hold a half-changed crystal
        raise
    return _keep(crystal, inplace)


def _num(v) -> str:
    return repr(float(v))


def _vector(v, what: str) -> np.ndarray:
    v = np.asarray(v, dtype=float).reshape(-1)
    if v.shape != (3,):
        raise ValueError(f"{what} needs three values, not {v.size}")
    return v


def _name(name, what: str) -> str:
    name = str(name).strip().upper()
    if not name or len(name.encode()) > 4 or any(ch in name for ch in ',"\' '):
        raise ValueError(f"{what} must be a DISCUS atom name of 1 to 4 characters, not {name!r}")
    return name


# ------------------------------------------------------------------ snapshot
@_method
def snapshot(self) -> Crystal:
    """A copy of the crystal, kept in DISCUS's memory.

    Use it to go back after changing a crystal in place (with
    :meth:`restore`), or to keep a stage of a longer construction. Saving
    and reading back are exact: atoms, types, displacement parameters,
    property flags and molecules come back as they were.

    Returns
    -------
    Crystal
        An independent copy; changing one does not change the other.

    Notes
    -----
    The copy lives in DISCUS's internal storage (``save`` to an
    ``internal`` file), not on disk, and is removed when no ``Crystal``
    uses it any more. ``session().reset()`` clears it.

    Examples
    --------
    >>> before = cr.snapshot()  # doctest: +SKIP
    >>> cr.thermal_displacements(seed=1, inplace=True)  # doctest: +SKIP
    >>> cr.restore(before)  # doctest: +SKIP
    """
    _ensure_loaded(self)
    copy = dataclasses.replace(self, _stored=_Stored(), _properties=None,
                               _atoms=None, _types=None)
    session().current_crystal = self
    return copy


@_method
def restore(self, snapshot: Crystal) -> Crystal:
    """Make this crystal what ``snapshot`` is (undo after an in-place change).

    Parameters
    ----------
    snapshot : Crystal
        Usually from :meth:`snapshot`; any ``Crystal`` works.

    Returns
    -------
    Crystal
        ``self``, now the same as ``snapshot`` (which stays usable).
    """
    if not isinstance(snapshot, Crystal):
        raise TypeError(f"restore needs a Crystal, not {type(snapshot).__name__}")
    if snapshot is self:
        return self
    s = session()
    was_current = s.current_crystal is snapshot
    for f in dataclasses.fields(Crystal):
        setattr(self, f.name, getattr(snapshot, f.name))
    self._atoms = self._types = None
    if was_current:
        s.current_crystal = self
    elif s.current_crystal is self:
        s.current_crystal = None
    return self


# ----------------------------------------------------------------------- cut
_SHAPES = ("sphere", "ellipsoid", "cylinder", "planes", "form", "cubeoct")


@_method
def cut(self, shape: str, *, radius: float | None = None, diameters=None,
        half_height: float | None = None, axis=None, first=None, third=None,
        hkl=None, distance=None, center=(0.0, 0.0, 0.0), keep: str = "inside",
        thickness: float | None = None, inplace: bool = False) -> Crystal:
    """Cut a shape out of the crystal: nanoparticles, slabs, rods.

    DISCUS's ``surface`` / ``boundary`` command. Atoms outside the shape
    become vacancies (the atom count stays, see Notes); atoms near the new
    surface get the property EXTERNAL.

    Parameters
    ----------
    shape : {"sphere", "ellipsoid", "cylinder", "planes", "form", "cubeoct"}
        * ``"sphere"``: ``radius`` in Å.
        * ``"ellipsoid"``: ``diameters`` (three, in Å) along the principal
          axes; ``first`` and ``third`` optionally orient the first and third
          axis (directions in fractional components of the lattice).
        * ``"cylinder"``: ``radius`` and ``half_height`` in Å, axis along c
          unless ``axis`` (a direction, fractional components) says
          otherwise.
        * ``"planes"``: one plane or several, ``hkl=(h, k, l)`` or a list of
          them, each at ``distance`` Å from the centre (one value, one per
          plane, or None for 1/d*(hkl)).
        * ``"form"``: as ``"planes"``, with every plane equivalent by the
          space group's symmetry ({hkl}).
        * ``"cubeoct"``: a cuboctahedron ({100} and {111}) for cubic
          crystals, {100} faces at ``distance`` Å.
    center : sequence of 3 float or "com", optional
        Centre of the shape in fractional coordinates, or ``"com"`` for the
        average position of the atoms. Default (0, 0, 0): DISCUS places a
        supercell read from a ``.cell`` / ``.cif`` file around the origin.
    keep : {"inside", "outside"}, optional
        Which atoms stay. Default ``"inside"``.
    thickness : float, optional
        Atoms within this distance (Å) of the surface get the property
        EXTERNAL. Default: DISCUS's surface distance setting.
    inplace : bool, optional
        Change this crystal instead of returning a new one. Default False.

    Returns
    -------
    Crystal
        The cut crystal (``self`` if ``inplace``).

    Notes
    -----
    As in DISCUS, removed atoms stay in the atom list as vacancies (type 0,
    property OUTSIDE instead of NORMAL); calculations ignore them,
    :meth:`atoms` lists them as ``"VOID"``, and :meth:`composition` leaves
    them out.

    Examples
    --------
    >>> cr = dc.read_structure("nickel.cell", supercell=20)  # doctest: +SKIP
    >>> ball = cr.cut("sphere", radius=15)  # doctest: +SKIP
    >>> octa = cr.cut("form", hkl=(1, 1, 1), distance=12)  # doctest: +SKIP
    """
    if shape not in _SHAPES:
        raise ValueError(f"shape must be one of {', '.join(_SHAPES)}, not {shape!r}")
    if keep not in ("inside", "outside"):
        raise ValueError(f"keep must be 'inside' or 'outside', not {keep!r}")
    options = []
    if isinstance(center, str):
        if center != "com":
            raise ValueError(f"center must be three numbers or 'com', not {center!r}")
        options.append("center:com")
    else:
        x, y, z = _vector(center, "center")
        options += [f"centx:{_num(x)}", f"centy:{_num(y)}", f"centz:{_num(z)}"]
    if thickness is not None:
        if thickness < 0:
            raise ValueError("thickness must not be negative")
        options.append(f"thick:{_num(thickness)}")
    options.append(f"keep:{keep}")

    def positive(value, what):
        if value is None:
            raise ValueError(f"shape {shape!r} needs {what}")
        if not float(value) > 0:
            raise ValueError(f"{what} must be positive")
        return _num(value)

    def direction(v, word):
        u, v_, w = _vector(v, word)
        if not np.any([u, v_, w]):
            raise ValueError(f"{word} must not be zero")
        return f"{word}:[{_num(u)},{_num(v_)},{_num(w)},d]"

    lines = []
    if shape == "sphere":
        lines.append(f"boundary sphere, {positive(radius, 'radius')}")
    elif shape == "ellipsoid":
        if diameters is None:
            raise ValueError("shape 'ellipsoid' needs diameters")
        d = _vector(diameters, "diameters")
        lines.append("boundary ellipsoid, " + ", ".join(positive(v, "diameters") for v in d))
        options += [direction(v, word) for v, word in ((first, "first"), (third, "third"))
                    if v is not None]
    elif shape == "cylinder":
        lines.append(f"boundary cylinder, {positive(radius, 'radius')}, "
                     f"{positive(half_height, 'half_height')}")
        if axis is not None:
            options.append(direction(axis, "axis"))
    elif shape == "cubeoct":
        lines.append(f"boundary form, cubeoct, {positive(distance, 'distance')}")
    else:                                   # planes, form
        if hkl is None:
            raise ValueError(f"shape {shape!r} needs hkl")
        planes = np.asarray(hkl, dtype=float)
        planes = planes.reshape(1, 3) if planes.shape == (3,) else planes
        if planes.ndim != 2 or planes.shape[1] != 3 or len(planes) == 0:
            raise ValueError("hkl must be (h, k, l) or a list of them")
        if np.any(np.all(planes == 0, axis=1)):
            raise ValueError("hkl (0, 0, 0) is not a plane")
        dist = [None] * len(planes) if distance is None else \
            np.broadcast_to(np.asarray(distance, dtype=float), (len(planes),)).tolist()
        word = "hkl" if shape == "planes" else "form"
        for i, (p, d) in enumerate(zip(planes, dist)):
            line = f"boundary {word}, " + ", ".join(_num(v) for v in p)
            if d is not None:
                line += f", {positive(d, 'distance')}"
            if len(planes) > 1:
                line += (", accum:" + ("init" if i == 0 else "add")
                         + ", exec:" + ("run" if i == len(planes) - 1 else "hold"))
            lines.append(line)
    text = "\n".join(f"    {line}, " + ", ".join(options) for line in lines)

    def change():
        session().run(f"discus\n  surface\n{text}\n  exit\nexit\n")
    return _edit(self, change, inplace=inplace)


# ------------------------------------------------------------ replace/remove
def _type_numbers() -> tuple[np.ndarray, np.ndarray]:
    """Atom type names (index 0: VOID) and B of the crystal DISCUS holds."""
    names, b_iso, _occ = session()._c.atom_types()
    return np.array([str(n).strip().upper() for n in names]), np.asarray(b_iso, float)


@_method
def replace(self, old, new, fraction: float = 1.0, *, atoms=None, site: int | None = None,
            b_iso: float | None = None, seed: int | None = None,
            inplace: bool = False) -> Crystal:
    """Replace atoms of one name by another: alloys, doping, vacancies.

    Parameters
    ----------
    old : str or None
        The atom name to replace, for example ``"NI"``. None (only with
        ``atoms``) replaces whatever atoms ``atoms`` selects.
    new : str
        The new atom name; ``"VOID"`` makes vacancies (as :meth:`remove`).
        A name the crystal does not have yet becomes a new atom type, with
        ``b_iso`` or else the B of the atoms it replaces.
    fraction : float, optional
        Probability that each candidate atom is replaced, 0 < fraction <= 1.
        Default 1: all of them.
    atoms : optional
        Only these atoms are candidates: names, a boolean mask (for
        example from :meth:`select`) or 0-based indices.
    site : int, optional
        Only atoms on this site of the unit cell (0-based position in the
        unit cell, DISCUS's site number minus 1).
    b_iso : float, optional
        B (Å^2) of ``new`` if it is a new atom type.
    seed : int, optional
        Seed the random numbers first, for a repeatable result.
    inplace : bool, optional
        Change this crystal instead of returning a new one. Default False.

    Returns
    -------
    Crystal
        The changed crystal (``self`` if ``inplace``).

    Notes
    -----
    Without ``atoms`` this is DISCUS's ``replace <old>,<new>,all,<fraction>``
    (``<site>`` instead of ``all`` with ``site``), random numbers from
    DISCUS's generator; it takes only atoms that fit DISCUS's global
    property selection. With ``atoms``, the candidates are drawn with
    NumPy's generator (seeded with ``seed``) and set through the C interface,
    following DISCUS's rules: an atom that becomes a vacancy loses the
    property NORMAL, one that stops being one gains it.

    A replaced atom of an isotropic type gets that type's B as its
    displacement tensor (DISCUS's ``replace`` alone leaves it the tensor of
    the atom it replaced, which :meth:`adps` and
    :meth:`thermal_displacements` use). An atom replaced by an
    anisotropic type keeps its old tensor.

    Examples
    --------
    >>> alloy = cr.replace("NI", "CU", fraction=0.25, seed=1)  # doctest: +SKIP
    >>> doped = cr.replace("NI", "PT", atoms=cr.select(present="external"))  # doctest: +SKIP
    """
    fraction = float(fraction)
    if not 0 < fraction <= 1:
        raise ValueError(f"fraction must be in (0, 1], not {fraction}")
    new = _name(new, "new")
    old = None if old is None else _name(old, "old")
    if old is None and atoms is None:
        raise ValueError("old=None needs atoms= to say which atoms to replace")
    if site is not None and atoms is not None:
        raise ValueError("give site or atoms, not both")
    if new == "VOID" and b_iso is not None:
        raise ValueError("a vacancy has no b_iso")

    def check_names():
        names, b = _type_numbers()
        if old is not None and old not in names[1:]:
            raise ValueError(f"no atoms named {old!r}; the crystal has "
                             f"{sorted(set(names[1:].tolist()))}")
        if b_iso is not None and new in names[1:] and \
                not np.any(np.abs(b[1:][names[1:] == new] - b_iso) < 1e-4):
            raise ValueError(f"{new!r} is already an atom type with B = "
                             f"{b[1:][names[1:] == new][0]:g}; leave out b_iso, or use "
                             "another name")
        return names

    if atoms is None:
        def change():
            s = session()
            names = check_names()
            ncat = s._c.cell()[3]
            if site is not None and not 0 <= site < ncat:
                raise ValueError(f"site must be 0 .. {ncat - 1} (atoms per unit cell)")
            where = "all" if site is None else str(int(site) + 1)
            if b_iso is not None and new not in names[1:]:
                # Make the new type with its B first, as 'replace <index>,<atom>,<B>'
                # does, on one atom that is then put back: the random replacement
                # below then finds the type and uses DISCUS's random numbers as
                # 'replace <old>,<new>,...' alone would.
                types = s._c.atoms()[1].astype(np.int32)
                first = int(np.flatnonzero(names[types] == old)[0])
                s.run(f"discus\n  replace {first + 1}, {new}, {_num(b_iso)}\nexit\n")
                s._c.clear_error()
                if not s._c.set_atom_types(types):
                    raise s._error("DISCUS refused the atom types", "")
            before = s._c.atoms()[1].astype(np.int32)
            s.run(f"discus\n  replace {old}, {new}, {where}, {fraction!r}\nexit\n")
            # DISCUS's replace leaves each atom its old displacement tensor; set
            # the replaced atoms again through the C interface, which gives an
            # atom of an isotropic type that type's B
            after = s._c.atoms()[1].astype(np.int32)
            if np.any(after != before):
                s._c.clear_error()
                if not (s._c.set_atom_types(before) and s._c.set_atom_types(after)):
                    raise s._error("DISCUS refused the atom types", "")
        return _edit(self, change, inplace=inplace, seed=seed)

    def change():
        s = session()
        names = check_names()
        mask = _atom_mask(self, atoms)
        types = s._c.atoms()[1].astype(np.int32)
        if old is not None:
            mask &= names[types] == old
        candidates = np.flatnonzero(mask)
        if fraction < 1:
            rng = np.random.default_rng(seed)
            candidates = candidates[rng.random(len(candidates)) < fraction]
        if len(candidates) == 0:
            return
        if new == "VOID":
            number = 0
        else:
            existing = np.flatnonzero(names == new)
            existing = existing[existing > 0]
            if b_iso is None and len(existing):
                number = int(existing[0])
            else:
                # DISCUS makes the type (name and B) as 'replace <index>,<atom>,<B>' does
                first = int(candidates[0])
                b = b_iso if b_iso is not None else _type_numbers()[1][types[first]]
                s.run(f"discus\n  replace {first + 1}, {new}, {_num(b)}\nexit\n")
                number = int(s._c.atoms()[1][first])
                s._c.clear_error()             # put that atom back; set below with the rest
                if not s._c.set_atom_types(types):
                    raise s._error("DISCUS refused the atom types", "")
        types[candidates] = number
        s._c.clear_error()
        if not s._c.set_atom_types(types):
            raise s._error("DISCUS refused the atom types", "")
    return _edit(self, change, inplace=inplace)


@_method
def remove(self, atoms=None, *, molecules=None, inplace: bool = False) -> Crystal:
    """Remove atoms or whole molecules: they become vacancies.

    Parameters
    ----------
    atoms : optional
        Atom names, a boolean mask (for example from :meth:`select`) or
        0-based indices.
    molecules : optional
        Instead of ``atoms``: molecules as 0-based indices into
        :meth:`molecules`, or a boolean mask over them.
    inplace : bool, optional
        Change this crystal instead of returning a new one. Default False.

    Returns
    -------
    Crystal
        The changed crystal (``self`` if ``inplace``).

    Notes
    -----
    As DISCUS's ``remove``: the atoms stay in the atom list as vacancies
    (type 0, ``"VOID"``) without the property NORMAL, so the atom count and
    the order of the atoms do not change; calculations ignore vacancies. A
    removed molecule also loses its molecule type.

    Examples
    --------
    >>> vacancies = cr.remove(np.random.default_rng(1).random(cr.natoms) < 0.05)  # doctest: +SKIP
    >>> no_water = cr.remove(molecules=cr.molecules()[0] == 2)  # doctest: +SKIP
    """
    if (atoms is None) == (molecules is None):
        raise ValueError("give atoms or molecules (one of them)")
    if atoms is not None:
        def change():
            s = session()
            mask = _atom_mask(self, atoms)
            types = s._c.atoms()[1].astype(np.int32)
            types[mask] = 0
            s._c.clear_error()
            if not s._c.set_atom_types(types):
                raise s._error("DISCUS refused the atom types", "")
        return _edit(self, change, inplace=inplace)

    def change():
        s = session()
        nmol = len(s._c.molecules()[0])
        arr = np.asarray(molecules)
        if arr.dtype == bool:
            if arr.shape != (nmol,):
                raise ValueError(f"a molecule mask needs one value per molecule ({nmol}), "
                                 f"not shape {arr.shape}")
            index = np.flatnonzero(arr)
        else:
            index = np.unique(arr.astype(int).reshape(-1)) if arr.size else np.zeros(0, int)
            if arr.size and not np.issubdtype(arr.dtype, np.integer):
                raise ValueError("molecules are 0-based indices or a boolean mask")
            if len(index) and (index.min() < 0 or index.max() >= nmol):
                raise IndexError(f"molecule index out of range for {nmol} molecules")
        if len(index) == 0:
            return
        # runs of consecutive molecules, one DISCUS command each (1-based)
        breaks = np.flatnonzero(np.diff(index) > 1)
        starts = np.concatenate([[index[0]], index[breaks + 1]]) + 1
        ends = np.concatenate([index[breaks], [index[-1]]]) + 1
        lines = "\n".join(f"  remove {a}, {b}, mole" for a, b in zip(starts, ends))
        s.run(f"discus\n{lines}\nexit\n")
    return _edit(self, change, inplace=inplace)


# ------------------------------------------------------------------ thermal
@_method
def thermal_displacements(self, *, seed: int | None = None, molecules: bool = False,
                          two_d: bool = False, inplace: bool = False) -> Crystal:
    """Displace the atoms at random according to their displacement parameters.

    DISCUS's ``ther``: a thermal snapshot, as used for diffuse scattering
    and for checking displacement models. Each atom moves by a Gaussian
    random vector with the mean square displacements of its own (possibly
    anisotropic, symmetry-rotated) displacement tensor.

    Parameters
    ----------
    seed : int, optional
        Seed the random numbers first, for a repeatable result.
    molecules : bool, optional
        Displace whole molecules as rigid bodies, by their molecule B
        (``ther mol``), instead of single atoms.
    two_d : bool, optional
        No displacement along an axis of only one unit cell (a 2D crystal;
        ``ther 2d``).
    inplace : bool, optional
        Change this crystal instead of returning a new one. Default False.

    Returns
    -------
    Crystal
        The displaced crystal (``self`` if ``inplace``).

    Notes
    -----
    The atom types keep their B and tensors, as in DISCUS: a Fourier or
    powder calculation then applies both the displacements and the
    Debye-Waller factor. Set B to 0 for the displaced crystal (for example
    by remaking it) when only the displacements should count.

    Examples
    --------
    >>> hot = cr.thermal_displacements(seed=7)  # doctest: +SKIP
    """
    mode = "2d" if two_d else "all"
    command = f"ther mol, {mode}" if molecules else f"ther {mode}"

    def change():
        session().run(f"discus\n  {command}\nexit\n")
    return _edit(self, change, inplace=inplace, seed=seed)


# ---------------------------------------------------------------- transform
@_method
def transform(self, matrix, origin=(0.0, 0.0, 0.0), *, inplace: bool = False) -> Crystal:
    """Describe the crystal in a new unit cell.

    DISCUS's ``transform`` menu: the same atoms in a new unit cell, given by
    the new base vectors in terms of the old ones. Distances and angles do
    not change; coordinates, lattice parameters and displacement
    parameters follow the new cell.

    Parameters
    ----------
    matrix : array_like, shape (3, 3)
        Rows: the new vectors a, b, c in units of the old a, b, c. For
        example the primitive cell of an fcc crystal is
        ``[[0, .5, .5], [.5, 0, .5], [.5, .5, 0]]``.
    origin : sequence of 3 float, optional
        The new origin in old fractional coordinates. Default (0, 0, 0).
    inplace : bool, optional
        Change this crystal instead of returning a new one. Default False.

    Returns
    -------
    Crystal
        The crystal in the new cell (``self`` if ``inplace``).

    Notes
    -----
    The space group becomes P1. DISCUS's ``tran`` keeps the old operations
    as additional generators; here they are dropped (``spacegroup P1``
    after the transformation), because the crystal could not be read back
    with them. No atoms are added or removed: a larger cell does not make a
    larger crystal. The crystal then counts as one unit cell.

    Examples
    --------
    >>> prim = cr.transform([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]])  # doctest: +SKIP
    >>> prim.lattice  # doctest: +SKIP
    (2.49, 2.49, 2.49, 60.0, 60.0, 60.0)
    """
    m = np.asarray(matrix, dtype=float)
    if m.shape != (3, 3):
        raise ValueError(f"matrix must be 3 x 3, not shape {m.shape}")
    if abs(np.linalg.det(m)) < 1e-8:
        raise ValueError("matrix is singular: the new vectors do not span a cell")
    o = _vector(origin, "origin")
    rows = "\n".join(f"    {word} " + ", ".join(_num(v) for v in row)
                     for word, row in zip(("anew", "bnew", "cnew"), m))

    def change():
        session().run("discus\n  tran\n    reset\n    sel all\n    incl all\n" + rows + "\n"
                      "    onew " + ", ".join(_num(v) for v in o) + "\n"
                      "    run\n  exit\n  spacegroup P1\nexit\n")
    return _edit(self, change, inplace=inplace)
