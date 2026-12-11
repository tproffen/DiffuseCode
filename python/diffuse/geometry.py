"""Geometry in the crystal's metric: metric tensors, the reciprocal lattice,
vectors in direct and reciprocal space, atoms around a point, and the
space-group symmetry of a position.

The vector maths is NumPy, with the same conventions as DISCUS's commands
``d2r``, ``r2d``, ``vprod`` and ``project`` (``discus/prog/metric.f90``):
vectors are given by their components along the direct lattice vectors
(``"d"``, fractional coordinates, as ``[u v w]``) or along the reciprocal
lattice vectors (``"r"``, as ``(h k l)``); the reciprocal lattice has no
factor 2π. The space-group operations and the site symmetry come from
DISCUS itself (``wyckoff``), in DISCUS's setting of the space group.

The functions here become methods of :class:`~diffuse.crystal.Crystal`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from typing import NamedTuple

import numpy as np

from ._session import session
from .crystal import Crystal, _cells_now, _ensure_loaded


def _method(func):
    setattr(Crystal, func.__name__, func)
    return func


def _vectors(v, what: str = "vector") -> np.ndarray:
    a = np.asarray(v, dtype=float)
    if a.shape[-1:] != (3,):
        raise ValueError(f"{what} must have 3 components (shape (3,) or (n, 3)), not shape {a.shape}")
    return a


_SPACE = {"d": "d", "direct": "d", "r": "r", "reciprocal": "r"}


def _space(flag: str, n: int) -> str:
    """'direct' / 'reciprocal' (all n vectors) or a string of n letters d / r."""
    key = str(flag).strip().lower()
    if key in ("direct", "reciprocal"):
        return _SPACE[key] * n
    if len(key) != n or set(key) - {"d", "r"}:
        raise ValueError(f"space must be 'direct', 'reciprocal' or {n} letters 'd' / 'r', "
                         f"not {flag!r}")
    return key


# ------------------------------------------------------------------ metric
@_method
def metric_tensor(self) -> np.ndarray:
    """The direct metric tensor G, shape (3, 3), in Å².

    ``G[i, j] = a_i · a_j``; DISCUS's ``cr_gten``. The squared length of a
    vector ``u`` in fractional components is ``u @ G @ u``.

    See Also
    --------
    reciprocal_metric_tensor, to_reciprocal
    """
    a, b, c, al, be, ga = self.lattice
    ca, cb, cg = np.cos(np.radians([al, be, ga]))
    return np.array([[a * a, a * b * cg, a * c * cb],
                     [a * b * cg, b * b, b * c * ca],
                     [a * c * cb, b * c * ca, c * c]])


@_method
def reciprocal_metric_tensor(self) -> np.ndarray:
    """The reciprocal metric tensor G* = G⁻¹, shape (3, 3), in Å⁻²
    (DISCUS's ``cr_rten``; no factor 2π)."""
    return np.linalg.inv(self.metric_tensor())


@_method
def reciprocal_lattice(self) -> tuple[float, float, float, float, float, float]:
    """The reciprocal lattice parameters a*, b*, c* (Å⁻¹, no factor 2π)
    and α*, β*, γ* (degrees), DISCUS's ``cr_ar`` and ``cr_wrez``."""
    r = self.reciprocal_metric_tensor()
    lengths = np.sqrt(np.diag(r))
    cosines = [r[1, 2] / (lengths[1] * lengths[2]), r[0, 2] / (lengths[0] * lengths[2]),
               r[0, 1] / (lengths[0] * lengths[1])]
    angles = np.degrees(np.arccos(np.clip(cosines, -1.0, 1.0)))
    return tuple(float(x) for x in (*lengths, *angles))


@_method
def reciprocal_vectors(self) -> np.ndarray:
    """The reciprocal lattice vectors a*, b*, c* as rows, Cartesian, in Å⁻¹
    (no factor 2π), shape (3, 3).

    In the orientation of :meth:`lattice_vectors`, so that
    ``lattice_vectors() @ reciprocal_vectors().T`` is the unit matrix.
    """
    return np.linalg.inv(self.lattice_vectors()).T


# ----------------------------------------------------------------- vectors
@_method
def to_reciprocal(self, v) -> np.ndarray:
    """Components of a direct-space vector along the reciprocal axes
    (DISCUS's ``d2r``): ``G @ v``.

    Parameters
    ----------
    v : array_like, shape (3,) or (n, 3)
        Direct-space vector(s) in fractional components [u v w].

    Returns
    -------
    numpy.ndarray
        The same vector(s) as reciprocal-space components (h k l).
        (``d2r`` also returns this vector divided by ``|u| |h|``; divide
        by ``length(v) * length(h, "reciprocal")`` for that.)

    Examples
    --------
    >>> cr.to_reciprocal([0, 0, 1])  # doctest: +SKIP
    array([ 0.     ,  0.     , 90.516...])
    """
    return _vectors(v) @ self.metric_tensor()


@_method
def to_direct(self, h) -> np.ndarray:
    """Components of a reciprocal-space vector along the direct axes
    (DISCUS's ``r2d``): ``G* @ h``. The inverse of :meth:`to_reciprocal`."""
    return _vectors(h) @ self.reciprocal_metric_tensor()


def _tensor(crystal: Crystal, flag: str) -> np.ndarray:
    return crystal.metric_tensor() if flag == "d" else crystal.reciprocal_metric_tensor()


@_method
def length(self, v, space: str = "direct") -> np.ndarray | float:
    """Length of vector(s): Å for direct-space components, Å⁻¹ (no 2π) for
    reciprocal-space ones.

    Parameters
    ----------
    v : array_like, shape (3,) or (n, 3)
    space : {"direct", "reciprocal"}
    """
    v = _vectors(v)
    g = _tensor(self, _space(space, 1))
    out = np.sqrt(np.einsum("...i,ij,...j->...", v, g, v))
    return float(out) if out.ndim == 0 else out


@_method
def angle(self, u, v, space: str = "direct") -> np.ndarray | float:
    """Angle between vectors in degrees, both in the same space.

    Parameters
    ----------
    u, v : array_like, shape (3,) or (n, 3)
    space : {"direct", "reciprocal"}
    """
    u, v = _vectors(u), _vectors(v)
    g = _tensor(self, _space(space, 1))
    uv = np.einsum("...i,ij,...j->...", u, g, v)
    uu = np.einsum("...i,ij,...j->...", u, g, u)
    vv = np.einsum("...i,ij,...j->...", v, g, v)
    if np.any(uu == 0) or np.any(vv == 0):
        raise ValueError("a vector of length zero has no angle")
    out = np.degrees(np.arccos(np.clip(uv / np.sqrt(uu * vv), -1.0, 1.0)))
    return float(out) if out.ndim == 0 else out


@_method
def cross(self, u, v, space: str = "ddd") -> np.ndarray:
    """The vector product u × v in the crystal's metric (DISCUS's
    ``vprod``).

    Parameters
    ----------
    u, v : array_like, shape (3,) or (n, 3)
    space : str
        Three letters ``d`` (direct) or ``r`` (reciprocal): the space of u,
        of v and of the result, as in ``vprod u, v, ddr``. ``"direct"`` or
        ``"reciprocal"`` set all three.

    Returns
    -------
    numpy.ndarray
        u × v, whose length is the area of the parallelogram spanned by u
        and v (for direct u and v, in Å²) and which is normal to both.

    Examples
    --------
    The normal of the (a, b) plane, as direct-space components:

    >>> cr.cross([1, 0, 0], [0, 1, 0])  # doctest: +SKIP
    """
    flags = _space(space, 3)
    u, v = _vectors(u), _vectors(v)
    g, r = self.metric_tensor(), self.reciprocal_metric_tensor()
    if flags[0] == "r":
        u = u @ r
    if flags[1] == "r":
        v = v @ r
    w = np.sqrt(abs(np.linalg.det(g))) * np.cross(u, v) @ r   # direct components
    return w @ g if flags[2] == "r" else w


class Projection(NamedTuple):
    """Result of :meth:`Crystal.project`."""

    parallel: np.ndarray
    """The part of u along v."""
    perpendicular: np.ndarray
    """The part of u in the plane normal to v."""
    angle: float | np.ndarray
    """The angle between u and v in degrees."""


@_method
def project(self, u, v, space: str = "dddd") -> Projection:
    """Project u onto the vector v and onto the plane normal to v (DISCUS's
    ``project``).

    Parameters
    ----------
    u, v : array_like, shape (3,) or (n, 3)
    space : str
        Four letters ``d`` / ``r``: the space of u, of v, of the parallel
        part and of the perpendicular part, as in ``project u, v, dddr``.
        ``"direct"`` or ``"reciprocal"`` set all four.

    Returns
    -------
    Projection
        ``(parallel, perpendicular, angle)``; ``parallel + perpendicular``
        is u (in direct space).

    Notes
    -----
    DISCUS's ``project`` command returns a wrong parallel part
    (``v / (u·v) / (v·v)`` instead of ``v (u·v) / (v·v)``, ``metric.f90``);
    its perpendicular part and angle agree with this method.
    """
    flags = _space(space, 4)
    u, v = _vectors(u), _vectors(v)
    g, r = self.metric_tensor(), self.reciprocal_metric_tensor()
    if flags[0] == "r":
        u = u @ r
    if flags[1] == "r":
        v = v @ r
    uv = np.einsum("...i,ij,...j->...", u, g, v)
    uu = np.einsum("...i,ij,...j->...", u, g, u)
    vv = np.einsum("...i,ij,...j->...", v, g, v)
    if np.any(vv == 0) or np.any(uu == 0):
        raise ValueError("cannot project with a vector of length zero")
    par = v * (uv / vv)[..., None]
    perp = u - par
    ang = np.degrees(np.arccos(np.clip(uv / np.sqrt(uu * vv), -1.0, 1.0)))
    if flags[2] == "r":
        par = par @ g
    if flags[3] == "r":
        perp = perp @ g
    return Projection(par, perp, float(ang) if np.ndim(ang) == 0 else ang)


# ------------------------------------------------------------ atoms nearby
@dataclass(repr=False)
class FoundAtoms:
    """Atoms around a point. See :meth:`Crystal.find_atoms`.

    One row per atom found, sorted by distance (as DISCUS's ``find env``).
    With periodic boundaries and a large radius, one atom can be found
    more than once, as different periodic images.

    Attributes
    ----------
    index : numpy.ndarray of int
        0-based indices into :meth:`Crystal.atoms`.
    names : numpy.ndarray of str
        Atom names.
    distance : numpy.ndarray of float
        Distance from the centre in Å.
    position : numpy.ndarray of float, shape (n, 3)
        Fractional position of the image found (the atom's position plus a
        multiple of the crystal's size along periodic directions).
    vector : numpy.ndarray of float, shape (n, 3)
        From the centre to the atom, Cartesian, in Å, in the orientation of
        :meth:`Crystal.lattice_vectors`.
    center : numpy.ndarray
        The centre, fractional.
    settings : dict
    """

    index: np.ndarray
    names: np.ndarray
    distance: np.ndarray
    position: np.ndarray
    vector: np.ndarray
    center: np.ndarray
    settings: dict = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.index)

    def __repr__(self) -> str:
        c = ", ".join(f"{x:g}" for x in self.center)
        return (f"FoundAtoms({len(self)} atoms around ({c}), "
                f"{self.settings['rmin']:g} <= d <= {self.settings['rmax']:g} Å)")

    def counts(self) -> dict:
        """Number of atoms found per name."""
        names, n = np.unique(self.names, return_counts=True)
        return {str(k): int(v) for k, v in zip(names, n)}


@_method
def find_atoms(self, center, rmax: float, rmin: float = 0.0, *, atoms=None,
               periodic=True) -> FoundAtoms:
    """Atoms within a distance range of a point (DISCUS's ``find env``).

    Parameters
    ----------
    center : array_like, shape (3,)
        The point, in fractional coordinates of the crystal (as
        :meth:`positions`, so for a supercell running over its whole size).
    rmax, rmin : float
        Distance range in Å, ``rmin <= d <= rmax``. With ``rmin = 0`` an
        atom at the centre itself is found at distance 0.
    atoms : str, list of str, boolean mask or indices, optional
        Which atoms to look for (names such as ``"O2-"``, a mask over the
        atoms, or 0-based indices). Default: every atom; vacancies are never
        included.
    periodic : bool or three bools
        Periodic boundaries along a, b, c, over the size of the crystal (the
        supercell). Use False for a nanoparticle or another finite crystal.

    Returns
    -------
    FoundAtoms

    Examples
    --------
    The oxygen octahedron around the titanium atom at the origin:

    >>> found = cr.find_atoms((0, 0, 0), rmax=2.1, atoms="O2-")  # doctest: +SKIP
    >>> found.distance  # doctest: +SKIP
    """
    from .chem import _mask, _types
    if not 0 <= rmin <= rmax or rmax <= 0:
        raise ValueError("need 0 <= rmin <= rmax and rmax > 0")
    c = _vectors(center, "center")
    if c.shape != (3,):
        raise ValueError("center must be one point, shape (3,)")
    types, type_names = _types(self)
    mask = _mask(self, atoms, types)
    _ensure_loaded(self)
    size = np.array(_cells_now(), dtype=float)
    per = np.broadcast_to(np.asarray(periodic, dtype=bool), (3,))
    xyz = self.positions()
    g = self.metric_tensor()
    idx = np.flatnonzero(mask)
    d0 = xyz[idx] - c
    # periodic: start from the nearest image, then try neighbouring images
    # far enough to reach rmax (plane spacing of the crystal 1/|a*| per cell)
    rlen = np.sqrt(np.diag(np.linalg.inv(g)))
    reach = np.where(per, np.ceil(rmax * rlen / size).astype(int), 0)
    d0 = np.where(per, d0 - size * np.round(d0 / size), d0)
    found_i, found_d = [], []
    for sx in range(-reach[0], reach[0] + 1):
        for sy in range(-reach[1], reach[1] + 1):
            for sz in range(-reach[2], reach[2] + 1):
                d = d0 + size * np.array([sx, sy, sz])
                dist = np.sqrt(np.einsum("ni,ij,nj->n", d, g, d))
                ok = (dist >= rmin) & (dist <= rmax)
                found_i.append(np.flatnonzero(ok))
                found_d.append(d[ok])
    k = np.concatenate(found_i)
    dvec = np.concatenate(found_d) if found_d else np.zeros((0, 3))
    dist = np.sqrt(np.einsum("ni,ij,nj->n", dvec, g, dvec))
    order = np.lexsort((idx[k], dist))
    k, dvec, dist = k[order], dvec[order], dist[order]
    index = idx[k]
    return FoundAtoms(index=index, names=type_names[types[index]], distance=dist,
                      position=c + dvec, vector=dvec @ self.lattice_vectors(), center=c,
                      settings=dict(rmin=float(rmin), rmax=float(rmax), atoms=atoms,
                                    periodic=tuple(bool(p) for p in per)))


# ---------------------------------------------------------------- symmetry
def _fraction(x: float) -> str:
    f = Fraction(x).limit_denominator(24)
    return str(f) if abs(float(f) - x) < 1e-6 else f"{x:g}"


def operation_xyz(matrix) -> str:
    """A 4×4 (or 3×4) symmetry operation as text, such as ``"-y, x+1/2, z"``."""
    m = np.asarray(matrix, dtype=float)
    out = []
    for row in m[:3]:
        terms = ""
        for coef, axis in zip(row[:3], "xyz"):
            if abs(coef) < 1e-8:
                continue
            sign = "-" if coef < 0 else "+"
            mag = "" if abs(abs(coef) - 1) < 1e-8 else _fraction(abs(coef))
            terms += f"{sign}{mag}{axis}"
        t = row[3]
        if abs(t) > 1e-8:
            terms += ("-" if t < 0 else "+") + _fraction(abs(t))
        terms = terms.lstrip("+") or "0"
        out.append(terms)
    return ", ".join(out)


@_method
def symmetry_operations(self, *, as_text: bool = False):
    """The space-group operations DISCUS uses for this crystal.

    In DISCUS's setting and order (centring translations included; the
    first is the identity), as it applies them to build a crystal from its
    sites.

    Parameters
    ----------
    as_text : bool
        Return text such as ``"-y, x+1/2, z"`` instead of matrices.

    Returns
    -------
    numpy.ndarray, shape (n, 4, 4), or list of str
        Augmented matrices acting on fractional ``(x, y, z, 1)``.
    """
    _ensure_loaded(self)
    mats = session()._c.symmetry()
    return [operation_xyz(m) for m in mats] if as_text else mats


@dataclass(repr=False)
class SiteSymmetry:
    """The symmetry of a position. See :meth:`Crystal.site_symmetry`.

    Attributes
    ----------
    position : numpy.ndarray
        The position looked at (moved into the first unit cell, unless
        ``first_cell=False``).
    multiplicity : int
        Number of equivalent positions in the unit cell (the Wyckoff
        multiplicity).
    group_order : int
        Number of operations of the space group in the unit cell (the
        multiplicity of a general position).
    point_group : str
        The site-symmetry point group, as DISCUS names it (``"-4 2 m"``);
        ``"UNKNOWN"`` if DISCUS cannot name it.
    operations : numpy.ndarray of int
        0-based indices into :meth:`Crystal.symmetry_operations` of the
        operations that keep the position (DISCUS's numbers minus 1).
    matrices : numpy.ndarray, shape (n, 4, 4)
        Those operations, with the lattice translation added that brings
        the image back onto the position.
    lattice_translation : numpy.ndarray of bool
        True for operations that needed such a translation.
    fixed : tuple of str
        DISCUS's description of the special position, such as
        ``("0", "0", "z")``; ``("x", "y", "z")`` for a general position.
    """

    position: np.ndarray
    multiplicity: int
    group_order: int
    point_group: str
    operations: np.ndarray
    matrices: np.ndarray
    lattice_translation: np.ndarray
    fixed: tuple

    @property
    def special(self) -> bool:
        """True on a special position (more than the identity keeps it)."""
        return len(self.operations) > 1

    def operations_xyz(self) -> list[str]:
        """The operations of the site's group as text."""
        return [operation_xyz(m) for m in self.matrices]

    def __repr__(self) -> str:
        p = ", ".join(f"{x:g}" for x in self.position)
        kind = "special" if self.special else "general"
        return (f"SiteSymmetry(({p}), {kind}, multiplicity {self.multiplicity} of "
                f"{self.group_order}, point group '{self.point_group}', "
                f"position ({', '.join(self.fixed)}))")


@_method
def site_symmetry(self, position, *, first_cell: bool = True) -> SiteSymmetry:
    """The site symmetry of a position, found by DISCUS (``wyckoff``).

    Every operation of the space group that maps the position onto itself,
    up to a lattice translation; the multiplicity and the point group of
    the site.

    Parameters
    ----------
    position : array_like, shape (3,)
        Fractional coordinates.
    first_cell : bool
        Move the position into the first unit cell first (``wyckoff ...,
        first:yes``).

    Returns
    -------
    SiteSymmetry

    Examples
    --------
    >>> cr.site_symmetry((0, 0, 0.2081))  # doctest: +SKIP
    SiteSymmetry((0, 0, 0.2081), special, multiplicity 8 of 32, point group 'm m 2', ...)
    """
    p = _vectors(position, "position")
    if p.shape != (3,):
        raise ValueError("position must be one point, shape (3,)")
    _ensure_loaded(self)
    s = session()
    s._c.clear_error()
    r = s._c.site_symmetry(p, first_cell)
    if r is None:
        raise s._error("DISCUS could not find the site symmetry", "")
    fixed = tuple(t.lstrip("+") or "0" for t in r["fixed"])
    return SiteSymmetry(position=r["position"], multiplicity=r["multiplicity"],
                        group_order=r["group_order"], point_group=" ".join(r["point_group"].split()),
                        operations=r["operations"].astype(np.int64) - 1, matrices=r["matrices"],
                        lattice_translation=r["extra"], fixed=fixed)
