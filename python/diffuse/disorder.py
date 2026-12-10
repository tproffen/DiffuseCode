"""Disorder: occupancy and displacement correlations, and the average
structure.

DISCUS's ``chem`` menu does the work: a :class:`Neighbourhood` becomes ``set
vec`` / ``set neig`` commands, ``corr occ`` and ``corr disp`` compute the
correlations, ``aver`` the average structure, and the results come back
from ``res[]`` and the printed table. The functions here become methods of
:class:`~diffuse.crystal.Crystal`.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from ._session import session
from .crystal import Crystal, _ensure_loaded


def _method(func):
    setattr(Crystal, func.__name__, func)
    return func


def _num(v) -> str:
    return repr(float(v))


@dataclass(frozen=True)
class Neighbourhood:
    """Which pairs of atoms a correlation looks at (DISCUS's ``set neig``).

    Make one with :meth:`by_vectors` (pairs of sites, given by a vector in
    unit cells: exact, independent of the atoms' actual positions) or
    :meth:`by_distance` (pairs at a given distance).

    Attributes
    ----------
    kind : {"vectors", "distance"}
    vectors : tuple
        ``((site1, site2, (du, dv, dw)), ...)`` for ``"vectors"``.
    uvw, tolerance, angle_tolerance, symmetric
        The distance definition for ``"distance"``.
    direction : None, "all" or two vectors
        Displacement directions for :meth:`Crystal.displacement_correlations`.
    label : str
        Name used in tables and plots.
    """

    kind: str
    vectors: tuple = ()
    uvw: tuple | None = None
    tolerance: float = 0.1
    angle_tolerance: float | None = None
    symmetric: bool | None = None
    direction: object = "all"
    label: str = ""

    @classmethod
    def by_vectors(cls, *vectors, direction="all", label: str | None = None) -> Neighbourhood:
        """Pairs given by site and unit-cell vectors (``set vec`` + ``set
        neig, vec``).

        Parameters
        ----------
        *vectors : (site1, site2, (du, dv, dw))
            From an atom on site ``site1`` (1-based, the order of the
            unit cell, as ``atoms_per_cell`` counts) to the atom on site
            ``site2`` in the unit cell shifted by whole cells du, dv, dw.
            DISCUS also counts each vector backwards (from site2 to site1).
        direction : "all" or ((x1, y1, z1), (x2, y2, z2))
            Displacement directions (lattice units) for
            :meth:`Crystal.displacement_correlations`: the component along
            the first at the first atom, along the second at the second;
            ``"all"`` correlates the whole displacement vectors.
        label : str, optional
            Name in tables and plots. Default: the vectors.

        Examples
        --------
        >>> nn = dc.Neighbourhood.by_vectors((1, 1, (1, 0, 0)), (1, 1, (0, 1, 0)))  # doctest: +SKIP
        """
        if not vectors:
            raise ValueError("give at least one vector (site1, site2, (du, dv, dw))")
        out = []
        for v in vectors:
            try:
                s1, s2, d = v
                d = tuple(int(x) for x in d)
                if len(d) != 3 or int(s1) < 1 or int(s2) < 1 or any(
                        float(x) != int(float(x)) for x in v[2]):
                    raise ValueError
            except (TypeError, ValueError):
                raise ValueError(f"a vector is (site1, site2, (du, dv, dw)) with sites from 1 and "
                                 f"whole cells, not {v!r}") from None
            out.append((int(s1), int(s2), d))
        if label is None:
            label = "; ".join(f"{a}->{b} [{d[0]} {d[1]} {d[2]}]" for a, b, d in out)
        return cls("vectors", vectors=tuple(out), direction=_direction(direction), label=label)

    @classmethod
    def by_distance(cls, uvw, tolerance: float = 0.1, *, angle_tolerance: float | None = None,
                    symmetric: bool | None = None, direction="all",
                    label: str | None = None) -> Neighbourhood:
        """Pairs at the distance of a vector (``set neig, dis``).

        Parameters
        ----------
        uvw : three floats
            A vector in lattice units; its length is the distance.
        tolerance : float
            Allowed difference from that distance in Å (± tolerance/2).
            Pairs are chosen by their actual distance, so in a crystal with
            displacements the choice depends on them: use
            :meth:`by_vectors` for displacement correlations.
        angle_tolerance : float, optional
            Also require the direction of ``uvw`` within this angle
            (degrees).
        symmetric : bool, optional
            With ``angle_tolerance``: also the symmetry-equivalent
            directions (True) or only ``uvw`` itself (False, default).
        direction, label
            As for :meth:`by_vectors`.
        """
        uvw = tuple(float(x) for x in np.asarray(uvw, dtype=float).reshape(-1))
        if len(uvw) != 3:
            raise ValueError("uvw needs three values")
        if tolerance <= 0:
            raise ValueError("tolerance must be positive")
        if label is None:
            label = f"d [{uvw[0]:g} {uvw[1]:g} {uvw[2]:g}]"
        return cls("distance", uvw=uvw, tolerance=float(tolerance),
                   angle_tolerance=None if angle_tolerance is None else float(angle_tolerance),
                   symmetric=symmetric, direction=_direction(direction), label=label)


def _direction(direction):
    if isinstance(direction, str):
        if direction.lower() != "all":
            raise ValueError("direction is 'all' or two vectors")
        return "all"
    d = np.asarray(direction, dtype=float)
    if d.shape == (3,):
        d = np.stack([d, d])
    if d.shape != (2, 3):
        raise ValueError("direction is 'all', one vector or two vectors")
    return tuple(tuple(float(x) for x in row) for row in d)


def _as_list(neighbourhoods) -> list[Neighbourhood]:
    if isinstance(neighbourhoods, Neighbourhood):
        return [neighbourhoods]
    out = list(neighbourhoods)
    if not out or not all(isinstance(n, Neighbourhood) for n in out):
        raise TypeError("give a Neighbourhood or a list of them")
    return out


def _mode(periodic, quick) -> str:
    p = np.broadcast_to(np.asarray(periodic, dtype=bool), (3,))
    how = "quick" if quick else "exact"
    if p.any():
        return f"set mode, {how}, period, {''.join(a for a, on in zip('xyz', p) if on)}"
    return f"set mode, {how}, crystal"


def _setup(neighbourhoods: list[Neighbourhood], periodic, quick, ncatoms: int) -> str:
    lines = [_mode(periodic, quick), "set neig, rese", "set vec, rese"]
    iv = 0
    for ic, nb in enumerate(neighbourhoods, start=1):
        if nb.kind == "vectors":
            first = iv + 1
            for s1, s2, d in nb.vectors:
                if s1 > ncatoms or s2 > ncatoms:
                    raise ValueError(f"site {max(s1, s2)} does not exist: the crystal has "
                                     f"{ncatoms} atoms per unit cell")
                iv += 1
                lines.append(f"set vec, {iv}, {s1}, {s2}, {d[0]}, {d[1]}, {d[2]}")
            lines.append(f"set neig, number:{ic}, vec, " + ", ".join(str(k) for k in range(first, iv + 1)))
        else:
            cmd = f"set neig, number:{ic}, dis, " + ", ".join(_num(x) for x in nb.uvw) + \
                  f", {_num(nb.tolerance)}"
            if nb.angle_tolerance is not None:   # DISCUS reads the angle only together with sym/nosym
                cmd += f", {_num(nb.angle_tolerance)}, " + ("sym" if nb.symmetric else "nosym")
            lines.append(cmd)
        if nb.direction == "all":
            lines.append(f"set neig, number:{ic}, dir, all")
        else:
            (a, b) = nb.direction
            lines.append(f"set neig, number:{ic}, dir, " + ", ".join(_num(x) for x in (*a, *b)))
    return "\n".join("  " + line for line in lines)


def _type_name(crystal: Crystal, name) -> str:
    name = str(name).strip().upper()
    names = set(str(n) for n in crystal.atom_types()[0])
    if name not in names:
        raise ValueError(f"no atom type {name!r}; the crystal has {sorted(names)}")
    return name


def _run(crystal: Crystal, neighbourhoods, command: str, periodic, quick) -> tuple[str, np.ndarray]:
    nbs = _as_list(neighbourhoods)
    _ensure_loaded(crystal)
    s = session()
    ncatoms = s._c.cell()[3]
    macro = f"discus\nchem\n{_setup(nbs, periodic, quick, ncatoms)}\n  {command}\nexit\nexit\n"
    out = s.run(macro)
    n = int(round(s.value("res[0]")))
    res = np.array([s.value(f"res[{k}]") for k in range(1, n + 1)])
    return out, res


# ------------------------------------------------------------------ results
@dataclass(repr=False)
class OccupancyCorrelations:
    """Occupancy correlations (Warren-Cowley-type) of two atom types. See
    :meth:`Crystal.correlations`.

    For each neighbourhood, from the pairs of atoms of types A and B:
    ``alpha = (P_AA - theta^2) / (theta (1 - theta))`` with theta the
    fraction of A among those pairs' ends. alpha > 0: like neighbours
    preferred, 0: random, < 0: unlike neighbours preferred.

    Attributes
    ----------
    labels : list of str
        One per neighbourhood.
    alpha : numpy.ndarray
        The correlation; NaN where a neighbourhood has no pairs.
    p_aa, p_ab, p_bb : numpy.ndarray
        Fractions of AA, AB (+BA) and BB pairs (DISCUS prints them to
        0.01 %).
    pairs : numpy.ndarray of int
        Number of pairs counted.
    a, b : str
        The two atom types.
    neighbourhoods : list of Neighbourhood
    """

    labels: list
    alpha: np.ndarray
    p_aa: np.ndarray
    p_ab: np.ndarray
    p_bb: np.ndarray
    pairs: np.ndarray
    a: str
    b: str
    neighbourhoods: list = field(default_factory=list)
    settings: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        """``{label: alpha}``."""
        return {lab: float(v) for lab, v in zip(self.labels, self.alpha)}

    def __repr__(self) -> str:
        rows = "\n".join(f"  {lab:<28} {al:8.4f}   AA {aa:6.2%} AB {ab:6.2%} BB {bb:6.2%}  n = {n}"
                         for lab, al, aa, ab, bb, n in zip(self.labels, self.alpha, self.p_aa,
                                                           self.p_ab, self.p_bb, self.pairs))
        return f"OccupancyCorrelations {self.a}-{self.b}\n{rows}"

    def plot(self, ax=None, **kwargs):
        """Bar chart of alpha per neighbourhood."""
        return _bars(ax, self.labels, self.alpha, f"correlation {self.a}-{self.b}", **kwargs)


@dataclass(repr=False)
class DisplacementCorrelations:
    """Displacement correlations. See :meth:`Crystal.displacement_correlations`.

    For each neighbourhood: ``<x_i x_j> / sqrt(<x_i^2><x_j^2>)`` with x the
    displacement of an atom from its site's average position (component
    along the neighbourhood's directions, or the whole vectors for
    ``"all"``).

    Attributes
    ----------
    labels : list of str
    correlation : numpy.ndarray
    pairs : numpy.ndarray of int
    a, b : str
    neighbourhoods : list of Neighbourhood
    """

    labels: list
    correlation: np.ndarray
    pairs: np.ndarray
    a: str
    b: str
    neighbourhoods: list = field(default_factory=list)
    settings: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        """``{label: correlation}``."""
        return {lab: float(v) for lab, v in zip(self.labels, self.correlation)}

    def __repr__(self) -> str:
        rows = "\n".join(f"  {lab:<28} {c:8.4f}  n = {n}"
                         for lab, c, n in zip(self.labels, self.correlation, self.pairs))
        return f"DisplacementCorrelations {self.a}-{self.b}\n{rows}"

    def plot(self, ax=None, **kwargs):
        """Bar chart of the correlation per neighbourhood."""
        return _bars(ax, self.labels, self.correlation,
                     f"displacement correlation {self.a}-{self.b}", **kwargs)


def _bars(ax, labels, values, ylabel, **kwargs):
    import matplotlib.pyplot as plt
    if ax is None:
        _fig, ax = plt.subplots()
    x = np.arange(len(labels))
    ax.bar(x, values, **kwargs)
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=30, ha="right")
    ax.set_ylabel(ylabel)
    return ax


_OCC = re.compile(r"^\s+(\d+)\s+([\d.]+) %\s+([\d.]+) %\s+([\d.]+) %\s+(\d+)\s+(-?[\d.]+)\s*$", re.M)
_OCC_NONE = re.compile(r"^\s+(\d+)\s+No pairs in this neighborhood", re.M)
_DISP = re.compile(r"^\s+(\d+)\s+(?:all directions|(?:-?[\d.]+\s+){6})\s*(\d+)\s+(-?[\d.]+)\s*$", re.M)


@_method
def correlations(self, neighbourhoods, a, b, *, periodic=True,
                 quick: bool = True) -> OccupancyCorrelations:
    """Occupancy correlations between two atom types, as ``chem corr occ``.

    Parameters
    ----------
    neighbourhoods : Neighbourhood or list of Neighbourhood
        Which pairs to look at, one correlation each.
    a, b : str
        Two different atom types (names), for example ``"CU"`` and ``"AU"``.
    periodic : bool or three bools
        Periodic boundaries along a, b, c.
    quick : bool
        DISCUS's quick neighbour search.

    Returns
    -------
    OccupancyCorrelations

    Examples
    --------
    >>> nn = dc.Neighbourhood.by_distance((0.5, 0.5, 0))  # doctest: +SKIP
    >>> alloy.correlations([nn], "CU", "AU").alpha  # doctest: +SKIP
    """
    nbs = _as_list(neighbourhoods)
    a, b = _type_name(self, a), _type_name(self, b)
    if a == b:
        raise ValueError("occupancy correlations need two different atom types")
    out, res = _run(self, nbs, f"corr occ, {a}, {b}", periodic, quick)
    n = len(nbs)
    stats = np.full((n, 4), np.nan)
    for m in _OCC.finditer(out):
        ic = int(m.group(1)) - 1
        if 0 <= ic < n:
            stats[ic] = [float(m.group(k)) for k in (2, 3, 4, 5)]
    alpha = np.where(np.isnan(stats[:, 3]), np.nan, res[:n])
    pairs = np.nan_to_num(stats[:, 3]).astype(np.int64)
    return OccupancyCorrelations(labels=[nb.label for nb in nbs], alpha=alpha,
                                 p_aa=stats[:, 0] / 100, p_ab=stats[:, 1] / 100,
                                 p_bb=stats[:, 2] / 100, pairs=pairs, a=a, b=b,
                                 neighbourhoods=nbs,
                                 settings=dict(periodic=periodic, quick=quick))


@_method
def displacement_correlations(self, neighbourhoods, a="all", b="all", *, periodic=True,
                              quick: bool = True) -> DisplacementCorrelations:
    """Displacement correlations, as ``chem corr disp``.

    Displacements are measured from the average position of each site
    (DISCUS's ``chem aver``), so the crystal must keep the order of a
    supercell (as :func:`read_structure`, :func:`crystal_from_sites` and
    the editing methods do).

    Parameters
    ----------
    neighbourhoods : Neighbourhood or list of Neighbourhood
        Pairs and displacement directions (``direction=``). Prefer
        :meth:`Neighbourhood.by_vectors`: a distance criterion picks pairs
        by their displaced distance, which biases the result.
    a, b : str
        Atom types of the two ends, or ``"all"``.
    periodic, quick
        As for :meth:`correlations`.

    Returns
    -------
    DisplacementCorrelations
    """
    nbs = _as_list(neighbourhoods)
    a = "all" if str(a).lower() == "all" else _type_name(self, a)
    b = "all" if str(b).lower() == "all" else _type_name(self, b)
    out, res = _run(self, nbs, f"corr disp, {a}, {b}", periodic, quick)
    n = len(nbs)
    pairs = np.zeros(n, np.int64)
    for m in _DISP.finditer(out):
        ic = int(m.group(1)) - 1
        if 0 <= ic < n:
            pairs[ic] = int(m.group(2))
    return DisplacementCorrelations(labels=[nb.label for nb in nbs], correlation=res[:n],
                                    pairs=pairs, a=a, b=b, neighbourhoods=nbs,
                                    settings=dict(periodic=periodic, quick=quick))


# ---------------------------------------------------------- average structure
@dataclass(repr=False)
class AverageStructure:
    """The average unit cell of a crystal. See :meth:`Crystal.average_structure`.

    One row per site and atom type found on it (``"VOID"`` for vacancies).

    Attributes
    ----------
    site : numpy.ndarray of int
        Site in the unit cell (1-based).
    names : numpy.ndarray of str
        Atom type on that site.
    position : numpy.ndarray, shape (nrows, 3)
        Average fractional position within the unit cell.
    sigma : numpy.ndarray, shape (nrows, 3)
        Standard deviation of the positions along a, b, c (lattice units).
    occupancy : numpy.ndarray
        Fraction of the unit cells in which the type occupies the site.
    per_type : bool
        True: averaged per type (``aver ind``); False: one position per
        site for all types on it (``aver``).
    crystal : Crystal
    """

    site: np.ndarray
    names: np.ndarray
    position: np.ndarray
    sigma: np.ndarray
    occupancy: np.ndarray
    per_type: bool
    crystal: Crystal | None = None

    def __len__(self) -> int:
        return len(self.site)

    def __repr__(self) -> str:
        rows = "\n".join(
            f"  {s:4d} {n:<5} " + " ".join(f"{x:8.4f}" for x in p) + "  ± " +
            " ".join(f"{x:.4f}" for x in sg) + f"  occ {o:.4f}"
            for s, n, p, sg, o in zip(self.site, self.names, self.position, self.sigma,
                                      self.occupancy))
        return f"AverageStructure ({'per type' if self.per_type else 'per site'})\n{rows}"

    def u_iso(self) -> np.ndarray:
        """Isotropic mean square displacement in Å^2 from the sigmas: the
        mean over a, b, c of (sigma * lattice parameter)^2 (exact for
        orthogonal axes)."""
        abc = np.asarray(self.crystal.lattice[:3])
        return np.mean((self.sigma * abc) ** 2, axis=1)

    def to_crystal(self, *, b_iso: str | float = "sigma", supercell=(1, 1, 1)) -> Crystal:
        """The average unit cell as a crystal (vacancies left out).

        Parameters
        ----------
        b_iso : "sigma" or float
            ``"sigma"``: B = 8 pi^2 :meth:`u_iso` from the spread of the
            positions (static and thermal displacements); a number: that B
            for every atom.
        supercell : three ints
            Repeat the average cell this many times along a, b, c.

        Returns
        -------
        Crystal
            Atoms with the average positions and the occupancies; the space
            group is recorded, not applied.
        """
        from .crystal import make_crystal
        keep = self.names != "VOID"
        if b_iso == "sigma":
            b = 8 * np.pi ** 2 * self.u_iso()[keep]
        else:
            b = np.full(keep.sum(), float(b_iso))
        n = tuple(int(k) for k in supercell)
        if len(n) != 3 or min(n) < 1:
            raise ValueError("supercell needs three positive integers")
        cells = np.array([(x, y, z) for z in range(n[2]) for y in range(n[1])
                          for x in range(n[0])], float)
        pos = (cells[:, None, :] + self.position[keep][None, :, :]).reshape(-1, 3)
        reps = len(cells)
        return make_crystal(self.crystal.lattice, np.tile(self.names[keep], reps), pos,
                            space_group=self.crystal.space_group, b_iso=np.tile(b, reps),
                            occupancy=np.tile(self.occupancy[keep], reps), cells=n)

    def plot(self, ax=None, **kwargs):
        """Occupancy of each site by each type, as stacked bars."""
        import matplotlib.pyplot as plt
        if ax is None:
            _fig, ax = plt.subplots()
        sites = sorted(set(self.site.tolist()))
        bottom = np.zeros(len(sites))
        for name in dict.fromkeys(self.names.tolist()):
            occ = np.array([self.occupancy[(self.site == s) & (self.names == name)].sum()
                            for s in sites])
            ax.bar([str(s) for s in sites], occ, bottom=bottom, label=name, **kwargs)
            bottom += occ
        ax.set_xlabel("site")
        ax.set_ylabel("occupancy")
        ax.legend()
        return ax


@_method
def average_structure(self, *, per_type: bool = False) -> AverageStructure:
    """The average unit cell of a (disordered) supercell, as ``chem aver``.

    For every site of the unit cell: the average position over all unit
    cells, its standard deviation and the occupancy of each atom type.

    Parameters
    ----------
    per_type : bool
        False (``aver``): one average position per site for all atoms on
        it. True (``aver ind``): a separate position for each atom type on
        a site.

    Returns
    -------
    AverageStructure

    Notes
    -----
    The crystal must keep the order of a supercell (unit cell after unit
    cell, as :func:`read_structure`, :func:`crystal_from_sites` and the
    editing methods leave it); DISCUS ignores atoms appended beyond it.

    Examples
    --------
    >>> av = alloy.average_structure()  # doctest: +SKIP
    >>> av.to_crystal()  # doctest: +SKIP
    """
    _ensure_loaded(self)
    s = session()
    s.run(f"discus\nchem\n  aver {'ind' if per_type else 'one'}\nexit\nexit\n")
    n = int(round(s.value("res[0]")))
    res = np.array([s.value(f"res[{k}]") for k in range(1, n + 1)]).reshape(-1, 9)
    type_names = s._c.atom_types()[0]
    return AverageStructure(site=res[:, 0].round().astype(np.int64),
                            names=type_names[res[:, 1].round().astype(np.int64)],
                            position=res[:, 2:5], sigma=res[:, 5:8], occupancy=res[:, 8],
                            per_type=per_type, crystal=self)
