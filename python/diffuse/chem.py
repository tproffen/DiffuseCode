"""Analysing a crystal: neighbours, coordination, bond lengths, bond angles
and bond-valence sums.

The neighbours come from DISCUS's own search (``do_find_env``, the routine
behind ``chem env``, ``blen``, ``bang`` and ``bval``) through the C
interface, for the whole crystal at once; everything else is NumPy on those
pairs. Bond lengths and angles use DISCUS's grouping and histogram bins, so
they agree with ``chem blen`` and ``chem bang``. Bond-valence parameters
come from the IUCr table ``bvparm2020.cif`` (I. D. Brown), shipped with the
package.

The functions here become methods of :class:`~diffuse.crystal.Crystal`.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np

from ._session import session
from .crystal import Crystal, _atom_mask, _element, _ensure_loaded


def _method(func):
    setattr(Crystal, func.__name__, func)
    return func


def _periodic(periodic) -> np.ndarray:
    p = np.broadcast_to(np.asarray(periodic, dtype=bool), (3,))
    return p.astype(np.int32)


def _types(crystal: Crystal) -> tuple[np.ndarray, np.ndarray]:
    """Type number of every atom (0 = vacancy) and the type names 0..ntypes,
    as DISCUS holds them now."""
    _ensure_loaded(crystal)
    core = session()._c
    _pos, types, _prop, _mole = core.atoms()
    names = core.atom_types()[0]
    return types.astype(np.int64), names


def _mask(crystal: Crystal, atoms, types: np.ndarray) -> np.ndarray:
    """Atoms given as names, mask or indices; default every atom that is not
    a vacancy."""
    if atoms is None:
        return types > 0
    return _atom_mask(crystal, atoms) & (types > 0)


# --------------------------------------------------------------------- results
@dataclass(repr=False)
class _PairTable:
    """Statistics per group (pair of atom names): mean, standard deviation
    (of the values, not of the mean), minimum, maximum and number."""

    groups: list
    mean: np.ndarray
    sigma: np.ndarray
    min: np.ndarray
    max: np.ndarray
    count: np.ndarray

    def as_dict(self) -> dict:
        """``{group: (mean, sigma, min, max, count)}``."""
        return {g: (float(m), float(s), float(lo), float(hi), int(n))
                for g, m, s, lo, hi, n in zip(self.groups, self.mean, self.sigma,
                                              self.min, self.max, self.count)}

    def _rows(self, unit: str) -> str:
        lines = []
        for g, m, s, lo, hi, n in zip(self.groups, self.mean, self.sigma, self.min,
                                      self.max, self.count):
            lines.append(f"  {'-'.join(g):<16} {m:9.4f} ± {s:7.4f} {unit}  "
                         f"(min {lo:.4f}, max {hi:.4f}, n = {n})")
        return "\n".join(lines)


def _group_stats(keys: np.ndarray, values: np.ndarray, labels) -> _PairTable:
    """Statistics of ``values`` per row of ``keys`` (integer pairs or
    triples), groups in sorted key order."""
    if len(values) == 0:
        return _PairTable([], *(np.zeros(0) for _ in range(4)), np.zeros(0, np.int64))
    uniq, inv = np.unique(keys, axis=0, return_inverse=True)
    inv = inv.reshape(-1)
    n = np.bincount(inv)
    s1 = np.bincount(inv, values)
    s2 = np.bincount(inv, values * values)
    mean = s1 / n
    var = s2 / n - mean ** 2
    sigma = np.sqrt(np.where(var > 0, var, 0.0))
    lo = np.full(len(uniq), np.inf)
    hi = np.full(len(uniq), -np.inf)
    np.minimum.at(lo, inv, values)
    np.maximum.at(hi, inv, values)
    groups = [tuple(str(labels[k]) for k in row) for row in uniq]
    return _PairTable(groups, mean, sigma, lo, hi, n)


def _histogram(values: np.ndarray, lo: float, hi: float, bins: int) -> tuple[np.ndarray, np.ndarray]:
    """DISCUS's binning (``chem blen``/``bang``): bin k (from 0) holds
    lo + k*w <= v < lo + (k+1)*w with w = (hi-lo)/bins; x is the bin's lower
    edge."""
    k = ((values - lo) * bins / (hi - lo)).astype(np.int64)
    k = k[(k >= 0) & (k < bins)]
    return lo + (hi - lo) * np.arange(bins) / bins, np.bincount(k, minlength=bins)


@dataclass(repr=False)
class Neighbours:
    """Neighbour pairs of a crystal. See :meth:`Crystal.neighbours`.

    One row per pair (centre, neighbour); a pair of atoms that are both
    centres and neighbours appears twice, once from each side.

    Attributes
    ----------
    i, j : numpy.ndarray of int
        Centre and neighbour, as 0-based indices into :meth:`Crystal.atoms`.
    distance : numpy.ndarray of float
        Distance in Å.
    vector : numpy.ndarray of float, shape (npairs, 3)
        From the centre to the neighbour (the periodic image DISCUS found),
        Cartesian, in Å, in the orientation of :meth:`Crystal.lattice_vectors`.
    center_names, neighbour_names : numpy.ndarray of str
        Atom names of centre and neighbour.
    settings : dict
        The arguments of the search.
    crystal : Crystal
    """

    i: np.ndarray
    j: np.ndarray
    distance: np.ndarray
    vector: np.ndarray
    center_names: np.ndarray
    neighbour_names: np.ndarray
    settings: dict = field(default_factory=dict)
    crystal: Crystal | None = None
    _types: np.ndarray | None = None          # type numbers of all atoms
    _type_names: np.ndarray | None = None     # names of types 0..ntypes
    _centers: np.ndarray | None = None        # mask of the centres searched
    _neighbour_mask: np.ndarray | None = None # mask of the atoms that count as neighbours

    def __len__(self) -> int:
        return len(self.i)

    def __repr__(self) -> str:
        return (f"Neighbours({len(self)} pairs, {int(self._centers.sum())} centres, "
                f"{self.settings['rmin']:g} <= d <= {self.settings['rmax']:g} Å)")

    def counts(self) -> np.ndarray:
        """Number of neighbours of every atom, shape (natoms,); atoms that
        were not centres have -1."""
        n = np.bincount(self.i, minlength=len(self._types))
        return np.where(self._centers, n, -1)

    def coordination(self) -> Coordination:
        """Coordination numbers per centre atom and their distribution per
        pair of atom names. See :class:`Coordination`."""
        types, names = self._types, self._type_names
        centers = np.flatnonzero(self._centers)
        ntypes = len(names)
        # per centre: number of neighbours of each type
        per = np.zeros((len(types), ntypes), np.int64)
        np.add.at(per, (self.i, types[self.j]), 1)
        present = sorted(set(types[centers].tolist()))
        wanted = sorted(set(types[self._neighbour_mask].tolist()))
        rows, mean, sigma, dist = [], [], [], []
        maxcn = int(per.max()) if per.size else 0
        for ct in present:
            sel = centers[types[centers] == ct]
            for nt in wanted:
                cn = per[sel, nt]
                rows.append((str(names[ct]), str(names[nt])))
                mean.append(cn.mean())
                sigma.append(cn.std())
                dist.append(np.bincount(cn, minlength=maxcn + 1)[:maxcn + 1] / len(cn))
            cn = per[sel].sum(axis=1)                     # all neighbour types
            rows.append((str(names[ct]), "all"))
            mean.append(cn.mean())
            sigma.append(cn.std())
            dist.append(np.bincount(cn, minlength=maxcn + 1)[:maxcn + 1] / len(cn))
        return Coordination(atoms=centers, number=per[centers].sum(axis=1),
                            center_names=names[types[centers]], groups=rows,
                            mean=np.array(mean), sigma=np.array(sigma),
                            fractions=np.array(dist).reshape(len(rows), maxcn + 1),
                            settings=dict(self.settings), crystal=self.crystal)

    def plot(self, ax=None, *, bins: int = 200, **kwargs):
        """Histogram of the distances, one per pair of atom names."""
        import matplotlib.pyplot as plt
        if ax is None:
            _fig, ax = plt.subplots()
        lo, hi = self.settings["rmin"], self.settings["rmax"]
        pairs = sorted(set(zip(self.center_names.tolist(), self.neighbour_names.tolist())))
        for c, n in pairs:
            sel = (self.center_names == c) & (self.neighbour_names == n)
            ax.hist(self.distance[sel], bins=bins, range=(lo, hi), histtype="step",
                    label=f"{c}-{n}", **kwargs)
        ax.set_xlabel("distance (Å)")
        ax.set_ylabel("pairs")
        ax.legend()
        return ax


@dataclass(repr=False)
class Coordination:
    """Coordination numbers. See :meth:`Crystal.coordination`.

    Attributes
    ----------
    atoms : numpy.ndarray of int
        The centre atoms (0-based indices).
    number : numpy.ndarray of int
        Number of neighbours of each centre atom (all neighbour types).
    center_names : numpy.ndarray of str
        Name of each centre atom.
    groups : list of tuple of str
        (centre name, neighbour name), and (centre name, ``"all"``) for all
        neighbours together.
    mean, sigma : numpy.ndarray
        Mean coordination number and its standard deviation per group.
    fractions : numpy.ndarray, shape (ngroups, maxcn + 1)
        Fraction of the centre atoms with 0, 1, 2, ... neighbours per group.
    settings : dict
    crystal : Crystal
    """

    atoms: np.ndarray
    number: np.ndarray
    center_names: np.ndarray
    groups: list
    mean: np.ndarray
    sigma: np.ndarray
    fractions: np.ndarray
    settings: dict = field(default_factory=dict)
    crystal: Crystal | None = None

    def as_dict(self) -> dict:
        """``{(centre, neighbour): (mean, sigma)}``."""
        return {g: (float(m), float(s)) for g, m, s in zip(self.groups, self.mean, self.sigma)}

    def __repr__(self) -> str:
        rows = "\n".join(f"  {c:>5} - {n:<5} {m:7.3f} ± {s:.3f}"
                         for (c, n), m, s in zip(self.groups, self.mean, self.sigma))
        return f"Coordination ({len(self.atoms)} centres)\n{rows}"

    def plot(self, ax=None, **kwargs):
        """Bar chart of the coordination-number distribution per centre name
        (all neighbour types)."""
        import matplotlib.pyplot as plt
        if ax is None:
            _fig, ax = plt.subplots()
        sel = [k for k, g in enumerate(self.groups) if g[1] == "all"]
        width = 0.8 / max(len(sel), 1)
        cn = np.arange(self.fractions.shape[1])
        for m, k in enumerate(sel):
            ax.bar(cn + (m - (len(sel) - 1) / 2) * width, self.fractions[k], width=width,
                   label=self.groups[k][0], **kwargs)
        ax.set_xlabel("coordination number")
        ax.set_ylabel("fraction of atoms")
        ax.set_xticks(cn)
        ax.legend()
        return ax


@dataclass(repr=False)
class BondLengths:
    """Bond-length distribution. See :meth:`Crystal.bond_lengths`.

    Attributes
    ----------
    table : _PairTable
        Per pair of atom names (in DISCUS's type order): ``mean``,
        ``sigma``, ``min``, ``max``, ``count`` (pairs counted from each
        centre, as ``chem blen`` does: a bond between two centres counts
        twice).
    r : numpy.ndarray
        Lower edge of each histogram bin, in Å.
    histogram : numpy.ndarray of int
        Number of pairs per bin (all groups together), as ``chem blen``
        writes it.
    neighbours : Neighbours
        The pairs the statistics come from.
    """

    table: _PairTable
    r: np.ndarray
    histogram: np.ndarray
    neighbours: Neighbours
    settings: dict = field(default_factory=dict)

    @property
    def groups(self):
        return self.table.groups

    @property
    def mean(self):
        return self.table.mean

    @property
    def sigma(self):
        return self.table.sigma

    @property
    def count(self):
        return self.table.count

    def as_dict(self) -> dict:
        """``{(name1, name2): (mean, sigma, min, max, count)}``."""
        return self.table.as_dict()

    def __repr__(self) -> str:
        return f"BondLengths\n{self.table._rows('Å')}"

    def plot(self, ax=None, *, by_pair: bool = True, **kwargs):
        """Plot the histogram; ``by_pair=True`` draws one curve per pair of
        atom names on the same bins."""
        import matplotlib.pyplot as plt
        if ax is None:
            _fig, ax = plt.subplots()
        lo, hi, bins = self.settings["rmin"], self.settings["rmax"], self.settings["bins"]
        w = (hi - lo) / bins
        if by_pair and len(self.groups) > 1:
            nb = self.neighbours
            key = [tuple(sorted(p)) for p in zip(nb._types[nb.i], nb._types[nb.j])]
            names = nb._type_names
            for g in sorted(set(key)):
                sel = np.array([k == g for k in key])
                r, h = _histogram(nb.distance[sel], lo, hi, bins)
                ax.step(r + w / 2, h, where="mid", label=f"{names[g[0]]}-{names[g[1]]}", **kwargs)
            ax.legend()
        else:
            ax.step(self.r + w / 2, self.histogram, where="mid", **kwargs)
        ax.set_xlabel("bond length (Å)")
        ax.set_ylabel("pairs")
        return ax


@dataclass(repr=False)
class BondAngles:
    """Bond-angle distribution. See :meth:`Crystal.bond_angles`.

    Attributes
    ----------
    table : _PairTable
        Per pair of neighbour names (the two ends of the angle, in DISCUS's
        type order): ``mean``, ``sigma``, ``min``, ``max``, ``count`` in
        degrees. As in ``chem bang``, every angle is counted from both ends
        (n1-c-n2 and n2-c-n1).
    angle : numpy.ndarray
        Lower edge of each histogram bin, in degrees.
    histogram : numpy.ndarray of int
        Number of angles per bin.
    angles : numpy.ndarray
        Every angle (degrees), with ``center`` and ``ends`` (0-based atom
        indices, shape (nangles, 2)).
    """

    table: _PairTable
    angle: np.ndarray
    histogram: np.ndarray
    angles: np.ndarray
    center: np.ndarray
    ends: np.ndarray
    settings: dict = field(default_factory=dict)
    crystal: Crystal | None = None

    @property
    def groups(self):
        return self.table.groups

    @property
    def mean(self):
        return self.table.mean

    @property
    def sigma(self):
        return self.table.sigma

    def as_dict(self) -> dict:
        """``{(end1, end2): (mean, sigma, min, max, count)}``."""
        return self.table.as_dict()

    def __repr__(self) -> str:
        return f"BondAngles\n{self.table._rows('°')}"

    def plot(self, ax=None, **kwargs):
        """Plot the histogram of the angles."""
        import matplotlib.pyplot as plt
        if ax is None:
            _fig, ax = plt.subplots()
        lo, hi, bins = *self.settings["range"], self.settings["bins"]
        w = (hi - lo) / bins
        ax.step(self.angle + w / 2, self.histogram, where="mid", **kwargs)
        ax.set_xlabel("bond angle (°)")
        ax.set_ylabel("angles")
        return ax


# ------------------------------------------------------------------- methods
def _find(crystal: Crystal, rmin, rmax, center, neighbour, periodic, quick) -> Neighbours:
    if not 0 <= rmin <= rmax or rmax <= 0:
        raise ValueError("need 0 <= rmin <= rmax and rmax > 0")
    types, names = _types(crystal)
    cmask = _mask(crystal, center, types)
    nmask = _mask(crystal, neighbour, types)
    s = session()
    _ensure_loaded(crystal)
    s._c.clear_error()
    found = s._c.neighbours(cmask, nmask, rmin, rmax, quick, _periodic(periodic))
    if found is None:
        raise s._error("DISCUS could not find the neighbours", "")
    i, j, d, pos = found
    xyz = crystal.positions()
    vec = (pos - xyz[i]) @ crystal.lattice_vectors()
    settings = dict(rmin=float(rmin), rmax=float(rmax), center=center, neighbour=neighbour,
                    periodic=tuple(bool(p) for p in _periodic(periodic)), quick=bool(quick))
    return Neighbours(i=i, j=j, distance=d, vector=vec, center_names=names[types[i]],
                      neighbour_names=names[types[j]], settings=settings, crystal=crystal,
                      _types=types, _type_names=names, _centers=cmask,
                      _neighbour_mask=nmask)


@_method
def neighbours(self, rmax: float, rmin: float = 0.0, *, center=None, neighbour=None,
               periodic=True, quick: bool = True) -> Neighbours:
    """All neighbour pairs within a distance range, found by DISCUS.

    DISCUS's own search (``do_find_env``, used by ``chem env``, ``blen``,
    ``bang`` and ``bval``) runs once for every centre atom.

    Parameters
    ----------
    rmax, rmin : float
        Distance range in Å, ``rmin <= d <= rmax``. An atom is never its
        own neighbour at distance 0 (a periodic image of it can be).
    center, neighbour : str, list of str, boolean mask or indices, optional
        Which atoms are centres and which count as neighbours (names such as
        ``"TI4+"``, a mask over the atoms, or 0-based indices). Default:
        every atom; vacancies are never included.
    periodic : bool or three bools
        Periodic boundaries along a, b, c (DISCUS's ``set mode, ...,
        period``). Use False for a nanoparticle or another finite crystal.
    quick : bool
        DISCUS's quick search through neighbouring unit cells (``set mode,
        quick``); False loops over all atoms (slow for large crystals).

    Returns
    -------
    Neighbours

    Examples
    --------
    >>> nb = cr.neighbours(2.2, center="TI4+", neighbour="O2-")  # doctest: +SKIP
    >>> nb.counts()  # doctest: +SKIP
    """
    return _find(self, rmin, rmax, center, neighbour, periodic, quick)


@_method
def coordination(self, rmax: float, rmin: float = 0.0, *, center=None, neighbour=None,
                 periodic=True, quick: bool = True) -> Coordination:
    """Coordination numbers within a distance range.

    The same as ``crystal.neighbours(...).coordination()``; the arguments
    are those of :meth:`neighbours`.

    Returns
    -------
    Coordination
        Per centre atom its number of neighbours; per pair of atom names
        the mean, standard deviation and distribution.

    Examples
    --------
    >>> cr.coordination(2.2, center="TI4+", neighbour="O2-").mean  # doctest: +SKIP
    array([6., 6.])
    """
    return _find(self, rmin, rmax, center, neighbour, periodic, quick).coordination()


@_method
def bond_lengths(self, center=None, neighbour=None, *, rmax: float, rmin: float = 0.0,
                 bins: int = 601, periodic=True, quick: bool = True) -> BondLengths:
    """Bond-length distribution, as DISCUS's ``chem blen``.

    Parameters
    ----------
    center, neighbour : str, list of str, mask or indices, optional
        As for :meth:`neighbours`. ``bond_lengths("TI4+", "O2-", rmax=2.2)``
        is ``chem blen TI4+, O2-`` with ``set blen, 0, 2.2``.
    rmax, rmin : float
        Distance range in Å; also the range of the histogram.
    bins : int
        Number of histogram bins (DISCUS's ``set bin``).
    periodic, quick
        As for :meth:`neighbours`.

    Returns
    -------
    BondLengths
        Mean, standard deviation, minimum, maximum and number per pair of
        atom names, and the histogram.
    """
    if bins < 1:
        raise ValueError("bins must be at least 1")
    nb = _find(self, rmin, rmax, center, neighbour, periodic, quick)
    t = nb._types
    key = np.sort(np.stack([t[nb.i], t[nb.j]], axis=1), axis=1)
    table = _group_stats(key, nb.distance, nb._type_names)
    r, h = _histogram(nb.distance, rmin, rmax, bins)
    return BondLengths(table=table, r=r, histogram=h, neighbours=nb,
                       settings=dict(nb.settings, bins=int(bins)))


@_method
def bond_angles(self, center=None, neighbour1=None, neighbour2=None, *, rmax: float,
                rmin: float = 0.0, range=(0.0, 180.0), bins: int = 180, periodic=True,
                quick: bool = True) -> BondAngles:
    """Bond-angle distribution around centre atoms, as DISCUS's ``chem bang``.

    The angle n1-c-n2 at each centre c, between every two different
    neighbours n1 and n2 at ``rmin <= d <= rmax``.

    Parameters
    ----------
    center, neighbour1, neighbour2 : str, list of str, mask or indices, optional
        The centre and the two ends; ``neighbour2`` defaults to
        ``neighbour1``. ``bond_angles("TI4+", "O2-", rmax=2.2)`` is ``chem
        bang TI4+, O2-, O2-`` with ``set blen, 0, 2.2``.
    rmax, rmin : float
        Bond-length range in Å.
    range : (float, float)
        Range of the histogram in degrees (DISCUS's ``set bang``).
    bins : int
        Number of histogram bins.
    periodic, quick
        As for :meth:`neighbours`.

    Returns
    -------
    BondAngles
    """
    if neighbour2 is None:
        neighbour2 = neighbour1
    if bins < 1:
        raise ValueError("bins must be at least 1")
    types, _names = _types(self)
    m1 = _mask(self, neighbour1, types)
    m2 = _mask(self, neighbour2, types)
    nb = _find(self, rmin, rmax, center, m1 | m2, periodic, quick)
    keep = nb.j != nb.i                     # as chem bang: never the centre itself
    i, j, v = nb.i[keep], nb.j[keep], nb.vector[keep]
    # every ordered pair (p, q) of bonds at the same centre
    order = np.argsort(i, kind="stable")
    i, j, v = i[order], j[order], v[order]
    starts = np.searchsorted(i, i, side="left")
    cnt = np.bincount(i, minlength=len(types))[i]
    total = int(cnt.sum())
    p = np.repeat(np.arange(len(i)), cnt)
    q = np.repeat(starts, cnt) + (np.arange(total) - np.repeat(np.cumsum(cnt) - cnt, cnt))
    ok = m1[j[p]] & m2[j[q]] & (j[p] != j[q])
    p, q = p[ok], q[ok]
    u, w = v[p], v[q]
    cosang = np.einsum("ij,ij->i", u, w) / (np.linalg.norm(u, axis=1) * np.linalg.norm(w, axis=1))
    ang = np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0)))
    key = np.sort(np.stack([types[j[p]], types[j[q]]], axis=1), axis=1)
    table = _group_stats(key, ang, nb._type_names)
    lo, hi = float(range[0]), float(range[1])
    a, h = _histogram(ang, lo, hi, bins)
    settings = dict(nb.settings, neighbour1=neighbour1, neighbour2=neighbour2, range=(lo, hi),
                    bins=int(bins))
    return BondAngles(table=table, angle=a, histogram=h, angles=ang, center=i[p],
                      ends=np.stack([j[p], j[q]], axis=1), settings=settings, crystal=self)


# --------------------------------------------------------------- bond valence
_BVPARM = Path(__file__).resolve().parent / "data" / "bvparm2020.cif"


@lru_cache(maxsize=1)
def bond_valence_table() -> dict:
    """The IUCr bond-valence parameters (``bvparm2020.cif``, I. D. Brown).

    Returns
    -------
    dict
        ``{(cation, valence, anion, valence): [(R0, B, reference, details), ...]}``
        with element symbols as in the table (``"Ti"``, ``"O"``) and the
        entries in the table's order, which is decreasing reliability.
        Valence 9 means "not specified".
    """
    table: dict = {}
    in_loop = False
    for line in _BVPARM.read_text().splitlines():
        if line.strip().startswith("_valence_param_details"):
            in_loop = True
            continue
        if not in_loop or not line.strip() or line.startswith("#"):
            continue
        parts = line.split(None, 7)
        if len(parts) < 7:
            continue
        a1, v1, a2, v2, r0, b, ref = parts[:7]
        details = parts[7].strip() if len(parts) > 7 else "?"
        table.setdefault((a1, int(v1), a2, int(v2)), []).append((float(r0), float(b), ref, details))
    return table


_ION = re.compile(r"^([A-Za-z]{1,2})(\d*)([+-])$")


def _oxidation(name: str, given: dict | None) -> tuple[str, int]:
    """Element and oxidation state of a DISCUS atom name ("TI4+" -> ("Ti",
    4), "O2-" -> ("O", -2)), or from ``given``."""
    key = name.strip().upper()
    if given:
        for k, val in given.items():
            if k.strip().upper() == key:
                return _element(name), int(val)
    m = _ION.match(key)
    if m:
        el, n, sign = m.groups()
        return _element(el), (int(n) if n else 1) * (1 if sign == "+" else -1)
    raise ValueError(f"no oxidation state for atom {name!r}: use names such as 'TI4+' or "
                     f"give oxidation_states={{'{name}': ...}}")


def _bv_params(cat: tuple[str, int], an: tuple[str, int], params: dict | None):
    """(R0, B, source) for a cation-anion pair."""
    if params:
        for (a, b), val in params.items():
            if {_element(a), _element(b)} == {cat[0], an[0]} and \
                    _element(a) in (cat[0], an[0]):
                return float(val[0]), float(val[1]), "given"
    table = bond_valence_table()
    for v1 in (cat[1], 9):
        entries = table.get((cat[0], v1, an[0], an[1]))
        if entries:
            good = [e for e in entries if "unchecked" not in e[3]] or entries
            r0, b, ref, _ = good[0]
            return r0, b, f"bvparm2020 ref {ref}"
    raise ValueError(f"no bond-valence parameters for {cat[0]}{cat[1]:+d}-{an[0]}{an[1]:+d} "
                     "in bvparm2020.cif; give them with params={(cation, anion): (R0, B)}")


@dataclass(repr=False)
class BondValence:
    """Bond-valence sums. See :meth:`Crystal.bond_valence`.

    Attributes
    ----------
    atoms : numpy.ndarray of int
        The atoms analysed (0-based indices).
    names : numpy.ndarray of str
        Their names.
    sums : numpy.ndarray
        Bond-valence sum of each atom (positive for anions too).
    valence : numpy.ndarray
        Expected valence of each atom (absolute oxidation state).
    groups, mean, sigma : list, numpy.ndarray
        Per atom name: mean bond-valence sum and its standard deviation.
    parameters : dict
        ``{(cation name, anion name): (R0, B, source)}`` as used.
    global_instability_index : float
        sqrt(mean((sum - valence)^2)) over the atoms (Salinas-Sanchez et
        al. 1992).
    neighbours : Neighbours
    """

    atoms: np.ndarray
    names: np.ndarray
    sums: np.ndarray
    valence: np.ndarray
    groups: list
    mean: np.ndarray
    sigma: np.ndarray
    parameters: dict
    global_instability_index: float
    neighbours: Neighbours
    settings: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        """``{name: (mean, sigma)}``."""
        return {g: (float(m), float(s)) for g, m, s in zip(self.groups, self.mean, self.sigma)}

    def __repr__(self) -> str:
        rows = "\n".join(f"  {g:<6} {m:7.3f} ± {s:.3f}" for g, m, s in
                         zip(self.groups, self.mean, self.sigma))
        return f"BondValence (GII = {self.global_instability_index:.3f})\n{rows}"

    def plot(self, ax=None, *, bins: int = 50, **kwargs):
        """Histogram of the bond-valence sums per atom name, with the
        expected valence as a dashed line."""
        import matplotlib.pyplot as plt
        if ax is None:
            _fig, ax = plt.subplots()
        lo, hi = self.sums.min() - 0.25, self.sums.max() + 0.25
        for g in self.groups:
            sel = self.names == g
            line = ax.hist(self.sums[sel], bins=bins, range=(lo, hi), histtype="step", label=g,
                           **kwargs)[2][0]
            ax.axvline(self.valence[sel][0], ls="--", color=line.get_edgecolor())
        ax.set_xlabel("bond-valence sum (v.u.)")
        ax.set_ylabel("atoms")
        ax.legend()
        return ax


@_method
def bond_valence(self, rmax: float = 3.0, *, atoms=None, oxidation_states: dict | None = None,
                 params: dict | None = None, periodic=True, quick: bool = True) -> BondValence:
    """Bond-valence sums of the atoms.

    S = sum over the neighbours of exp((R0 - R) / B), counting only
    cation-anion bonds within ``rmax``. R0 and B come from the IUCr table
    ``bvparm2020.cif`` (I. D. Brown): the first (most reliable) entry for
    the two elements in their oxidation states, else an entry with the
    cation's valence unspecified (9); entries marked "unchecked" only if
    there is no other.

    Parameters
    ----------
    rmax : float
        Largest bond length in Å.
    atoms : str, list of str, mask or indices, optional
        The atoms to analyse. Default: every atom.
    oxidation_states : dict, optional
        ``{atom name: oxidation state}`` for names that do not carry one
        (DISCUS's ionic names such as ``"TI4+"``, ``"O2-"`` do).
    params : dict, optional
        ``{(cation, anion): (R0, B)}`` to use instead of the table, by
        element or atom name.
    periodic, quick
        As for :meth:`neighbours`.

    Returns
    -------
    BondValence

    Examples
    --------
    >>> bv = cr.bond_valence(2.5)  # doctest: +SKIP
    >>> bv.as_dict()  # doctest: +SKIP
    {'O2-': (2.03, 0.0), 'TI4+': (4.06, 0.0)}
    """
    types, names = _types(self)
    centres = _mask(self, atoms, types)
    present = sorted(set(types[types > 0].tolist()))
    ox = {t: _oxidation(str(names[t]), oxidation_states) for t in present}
    nb = _find(self, 0.0, rmax, centres, None, periodic, quick)
    ti, tj = types[nb.i], types[nb.j]
    sign_i = np.array([0] + [np.sign(ox[t][1]) if t in ox else 0 for t in range(1, len(names))])
    bond = sign_i[ti] * sign_i[tj] < 0
    used: dict = {}
    r0 = np.zeros(len(names) ** 2)
    bb = np.ones(len(names) ** 2)
    for a in present:
        for b in present:
            if ox[a][1] > 0 > ox[b][1]:
                R0, B, src = _bv_params(ox[a], ox[b], params)
                for x, y in ((a, b), (b, a)):
                    r0[x * len(names) + y], bb[x * len(names) + y] = R0, B
                if np.any(bond & (((ti == a) & (tj == b)) | ((ti == b) & (tj == a)))):
                    used[(str(names[a]), str(names[b]))] = (R0, B, src)
    k = ti * len(names) + tj
    s = np.where(bond, np.exp((r0[k] - nb.distance) / bb[k]), 0.0)
    idx = np.flatnonzero(centres)
    sums = np.bincount(nb.i, s, minlength=len(types))[idx]
    val = np.array([abs(ox[t][1]) for t in types[idx]], dtype=float)
    nm = names[types[idx]]
    groups = [str(names[t]) for t in present if np.any(types[idx] == t)]
    mean = np.array([sums[nm == g].mean() for g in groups])
    sigma = np.array([sums[nm == g].std() for g in groups])
    gii = float(np.sqrt(np.mean((sums - val) ** 2))) if len(sums) else 0.0
    return BondValence(atoms=idx, names=nm, sums=sums, valence=val, groups=groups, mean=mean,
                       sigma=sigma, parameters=used, global_instability_index=gii,
                       neighbours=nb, settings=dict(nb.settings, oxidation_states=oxidation_states,
                                                    params=params))
