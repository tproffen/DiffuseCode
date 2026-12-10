"""
A crystal from its asymmetric unit
==================================

Crystallographers describe a structure by its lattice, its space group and
the few atoms of the asymmetric unit. :func:`diffuse.crystal_from_sites`
takes exactly that from Python; DISCUS applies the space group with its own
symmetry code (as ``read cell`` does for a file), rotates anisotropic
displacement tensors for each equivalent atom and builds the supercell. No
file is written. :func:`diffuse.crystal_from_cif` does the same for a CIF,
read by gemmi.

To run it yourself, from the repository root::

    DIFFUSE_PYTHON_PATH=build/python PYTHONPATH=python python3 python/examples/sites_and_space_groups.py
"""

from pathlib import Path

import matplotlib.pyplot as plt

import diffuse as dc

# sphinx_gallery_start_ignore
try:
    HERE = Path(__file__).resolve().parent
except NameError:            # the docs gallery runs examples from their folder
    HERE = Path.cwd()
# sphinx_gallery_end_ignore

# %%
# Anatase from two sites
# ----------------------
# TiO2 anatase, space group I4\ :sub:`1`/amd (origin choice 1): titanium on
# 4a, oxygen on 8e. Each site carries its anisotropic U (Å², CIF order U11,
# U22, U33, U23, U13, U12).

anatase = dc.crystal_from_sites(
    (3.785, 3.785, 9.514, 90, 90, 90), "I41/amd",
    [dc.Site("TI4+", 0, 0, 0, u=(0.004, 0.004, 0.006, 0, 0, 0), label="Ti1"),
     dc.Site("O2-", 0, 0, 0.2081, u=(0.003, 0.008, 0.005, 0, 0, 0), label="O1")],
    supercell=(6, 6, 3))
print(anatase)
print(anatase.composition())

# %%
# DISCUS reports the asymmetric unit it expanded, with the labels given:

for site in anatase.asymmetric_unit():
    print(site.label, site.name, site.position, site.u)

# %%
# The four-fold screw axis turns the oxygen tensor: half the oxygen atoms
# carry U11 = 0.003, the others U11 = 0.008.

names, _xyz = anatase.atoms()
u = anatase.adps()
print(sorted({tuple(row) for row in u[names == "O2-"].round(4).tolist()}))

# %%
# From a CIF
# ----------
# gemmi reads the CIF (here the anatase entry of the COD, without
# displacement parameters); DISCUS applies the space group.

from_cif = dc.crystal_from_cif(HERE / "anatase.cif", supercell=(6, 6, 3))
print(from_cif, [s.label for s in from_cif.asymmetric_unit()])

# %%
# Partial occupancy
# -----------------
# A Cu/vacancy crystal: with ``occupancy="apply"`` DISCUS removes each atom
# with probability 1 - occupancy. Random vacancies lower the Bragg peaks
# and add a diffuse background to the powder pattern.

dc.seed(5)
lattice = (3.615, 3.615, 3.615, 90, 90, 90)
full = dc.crystal_from_sites(lattice, "Fm-3m", [dc.Site("CU", 0, 0, 0, b=0.55)], supercell=8)
holes = dc.crystal_from_sites(lattice, "Fm-3m", [dc.Site("CU", 0, 0, 0, b=0.55, occupancy=0.8)],
                              supercell=8, occupancy="apply")
print(holes.composition(include_vacancies=True))

kw = dict(qmin=1.0, qmax=8, dq=0.01, radiation="xray")
a, b = dc.powder(full, **kw), dc.powder(holes, **kw)
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.semilogy(a.q, a.intensity, label="Cu")
ax.semilogy(b.q, b.intensity, label="Cu, 20 % vacancies", lw=1)
ax.set_xlabel("Q (Å$^{-1}$)")
ax.set_ylabel("intensity")
ax.legend()
fig.tight_layout()
