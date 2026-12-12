"""
Geometry in the crystal's metric
================================

Metric tensors and the reciprocal lattice, vectors in direct and reciprocal
space (DISCUS's ``d2r``, ``r2d``, ``vprod`` and ``project``), the atoms
around a point (``find env``) and the symmetry of a position (``wyckoff``),
as methods of :class:`diffuse.Crystal`. The notebook
``crystal_geometry.ipynb`` shows more.

To run it yourself, from the repository root::

    DIFFUSE_PYTHON_PATH=build/python PYTHONPATH=python python3 python/examples/crystal_geometry.py
"""

import matplotlib.pyplot as plt
import numpy as np

import diffuse as dc

# %%
# Anatase from its asymmetric unit; d-spacings from the reciprocal metric.

anatase = dc.crystal_from_sites(
    lattice=(3.7852, 3.7852, 9.5139, 90, 90, 90), space_group="I41/amd", origin_choice=1,
    sites=[dc.Site("TI4+", 0, 0, 0), dc.Site("O2-", 0, 0, 0.20806)], supercell=(4, 4, 2))

hkl = np.array([[1, 0, 1], [0, 0, 4], [2, 0, 0], [1, 0, 5]])
for h, d in zip(hkl, 1 / anatase.length(hkl, "reciprocal")):
    print(h, f"d = {d:.4f} Å")
print("reciprocal lattice:", np.round(anatase.reciprocal_lattice(), 5))
print("normal to [1 0 0] and [0 1 1]:", anatase.cross([1, 0, 0], [0, 1, 1], "ddr"))

# %%
# The symmetry of the Ti and O sites, and of a general position.

for pos in [(0, 0, 0), (0, 0, 0.20806), (0.11, 0.23, 0.37)]:
    print(anatase.site_symmetry(pos))

# %%
# Atoms around the Ti atom and around the empty octahedral site.

fig, ax = plt.subplots(figsize=(6, 3.5))
for center, label in [((0, 0, 0), "Ti at (0, 0, 0)"), ((0, 0, 0.5), "empty site (0, 0, 1/2)")]:
    found = anatase.find_atoms(center, rmax=6.0)
    ax.step(found.distance, np.arange(1, len(found) + 1), where="post", label=label)
ax.set_xlabel("distance (Å)")
ax.set_ylabel("atoms within distance")
ax.legend()
plt.show()
