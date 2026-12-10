"""
Bonds, coordination and bond valence
====================================

DISCUS finds the neighbours of every atom (the search behind ``chem env``,
``blen``, ``bang`` and ``bval``); :meth:`diffuse.Crystal.coordination`,
:meth:`~diffuse.Crystal.bond_lengths`, :meth:`~diffuse.Crystal.bond_angles`
and :meth:`~diffuse.Crystal.bond_valence` turn the pairs into the usual
numbers. Bond-valence parameters come from the IUCr table ``bvparm2020.cif``
(I. D. Brown). The notebook ``bonds_and_bond_valence.ipynb`` shows more.

To run it yourself, from the repository root::

    DIFFUSE_PYTHON_PATH=build/python PYTHONPATH=python python3 python/examples/chem_analysis.py
"""

import matplotlib.pyplot as plt

import diffuse as dc

# %%
# Anatase from its asymmetric unit, and a thermal snapshot of it.

anatase = dc.crystal_from_sites(
    lattice=(3.7852, 3.7852, 9.5139, 90, 90, 90), space_group="I41/amd", origin_choice=1,
    sites=[dc.Site("TI4+", 0, 0, 0, b=0.40), dc.Site("O2-", 0, 0, 0.20806, b=0.60)],
    supercell=(6, 6, 2))
hot = anatase.thermal_displacements(seed=1)

print(anatase.coordination(2.5))
print(anatase.bond_valence(2.5))
print(hot.bond_valence(2.5))

# %%
# Ti-O bond lengths and O-Ti-O angles, without and with thermal motion.

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.5))
for cr, label in [(anatase, "average"), (hot, "thermal snapshot")]:
    bl = cr.bond_lengths("TI4+", "O2-", rmin=1.5, rmax=2.5, bins=200)
    ba = cr.bond_angles("TI4+", "O2-", rmax=2.5)
    ax1.step(bl.r, bl.histogram, where="post", label=label)
    ax2.step(ba.angle, ba.histogram, where="post", label=label)
ax1.set_xlabel("Ti–O (Å)")
ax2.set_xlabel("O–Ti–O (°)")
ax1.legend()
plt.show()
