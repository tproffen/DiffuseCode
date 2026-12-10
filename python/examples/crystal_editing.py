"""
Editing a crystal: a nanoparticle alloy
=======================================

A ``Crystal`` is changed with DISCUS's own commands: :meth:`diffuse.Crystal.cut`
(``boundary``), :meth:`~diffuse.Crystal.replace`, :meth:`~diffuse.Crystal.remove`,
:meth:`~diffuse.Crystal.thermal_displacements` (``ther``) and
:meth:`~diffuse.Crystal.transform` (``tran``). Each returns a new crystal and
leaves the original as it was; ``inplace=True`` changes the crystal itself,
and :meth:`~diffuse.Crystal.snapshot` / :meth:`~diffuse.Crystal.restore`
undo such a change. The notebook ``editing_crystals.ipynb`` shows more.

To run it yourself, from the repository root::

    DIFFUSE_PYTHON_PATH=build/python PYTHONPATH=python python3 python/examples/crystal_editing.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import diffuse as dc

# sphinx_gallery_start_ignore
try:
    HERE = Path(__file__).resolve().parent
except NameError:            # the docs gallery runs examples from their folder
    HERE = Path.cwd()
# sphinx_gallery_end_ignore

# %%
# A nickel sphere of 12 Å radius, cut from a supercell. Atoms outside become
# vacancies; the supercell itself is not changed.

nickel = dc.read_structure(HERE / "nickel.cell", supercell=(10, 10, 10))
particle = nickel.cut("sphere", radius=12)
print(particle.composition(), nickel.composition())

# %%
# A random Ni-Cu alloy (30 % copper, DISCUS's random numbers, repeatable with
# ``seed``), then platinum on the surface atoms, which the cut marked
# EXTERNAL, and 5 % vacancies on the copper sites.

alloy = particle.replace("NI", "CU", 0.3, seed=1, b_iso=0.3)
surface = alloy.select(present="external", absent="outside")
coated = alloy.replace(None, "PT", atoms=surface, b_iso=0.5)
rng = np.random.default_rng(2)
final = coated.remove(coated.select("CU") & (rng.random(coated.natoms) < 0.05))
print(final.composition())

# %%
# Debye powder patterns of each stage: the earlier crystals are still there.

fig, ax = plt.subplots(figsize=(7, 4))
for label, crystal in [("Ni sphere", particle), ("Ni-Cu alloy", alloy),
                       ("Pt surface", coated), ("with vacancies", final)]:
    p = dc.powder(crystal, method="debye", qmin=1, qmax=10, dq=0.01)
    ax.plot(p.q, p.intensity, label=label)
ax.set_xlabel("Q (Å$^{-1}$)")
ax.set_ylabel("Intensity")
ax.legend()
plt.show()

# %%
# A thermal snapshot in place, and back again.

before = final.snapshot()
final.thermal_displacements(seed=3, inplace=True)
moved = np.linalg.norm(final.cartesian() - before.cartesian(), axis=1)
print(f"mean displacement {moved[final.atoms()[0] != 'VOID'].mean():.3f} Å")
final.restore(before)
print("restored:", np.allclose(final.positions(), before.positions()))
