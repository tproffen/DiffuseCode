"""
Reading and writing crystal files
=================================

:mod:`diffuse.io` reads and writes every structure format the package
knows: DISCUS's own (``.cell``, ``.cif``, ``.stru``, ``.h5``), the formats
DISCUS imports and exports (SHELX, RMCProfile, LAMMPS, CrystalMaker, VASP,
Scatty), xyz, and any format ASE knows. The notebook
``file_formats.ipynb`` shows more.

To run it yourself, from the repository root::

    DIFFUSE_PYTHON_PATH=build/python PYTHONPATH=python python3 python/examples/file_formats.py
"""

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt

import diffuse as dc

HERE = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
work = Path(tempfile.mkdtemp())

# %%
# The formats, how each is read and written, and what a crystal keeps.

print(dc.io.formats())

# %%
# A nickel nanoparticle cut from a supercell, written as extended xyz (the
# vacancies the cut leaves are left out) and read back.

nickel = dc.read_structure(HERE / "nickel.cell", supercell=8)
particle = nickel.cut("sphere", radius=9.0)
path = dc.io.write(particle, work / "particle.xyz")
back = dc.io.read(path)
print(back)

# %%
# The same PDF from the particle and from the file.

g0, g1 = dc.pdf(particle, rmax=20), dc.pdf(back, rmax=20)
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(g0.r, g0.G, label="cut in DISCUS")
ax.plot(g1.r, g1.G, "--", label="read from particle.xyz")
ax.set_xlabel("r (Å)")
ax.set_ylabel("G(r)")
ax.legend()
plt.show()
