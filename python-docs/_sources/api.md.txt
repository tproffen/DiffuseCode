# API reference

```{eval-rst}
.. currentmodule:: diffuse
```

## Structures

```{eval-rst}
.. autofunction:: read_structure

.. autofunction:: crystal_from_sites

.. autofunction:: crystal_from_cif

.. autoclass:: Site
   :members: position, b_iso, u_aniso

.. autoclass:: Structure
   :members: build, from_cif, to_cif

.. autofunction:: make_crystal

.. autofunction:: from_ase

.. autoclass:: Crystal
   :members: atoms, atom_types, adps, molecules, asymmetric_unit, composition, find_symmetry, positions, cartesian, lattice_vectors, save,
             export, to_ase, view, volume, a, label, properties, select, set_property,
             cut, replace, remove, thermal_displacements, transform, snapshot, restore

.. autoclass:: Property
   :members:
   :undoc-members:

.. autoclass:: StructureView
   :members: show, write_html
```

## Powder diffraction

```{eval-rst}
.. autofunction:: powder

.. autoclass:: PowderPattern
   :members: two_theta, plot
```

## Single-crystal diffraction

```{eval-rst}
.. autofunction:: fourier

.. autoclass:: FourierMap
   :members: hkl, plot, is_line
```

## Pair distribution function

```{eval-rst}
.. autofunction:: pdf

.. autoclass:: PDFPattern
   :members: plot
```

## Running DISCUS directly

```{eval-rst}
.. autofunction:: run_macro

.. autofunction:: session

.. autoclass:: Session
   :members: run, value, dataset, dataset_2d, workdir, last_output, last_error,
             reset, seed, random_state, set_random_state, backend
```

## State and random numbers

```{eval-rst}
.. autofunction:: seed

.. autofunction:: reset
```

## Errors

```{eval-rst}
.. autoexception:: DiffuseError

.. autoexception:: MacroError
```
