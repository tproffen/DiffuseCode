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
             cut, replace, remove, thermal_displacements, transform, snapshot, restore,
             neighbours, coordination, bond_lengths, bond_angles, bond_valence,
             correlations, displacement_correlations, average_structure,
             metric_tensor, reciprocal_metric_tensor, reciprocal_lattice, reciprocal_vectors,
             to_reciprocal, to_direct, length, angle, cross, project, find_atoms,
             symmetry_operations, site_symmetry

.. autoclass:: Property
   :members:
   :undoc-members:

.. autoclass:: StructureView
   :members: show, write_html
```

## Geometry in the crystal's metric

Results of :meth:`Crystal.project`, :meth:`Crystal.find_atoms` and
:meth:`Crystal.site_symmetry`.

```{eval-rst}
.. autoclass:: Projection

.. autoclass:: FoundAtoms
   :members: counts

.. autoclass:: SiteSymmetry
   :members: special, operations_xyz

.. autofunction:: diffuse.geometry.operation_xyz
```

## Analysing a crystal

Results of :meth:`Crystal.neighbours`, :meth:`Crystal.coordination`,
:meth:`Crystal.bond_lengths`, :meth:`Crystal.bond_angles` and
:meth:`Crystal.bond_valence`.

```{eval-rst}
.. autoclass:: diffuse.chem.Neighbours
   :members: counts, coordination, plot

.. autoclass:: diffuse.chem.Coordination
   :members: as_dict, plot

.. autoclass:: diffuse.chem.BondLengths
   :members: as_dict, plot

.. autoclass:: diffuse.chem.BondAngles
   :members: as_dict, plot

.. autoclass:: diffuse.chem.BondValence
   :members: as_dict, plot

.. autofunction:: diffuse.chem.bond_valence_table
```

Short-range order and the average structure: :meth:`Crystal.correlations`,
:meth:`Crystal.displacement_correlations` and :meth:`Crystal.average_structure`.
A :class:`Neighbourhood` says which pairs of atoms to correlate.

```{eval-rst}
.. autoclass:: Neighbourhood
   :members: by_vectors, by_distance

.. autoclass:: diffuse.disorder.OccupancyCorrelations
   :members: as_dict, plot

.. autoclass:: diffuse.disorder.DisplacementCorrelations
   :members: as_dict, plot

.. autoclass:: AverageStructure
   :members: u_iso, to_crystal, plot
```

## Reading and writing files

```{eval-rst}
.. autofunction:: diffuse.io.read

.. autofunction:: diffuse.io.write

.. autofunction:: diffuse.io.formats

.. autoclass:: diffuse.io.FileFormat
   :members:

.. autoclass:: diffuse.io.FormatTable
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
