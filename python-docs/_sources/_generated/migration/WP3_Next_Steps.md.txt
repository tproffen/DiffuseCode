# WP3 next steps: asymmetric unit from Python, and the option E pilot

Status (Nov 2026) and two pieces of planned work in detail: building a
crystal in DISCUS from an asymmetric unit and a space group given in Python,
and the option E pilot (a core kernel rebuilt outside Fortran), with its
benchmarks against the Fortran.

## Handover: start here (Dec 2026)

For a new session picking up the migration. Update this section when a step
is finished.

**Done (all merged into `claude-python-app` unless noted):**
* WP0 test baseline, WP1 packaging (`pip install .`, conda, docs online),
  WP2 core (library mode, errors, output capture, reset, random state).
* Option B: Python reaches DISCUS only through the C interface
  `libdiffuse_core` (`python/diffuse_capi.f90`, `diffuse_core.h`, version 9)
  and ctypes (`python/diffuse/_core.py`); no f2py, one `py3` wheel.
* WP3 so far: crystal arrays out (`atoms`, `atom_types`, `adps`,
  `molecules`) and in (`make_crystal`, `from_ase`, `to_ase`);
  `Crystal.save()` / `export()` (PR #62).
* Asymmetric unit + space group from Python (Dec 2026, C API version 5):
  `dc.crystal_from_sites` with `dc.Site`, `dc.crystal_from_cif` (gemmi, no
  temporary file), `Crystal.asymmetric_unit()` and `composition()`. The C
  function `dc_set_cell` runs DISCUS's own `read cell` steps in memory; the
  second half of `do_readcell` is now the subroutine `readcell_supercell`
  (`structur.f90`), shared by both. Tests: `tests/python/test_wp3_sites.py`.
* Atom properties (Dec 2026, C API version 6): `dc.Property` (DISCUS's
  `cr_prop` bits), `Crystal.properties()`, `Crystal.select(names, present=,
  absent=)` (DISCUS's present/absent/ignore rule, checked against its own
  `check_select_status` through `dc_select_atoms`), `Crystal.set_property()`
  (new Crystal by default, `inplace=True`) and `make_crystal(properties=)`.
  `dc_set_properties` changes only the settable bits (domain ... temp);
  "external" gets DISCUS's local surface normal (`surf_set_local`). Tests:
  `tests/python/test_wp3_properties.py`; notebook
  `python/examples/atom_properties.ipynb`.
* Editing a crystal (Dec 2026, C API version 7): `Crystal.cut()` (DISCUS
  `surface`/`boundary`: sphere, ellipsoid, cylinder, planes, form,
  cuboctahedron), `replace()` (by name with DISCUS's random numbers, or
  for `atoms=` through `dc_set_atom_types`), `remove()` (atoms or
  molecules), `thermal_displacements()` (`ther`), `transform()` (`tran`,
  then `spacegroup P1`), `snapshot()` / `restore()`. New Crystal by
  default, `inplace=True` changes it. Code in `python/diffuse/editing.py`
  (the functions are attached to `Crystal`). An edited crystal is kept in
  DISCUS's internal storage (`save` to `internal.pyNNNNNNN`, `read stru`
  from it): `Crystal._stored`, loaded first by `_ensure_loaded`; entries
  are removed (`storage remove`) the next time one is stored after their
  last `Crystal` is gone; `session().reset()` clears storage and raises
  `Session._generation`, so old stored crystals raise a clear error.
  Removed atoms stay as vacancies, as in DISCUS. Two DISCUS fixes were
  needed (bug table below). Tests: `tests/python/test_wp3_crystal_edit.py`;
  notebook `python/examples/editing_crystals.ipynb`, gallery
  `crystal_editing.py`.
* Chem analysis, part 1 (Dec 2026, C API version 8): `Crystal.neighbours()`,
  `coordination()`, `bond_lengths()`, `bond_angles()`, `bond_valence()`
  (code in `python/diffuse/chem.py`, attached to `Crystal`). One C
  function, `dc_find_neighbours` / `dc_get_neighbours`, runs DISCUS's
  `do_find_env` for every centre atom and returns all pairs (with the
  periodic image's position); the rest is NumPy with `chem blen`/`bang`'s
  grouping and bins. Bond valence uses the IUCr table
  `python/diffuse/data/bvparm2020.cif` (Thomas's choice; first entry per
  pair, "unchecked" only as a last resort). Three DISCUS fixes (bug table).
  Tests: `tests/python/test_wp3_chem.py` (against `chem blen`, `bang`,
  `bval` and a brute-force search); notebook
  `python/examples/bonds_and_bond_valence.ipynb`, gallery
  `chem_analysis.py`.
* Chem analysis, parts 2 and 3 (Dec 2026, no new C function):
  `dc.Neighbourhood.by_vectors()` / `by_distance()` (DISCUS `set vec`,
  `set neig`), `Crystal.correlations()` (`corr occ`),
  `displacement_correlations()` (`corr disp`) and `average_structure()`
  (`chem aver`, with `to_crystal()`), in `python/diffuse/disorder.py`:
  macros, results from `res[]` and the printed table. Two more DISCUS
  fixes (bug table). Tests: `tests/python/test_wp3_correlations.py`
  (against NumPy counts and exact cases); notebooks
  `short_range_order.ipynb` and `average_structure.ipynb`. Not wrapped yet:
  connectivity, angle, range and environment neighbourhoods, molecule mode.
* Geometry queries (Dec 2026, C API version 9), in
  `python/diffuse/geometry.py` (attached to `Crystal`):
  `metric_tensor()`, `reciprocal_metric_tensor()`, `reciprocal_lattice()`,
  `reciprocal_vectors()`, `to_reciprocal()` / `to_direct()` (`d2r`, `r2d`),
  `length()`, `angle()`, `cross()` (`vprod`), `project()` (`project`) in
  NumPy with DISCUS's conventions (no 2π; space flags `d`/`r`);
  `find_atoms(center, rmax, rmin, atoms=, periodic=)` (`find env`, NumPy
  over the periodic images of the supercell; vacancies never found);
  `symmetry_operations()` (`dc_symmetry_count` / `dc_get_symmetry`:
  DISCUS's `spc_mat`) and `site_symmetry()` (`dc_site_symmetry`: DISCUS's
  `get_wyckoff`, with multiplicity, point group and the special position
  as text). Indices of operations are 0-based in Python (DISCUS's number
  minus 1). Tests: `tests/python/test_wp3_geometry.py` (against `d2r`,
  `r2d`, `vprod`, `project`, `find env` + `env[]`, `wyckoff` + `res[]`,
  gemmi's operations, ASE's reciprocal cell); notebook
  `python/examples/crystal_geometry.ipynb`, gallery `crystal_geometry.py`.
* File I/O, `dc.io` (Dec 2026, no new C function): `dc.io.read(path,
  format=, supercell=, **options)`, `dc.io.write(crystal, path, format=)`
  and `dc.io.formats()` (a table of every format, how it is read and
  written, what it keeps) in `python/diffuse/io.py`;
  `dc.read_structure` is `dc.io.read` without options. New readers:
  DISCUS's `import` for SHELX (`.ins`/`.res`, `names=`), RMCProfile
  (`.rmc6f`/`.rmc7`/`.cssr`, `sort=True` for unit cells), LAMMPS dumps
  (`names=`) and CrystalMaker (`format="cmaker"`), run on a copy and the
  `.cell`/`.stru` it writes read; VASP and any ASE format (`format="ase"`)
  through ASE; xyz: extended xyz through ASE, plain xyz with our own
  reader (DISCUS names kept; `lattice=` or `box="auto"`). The xyz writer
  writes extended xyz with names, B, occupancy, tensors, unit cell, cells
  and space group, so it reads back as the same crystal; vacancies are
  left out unless `vacancies=True`. An imported `Crystal` keeps its format
  and options (`Crystal._read_as`) and is imported again when reloaded.
  `make_crystal` now takes `"VOID"` as a vacancy (type 0, property 0;
  `dc_set_crystal` accepts type 0) and `to_ase(vacancies=)` leaves them
  out or writes them as `X`. `export(version=7)` writes `.rmc7` (DISCUS's
  name for it). WP3's "done when" is checked: `Crystal.save()` writes the
  same bytes as the `discus_suite` binary's `save` for all nine golden
  structures. Tests: `tests/python/test_io.py`; notebook
  `python/examples/file_formats.ipynb`, gallery `file_formats.py`.

**Next, in this order** (details in the sections below):
1. ~~`crystal_from_sites`~~ and its stage B (done): `dc.Structure`
   (`build`, `from_cif`, `to_cif` through gemmi) and
   `Crystal.find_symmetry()` through spglib (optional dependency, extra
   `symmetry`); notebook `python/examples/asymmetric_unit_and_symmetry.ipynb`.
2. ~~`cut()`, `replace()`, `remove()`, `thermal_displacements()`,
   `transform()`, `snapshot()`~~ (done), then the chem analysis (section 3).
3. ~~File I/O, `dc.io`, and the DISCUS crystal-I/O bugs~~ (done: prep_anis,
   rotated tensors on save, CIF `original`, SHELX export, old `.cell`
   fractions, LAMMPS, CrystalMaker and VASP; bug table below).
4. The option E pilot with benchmarks (section 2).
5. WP4: single-crystal Fourier as the first vertical slice.

**Watch out for:**
* `Crystal.atoms()` is cached: calling it does not load that crystal into
  DISCUS again. Before a raw `run_macro` on a crystal, call a method that
  loads it (any analysis or editing method), as the chem tests do.
* The DISCUS crystal-I/O bugs in the table below are all fixed (Dec 2026),
  including `occupancy:clear`, vacancies in `.stru` files and `replace`
  with displacement tensors.
* `dc.session()._c` (the C interface) acts on whatever crystal DISCUS holds
  *now*; a `Crystal` method may load another crystal first. In tests, read
  what you need right after loading.
* A C-interface function that runs DISCUS code must list its errors with
  `errlist_discus` (`diffuse_capi.f90`), not `errlist`: outside a `discus`
  section the suite's table is used and APPL errors read "No error message".
* A new C function needs: the Fortran in `diffuse_capi.f90`, the
  declaration in `diffuse_core.h`, an entry in `_SIGNATURES` in `_core.py`,
  a call in `tests/python/test_capi.py` (a wrong signature crashes rather
  than raising), and the API version raised in all three places.
* Properties set from Python live on the `Crystal` (`_properties`) and are
  applied again by `_ensure_loaded` after it reloads a file or arrays. A
  `Crystal` backed by DISCUS internal storage (`_stored`, the editing
  methods) already holds `cr_prop`; editing leaves `_properties` None. `_atom_mask()` in `crystal.py` is the one reader of an
  `atoms=` argument (names, boolean mask, 0-based indices): editing
  methods use it too. DISCUS's powder, PDF and Fourier do not filter by
  property; `save`, `export`, `plot`, `find`, MMC and decorate do.
* Reading a crystal back from internal storage runs `reduce_atoms`, which
  numbers atom types by first appearance: names, B and tensors are kept,
  type numbers may change. Compare by name.
* DISCUS keeps a displacement tensor per atom (`cr_iscat(3,:)`), separate
  from the atom type; `prep_anis` (on reading) sets a type's B from it.
  Changing an atom's type must also change its tensor entry:
  `dc_set_atom_types` does it for isotropic types, DISCUS's `replace`
  does not.
* `dc.io.read` for DISCUS's `import` formats copies the file to
  `session().workdir / "import"`, runs `import`, and reads the one
  `.cell`/`.stru` file it wrote; `Crystal.path` is the original file and
  `Crystal._read_as` the format and options, so `_ensure_loaded` imports
  it again. Crystals from xyz, VASP or ASE are made by `make_crystal`
  (reloaded from their arrays); their `path` is only their label.
* Each new feature gets a notebook in `python/examples/` that shows it
  (Thomas, Dec 2026), committed without outputs.
* Every behaviour change is checked against DISCUS doing the same from a
  file (round trips, identical calculations); bugs found go in as strict
  xfail tests.

**Environment:** the DiffuseCode cloud environment's setup script installs
the compilers, libraries and Python packages and builds DISCUS in
`DiffuseCode/build` (log in `/tmp/diffuse_build.log`), so the commands in
`CLAUDE.md` work at once. If the build failed there, run them by hand.

## Where WP3 stands

Through the C interface (`python/diffuse_capi.f90`, `python/diffuse_core.h`,
version 4; Python in `python/diffuse/_core.py` and `crystal.py`):

| | out of DISCUS | into DISCUS |
|---|---|---|
| cell, space group, atoms, types, B, occupancy | `Crystal.atoms()`, `atom_types()`, `space_group` | `dc.make_crystal()` |
| anisotropic displacement parameters | `Crystal.adps()` (per atom, symmetry-rotated) | `make_crystal(u_aniso=...)` |
| molecules | `Crystal.molecules()` | `make_crystal(molecules=...)` |
| ASE | `Crystal.to_ase()` (with names and tensors) | `dc.from_ase()` |
| asymmetric unit + space group | `Crystal.asymmetric_unit()` | `dc.crystal_from_sites()`, `dc.crystal_from_cif()` |

Every direction is checked against DISCUS reading the same data from a file:
identical arrays in round trips, and identical powder patterns, Fourier maps
and PDFs. `Crystal.save()` (`.stru`, `.h5`) and `Crystal.export()` (CIF,
SHELX, RMCProfile, VASP, Scatty) are in place, each tested by reading back
what it writes (`tests/python/test_crystal_save_export.py`); `save()`
writes the same bytes as the `discus_suite` binary. `dc.io` reads and
writes every format in one place, including DISCUS's imports (SHELX,
RMCProfile, LAMMPS, CrystalMaker), VASP, xyz and any ASE format
(`tests/python/test_io.py`).

### DISCUS bugs found so far (crystal I/O)

Open bugs are kept as strict xfail tests (they turn red once fixed); fixed
ones keep their test, which now checks the right behaviour.

| Bug | Effect | Test |
|---|---|---|
| **Fixed** (Dec 2026, `discus_prep_anis.f90`): `read stru` set the displacement tensors of the first 5 × (atoms per cell) atoms only (`prep_anis`); later atoms kept tensor 1. Now later atoms take the ADP type of the first atom with the same type and symmetry operation (a second pass does any other) | a saved supercell with anisotropic ADPs reads back with wrong tensors: a Fourier map changes by up to 3 %; isotropic crystals only report it wrong (`adps()`), their calculations use B | `test_save_anisotropic_supercell` |
| **Fixed** (Dec 2026, `discus_save.f90`, `structur.f90`): `save` wrote one atom type per distinct tensor, `read stru` assigned atoms by name, B and occupancy. When a type has several tensors, `save` now writes each atom's U_ij (`format numbers,XYZBPMMOSU`, already known to the reader) and `read stru` picks the type by it; other crystals are saved as before (still byte-identical to the old output) | symmetry-rotated tensors are lost (236 of 384 atoms, anatase 4×4×2) | `test_save_and_read_keep_rotated_tensors` |
| **Fixed** (Dec 2026, `discus_plot_export.f90`): `export cif` with `spcgr:original` listed the whole unit cell with the space group's operations; it now lists the asymmetric unit (atoms of operation 1, first unit cell) | readers (DISCUS, gemmi) generate 80 atoms for anatase instead of 12 | `test_export_cif_original_space_group` |
| **Fixed** (Dec 2026, `discus_export.f90`): `export shelx` wrote the whole unit cell with LATT/SYMM; it now writes the asymmetric unit (the 0.5 occupancies are SHELX's site factors, right for the asymmetric unit) | re-imported CuO has 32 atoms instead of 8 | `test_shelx_export_import_round_trip` |
| **Fixed** (Dec 2026, `atom_line.f90`): `.cell` files in the old format read fractions such as 1/3 as 1. (list-directed input stops at `/`); a value that is not a plain number now goes through the expression evaluator | silently wrong positions | `test_cell_legacy_format_reads_fractions` |
| **Fixed** (Dec 2026, `structur.f90`, `readcell_supercell`): `read cell ..., occupancy:clear` given explicitly kept the occupancies (only a missing option cleared them); now both clear, the warning stays for the default only | partial occupancies survive although clearing was asked for | `test_read_cell_explicit_clear_clears_occupancy` |
| **Fixed** (Dec 2026, `discus_prep_anis.f90`, `atom_line.f90`): `read stru` of a `.stru` with vacancies set B of type 0 to 1 (`prep_anis` set B of every atom's type from its tensor, vacancies included); saved again and read, the vacancies became a new atom type `VOID`. `prep_anis` no longer changes B of type 0, and `atom_get_type` reads an atom named `VOID` as a vacancy whatever its B (older files) | vacancies turn into atoms named VOID after two file round trips | `test_vacancies_survive_stru_files`, `test_vacancies_with_b_in_old_stru_files` |
| **Fixed** (Dec 2026, `discus_reduce.f90`): `reduce_atoms` treated vacancies as atoms named VOID with B and occupancy of type 0 | after reading a crystal back from internal storage (or a file), the next save/read made vacancies a real atom type | `test_snapshot_of_a_crystal_with_vacancies` |
| **Fixed** (Dec 2026, `transfrm.f90`): `tran` made the crystal P1 but kept each atom's symmetry-operation number (`cr_iscat(2,:)`) | a transformed crystal could not be read back from internal storage (`prep_anis`: singular matrix or "Uij do not comply with Wyckoff symmetry") | `test_transform_loads_again_with_the_same_powder_pattern` |
| **Fixed** (Dec 2026, `do_find_mod.f90`): `do_find_env` sorted the neighbour list (`atom_env`, `atom_pos`, `atom_dis`) by distance but left `res[]` (the distances) in the old order | every caller reading `res_para(k)` with `atom_env(k)` paired a neighbour with another neighbour's distance: `chem blen` mixed up the atom-type pairs (wrong means and counts per pair; the total was right) | `test_bond_lengths_match_chem_blen` |
| **Fixed** (Dec 2026, `chem.f90`): `chem blen` started the minimum bond length at 0 | the reported minimum was always 0 | `test_bond_lengths_match_chem_blen` |
| **Fixed** (Dec 2026, `chem.f90`): `chem bval` set error -75 before the element lookup and never cleared it, took the neighbour's element from the centre atom, and found no parameters for an anion centre (the table lists the cation first) | `bval` failed for every atom | `test_bond_valence_matches_chem_bval` |
| **Fixed** (Dec 2026, `chem.f90`): `chem_set_neig` grew the correlation arrays but never the arrays of distance definitions (`alloc_chem_dist`: `chem_rmin`, `chem_rmax`, `chem_cang` ...), nor `chem_dir` | a second `set neig, dis` (or `number:2`) wrote past their end: heap corruption and a crash some commands later | `test_many_distance_neighbourhoods` |
| **Fixed** (Dec 2026, `chem.f90`): `corr disp` with `dir, all` divided by the displacement projected on the other atom's instead of the whole displacement (and used 1 for the first atom) | perfectly correlated displacements gave 0.92 instead of 1; not the correlation coefficient the help describes | `test_displacement_correlations_exact`, `test_thermal_snapshot_matches_numpy` |
| **Fixed** (Dec 2026, `metric.f90`): `project` (`do_proj`) computed the part of u along v as `v / (u·v) / (v·v)` instead of `v (u·v) / (v·v)` (the commented-out old loop had it right) | `res[1..3]` of `project` were wrong; the perpendicular part and the angle were right | `test_discus_project_parallel_part` |
| **Fixed** (Dec 2026, `structur.f90`): `import lammps` wrote the title line of the `.stru` file from an uninitialised variable | garbage in the title: `read stru` fails (error -89) | `test_read_lammps_triclinic_box` |
| **Fixed** (Dec 2026): `import lammps` handled only triclinic boxes (`BOX BOUNDS xy xz yz`) | an orthogonal box leaves the lattice parameters unset | `test_read_lammps_orthogonal_box` |
| **Fixed** (Dec 2026): `import cmaker` read the lengths a, b, c twice and never the angles; a line it cannot read stops the program (no `iostat`) | angles 0: `read cell` refuses the cell (error -93); a malformed file ends the Python process | `test_read_cmaker` |
| **Fixed** (Dec 2026, `discus_export.f90`): `export vasp` wrote the VASP 4 layout, without the line of element symbols, and atoms of several types with one name out of the order of the counts | ASE and VASP 5+ cannot tell the elements (ASE guesses them from the title line, which works for CuO by luck) | `test_vasp_export_read_back` |
| **Fixed** (Dec 2026, `modify_mod.f90`, new `set_replaced_adps` in `discus_prep_anis.f90`): DISCUS `replace` changed an atom's type but not its displacement-tensor entry. A replaced atom now gets its new type's tensor: B for an isotropic type; for an anisotropic one the tensor of an unchanged atom with the same type and operation, or the type's U_ij turned by the atom's operation. A type made by `replace NI, PT, all, ...` takes U_ij as well as B of the old type. `dc_set_atom_types` uses the same routine (no work-around in Python any more) | a replaced atom kept the old atom's tensor: wrong `adps()` and `ther`, and B reset on reading back | `test_replace_b_iso_tensors`, `test_discus_replace_sets_tensors`, `test_discus_replace_anisotropic_tensors` |

Since the fixes to `prep_anis` and `save` (Dec 2026), saved `.stru` files
with anisotropic supercells and symmetry-rotated tensors read back exactly;
`dc_set_crystal` no longer needs its own work-around for `prep_anis`.

`make_crystal` takes **every atom**: the space group is recorded (Fourier
symmetry, export), not applied. That is right for anything built or changed
in Python, but it leaves out the crystallographer's usual description.

## 1. An asymmetric unit and a space group from Python

**Status (Dec 2026): stage A done** as `dc.crystal_from_sites(lattice,
space_group, sites, origin_choice=, setting=, supercell=, merge_types=,
tolerance=, occupancy="keep"|"clear"|"apply")`, `dc.crystal_from_cif` and
`Crystal.asymmetric_unit()` / `composition()`. Decisions taken: each site is
its own atom type, as in a `.cell` file without types in its header
(`merge_types=True` merges equal ones); occupancies are kept by default
(`read cell` clears them); the supercell is centred as `read cell` does it;
a CIF with only an H-M symbol is read in origin choice 1, as DISCUS does;
molecules in the asymmetric unit are not taken yet. **Stage B done** too:
`dc.Structure` and `Crystal.find_symmetry()` (spglib; atoms are told apart
by name, B and occupancy; tensors are turned into spglib's standard cell;
tests in `tests/python/test_wp3_structure_symmetry.py`, where the golden
structures built back must give the same interatomic distances). The text below is the
original plan.

### What it is

A function that takes what a CIF or a `.cell` file holds, from Python:

```python
cr = dc.crystal_from_sites(
    lattice=(3.785, 3.785, 9.514, 90, 90, 90),
    space_group="I41/amd", origin_choice=1,          # or setting="abc", "cab" ...
    sites=[  # name, x, y, z, and optionally B or U, occupancy, label
        dc.Site("TI4+", 0, 0, 0,      u=(0.004, 0.004, 0.006, 0, 0, 0)),
        dc.Site("O2-",  0, 0, 0.2081, u=(0.003, 0.008, 0.005, 0, 0, 0)),
    ],
    supercell=(10, 10, 4),
)
```

DISCUS applies the space group (equivalent positions, rotated tensors), takes
out duplicates on special positions and builds the supercell, exactly as
`read cell` does for a file. Names in the method: `crystal_from_sites` (or
`dc.Structure(...).build(supercell)` if a separate asymmetric-unit object
turns out useful, see below).

### What it gives that `make_crystal` does not

* **The crystallographic description itself:** sites with their Wyckoff
  multiplicity, the space group applied by DISCUS's own routines (the ones
  the golden tests check against gemmi), and the symmetry operation each
  atom came from (`cr_iscat(2,i)`), which DISCUS uses for the anisotropic
  ADPs and for site-resolved analyses.
* **Symmetry-correct tensors:** a tensor given once per site is rotated for
  each equivalent atom (with `make_crystal`, Python would have to do it).
* **CIF without a file:** gemmi reads the CIF (any dialect gemmi handles),
  Python passes the asymmetric unit to DISCUS: no temporary file, full
  control over occupancies, labels and settings, and a clear error if a
  setting is not one DISCUS knows.
* **Sites as DISCUS sees them:** the per-site atom types that `.cell` files
  give (see the `types` label of `make_crystal`), and `as_*` (DISCUS's
  asymmetric-unit list), which some menus use.
* **A starting point for disorder:** site occupancies below 1 and mixed
  sites, kept per site, then decorated or relaxed by DISCUS (MMC, RMC).

### How DISCUS does it, and what the C function must repeat

`read cell` (`do_readcell` → `readcell` in `discus/prog/structur.f90`):

1. Header (`stru_readheader`): name, space group (`spcgr_no`: number,
   crystal system, origin choice, setting `cr_set`), lattice, atom types,
   B, occupancy, anisotropic tensors per type.
2. `setup_lattice` and `get_symmetry_matrices` (the operations of the space
   group in the chosen setting).
3. For each site: `firstcell` (into the first unit cell), then `symmetry`
   (`spcgr_apply.f90`): the equivalent positions, each with the index of its
   operation; a molecule in the asymmetric unit is expanded as a whole.
4. `test_identical`: atoms closer than a tolerance (special positions)
   are merged.
5. The supercell: the unit cell copied `cr_icc` times; `cr_ncatoms`,
   periodic boundaries (`chem_period`, `chem_quick`).
6. `prep_anis` (tensors per atom), `guess_atom_all`, `test_mole_gap`,
   stack reset.

A C function `dc_set_cell(lattice, spcgr, origin, setting, ntypes, names,
biso, occ, has_anis, anis, nsites, pos, type, icc)` calls these routines in
memory (no file), the same way `dc_set_crystal` follows `read stru`. The
difference: steps 3–5 are DISCUS's own symmetry code, not ours.

### Points to settle

* **Origin choice and settings** (e.g. `Fd-3m` origin 1 or 2, monoclinic
  `b`/`c` unique, rhombohedral `R` axes): DISCUS's `spcgr_no` decides from
  the symbol, the lattice and an optional origin parameter; the Python side
  must pass them explicitly and fail clearly otherwise.
* **Tolerance for special positions** (`test_identical`) and what to report
  when a site is duplicated (CIFs with rounded coordinates).
* **Partial occupancy:** DISCUS keeps one occupancy per atom type; mixed
  sites (two elements on one site) are two types on the same position.
* **Molecules in the asymmetric unit:** `read cell` expands them; the first
  version takes atoms only, molecules follow.
* **An asymmetric-unit object** (`dc.Structure`: lattice, space group,
  sites, with `.build(supercell)`, `.to_cif()`, `from_cif()` through gemmi):
  useful as the editable description users keep; decide after the first
  version.
* **spglib, the other direction:** finding the space group and asymmetric
  unit of a P1 crystal (`Crystal.find_symmetry()`), e.g. after ASE or a
  relaxation. Separate, small, optional.

### Tests

* The nine golden `.cell` structures: `crystal_from_sites` with the sites of
  the file gives identical arrays (positions, types, tensors, symmetry
  operation per atom) and identical powder, Fourier and PDF results.
* The same sites expanded by gemmi (already used in `test_wp3_structures`):
  the same set of positions for every space group in the test list.
* Anisotropic tensors on special positions: DISCUS's Wyckoff check
  (`test_symm`) accepts allowed tensors and refuses others with a clear
  error.
* CIF → gemmi → `crystal_from_sites` against `read_structure("x.cif")`.

**Effort:** about 2–3 days for the C function, the Python API and the tests;
the asymmetric-unit object and spglib about 1–2 days more.

## 2. The option E pilot, with benchmarks against the Fortran

Option E (`WP2_Binding_Decision.md`) is to move DISCUS's physics out of
Fortran gradually, behind the C interface. Before deciding anything larger,
the pilot measures what it costs and what it gives, on one kernel.

### Questions it answers

1. Can a rebuild give **the same results** as the Fortran (to rounding),
   checked by the golden tests?
2. How **fast** is it, on one core and on all cores, against the Fortran's
   OpenMP code, for small to very large crystals?
3. How much **effort** was it (hours, lines, build complexity), and how
   readable and maintainable is the result?
4. What does a **GPU** offer for this kind of kernel (later step)?

### The kernel: the Debye powder pattern

`powder_debye_hist_cart` (`discus/prog/powder_pdf_hist.f90`), which
`dc.powder(method="debye")` uses:

1. For every pair of atoms (O(N²), OpenMP over the first atom), the
   distance goes into a histogram per pair of atom types (bin width
   `pow_del_hist`).
2. The histograms are transformed: I(Q) is the sum over type pairs of
   f_i(Q) f_j(Q) times the displacement factors times Σ_r n_ij(r) sin(Qr)/(Qr),
   plus the self term. The Fortran takes sin from a lookup table
   (`sinetab`), not from the exact function.

Why this one: compact (a few hundred lines), compute-bound, already
parallel in the Fortran, covered by golden tests (`02.powder`, the
`dc.powder` tests), central for nanoparticles, and a classic GPU win. The
PDF (`dc.pdf`, the same histograms) comes almost for free once the
histogram is fast; it is the optional second kernel.

### What is built

| Version | How | Built / run |
|---|---|---|
| **Fortran** (reference) | the existing code through `dc.powder` | `libdiffuse_core`, OpenMP |
| **C++** | a C function `dc_debye_cxx(...)` with the same arrays in and out, OpenMP, in the same library | CMake, no new dependency |
| **NumPy** | vectorised over blocks of pairs; the readable reference | pure Python |
| **Numba** | the same loop as the Fortran, `@njit(parallel=True)`, `prange` | `pip install numba` |
| *later:* **GPU** | Numba CUDA or CuPy (same histogram), or JAX | needs a GPU machine |

All versions take the **same input**: the crystal's arrays from
`Crystal.atoms()` / `adps()` (now available), the same Q grid and the same
form factors (taken from DISCUS once, so the comparison is about the
kernel, not about tables). Double precision everywhere.

### Correctness first

* The histogram, bin by bin, against the Fortran's: the integer counts
  must be equal (same bins, same distances in double precision).
* I(Q) against the Fortran: equal to the accuracy of the Fortran's sine
  table (measured first, by running the Fortran transform with the exact
  sine once); each rebuild offers both, the table (for the comparison) and
  the exact sine. The rebuilds agree with each other to about 1e-10.
* The golden tests (`02.powder`, `test_diffuse_api`) run on each version.
* Edge cases: one atom type, many types, vacancies (type 0), partial
  occupancy, a single atom, atoms closer than one bin.

### The benchmarks

A script, `tools/benchmark_pilot.py`, kept in the repository:

* **Crystal sizes:** N = 10², 10³, 10⁴, 10⁵, 10⁶ atoms (built with
  `make_crystal`: fcc Ni and anatase supercells, and a random alloy), up to
  what finishes in reasonable time for O(N²) (10⁶ atoms: 5·10¹¹ pairs, run
  only for the fast versions and noted otherwise).
* **Grids:** Q points 1 000 and 10 000; histogram bins 0.01 and 0.001 Å.
* **Threads:** 1, and all cores (`OMP_NUM_THREADS`, `NUMBA_NUM_THREADS`
  set to the same value); a scaling curve 1, 2, 4, … cores on the largest
  size.
* **Repeats:** each case 5 times after one warm-up; report the median and
  the spread (quartiles). Numba's compile time is measured and reported
  separately, not hidden in the first run.
* **What is timed:** the kernel alone (histogram + transform) and the whole
  call (`dc.powder` including DISCUS's set-up), so set-up costs stay
  visible.
* **Memory:** peak resident memory per case, measured in a separate
  process (`resource.getrusage(RUSAGE_CHILDREN).ru_maxrss`).
* **Recorded with every result:** CPU model, cores, memory, OS, compilers
  and their flags (gfortran, g++), Python, NumPy, Numba versions, the
  DiffuseCode commit. Results go to a JSON file; the script also writes a
  Markdown table and plots (time against N on log axes, speed-up against
  the Fortran, scaling with cores).
* **Where:** correctness on every CI run (small sizes only); the
  benchmarks on the owner's machine(s) and, if available, a cluster node;
  later the same script on a GPU machine. CI runners are shared and noisy,
  so CI does not benchmark.

### Fairness rules

* The same algorithm (pair histogram, then transform) in every version; an
  algorithmically better version (e.g. a cut-off with periodic images, or
  an FFT-based method) is reported separately, not mixed into the
  comparison.
* The same compiler optimisation level for Fortran and C++ (`-O3`; with and
  without `-march=native` reported).
* No I/O inside the timing; warm caches; the machine otherwise idle.

### Effort record

For each version: hours spent, lines of code, new build or install
dependencies, and a short note on what was hard. This is what decides
option E as much as speed does.

### Deciding

The pilot ends with a short report (`migration/OptionE_Pilot_Report.md`)
and a recommendation. A rebuild of more kernels is worth starting if a
version

* matches the Fortran to rounding on all tests,
* is no more than about 1.5× slower than the Fortran on one core, and
  scales as well with cores (or is faster), and
* took effort in line with the estimate (about a week per kernel of this
  size), with code the owner finds clearer to maintain.

A GPU result changes the picture for large crystals and is reported on its
own.

### Plan and effort

| Days | Work |
|---|---|
| 1 | inputs (form factors, Q grid, histogram parameters) from DISCUS through the C interface; NumPy reference; correctness harness |
| 2–3 | C++ version behind a C function, OpenMP; tests |
| 4 | Numba version; tests |
| 5–6 | benchmark script, runs on the owner's machine, plots |
| 7 | report and recommendation |
| later | GPU version on a GPU machine; PDF kernel |

About 1.5 weeks in all, in line with the estimate in the binding decision.

## 3. Crystal methods from the Fortran

DISCUS does most things to "the crystal" through commands and menus; in
Python they belong on `Crystal` (or next to it). A scan of the DISCUS
command table (`discus/prog/discus_kdo.f90`), the command summary in
`discus/prog/appl_dis.hlp` and the sub-menus (save, export, import, chem,
plot) gives the list below. P1: most useful next; P3: later or niche.

### Writing the crystal

| DISCUS | Method | What it gives | Priority |
|---|---|---|---|
| `save` (`.stru`, `internal`, NeXus/HDF5) | `crystal.save(path)` | DISCUS's own format: everything (molecules, properties, ADPs, cells) | **done** |
| `export cif / shelx / rmcprofile / vasp / scatty` | `crystal.export(path, format=...)` | exchange formats; RMCProfile and Scatty are hard to get elsewhere | **done** |
| `plot` (xyz, cif, diamond, jmol, xbs, frames, kupl; selection, bonds, polyhedra) | `crystal.export_view(...)` | files for structure viewers; `view()` covers the interactive case | P3 |
| `storage` (internal, in memory) | `crystal.snapshot()`, `restore()` | fast copy/restore without a file | **done** |

`to_ase()` already writes dozens of formats; the DISCUS writers matter for
`.stru`, RMCProfile and Scatty, and for keeping DISCUS's ADPs and molecules.

### Questions about the crystal (methods returning data)

| DISCUS | Method | What it gives | Priority |
|---|---|---|---|
| `asym` | `crystal.asymmetric_unit()` | sites: name, position, B, occupancy | **P1** (with `crystal_from_sites`) |
| `wyckoff` | `crystal.site_symmetry(position)`, `symmetry_operations()` | symmetry operations at a position, multiplicity, point group | **done** |
| `show` (cell, metric ...) | `metric_tensor`, `reciprocal_lattice` | (`volume`, `lattice_vectors()` exist) | **done** |
| chem `elem` | `crystal.composition()` | counts and fractions per atom type | **P1** |
| `find` | `crystal.find_atoms(center, rmax, rmin, atoms=)` | atoms around a point (`find env`) | **done** |
| chem `neig`, `env`, `coordination` | `crystal.neighbours(...)`, `crystal.coordination(...)` | neighbour lists and coordination numbers, DISCUS's definitions | **done** |
| chem `blen`, `bang` | `crystal.bond_lengths(...)`, `crystal.bond_angles(...)` | bond-length and bond-angle distributions | **done** |
| chem `bval` | `crystal.bond_valence(...)` | bond-valence sums (IUCr bvparm2020) | **done** |
| chem `corr`, `homo`, `disp` | `crystal.correlations(...)`, `crystal.displacement_correlations(...)` | occupancy and displacement correlations: the core of short-range-order analysis | **done** (`corr`; `homo`, `disp` not yet) |
| chem `aver` | `crystal.average_structure()` | the average unit cell of a disordered crystal | **done** |
| `connectivity` | `crystal.connectivity(...)` | DISCUS connectivity definitions (used by MMC and chem) | P2 |
| `property` | `crystal.properties()`, `select()`, `set_property()` | the per-atom flags (normal, molecule, surface, inside, outside ...); user properties by connectivity wait for WP8 | **done** |
| `d2r`, `r2d`, `vprod` | `crystal.to_reciprocal(v)`, `to_direct(v)`, `cross(u, v)`, `length`, `angle` | vector maths in the crystal metric (NumPy) | **done** |
| `project` | `crystal.project(u, v)` | projections in real and reciprocal space | **done** (DISCUS's own fixed, see bugs) |

### Changing the crystal

| DISCUS | Method | What it gives | Priority |
|---|---|---|---|
| `boundary` (hkl planes, sphere, ellipsoid, cylinder) | `crystal.cut(shape=...)` | nanoparticles of any shape from a supercell | **done** |
| `replace` | `crystal.replace(old, new, fraction=)` | random substitution: alloys, doping | **done** |
| `remove` | `crystal.remove(selection)` | vacancies; removing atoms or molecules | **done** |
| `therm` | `crystal.thermal_displacements(seed=)` | displace atoms according to B / U: a thermal snapshot for diffuse scattering | **done** |
| `transform` | `crystal.transform(matrix, origin)` | a new unit cell (supercells, other settings) | **done** |
| `symm` | `crystal.apply_symmetry(...)` | rotate / mirror / translate the crystal or parts of it | P2 |
| `insert`, `append`, `copy`, `switch`, `kick` | `crystal.insert(...)` ... | add, copy, swap atoms and molecules | P2 |
| `perioditize` | `crystal.perioditize()` | make the crystal periodic | P2 |
| `spacegroup` | `crystal.set_space_group(...)` | change the recorded space group | P2 |
| `molecularize`, `demolecularize`, `change` | `crystal.group_molecules(...)` ... | build or dissolve molecules; molecule character | P2 |
| `domain` | `crystal.insert_domains(...)` | domains of another structure | P3 |
| `surface` | `crystal.surface(...)` | find and mark surface atoms | P3 |
| `decorate` | `crystal.decorate(...)` | decorate with molecules or ligands | P3 |
| `waves`, `shear` | `crystal.modulate(...)`, `crystal.shear(...)` | modulation waves, shear | P3 |
| `super` | `crystal.superspace(...)` | superspace description | P3 |
| `purge` | – | DISCUS says "DO NOT USE" | skip |

### Better outside `Crystal`

* **Making a crystal** (functions, next to `read_structure`, `make_crystal`,
  `from_ase`): `read` (cell, stru, lcell, free), `import` (cif, shelx,
  rmcprofile, cmaker, lammps, nexus), `free` → `dc.empty_crystal(lattice,
  space_group)`.
* **Calculations** (functions taking a crystal): `fourier`, `powder`, `pdf`
  (exist), `patterson`, `inverse`, `diff-four`, `exp2pdf`; `output` writes
  results, not the crystal. Methods such as `crystal.powder(...)` could be
  added as shortcuts.
* **Simulations** (classes returning a new `Crystal`): `mmc`, `rmc`,
  `stack` (stacking faults), `place_molecule`.
* **Session settings**: `reset`, `seed`, `define`, `echo`.

### Design questions to settle first

1. **New crystal or change in place?** DISCUS changes its one crystal; in
   Python, `cut()`, `replace()` and the like should return a new `Crystal`
   and leave the original as it was. Possible now: after the DISCUS
   command the result comes back through the arrays (`make_crystal` in
   reverse).
2. **Selections:** DISCUS's `select` / `deselect` state per menu becomes
   arguments: atom names, a boolean mask, or properties.
3. **Analysis results** as objects with arrays and `plot()`, like
   `PowderPattern` and `FourierMap`.
4. **Python or DISCUS?** Some are easy in NumPy now (remove or replace by
   mask, composition, vector maths). Wrap DISCUS where it keeps molecules,
   properties and ADPs consistent, or where the physics lives
   (correlations, `therm`, `boundary`, MMC).

**First batch (proposal):** `save()` and `export()` (done, Nov 2026);
`composition()` and `asymmetric_unit()`; `cut()`, `replace()`, `remove()`,
`thermal_displacements()`; then the chem analysis (neighbours, bond
lengths, correlations) as one block.

## Order of the next steps (proposal)

1. `crystal_from_sites` (asymmetric unit + space group), with the gemmi
   CIF path; `asymmetric_unit()` and `composition()` with it.
2. The rest of the first batch of crystal methods (section 3): `cut()`,
   `replace()`, `remove()`, `thermal_displacements()`, then the chem
   analysis.
3. The option E pilot as above (it needs `make_crystal`, `atoms()` and
   `adps()`, which are in place).
4. Then, depending on the pilot, WP4 (single-crystal Fourier as the first
   vertical slice) on the Fortran or on a rebuilt kernel.
