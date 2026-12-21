# Structure refinement fixes and speed-ups (`perf/refine`)

This branch is based on `tproffen/DiffuseCode` `master` at `6fd5f33` (28 Oct 2026). Every
commit was tested against its parent on both Ubuntu 24.04 (gfortran 13.3) and WSL2 Ubuntu
22.04 (gfortran 11.4), including MPI tests with OpenMPI in both environments.

Against `tproffen/DiffuseCode:master` at `e92f953`, only item 9 (`0d73677`) is partially
merged upstream (`ec310c1` fixed `gen_hdf5_write`; `gen_hdf5_nexus_scattering` is still
pending). Items 1–8 are not in upstream `master` yet.

## Overview

Each REFINE cycle runs the user macro at the current parameters and again for every
derivative (2 per parameter for 3-point, 4 for 5-point). In practice each run is a full
DISCUS simulation, so macro runs dominate runtime. REFINE also relies on identical random
streams across all runs of a cycle and on MPI workers returning their full dataset.

This branch fixes six bugs across REFINE, RMC, KUPLOT, and HDF5 output, cuts out redundant
macro runs (bit-identical output), and adds an opt-in one-sided derivative mode (`points:2`).

## Summary of changes

| # | Commit | Change | When active | Upstream (`master` @ `e92f953`) |
|---|---|---|---|---|
| 1 | [`2e95b93`](https://github.com/jmsweng/DiffuseCode/commit/2e95b93200d1ac5e69d3d3381b0b73568995444a) | Fix MPI 5-point derivative step sizes | `points:5` under MPI | Not yet merged |
| 2 | [`df2b814`](https://github.com/jmsweng/DiffuseCode/commit/df2b814a1a2827707554d04863aaa3ae9fea2269) | Reset `GASDEV` cache in `put_seeds` | Models using Gaussian RNG after seed restore | Not yet merged* |
| 3 | [`a299cfa`](https://github.com/jmsweng/DiffuseCode/commit/a299cfa8f959847a922973584e85110f891c6107) | Fix RMC with `set lots` | RMC with `set lots` | Not yet merged |
| 4 | [`368094c`](https://github.com/jmsweng/DiffuseCode/commit/368094c69bb13408ab19cffe60fd833bf067fec5) | Compute `MAX(dP/sig)` from parameter sigmas | Always | Not yet merged |
| 5 | [`5d65bcb`](https://github.com/jmsweng/DiffuseCode/commit/5d65bcbf9453886feafc13f36d45ac729db8a044) | Skip repeated centre run after derivatives | Always, except plot macro or MPI | Not yet merged |
| 6 | [`863bb4f`](https://github.com/jmsweng/DiffuseCode/commit/863bb4f238d17c6db40b1540877adc91e9eed19c) | Compute derivatives only for accepted steps | Always | Not yet merged |
| 7 | [`f40b2b5`](https://github.com/jmsweng/DiffuseCode/commit/f40b2b54cbaa58080d57d921874db1af38e50acf) | Add opt-in one-sided derivatives (`points:2`) | `newparam ..., points:2` | Not yet merged |
| 8 | [`d1edc81`](https://github.com/jmsweng/DiffuseCode/commit/d1edc81ef788dfd7630f263121ec92ef644bc596) | Fix truncated KUPLOT return data under MPI | MPI refinement of KUPLOT/NIPL data | Not yet merged |
| 9 | [`0d73677`](https://github.com/jmsweng/DiffuseCode/commit/0d7367726ee5b78d346c22497c0b02928d27ca29) | Initialize `hdferr = 0` before HDF5 state check | Any HDF5 write after the first | Partial (`ec310c1` fixed `gen_hdf5_write`; `gen_hdf5_nexus_scattering` pending) |

\* On upstream's separate `claude-python-app` branch, PR #51 moved `gset` into `random_mod`
for Python's `random_state()`, but Fortran `put_seeds` still does not reset `iset`.

Diffstat vs. `6fd5f33`: 9 source files changed, +232 / −70 lines. Each commit builds on its
own; items 5 → 6 → 7 depend on one another, while any prefix of the series can be merged.

## Details and behavior changes

Items 5 and 6 are bit-identical. Items 1, 2, 3, 4, 8, and 9 change outputs only where the
old code was wrong.

### 1. MPI derivative step sizes (`refine/prog/refine_run.f90`)

In `refine_calc_deriv_mpi`, three assignments wrote `delta = ...` (overwriting the whole
array) instead of `delta(k) = ...`. Because 5-point derivatives divide by `delta(k)` after
all workers return, every parameter used the last parameter's step size. In a 2-parameter
`points:5` MPI fit, cycle 0 χ²/(N−P) was 244 before and 0.50458 after (matching serial).
Serial runs and `points:3` under MPI are unaffected.

### 2. Seed restore for Gaussian random numbers (`lib_f90/random_state_mod.f90`, `refine/prog/refine_random_mod.f90`)

`put_seeds` restored the `RANDOM_NUMBER` state without clearing the cached second value of
the Box-Muller generator `GASDEV` (`iset`/`gset`). Whenever a run drew Gaussian numbers after
a seed restore (`gran()`, thermal displacements, MC), the first value depended on prior state,
making derivatives noisy. In a test fit with `gran(0.02)` noise, the fit previously wandered
21 cycles to a wrong minimum (χ² = 7992); afterward it converges in 4 cycles to the true
minimum (χ² = 76). Deterministic runs and uniform-only runs are unchanged; runs using
Gaussian RNG with fixed seeds remain reproducible, though with different (correct) numbers.

### 3. RMC with lots (`discus/prog/rmc_sup_mod.f90`)

Five bugs broke RMC when `set lots` was enabled: `rmc_inlot` checked `ilots` (Fourier) instead
of `rmc_ilots` so no moves occurred unless `fourier lots` was also set; its periodic wrap
could never trigger; `rmc_strucf` added every move to lot 1; `rmc_inten` counted lot 1 twice;
and `rmc_calc_scat` averaged over `num(1)×num(1)` instead of `num(1)×num(2)`. On Cu 6×6×6
(one `hk0` plane, 300 accepted moves), incremental and recomputed χ² now agree to 8e-8 (they
differed by 0.5 % with `fourier lots`). Runs without lots are unchanged; earlier RMC results
using lots should not be reused.

### 4. `MAX(dP/sig)` convergence measure (`refine/prog/refine_run.f90`)

`refine_mrq` divided parameter shifts by `SQRT(cl(k,k))`, but after `mrqmin`, `cl` holds the
curvature matrix rather than its inverse. Printed `MAX(dP/sig)` values were far too small
(5e-3 when the actual shift was 215 σ), letting convergence criterion 1 (`pshift`, default
0.005) stop fits prematurely. It now divides by the parameter sigma from the covariance
matrix and skips parameters with `dp(k) = 0`. Fits stopping on criterion 1 may run more
cycles; fits stopping on χ² finish on the same cycle with identical parameters, esd's, and χ².

### 5. Skip repeated centre run (`refine/prog/refine_run.f90`, `refine/prog/refine_random_mod.f90`)

After computing derivatives, `refine_theory` re-ran the macro at the centre point to restore
program state. This is now skipped unless a per-cycle plot macro (`run ..., plot:`) or MPI is
active; otherwise the RNG state is restored directly. This commit also fixes an out-of-bounds
read for single-parameter fits (`gl_is_der(1) .and. gl_is_der(2)`). Saves 1 macro run per
cycle with bit-identical results.

### 6. Derivatives only for accepted steps (`refine/prog/refine_run.f90`)

`mrqmin` previously computed full derivatives at every trial point and threw them away when
χ² did not improve. Trial points are now evaluated with a single macro run; derivatives are
computed only if the step is accepted, reusing the trial run as the centre. A rejected step
costs 1 run instead of 2N+1 (3-point) or 4N+1 (5-point), with bit-identical results.

Together, items 5 and 6 change only how many times the user macro executes (which only matters
if your macro has side effects such as counters, appended logs, or files written per call).
Analytic derivatives are unaffected.

### 7. One-sided derivatives, `points:2` (`refine/prog/refine_run.f90`, `refine_add_param.f90`, `refine_err_appl.f90`, `appl_ref.hlp`)

Adds opt-in forward differences `(f(p+h) − f(p))/h`, requiring N extra runs per Jacobian
instead of 2N. The default remains `points:3`. Supported in both serial and MPI paths; the
help text and invalid-`points:` error message were updated accordingly. Best suited to smooth
parameters such as scale factors, since the truncation error is O(h) rather than O(h²).

### 8. KUPLOT return dataset for MPI master (`kuplot/prog/kuplot_exit.f90`)

MPI workers write their final KUPLOT dataset to `DISCUS_SUITE_DERIVATIVES/data.nnnn`.
`kuplot_exit` called `check_form` with no limits, which leaves H5 limits at zero, causing
`do_save` to write only the single point at x = 0 for any dataset not loaded from HDF5. The
master loaded a 1×1×1 dataset and failed with `All derivatives are zero`.

### 9. Uninitialized `hdferr` in HDF5 writes (`lib_f90/hdf_write.f90`)

When the HDF5 library was already open, `hdferr` was tested without being initialized, so
subsequent writes could fail with a spurious `Error opening file`. `hdferr = 0` is now set
before the check in both `gen_hdf5_write` and `gen_hdf5_nexus_scattering`.

## Macro-run counts

Counts below are for a 4-parameter Gaussian fit with fixed seeds (KUPLOT-only model):

| Case | Base (`master`) | After 4 | After 5 | After 6 | After 7 |
|---|---|---|---|---|---|
| Easy start | 52 | 52 | 46 | 46 | 46 |
| Far start (6 of 15 steps rejected) | 162 | 162 | 145 | 97 | 97 |
| 25 fixed cycles (13 rejected) | 262 | 262 | 235 | 131 | 131 |
| With `gran()` noise | 222 | 52 | 46 | 38 | 38 |
| Noise, 25 fixed cycles | 262 | 262 | 235 | 91 | 91 |
| 5-point derivatives | 92 | 92 | 86 | 86 | 86 |
| `points:2` (easy / far / noise) | error | error | error | error | 26 / 63 / 22 |

Parameters, esd's, and χ² are unchanged across columns for the deterministic cases. The noise
rows drop after commit 2 because the fit converges cleanly.

## Validation

### Serial (commits 1–7)

Each commit was compared against its parent across the 4-parameter Gaussian suite (easy
start, far start, 25 fixed cycles, `gran()` noise, `points:5`, `points:2`) and an RMC test
on Cu 6×6×6 (with box lots and with `fourier lots`), checking cycle tables, parameters,
esd's, χ², and macro-run counts. All checks passed in both test environments with identical
run counts.

### MPI (commits 1, 8, 9, and speed-ups under MPI)

An MPI build of the branch tip was run serially and with `mpirun -n 5` (4 workers) on four
fits: `det` (easy start, 3-point), `far` (far start with rejected steps), `p5` (5-point,
16 derivative runs per cycle), and `p2far` (`points:2`, far start). All four matched serial
cycle counts and parameters to within 1e-4 relative, with no errors and all worker logs
present. Reintroducing bug 1 on `p5` produces cycle 0 χ²/(N−P) = 365.29 versus 109.18
serial, confirming the test catches the regression.

Two practical quirks when running MPI refinements manually:

- Without a controlling TTY, `discus_suite` fails to detect its parent via `ps j` and
  silently falls back to serial mode. Run `mpirun` under `script -qec "..." /dev/null` and
  verify that `DISCUS_SUITE_DERIVATIVES/LOGFILE.*` files are created.
- MPI workers start with an empty KUPLOT state, so the work macro must create its own data
  (e.g., `func ..., -5, 5, 0.1`) rather than assuming a preloaded dataset.

### Not tested

- MPI with 3D DISCUS models (`lh5` data); MPI checks used a KUPLOT model.
- Multi-dataset REFINE (`mrqcof` loops over dataset 1's size for all sets).
- RMC with ellipsoidal lots (only box lots, with and without `fourier lots`, on one `hk0` plane).
- `points:2` and `points:5` with multiple datasets.

## Left out of this branch

- Sending the centre run together with derivative runs under MPI.
- Broyden-type Jacobian updates.
- Avoiding full-array amplitude copies (`rmc_csf` / `rmc_csf_new`) on every RMC move. A
  `MOVE_ALLOC`-based version was implemented in `80ea6bb` and reverted in `41b21e2`. It gave
  bit-identical output on three small RMC tests (201×201 grid, 864 atoms: −9.9 % instructions,
  ~5 % wall time), but most of the cost is the two `four_strucf` calls per moved atom rather
  than the copies (~8.6 %). Because swapping the arrays alters an implicit contract across old,
  lightly tested RMC code and only box lots on one plane were tested, it was kept out of the
  branch. You can inspect it with `git show 80ea6bb` or apply it with `git cherry-pick 80ea6bb`.
- Reproducible single-value `seed <n>` (other seed words still come from the clock on
  `master`, so tests set all 8 words). Upstream fixed this on its separate `claude-python-app`
  branch in `216d40d`.

## Test kit

The validation scripts, inputs, and per-commit notes are stored at tag
`perf-refine-handoffs-final` under `handoffs/perf-refine/` (start with its `README.md` and
`00_SETUP.md`).
