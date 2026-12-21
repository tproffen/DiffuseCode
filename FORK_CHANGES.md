# Changes on this fork (`jmsweng/DiffuseCode`)

This fork of [tproffen/DiffuseCode](https://github.com/tproffen/DiffuseCode) collects two
sets of changes—one for DISCUS Fourier / 3D-ΔPDF calculations and one for structure
refinement—developed on separate branches and merged into `master`.

| Branch | Area | Details | Compare with upstream |
|---|---|---|---|
| [`perf/gemm-fourier`](https://github.com/jmsweng/DiffuseCode/tree/perf/gemm-fourier) | DISCUS: 3D diffuse scattering, 3D-PDF / 3D-ΔPDF | [discus/benchmarks/CHANGES.md](discus/benchmarks/CHANGES.md) | [19a214a…perf/gemm-fourier](https://github.com/jmsweng/DiffuseCode/compare/19a214a...perf/gemm-fourier) |
| [`perf/refine`](https://github.com/jmsweng/DiffuseCode/tree/perf/refine) | REFINE, RMC, KUPLOT, HDF5 output | [refine/CHANGES.md](refine/CHANGES.md) | [19a214a…perf/refine](https://github.com/jmsweng/DiffuseCode/compare/19a214a...perf/refine) |

`master` is synced with `tproffen/DiffuseCode:master` at `e92f953` (19 Dec 2026) and
includes two small upstream build fixes: commenting out `discus/prog/hdf_write.f90` in
`discus/prog/CMakeLists.txt` after upstream commit `de3fae9` removed it (matching upstream's
`claude-python-app` commit `413e10a`), and removing 10 trailing commas in
`lib_f90/element_data_mod.f90` (`per_ea1`–`per_eb5`, introduced in upstream `e92f953`). Code
commits on both feature branches are untouched; `perf/gemm-fourier` is based on `19a214a`
(6.23.01) and `perf/refine` is based on `6fd5f33` (28 Oct 2026). The two branches modify
disjoint source files (only `README.md` overlapped).

## 1. 3D diffuse scattering and 3D-ΔPDF (`perf/gemm-fourier`)

| # | Change | When active | Commit(s) | Upstream (`master` @ `e92f953`) |
|---|---|---|---|---|
| 1 | ZGEMM Fourier kernel with exact phases (layers over OpenMP threads) | `-DDISCUS_BLAS=ON` (runtime off: `DISCUS_FOURIER_KERNEL=table`) | `80922b3`, `3d9598f`, `507b2e6` | Not yet merged |
| 2 | Per-plane scratch buffer in serial Fourier kernel (~5× faster, bit-identical) | OpenMP off or 1 thread | `80d0980` | Not yet merged |
| 3 | NUFFT driver rewritten for exact coordinate scaling on any grid (bug fix) | `set technique:nufft` (non-DISCAMB) | `20c16cb` | Not yet merged |
| 4 | Debye-Waller table cache size check, comparison, and cache key fixes | `temp use` | `87c8346` | Not yet merged |
| 5 | Real-to-complex, multithreaded 3D-PDF FFT (4× less memory) | `value 3DPDF` | `ba1cf16` | Not yet merged |
| 6 | Full-volume regression suite, benchmarks, and validation guide | Not part of the build | `80922b3`, `edc8011`, `bd4b738`, `b1761c0`, `41bd9d0` | Not yet merged |
| 7 | CMake: set `DISCUS_BLAS` and `DIFFUSE_FFTW_OMP` via `add_compile_definitions` | Makefile generator with `-DDISCUS_BLAS=ON` | `84d5ee8` | Not yet merged |

On an 8-core Ryzen 7 4800HS (16,384 atoms, 101³ grid, wall clock), runtime drops from
35.0 s to 2.65 s on 1 thread and from 2.21 s to 1.23 s on 8 threads with `-DDISCUS_BLAS=ON`.
Without `-DDISCUS_BLAS=ON`, turbo outputs match upstream.

## 2. Structure refinement (`perf/refine`)

| # | Change | When active | Commit | Upstream (`master` @ `e92f953`) |
|---|---|---|---|---|
| 1 | MPI 5-point derivatives used the last parameter's step size (bug fix) | `points:5` under MPI | `2e95b93` | Not yet merged |
| 2 | Seed restore did not reset the `GASDEV` cache (bug fix) | Models using Gaussian RNG after seed restore | `df2b814` | Not yet merged* |
| 3 | RMC with lots: five bugs affecting moves, lot sums, and averaging (bug fix) | RMC with `set lots` | `a299cfa` | Not yet merged |
| 4 | `MAX(dP/sig)` divided by curvature instead of parameter sigma (bug fix) | Always | `368094c` | Not yet merged |
| 5 | Skip repeated centre run after derivatives (bit-identical) | Except plot macro or MPI | `5d65bcb` | Not yet merged |
| 6 | Compute derivatives only for accepted steps (bit-identical) | Always | `863bb4f` | Not yet merged |
| 7 | Opt-in one-sided derivatives (`points:2`) | `newparam ..., points:2` | `f40b2b5` | Not yet merged |
| 8 | KUPLOT returned only a single point to the MPI master (bug fix) | MPI refinement of KUPLOT data | `d1edc81` | Not yet merged |
| 9 | Initialize `hdferr = 0` before HDF5 state check (bug fix) | Any HDF5 write after the first | `0d73677` | Partial (`ec310c1` fixed `gen_hdf5_write`; `gen_hdf5_nexus_scattering` pending) |

\* On upstream's separate `claude-python-app` branch, PR #51 moved `gset` into `random_mod`
for Python's `random_state()`, but Fortran `put_seeds` still does not reset `iset`.

In a 4-parameter Gaussian test fit, macro runs drop from 52–162 to 46–97 (and from 262 to 131
for 25 fixed cycles). An RMC change to avoid copying scattering amplitudes per move was
tried in `80ea6bb` and reverted in `41b21e2`; see [refine/CHANGES.md](refine/CHANGES.md) for
details.

## Behavior changes to note

- **NUFFT (`perf/gemm-fourier` #3):** Outputs change on grids where `step × unit cells` was
  not an integer and the old code was wrong.
- **Seed restore (`perf/refine` #2):** Runs that draw Gaussian random numbers after a seed
  restore remain reproducible for fixed seeds, but produce different (correct) numbers.
- **`MAX(dP/sig)` (`perf/refine` #4):** The printed column now reflects actual parameter
  sigmas, so fits that previously stopped early on criterion 1 may run more cycles.

See [discus/benchmarks/CHANGES.md](discus/benchmarks/CHANGES.md) and
[refine/CHANGES.md](refine/CHANGES.md) for full details, timings, and test coverage.
