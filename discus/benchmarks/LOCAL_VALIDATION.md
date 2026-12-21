# Local validation guide (`perf/gemm-fourier`)

This guide covers building `perf/gemm-fourier` on your own machine, running the regression
suite, checking production DISCUS macros against `master`, and measuring wall-clock speedups.

Work inside a fresh directory (for example `~/discus_validation/`) and copy any existing
macros, structures, or data files into it so your originals stay untouched.

## 1. Summary of branch changes

| # | Change | Files | When active |
|---|---|---|---|
| 1 | ZGEMM Fourier kernel with exact phases (replaces 2¹⁶ sin/cos table) | `four_strucf_gemm_mod.f90`, `four_strucf_OMP_mod.f90` | `-DDISCUS_BLAS=ON` (layers and volumes; disable at run time with `DISCUS_FOURIER_KERNEL=table`) |
| 2 | Per-plane buffer in serial Fourier kernel | `four_strucf_OMP_mod.f90` | OpenMP off or 1 thread |
| 3 | Debye-Waller table cache fixes | `fourier_sup.f90`, `diffuse_mod.f90`, `discus_allocate_appl_mod.f90` | `temp use` |
| 4 | Real-to-complex, threaded 3D-PDF FFT | `graphic.f90`, top `CMakeLists.txt` | 3D `value 3DPDF` (threaded if `fftw3_omp` is found) |
| 5 | Exact NUFFT coordinate scaling for any grid | `fourier_sup.f90`, `fourier_finufft.f90`, `appl_dis.hlp` | `set technique:nufft` (non-DISCAMB) |

Change 5 fixes a correctness bug. The old NUFFT produced wrong intensities whenever
`step × unit cells` along an axis was not an integer (for example, step 0.2 on 16 cells put
the strongest peak at (−0.8, −0.8, −4) instead of (0, 0, −4)), and its error check could
never trigger. Outputs from affected NUFFT grids are expected to change.

## 2. What is already tested

On Ubuntu 24.04 (2-core Xeon, gfortran 13.3, OpenBLAS) and WSL2 Ubuntu 22.04 (Ryzen 7 4800HS,
gfortran 11.4, OpenBLAS 0.3.28), all 82 checks in `discus/benchmarks/regression/regress.py`
pass for both the default build and `-DDISCUS_BLAS=ON`:

- With `DISCUS_FOURIER_KERNEL=table`, the branch reproduces `master` to ≤1e-12 of the maximum
  (mostly bit for bit) across odd, even, unequal, off-centre, and skewed 3D grids, layers,
  lines, X-ray/neutron/anomalous scattering, isotropic and anisotropic ADPs (one or two
  types), `set aver`, deterministic `lots` (box/ellipsoid, periodic or not), thermal
  displacements, 3D-PDF/3D-ΔPDF, the serial kernel, and a 7-step Debye-Waller cache session.
- GEMM agrees with the rewritten NUFFT to between 1e-8 and 3e-6 of the maximum on every grid
  type. The original lookup-table kernel drifts from both by up to 1e-3 in layers, 2e-3 with
  `set aver`, and ~1 % at weak diffuse points (3e-4 on 3D-ΔPDF).
- The new NUFFT agrees with turbo to ≤3e-6 of the maximum on every grid type and matches the
  old NUFFT where the old scaling happened to be valid.

Things still worth checking locally: your own macros and structures, molecules and vacancies,
electron radiation, the DISCAMB form-factor path, `mode:accumulate`, non-gfortran compilers
(`ifort`/`ifx`, macOS), other BLAS libraries, and larger core counts and grids.

## 3. Build all three binaries

Prerequisites: `gfortran` (or `ifort`/`ifx`) plus a C/C++ compiler, CMake ≥ 3.12, FFTW3
(with `fftw3_omp` if available), HDF5 with Fortran bindings, readline, X11/PNG/zlib, PGPLOT,
a BLAS library (OpenBLAS, MKL, or Accelerate), and Python 3 with `numpy` and `h5py`.

Two upstream CMake quirks to keep in mind: `FC` must be exported in the environment, and
PGPLOT is required even with `-DDIFFUSE_GRAPHICS=OFF` (on Ubuntu: `apt install pgplot5` and
`export PGPLOT_DIR=/usr/lib/pgplot5`). If you already build DiffuseCode locally, reuse your
usual compiler flags and library paths for all three builds.

```sh
mkdir -p ~/discus_validation && cd ~/discus_validation
git clone https://github.com/jmsweng/DiffuseCode src
git -C src checkout perf/gemm-fourier
git -C src worktree add ../src-master master
export FC=$(which gfortran)            # or ifx/ifort
cmake -S src-master -B build-master                && cmake --build build-master -j
cmake -S src        -B build-branch                && cmake --build build-branch -j
cmake -S src        -B build-blas -DDISCUS_BLAS=ON && cmake --build build-blas   -j
```

Confirm the expected compile definitions are present:

```sh
grep -o "\-DDISCUS_BLAS\|-DDIFFUSE_FFTW_OMP" build-blas/discus/prog/CMakeFiles/discus_all.dir/flags.make | sort -u
```

`build-blas` should list both, `build-branch` should list only `-DDIFFUSE_FFTW_OMP` (or
neither if `fftw3_omp` is missing), and `build-master` should list neither. You can also
check which BLAS CMake selected with `grep BLAS build-blas/CMakeCache.txt`.

## 4. Run the regression suite

```sh
R=src/discus/benchmarks/regression
M=build-master/suite/prog/discus_suite
python3 $R/regress.py --ref $M --test build-branch/suite/prog/discus_suite --work work_branch --threads <ncores> | tee regress_branch.txt
python3 $R/regress.py --ref $M --test build-blas/suite/prog/discus_suite   --work work_blas   --threads <ncores> | tee regress_blas.txt
```

Both runs should end with `ALL CHECKS PASSED`. If something fails:

- An `exact` failure indicates a difference in non-GEMM code; inspect the `.log` files in
  `work_*/ref` and `work_*/test_table`.
- An `oracle` failure with `build-blas` points to a GEMM or FINUFFT issue on this platform;
  rerun with `--only <case> --threads 1` to check whether threading is involved.
- `DISCUS ERRORS` lines mean a macro command failed; check the log to see if `ref` fails the
  same way.

## 5. Test your own macros

Pick representative production jobs—ideally covering 3D diffuse scattering, 3D-ΔPDF output,
`set technique:nufft`, `lots`, `set aver`, anisotropic ADPs, molecules, DISCAMB, and
`mode:accumulate`. For each job:

1. Copy the macro and all input files into a dedicated subdirectory.
2. If the macro uses random structure modifications (`replace`, `mmc`, `ther`, `domain`,
   random `insert`, etc.), run generation once, save the structure, and have all three
   binaries read that saved file.
3. Because random lots (`lots box,...,<n>,...`) are not reproducible even in `master`, switch
   temporarily to `lots ..., all, ...` or `lots off` for point-by-point comparisons.
   Otherwise compare total intensity and correlation (expected > 0.999).
4. Write outputs using `form common` so the full volume is saved in double precision.
5. Run the job with the same `OMP_NUM_THREADS` using `build-master`, `build-branch`, and
   `build-blas` (plus `DISCUS_FOURIER_KERNEL=table` on `build-blas` if anything looks off),
   each writing to its own directory.
6. Compare with `python3 $R/compare_outputs.py out_master/ out_branch/` (and `out_blas/`).

Expected differences relative to `master`:

| Run | Expected difference vs. `master` |
|---|---|
| `turbo`, `build-branch` | ≤1e-12 of max (identical) |
| `turbo`, `build-blas` with `DISCUS_FOURIER_KERNEL=table` | ≤1e-12 |
| `turbo`, `build-blas` | ~1e-6 to 1e-3 of max, correlation > 0.9999 (larger with `set aver` because the max is small) |
| `nufft`, any branch build, integer `step × cells` on all axes | ≤1e-6 |
| `nufft`, any branch build, non-integer `step × cells` | Large differences expected (old code was wrong); compare against `set technique:turbo` on the same grid (≤1e-5, or ≤1e-3 for `build-branch`) |
| 3D-PDF / 3D-ΔPDF | Same tolerance as the input intensities |

If an output falls outside these bounds, note the index and `hkl` of the largest difference.
HDF5 `common` files store `data_corner` and `data_increment_vector`, so
`hkl = corner + index · increment`.

## 6. Rechecking earlier NUFFT results

For any saved or published results produced with `set technique:nufft`, compute
`step × unit cells` along every non-flat axis (`step` is the increment vector length in
r.l.u. and `cells` is the crystal size `cr_icc`). If any product is not a whole number, the
old result was wrong and should be rerun with `build-branch` and cross-checked against
`set technique:turbo`.

## 7. Measuring wall-clock performance

Time one or two large 3D jobs with `/usr/bin/time -f %e discus_suite -macro job.mac`, taking
the median of 3 runs on an otherwise idle machine. Subtract the runtime of the same macro
with the `fourier ... run` block removed to exclude start-up and structure loading. Do not
use DISCUS's printed `Elapsed time`, which is `CPU_TIME` summed across all threads. Time
3D-PDF output separately around `output ... run`.

Suggested matrix:

| Build | Settings |
|---|---|
| `build-master` | `OMP_NUM_THREADS=<ncores>` |
| `build-branch` | `OMP_NUM_THREADS=<ncores>` |
| `build-blas` | `OMP_NUM_THREADS=<ncores>` and `OPENBLAS_NUM_THREADS=<ncores>` (or `MKL_NUM_THREADS`) |
| `build-master` and `build-branch` | `OMP_NUM_THREADS=1` (serial kernel) |
| `technique:nufft` (if used) | `master` vs. branch |

If `build-blas` slows down at higher thread counts, also test with `OPENBLAS_NUM_THREADS=1`.
For reference, timings on a 2-core Xeon (16k atoms, 101³ grid, including ~0.7 s start-up)
were 24.7 s → 8.1 s → 2.7 s on 1 thread and 4.4 s → 4.4 s → 1.6 s on 2 threads (`master` /
`build-branch` / `build-blas`), and the standalone 301³ 3D-PDF FFT dropped from 2.6 s to
0.5 s.
