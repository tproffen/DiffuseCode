# Faster 3D diffuse scattering and 3D-ΔPDF (`perf/gemm-fourier`)

This branch is based on `tproffen/DiffuseCode` `master` at `19a214a` (DiffuseCode 6.23.01).
It has been validated on both Ubuntu 24.04 (2-core Xeon, gfortran 13.3, OpenBLAS) and WSL2
Ubuntu 22.04 (Ryzen 7 4800HS, gfortran 11.4, OpenBLAS 0.3.28), with all 82 regression checks
passing in both the default and `-DDISCUS_BLAS=ON` builds.

None of the changes on this branch have been merged into `tproffen/DiffuseCode:master` yet
(checked against `e92f953`).

## Overview

In DISCUS, calculating a 3D diffuse scattering volume is dominated by `four_strucf`, which
sums atomic phase factors at every reciprocal-space grid point. Computing the 3D-ΔPDF is a
single 3D FFT of that volume afterward.

This branch adds an optional matrix-product (ZGEMM) Fourier kernel, speeds up the serial
fallback, fixes a correctness bug in the NUFFT driver and a caching bug in the Debye-Waller
table, switches the 3D-PDF FFT to a threaded real-to-complex transform, adds a full-volume
regression suite, and fixes a CMake Fortran dependency issue with the Makefile generator.

Without `-DDISCUS_BLAS=ON`, results from the turbo technique match upstream `master`.
Results from the NUFFT technique change only on grids where the old driver was wrong.

## Summary of changes

| # | Commit(s) | Change | When active | Upstream (`master` @ `e92f953`) |
|---|---|---|---|---|
| 1 | [`80922b3`](https://github.com/jmsweng/DiffuseCode/commit/80922b35432f6e27b5f81c5f344626392d4ba994), [`3d9598f`](https://github.com/jmsweng/DiffuseCode/commit/3d9598f3cf03c2ed26d2aa8ae9638cc20193bea8), [`507b2e6`](https://github.com/jmsweng/DiffuseCode/commit/507b2e6b5c8b92480870215055edab6f54675b2f) | Opt-in ZGEMM Fourier kernel with exact phases | `-DDISCUS_BLAS=ON` (layers and volumes) | Not yet merged |
| 2 | [`80d0980`](https://github.com/jmsweng/DiffuseCode/commit/80d09807bd0cdb2cb5167a5cfa7b93637a7d7428) | Per-plane scratch buffer in serial Fourier kernel | OpenMP off or 1 thread | Not yet merged |
| 3 | [`20c16cb`](https://github.com/jmsweng/DiffuseCode/commit/20c16cb71616ab7a4362fb1ea0c29927fe8c0af3) | Rewrite NUFFT driver for exact coordinate scaling | `set technique:nufft` (non-DISCAMB) | Not yet merged |
| 4 | [`87c8346`](https://github.com/jmsweng/DiffuseCode/commit/87c83464fc36d129b17e71081ba55db74faed194) | Fix Debye-Waller table cache checks and key | `temp use` | Not yet merged |
| 5 | [`ba1cf16`](https://github.com/jmsweng/DiffuseCode/commit/ba1cf163bbbc9513b116f4d995893aabe2ee679c) | Real-to-complex, multithreaded 3D-PDF FFT | 3D `value 3DPDF` | Not yet merged |
| 6 | [`80922b3`](https://github.com/jmsweng/DiffuseCode/commit/80922b35432f6e27b5f81c5f344626392d4ba994), [`edc8011`](https://github.com/jmsweng/DiffuseCode/commit/edc80117f4b7540636a4871cd912ba1bae538d29), [`bd4b738`](https://github.com/jmsweng/DiffuseCode/commit/bd4b7386b2f9303d83e502e1433af69502a51d34), [`b1761c0`](https://github.com/jmsweng/DiffuseCode/commit/b1761c0c12484d68afd7b401ebf7a24fb61abd71), [`41bd9d0`](https://github.com/jmsweng/DiffuseCode/commit/41bd9d0edeaf4b6601aa949c177cb6cd5a92148b) | Full-volume regression suite and benchmarks (`discus/benchmarks/`) | Not part of the build | Not yet merged |
| 7 | [`84d5ee8`](https://github.com/jmsweng/DiffuseCode/commit/84d5ee8c7b14fb6c81845b2d8ca6f42f7fbfdb0c) | Pass `DISCUS_BLAS` and `DIFFUSE_FFTW_OMP` via `add_compile_definitions` | Makefile generator with `-DDISCUS_BLAS=ON` | Not yet merged |

Diffstat vs. `19a214a`: 19 files changed, +1784 / −250 lines (roughly half tests and benchmarks).

### 1. ZGEMM Fourier kernel

On a regular reciprocal-space grid the phase factor separates as
exp(2πi[p₀ + (j−1)u·x + (i−1)v·x + (h−1)w·x]) = U · V · W<sub>h</sub>. Each layer of the
structure factor therefore reduces to a single complex matrix multiply (`ZGEMM`) with atoms
as the summed dimension. Phases are computed with exact `sin`/`cos` instead of the 2¹⁶-entry
lookup table. Layers are distributed across OpenMP threads while the BLAS library is forced
to one thread inside the parallel region.

- **Files:** `four_strucf_gemm_mod.f90`, `four_blas_threads.c`, `four_strucf_OMP_mod.f90`, `CMakeLists.txt`
- **When active:** Only when built with `cmake -DDISCUS_BLAS=ON`. Applies to layers and volumes; 1D lines stay on the original kernel. Set `DISCUS_FOURIER_KERNEL=table` at run time to fall back to the lookup-table kernel.
- **Effect:** ~15× faster on 1 thread and ~2.2× faster at 8 threads; maximum error against a direct sum drops from 1.8e-2 to 1.2e-11.

### 2. Serial Fourier kernel

`four_strucf_serial` previously wrote directly to `tcsf(j,i,h)` with a stride of
`num(1)·num(2)` in its innermost loop. It now accumulates into a per-plane scratch buffer and
loops to `fnum(3)` rather than `num(3)`.

- **File:** `four_strucf_OMP_mod.f90`
- **When active:** Whenever OpenMP is disabled or limited to 1 thread.
- **Effect:** ~5× faster on 1 thread, bit-identical output.

### 3. NUFFT driver rewrite (bug fix)

The old driver scaled atom coordinates by an integer rounded up from `step × unit cells`.
Whenever that product was not an integer, the resulting grid had the wrong step—for example,
step 0.2 on 16 cells (3.2, rounded up to 4) placed the strongest peak at (−0.8, −0.8, −4)
instead of (0, 0, −4). Its own error check could never trigger.

The new `four_strucf_nufft` passes wrapped coordinates `2π·vᵢ·x` in [−π, π] and absorbs the
corner phase into the source strengths, which is exact for any step, crystal size, grid
offset, or skewed axes. The oversample-then-discard workaround is removed. The help text for
`set technique:nufft` was also updated to note that the old restrictions now apply only with
`set aver`.

- **Files:** `fourier_sup.f90`, `fourier_finufft.f90`, `appl_dis.hlp`
- **When active:** All `set technique:nufft` runs (excluding the DISCAMB variant).
- **Effect:** Correct intensities on arbitrary grids; agrees with turbo to ≤3e-6 of the maximum.

### 4. Debye-Waller table cache (bug fix)

The cache check compared `ubound(four_dbw, 2)` against `num(1)` and compared the current ADPs
against a tolerance rather than against the previous ADPs, causing the table to be rebuilt on
every run. The cache key now tracks the grid, lattice, and `temp` setting, and
`four_dbw_valid` is cleared whenever the table is reallocated.

- **Files:** `fourier_sup.f90`, `diffuse_mod.f90`, `discus_allocate_appl_mod.f90`
- **When active:** Runs using `temp use`.
- **Effect:** Repeated runs with unchanged setups reuse the table; changed setups recompute and match a fresh session bit for bit.

### 5. 3D-PDF FFT

`out_prep_3dpdf_3d` now runs a real-to-complex FFT instead of copying the intensity array into
a complex buffer, reconstructing the full real part from the half spectrum. It uses threaded
FFTW when `fftw3_omp` is found at configure time.

- **Files:** `graphic.f90`, `CMakeLists.txt`
- **When active:** 3D `value 3DPDF`.
- **Effect:** Identical output, 4× less memory, and ~5× faster at 301³.

### 6. Validation and benchmark tooling

Adds `discus/benchmarks/regression/regress.py` (43 full-volume double-precision cases),
`compare_outputs.py` for comparing arbitrary DISCUS outputs, standalone kernel and FFT
benchmarks, a GEMM accuracy test against a direct sum, and a validation guide.

### 7. CMake build-order fix

`DISCUS_BLAS` and `DIFFUSE_FFTW_OMP` were previously appended to `CMAKE_Fortran_FLAGS`.
CMake's Fortran dependency scanner for the Makefile generator only evaluates `#ifdef` against
compile definitions, so it missed `USE four_strucf_gemm_mod` inside `#ifdef DISCUS_BLAS` and
could compile `four_strucf_OMP_mod.f90` too early (`Cannot open module file 'four_strucf_gemm_mod.mod'`).
Ninja was unaffected because it runs the real preprocessor. Moving both macros to
`add_compile_definitions` fixes parallel and serial Makefile builds with `-DDISCUS_BLAS=ON`.
Reported by R. Neder.

- **File:** `CMakeLists.txt`
- **When active:** CMake Makefile generator builds with `-DDISCUS_BLAS=ON`.
- **Effect:** Builds cleanly with both `make -j1` and `make -j8`; compiled code is unchanged.

## Timing benchmarks

> **Note on DISCUS's built-in timer:** The `Elapsed time` printed after `fourier run` is
> Fortran `CPU_TIME`, which sums CPU time across all threads. It does not drop as you add
> threads and rises if idle threads spin. All timings below are wall-clock times unless noted
> otherwise.

### Full DISCUS run (Ryzen 7 4800HS)

WSL2 Ubuntu 22.04, 8 cores / 16 threads, gfortran 11.4, OpenBLAS 0.3.28. Job: 16,384-atom
Cu/Au random alloy (16³ fcc cells), X-ray, 101³ grid from −5 to 5, `lots off`, turbo
technique. Median of 3 runs measured with `/usr/bin/time`, including ~0.4 s of start-up and
structure loading.

| Build | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| `master` | 34.97 s | 4.21 s | 2.98 s | 2.21 s | 2.44 s |
| branch, default | 7.45 s | 4.45 s | 2.80 s | 2.08 s | 2.12 s |
| branch, `-DDISCUS_BLAS=ON` | **2.65 s** | **1.80 s** | **1.36 s** | **1.23 s** | **1.26 s** |

Speedup over `master` at the same thread count (with the 0.4 s start-up subtracted):

| Build | 1 thread | 2 threads | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| branch, default | 4.9× | 0.9× | 1.1× | 1.1× | 1.2× |
| branch, `-DDISCUS_BLAS=ON` | **15.4×** | **2.7×** | **2.7×** | **2.2×** | **2.4×** |

With more than one thread, the default build runs the same parallel kernel as `master`, so its
gain is on single-threaded runs. Forcing `OPENBLAS_NUM_THREADS=1` with 16 OpenMP threads gives
the same 1.23 s, confirming the kernel no longer depends on BLAS's internal threading. At this
problem size the BLAS build plateaus around 0.8 s above start-up due to single-threaded work
around the kernel; larger crystals or grids see larger gains.

### Full DISCUS run (2-core Xeon)

Ubuntu 24.04, 2-core Xeon (AVX-512), gfortran 13.3, OpenBLAS. Same job as above, median of 3
runs, including ~0.7 s start-up.

| Build | 1 thread | 2 threads |
|---|---|---|
| `master` | 24.7 s | 4.4 s |
| branch, default | 8.1 s | 4.4 s |
| branch, `-DDISCUS_BLAS=ON` | **2.7 s** | **1.6 s** |

### Standalone Fourier kernel

2-core Xeon, 2 threads, random atom positions, gfortran `-O3 -ffast-math`.

| Kernel | 8,000 atoms, 61³ | 15,625 atoms, 101³ |
|---|---|---|
| `four_strucf_serial` (original) | 3.7 s | 48.2 s |
| `four_strucf_omp` (original) | 1.5 s | 12.9 s |
| Phase recurrence, SIMD over atoms (not adopted) | 0.76 s | 3.7 s |
| Separable phases + ZGEMM (adopted) | **0.35 s** | **2.3 s** |

Against a direct sum (20,000 atoms, skewed 81×71×61 grid, max |F| = 324), the lookup-table
kernel has a maximum error of 1.8e-2, compared with 1.2e-11 for ZGEMM.

### Standalone 3D-PDF FFT

FFTW 3.3.10 on the 2-core Xeon:

| Grid | c2c, 1 thread (original) | r2c, 1 thread | r2c, 2 threads | Memory (original → new) |
|---|---|---|---|---|
| 201³ | 0.77 s | 0.43 s | **0.21 s** | 0.26 → 0.07 GB |
| 301³ | 2.56 s | 1.14 s | **0.52 s** | 0.87 → 0.22 GB |

### NUFFT

The NUFFT rewrite is a correctness fix rather than a general speed-up; it is only faster on
grids where the old driver oversampled. On the 2-core Xeon (CPU time from `Elapsed time`):

| Grid | Old NUFFT | New NUFFT | Old result |
|---|---|---|---|
| 41³, step 0.2, 16 cells | 0.54 s | 0.13 s | wrong (step × cells = 3.2) |
| 33³, step 0.25, 16 cells | 0.40 s | 0.11 s | correct (identical to new) |

On the Ryzen 7 4800HS, a grid where the old driver did not oversample ran in about the same
time (~1.0 s). In a 20³-cell × 2-atom test on an 81³ grid (2 threads, wall clock), step 0.1
(step × cells = 2) went from 0.96 s to 0.90 s, while step 0.125 (2.5) went from 0.61 s to
0.76 s—where the old output differed from turbo by 94 % of the maximum and the new one agrees
to 3e-9.

## Accuracy of the original lookup-table kernel

Across all tested grids, the ZGEMM kernel and the rewritten NUFFT agree with each other to
between 1e-8 and 3e-6 of the maximum intensity. The original lookup-table kernel deviates from
both by:

| Case | Max deviation (fraction of max intensity) |
|---|---|
| 3D volumes | 1e-6 – 4e-5 |
| 2D layers | up to 1.5e-3 |
| With `set aver` (diffuse only) | up to 2.4e-3 |
| 3D-ΔPDF with `set aver` | ~3e-4 |
| Individual weak diffuse points | up to ~1 % |

Switching to `-DDISCUS_BLAS=ON` therefore shifts outputs by roughly these amounts, moving
toward the exact result.

## Validation

`discus/benchmarks/regression/regress.py` runs 43 cases (82 pass/fail checks plus 9
informational checks) comparing full double-precision volumes between `master` and this
branch. Coverage includes odd, even, unequal, off-centre, and skewed 3D grids, 2D layers, 1D
lines, X-ray/neutron/anomalous scattering, isotropic and anisotropic ADPs (one or two types),
`set aver`, deterministic `lots` (box and ellipsoid, periodic and non-periodic), a thermally
displaced crystal, a one-cell-thick crystal, 3D-PDF and 3D-ΔPDF outputs, the serial kernel,
and a 7-step Debye-Waller cache session.

All checks pass for both default and `-DDISCUS_BLAS=ON` builds on both test machines. With
`DISCUS_FOURIER_KERNEL=table`, this branch matches `master` to ≤1e-12 of the maximum (and bit
for bit on most cases).

Not tested due to lack of data or environments: molecules, electron radiation, DISCAMB form
factors, `mode:accumulate`, and compilers other than gfortran. While testing, we also noted
that random `lots` are not reproducible in upstream `master` even after `seed`.

## Building and running the suite

```sh
export FC=$(which gfortran)
cmake -S DiffuseCode -B build -DDISCUS_BLAS=ON    # omit -DDISCUS_BLAS=ON for the default build
cmake --build build -j
```

Dependencies: a BLAS library (OpenBLAS, MKL, or Accelerate) for the GEMM kernel, and FFTW
with `fftw3_omp` for threaded 3D-PDF transforms. Note that upstream CMake still requires
PGPLOT even when configured with `-DDIFFUSE_GRAPHICS=OFF`.

```sh
python3 discus/benchmarks/regression/regress.py \
    --ref  /path/to/master-build/suite/prog/discus_suite \
    --test /path/to/branch-build/suite/prog/discus_suite --threads 8
```

## Open follow-ups

- `four_run_nufft_discamb` (DISCAMB form factors) has the same NUFFT scaling bug; left unchanged because no DISCAMB test data was available.
- `-march=native` is passed for C++ but not for Fortran.
- The Friedel mirror is reapplied for every lot.
- The CUDA kernel launches once per atom.
- The NUFFT tolerance is hard-coded at 1e-7.
- `four_dbw` allocates `num³ × nanis × 8` bytes.
- `do_fft_2d_cos` appears to be dead code with index bugs.
