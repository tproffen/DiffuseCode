# Fourier and 3D-PDF benchmarks

For the full list of changes and benchmark numbers on `perf/gemm-fourier`, see
[`CHANGES.md`](CHANGES.md).

These standalone programs were used to compare faster alternatives to DISCUS's "turbo"
Fourier kernel (`four_strucf_*` in `discus/prog/four_strucf_OMP_mod.f90`) and the 3D-PDF FFT
(`out_prep_3dpdf_3d` in `discus/prog/graphic.f90`). They are not part of the DISCUS build.

| File | Purpose |
|---|---|
| `bench_strucf.f90` | Replicas of `four_strucf_serial` and `four_strucf_omp`, plus a phase-recurrence kernel and the separable-phase ZGEMM kernel; checks each against a direct sum |
| `test_gemm.f90` | Checks `discus/prog/four_strucf_gemm_mod.f90` against the existing kernel and a direct sum on a skewed grid with non-zero `lmn` and `off_shift` |
| `bench_pdf.c` | Compares the current single-threaded complex-to-complex 3D FFT (`FFTW_ESTIMATE`) against real-to-complex and threaded FFTW |

## Enabling the GEMM kernel in DISCUS

Configure with BLAS enabled (OpenBLAS, MKL, or Accelerate via CMake's `FindBLAS`):

```sh
cmake -S DiffuseCode -B build -DDISCUS_BLAS=ON
cmake --build build -j
```

When enabled, `four_strucf` dispatches layers and 3D volumes to `four_strucf_gemm`; 1D lines
keep the original kernel. You can switch back to the lookup-table kernel at run time in the
same binary:

```sh
DISCUS_FOURIER_KERNEL=table discus_suite -macro my.mac
```

For 3D volumes, layers are split across OpenMP threads (`OMP_NUM_THREADS`) while BLAS is
switched to one thread inside the parallel region (OpenBLAS and MKL on Linux via
`four_blas_threads.c`; on other platforms set `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`,
or `VECLIB_MAXIMUM_THREADS=1`). A single 2D layer runs as one GEMM and uses BLAS's own
threads.

DISCUS's built-in `Elapsed time` printout after `fourier run` reports Fortran `CPU_TIME`
(summed across all threads), so it does not shrink with more threads and inflates when
threads spin. Measure wall-clock time externally with `/usr/bin/time` or `date`.

Reference wall-clock timings inside DISCUS (16,384-atom Cu/Au random alloy, X-ray,
`lots off`, 101³ grid from −5 to 5, median of 3 runs on a 2-core Xeon including ~0.7 s
start-up):

| Build | 1 thread | 2 threads |
|---|---|---|
| `master` | 24.7 s | 4.4 s |
| branch, default (table kernel) | 8.1 s | 4.4 s |
| branch, `-DDISCUS_BLAS=ON` | 2.7 s | 1.6 s |

## Building and running the standalone benchmarks

Requires `gfortran`, OpenBLAS, and FFTW3 (with `fftw3_omp`):

```sh
gfortran -O3 -ffast-math -fopenmp bench_strucf.f90 -lopenblas -o bench_strucf
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 ./bench_strucf 25 101   # cells per edge, grid points per axis

gcc -O2 -c ../prog/four_blas_threads.c
gfortran -O3 -ffast-math -fopenmp ../prog/four_strucf_gemm_mod.f90 test_gemm.f90 four_blas_threads.o -lopenblas -o test_gemm
./test_gemm

gcc -O2 bench_pdf.c -lfftw3_omp -lfftw3 -fopenmp -lm -o bench_pdf
./bench_pdf 301
```

Results on a 2-core Xeon (AVX-512, gfortran `-O3 -ffast-math`, 2 threads):

| Kernel | 8k atoms, 61³ | 15.6k atoms, 101³ |
|---|---|---|
| `four_strucf_serial` (original) | 3.7 s | 48.2 s |
| `four_strucf_omp` (original) | 1.5 s | 12.9 s |
| Phase recurrence, SIMD over atoms | 0.76 s | 3.7 s |
| Separable phases + ZGEMM | 0.35 s | 2.3 s |

In `test_gemm` (20k atoms, skewed 81×71×61 grid), runtime dropped from 4.72 s to 0.92 s and
maximum error versus a direct sum dropped from 1.8e-2 (2¹⁶ lookup table) to 1.1e-11. The
standalone 301³ 3D-PDF FFT dropped from 2.56 s / 0.87 GB to 0.52 s / 0.22 GB.
