# Regression tests for the Fourier and 3D-PDF changes

Both scripts require Python 3 with `numpy` and `h5py`.

## `regress.py`

Runs 43 DISCUS cases (82 pass/fail checks plus 9 informational checks) against a reference
`master` binary and a test binary from `perf/gemm-fourier`. Each case writes the full volume
in double precision using the HDF5 `common` format and compares every point.

```sh
python3 regress.py --ref  /path/to/master-build/suite/prog/discus_suite \
                   --test /path/to/branch-build/suite/prog/discus_suite \
                   --work /tmp/discus_regress --threads 8
```

Useful flags: `--only 'n_*'` runs a glob-matched subset of cases, and `--keep` reuses output
files already written in `--work`. A run takes about a minute on 2 cores and exits with
status 0 if all checks pass.

| Check | Comparison | Tolerance (of max) | Purpose |
|---|---|---|---|
| `exact` | `master` vs branch with `DISCUS_FOURIER_KERNEL=table` | 1e-12 | Verifies every non-GEMM change reproduces `master` (serial kernel, Debye-Waller cache, 3D-PDF FFT, NUFFT with `set aver` on valid grids) |
| `kernel` | `master` vs branch default kernel | 1e-2 | Guards against gross errors between the lookup-table and GEMM kernels |
| `oracle` | branch NUFFT vs branch turbo | 1e-5 (1e-3 without BLAS) | Checks that two independent exact-phase methods agree |
| `mask` | branch NUFFT with `set aver` vs without | 1e-12 | Verifies `set aver` only zeroes integer-hkl points |
| `info` | reported only | none | Prints diagnostic deltas such as how far the old NUFFT drifted |

The test cases cover odd and even grid sizes (with and without Friedel symmetry), unequal
axes, off-centre and skewed grids, 2D layers, 1D lines, X-ray/neutron/anomalous scattering,
isotropic and anisotropic ADPs (one or two types), `set aver`, deterministic `lots` (box and
ellipsoid, periodic and non-periodic), thermally displaced and one-cell-thick crystals, and a
7-step Debye-Waller cache session compared against both `master` and fresh sessions.

### Why `kernel` uses a loose tolerance

The original turbo kernel looks up `sin`/`cos` in a 2¹⁶-entry table. Relative to GEMM and
NUFFT (which agree to 1e-8 – 3e-6 of the maximum), its error reaches 1e-3 in layers, 2e-3
with `set aver`, and up to ~1 % at individual weak diffuse points (3e-4 on 3D-ΔPDF). The
`kernel` check only catches large mistakes; GEMM accuracy is verified by the `oracle` checks
and by comparing `four_strucf_gemm` directly against an exact sum in `../test_gemm.f90`.

### Random lots are not reproducible

In upstream `master`, random lots (`lots box, ..., <n>, ...`) pick different lot origins on
each run even after `seed`, so they cannot be compared point by point. The regression cases
use `lots ..., all, ...`, which is deterministic.

## `compare_outputs.py`

Compares two DISCUS output files or two directories of matching filenames:

```sh
python3 compare_outputs.py master_out/ branch_out/
python3 compare_outputs.py master.h5 branch.h5 --tol 1e-5
```

Supports HDF5 (`common`, `hdf5`, `nexus`) and text formats (`gnu`, `xplor`, and similar).
Text formats round to roughly 5 significant digits, so prefer `form common` when possible.

See [`../LOCAL_VALIDATION.md`](../LOCAL_VALIDATION.md) for a full local validation checklist.
