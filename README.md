> **This fork (`jmsweng/DiffuseCode`)** adds two sets of changes to DiffuseCode,
> both merged into `master` and synced with
> [tproffen/DiffuseCode](https://github.com/tproffen/DiffuseCode) `master` (`54753e1`).
>
> - **[`perf/gemm-fourier`](https://github.com/jmsweng/DiffuseCode/tree/perf/gemm-fourier)**:
>   faster 3D diffuse scattering and 3D-ΔPDF in DISCUS (up to ~15× on one thread with
>   `-DDISCUS_BLAS=ON`), a fix for a NUFFT bug that gave wrong intensities on many grids,
>   and a full-volume regression suite. Details: [discus/benchmarks/CHANGES.md](discus/benchmarks/CHANGES.md).
> - **[`perf/refine`](https://github.com/jmsweng/DiffuseCode/tree/perf/refine)**: six bug
>   fixes in structure refinement (REFINE, RMC, KUPLOT, HDF5 output, including MPI) and
>   fewer macro runs per REFINE fit. Details: [refine/CHANGES.md](refine/CHANGES.md).
>
> **Upstream sync status:** `master` is synced with `tproffen/DiffuseCode:master` (`54753e1`)
> so it can be merged cleanly (including a 1-line `discus/prog/CMakeLists.txt` build fix
> for `discus/prog/hdf_write.f90` removed by upstream `de3fae9`). Of the fork's changes,
> only `perf/refine` #9 (`hdferr = 0` in `lib_f90/hdf_write.f90`) has been partially
> merged into upstream `master` (`ec310c1` fixed `gen_hdf5_write`;
> `gen_hdf5_nexus_scattering` is still pending). All other items on `perf/gemm-fourier`
> and `perf/refine` are not yet in upstream `master`.
>
> Both feature branches are kept as they were, so every change can be seen there commit by commit.
> **List of all changes and upstream status: [FORK_CHANGES.md](FORK_CHANGES.md).**

Diffuse program collection
================================================================

Welcome to the 'diffuse program' collection.
The website can be found at http://tproffen.github.io/DiffuseCode

Depending on the package you have downloaded you will find one or all of the
following program directories after unpacking the archive.

DISCUS_SUITE :  The Main program for DISCUS/KUPLOT/DIFFEV/REFINE
                This is the standard program that should be used
                and includes all other sections under a common roof top
AUTHOR  : R.B. Neder  (reinhard.neder@fau.de)

DISCUS  : Diffuse Scattering & Defect Structure Simulation
AUTHORS : R.B. Neder  (reinhard.neder@fau.de)
          Th. Proffen (tproffen@ornl.gov)

DIFFEV  : Generic refinement program using evolutionary algoritm
AUTHOR  : R.B. Neder  (reinhard.neder@fau.de)

KUPLOT  : General plotting program (well suited for DISCUS output)
AUTHOR  : Th. Proffen (tproffen@ornl.gov)
          R.B. Neder  (reinhard.neder@fau.de)

MIXSCAT : Program to generate differential PDFs from n/X data
AUTHOR  : C. Wurden K. Page A. Llobet
          Th. Proffen (tproffen@ornl.gov)

INSTALLATION
================================================================

Binary
------

Binary distributions as well as the source code can be found 
at https://github.com/tproffen/DiffuseCode/releases

Linux
-----

Instructions to build from source please check file [AAA_INSTALL_DISCUS_LINUX.pdf](Manual/AAA_INSTALL_DISCUS_LINUX.pdf).

OSX - Using homebrew
---

Instructions to build from source please check file [AAA_INSTALL_DISCUS_MACOS.pdf](Manual/AAA_INSTALL_DISCUS_MACOS.pdf).

Windows
-------

Recommend you install the binary found [here](https://github.com/tproffen/DiffuseCode/releases).

CYGWIN
------

Instructions to build from source please check file [AAA_INSTALL_DISCUS_CYGWIN.pdf](Manual/AAA_INSTALL_DISCUS_CYGWIN.pdf).


[![Build Status](https://travis-ci.org/tproffen/DiffuseCode.svg?branch=master)](https://travis-ci.org/tproffen/DiffuseCode)
