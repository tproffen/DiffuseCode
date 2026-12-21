> **Fork note (`jmsweng/DiffuseCode`):** This fork is synced with
> [tproffen/DiffuseCode](https://github.com/tproffen/DiffuseCode) `master` (`e92f953`) and
> merges two sets of changes into `master`:
>
> - **[`perf/gemm-fourier`](https://github.com/jmsweng/DiffuseCode/tree/perf/gemm-fourier):**
>   faster 3D diffuse scattering and 3D-ΔPDF in DISCUS (up to ~15× on one thread with
>   `-DDISCUS_BLAS=ON`), a fix for the NUFFT coordinate-scaling bug, and a full-volume
>   regression suite. See [discus/benchmarks/CHANGES.md](discus/benchmarks/CHANGES.md).
> - **[`perf/refine`](https://github.com/jmsweng/DiffuseCode/tree/perf/refine):** six bug
>   fixes in structure refinement (REFINE, RMC, KUPLOT, and HDF5 output, including MPI),
>   fewer macro runs per REFINE fit, and opt-in `points:2` derivatives. See
>   [refine/CHANGES.md](refine/CHANGES.md).
>
> It also carries two small upstream build fixes: commenting out `discus/prog/hdf_write.f90`
> in `discus/prog/CMakeLists.txt` (removed in upstream `de3fae9`), and removing 10 trailing
> commas in `lib_f90/element_data_mod.f90` (`per_ea1`–`per_eb5`, introduced in upstream
> `e92f953`). Only `perf/refine` #9 (`hdferr = 0` in `lib_f90/hdf_write.f90`) is partially in
> upstream `master` (`ec310c1` fixed `gen_hdf5_write`; `gen_hdf5_nexus_scattering` is still
> pending). Full list and upstream status: [FORK_CHANGES.md](FORK_CHANGES.md).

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
