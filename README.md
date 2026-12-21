> **Fork note (`jmsweng/DiffuseCode`, branch `perf/gemm-fourier`):** This branch speeds up
> 3D diffuse scattering and 3D-ΔPDF calculations in DISCUS (up to ~15× on one thread with
> `-DDISCUS_BLAS=ON`) and fixes a NUFFT coordinate-scaling bug that produced wrong
> intensities on many grids. See [discus/benchmarks/CHANGES.md](discus/benchmarks/CHANGES.md)
> for details, benchmarks, and test results. Upstream repository:
> [tproffen/DiffuseCode](https://github.com/tproffen/DiffuseCode).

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
