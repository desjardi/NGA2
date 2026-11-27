---
title: "Installing dependencies"
permalink: /tutorials/install-deps/
layout: single
sidebar:
  nav: "tutorials"
---

NGA2 is written in modern Fortran and runs in parallel with MPI. External libraries are found through environment variables, and each example only needs the ones it uses: the `USE_*` flags at the top of an example's `GNUmakefile` list them.

## What you need

| Library | Needed for | Environment variable |
|---|---|---|
| Fortran, C and C++ compilers (GCC or Intel) | everything | — |
| MPI (Open MPI or MPICH) | every example (`USE_MPI`) | compiler wrappers on your `PATH` |
| [HYPRE](https://github.com/hypre-space/hypre) | most examples (`USE_HYPRE`) | `HYPRE_DIR` |
| LAPACK | many examples (`USE_LAPACK`) | `LAPACK_DIR` (on macOS, Accelerate is used if unset) |
| [FFTW 3](https://www.fftw.org) | FFT-based solvers (`USE_FFTW`), e.g. `hit` | `FFTW_DIR` |
| [IRL](https://github.com/desjardi/interface-reconstruction-library) | two-phase volume-of-fluid cases (`USE_IRL`) | `IRL_DIR` |
| [AMReX](https://github.com/AMReX-Codes/amrex) and HDF5 | adaptive mesh refinement cases, `amr*` (`USE_AMREX`, `USE_HDF5`) | `AMREX_DIR`, `HDF5_DIR` |

Each `*_DIR` variable points to an install prefix that contains `include/` and `lib/`. Put the `export` lines in your shell profile (`~/.zshrc` or `~/.bashrc`) so every build sees them. A few examples use further libraries (CoolProp, ODRPACK, P3DFFT); their `GNUmakefile` says so.

You do not need everything to start: the [first run]({{ '/tutorials/first-run/' | relative_url }}) only needs compilers and MPI.

## macOS with Homebrew

```bash
brew install gcc open-mpi fftw hdf5-mpi cmake
export FFTW_DIR=$(brew --prefix fftw)
export HDF5_DIR=$(brew --prefix hdf5-mpi)
```

Use `$(brew --prefix …)` rather than a path under `/opt/homebrew/Cellar/`: Cellar paths include the version number and disappear when Homebrew upgrades the package. LAPACK needs nothing on macOS. Build HYPRE, and IRL or AMReX if you need them, from source as below.

## Linux and clusters

Install compilers, MPI, FFTW, LAPACK and an MPI-enabled HDF5 with your package manager, or `module load` them on a cluster, then point the `*_DIR` variables at their install prefixes. Build HYPRE, IRL and AMReX from source with the same compilers and MPI.

## Building HYPRE

```bash
git clone https://github.com/hypre-space/hypre.git
cd hypre/src
./configure --prefix=$HOME/opt/hypre
make -j install
export HYPRE_DIR=$HOME/opt/hypre
```

`configure` picks up the MPI compiler wrappers on your `PATH`. NGA2 calls HYPRE through its Fortran interface, which the default configuration builds.

## Building IRL (two-phase cases)

```bash
git clone https://github.com/desjardi/interface-reconstruction-library.git
cd interface-reconstruction-library
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DIRL_BUILD_FORTRAN=ON -DCMAKE_INSTALL_PREFIX=$HOME/opt/irl
cmake --build build -j
cmake --install build
export IRL_DIR=$HOME/opt/irl
```

IRL ships its own copy of abseil, which NGA2 links against, so no other download is needed.

## Building AMReX (adaptive mesh refinement cases)

```bash
git clone https://github.com/AMReX-Codes/amrex.git
cmake -S amrex -B amrex/build -DCMAKE_BUILD_TYPE=Release \
  -DAMReX_SPACEDIM=3 -DAMReX_PRECISION=DOUBLE -DAMReX_MPI=ON -DAMReX_OMP=OFF \
  -DAMReX_FORTRAN=ON -DAMReX_FORTRAN_INTERFACES=ON -DAMReX_PARTICLES=ON \
  -DAMReX_LINEAR_SOLVERS=ON -DAMReX_AMRLEVEL=ON -DAMReX_HDF5=ON \
  -DCMAKE_INSTALL_PREFIX=$HOME/opt/amrex
cmake --build amrex/build -j
cmake --install amrex/build
export AMREX_DIR=$HOME/opt/amrex
```

AMReX needs a C++20 compiler. If CMake does not find HDF5, add `-DHDF5_ROOT=$HDF5_DIR`.

## Next

Continue to: [Installing NGA2]({{ '/tutorials/install-nga2/' | relative_url }})
