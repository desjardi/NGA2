---
title: "A first run"
permalink: /tutorials/first-run/
layout: single
sidebar:
  nav: "tutorials"
---

Goal: build and run an included example end to end, and look at the results.

## The case: a shock hitting a cylinder

`examples/ib_shock` sends a Mach 1.2 shock into still gas, where it hits a cylinder and reflects and diffracts around it. The flow is two-dimensional (400 × 200 cells), the compressible solver handles the shock, and the cylinder is represented with a ghost-point immersed boundary. The case only needs compilers and MPI.

The case is dimensionless: the cylinder has diameter 1 and the gas behind the shock moves at speed 1, so one time unit is the time that gas takes to cross one diameter. The cylinder sits at the origin and the shock starts just upstream of it, so they meet almost immediately.

Its files are typical of every NGA2 example:

- `input`: the run parameters (mesh, flow, time integration, output)
- `src/geometry.f90`: the domain, mesh and parallel partition
- `src/simulation.f90`: solvers, initial and boundary conditions, time loop and output
- `GNUmakefile`: build options

## Build

```bash
cd examples/ib_shock
make -j
```

Wait for `COMPILATION SUCCESSFUL`.

## Run

```bash
mpiexec -n 4 ./nga.dp.gnu.opt.mpi.exe -i input "--Max time=5"
```

- `-i input` reads the parameter file.
- **The number of MPI ranks must equal the product of the three `Partition` values in `input`.** Here `Partition : 2 2 1` gives 4. Otherwise the run stops with "Parallel decomposition is improper".
- `input` sets `Max time : 100`, which takes a long time. `"--Max time=5"` overrides it from the command line; any parameter can be set this way, in quotes when its name contains spaces. Values given on the command line take precedence over the file (`monitor/log` notes that the parameter appeared twice).

The run prints one line per time step, `Timetracker … n= … t= …`, takes 2,500 steps, and finishes in about four minutes on four cores of a recent laptop. It writes about 200 MB of output.

## Look at the results

The run creates two folders next to `input`:

- `monitor/`: plain-text files. `monitor/simulation` has one line per time step with the time step size, CFL number, maximum velocities and the extrema of density, internal energy, pressure and temperature. `cfl`, `conservation`, `ibm` and `timing` hold more detail, and `log` records the setup, including the pre- and post-shock conditions.
- `ensight/cylinder/`: the flow fields every 0.1 time units, in EnSight format.

Open `ensight/cylinder/nga.case` in [ParaView](https://www.paraview.org) (or VisIt), color by `Mach` or `P`, and play through time: the shock reflects off the front of the cylinder within the first few tenths of a time unit, wraps around it, and moves on downstream, while a wake starts to form behind the cylinder. The `max(P)` column of `monitor/simulation` shows the same story: it jumps by about 60% when the shock reflects, then settles.

## Clean up

```bash
rm -rf ensight monitor     # results
make clean                 # objects and executable
```

## Next

Continue to: [A second run]({{ '/tutorials/second-run/' | relative_url }})
