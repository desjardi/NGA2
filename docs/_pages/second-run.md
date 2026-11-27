---
title: "A second run"
permalink: /tutorials/second-run/
layout: single
sidebar:
  nav: "tutorials"
---

Goal: change one parameter of the [first run]({{ '/tutorials/first-run/' | relative_url }}), run again, and compare.

## Keep the first run

Each run writes into `monitor/` and `ensight/`, so rename the first run's results before starting another:

```bash
cd examples/ib_shock
mv monitor monitor_M1.2
mv ensight ensight_M1.2
```

## Change the shock strength

Run the same case with a Mach 2 shock instead of Mach 1.2:

```bash
mpiexec -n 4 ./nga.dp.gnu.opt.mpi.exe -i input "--Max time=5" "--Shock Mach number=2"
```

No recompilation is needed: everything in `input` can be changed at run time, either by editing the file or from the command line as here. To make a change permanent, edit `input` instead.

## Compare

Each run is made dimensionless with its own post-shock conditions (see [the units]({{ '/tutorials/first-run/' | relative_url }})), so pressures and times are on different scales in the two runs: `monitor/log` lists the pre- and post-shock pressures of each. Compare relative quantities:

- **Reflected pressure.** In `monitor/simulation`, divide the peak of the `max(P)` column by its first value, the post-shock pressure. The jump when the shock reflects off the cylinder is about 1.6 at Mach 1.2 and about 3.3 at Mach 2.
- **Flow behind the shock.** `monitor/log` gives the Mach number of the gas behind the shock: about 0.29 at Mach 1.2, but 0.96 at Mach 2, nearly sonic.
- **Fields.** Open `ensight_M1.2/cylinder/nga.case` and `ensight/cylinder/nga.case` side by side in ParaView, colored by `Mach`. At equal times, the same amount of gas has flowed past the cylinder in both runs, and the Mach 2 flow around the cylinder is much closer to sonic.

## Try other changes

- **Viscosity:** change `Reynolds number`, e.g. `"--Reynolds number=500"`, and compare the wake.
- **Geometry:** change `Cylinder radius` or `Cylinder position`.
- **Resolution:** double the mesh with `"--nx=800" "--ny=400"`. The run costs at least four times more: four times as many cells, and more time steps once the CFL limit (`Max cfl number`) rather than `Max timestep size` sets the time step. Compare the two runs to see which features are resolved.
- **More ranks:** change `Partition` together with `mpiexec -n`, e.g. `mpiexec -n 8 … "--Partition=4 2 1"`.

## Where next

Browse `examples/`: each case is a template for a class of flows. To set up a new one, copy the closest example and adapt `geometry.f90`, `simulation.f90` and `input`. The [AGENTS.md](https://github.com/desjardi/NGA2/blob/main/AGENTS.md) file at the top of the repository indexes the examples by physics and summarizes the coding rules; it is written for AI coding agents but is just as useful to people.
