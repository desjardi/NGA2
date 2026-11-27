# AGENTS.md

Guidance for AI coding agents working in NGA2. Human contributors will find it useful too.

NGA2 is an object-oriented Fortran library of finite-volume and finite-difference solvers for turbulent flows: incompressible, variable-density and compressible Navier–Stokes, two-phase flows with geometric volume of fluid, Lagrangian particles, immersed boundaries, peridynamics, large-eddy simulation models, and adaptive mesh refinement through AMReX. It runs in parallel with MPI.

**Every simulation is an example.** The `examples/` directory holds 126 self-contained cases, from canonical turbulence to atomization, shocks, particle-laden flows and fluid–structure interaction. The fastest and safest way to set up a new flow is to copy the closest example and adapt it. Do not start from scratch.

## Repository layout

- `src/<module>/`: the library, one directory per module, each with a `Make.package` listing its sources.
  - `core`: the main program, which calls `geometry_init`, `simulation_init`, `simulation_run` and `simulation_final` from the example.
  - `grid`, `config`: partitioned Cartesian grids and solver configurations.
  - `solver`: linear solvers (HYPRE-based and others). `transform`: FFT-based solvers.
  - `constant_density`, `variable_density`, `two_phase`, `compressible`: flow solvers.
  - `particles`: Lagrangian particle tracking. `immersed`: immersed boundaries. `subgrid`: LES and sub-grid models. `non_newtonian`, `thermo`: material models.
  - `amrbase`, `amrsolvers`, `amrmpsolvers`, `amrlpt`, `amrpd`: AMReX-based adaptive mesh refinement, including AMR particles and peridynamics.
  - `data`, `libraries`: I/O, parameter parsing (`param`), messaging, precision (`WP`), random numbers.
- `examples/<case>/`: one application per directory (see below).
- `tools/GNUMake/`: the build system, adapted from AMReX's. `tools/scripts/`: helper scripts used by the build.
- `docs/`: the documentation site (Jekyll, published at https://desjardi.github.io/NGA2).
- `docs/coding_rules.md`: **the coding standard. Read it before writing any Fortran here and follow it.**

## Anatomy of an example

```
examples/<case>/
  GNUmakefile        build options (USE_* flags, DEBUG, COMP) and Bdirs: the src/ modules to compile in
  input              run-time parameters, read with param_read
  src/Make.package   the case's own source files
  src/geometry.f90   domain, mesh and parallel partition
  src/simulation.f90 solvers, initial and boundary conditions, time loop, output
  README             one-line description (most cases)
```

Parameters flow one way: the example reads values from `input` and passes them to modules through their `initialize` arguments or setters. Modules provide defaults and never read the input file themselves.

## Dependencies

The build looks for libraries through environment variables (or variables set in the `GNUmakefile`):

| Variable | Needed when | Notes |
|---|---|---|
| `HYPRE_DIR` | `USE_HYPRE=TRUE` (most cases) | |
| `LAPACK_DIR` | `USE_LAPACK=TRUE` | On macOS, Accelerate is used if unset |
| `FFTW_DIR` | `USE_FFTW=TRUE` | |
| `IRL_DIR` | `USE_IRL=TRUE` (two-phase VOF cases) | Interface Reconstruction Library |
| `AMREX_DIR` | `USE_AMREX=TRUE` (`amr*` cases) | |
| `HDF5_DIR` | `USE_HDF5=TRUE` | |

MPI compiler wrappers (`mpif90`, `mpicc`, `mpicxx`) must be on the `PATH`. The compiler family is chosen with `COMP` (for example `gnu` or `intel`). Machine-specific overrides go in `tools/GNUMake/Make.local`, copied from `Make.local.template`; never commit that file.

## Build and run

```
cd examples/hit
make -j                                          # prints COMPILATION SUCCESSFUL
mpiexec -n 8 ./nga.dp.gnu.opt.mpi.exe -i input   # the exe name reflects precision, compiler, opt/debug and MPI
```

- **The product of the three `Partition` values in `input` must equal the number of MPI ranks**, or the run stops with "Parallel decomposition is improper".
- Use `mpiexec -n`, not `mpirun -np`.
- Set `DEBUG = TRUE` in the `GNUmakefile` for a checked build while developing a case; switch back for production runs.
- `make clean` removes objects and the executable; `make realclean` removes everything the build generated.
- Parameters can also be given on the command line: `-x value` (one letter) or `--name=value`.
- Runs write time series to `monitor/` and visualization files as set up in `simulation.f90`.

## Setting up a new case

1. **Find the closest example.** Match the physics first, then the geometry. Use the index below, `cat examples/*/README`, and `grep -l <module> examples/*/GNUmakefile` to see which cases use a given module.
2. **Copy it**: `cp -r examples/<closest> examples/<new>`, then delete build products and output (`build/`, `*.exe`, `monitor/`, `ensight/`, `restart/` and similar).
3. **Edit** `geometry.f90` (domain, mesh, partition), `simulation.f90` (solvers, initial and boundary conditions, time loop, output) and `input`. If the new case needs another solver or model, add its module to `Bdirs` in the `GNUmakefile`, borrowing the line from an example that already uses it. List any new source files in `src/Make.package`.
4. **Build in debug, run small** (coarse mesh, few ranks, a few time steps), check `monitor/` for sensible values, then scale up.
5. **Change the library only when an example cannot do the job**, following `docs/coding_rules.md`.

## Example index by physics

Built from each case's README and the modules it compiles. A case can appear in more than one group.

- **Single-phase turbulence and canonical flows**: `hit`, `channel`, `periodic_channel`, `pipe`, `mixing_layer`, `stationary_mixing_layer`, `cylinder`, `wavy_wall`, `bus`, `helmholtz_decomp`
- **Variable density, low Mach**: `vdjet`, `vdjet_ke_cons`, `rayleigh-taylor`, `rayleigh-taylor_ke_cons`, `mixing_layer_ke_cons`, `pvessel`
- **Compressible flows and shocks**: `shock_reflection`, `static_shock`, `mixing_layer_comp`, `compressible_taylor_green`, `ib_shock`, `amr_shocktube`
- **Two-phase interfaces, canonical problems**: `zalesak`, `drop_oscillation`, `rising_bubble`, `falling_drop`, `bubble`, `bursting_bubble`, `multiphaseKH`, `multiphaseRT`, `filmKH`, `filmRT`, `film`, `film_retraction`, `couette`, `collision`, `spreading`, `imbibition`, `wake`, `boat`, `flume`
- **Atomization and sprays**: `airblast`, `marmottant`, `simplex`, `swirl_atomizer`, `round_jet`, `temporal_jet`, `coriolis_atom`, `counterflow`, `wall_jet`, `ligament`, `drop_breakup`, `hit_drop`, `hit_breakup`, `RTA`, `nozzle_internal`, `nozzle_2phase`, `nozzle_2grids`, `nozzle_3grids`, `amrsimplex`, `amr_ljcf`
- **Compressible two-phase flows**: `shock_water_cylinder`, `water_air_rarefaction`, `ljsc` (liquid jet in supersonic crossflow), `compressible_shear_layer`, `levitating_drop`, `MAST_drop`, `vortexTG`, `shock_droplet`, `amrcomp_drop`
- **Particle-laden flows**: `part_tester`, `part_inject`, `part_bed`, `fluidized_bed`, `riser`, `cit`, `turbidity`, `subaqueous`, `shock_particle`, `part_water`, `impinging_particles`, `collapse`, `bedmaker`, `amrlpt`, `sph_dam` (smoothed particle hydrodynamics)
- **Immersed boundaries**: `ib_tester`, `ib_pipe`, `ib_annulus`, `ib_drop`, `ib_drop_pipe`, `multiphase_pipe`, `taylor_bubble`, `falling_drop_ib`, `cylinder`, `pipe`, `ib_shock`
- **Solids, fracture and fluid–structure interaction**: `flexible_beam`, `peridynamics`, `pd_test`, `amrpd_impact`, `amrcomp_impact`, `amrcomp_pd`, `amrcomp_devol`
- **Phase change, electrohydrodynamics, non-Newtonian liquids**: `vaporizing_drop`, `ehd_drop`, `jet_box`
- **Adaptive mesh refinement**: `amr_taylor_green`, `amrdrop`, `amrbubble`, `amrsphere`, `amrsphere_cinc`, plus the `amr*` cases above
- **Multi-grid coupling**: `coupler_tester`, `nozzle_2grids`, `nozzle_3grids`
- **Tests and harnesses** (useful for checking one component): `compil_test`, `bctester`, `internal_bc`, `scalar_test`, `io_tester`, `ply_tester`, `ccl_test`, `stracker_tester`, `amr_tester`, `amrvof_tester`

## Conventions that matter most

The full list is in `docs/coding_rules.md`. The ones that are easiest to get wrong:

- `real(WP)` with `use precision, only: WP`, and `_WP` on every real literal (`1.0_WP`, not `1.0d0`).
- Three-space indentation.
- No constructors for derived types: objects have `initialize` and `finalize` type-bound procedures.
- Use named `block` constructs for the sequential steps of long routines, with variables declared inside each block.
- For AMR code, check AMReX's own implementation before inventing an approach.
- Do not add documentation files to the repository unless asked.
