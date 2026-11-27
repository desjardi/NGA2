---
title: "Installing NGA2"
permalink: /tutorials/install-nga2/
layout: single
sidebar:
  nav: "tutorials"
---

NGA2 has no separate library build. Each example compiles the parts of NGA2 it needs, together with its own source files, into one executable. Installing NGA2 therefore means getting the code and checking that an example builds.

## Get the code

```bash
git clone https://github.com/desjardi/NGA2.git
cd NGA2
```

Examples inside the repository find the library on their own. If you keep cases elsewhere, set `NGA_HOME` to the repository path in your shell profile, for example `export NGA_HOME=$HOME/NGA2`.

## How an example is built

Every case in `examples/` has a `GNUmakefile` whose first lines set the build options:

| Option | Meaning |
|---|---|
| `PRECISION` | `DOUBLE` (default) or `SINGLE` |
| `USE_MPI`, `USE_HYPRE`, `USE_FFTW`, … | external libraries to link (see [dependencies]({{ '/tutorials/install-deps/' | relative_url }})) |
| `DEBUG` | `TRUE` for a checked build while developing, `FALSE` for production |
| `COMP` | compiler family, e.g. `gnu` or `intel` |
| `Bdirs` | the NGA2 modules in `src/` compiled into this case |

The executable's name records these choices: `nga.dp.gnu.opt.mpi.exe` is double precision, GNU compilers, optimized (`dbg` for a debug build), with MPI.

Machine-specific settings, such as compiler wrappers or extra flags, go in `tools/GNUMake/Make.local`. Copy it from `Make.local.template` and keep it out of version control.

## Check that it builds

```bash
cd examples/ib_shock
make -j
```

The build ends with `COMPILATION SUCCESSFUL` and leaves `nga.dp.gnu.opt.mpi.exe` in the folder. This case only needs compilers and MPI, so it is a good first test.

- `make clean` removes the objects and the executable; `make realclean` removes everything the build created.
- An error such as `HYPRE_DIR not defined` means the case uses a library whose variable is not set: see [dependencies]({{ '/tutorials/install-deps/' | relative_url }}).

## Next

Continue to: [A first run]({{ '/tutorials/first-run/' | relative_url }})
