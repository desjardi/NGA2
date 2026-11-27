---
title: "Tutorials"
permalink: /tutorials/
layout: single
sidebar:
  nav: "tutorials"
---

These pages take you from a fresh machine to running and modifying an NGA2 simulation.

1. [Installing dependencies]({{ '/tutorials/install-deps/' | relative_url }}): compilers, MPI and the libraries each kind of case needs.
2. [Installing NGA2]({{ '/tutorials/install-nga2/' | relative_url }}): get the code, learn how examples are built, and check that one compiles.
3. [A first run]({{ '/tutorials/first-run/' | relative_url }}): run a shock hitting a cylinder and look at the results in ParaView.
4. [A second run]({{ '/tutorials/second-run/' | relative_url }}): change the shock strength, the viscosity, the geometry or the resolution, and compare.

The first run needs only compilers and MPI, so you can start before installing everything.

## Beyond the tutorials

Every simulation in NGA2 is an example: the `examples/` directory holds more than a hundred cases, from turbulence and atomization to shocks, particle-laden flows and fluid–structure interaction. To set up a new flow, copy the closest one and adapt it. [AGENTS.md](https://github.com/desjardi/NGA2/blob/main/AGENTS.md) indexes the examples by physics and explains how a case is put together.

- Browse results and media: [Gallery]({{ '/gallery/' | relative_url }})
- Background, people and funding: [About]({{ '/about/' | relative_url }})
