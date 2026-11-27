---
title: NGA2
layout: splash
excerpt: "Research-focused multiphysics CFD framework"
header:
  overlay_image: /assets/images/airblast-banner.png
  overlay_filter: 0.25
  actions:
    - label: "Get started"
      url: "/tutorials/"
    - label: "View on GitHub"
      url: "https://github.com/desjardi/NGA2"
feature_row:
  - image_path: /assets/images/feature-start.jpg
    alt: "Rendered simulation of an air-blast atomizer"
    title: "Get started"
    excerpt: "Install the dependencies, build an example, and run your first simulation in a few minutes."
    url: "/tutorials/"
    btn_label: "Tutorials"
    btn_class: "btn--primary"
  - image_path: /assets/images/feature-examples.jpg
    alt: "A droplet breaking up behind a shock"
    title: "Over a hundred examples"
    excerpt: "Every simulation is an example, from turbulence and atomization to shocks, particle-laden flows and fluid–structure interaction. Copy the closest one and adapt it, by hand or with an AI coding agent."
    url: "https://github.com/desjardi/NGA2/tree/main/examples"
    btn_label: "Browse the examples"
    btn_class: "btn--primary"
  - image_path: /assets/images/feature-multiphase.jpg
    alt: "An air-blast atomizer in experiment and in simulation, side by side"
    title: "Built for multiphase turbulence"
    excerpt: "Conservative, low-dissipation discretizations, sharp interfaces with geometric volume of fluid, Lagrangian particles, immersed boundaries and adaptive mesh refinement."
    url: "/gallery/"
    btn_label: "Gallery"
    btn_class: "btn--primary"
---

NGA2 is a research-focused multiphysics CFD framework with deep expertise in multiphase turbulence. Built on structured meshes for efficiency and rapid model development, it tackles industrially relevant complexity through immersed boundaries, mesh refinement, and multi-domain coupling. It is open source under the MIT license.

{% include feature_row %}

## What is inside

<div class="nga2-caps" markdown="1">

- Incompressible, low-Mach variable-density and compressible Navier–Stokes solvers
- Two-phase flows with sharp interfaces and geometric volume of fluid
- Lagrangian particle tracking
- Large-eddy simulation and sub-grid models
- Immersed boundaries
- Peridynamics for solids and fracture
- Adaptive mesh refinement through AMReX
- FFT-accelerated and HYPRE linear solvers
- Multiple meshes coupled in parallel

</div>

## Citing NGA2

If NGA2 is useful in your work, please cite it: the **Cite this repository** button on the [GitHub page](https://github.com/desjardi/NGA2) gives the reference in several formats.
