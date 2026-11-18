# ElecSolver

## Overview

`ElecSolver` formalizes electric systems as linear problems, suitable for both **temporal** and **frequency-domain** studies.
It focuses on constructing the linear system representation, leaving the actual numerical resolution to the user.

This repository is **not** a general-purpose electrical system solver. Instead, it acts as a **bridge** between:

- The graph-based description of an electric network
- The corresponding sparse linear system to solve

In a very simple way, `ElecSolver` takes as input the resistances $R$, capacitances $C$, inductances $L$, mutuals $M$, current sources $I$, and voltage sources $V$, along with the connectivity graph $G$ of the system, and outputs the linear system: matrix $S$ and vector $b$ to solve in order to get the solution of the electric problem.

$$f_{\text{ElecSolver}}(R,C,L,M,I,V,G) = (S,b)$$

It is then up to the user to choose the solver they want for solving the system $Sx=b$ and to manage the time iterations if needed for temporal problems.

The main goal of `ElecSolver` is to provide a friendly Python interface for simulating and optimizing analog electric systems. While suitable for small circuit simulations, its strength lies in its scalability: it is able to build linear systems with millions of nodes and components. On top of that, the fact that `ElecSolver` exposes the systems explicitly allows users to couple the system's response with external models, such as thermal or mechanical models, for multiphysics simulations.


!!! tip

    `ElecSolver` has been designed with the following specifications in mind:

    - The time needed for building the linear system must be negligible compared to the time needed for solving it.
    - Natively handle inductive mutuals and resistive mutuals.
    - Handle as many coupled electric systems as needed.
    - Deal with lonely nodes and lonely edges in the electric graph when the problem is still well posed.
    - Have minimal dependencies to simplify installation and usage (only SciPy and NumPy).
    - Allow backpropagation of gradients through the system for optimization purposes.
    - Expose the system to the user for leaving room to use custom solver or integrate in multiphysics simulations.

!!! warning

    Non-linear components are not supported. You must manage event detection and system updates yourself.

## How to install

!!! tip

    Although it has no solver dependencies, users will need to solve the linear system it outputs. Therefore, we recommend installing and using `python-mumps` when it is available on your platform.

### Using `spack` (recommended)

The recommended way to install `ElecSolver` is with `spack`, since `spack` provides a MUMPS solver (and its Python bindings, `python-mumps`) optimized for your platform.

```bash
spack install py-elecsolver py-python-mumps
```

### Using `conda`

If you do not have access to a compiler or want a faster installation with a MUMPS solver, we also provide a conda package, since `python-mumps` is available in conda. This installation may come at the cost of performance. You can install it with:

```bash
conda install elecsolver python-mumps
```

### Using `pip` (if you must)

For convenience, `ElecSolver` is distributed on PyPI and can be installed with `pip`. In this case, we recommend using SciPy's sparse solvers since MUMPS is not available via PyPI. No special installation is needed, since `scipy` is a dependency of `ElecSolver`.

```bash
pip install ElecSolver
```

## Components

The documentation presents the two main components of ElecSolver:

- [FrequencySystemBuilder](components/frequency-system-builder.md)
- [TemporalSystemBuilder](components/temporal-system-builder.md)

Then presents extra features:

- [Solver suggestions](solver-suggestions.md)
- [Extra uses: Hydraulic or Thermal system modeling](extra-uses-hydraulic-or-thermal-system-modeling.md)
- [Netlist import feature](netlist-import-feature.md)
- [Experimental features](experimental-features.md)


## Compared to other tools

ElecSolver has deliberately focused on scalability, memory efficiency, performance (as much as NumPy allows), and integrability. A deliberate design choice has been made to ignore non-linear components for simplicity and performance. It is more a research-focused tool than a general-purpose circuit simulator, but when coupled to a massively parallel solver, it can outperform traditional circuit simulators on large-scale linear systems. See, for instance, the performance comparison charts for PySpice/ngspice, akhab, and ElecSolver (+ SciPy SpLU) on a [Telegrapher's equation](https://en.wikipedia.org/wiki/Telegrapher%27s_equations) with an increasing number of ladders:
![Benchmark comparison of ElecSolver with PySpice and akhab](./img/summary_ladder_local.png)
The bigger the system, the more ElecSolver's scalability and performance advantages become apparent compared to traditional circuit simulators. Only `ElecSolver` makes it to the largest system sizes in the benchmark.