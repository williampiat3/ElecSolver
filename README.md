# ElecSolver

## Overview

**ElecSolver** formalizes electric systems as linear problems, suitable for both **temporal** and **frequency-domain** studies.
It focuses on constructing the linear system representation, leaving the actual numerical resolution to the user.

This repository is **not** a general-purpose electrical system solver. Instead, it acts as a **bridge** between:

- The graph-based description of an electric network
- The corresponding sparse linear system to solve

In a very simple way, ElecSolver takes as an input the Resistances $R$, Capacitances $C$, Inductances $L$, Mutuals $M$, Current sources $I$  and Voltage sources $V$ along with the connectivity graph $G$ of the system and outputs the linear system: matrix $S$ and vector $b$ to solve in order to get the solution of the electric problem.

$$f_{\text{ElecSolver}}(R,C,L,M,I,V,G) = (S,b)$$

It is then up to the user to choose the solver they want for solving the system $Sx=b$ and to manage the time iterations if needed for temporal problems.

The main goal of ElecSolver is to provide a friendly Python interface for simulating and optimizing analog electric systems. While suitable for small circuit simulations, its strength lies in its scalability: it is able to build linear systems with millions of nodes and components.



> [!IMPORTANT]
> ElecSolver has been designed with the following specifications in mind:
> - The time needed for building the linear system must be negligible compared to the time needed for solving it.
> - Handle natively inductive mutuals and resistive mutuals (skin effects).
> - Handle as many coupled electric systems as one wants.
> - Deal with lonely nodes and lonely edges in the electric graph: the problem can be well-posed and thus solved.
> - Allow backpropagation of gradients through the system for optimization purposes.



> [!NOTE]
> Non-linear components are not supported. You must manage event detection and system updates yourself.

## Documentation

The documentation is available in the `docs` folder and can be built using `zensical`. You can also view the documentation online at [https://williampiat3.github.io/ElecSolver/](https://williampiat3.github.io/ElecSolver/).


## How to install
### Using `spack` (recommended)
The recommended way of installing `ElecSolver` is `spack` since `spack` provides a MUMPS solver (and its python bindings `python-mumps`) optimized for your platform.

```bash
spack install py-elecsolver py-python-mumps
```
### Using pip
ElecSolver is distributed on PyPI and can be installed using pip or conda/mamba.
```bash
pip install ElecSolver
```
### Using conda/mamba
ElecSolver is also available on conda-forge and can be installed using conda or mamba:
```bash
conda install elecsolver
```
For solving linear systems, we advise using MUMPS through `python-mumps`, available for Linux, macOS, and Windows. It can be installed via conda:
```bash
conda install python-mumps
```
### From source
You can also install ElecSolver from source by cloning the repository and running:
```bash
pip install .
```
you will need to have `numpy` and `scipy` installed in your environment


## Experiments summary

ElecSolver was benchmarked against three other Python packages that support mutual inductance (ahkab, PySpice/ngspice, lcapy) in terms of system build time, solve time, and memory usage.

### Package comparison: ElecSolver vs ahkab / PySpice / lcapy

![ElecSolver vs other packages — ladder topology summary](docs/img/summary_ladder_local.png)

588 measurements across two coupling topologies (`ladder_local`: banded `O(n)` mutuals; `all_to_all`: `n(n-1)/2` mutuals) and three domains (AC, AC sweep, transient). Headline figures — banded ladder, single-frequency AC:

| n | ElecSolver build / solve / mem | ahkab | PySpice/ngspice |
|---:|---|---|---|
| 1 000 | 11 ms / 10 ms / 72 MiB | 21.8 s / 0.73 s / 553 MiB | 38 ms / 0.28 s / 102 MiB |
| 3 000 | 27 ms / 32 ms / 71 MiB | **565 s** / 15.5 s / 3 813 MiB | 102 ms / 5.6 s / 172 MiB |
| 10 000 | 49 ms / 61 ms / 69 MiB | out of memory | 434 ms / **129 s** / 940 MiB |
| 30 000 | 100 ms / 152 ms / 198 MiB | - | exceeds 8 GB |
| 100 000 | 393 ms / 835 ms / 646 MiB | - | - |

**Conclusions.**

* **System building** is where ElecSolver dominates: vectorised sparse COO assembly stays near-flat, while ahkab's per-element dense `expand_matrix` reallocation makes it ~21 000× slower at n = 3 000.
* **Memory** is linear for ElecSolver (3.27× for a 3.33× size increase), quadratic for ahkab's dense assembly (6.9× for 3×), and superlinear for ngspice, which runs out of address space at n = 30 000.
* **Solving** is where the gap narrows: ngspice's sparse C solver is fast at small n, and ahkab's dense LU is faster than ElecSolver at n = 100–300 on all-to-all coupling, but ElecSolver wins decisively from n ≈ 1 000 upward on banded coupling.
* Only ElecSolver reaches n = 100 000.

### MUMPS vs SciPy sparse LU

![MUMPS vs SciPy sparse LU solve time](docs/img/solve_time_vs_size2.png)

Runs `tests.test_temporal_system.test_big_grid()` with either MUMPS or SciPy (`spLU`). The problem is
a 2-D grid circuit solved making 100 Implicit Euler steps; problem size n = size² up to ≈ 10⁶ unknowns.

| n | MUMPS solve | SciPy solve | SciPy ÷ MUMPS |
|---:|---:|---:|---:|
| 20k | 3.22 s | 3.12 s | 1.0× (crossover) |
| 90k| 14.89 s | 173.19 s | 11.6× |
| 161k | 27.23 s | 797.52 s | 29.3× |
| 1000k | 234.40 s | did not complete | - |

**Conclusions.**

* **Crossover at n= 20k**, Below it SciPy is faster (tiny per-solve overhead); above it MUMPS pulls ahead decisively thanks to its multithreaded factorization — **29× faster at n = 161k** (27 s vs 798 s).
* **MUMPS reaches much larger problems:** it solves n = 1000k in 234 s, whereas SciPy could not complete n = 161k (≈ 3.6×10⁵ unknowns) in the allotted time.
* **Small-size overhead dominates MUMPS:** at n ≤ 20k it is 5–10× slower than SciPy because fixed analysis/factorization and thread start-up (~70–100 ms) dwarf the actual solve on tiny systems.
* System build time is solver-independent and negligible (< 0.25 s even at n = 1000k).
