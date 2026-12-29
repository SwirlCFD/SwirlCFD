<img src="docs/logo.svg" alt="The logo of SwirlCFD: a swirl drawn by the cells of a grid" width="140" align="right">

# SwirlCFD-Core

[![CI](https://github.com/SwirlCFD/SwirlCFD-Core/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/SwirlCFD/SwirlCFD-Core/actions/workflows/CI.yml)
[![docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://swirlcfd.github.io/SwirlCFD-Core/dev/)
[![codecov](https://codecov.io/gh/SwirlCFD/SwirlCFD-Core/graph/badge.svg)](https://codecov.io/gh/SwirlCFD/SwirlCFD-Core)
[![licence](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

SwirlCFD-Core is the solver of SwirlCFD, the Julia package `SwirlCFD`. It solves incompressible flow
in 2D and 3D on structured grids, in Julia. You choose a problem, a discretization and a time
scheme, and one function runs them. It covers heat transfer, turbulence and flows of two fluids, and
every model is checked against exact solutions and published data.

This repository is one of the three parts of the [SwirlCFD project](https://github.com/SwirlCFD):

| | |
|---|---|
| **SwirlCFD-Core** | the solver, a Julia package, with its [documentation](https://swirlcfd.github.io/SwirlCFD-Core/dev/) |
| [SwirlCFD-equations](https://github.com/SwirlCFD/SwirlCFD-equations) | the app: the equations and the Julia script of a flow you pick, and a gallery of results, [in the browser](https://swirlcfd.github.io/SwirlCFD-equations/) |
| [SwirlCFD-Verification](https://github.com/SwirlCFD/SwirlCFD-Verification) | the evidence: orders of accuracy, and 23 flows against theory, experiments and other codes |

## Installation

SwirlCFD needs Julia 1.10 or later and is installed from this repository:

```julia
using Pkg
Pkg.add(url = "https://github.com/SwirlCFD/SwirlCFD-Core")
```

[CHANGELOG.md](CHANGELOG.md) lists the releases. Up to v0.9.0 the package was called
IncompressibleCFD, so those load with `using IncompressibleCFD`.

## A first run

The lid-driven cavity at Re = 1000, to its steady state:

```julia
using SwirlCFD

s = simulate(LidDrivenCavity(Re = 1000.0), MAC2(64), RK3CN(); tol = 1e-6)
s.u_cl        # u along the vertical centreline
s.divmax      # the largest |div u| of the run, zero to rounding
```

A problem of your own is a type with its domain, viscosity, velocity scale and boundary conditions.
This one is a channel fed by a parabola:

```julia
struct Channel <: Problem end
SwirlCFD.domain(::Channel) = (4.0, 1.0)
SwirlCFD.viscosity(::Channel) = 0.01
SwirlCFD.velocity_scale(::Channel) = 1.0
SwirlCFD.boundary_conditions(::Channel) =
    (south = NoSlip(), east = Outflow(), north = NoSlip(), west = Inflow((y, t) -> (4y * (1 - y), 0.0)))

c = simulate(Channel(), MAC2(128, 32), RK3CN(); tol = 1e-8)
```

The [user guide](docs/pages/user_guide.md) goes on from here, model by model.

## What it does

| | |
|---|---|
| **Discretizations** | `MAC2`, second order on a staggered grid; `MAC4`, fourth order on the same grid; `DGSEM`, discontinuous Galerkin spectral elements of any degree |
| **Time schemes** | Euler, AB2, RK3, and RK3-CN with implicit viscosity; direct pressure solves by fast transforms or fast diagonalization |
| **Boundary conditions** | no-slip (moving too), free-slip, periodic, inflow and outflow, one per side |
| **Geometry** | rectangles and 3D boxes, uniform or stretched cells; solid blocks; immersed cylinders, at rest or turning |
| **Scalars and heat** | any number of transported scalars; Boussinesq buoyancy |
| **Fluids** | viscosity that varies or depends on the strain rate (power-law, Bingham, Carreau); variable density |
| **Two fluids** | phase fields, volumes of fluid and conservative level sets, with surface tension and density ratios up to 1000 |
| **Turbulence** | k-ε with wall functions, Launder–Sharma, Chien, k-ω, SST, Spalart–Allmaras; in 3D large-eddy simulation with Smagorinsky, WALE, Vreman and the dynamic model |
| **Stability** | steady states by Newton–Krylov, and the leading modes of the flow linearized about them |
| **Hardware** | several threads, with the same bits on any number of them; GPUs through KernelAbstractions.jl |

Not every discretization takes every model. MAC2 has them all; the DGSEM has scalars, buoyancy, variable
viscosity and density, turbulence models without wall functions, phase fields with one fluid or two,
stretched elements and, with constant viscosity, 3D; MAC4 solves the cavity's walls on the unit square.
GPUs run MAC2 with constant density, in 2D with constant viscosity too. A combination that is not supported stops with an
error that names what is missing. The [methods page](docs/pages/methods.md) says how each model is
discretized.

## Verification

[SwirlCFD-Verification](https://github.com/SwirlCFD/SwirlCFD-Verification) holds the evidence that
the code solves its equations correctly and agrees with published flows: the orders of accuracy on
manufactured and exact solutions
([convergence/](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/convergence)) and 23
flows against theory, experiments and other codes
([validation/](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation)), each with its
script, its reference data and its results. Coarse versions of the 23 run on every pull request here;
the full studies run there on demand, and their tables are compared with the recorded ones.

| Discretization | Order in space (velocity) | Lid-driven cavity at Re = 1000, largest centreline errors in u and v |
|---|---|---|
| MAC2 | 2 | 1.24e-3 and 2.10e-3 on 256² cells |
| MAC4 | 4 | 1.66e-4 and 2.07e-4 on 128² cells |
| DGSEM of degree p | p + 1 | 1.54e-3 and 1.63e-3 on 8 × 8 elements of degree 8 |

The time schemes keep their orders: Euler 1, AB2 2, RK3 3 and RK3-CN 2.

## Documentation

The [documentation site](https://swirlcfd.github.io/SwirlCFD-Core/dev/) has these pages and the reference of
every exported name:

- [User guide](docs/pages/user_guide.md): problems, grids, boundary conditions and each model, with
  examples
- [Methods](docs/pages/methods.md): the numerical schemes
- [Performance](docs/pages/performance.md): timings, threads and GPUs
- [Architecture](docs/pages/architecture.md), [Layout](docs/pages/layout.md) and
  [Tests](docs/pages/tests.md): how the code is organized and checked
- [Adding a discretization](docs/pages/adding_a_discretization.md): the interface, step by step
- [Roadmap](ROADMAP.md) and [changelog](CHANGELOG.md)

Questions and bug reports are welcome as
[issues](https://github.com/SwirlCFD/SwirlCFD-Core/issues).

## Licence

MIT ([LICENSE](LICENSE)).
