# SwirlCFD

[![CI](https://github.com/Yuvraj2710/SwirlCFD/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/Yuvraj2710/SwirlCFD/actions/workflows/CI.yml)
[![docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://yuvraj2710.github.io/SwirlCFD/dev/)
[![codecov](https://codecov.io/gh/Yuvraj2710/SwirlCFD/graph/badge.svg)](https://codecov.io/gh/Yuvraj2710/SwirlCFD)
[![licence](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

A Julia framework for incompressible flow in 2D and 3D, growing from a lid-driven cavity solver into
a collection of flow models (heat transfer, turbulence, multiphase) that each ship with verification
and validation. So far it solves the **lid-driven cavity**, validated against Ghia, Ghia & Shin
(1982) at Re = 100 and the spectral benchmark of Botella & Peyret (1998) at Re = 1000, and verified
against a manufactured solution at second and fourth order in the unit square, at order p + 1 with
discontinuous Galerkin spectral elements of degree p, and at second order on 2:1 rectangles in both
orientations. Each side of the domain takes its own **boundary condition**: a no-slip wall (moving
along itself, in time too), a free-slip wall, periodic, an inflow or an outflow. These are verified
against seven flows with exact solutions (Taylor–Green, Couette, Poiseuille, Kovasznay, Stokes'
second problem) and manufactured flows through each kind of side, and validated on the
**backward-facing step** at Re = 800 against Gartling (1990). Any number of **transported scalars**
(a temperature, a concentration) ride on the flow, each with its own diffusivity, sources and
boundary conditions, verified against manufactured solutions through every kind of side, at second
order on MAC2 and at order p + 1 on the DGSEM. A scalar can drive the flow by **Boussinesq
buoyancy**, verified against coupled manufactured solutions and validated on natural convection in a
square cavity heated from the side (de Vahl Davis 1983; Le Quéré 1991, up to Ra = 10⁸), the onset of
Rayleigh–Bénard convection and a box heated from below (Ouertatani et al. 2008), mixed convection in
a lid-driven cavity (Iwatsu, Hyun & Kuwahara 1993) and the oscillating 8:1 tall cavity (Christon,
Gresho & Sutton 2002). The **viscosity** can vary in space and time and with the rate of strain
(power-law, Bingham and Carreau fluids, or a model of one's own), verified against manufactured
solutions with a prescribed and a shear-thinning viscosity through every kind of side, and validated
on Bingham plastics (Syrakos, Georgiou & Alexandrou 2013, 2014) and power-law fluids (Neofytou 2005;
Li et al. 2014) in the lid-driven cavity. The **density** can vary too, prescribed or carried by the
flow, with a pressure equation that keeps its constant coefficient (Dodd & Ferrante 2014), verified
at second order in space through every kind of side and in time. The cells can be **stretched**,
clustered toward the sides or laid out by a map of one's own, keeping second order against
manufactured solutions through every kind of side, and the DGSEM's elements alike, keeping order
p + 1. **Turbulence** closes the Reynolds-averaged
equations with the standard **k-ε model** and wall functions (Launder & Spalding 1974), or with
models that resolve the viscous sublayer on grids clustered at the walls: the **low-Reynolds-number
k-ε models** of Launder & Sharma (1974) and Chien (1982), Wilcox's (2006) **k-ω**, Menter's (1994)
**SST** and **Spalart–Allmaras** (1992). Each is verified at second order against a manufactured
solution after Eça and co-workers' for eddy-viscosity models, and validated on fully developed
channel flow: wall functions at Re_τ ≈ 1000 to 5200 against Lee & Moser's (2015) DNS, the log law
and Dean's (1978) correlation, the others at Re_τ ≈ 180 to 590 against the DNS of Moser, Kim &
Mansour (1999) and Lee & Moser. The self-similar **plane mixing layer and plane jet** compare the
models' spreading rates with the measured ones NASA TM 110446 compiles. Driver & Seegmiller's (1985)
**turbulent backward-facing step** validates the standard model with wall functions on a separating
flow, its step a **solid block**: MAC2 takes rectangles of wall at rest inside the domain on its
grid lines, verified against channels without them and validated on the laminar step with Erturk's
(2008) inlet channel too. In a turbulent flow the scalars diffuse with the eddy viscosity, and a
buoyant one feeds the k-ε and k-ω models or damps them, verified against manufactured solutions with
every model and validated on **turbulent natural convection** in Betts & Bokhari's (2000) tall
cavity. Two immiscible fluids, told apart by a **phase field** that obeys the Cahn–Hilliard
equation, are verified against manufactured solutions and validated on a **static drop**, at rest to
rounding with Laplace's pressure jump, and a **capillary wave** against Prosperetti's (1981)
solution. The fluids can have **densities and viscosities of their own**, up to 1000:1, with Dong &
Shen's (2012) mass flux; they are validated on both **rising bubbles** of Hysing et al. (2009)
against the FEATFLOW groups' data and on the **Rayleigh–Taylor instability** against linear theory.
A **volume of fluid** keeps the interface sharp: a line in each cell (PLIC), advected with Weymouth
& Yue's (2010) correction, it keeps each fluid's volume to rounding on Zalesak's disk and Rider &
Kothe's (1998) single vortex, and with balanced-force surface tension and curvature from height
functions a drop comes to rest to rounding, its pressure jump converging to Laplace's at second
order. It is validated on the rising bubbles too and on Martin & Moyce's (1952) **dam break**. A
**conservative level set** (Olsson & Kreiss 2005), the volume fraction smoothed into a profile of
width ε = h, keeps each fluid's volume to rounding as well; its curvature from the profile inverted
puts a drop's pressure jump within 0.14% of Laplace's on 32 cells, and it is validated on the same
cases. **Immersed bodies** need not follow the grid: forces at the velocity points next to a body's
surface, found with the pressure in one projection, hold the flow there to the surface's velocity,
at second order on an exact flow around a turning cylinder, and they are validated on Schäfer &
Turek's (1996) **cylinder in a channel** against FEATFLOW's benchmark values. At high Reynolds
numbers, Clercx & Bruneau's (2006) **dipole–wall collision** tests the thin boundary layers on a
no-slip wall up to Re = 5000 against their enstrophy maxima, and the lid-driven cavity's **first
Hopf bifurcation**, near Re = 8000, is found from the decay of its oscillation, against the
literature's critical Reynolds number and frequency. In **3D**, MAC2 solves flows in a box, verified
at second order against the Arnold–Beltrami–Childress flow and manufactured solutions, and
**large-eddy simulation** adds the eddy viscosity of the Smagorinsky, WALE, Vreman or dynamic
Smagorinsky model, validated on the **turbulent channel** at Re_τ = 180 against Moser, Kim &
Mansour's (1999) DNS and on the **cubic lid-driven cavity** at Re = 12 000 against Leriche &
Gavrilakis's (2000) DNS and Bouffanais, Deville & Leriche's (2007) large-eddy simulations. With
several threads, MAC2 spreads its kernels and fast transforms over them, a run giving the same bits
on any number of threads, and a BenchmarkTools suite tracks the speed. Problems, spatial
discretizations and time schemes are separate modules behind a small interface, so a new
discretization plugs into the existing time schemes and verification, as the DGSEM did
([Architecture](#architecture)). [ROADMAP.md](ROADMAP.md) lists what may come next.

The scheme is a **projection (fractional-step) method** on a **staggered MAC grid**:

- staggered layout — pressure at cell centres, `u`/`v` on faces — to avoid pressure–velocity decoupling
- time integration: forward **Euler**, 2nd-order **Adams–Bashforth (AB2)**, 3rd-order low-storage **Runge–Kutta (RK3)**, or **RK3-CN**, which treats viscosity implicitly (Crank–Nicolson) through a direct Helmholtz solve by fast transforms
- incremental pressure correction; pressure-Poisson solved exactly by **fast transforms** matched to the sides (FFTW: cosine transforms between walls, sine or quarter-wave transforms where an outflow fixes the pressure, real FFTs across periodic sides), with matrix-free **conjugate gradients** kept as an option for walls and inflows (`psolver = :cg`)
- **boundary conditions per side**: `NoSlip` walls moving along themselves in time, `FreeSlip` walls, `Periodic` sides, `Inflow` with any velocity profile, and `Outflow` (MAC2 and the DGSEM)
- selectable convection: 2nd-order **central**, a central/upwind **blend**, or flux-limited **TVD** schemes (`VanLeer`, `Koren`, `Minmod`, `Superbee`, `MC`) that stay bounded at high Reynolds number
- **transported scalars** (MAC2 and the DGSEM): any number, each with its own diffusivity, source and `Dirichlet`, `Neumann` or `Periodic` sides; on MAC2 convected in flux form by any of these schemes (the TVD ones keep a front within its bounds) and diffused explicitly or, with RK3-CN, implicitly by a direct solve by fast transforms; on the DGSEM of degree p, convected with an upwind flux by the velocity reconstructed to be divergence-free at every node, and diffused by the interior-penalty Laplacian, implicitly with RK3-CN by fast diagonalization
- **Boussinesq buoyancy** (MAC2 and the DGSEM): a scalar with a `Buoyancy` pushes the flow with the body force −β(c − c₀)g, taken on MAC2 at each velocity face from the two cells either side and on the DGSEM at its nodes; `DifferentiallyHeatedCavity` and `RayleighBenard` set up natural convection in free-fall units
- **variable viscosity** (MAC2 and the DGSEM): the stress ∇·[2ν S(u)] with ν from a model of the position, the time and the rate of strain (`PowerLaw`, `Bingham`, `Carreau`, `PrescribedViscosity`, or one's own), normal stresses at the cell centres and shear stresses at the nodes; RK3-CN keeps its fast implicit solves, taking a constant viscosity implicitly and the rest explicitly in a predictor–corrector
- **variable density** (MAC2 and the DGSEM): ρ prescribed, or a function of the transported scalars so that the flow carries it; the pressure equation keeps its constant coefficient and its fast solves, the pressure term split as Dodd & Ferrante (2014) split it, and AB2, RK3 and RK3-CN are second order in time
- **RANS turbulence** (MAC2): the standard k-ε model, its eddy viscosity ν_t = Cμk²/ε entering the momentum through the variable viscosity's stress; k and ε at the cell centres, convected by a TVD limiter (van Leer's by default), diffused and produced explicitly in substeps and destroyed point-implicitly; wall functions put the cells next to a no-slip wall in the log layer, with the log law's shear stress, production and dissipation; or the low-Reynolds-number models of Launder & Sharma and Chien resolve the viscous sublayer, k and ε̃ vanishing on the walls, with ghosts exact for the y² of k there and their diffusion across y implicit; so do Wilcox's k-ω, Menter's SST and Spalart–Allmaras, the k-ω models holding ω at its sublayer value in the cells next to the walls, SST and Spalart–Allmaras reading the distance to the nearest wall; `TurbulentChannel` sets up fully developed channel flow in wall units, and `TurbulentBackwardStep` Driver & Seegmiller's backward-facing step; the scalars diffuse with κ + ν_t/σ_t, and a buoyant one produces or destroys turbulence in the k-ε and k-ω models, as in Betts & Bokhari's tall cavity heated from the side
- **phase fields** (MAC2): two immiscible fluids of the same density and viscosity told apart by a scalar φ that obeys the Cahn–Hilliard equation (`PhaseField`, a `Scalar` with a `CahnHilliard`), the surface tension pushing the flow through the capillary force μ∇φ; ∇⁴φ is the five-point Laplacian twice, and RK3-CN takes the φ³ term in a predictor–corrector and the rest by Crank–Nicolson, one fast biharmonic solve a substep; at rest the force is a discrete gradient, which the pressure balances exactly; `StaticDrop` and `CapillaryWave` set up a drop at rest and a small wave between two layers
- **two fluids** (MAC2): a phase field's `TwoFluids` gives the fluids densities and viscosities of their own, linear in φ, with Dong & Shen's (2012) mass flux J·∇u in the momentum; the pressure keeps its constant coefficient and fast solves, and the run's first projection settles by conjugate gradients preconditioned by the fast solve, in about 35 iterations at 10:1 and 350 at 1000:1; `RisingBubble` sets up both cases of Hysing et al.'s (2009) benchmark and `RayleighTaylor` a single-mode Rayleigh–Taylor instability
- **volumes of fluid** (MAC2): two immiscible fluids told apart by the fraction c of each cell that one of them fills (`VolumeOfFluid`, a `Scalar` with a `VolumeTracking`), the interface a line in each cell (PLIC) with the mixed Youngs-centred normal, moved geometrically in direction-split sweeps with Weymouth & Yue's (2010) correction, which keeps c within [0, 1] and each fluid's volume to rounding; balanced-force surface tension (Francois et al. 2006) with the curvature from height functions (Popinet 2009), so that a drop comes to rest to rounding; with `TwoFluids` the density follows c smoothed over the 3 × 3 cells around each cell, the viscosity is harmonic in c and every projection is settled by conjugate gradients, which together carry the bubble of density ratio 1000; `DamBreak` sets up Martin & Moyce's (1952) collapsing water column, and `StaticDrop` and `RisingBubble` take `vof = true`
- **conservative level sets** (MAC2): the same two fluids told apart by Olsson & Kreiss's (2005) profile ψ = ½(1 + tanh(d/(2ε))) of the signed distance d (`ConservativeLevelSet`, a `VolumeTracking` whose `method` is `LevelSet()`), ε = h by default; ψ is carried in flux form by van Leer's fluxes and Shu & Osher's three-stage Runge–Kutta scheme, which keep each fluid's volume to rounding and ψ within [0, 1], and reinitialized after each half-step over half the distance the fluids moved, its normals from ψ smoothed; the curvature comes from the profile inverted to the signed distance, at second order, and the surface tension, the density and the viscosity are a volume fraction's; `StaticDrop`, `RisingBubble` and `DamBreak` take `level_set = true`
- **solid blocks** (MAC2): rectangles of no-slip wall inside the domain or against its sides, between grid lines; the faces of their cells carry no velocity but for ghosts that make their sides walls, and the pressure keeps the rectangle's fast transforms, corrected by the capacitance-matrix method
- **3D** (MAC2): `MAC2(Nx, Ny, Nz)` covers the box `Lx × Ly × Lz` with cells uniform or stretched along each direction, each side a no-slip wall (moving along itself in both its directions), a free-slip wall or periodic; the 2D operators in each direction (central, energy-conserving convection, the seven-point Laplacian), the pressure and RK3-CN's implicit viscosity solved directly by fast transforms along the uniform directions and dense eigendecompositions along stretched ones, and every time scheme; `LidDrivenCavity3D` (its lid uniform, or regularized as Leriche & Gavrilakis's), `BeltramiFlow`, `ManufacturedSolution3D`, `TurbulentChannel3D` and `Extruded`, a 2D problem extruded along z
- **large-eddy simulation** (MAC2 in 3D): an `LESModel`, `Smagorinsky` (with a damping function if wanted), `WALE`, `Vreman` or `DynamicSmagorinsky` (its coefficient from the resolved field and a test filter twice as wide, as Bouffanais, Deville & Leriche (2007) write it, averaged along any of x, y and z, and clipped), given to a problem by `WithViscosity`, sets the eddy viscosity ν_t at the cell centres from the whole velocity gradient, Δ the cube root of the cell's volume; the stress ∇·[2(ν + ν_t)S] takes the shear stresses at the cells' edges, and RK3-CN keeps its fast implicit solves through the variable viscosity's predictor–corrector
- **immersed bodies** (MAC2): bodies whose surfaces need not follow the grid (`Cylinder`, at rest or turning), by a sharp-interface immersed boundary method: the velocity points next to a surface are tied to its velocity and to the flow further out along its normal by linear interpolation, and the forces that hold them, Lagrange multipliers of these ties, are found with the pressure in one projection from a capacitance matrix of the points, factorized at the start; the velocity stays divergence-free to rounding, steady states do not depend on the step or the scheme, `body_force` gives the force of the fluid on a body, and `CylinderInChannel` sets up Schäfer & Turek's (1996) benchmark
- a **fourth-order** discretization of the same grid (`MAC4`): fourth-order differences and interpolations inside, one-sided closures at the walls that need no pressure boundary condition, and the resulting non-symmetric pressure and viscous systems inverted exactly by **fast diagonalization** (both are separable, with nearly normal 1D factors)
- **discontinuous Galerkin spectral elements** (`DGSEM(Kx, Ky, p)`) of any degree p on Kx × Ky rectangular elements, of equal sizes or spaced along each direction as MAC2's stretched cells are, the velocity at Legendre–Gauss–Lobatto nodes and the pressure one degree lower at Gauss nodes: skew-symmetric convection with a local Lax–Friedrichs flux, an interior-penalty viscous term, every boundary condition imposed weakly, and an exact projection that leaves the velocity divergence-free to rounding; the pressure and viscous systems are sums of 1D operators, inverted directly by fast diagonalization (any rectangle, every boundary condition)
- runs to **steady state** (iterate until the residual of the velocity, and of every scalar, drops below `tol`) or as a **transient** to `tend` with a smooth lid ramp-up
- **rectangular domains**: a problem is posed on `Lx × Ly`, and `MAC2(Nx, Ny)` covers it with `Nx × Ny` cells and `DGSEM(Kx, Ky, p)` with `Kx × Ky` elements, which need not be square
- **stretched grids** (MAC2 and the DGSEM): the cells, or the elements, along each direction uniform, clustered toward one side or both by a hyperbolic tangent (`ClusteredSpacing`), or laid out by a map of one's own (`MappedSpacing`); MAC2's direct solves take dense eigendecompositions along a stretched direction and keep the fast transforms along a uniform one

The code is under the [MIT licence](LICENSE). 
## Quick start

The releases are listed in [CHANGELOG.md](CHANGELOG.md); install one by its tag, for example
`Pkg.add(url = "https://github.com/Yuvraj2710/SwirlCFD", rev = "v0.9.0")`. Up to v0.9.0 the package
was called IncompressibleCFD, so those releases load with `using IncompressibleCFD`. In a clone of
the repository:

```julia
using Pkg; Pkg.activate(".")
using SwirlCFD

s = solve_cavity(N = 128, Re = 100.0)      # steady state
r = solve_cavity(N = 128, Re = 1000.0, scheme = VanLeer(), tscheme = RK3CN(), tol = 1e-5)   # high Re
s.u_cl        # u along the vertical centreline x = 0.5
s.v_cl        # v along the horizontal centreline y = 0.5
s.divmax      # max |div u| — a projection sanity check
```

`solve_cavity` returns a NamedTuple with the centreline profiles, iteration count, residual,
`dt`, final time, max divergence, and the raw `grid` / `fields`. It is shorthand for the
general entry point, which takes a problem, a discretization and a time scheme:

```julia
s = simulate(LidDrivenCavity(Re = 1000.0), MAC2(128; scheme = VanLeer()), RK3CN(); tol = 1e-5)
f = simulate(LidDrivenCavity(Re = 100.0), MAC4(64), RK3CN())   # fourth order in space
g = simulate(LidDrivenCavity(Re = 100.0), DGSEM(8, 4), RK3CN())   # 8 × 8 spectral elements of degree 4
r = mms_convergence(n -> MAC2(n), (16, 32, 64))   # errors and observed orders against the exact solution
d = simulate(LidDrivenCavity(Re = 100.0, Ly = 2.0), MAC2(32, 64), RK3CN())   # a cavity twice as deep as wide
e = simulate(LidDrivenCavity(Re = 100.0, Ly = 2.0), DGSEM(8, 16, 4), RK3CN())   # the same with 8 × 16 elements
```

The problem sets the domain, `[0, Lx] × [0, Ly]` (the unit square by default), and the
discretization its resolution: `MAC2(Nx, Ny)` has `Nx × Ny` cells of `Lx/Nx` by `Ly/Ny`, and
`MAC2(N)` is `MAC2(N, N)`; `DGSEM(Kx, Ky, p)` has `Kx × Ky` elements of `Lx/Kx` by `Ly/Ky`, and
`DGSEM(K, p)` is `DGSEM(K, K, p)`. `solve_cavity` takes `Nx`, `Ny`, `Lx` and `Ly` as well. MAC4
covers the unit square only and refuses other domains.

MAC2's cells can be **stretched** along either direction, `MAC2(Nx, Ny; x = spacing, y = spacing)`,
to resolve a thin layer with fewer cells:

```julia
c = ClusteredSpacing(1.5)                    # cells clustered toward both ends of a direction
s = simulate(LidDrivenCavity(Re = 1000.0), MAC2(64; scheme = VanLeer(), x = c, y = c), RK3CN(); tol = 1e-6)
cell_centres(s.state.grid).y                 # where the cells' centres lie along y
w = simulate(StokesSecondProblem(Re = 100.0), MAC2(16, 64; y = ClusteredSpacing(2.0; toward = :south)), RK3CN(); tend = 1.0)
```

| Spacing | The faces of the N cells along a direction of length L |
|---|---|
| `UniformSpacing()` | at L(i − 1)/N, the default |
| `ClusteredSpacing(β; toward = :both)` | clustered by a hyperbolic tangent of strength β toward both ends, or toward one side (`:west` or `:east` along x, `:south` or `:north` along y) |
| `MappedSpacing(s)` | at L s((i − 1)/N), for a smooth map s increasing from s(0) = 0 to s(1) = 1 |

On 64 cells `ClusteredSpacing(1.5)` makes the cells at the ends 0.31 times as wide as uniform
cells and those in the middle 1.66 times, and `ClusteredSpacing(2.0; toward = :south)` makes them
0.15 times as wide at the south and 2.07 times at the north. Second order needs a smooth map.
Across periodic sides the cells at the two ends should match, as they do with `toward = :both`:
where the widths jump, the TVD limiters clip ([Verification](#verification)). `cell_centres(grid)`
and `cell_faces(grid)` give the positions along each direction, and the centreline profiles that
`simulate` returns interpolate linearly where the middle of the domain is not a face. The default
step follows the narrowest cells, and the solves along a stretched direction are dense, so
clustering costs time as well as buying accuracy: in the cavity above, it makes the centreline
errors against Botella & Peyret 2.8 and 3.7 times smaller (u and v), in 3.4 times as many steps
([Verification](#verification)). With `psolver = :cg` the cells must be uniform, and MAC4's cells
are uniform only. The DGSEM takes the same spacings for its elements, `DGSEM(Kx, Ky, p; x, y)`,
the faces between elements lying where MAC2's cell faces would; its default step follows the
smallest elements too.

The problem also sets one boundary condition per side, `south`, `east`, `north` and `west`, by
default the cavity's walls. The data of a condition are functions of `(s, t)`, `s` being the
coordinate along the side (x on south and north, y on west and east):

| Condition | Imposes |
|---|---|
| `NoSlip()`, `NoSlip(u)`, `NoSlip((s, t) -> u)` | a wall: no normal velocity, the tangential velocity of the wall (at rest, constant, or varying along it and in time) |
| `FreeSlip()` | a wall without shear: no normal velocity, no normal derivative of the tangential one |
| `Periodic()` | on two opposite sides together: what leaves through one comes back through the other |
| `Inflow((s, t) -> (u, v))` | the velocity, both components |
| `Outflow()` | no normal derivative of either velocity component, and p = 0 |

A new problem declares them by extending `boundary_conditions`, here a channel fed by a parabola:

```julia
struct Channel <: Problem end
SwirlCFD.domain(::Channel) = (4.0, 1.0)
SwirlCFD.viscosity(::Channel) = 0.01
SwirlCFD.velocity_scale(::Channel) = 1.0
SwirlCFD.boundary_conditions(::Channel) =
    (south = NoSlip(), east = Outflow(), north = NoSlip(), west = Inflow((y, t) -> (4y * (1 - y), 0.0)))
c = simulate(Channel(), MAC2(128, 32), RK3CN(); tol = 1e-8)       # steady Poiseuille flow, in 2 s
k = simulate(KovasznayFlow(), MAC2(48, 64), RK3CN(); tol = 1e-10)  # a flow with an exact solution
```

MAC2 and the DGSEM impose every condition (MAC2 with `psolver = :cg`, walls and inflows only);
MAC4 imposes the cavity's walls only and refuses the others.

A problem can also hold **solid blocks**: rectangles of no-slip wall at rest inside the domain or
against its sides, such as a step. `SolidBlock((x0, x1), (y0, y1))` is one, `WithSolids(pb,
blocks...)` adds blocks to any problem, and a problem of your own lists its blocks by extending
`SwirlCFD.solids(pb)`. `BackwardFacingStep(inlet = 10.0)` puts an inlet channel 10 long
ahead of the step, its floor a block, as Erturk (2008) does:

```julia
e = simulate(BackwardFacingStep(inlet = 10.0), MAC2(640, 16), RK3(); tol = 1e-6)   # in 30 s
b = WithSolids(Channel(), SolidBlock((1.0, 1.5), (0.0, 0.25)))                     # a rib on the channel's floor
r = simulate(b, MAC2(128, 32), RK3(); tol = 1e-8)                                  # in 4 s
wall_shear_stress(r.state, b, 1, :north)                                           # along the rib's top
```

MAC2 takes blocks whose edges lie on its grid lines, each at least two cells across each way, the
blocks neither overlapping nor touching. The faces of a block's cells carry no velocity, but for
those next to the fluid across its sides, ghosts whose velocity is the image of the fluid's, so the
sides are walls. The pressure keeps the rectangle's fast transforms, corrected by the
capacitance-matrix method: a dense system with an unknown per face on the blocks' sides and one per
block, factorized once at the start. The rectangle's own pressure problem must then be regular, so
the domain needs an outflow. MAC2 takes blocks with the explicit schemes, Euler, AB2 and RK3, with
`psolver = :fft`, without scalars or a variable density, and with a constant viscosity, the k-ε
model with wall functions, the k-ω models or Spalart–Allmaras. `wall_shear_stress(state, pb, n,
side)` gives the shear stress along a side of the n-th block, at the grid lines inside its extent.
MAC4 and the DGSEM refuse blocks.

A problem can also hold **immersed bodies**, whose surfaces need not follow the grid lines.
`Cylinder(center, radius; rotation = ω)` is a circular cylinder at rest or turning at the angular
velocity ω, `WithBodies(pb, bodies...)` adds bodies to any problem, and a problem of your own lists
its bodies by extending `SwirlCFD.bodies(pb)`. `CylinderInChannel(case = 1)` sets up
Schäfer & Turek's (1996) flow past a cylinder in a channel, its cases 1, 2 and 3:

```julia
c = CylinderInChannel()                                          # case 1: steady, Re = 20
r = simulate(c, MAC2(440, 82), RK3CN(); tol = 1e-8)              # 20 cells across the cylinder
F = body_force(r.state, c)                                       # the fluid's force on it, (; x, y)
w = WithBodies(Channel(), Cylinder((1.0, 0.5), 0.1; rotation = 2.0))   # a turning cylinder in a channel
```

The fluid fills the whole rectangle, the bodies' insides too. A velocity point outside the bodies
with a neighbour of its component inside one is a forcing point: its velocity is tied by linear
interpolation along the surface's normal to the surface's velocity and to the flow a diagonal of a
cell further out. The forces that hold the forcing points are found with the pressure in one
projection, from a dense system with an unknown per forcing point factorized once at the start, so
the velocity is divergence-free to rounding, and like the pressure they enter each step
incrementally, so a steady state does not depend on the step or the time scheme. Inside a body, and
in the cells next to its surface behind its forcing points, the pressure is the body's own; the
fluid's is in the cells further out. `body_force(state, pb, n)` gives the force of the fluid on the
n-th body.
MAC2 immerses bodies in uniform grids, with `psolver = :fft` and every time scheme, each body at
least three cells from the domain's sides and the bodies apart, without solid blocks, scalars, a
variable viscosity or density, or a turbulence model. MAC4 and the DGSEM refuse bodies.

A problem can also carry **transported scalars**, each obeying ∂c/∂t + ∇·(u c) = κ∇²c + s with
its own diffusivity κ, source s and boundary conditions. `WithScalars` adds them to any problem,
here heat to the channel above, entering cold, with its lower wall hot and its upper wall
insulated:

```julia
heat = Scalar(diffusivity = 0.01, bcs = (south = Dirichlet(1.0), east = Neumann(), north = Neumann(), west = Dirichlet(0.0)))
h = simulate(WithScalars(Channel(), (; T = heat)), MAC2(128, 32), RK3CN(); tol = 1e-8)   # 2 s
h.state.C.T      # the temperature at the cell centres, with a layer of ghost cells around them
```

`Scalar` also takes a `source`, `(x, y, t) -> s`, an `initial` value, `(x, y) -> c` (zero by
default), and an `exact` solution, `(x, y, t) -> c`. A problem of your own declares its scalars by
extending `SwirlCFD.scalars(pb)` to return such a NamedTuple. Their conditions, one per
side, take functions of `(s, t)` as the velocity's do:

| Condition | Imposes |
|---|---|
| `Dirichlet(c)`, `Dirichlet((s, t) -> c)` | the scalar's value on the side |
| `Neumann()`, `Neumann(q)`, `Neumann((s, t) -> q)` | its derivative along the outward normal: zero unless given (an insulated wall, or an outflow the scalar leaves unchanged) |
| `Periodic()` | where the flow is periodic, and only there |

A scalar without a buoyancy is passive: the flow is the same, bit for bit, with it or without.
MAC2 convects the scalars with its velocity's scheme or with another
(`MAC2(n; scalar_scheme = VanLeer())`), and diffuses them implicitly with RK3-CN and explicitly
with the other schemes; the default step accounts for each one's diffusivity and scheme, and a
steady run waits for them too. Euler and AB2 have a default step for a scalar without diffusion
only if a TVD limiter convects it: with central differences they need it to diffuse. The DGSEM
holds each scalar at the velocity nodes, of degree p as a velocity component is, and convects it in
skew-symmetric form with an upwind flux. The velocity that carries it is the DGSEM's made
continuous across the faces between elements and projected to degree p − 1 along them (Bastian &
Rivière 2003), divergence-free at every node: the DGSEM's own is divergence-free only against the
pressures of degree p − 1. A uniform scalar then stays uniform, insulated walls conserve the
scalar to rounding, and convection neither adds to ∫ c² nor takes from it but through the upwind
flux. The DGSEM diffuses the scalars with its interior-penalty Laplacian, implicitly with RK3-CN by
fast diagonalization, and its default step accounts for them as MAC2's does. MAC4 refuses problems
with scalars.

A scalar with a `buoyancy` pushes the flow. `Buoyancy(expansion = β, gravity = (gx, gy),
reference = c₀)` adds the body force −β(c − c₀)g to the momentum equation (the Boussinesq
approximation); the defaults, β = 1, g = (0, −1) and c₀ = 0, make it c ĵ. Two problems set up
natural convection in the free-fall units of Christon, Gresho & Sutton (2002), from the Rayleigh
and Prandtl numbers: a cavity heated from the side (`H` tall) and a layer, periodic or boxed in,
heated from below. Each has a temperature `T`:

```julia
c = simulate(DifferentiallyHeatedCavity(Ra = 1e5, Pr = 0.71), MAC2(64), RK3CN())   # steady, in about 3 s
sum(wall_gradient(c.state, :T, :west)) / 64    # the hot wall's average Nusselt number, 4.5615
b = simulate(RayleighBenard(Ra = 1e4), MAC2(64), RK3CN())                        # one roll in a box
```

`wall_gradient(state, name, side)` is a scalar's derivative along a side's outward normal, as the
diffusive flux through the side takes it: on MAC2 at the faces along the side, on the DGSEM at the
nodes along it, where a wall's mean is the integral by the side's quadrature
(`sum(st.mesh.y.ω .* wall_gradient(st, :T, :west))` on the west wall of a DGSEM state `st`). On the
DGSEM the diffusive fluxes through a closed box's walls add up to the rate of change of the
scalar's total, to rounding, so they balance as closely as the run is steady. To follow a run as
it goes, `simulate` takes a `callback`, called as `callback(state, t, it)` after every step (a
probe, a time series); it must leave the state as it is. `DipoleWallCollision(Re = 625)` is Clercx
& Bruneau's (2006) vortex dipole driven against a no-slip wall, a flow to follow in time:

```julia
umax = Float64[]                                                 # the largest |u| after each step
d = simulate(DipoleWallCollision(Re = 625.0), MAC2(256), RK3CN(); tend = 1.0,
             callback = (st, t, it) -> push!(umax, maximum(abs, st.U)))   # both collisions, in about 15 s
```

A fluid can have a **variable viscosity**: the viscous term is then ∇·[2ν S(u)], S = (∇u + ∇uᵀ)/2
being the rate of strain, with ν from a model of the position, the time and the strain rate
γ̇ = √(2 S:S). `WithViscosity` gives any problem one, here a Bingham plastic in the cavity, at
Re = 1000 and Bn = 10:

```julia
plastic = Bingham(viscosity = 1e-3, yield_stress = 1e-2, regularization = 400)
b = simulate(WithViscosity(LidDrivenCavity(Re = 1000.0), plastic), MAC2(64), RK3CN())   # 5 s
```

| Model | ν |
|---|---|
| `PrescribedViscosity(f; bounds)` | f(x, y, t) |
| `PowerLaw(; consistency = K, index = n, bounds)` | K γ̇ⁿ⁻¹, within `bounds`; a shear-thinning fluid (n < 1) needs a finite upper bound, as its viscosity is infinite where it does not shear |
| `Bingham(; viscosity = νp, yield_stress = τy, regularization = m)` | νp + τy (1 − e^(−mγ̇))/γ̇, Papanastasiou's (1987) regularized plastic: where γ̇ ≫ 1/m the stress is τy + νp γ̇, Bingham's law, and where the fluid barely moves ν rises to νp + mτy |
| `Carreau(; zero_shear = ν₀, infinite_shear = ν∞, time = λ, index = n)` | ν∞ + (ν₀ − ν∞)(1 + (λγ̇)²)^((n−1)/2) |

`bounds = (νmin, νmax)` bound the viscosity a model gives, for the default step of the explicit
schemes: without a finite νmax (and, for Euler and for AB2 without a TVD limiter, a positive νmin)
they need `dt`.
`viscosity(pb)` stays the problem's own, the one in its Reynolds number. A model of your own
subtypes `ViscosityModel`, is called as `model(x, y, t, γ̇)`, and gives its bounds by extending
`SwirlCFD.viscosity_bounds(model)`. MAC2 takes the stress explicitly with Euler, AB2 and
RK3. RK3-CN takes 1.2 times the largest viscosity implicitly, by the same fast solves as a constant
one, and the rest explicitly in a predictor–corrector. A run without a model repeats the earlier
arithmetic bit for bit. The DGSEM builds the stress from the velocity's gradients with central
fluxes, at its nodes, and its penalty makes it, where ν is constant, its interior-penalty Laplacian
plus ν∇(∇·u), so that RK3-CN splits it as on MAC2. MAC4 refuses a variable viscosity.

A fluid can have a **variable density** too: the momentum equation is then
∂u/∂t + u·∇u = (1/ρ)(−∇p + ∇·[2ν S(u)]) + f, ρ being relative to a reference density by which p and
ν are divided (so `viscosity(pb)` is that of a fluid of the reference density), and the body force
f an acceleration. `WithDensity` gives any problem one. The flow carries a density that is a
function of the transported scalars, here a scalar ρ without diffusivity, which then obeys the mass
balance ∂ρ/∂t + u·∇ρ = 0, in a lock exchange: a fluid three times as dense as its neighbour,
released beside it in a closed tank under gravity.

```julia
struct Tank <: Problem end                       # a closed 2 × 1 box under gravity, g = 1
SwirlCFD.domain(::Tank) = (2.0, 1.0)
SwirlCFD.viscosity(::Tank) = 1e-3
SwirlCFD.velocity_scale(::Tank) = 1.0
SwirlCFD.lid_speed(::Tank, t) = 0.0
SwirlCFD.has_forcing(::Tank) = true
SwirlCFD.forcing(::Tank, x, y, t) = (0.0, -1.0)
lock = Scalar(diffusivity = 0.0, bcs = (south = Neumann(), east = Neumann(), north = Neumann(), west = Neumann()),
              initial = (x, y) -> 2 - tanh((x - 1) / 0.02))                    # 3 left of x = 1, 1 right of it
pb = WithDensity(WithScalars(Tank(), (; ρ = lock)), ScalarDensity(c -> c.ρ; bounds = (1, 3)))
s = simulate(pb, MAC2(256, 128; scalar_scheme = VanLeer()), RK3CN(); tend = 2.0)   # 3 s
```

The heavy fluid slumps along the floor and the light one spreads along the ceiling, the heavy
front running ahead, and the TVD scheme keeps the density between 1 and 3.

| Model | ρ |
|---|---|
| `PrescribedDensity(f; bounds)` | f(x, y, t) |
| `ScalarDensity(f; bounds)` | f(c), c being the transported scalars' values at the point, named as in `scalars(pb)` (`c.ρ`, `c.T`) |

`bounds = (ρmin, ρmax)` bound the density a model gives, for the default step of the explicit
schemes, whose viscous term has the coefficient ν/ρ: without them those schemes need `dt`. A
density that the flow does not carry conserves no mass unless the flow runs along its contours, so
a prescribed one suits manufactured solutions and flows such as a stratified fluid at rest. A
model of your own subtypes `DensityModel`, is called as `model(x, y, t, c)`, and gives its bounds by
extending `SwirlCFD.density_bounds(model)`. MAC2 keeps its pressure equation's constant
coefficient and its fast solves, splitting the pressure term as Dodd & Ferrante (2014) do (see the
[roadmap's notes](ROADMAP.md#notes-for-implementers)). Euler stays first order in time and the
other schemes are second order, RK3 included. A run without a density repeats the earlier
arithmetic bit for bit. The run's first projection settles by conjugate gradients preconditioned by
the fast solve, which a repetition of the projection then checks, or with the conjugate-gradient
pressure solver by repetitions alone. The DGSEM takes the density at its nodes, with the same
split, and settles its first projection by repetitions. MAC4 refuses a variable density.

A **turbulence model** closes the Reynolds-averaged equations with an eddy viscosity ν_t, which
joins the fluid's own in the stress, ∇·[2(ν + ν_t) S(u)]. `KEpsilon()` is the standard k-ε model
(Launder & Spalding 1974) with wall functions. `TurbulentChannel` sets up fully developed flow
between parallel walls, here at Re_τ = 1000: the walls are at y = 0 and 2, the flow is periodic
along x and driven by a body force that makes the wall's shear stress u_τ² = 1, so lengths are in
the half height and velocities in u_τ.

```julia
pb = TurbulentChannel(Re_τ = 1000)
s = simulate(pb, MAC2(4, 20), RK3CN(); tol = 1e-8)      # steady in a second, the first cells at y⁺ = 50
wall_shear_stress(s.state, pb, :south)                  # u_τ² = 1 along the wall
```

The model carries k and ε at the cell centres. They are convected by its `scheme` (van Leer's
limiter by default, which keeps them positive), diffused with ν + ν_t/σ, produced by the shear and
destroyed point-implicitly. They take a step after each step of the flow, in substeps where their
explicit diffusion needs them, and a steady run waits for them too. They lag the flow by a step
and are first order in time, so the model is for steady flows. With wall functions (the default)
the cells next to a no-slip wall must lie in the log layer, y⁺ ≳ 30. There the wall's shear stress,
k's production and ε follow the log law u⁺ = ln(E y⁺)/κ at the friction velocity Cμ^(1/4)√k, and k
has no flux through the wall. Each field is periodic where the flow is and has no flux through the
other sides. An inflow needs their values, as does a wall without wall functions:
`bcs = (k = sides, ε = sides)` gives each field `Dirichlet`, `Neumann` or `Periodic` sides.
`initial = (k = ..., ε = ...)` gives the fields at t = 0, by default an intensity of 5% of the
velocity scale and a length of 7% of the domain's smaller side. The constants are keywords,
`KEpsilon(Cμ = 0.09, C1 = 1.44, C2 = 1.92, σk = 1.0, σε = 1.3, κ = 0.41, E = 9.8)`.
`WithViscosity(pb, KEpsilon())` gives any problem the model. The eddy viscosity has no bound known
in advance, so Euler, AB2 and RK3 need `dt`. MAC4 and the DGSEM refuse a turbulence model, and MAC2
refuses one in a fluid of variable density.

`LaunderSharmaKEpsilon()` (Launder & Sharma 1974, as OpenFOAM's LaunderSharmaKE takes it) and
`ChienKEpsilon()` (Chien 1982, as NASA's Turbulence Modeling Resource specifies it) are
low-Reynolds-number k-ε models. Instead of bridging the viscous sublayer with wall functions they
resolve it, on grids whose first cells' centres lie at y⁺ ≲ 1. They carry k and ε̃, the dissipation
less its value at the wall, both zero on a no-slip wall, and damp ν_t = Cμ fμ k²/ε̃ there: Launder
and Sharma's fμ depends on the turbulence's Reynolds number k²/(νε̃), Chien's on y⁺ = u_τ d/ν, d
being the distance to the nearest no-slip wall. Their extra terms carry k and ε̃ to the wall (for
Chien's model, u_τ comes from the three cells nearest each wall, so it needs at least 4 cells
across). Beyond a wall the ghosts lie on the parabola through the wall and the two cells nearest,
exact for the y² at which k vanishes, and the diffusion of k and ε̃ across y is implicit, a
tridiagonal solve along each column, so the fine cells at the walls cost no extra substeps. Here at
Re_τ = 395, on cells clustered at the walls:

```julia
pb = TurbulentChannel(Re_τ = 395, L = 4, model = ChienKEpsilon())
s = simulate(pb, MAC2(4, 128; y = ClusteredSpacing(2.5)), RK3CN(); dt = 0.05, tol = 1e-8)   # y⁺ = 0.22 at the first cells
```

The flow is uniform along the channel, so its length L only sets the step that convection along it
allows. The default step follows the cells' widths along the channel too, up to half its height,
and not the fine cells across it. The constants are keywords
(`ChienKEpsilon(Cμ = 0.09, C1 = 1.35, C2 = 1.8, σk = 1.0, σε = 1.3)`, and Launder and Sharma's
C1 = 1.44 and C2 = 1.92), and `bcs`, `initial`, `sources` and `exact` are as for `KEpsilon`, by
default k = ε̃ = 0 on the no-slip walls. In the channel, Launder and Sharma's model needs finer
cells than Chien's: with the first centres at y⁺ ≈ 0.15 its bulk velocity is within 0.6% of its
grid-converged value, Chien's within 0.1%.

`KOmega()` (Wilcox 2006), `KOmegaSST()` (Menter 1994) and `SpalartAllmaras()` (Spalart & Allmaras
1992), as NASA's Turbulence Modeling Resource specifies them, resolve the sublayer too. The k-ω
models carry k and ω, the turbulence's specific rate of dissipation, with ν_t = k/ω̂ (Wilcox's
stress limiter ω̂) or SST's a1k/max(a1ω, ΩF2). k vanishes on a no-slip wall, and ω, which grows
toward one as 6ν/(βy²), takes that value at the centres of the cells next to it
(`wall_treatment = true`, the default, as OpenFOAM's ω condition does in the sublayer).
`KOmegaSST(limiter = :strain)` limits ν_t by the strain rate instead of the vorticity Ω, as Menter,
Kuntz & Langtry's (2003) SST does; the two agree in a parallel shear flow. Try it where a steady run
with SST does not settle: where Ω passes through zero in a fluid still strained, as in the core
behind an inflow, the default's ν_t rises to a sharp peak that can keep the flow unsteady.
Spalart–Allmaras carries ν̃, zero on a no-slip wall, with ν_t = ν̃ f_v1. SST's blending functions
and Spalart–Allmaras's terms read the distance from each cell's centre to the nearest no-slip side
or block side. MAC2 takes them as it takes the low-Reynolds-number k-ε models, on the same grids:

```julia
pb = TurbulentChannel(Re_τ = 395, L = 4, model = SpalartAllmaras())
s = simulate(pb, MAC2(4, 128; y = ClusteredSpacing(2.5)), RK3CN(); dt = 0.05, tol = 1e-8)
```

The constants are keywords (`KOmega(βstar = 0.09, β0 = 0.0708, γ = 13/25, σk = 0.6, σω = 0.5,
σd0 = 0.125, Clim = 7/8)`, SST's two sets `σk1`, `σω1`, `β1` and `σk2`, `σω2`, `β2`, and
Spalart–Allmaras's `cb1`, `σ`, `cb2`, `cw2`, `cw3`, `cv1`, `ct3` and `ct4`), and `bcs`, `initial`,
`sources` and `exact` name their fields, `(k = ..., ω = ...)` or `(ν̃ = ...,)`. In the channel the
k-ω models converge only at first order with the grid, since ω's sublayer profile is singular at
the wall, and Spalart–Allmaras at second, as Chien's model does.

`TurbulentBackwardStep` is Driver & Seegmiller's (1985) backward-facing step, a validation case of
NASA's Turbulence Modeling Resource, for the standard model with wall functions; `model` takes the
k-ω models or Spalart–Allmaras instead, though the cells they need at the walls would make a run on
MAC2 take millions of steps ([turbulent_backward_step](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/turbulent_backward_step)).
Lengths are in the step's height H: the channel is 8 high over the step and 9 behind it, and the
fluid enters it 100 ahead of the step at the uniform velocity 1, with turbulence of intensity
`Tu = 0.01` and viscosity ratio `ratio = 10`. The step is a solid block, and the channel's boundary
layers grow along it to the experiment's Re_θ ≈ 5000 at x/H = −4, where Re_H = 34,300 on the
inflow's velocity becomes the experiment's 36,000 on the centreline velocity U_ref. That case's
helpers build the stretched grids and score a run: on 266 × 60 cells, which take 2 minutes, the flow
reattaches 5.27 step heights behind the step, against the measured 6.26.

**Turbulent natural convection.** In a turbulent flow a scalar diffuses with κ + ν_t/σ_t, σ_t
being its `turbulent_prandtl` (`Scalar(...; turbulent_prandtl = 0.9)`, the default), and a buoyant
scalar's stratification feeds the turbulence: it produces k at the rate G = ν_t B, B = −b·∇c/σ_t
summed over the buoyant scalars, b = −βg being each one's force per unit of c. G is positive where
the fluid is unstably stratified and destroys k where it is stable. The k-ε models add
C1 C3 (ε/k) G to ε's equation, with C3 = tanh(|u_b|/|u_⊥|), u_b being the velocity along g and u_⊥
across it, so that the term is whole in a layer rising along a heated wall and vanishes in one
flowing across gravity. The k-ω models add (ω/k)[(γ + 1)C3 G − G] to ω's, what those terms become
with ε = β*kω, as γ = C1 − 1 (SST blending γ). Each term's positive part is a source and its
negative part a destruction, taken point-implicitly, so that the fields stay positive.
Spalart–Allmaras has no buoyancy term: ν̃ feels the buoyancy only through the flow. MAC2 diffuses
the scalars as it does the velocity with a variable viscosity: at a face the diffusivity is the
mean of the cells' either side, and RK3-CN takes 1.2 times the largest implicitly and the rest
explicitly, in a predictor–corrector. The models that resolve the sublayer make ν_t vanish on a
no-slip wall, so the wall's flux is molecular; the k-ε model's wall functions have no thermal
counterpart, and with them the wall cell's eddy diffusivity reaches the wall.
`DifferentiallyHeatedCavity(; ends = :conducting)` holds the floor and the ceiling at θ = 1/2 − x,
falling linearly from the hot wall to the cold one, as the partially conducting ends of Betts &
Bokhari's (2000) tall cavity nearly do ([turbulent_tall_cavity](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/turbulent_tall_cavity));
the default, `ends = :insulated`, lets no heat through them:

```julia
pb = WithViscosity(DifferentiallyHeatedCavity(Ra = 0.86e6, H = 2180 / 76.2, ends = :conducting), LaunderSharmaKEpsilon())
s = simulate(pb, MAC2(32, 256; x = ClusteredSpacing(2.0), y = ClusteredSpacing(2.0)), RK3CN(); dt = 0.02, tol = 1e-5)
```

**Phase fields.** Two immiscible fluids of the same density and viscosity are told apart by a
phase field φ, 1 in one and −1 in the other, which obeys the Cahn–Hilliard equation
∂φ/∂t + ∇·(uφ) = M∇²μ, μ = (λ/ε²)(φ³ − φ) − λ∇²φ being the chemical potential, M the mobility, ε
the interface's width and λ = 3σε/(2√2) for the surface tension σ. Across a flat interface at rest
φ = tanh(n/(√2ε)), n the distance from it, and the flow feels the capillary force μ∇φ (the
fluids' density is 1). `PhaseField(; mobility, width, tension)` is a `Scalar` with a
`CahnHilliard`, its sides `Neumann()`, through which neither φ nor μ flows, or periodic, and
`chemical_potential(state, pb, name)` gives μ. MAC2 takes ∇⁴φ as the five-point Laplacian twice,
the first with ghosts that mirror it through a wall as φ's do. RK3-CN takes the φ³ term in a
predictor–corrector, as it takes a variable viscosity, and the rest by Crank–Nicolson, one fast
biharmonic solve per substep, second order in time; Euler, AB2 and RK3 take the φ³ term explicitly
and the rest by backward Euler, first order. The capillary force on a face is the mean of the two
cells' μ times the difference of their φ: at rest μ is uniform, and the force is then the discrete
gradient of μφ, which the pressure takes up exactly, so a drop at rest stays at rest to rounding.
The default step keeps within the capillary waves' limit, for RK3-CN √3/ω with ω = √(σk³/2) at
the grid's shortest wave, k = π/h, and for the explicit schemes within the Cahn–Hilliard term's
too ([static_drop](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/static_drop), [capillary_wave](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/capillary_wave)):

```julia
pb = StaticDrop(width = 2 / 64, mobility = 0.01)     # R = 0.25 in the unit box, σ = 1, ν = 0.1
s = simulate(pb, MAC2(64), RK3CN(); tol = 1e-10)
μ = chemical_potential(s.state, pb, :φ)              # uniform at rest: the pressure jump is μ₀(φ_in − φ_out) ≈ σ/R
```

**Two fluids.** `TwoFluids(; densities, viscosities)`, a phase field's `fluids` (`PhaseField(;
mobility, width, tension, fluids)`), gives the fluids densities (ρ₁, ρ₂) and viscosities (μ₁, μ₂) of
their own, the first those of φ = 1. Both are linear in φ, clamped to [−1, 1], and the momentum
equation is that of Dong & Shen (2012),
∂u/∂t + u·∇u = (1/ρ)(−∇p + ∇·[2μ S(u)] + μ_c∇φ − J·∇u) + f, J = −((ρ₁ − ρ₂)/2) M∇μ_c,
μ_c the chemical potential and f an acceleration such as gravity; J is the mass flux that the
Cahn–Hilliard diffusion carries, and with it the momentum is consistent with the mass. The problem's
`viscosity(pb)` sets only its Reynolds number's scale: the fluids' own μ/ρ are those of the flow.
MAC2 keeps the variable density's constant-coefficient pressure equation (Dodd & Ferrante's split)
and takes J·∇u by central differences. The run's first projection, which has no earlier pressure to
extrapolate, settles by conjugate gradients preconditioned by the fast solve, in about 35 iterations
at 10:1 and 350 at 1000:1 on every grid, and a repetition of the projection then finds nothing left
to settle. RK3-CN takes 1.2 times the largest μ/ρ of the faces implicitly, and the default step
keeps within the capillary waves' limit with ω = √(σk³/(ρ₁ + ρ₂)). A phase field with `TwoFluids` is
the problem's only density and viscosity model, so `WithDensity` and `WithViscosity` refuse it, and
only one phase field may have it. J/ρ is a velocity that the step does not see: in the bubble of
density ratio 1000 a mobility of 1e-4 blows up on 256 × 512 cells, with the step halved too, where
1e-5 runs. `RisingBubble(; case, width, mobility)` sets up the two cases of Hysing et al.'s (2009)
benchmark and `RayleighTaylor(; atwood, reynolds, amplitude, tension, width, mobility)` a
single-mode Rayleigh–Taylor instability
([rising_bubble](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/rising_bubble), [rayleigh_taylor](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/rayleigh_taylor)):

```julia
pb = RisingBubble(case = 2, width = 2 / 128, mobility = 1e-5)   # densities 1000 and 1, viscosities 10 and 0.1
s = simulate(pb, MAC2(128, 256), RK3CN(); tend = 3.0)           # 7 s
```

**Volumes of fluid.** `VolumeOfFluid(; shape, tension, fluids, bcs, smoothing)` is a `Scalar` with a
`VolumeTracking`: the fraction c of each cell that fluid 1 fills, at first the part where
`shape(x, y) > 0`, which the flow carries without diffusion, ∂c/∂t + ∇·(uc) = 0. Unlike a phase
field's, the interface stays sharp: MAC2 reconstructs it in each cell that it crosses as a straight
segment (PLIC), its normal the mixed Youngs-centred estimate from the 3 × 3 cells around, and moves
the fluids across the faces geometrically, one direction after the other, with Weymouth & Yue's
(2010) correction, which keeps c within [0, 1] and each fluid's volume to rounding. The time schemes
advect c by half a step at each step's start, x then y, and by the other half at its end, y then x,
a half-step split into parts where a face's Courant number would exceed 1/2. The surface tension σ
pushes the flow with the force σκ∇c, the curvature κ from Popinet's (2009) height functions, taken
at the faces as the pressure gradient is, so that the pressure can balance it exactly (balanced
force, Francois et al. 2006), and a drop comes to rest to rounding. The fluids have the problem's
density 1 and viscosity, or with `fluids = TwoFluids(; densities, viscosities)` their own, the
density linear in c smoothed over the 3 × 3 cells around each cell (unless `smoothing = false`) and
the viscosity harmonic in c, and every projection is then settled by conjugate gradients
preconditioned by the fast solve, so the conjugate-gradient pressure solver is refused. The bubble
of density ratio 1000 needs all three: without any one of them it ends too high or too low, or the
run diverges ([src/mac/volume_of_fluid.jl](src/mac/volume_of_fluid.jl)). The default step keeps the
interface within half a cell in each half-step at the velocity scale, dt ≤ h/U, and within the
capillary waves' limit, as a phase field's does. MAC2 tracks one volume fraction, on uniform square
cells, between walls and across periodic sides, its own sides `Neumann()` (the interface meets a
wall at right angles) or periodic, and refuses it with a phase field, a turbulence model or solid
blocks; MAC4 and the DGSEM refuse it. `interface_segments(state, pb)` gives the PLIC segments,
`interface_curvature(state, pb)` the curvature at the cells, and `advect_fraction(shape, ψ; N,
tend, steps)` advects a volume fraction alone in the velocity of a stream function ψ. `StaticDrop`
and `RisingBubble` take `vof = true`, and `DamBreak()` sets up Martin & Moyce's (1952) collapsing
water column, in units of the column's width a and of √(a/g)
([interface_advection](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/interface_advection),
[static_drop](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/static_drop), [rising_bubble](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/rising_bubble),
[dam_break](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/dam_break)):

```julia
pb = RisingBubble(case = 2, vof = true)                       # the same bubble, a volume fraction
s = simulate(pb, MAC2(128, 256), RK3CN(); tend = 3.0)         # 101 s, every projection settled
segs = interface_segments(s.state, pb)                        # ((x₁, y₁), (x₂, y₂)) in each cell
s = simulate(DamBreak(), MAC2(160, 80; scheme = VanLeer()), RK3CN(); tend = 2.5)   # 20 s
```

**Conservative level sets.** `ConservativeLevelSet(; shape, tension, fluids, bcs, width)` is the
same `Scalar` with a `VolumeTracking` whose `method` is `LevelSet(; width)` rather than `PLIC()`:
fluid 1's volume fraction ψ smoothed across the interface into Olsson & Kreiss's (2005) profile
ψ = ½(1 + tanh(d/(2ε))) of the signed distance d, positive in fluid 1, with ε = `width` cells (1 by
default), at first from `shape`, which should be the signed distance (`Disk` is). MAC2 carries ψ in
flux form, ∂ψ/∂t + ∇·(uψ) = 0, with the scalars' van Leer fluxes and Shu & Osher's three-stage
Runge–Kutta scheme, half a step at each step's start and end as it advects a volume fraction, which
keeps ψ within [0, 1] and each fluid's volume to rounding. After each half-step it restores the
profile that the advection smears by Olsson & Kreiss's reinitialization, ψ_τ + ∇·(ψ(1 − ψ)n) = ε∇²ψ,
over the pseudo-time τ of half the largest distance that the fluids moved, so that fluids at rest
are left alone, its normals n from ψ smoothed twice (from ψ itself it gathers what the advection
leaves behind the interface into droplets). The curvature comes from the profile inverted to the
signed distance, ε ln(ψ/(1 − ψ)), at second order, and the surface tension σκ∇ψ, the density and the
viscosity are a volume fraction's, the density from ψ itself, without smoothing
([src/mac/level_set.jl](src/mac/level_set.jl)). The interface is ψ's 0.5-contour, whose segments
`interface_segments(state, pb)` gives by marching squares; `advect_fraction` takes
`method = LevelSet()`. Against the volume fraction, a drop's pressure jump is 6 to 15 times nearer
Laplace's but its currents, which fall fourfold per refinement, do not vanish; the interface
advection's errors are 1.3 to 2.8 times larger; and the bubbles near the reference data more
slowly, as the profile thins with the grid. `StaticDrop`, `RisingBubble` and `DamBreak` take
`level_set = true`:

```julia
pb = RisingBubble(case = 2, level_set = true)                 # the same bubble, a conservative level set
s = simulate(pb, MAC2(128, 256), RK3CN(); tend = 3.0)         # every projection settled
```

**3D.** A problem in 3D subtypes `Problem3D`. Its `domain` is `(Lx, Ly, Lz)`, its
`boundary_conditions` name six sides, `west`, `east`, `south`, `north`, `back` (z = 0) and `front`
(z = Lz), each `NoSlip`, `FreeSlip` or `Periodic`, and its data take the position as `(x, y, z)`:
`forcing(pb, x, y, z, t)` and `initial_velocity(pb, x, y, z)` give `(u, v, w)`. A wall moves along
itself at a velocity `(s1, s2, t) -> (a, b)` of its two coordinates, taken in the order x, y, z.
`MAC2(Nx, Ny, Nz)` covers the box with `Nx × Ny × Nz` cells (`MAC2(N)` with `N³`), uniform or
stretched along each direction (`x`, `y` and `z` take the spacings), and the state's velocity is
`(U, V, W)`. Its operators are the 2D ones in each direction, central convection that conserves the
kinetic energy and the seven-point Laplacian, and it solves for the pressure and RK3-CN's implicit
viscous step directly, by fast transforms along the uniform directions and dense eigendecompositions
along the stretched ones, so every time scheme runs. `LidDrivenCavity3D` slides its lid at y = Ly
along x, uniformly or, with `regularized = true`, slowing to rest at the lid's edges with its
gradient, as the lid of Bouffanais, Deville & Leriche (2007) does; `BeltramiFlow` is an exact
solution in a periodic box, `ManufacturedSolution3D` a manufactured one between walls, and
`Extruded(pb; Lz)` extends a 2D problem along z, periodically, which MAC2 in 3D then solves as MAC2
in 2D does, to rounding. In 3D MAC2 convects centrally and solves for the pressure directly;
scalars, a variable density, solid blocks, bodies and RANS models are 2D only, and MAC4 and the
DGSEM refuse problems in 3D ([src/mac/mac2_3d.jl](src/mac/mac2_3d.jl)).

**Large-eddy simulation.** An `LESModel` given to a problem in 3D by `WithViscosity` adds an eddy
viscosity ν_t to the viscosity, computed at the cell centres from the whole velocity gradient, the
filter width Δ the cube root of the cell's volume: `Smagorinsky(; constant = 0.18, damping)`,
ν_t = (C_s Δ)²|S|, where `damping(x, y, z)` scales C_s; `WALE(; constant = 0.586)` (Ducros, Nicoud &
Poinsot 1998), which vanishes in pure shear and at walls; `Vreman(; constant = 0.07)` (Vreman 2004),
on the anisotropic cell; and `DynamicSmagorinsky(; average, max_coefficient = 0.18^2)`, whose
coefficient comes from the resolved field and a test filter twice as wide as Bouffanais, Deville &
Leriche (2007) write it, averaged along the homogeneous directions named in `average` and clipped to
[0, `max_coefficient`]. MAC2 takes the stress ∇·[2(ν + ν_t)S] with its shear stresses at the cells'
edges, each with the mean viscosity of the four cells around it, and RK3-CN keeps its fast implicit
solves by the variable viscosity's predictor–corrector. `TurbulentChannel3D` sets up the channel in
wall units, starting from the 1/7 power law with eddies that set off the turbulence
([src/les.jl](src/les.jl), [src/mac/stress3.jl](src/mac/stress3.jl),
[les_channel](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/les_channel), [cubic_cavity](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/cubic_cavity)):

```julia
s = simulate(LidDrivenCavity3D(Re = 400.0), MAC2(32), RK3CN(); tend = 10.0)   # 4 s
s.u_cl                                                        # u along x = Lx/2, z = Lz/2
pb = WithViscosity(TurbulentChannel3D(), WALE())              # Re_τ = 180
d = MAC2(32, 48, 32; y = ClusteredSpacing(2.0))               # the first centres at y⁺ = 0.6
s = simulate(pb, d, RK3CN(); tend = 20.0, dt = 0.005)         # 5 min
```

**Steady states and their stability.** `steady_state(pb, d)` finds the steady flow without following
it in time, by a Newton–Krylov method that forms no matrix: its equations are "one step leaves the
state as it is", for a step that takes the diffusion and the pressure implicitly, whose length only
preconditions them. From rest it goes through backward Euler steps in time that lengthen as the
residual falls. It also finds steady flows that are unstable, which `simulate` would leave, and
`from` starts it from another steady state, at a nearby Re say. `leading_modes(pb, d, state)` then
gives the least stable eigenvalues λ of the flow linearized about that state, whose disturbances
grow as e^{λt}, and their modes, by Arnoldi's method on the time scheme's own steps. Both work with
MAC2, in 2D and 3D, MAC4 and the DGSEM, with transported scalars and their buoyancy and with
immersed bodies, for a constant viscosity and density and without solid blocks
([src/steady.jl](src/steady.jl)):

```julia
pb, d = LidDrivenCavity(Re = 1000.0), MAC2(128)
s = steady_state(pb, d)                            # what simulate returns, but for the times
r = steady_state(LidDrivenCavity(Re = 2000.0), d; from = s.state)
m = leading_modes(pb, d, s.state; nev = 3)
m.values                                           # growth rates and angular frequencies, σ + iω
```

## Verification

[SwirlCFD-Verification](https://github.com/Yuvraj2710/SwirlCFD-Verification) holds the evidence that
the code solves its equations correctly and agrees with published flows: the orders of accuracy on
manufactured and exact solutions
([convergence/](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/convergence)) and 23
flows against theory, experiments and other codes
([validation/](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation)), each with its
script, its reference data and its results. Coarse versions of the 23 run on every pull request here;
the full studies run there on demand, and their tables are compared with the recorded ones.

| Discretization | Order in space (velocity) | Lid-driven cavity at Re = 1000, largest centreline errors in u and v |
|---|---|---|
| MAC2 | 2 | 1.24e-3 and 2.10e-3 on 256² cells |
| MAC4 | 4 | 1.66e-4 and 2.07e-4 on 128² cells |
| DGSEM of degree p | p + 1 | 1.54e-3 and 1.63e-3 on 8 × 8 elements of degree 8 |

The time schemes keep their orders: Euler 1, AB2 2, RK3 3 and RK3-CN 2.

## Performance

The pressure solve is a direct cosine transform, so the cost of a run is set by how many steps
it takes. Each scheme has a default step (`stable_dt`); where it is not positive and finite, as
for RK3-CN when the velocity scale is zero, `simulate` asks for `dt`. RK3-CN takes the viscous
terms implicitly and its step is limited by the CFL condition alone, with safety factors measured
on the cavity; one of its steps costs five (van Leer) to seven (central) AB2 steps. AB2's step is
0.7 times the exact limit of the linear problem at |u| = |v| = U, or a bound just below it: with a
limiter, dt (4U/h + 8ν/h²) ≤ 1, convection and viscosity together; with central convection
dt ≤ h²/8ν and dt³ ≤ νh²/(2U⁴), since AB2's growth on the imaginary axis is of fourth order in the
frequency. On the cavity (N = 32 to 128, Re = 30 to 10⁴) it keeps a margin of at least 1.4. Steps
to a steady state at the default steps (residual 1e-6 at Re = 100, 1e-5 at Re = 1000):

| Case | AB2: dt | steps | RK3-CN: dt | steps |
|---|---|---|---|---|
| Re = 100, central, N = 64 | 2.14e-3 | 10,306 | 2.03e-2 | 1,086 |
| Re = 100, central, N = 128 | 5.34e-4 | 41,208 | 1.01e-2 | 2,169 |
| Re = 1000, van Leer, N = 64 | 2.42e-3 | 30,460 | 1.08e-2 | 6,822 |
| Re = 1000, van Leer, N = 128 | 1.09e-3 | 69,416 | 5.41e-3 | 13,961 |

Both schemes reach the same steady solution (to 1.2e-7 on the centreline). At Re = 100 viscosity
limits AB2, whose step scales with h², so RK3-CN's advantage grows with N: counting its steps' higher
cost, its run costs about 1.4 times less on 64 × 64 cells and 2.7 times less on 128 × 128. At
Re = 1000 AB2 takes about five steps to RK3-CN's one, so the two cost about the same.

MAC4's pressure and viscous solves are direct too: fast diagonalization takes four N × N matrix
products, which on four BLAS threads cost 1.1–1.2 times MAC2's cosine-transform solve at
N = 128–256 (about four times on one thread). A MAC4 step with RK3-CN costs 1.2 MAC2 steps at
N = 128 and 1.3 at N = 256 on four BLAS threads (1.3 and 2.1 on one; medians on GitHub's Linux
runners), and its default step is 0.6 times MAC2's, so a unit of simulated time costs 2.0 to 2.2
times as much on the same grid. The accuracy more than pays for it: on the cavity at Re = 1000,
MAC4 at N = 128 reached the steady state in 70 s, against 371 s for MAC2 with van Leer at N = 256,
with a centreline error 7.5 times smaller, before its loops ran on vector instructions, which about
halved the time of its step.

The timings and stability margins come from the studies in SwirlCFD-Verification's
[convergence/](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/convergence).

**Multithreading.** With several threads, `julia -t 4` or `JULIA_NUM_THREADS=4`, MAC2 spreads the
loops of its kernels over them, a block of columns or of entries to each thread, and so do the fast
transforms of its pressure and viscous solves, a block of lines to each
([src/threads.jl](src/threads.jl)). Each entry is computed as on one thread, and the sums and
largest values are taken on one, so a run gives the same bits on any number of threads. Loops over
fewer than 131 072 entries (362² cells) stay on one thread, where the threads would cost more than
they save (on an Apple M3 a lower threshold made steps on 128² to 256² cells slower on several
threads than on one), and `SwirlCFD.threading(false)` keeps every loop on one thread
(`threading(true)` brings the threads back). On one thread a step of MAC2 allocates nothing; on
several, each loop that spreads allocates its tasks, a few hundred bytes. Threads pay only while
they have cores to themselves: when other programs keep the cores busy, each loop waits for its
threads, and a run can take longer than on one thread.

The rest still runs on one thread: the scalars' transport, the turbulence models, a variable
viscosity, the volume fraction's and the level set's advection, the bodies' and the solid blocks'
corrections, MAC2 in 3D but for its time schemes' updates, MAC4 (whose matrix products use BLAS's
own threads) and the DGSEM.

On long channels the DGSEM's linear operators and direct solves cost O(N) for each line of N nodes
along the channel, not O(N²): on lines of more than 16 elements the operators are applied by their
bands, since elements couple only to their neighbours, and the solves eliminate along the line, each
eigenvector across it a banded symmetric system, where the shorter lines take matrix products and
fast diagonalization. The two agree to rounding. A periodic line's operators are applied by their
bands too, but its solves stay dense. On the backward-facing step, one RK3-CN step took, before and
after (medians on GitHub's Linux runners, each pair on the same machine):

| Elements | BLAS threads | matrix products | bands | ratio |
|---|---|---|---|---|
| 30 × 4, p = 4 | 1 | 1.80 ms | 1.10 ms | 1.6 |
| 30 × 4, p = 4 | 4 | 0.97 ms | 0.77 ms | 1.3 |
| 60 × 4, p = 8 | 1 | 32.8 ms | 8.4 ms | 3.9 |
| 60 × 4, p = 8 | 4 | 16.9 ms | 7.2 ms | 2.4 |

A BenchmarkTools suite in [benchmark/](benchmark/) times MAC2's kernels on the cavity's flow at
Re = 1000 on 128² and 512² cells, MAC4's on 64² to 256², the DGSEM's on long lines of elements, and
one step of each kind of run: the time schemes, stretched cells, a scalar with buoyancy, a
turbulence model, a volume of fluid, an immersed body, MAC2 in 3D alone and with the dynamic model,
MAC4 and the DGSEM.
[benchmark/run.jl](benchmark/run.jl) runs it, saves the medians and compares them with an earlier
run's; CI runs each benchmark once, so that the suite keeps working:

```bash
julia --project=benchmark -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=benchmark benchmark/run.jl          # the medians in benchmark/results.json
julia --project=benchmark benchmark/run.jl new.json benchmark/results.json   # and their ratios to an earlier run's
julia -t 4 --project=benchmark benchmark/run.jl     # on four threads
julia --project=benchmark benchmark/run.jl --only=DGSEM   # those whose group or step names the DGSEM
gh workflow run Timings.yml --ref <branch> -f benchmarks=DGSEM   # them on a GitHub runner, <branch> against master
```

**On a GPU.** `OnDevice(MAC2(...), backend)` runs MAC2 in 2D on a GPU, through
[KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl): load the GPU's own package
and give its backend, `CUDABackend()` for CUDA.jl, `MetalBackend()` for Metal.jl:

```julia
using SwirlCFD, Metal                              # or CUDA
s = simulate(LidDrivenCavity(Re = 1000.0), OnDevice(MAC2(512), MetalBackend()), RK3CN(); tol = 1e-3)
on_host(s.state).U                                 # the state's arrays live on the GPU; this copies them back
```

It runs the CPU's own loops, launched as kernels, and takes every boundary condition, convection
scheme, spacing and time scheme, for a fluid of constant viscosity and density without scalars, solid
blocks or immersed bodies. The problem's own functions, its sides' velocities and its forcing, still
run on the CPU: the sides' values are copied when they change, a forcing's over the whole grid at
every substep, which slows the run down. The numbers are Float64 where the GPU has it and
Float32 otherwise, as on Apple's, or as `precision` says. In Float32 a steady run's residual stops
falling near 10⁻⁷ U/Δt, so give it a `tol` above that, or a `tend`. KernelAbstractions.jl is an
optional dependency: without it nothing of this loads
([src/mac/device.jl](src/mac/device.jl), [ext/](ext/)).

## Architecture

The code separates what is solved, how space is discretized, and how time advances:

| Role | Abstract type | Available | Where |
|---|---|---|---|
| Problem | `Problem` | `LidDrivenCavity`, `BackwardFacingStep`, `DipoleWallCollision`, `ManufacturedSolution`, and with exact solutions `TaylorGreenVortex`, `CouetteFlow`, `PoiseuilleFlow`, `KovasznayFlow`, `StokesSecondProblem`; driven by buoyancy, `DifferentiallyHeatedCavity`, `RayleighBenard`; with two fluids, `StaticDrop`, `CapillaryWave`, `RisingBubble`, `RayleighTaylor`, `DamBreak`; with an immersed body, `CylinderInChannel` | [src/problems.jl](src/problems.jl), [src/buoyant_flows.jl](src/buoyant_flows.jl), [src/phase_field.jl](src/phase_field.jl), [src/two_fluids.jl](src/two_fluids.jl), [src/volume_of_fluid.jl](src/volume_of_fluid.jl), [src/bodies.jl](src/bodies.jl) |
| Boundary condition | `BoundaryCondition` | `NoSlip`, `FreeSlip`, `Periodic`, `Inflow`, `Outflow`, one per side | [src/boundary_conditions.jl](src/boundary_conditions.jl) |
| Transported scalar | `Scalar`, its conditions `ScalarCondition` | `Dirichlet` and `Neumann`, or `Periodic` where the flow is, one per side; a `Buoyancy`, through which it pushes the flow; a `CahnHilliard`, which makes it a phase field (`PhaseField`), or a `VolumeTracking`, which makes it a volume fraction (`VolumeOfFluid`, `PLIC()`) or a conservative level set (`ConservativeLevelSet`, `LevelSet()`), either with `TwoFluids` of their own densities and viscosities; `WithScalars` adds scalars to any problem | [src/scalars.jl](src/scalars.jl) |
| Viscosity model | `ViscosityModel` | `PrescribedViscosity`, `PowerLaw`, `Bingham`, `Carreau`; `WithViscosity` gives any problem one | [src/viscosity.jl](src/viscosity.jl) |
| Density model | `DensityModel` | `PrescribedDensity`, `ScalarDensity`; `WithDensity` gives any problem one; a phase field's or a volume fraction's `TwoFluids` gives the density and viscosity of its own | [src/density.jl](src/density.jl), [src/two_fluids.jl](src/two_fluids.jl) |
| Spatial discretization | `Discretization` | `MAC2`: second-order staggered finite volumes, any rectangle, uniform or stretched cells; `MAC4`: fourth-order staggered finite differences, unit square; `DGSEM`: discontinuous Galerkin spectral elements of any degree, any rectangle | [src/mac/](src/mac/), [src/dgsem/](src/dgsem/) |
| Time scheme | `TimeScheme` | `Euler`, `AB2`, `RK3`, `RK3CN` | [src/timestepping.jl](src/timestepping.jl) |

`simulate(problem, discretization, timescheme; tol, maxit, dt, tend, callback)` runs any combination. The
time schemes, the driver and the verification helpers call only the methods declared in
[src/interface.jl](src/interface.jl), so a discretization that implements them works with every
problem and time scheme without touching either.

Every step, or every Runge–Kutta substep, follows the same incremental-projection pattern:

```
step's start       advect_interface!(half = 1)                   (a volume fraction, once per step: the first half)
explicit terms     convection!, laplacian!, add_forcing!         at the (sub)step's start time
                   stress_divergence!                            (a variable viscosity)
                   update_density!, divide_by_density!           (a variable density: the viscous term over ρ)
                   add_buoyancy!                                 (scalars with a buoyancy)
                   add_capillary_force!, phase_field_terms!      (phase fields; volume fractions the force only)
                   scalar_convection!, scalar_laplacian!, add_scalar_sources!   (scalars)
predictor          u += dt·(explicit terms); each scalar c += dt·(its explicit terms), then
                   implicit_scalar_diffusion! (RK3CN), implicit_phase_field! (phase fields)
                   and apply_scalar_bc! at the end time;
                   add_pressure_gradient!(-dt) with the old pressure, or with a variable density
                   update_density! at the end time and add_pressure_acceleration!(-dt) with the
                   pressure extrapolated
implicit viscosity implicit_viscous!                             RK3CN only, at the end time
projection         apply_bc!, project!, update_pressure!         at the end time
                   settle_pressure!                              (a variable density, the run's first projection;
                                                                  with a volume fraction, every projection)
step's end         advect_interface!(half = 2)                   (a volume fraction, once per step: the second half)
```

The pressure a step leaves is its mean over its last (sub)step. After each step `simulate` puts in
the state the pressure, and MAC2's bodies' forces, extrapolated to the step's end from the last two
steps', and gives the next step back the scheme's own, which the pattern above takes (`pressure_lag`
in [src/timestepping.jl](src/timestepping.jl), [src/driver.jl](src/driver.jl); see [the pressure in
time](#verification)).

MAC2, MAC4 and the DGSEM take their direct solves from one solver layer,
[src/mac/solvers.jl](src/mac/solvers.jl). Their pressure and viscous operators are separable,
L = A_x ⊗ I + I ⊗ A_y, so each 1D operator is diagonalized once, and a solve transforms, divides by
the eigenvalues and transforms back (fast diagonalization, `FastDiag`). A 1D operator is
diagonalized either by the FFTW transform that matches where its unknowns sit and how its two ends
close (`FFTLine`: Neumann, Dirichlet or periodic, on cell centres or on faces) or by a dense
eigendecomposition (`DenseLine`, for any operator with real eigenvalues). MAC2's lines close as
the sides' conditions say: its pressure is Neumann at a wall or an inflow, Dirichlet at an outflow
and periodic across periodic sides, and each velocity component closes likewise. Between the
cavity's walls these are the cosine (pressure) and sine (viscous) transforms. Along a stretched
direction MAC2's lines are dense: each second difference is symmetric once its rows are weighted
by the widths of their control volumes, so `DenseLine(A, ω)` diagonalizes the symmetrized
operator, whose eigenvalues are real by construction. MAC4 runs on dense lines of its
fourth-order operators.

Conventions a discretization must respect:

- The velocity is a `Tuple` of component arrays (`velocity(state)`), updated by broadcasting, so
  any array layout works: faces with ghost cells for MAC2, faces with the wall values for MAC4,
  nodes element by element for the DGSEM.
- Operators return time derivatives (any mass matrix already inverted) and take boundary data at
  the time `t` they receive. Boundary conditions may be imposed strongly in `apply_bc!` (MAC2) or
  weakly inside the operators, with `apply_bc!` a no-op.
- `velocity(state)` returns the state's own arrays (or views), never copies, because the time
  schemes update them in place; `simulate` checks this.
- `workspace` allocates everything up front; the time loop itself allocates nothing.
- A prescribed initial velocity is projected once before the first step.
- RK3CN's first step starts from the pressure that balances the initial state: an Euler step from
  it, projected, whose velocity is then discarded (`initial_pressure!`). From the pressure zero,
  its implicit viscous solve, which comes before the projection, would turn a force that the
  pressure balances, such as the weight of a fluid at rest, into a flow next to no-slip walls.
- A steady run stops when the change of the first velocity component per unit time falls below
  `tol`, and that of every scalar too, and never before the problem's `ramp_time`.
- A new problem subtypes `Problem` and defines `viscosity(pb)`, `velocity_scale(pb)` (used for the
  default step) and, with the cavity's walls, `lid_speed(pb, t)`, plus, if it has them, `domain`
  (`(Lx, Ly)`, when not the unit square), `boundary_conditions` (when not the cavity's walls),
  `forcing` / `has_forcing`, `initial_velocity` / `has_initial_velocity` and `exact_solution` /
  `has_exact_solution`. Outside the package, extend them by their qualified names, as in
  `SwirlCFD.domain(pb::MyProblem) = (2.0, 1.0)`: an unqualified definition creates a new
  function that the solver never calls, and for the optional methods nothing would complain (the
  run would use the unit square, or no forcing).
- A problem whose flow stays parallel to x, v = 0, may say so with `is_parallel(pb) = true`, as
  `TurbulentChannel` does: MAC2's default step then follows the cells' widths along x only, however
  fine they are across. A wrapper of a problem is not parallel unless it says so; with passive
  scalars (`WithScalars`) a parallel flow stays so.
- The problem owns the domain and the discretization the resolution. A discretization that covers
  more than the unit square says so with `supports_domain` (MAC2 and the DGSEM: any rectangle); for
  the others `simulate` refuses any other domain instead of solving on the unit square. A problem in
  3D subtypes `Problem3D`, its domain `(Lx, Ly, Lz)`, and takes the positions as `(x, y, z)`; only a
  discretization with `supports_3d` (MAC2) solves it.
- The problem owns its boundary conditions too: `boundary_conditions(pb)` gives one per side
  (`south`, `east`, `north`, `west`), by default the cavity's walls (`NoSlip`, at rest except the
  north wall sliding at `lid_speed(pb, t)`). A discretization that imposes other conditions says so
  with `supports_boundary_conditions` (MAC2 and the DGSEM: every condition, but MAC2 with
  `psolver = :cg` only walls and inflows, as its conjugate-gradient operator has a Neumann end on
  every side); for the others
  `simulate` refuses them instead of running with the cavity's walls. `boundary_conditions(pb)` is
  called every step, so the type of what it returns must follow from the problem's type, or the
  time loop allocates. A problem that offers a choice between kinds of side makes the choice a
  type parameter, as `TaylorGreenVortex(periodic = true)` does.
- Transported scalars are optional. A discretization that transports them says so with
  `supports_scalars` (MAC2); for the others `simulate` refuses a problem with scalars instead of
  ignoring them. `scalar_fields(state)` returns the state's scalar arrays, named and ordered as in
  `scalars(pb)`, and the scalar methods mirror the velocity's, one array or coefficient per scalar.
- Buoyancy is optional in turn. A discretization that applies it says so with `supports_buoyancy`
  (MAC2); for the others `simulate` refuses a problem whose scalars have one. The time schemes call
  `add_buoyancy!` with the other explicit terms, from the scalars at the (sub)step's start.
- Phase fields are optional too. A discretization that carries them says so with
  `supports_phase_field` (MAC2); for the others `simulate` refuses a problem with one.
  `phase_field_terms!` gives the part of the Cahn–Hilliard term that is not linear, M∇²(λφ³/ε²),
  and ∇⁴φ, returning the first's largest diffusivity; `implicit_phase_field!` solves
  (I − h(a − Mλ/ε²)∇² + hMλ∇⁴)φ = φ for the rest; and `add_capillary_force!` adds μ∇φ to the
  velocity's explicit terms. RK3CN takes the first part less 1.2 times its largest diffusivity
  explicitly, in a predictor–corrector, and the rest implicitly; the other schemes take the first
  part explicitly and the rest by backward Euler.
- Volumes of fluid are optional too. A discretization that tracks them says so with
  `supports_volume_of_fluid` (MAC2); for the others `simulate` refuses a problem with a volume
  fraction. `advect_interface!` advects it by half a step, at each step's start with the velocity
  there (`half = 1`) and at its end with the new velocity (`half = 2`), so the flow's terms over
  every substep take it halfway through the step; the scalars' terms leave it alone, and
  `add_capillary_force!` adds its surface tension σκ∇c. With two densities every projection is
  settled, `settle_pressure!` taking the tolerance `rtol`.
- A variable viscosity is optional too. A discretization that applies it says so with
  `supports_variable_viscosity` (MAC2 and the DGSEM); otherwise `simulate` refuses a problem with a
  `viscosity_model`. `stress_divergence!` gives ∇·[2ν S(u)] and returns the largest ν. The explicit
  schemes take it in place of ν∇²u; RK3CN takes ν₀∇²u implicitly through `implicit_viscous!`, ν₀
  being 1.2 times that largest ν, and the rest explicitly, solving twice per substep (a predictor
  and a corrector). Its pressure update then corrects for the Crank–Nicolson half with the stress's
  own coefficient on a gradient, 2ν where the pressure lives, through `update_pressure_variable!`.
- A variable density is optional as well. A discretization that applies it says so with
  `supports_variable_density` (MAC2 and the DGSEM); otherwise `simulate` refuses a problem with a
  `density_model`. `update_density!` takes the density at time t from the model and the scalars,
  keeping the one before; the time schemes call it at each (sub)step's start and end. The viscous
  term takes the variable viscosity's path and `divide_by_density!` divides it by ρ. The pressure
  term (1/ρ)∇p is split as Dodd & Ferrante (2014) do: `add_pressure_acceleration!` adds (1/ρ)∇p̂,
  p̂ extrapolated in time, `project!` stays the projection with a constant coefficient,
  `update_pressure!` adds ρ0 φ, ρ0 being the least density, and after the run's first projection
  `settle_pressure!` makes it the projection with the coefficient 1/ρ. RK3CN's
  `update_pressure_variable!` adds ρ0 (φ − (θ/2)∇·u*), θ being the viscous term's coefficient on a
  gradient where the pressure lives, ν/ρ (2ν/ρ with a viscosity model).
- A turbulence model is optional too. A discretization that carries one says so with
  `supports_turbulence` (MAC2); for the others `simulate` refuses a problem whose
  `viscosity_model` is a `TurbulenceModel`. The model is a viscosity model, so the momentum takes
  its eddy viscosity through `stress_divergence!`, from the model's fields in the state. After each
  step of the flow `simulate` calls `advance_turbulence!`, which advances the fields from t − dt to
  t with the new velocity and returns their residual, and a steady run waits for it too.

## Adding a discretization

The steps below are what any new discretization goes through. Two complete examples follow them:
[src/mac/mac4.jl](src/mac/mac4.jl) shares MAC2's state layout and solver layer but has its own
operators, and the DGSEM ([src/dgsem/](src/dgsem/)) has a layout of its own, nodes element by
element, and takes only `DenseLine` and `FastDiag` from the solver layer, with a solver of its own
for long lines.

1. Put the new code in its own folder, include its files in
   [src/SwirlCFD.jl](src/SwirlCFD.jl) after the `mac/` block, and export the new
   type.
2. Define a discretization type, a state type and a workspace type:

   ```julia
   struct MyScheme <: Discretization         # mesh, resolution, operators, solver settings
       n::Int
   end
   struct MyState{A}                         # anything; the time schemes use only velocity/pressure
       U::A; V::A; P::A
   end
   SwirlCFD.velocity(s::MyState) = (s.U, s.V)
   SwirlCFD.pressure(s::MyState) = s.P
   ```

3. Implement the interface. A missing method fails with an error naming it. Only `d` needs a
   type (as in `SwirlCFD.convection!(C, d::MyScheme, ws, st, pb, t)`); the other
   arguments may be left untyped. The problem data comes from `domain(pb)`,
   `boundary_conditions(pb)`, `lid_speed(pb, t)`, `viscosity(pb)`, `velocity_scale(pb)`,
   `forcing(pb, x, y, t)`, `initial_velocity(pb, x, y)` and `exact_solution(pb, x, y, t)`. Code
   included from `src/SwirlCFD.jl` sees all these names directly; code outside the
   package (a prototype script, say) writes them as `SwirlCFD.name`, which is also how
   the snippet above extends `velocity` and `pressure`.

   | Method | Must | MAC2 | DGSEM ([src/dgsem/](src/dgsem/)) |
   |---|---|---|---|
   | `workspace(d, pb, ts)` | allocate buffers and solvers once | pressure solver, Helmholtz solver for RK3CN, increment φ | φ and ∇·u* at the pressure nodes; the solvers of the projection and the viscous step, by fast diagonalization |
   | `initial_state(d, pb)` | velocity from `initial_velocity(pb, x, y)`, pressure 0 | values on faces | values at the LGL nodes |
   | `apply_bc!(d, st, pb, t)` | impose the boundary data at `t`, each side from `boundary_conditions(pb)` | the known faces on the sides, the ghost cells, and the copies across periodic sides | nothing: the sides enter weakly, through the fluxes and Nitsche's terms |
   | `convection!(C, d, ws, st, pb, t)` | C = ∇·(u⊗u) | flux form, central / blend / TVD face values | skew-symmetric form, central and local Lax–Friedrichs face fluxes; on a side the exterior state mirrored about a wall's velocity, an inflow's data, or an outflow's interior |
   | `laplacian!(L, d, ws, st, pb, t)` | L = ∇²u | five-point stencil | SIPG with the penalty (p + 1)²/h, the velocities of walls and inflows by Nitsche's terms |
   | `add_forcing!(F, d, ws, pb, t)` | F += body force at `t` | at face centres | at the nodes |
   | `add_pressure_gradient!(d, st, c)` | u += c∇p | differences across faces | the pressure (degree p − 1) differentiated at the velocity nodes, central flux between elements |
   | `project!(d, ws, st, dt, pb, t)` | make u divergence-free, keep φ and ∇·u* | Poisson solve by fast transforms matched to the sides (or CG, with walls and inflows) | direct solve, by fast diagonalization, of the divergence of the gradient, which leaves the velocity divergence-free to rounding |
   | `update_pressure!(d, ws, st, nu_cn)` | p += φ − (nu_cn/2)∇·u*, or ρ0 times that with a variable density | pointwise | pointwise at the pressure nodes |
   | `implicit_viscous!(d, ws, st, c, pb, t)` | u ← (I − cL)⁻¹u, boundary data at `t`; RK3CN uses three values of c per step | direct solve by fast transforms matched to the sides | direct solve of the SIPG Helmholtz problem by fast diagonalization, for any c |
   | `stable_dt(d, pb, ts)` | default step for the time scheme | CFL and viscous limits, measured safety factors | from the spectral radii of the 1D convection and SIPG operators, with measured safety factors |
   | `centerlines(d, st)` | u along x = Lx/2 and v along y = Ly/2, at increasing points strictly inside the domain | face values | traces averaged on element faces or interpolated, wall nodes left out |
   | `max_divergence(d, ws, st)` | largest discrete divergence | per cell | at the pressure nodes, the normal velocity's jumps across faces included |
   | `velocity_error`, `pressure_error` | max error against `exact_solution` | faces and cell centres | at the velocity and pressure nodes, the pressure's mean by Gauss quadrature |
   | `supports_domain(d, Lx, Ly)` | optional: true for the domains `[0, Lx] × [0, Ly]` it handles; without it, the unit square only | any rectangle: the grid is built from `domain(pb)` | any rectangle: the mesh is built from `domain(pb)`, its 1D operators scaled to the lengths |
   | `supports_3d(d)` | optional: true if it solves problems in 3D (`is3d(pb)`, a domain `(Lx, Ly, Lz)` and six sides); without it, they are refused | `MAC2(Nx, Ny, Nz)`: every interface method on the box, the velocity a tuple `(U, V, W)` | refused |
   | `supports_boundary_conditions(d, pb)` | optional: true if it imposes `boundary_conditions(pb)`; without it, the cavity's walls only | every condition; with `psolver = :cg`, walls and inflows | every condition |
   | `supports_scalars(d, pb)` and the scalar methods | optional, for transported scalars: `scalar_fields(st)`, `apply_scalar_bc!`, `scalar_convection!` (∇·(uc)), `scalar_laplacian!`, `add_scalar_sources!`, `implicit_scalar_diffusion!` and `scalar_error`, each mirroring the velocity's; without them, problems with scalars are refused | cell centres with a ghost layer, fluxes through the velocity's faces, implicit diffusion by fast transforms | the velocity nodes, each scalar with lines ending as its conditions say; carried with an upwind flux by the velocity made continuous across the faces and divergence-free at the nodes; SIPG diffusion, implicit by fast diagonalization |
   | `supports_buoyancy(d, pb)` and `add_buoyancy!(F, d, ws, st, pb, t)` | optional, for scalars that push the flow: F += −β(c − c₀)g of every such scalar; without them, problems whose scalars have a buoyancy are refused | at the faces, the mean of the two cells either side | at the nodes, where the scalars are |
   | `supports_phase_field(d, pb)`, `phase_field_terms!(N, B, d, ws, st, pb, t)`, `implicit_phase_field!(d, ws, st, h, a, pb, t)` and `add_capillary_force!(F, d, ws, st, pb, t)` | optional, for phase fields: N = M∇²(λφ³/ε²), returning its largest diffusivity, and B = ∇⁴φ; φ ← (I − h(a − Mλ/ε²)∇² + hMλ∇⁴)⁻¹φ; F += μ∇φ; without them, problems with a phase field are refused | the five-point Laplacian twice, the implicit part one solve by fast transforms; the force on the faces, μ the mean of the two cells either side | refused |
   | `supports_volume_of_fluid(d, pb)` and `advect_interface!(d, ws, st, pb, dt, half)` | optional, for a volume fraction: c advected over dt/2 with the state's velocity, at the step's start (`half = 1`) and end (`half = 2`); its surface tension through `add_capillary_force!`; without them, problems with a volume fraction are refused | PLIC segments with the mixed Youngs-centred normal, Weymouth & Yue's split sweeps, x then y and y then x; height-function curvature and balanced-force tension at the faces; a level set in flux form by SSP Runge–Kutta, reinitialized, its curvature from the inverted profile | refused |
   | `supports_bodies(d, pb)` | optional: true if it immerses `bodies(pb)`; without it, problems with bodies are refused | forcing points next to the surfaces, tied to them by interpolation along the normals, their forces found with the pressure in the projection (`project!`, `add_pressure_gradient!` and `update_pressure!` carry them) | refused |
   | `multipliers(st)` | optional: the state's arrays that a step finds as it finds the pressure, as multipliers of its constraints, which `simulate` extrapolates to the step's end; without it, the pressure alone | the pressure and the immersed bodies' forces | the pressure |
   | `supports_variable_viscosity(d, pb)`, `stress_divergence!(S, d, ws, st, pb, t)` and `update_pressure_variable!(d, ws, st, pb)` | optional, for a `viscosity_model(pb)`: S = ∇·[2ν S(u)] with ν from the model, returning the largest ν; RK3CN's p += ρ0(φ − (θ/2)∇·u*), θ = 2ν/ρ where p lives (ρ = ρ0 = 1 without a density); without them, problems with a model are refused | normal stresses at the cell centres, shear stresses at the nodes, each with the model's viscosity there; θ at the cell centres | the velocity's gradients with central fluxes, the stresses at the nodes with the model's viscosity there, their divergence with central fluxes and a penalty (its interior-penalty Laplacian where ν is constant, plus ν∇(∇·u)); θ at the pressure nodes, ν projected there |
   | `supports_turbulence(d, pb)`, `advance_turbulence!(d, ws, st, pb, t, dt)` and `turbulence_error(d, st, pb, t)` | optional, for a `TurbulenceModel`, which is also a viscosity model and so needs the variable viscosity's methods: the model's fields advanced from t − dt to t after the flow's step, returning their residual U max\|Δf\|/(dt max\|f\|), with a floor under max\|f\| for turbulence that decays away; their max errors against exact fields; without them, problems with a turbulence model are refused | k and ε at the cell centres with a ghost layer, explicit in substeps but for their point-implicit destruction, wall functions on no-slip walls; the low-Reynolds-number models' diffusion across y implicit | refused |
   | `supports_variable_density(d, pb)`, `update_density!(d, ws, st, pb, t)`, `divide_by_density!(F, d, ws, st)`, `add_pressure_acceleration!(d, ws, st, c)`, `settle_pressure!(d, ws, st, dt, pb, t; rtol)` and `update_pressure_variable!(d, ws, st, pb)` | optional, for a `density_model(pb)`: the density at t, keeping the one before, returning the least; F ./= ρ; u += c(1/ρ)∇p with the pressure term's density; the run's first projection, and with a volume fraction every one, repeated until it is the one with the coefficient 1/ρ, to the relative tolerance `rtol`; RK3CN's p += ρ0(φ − (θ/2)∇·u*), θ = ν/ρ where p lives (2ν/ρ with a viscosity model); without them, problems with a model are refused | ρ at the cell centres, a face taking the mean of the two cells either side, and the pressure term the mean of the (sub)step's start and end | ρ at the velocity nodes, where the scalars are, the pressure term the mean of the (sub)step's start and end; the first projection settled by repetitions |

4. Verify it with the same calls used for MAC2, and add them to `test/` the way
   [test/test_interface.jl](test/test_interface.jl) does ([test/test_dgsem.jl](test/test_dgsem.jl)
   does it for the DGSEM):

   ```julia
   mms_convergence(K -> DGSEM(K, 3), (4, 8, 16))             # observed orders against the exact solution
   mms_temporal_order(DGSEM(8, 3), RK3())                    # the orders in time, velocity and pressure
   simulate(LidDrivenCavity(Re = 1000.0), DGSEM(16, 4), RK3CN(); tol = 1e-6)
   ```

   The last run can be scored against Botella & Peyret with the data and helpers in
   [lid_driven_cavity](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/lid_driven_cavity); `dg_centreline_errors` evaluates a
   DGSEM solution's polynomials at the reference points.

Points specific to the DGSEM:

- **The pressure is one degree below the velocity.** With both of degree p the pair is not
  inf-sup stable: solved directly, the Stokes problem with central fluxes did not converge at
  p = 1, and at p = 3 the velocity's order fell from 3.8 to 2.9 under refinement while the
  pressure converged at about first order. With the pressure of degree p − 1, at the Gauss nodes,
  the velocity converges at p + 1.
- **The projection is exact.** The divergence, with central fluxes and the sides' normal velocity,
  is minus the adjoint of the gradient in the quadrature weights, an outflow's p = 0 entering the
  gradient as a wall's or an inflow's velocity enters the divergence. The pressure
  equation's operator, the divergence of the gradient, is then symmetric, and a sum of 1D
  operators along x and y as MAC2's is, so fast diagonalization solves it directly. The projected
  velocity is divergence-free to rounding, the normal velocity's jumps across element faces
  included, as on the staggered grids, and the time schemes run unchanged. A projection that
  solves an interior-penalty Poisson problem instead needs the divergence and continuity
  penalties of Fehn, Wall & Kronbichler (2017, 2018) to stay stable at small steps.
- **Convection is skew-symmetric**, ½[∇·(u ⊗ u) + (u·∇)u] with central face values, so it neither
  creates nor destroys kinetic energy whatever the velocity's divergence between the pressure's
  nodes, and a local Lax–Friedrichs term on the faces only dissipates. A split form that conserves
  energy only where ∇·u = 0 at the velocity nodes, which the projection does not give, let coarse
  manufactured flows oscillate for good where this one settles.
- **The sides enter weakly**, with their data at the time each operator is taken. The symmetric
  interior penalty Laplacian (penalty (p + 1)²/h, definite up to p = 10 at least) imposes the
  velocity of a wall or an inflow by Nitsche's terms, and leaves free the velocity a side does
  not set (the tangential one on a free-slip wall, both on an outflow). The convective flux sees
  an exterior state: the interior mirrored about a wall's velocity, the interior itself on an
  outflow, and an inflow's data, the upwind state of the flow coming in. Mirrored there too, as
  Fehn, Wall & Kronbichler (2017) mirror every side with a given velocity, the inflow's
  Lax–Friedrichs penalty would double: with a uniform flow entering through one side, the
  spectral radius of the convection's Jacobian was then 2.9 to 4.1 times the periodic one along
  the flow for p = 2 to 6, beyond the default step's, against 0.7 to 1.06 times with the data,
  and Kovasznay's flow diverged at the default step (p = 4). Periodic sides join the last
  element to the first through an ordinary face. On a coarse mesh the velocity on a wall can
  differ from the wall's: at Re = 1000 on 8 × 8 elements of degree 4, the lid moves at 1.089 at
  x = 0.5.
- **The default steps** come from the spectral radii of the 1D convection and SIPG operators,
  which grow like (p + 1)²/h and (p + 1)⁴/h², times safety factors measured on the cavity
  ([dgsem_stability.jl](https://github.com/Yuvraj2710/SwirlCFD-Verification/blob/main/convergence/dgsem_stability.jl)).
- **Each direction has its own lines.** On a rectangle the mesh's lines along x and along y have
  their own lengths and element counts, so the elements are Lx/Kx by Ly/Ky, each line's penalty
  takes its own h, and the default step adds the two directions' spectral radii. A line's ends
  follow the conditions: a velocity component given on a side (a wall's normal velocity, a
  wall's or an inflow's tangential one) ends as Dirichlet, one left free as Neumann, and a
  periodic pair of sides as periodic. So u and v each have a line along x and one along y, which
  differ where u and v end differently, and the pressure's operators take the lines of the
  velocity normal to each side. Lines that would be equal are one: on the cavity, one line along x
  and one along y serve all four, and a single line on the unit square with K × K elements.
- **Scalars ride on a reconstructed velocity.** The state's velocity is divergence-free against the
  pressures of degree p − 1, not at its own nodes, where its divergence is not small on coarse
  meshes (0.5 on the manufactured flow on 2 × 2 elements of degree 3). Carried by it, a uniform
  scalar would drift, or the scalar would not be conserved, or it would grow: that flow's steady
  velocity gave the scalar's operator an eigenvalue at +2.9. The scalars are carried instead by a
  reconstruction, after Bastian & Rivière (2003): each velocity component made continuous across
  the faces it crosses, at the normal velocity the projection's divergence takes there, and
  projected along them to degree p − 1, which leaves its divergence zero at every node.
  Convection, ½[∇·(uc) + u·∇c] − ½c∇·u with an upwind flux, then keeps a uniform scalar uniform
  and conserves the scalar but for what crosses the sides.
- **The lid corners are singular.** The manufactured solution measures the orders. On the cavity
  at Re = 1000 the centreline errors fall algebraically once the boundary layers are resolved
  ([lid_driven_cavity](https://github.com/Yuvraj2710/SwirlCFD-Verification/tree/main/validation/lid_driven_cavity)).

Useful references: Kopriva, *Implementing Spectral Methods for Partial Differential Equations*
(2009); Hesthaven & Warburton, *Nodal Discontinuous Galerkin Methods* (2008).

## Layout

| Path | Role |
|------|------|
| [src/SwirlCFD.jl](src/SwirlCFD.jl) | module: includes and exports |
| [src/interface.jl](src/interface.jl) | `Problem` / `Discretization` / `TimeScheme` and the interface contract |
| [src/problems.jl](src/problems.jl) | `LidDrivenCavity`, `BackwardFacingStep`, `DipoleWallCollision`, the flows with exact solutions, `ManufacturedSolution`, the problem contract (domain, data) |
| [src/problems3.jl](src/problems3.jl) | problems in 3D: `Problem3D`, `LidDrivenCavity3D`, `BeltramiFlow`, `ManufacturedSolution3D`, `TurbulentChannel3D`, `Extruded` |
| [src/les.jl](src/les.jl) | large-eddy simulation: `LESModel`, `Smagorinsky`, `WALE`, `Vreman`, `DynamicSmagorinsky` |
| [src/boundary_conditions.jl](src/boundary_conditions.jl) | the boundary conditions, one per side, and the cavity's walls as every problem's default |
| [src/solids.jl](src/solids.jl) | solid blocks: `SolidBlock`, `WithSolids`, `solids` |
| [src/bodies.jl](src/bodies.jl) | immersed bodies: `ImmersedBody`, `Cylinder` (its signed distance, nearest surface point and velocity), `WithBodies`, `bodies`, `CylinderInChannel` |
| [src/scalars.jl](src/scalars.jl) | transported scalars: `Scalar` (with its turbulent Prandtl number), their conditions (`Dirichlet`, `Neumann`), `Buoyancy`, `WithScalars`, `manufactured_scalar`, `manufactured_buoyancy` |
| [src/buoyant_flows.jl](src/buoyant_flows.jl) | natural convection in free-fall units: `DifferentiallyHeatedCavity`, `RayleighBenard` |
| [src/viscosity.jl](src/viscosity.jl) | variable viscosity: the models (`PrescribedViscosity`, `PowerLaw`, `Bingham`, `Carreau`), `WithViscosity`, `manufactured_viscosity` |
| [src/density.jl](src/density.jl) | variable density: the models (`PrescribedDensity`, `ScalarDensity`), `WithDensity`, `manufactured_density` |
| [src/phase_field.jl](src/phase_field.jl) | phase fields: `PhaseField`, `StaticDrop`, `CapillaryWave`, `manufactured_phase_field` |
| [src/two_fluids.jl](src/two_fluids.jl) | two fluids of their own densities and viscosities: their models from a phase field's or a volume fraction's `TwoFluids`, `RisingBubble`, `RayleighTaylor`, the manufactured phase field's force with them |
| [src/volume_of_fluid.jl](src/volume_of_fluid.jl) | volumes of fluid: `VolumeOfFluid`, the initial shape, what a volume fraction refuses, `DamBreak` |
| [src/level_set.jl](src/level_set.jl) | conservative level sets: `ConservativeLevelSet` |
| [src/turbulence.jl](src/turbulence.jl) | turbulence models: `TurbulenceModel`, `KEpsilon` and its wall functions, the low-Reynolds-number `LaunderSharmaKEpsilon` and `ChienKEpsilon`, `TurbulentChannel`, `TurbulentBackwardStep`, `manufactured_turbulence` |
| [src/timestepping.jl](src/timestepping.jl) | `Euler` / `AB2` / `RK3` / `RK3CN`, written against the interface |
| [src/driver.jl](src/driver.jl) | `simulate` (with its `callback`), `solve_cavity` |
| [src/steady.jl](src/steady.jl) | `steady_state`, a Newton–Krylov solver, and `leading_modes`, the least stable modes about a steady flow |
| [src/verification.jl](src/verification.jl) | `mms_convergence`, `mms_temporal_order` |
| [src/threads.jl](src/threads.jl) | multithreading: loops spread over Julia's threads, `threading` |
| [src/mac/mac2.jl](src/mac/mac2.jl) | `MAC2`: the interface on the staggered grid, and the methods it shares with `MAC4` |
| [src/mac/grid.jl](src/mac/grid.jl) | MAC grid on a rectangle (`Grid`), its cells uniform or stretched along each direction (the spacings, and the axes that hold the faces, cell centres, widths and gaps), how each side ends it (closed, open or wrapped around), `Params`, `Fields` (the state and its grid) |
| [src/mac/solids.jl](src/mac/solids.jl) | solid blocks on the MAC grid: their cells and faces, the ghosts that make their sides walls, the capacitance-matrix correction of the pressure solve, the k-ε fields' ghosts inside them, and what MAC2 takes along with them |
| [src/mac/bodies.jl](src/mac/bodies.jl) | immersed bodies on the MAC grid: the forcing points and their ties to the surfaces, the capacitance matrix of their forces and its pseudo-inverse, the projection that holds them, the forces in the momentum, `body_force` |
| [src/mac/boundary.jl](src/mac/boundary.jl) | each side's condition on the grid: which faces are unknowns, where stencils find values beyond the arrays, and `apply_bc!` (known faces, ghost cells, periodic copies) |
| [src/mac/convection.jl](src/mac/convection.jl) | convective fluxes (central / blend / TVD limiters) |
| [src/mac/diffusion.jl](src/mac/diffusion.jl) | viscous Laplacian, on uniform and on stretched cells |
| [src/mac/stress.jl](src/mac/stress.jl) | the viscous stress with a variable viscosity: strain rates and viscosities at the cells and nodes, ∇·[2ν S(u)] at the faces |
| [src/mac/density.jl](src/mac/density.jl) | a variable density on the MAC grid: at the cells and faces, the viscous term over it, and the pressure term's gradient over it |
| [src/mac/phase_field.jl](src/mac/phase_field.jl) | MAC2's phase fields: the chemical potential, the Cahn–Hilliard terms, the implicit biharmonic solve, the capillary force |
| [src/mac/two_fluids.jl](src/mac/two_fluids.jl) | MAC2's two fluids: the viscosity from φ or c, the largest μ/ρ of the faces, the mass flux's term J·∇u |
| [src/mac/plic.jl](src/mac/plic.jl) | the PLIC interface in one cell: its area and intercept in closed form, the area in a box, the segment's ends, the mixed Youngs-centred normal |
| [src/mac/volume_of_fluid.jl](src/mac/volume_of_fluid.jl) | MAC2's volumes of fluid: the ghosts, Weymouth & Yue's sweeps, the height-function curvature, the balanced-force surface tension, the smoothed density, the initial fractions, `interface_segments`, `interface_curvature`, `advect_fraction` |
| [src/mac/level_set.jl](src/mac/level_set.jl) | MAC2's conservative level sets: the profile, the flux-form advection, the reinitialization, the curvature from the inverted profile, the 0.5-contour |
| [src/mac/pressure.jl](src/mac/pressure.jl) | divergence, Poisson operator, CG, projection |
| [src/mac/solvers.jl](src/mac/solvers.jl) | the solver layer: 1D line solvers (`FFTLine` for each pair of boundary conditions, `DenseLine`, symmetrized by weights on a stretched axis), the line of an axis of the grid (`solver_line`), and fast diagonalization (`FastDiag`) |
| [src/mac/poisson_fft.jl](src/mac/poisson_fft.jl) | direct pressure solve on the solver layer, its lines closed as the sides say (the default) |
| [src/mac/helmholtz.jl](src/mac/helmholtz.jl) | direct solve of the implicit viscous step on the solver layer, its lines closed as the sides say |
| [src/mac/scalar_transport.jl](src/mac/scalar_transport.jl) | MAC2's transported scalars: ghost cells from each side's condition, convective fluxes, Laplacian, the turbulent diffusion ∇·[(κ + ν_t/σ_t)∇c], sources, implicit diffusion on the solver layer, buoyancy at the faces, `wall_gradient` |
| [src/mac/turbulence.jl](src/mac/turbulence.jl) | MAC2's k-ε models: k and ε at the cell centres, the eddy and wall viscosities, their substeps, the wall cells' production and ε, `wall_shear_stress`; the low-Reynolds-number models' ghosts at a wall, y⁺, near-wall terms and implicit diffusion across y; the buoyancy's production of k, for the k-ω models too |
| [src/mac/stepsize.jl](src/mac/stepsize.jl) | default time steps on the MAC grid, from its narrowest cells |
| [src/mac/grid3.jl](src/mac/grid3.jl) | MAC grid on a box (`Grid3`), its fields (`Fields3`) and where their faces lie |
| [src/mac/boundary3.jl](src/mac/boundary3.jl) | each side's condition on the box: `apply_bc!` (known faces, ghost cells, periodic copies) |
| [src/mac/operators3.jl](src/mac/operators3.jl) | convection, the Laplacian (uniform and stretched cells), divergence and pressure gradient on the box |
| [src/mac/solvers3.jl](src/mac/solvers3.jl) | the direct pressure and implicit viscous solves on the box, by fast diagonalization of its three lines, and the projection |
| [src/mac/stress3.jl](src/mac/stress3.jl) | the eddy viscosity at the cells from the velocity gradient, the dynamic model's test filter and coefficients, and the stress ∇·[2(ν + ν_t)S] with its shear stresses at the edges |
| [src/mac/mac2_3d.jl](src/mac/mac2_3d.jl) | `MAC2` in 3D: the interface on the box, its default steps, centrelines and errors |
| [src/mac/mac4.jl](src/mac/mac4.jl) | `MAC4`: fourth-order operators, wall closures, fast-diagonalization pressure and viscous solves |
| [src/mac/stencils.jl](src/mac/stencils.jl) | Fornberg finite-difference weights, 1D operators with wall closures |
| [src/mac/device.jl](src/mac/device.jl) | `OnDevice`: MAC2 on a GPU, its solves, the sides' data and the interface; `on_host` |
| [src/mac/device_transforms.jl](src/mac/device_transforms.jl) | the solver layer's cosine and sine transforms through complex FFTs, for GPUs |
| [ext/](ext/) | the package extension that launches the loops as kernels, loaded with KernelAbstractions.jl |
| [src/dgsem/basis.jl](src/dgsem/basis.jl) | DGSEM: LGL and Gauss nodes and weights, differentiation and interpolation |
| [src/dgsem/line.jl](src/dgsem/line.jl) | DGSEM: the 1D operators along a line of elements, of equal sizes or not, with Dirichlet, Neumann or periodic ends (interpolation of the pressure, gradient, divergence, interior-penalty Laplacian, the derivative with central fluxes) and their spectral radii |
| [src/dgsem/long_lines.jl](src/dgsem/long_lines.jl) | DGSEM: lines of many elements, the 1D operators applied by their bands and the Poisson and Helmholtz solves eliminating along the line |
| [src/dgsem/dgsem.jl](src/dgsem/dgsem.jl) | DGSEM: type (its elements' spacings), mesh (its lines ending as the boundary conditions say), state, workspace with the sides' data, problem data, default steps, centrelines and `point_value` |
| [src/dgsem/operators.jl](src/dgsem/operators.jl) | DGSEM: the sides' data, convection, viscous terms and solves, pressure gradient and projection |
| [src/dgsem/scalars.jl](src/dgsem/scalars.jl) | DGSEM: transported scalars (their sides' data, the velocity that carries them, upwind convection, SIPG diffusion and its implicit solve, sources), buoyancy at the nodes, `wall_gradient` |
| [src/dgsem/properties.jl](src/dgsem/properties.jl) | DGSEM: a variable viscosity (the stress from the velocity's gradients with central fluxes and a penalty) and a variable density (at the nodes, the pressure term's split, the settled first projection) |
| [docs/](docs/) | the documentation site: [docs/make.jl](docs/make.jl) builds it with Documenter.jl from the docstrings, listed in `docs/src/api/`, and from this README, the roadmap and the changelog |
| [benchmark/](benchmark/) | the BenchmarkTools suite and the script that runs it and compares two runs |
| [test/](test/) | the test suite |
| [ROADMAP.md](ROADMAP.md) | the plan, step by step |
| [CHANGELOG.md](CHANGELOG.md) | the releases and their changes, how versions are numbered and released |
| [LICENSE](LICENSE) | the MIT licence |
| [.github/workflows/](.github/workflows/) | CI (tests, coverage, SwirlCFD-Verification's quick checks and a run of each benchmark), the documentation site and the release workflow |
| [codecov.yml](codecov.yml) | coverage checks on pull requests |

## Tests

```bash
julia --project -e 'using Pkg; Pkg.test()'
```

`Pkg.test` builds the test environment each time. To rerun faster, set the environment up once
(as CI does) and run the suite directly:

```bash
julia --project=test -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'   # once
julia --project=test test/runtests.jl
```

The summary gives each file's time and those of its test sets. `TEST_PART=k/n` runs the k-th of n
parts of the suite that take about as long, as CI's parallel jobs do; `TEST_SET=covering` takes the
files that CI measures the coverage with, `TEST_SET=rest` the others, and
`TEST_SET=threads` the file that reaches the lines run on several threads. The parts are balanced by
the times in [test/runtests.jl](test/runtests.jl), where a new test file is listed with its own.

```bash
TEST_PART=1/4 julia --project=test test/runtests.jl    # the first of four parts
```

CI runs the suite on two threads on Linux, but on one where it measures coverage (`TEST_SET=threads`
apart) and on macOS, and [test/test_threads.jl](test/test_threads.jl) checks that runs on the
threads give the bits of runs on one.

[Aqua.jl](https://github.com/JuliaTesting/Aqua.jl) checks the package as a whole (method
ambiguities, exports that do not exist, dependencies unused or without version bounds), and every
exported name must have a docstring, which the documentation site lists. To build the site into
`docs/build/`:

```bash
julia --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'   # once
julia --project=docs docs/make.jl
```

Unit tests cover the solver layer (each fast line solver against the operator assembled from its
closures, and every pair of lines, fast or dense, inverting the 2D Poisson and Helmholtz operators
to rounding), the pressure solves (CG and DCT), the Helmholtz solve, convection schemes and
limiters, time-stepping coefficients, temporal order and a fluid at rest under gravity staying at
rest with every scheme, full cavity solves, the interface (`simulate` against `solve_cavity`,
method ambiguities, manufactured-solution orders in space and time), rectangles (MAC2's solvers inverting its operators with Δx ≠ Δy, every operator and whole
runs commuting with the exchange of x and y, second order on 2:1 rectangles in both orientations,
diagnostics reading every face and cell, default steps following the cells, other discretizations
refusing other domains), boundary conditions (each discretization refusing those it does not
impose; MAC2 setting walls, periodic sides, inflow and outflow face by face, its direct solves and
projection under ten combinations of sides, its operators commuting with translations on periodic
grids and with the exchange of x and y under every combination, steps that allocate nothing, the
exact solutions solving Navier–Stokes and meeting their sides' conditions, and second order on
manufactured flows through each kind of side), transported scalars (their declaration and its
checks, MAC2's ghost cells, fluxes and implicit diffusion solve operator by operator, the TVD
schemes keeping a front within its bounds, the flow unchanged by its scalars, steps that allocate
nothing, conservation, steady runs waiting for the scalars, the default step, and second order
through every kind of side), buoyancy (its declaration and checks, the force at
every kind of face exact for a linear scalar, `wall_gradient` against a linear field, the conduction
state staying at rest under AB2, RK3 and RK3-CN, steps that allocate nothing, second order on
coupled manufactured solutions through every kind of side, and the time schemes' orders in the
velocity and the scalar), variable
viscosity (the models and their bounds, problems carrying a model through `WithScalars` and the
manufactured wrappers, other discretizations refusing it, MAC2's stress equal to ν∇²u where ν is
constant and exact for a simple shear whatever the fluid, steps that allocate nothing, a constant
model reaching the Newtonian steady state, second order with a prescribed and a Carreau viscosity
through each kind of side, and the time schemes' orders), variable density (the models, problems
carrying one through the other wrappers, other discretizations refusing it, the manufactured force
balancing the equations with the density, the first projection settling to the one with the
coefficient 1/ρ under ten combinations of sides, a uniform density repeating the constant
density's flow at ν/ρ, a stratified fluid staying at rest, a simple shear exact for any density,
steps that allocate nothing, second order through each kind of side with the density prescribed,
travelling or carried by the flow, and the time schemes' orders), turbulence (the k-ε model's
constants, wall functions and conditions, the corners' ghosts, problems carrying it, other
discretizations refusing it, MAC2's viscosity at the cells, nodes and walls and the wall's shear
stress, the cells next to the walls taking the log law's ε, the decay of homogeneous turbulence at
first order in time, second order on a manufactured solution, and steps that allocate nothing; the
low-Reynolds-number models' constants, damping functions and conditions, their ghosts at a wall,
implicit diffusion across y and Chien's y⁺, their laminarizing in a cavity at Re = 100, and second
order on manufactured solutions on uniform and clustered grids; with a buoyant scalar, its
turbulent diffusion against the Laplacian and a cell computed by hand, the buoyancy's production
of k and C3 along, across and at 45° to gravity, steps that allocate nothing, and second order on
manufactured solutions with every model),
stretched grids (the spacings
and what they refuse, the dense lines of a stretched axis agreeing with the fast ones on uniform
cells and diagonalizing its second differences, MAC2's solvers inverting its operators under
every combination of sides, a map of equal widths repeating the uniform runs, central convection
conserving kinetic energy, a simple shear and a stratified fluid at rest left undisturbed, steps
that allocate nothing, second order through each kind of side, and clustered cells resolving a
thin layer; the DGSEM's elements spaced alike, its 1D operators on unequal elements, order p + 1
and clustered elements resolving a thin layer), the DGSEM's long lines (the operators' bands
against the full matrices, the solves that eliminate along a line against fast diagonalization and
by their residuals, and steps on long meshes that allocate nothing), a callback seeing every step,
MAC4 (stencil weights, exactness of its operators up to the walls, its direct solves and
divergence-free projection, fourth-order convergence, temporal orders with time-dependent forcing
and with a ramped lid), the DGSEM (its bases, its 1D operators' adjointness and exactness
with every kind of end, convection conserving kinetic energy and, with an inflow, staying within
the default step, the viscous solve and the projection inverting their operators under ten
combinations of sides, its operators commuting with translations and with the exchange of x and
y, steps that allocate nothing, runs equal to their transposes, point evaluation, and its orders
in space and time, on the unit square, on rectangles and through each kind of side), solid
blocks (the blocks and the problems that carry them, their cells, faces and ghosts on uniform and
clustered grids, what MAC2 refuses along with them, a channel beside a block repeating the channel
without it to rounding after a projection and after steps, laminar and with the k-ε model, and
steps that allocate nothing), and immersed bodies (the bodies and the problems that carry them, what
MAC2 refuses along with them, the forcing points, the projection divergence-free and unchanged by
a second one, second order around a cylinder at rest and turning, the steady state the same with
every time scheme, and steps that allocate nothing).

CI runs it on Linux in parallel jobs: the whole suite on Julia LTS in four parts, and
on Julia stable the tests that cover `src/` in six, which upload their coverage to Codecov, and the
rest in one. Codecov's project and patch checks ([codecov.yml](codecov.yml)) report on pull requests
once all six have. On macOS, whose runners are
scarce, it runs on both versions on pushes to master, weekly and on demand, not on pull requests. CI
also runs the quick checks of [SwirlCFD-Verification](https://github.com/Yuvraj2710/SwirlCFD-Verification),
coarse versions of its flows with reference data, on the commit it tests. A change that breaks one of
them on purpose needs its check changed there first.
