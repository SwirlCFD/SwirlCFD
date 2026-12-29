# User guide

## Installing and a first run

The releases are listed in [CHANGELOG.md](../../CHANGELOG.md); install one by its tag, for example
`Pkg.add(url = "https://github.com/SwirlCFD/SwirlCFD-Core", rev = "v0.10.0-alpha")`. Up to v0.9.0
the package was called IncompressibleCFD, so those releases load with `using IncompressibleCFD`. In
a clone of the repository:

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

## Domains and grids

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
where the widths jump, the TVD limiters clip ([SwirlCFD-Verification](https://github.com/SwirlCFD/SwirlCFD-Verification)). `cell_centres(grid)`
and `cell_faces(grid)` give the positions along each direction, and the centreline profiles that
`simulate` returns interpolate linearly where the middle of the domain is not a face. The default
step follows the narrowest cells, and the solves along a stretched direction are dense, so
clustering costs time as well as buying accuracy: in the cavity above, it makes the centreline
errors against Botella & Peyret 2.8 and 3.7 times smaller (u and v), in 3.4 times as many steps
([SwirlCFD-Verification](https://github.com/SwirlCFD/SwirlCFD-Verification)). With `psolver = :cg` the cells must be uniform, and MAC4's cells
are uniform only. The DGSEM takes the same spacings for its elements, `DGSEM(Kx, Ky, p; x, y)`,
the faces between elements lying where MAC2's cell faces would; its default step follows the
smallest elements too.

## Boundary conditions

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

## Solid blocks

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

## Immersed bodies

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

## Transported scalars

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

## Buoyancy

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

## Variable viscosity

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

## Variable density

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
[roadmap's notes](../../ROADMAP.md#notes-for-implementers)). Euler stays first order in time and the
other schemes are second order, RK3 included. A run without a density repeats the earlier
arithmetic bit for bit. The run's first projection settles by conjugate gradients preconditioned by
the fast solve, which a repetition of the projection then checks, or with the conjugate-gradient
pressure solver by repetitions alone. The DGSEM takes the density at its nodes, with the same
split, and settles its first projection alike. MAC4 refuses a variable density.

## Turbulence models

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
in advance, so Euler, AB2 and RK3 need `dt`. Of the other discretizations the DGSEM takes
every model but for these wall functions (below) and MAC4 none, and none takes one in a fluid of
variable density.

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

The DGSEM takes all of these models too, their fields being polynomials of the velocity's degree,
and `KEpsilon` with `wall_functions = false`:

```julia
pb = TurbulentChannel(Re_τ = 395, L = 1, model = SpalartAllmaras())
s = simulate(pb, DGSEM(2, 12, 5; y = ClusteredSpacing(2.0)), RK3CN(); tol = 1e-4)
```

Where the mesh does not resolve ν̃ it may fall slightly below zero. ν_t is zero there, and ν̃ follows
the continuation of the model by Allmaras, Johnson & Spalart (2012), which brings it back up. Give the
mesh at least two elements along a periodic channel: on a single one, eight elements across at p = 4,
a wave along x grew out of rounding errors that decays on finer meshes and on MAC2.

With the k-ω models the DGSEM transports ln ω, so that ω stays positive (Bassi, Ghidoni, Perbellini,
Rebay et al. 2014), and the state holds ω. The wall treatment holds ω at its sublayer value at the
nodes next to a no-slip wall, which should lie at y⁺ of about 3 or less.

With the low-Reynolds-number k-ε models the DGSEM holds k and ε̃ at the nodes on a no-slip wall, and it
scales k and ε toward their mean in an element where they would fall below a thousandth of it. Put the
first node off a wall at y⁺ of about 1 with `LaunderSharmaKEpsilon`; `ChienKEpsilon` does with 3. At a
low Reynolds number a turbulence model may also laminarize a flow whose turbulence starts weak: in the
channel at Re_τ = 178, on 8 elements of degree 4 clustered at the walls, Launder and Sharma's did from
the default k and ε, the flow then speeding up without end, and settled from
`initial = (k = 3.0, ε = 10.0)`.

`TurbulentBackwardStep` is Driver & Seegmiller's (1985) backward-facing step, a validation case of
NASA's Turbulence Modeling Resource, for the standard model with wall functions; `model` takes the
k-ω models or Spalart–Allmaras instead, though the cells they need at the walls would make a run on
MAC2 take millions of steps ([turbulent_backward_step](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/turbulent_backward_step)).
Lengths are in the step's height H: the channel is 8 high over the step and 9 behind it, and the
fluid enters it 100 ahead of the step at the uniform velocity 1, with turbulence of intensity
`Tu = 0.01` and viscosity ratio `ratio = 10`. The step is a solid block, and the channel's boundary
layers grow along it to the experiment's Re_θ ≈ 5000 at x/H = −4, where Re_H = 34,300 on the
inflow's velocity becomes the experiment's 36,000 on the centreline velocity U_ref. That case's
helpers build the stretched grids and score a run: on 266 × 60 cells, which take 2 minutes, the flow
reattaches 5.27 step heights behind the step, against the measured 6.26.

## Turbulent natural convection

In a turbulent flow a scalar diffuses with κ + ν_t/σ_t, σ_t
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
Bokhari's (2000) tall cavity nearly do ([turbulent_tall_cavity](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/turbulent_tall_cavity));
the default, `ends = :insulated`, lets no heat through them:

```julia
pb = WithViscosity(DifferentiallyHeatedCavity(Ra = 0.86e6, H = 2180 / 76.2, ends = :conducting), LaunderSharmaKEpsilon())
s = simulate(pb, MAC2(32, 256; x = ClusteredSpacing(2.0), y = ClusteredSpacing(2.0)), RK3CN(); dt = 0.02, tol = 1e-5)
```

## Phase fields

Two immiscible fluids of the same density and viscosity are told apart by a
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
too. The DGSEM carries φ at the velocity's nodes, with the same schemes and its interior-penalty
Laplacian twice, and takes the force as ∇(μφ) − φ∇μ, the first with the pressure's gradient, so that
a drop at rest stays at rest there too. The interface needs nodes enough: ε about twice their
mean spacing h/(p + 1) ([static_drop](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/static_drop), [capillary_wave](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/capillary_wave)):

```julia
pb = StaticDrop(width = 2 / 64, mobility = 0.01)     # R = 0.25 in the unit box, σ = 1, ν = 0.1
s = simulate(pb, MAC2(64), RK3CN(); tol = 1e-10)
μ = chemical_potential(s.state, pb, :φ)              # uniform at rest: the pressure jump is μ₀(φ_in − φ_out) ≈ σ/R
```

## Two fluids

`TwoFluids(; densities, viscosities)`, a phase field's `fluids` (`PhaseField(;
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
The DGSEM takes the same equations and settles its first projection alike. The second bubble needs
some resolution there: on 24 × 48 elements of degree 4 its rise velocity peaks 2.4% below the
benchmark's, where MAC2's does 2% below on 128 × 256 cells, and on 8 × 16 the bubble's shape is lost
([rising_bubble](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/rising_bubble), [rayleigh_taylor](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/rayleigh_taylor)):

```julia
pb = RisingBubble(case = 2, width = 2 / 128, mobility = 1e-5)   # densities 1000 and 1, viscosities 10 and 0.1
s = simulate(pb, MAC2(128, 256), RK3CN(); tend = 3.0)           # 7 s
```

## Volumes of fluid

`VolumeOfFluid(; shape, tension, fluids, bcs, smoothing)` is a `Scalar` with a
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
run diverges ([src/mac/volume_of_fluid.jl](../../src/mac/volume_of_fluid.jl)). The default step keeps the
interface within half a cell in each half-step at the velocity scale, dt ≤ h/U, and within the
capillary waves' limit, as a phase field's does. MAC2 tracks one volume fraction, on uniform square
cells, between walls and across periodic sides, its own sides `Neumann()` (the interface meets a
wall at right angles) or periodic, and refuses it with a phase field, a turbulence model or solid
blocks; MAC4 and the DGSEM refuse it. `interface_segments(state, pb)` gives the PLIC segments,
`interface_curvature(state, pb)` the curvature at the cells, and `advect_fraction(shape, ψ; N,
tend, steps)` advects a volume fraction alone in the velocity of a stream function ψ. `StaticDrop`
and `RisingBubble` take `vof = true`, and `DamBreak()` sets up Martin & Moyce's (1952) collapsing
water column, in units of the column's width a and of √(a/g)
([interface_advection](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/interface_advection),
[static_drop](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/static_drop), [rising_bubble](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/rising_bubble),
[dam_break](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/dam_break)):

```julia
pb = RisingBubble(case = 2, vof = true)                       # the same bubble, a volume fraction
s = simulate(pb, MAC2(128, 256), RK3CN(); tend = 3.0)         # 101 s, every projection settled
segs = interface_segments(s.state, pb)                        # ((x₁, y₁), (x₂, y₂)) in each cell
s = simulate(DamBreak(), MAC2(160, 80; scheme = VanLeer()), RK3CN(); tend = 2.5)   # 20 s
```

## Conservative level sets

`ConservativeLevelSet(; shape, tension, fluids, bcs, width)` is the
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
([src/mac/level_set.jl](../../src/mac/level_set.jl)). The interface is ψ's 0.5-contour, whose segments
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

## Problems in 3D

A problem in 3D subtypes `Problem3D`. Its `domain` is `(Lx, Ly, Lz)`, its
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
scalars, a variable density, solid blocks, bodies and RANS models are 2D only
([src/mac/mac2_3d.jl](../../src/mac/mac2_3d.jl)).

The DGSEM covers the box with `DGSEM(Kx, Ky, Kz, p)` elements (`DGSEM(K, p)` with `K³`), of equal
sizes or spaced along each direction, and is of order p + 1 there as in 2D. It takes the same
problems with a constant viscosity: large-eddy simulation is MAC2's. MAC4 refuses problems in 3D
([src/dgsem/box.jl](../../src/dgsem/box.jl)):

```julia
s = simulate(LidDrivenCavity3D(Re = 400.0), DGSEM(6, 4), RK3CN(); tend = 10.0)
```

## Large-eddy simulation

An `LESModel` given to a problem in 3D by `WithViscosity` adds an eddy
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
([src/les.jl](../../src/les.jl), [src/mac/stress3.jl](../../src/mac/stress3.jl),
[les_channel](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/les_channel), [cubic_cavity](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/cubic_cavity)):

```julia
s = simulate(LidDrivenCavity3D(Re = 400.0), MAC2(32), RK3CN(); tend = 10.0)   # 4 s
s.u_cl                                                        # u along x = Lx/2, z = Lz/2
pb = WithViscosity(TurbulentChannel3D(), WALE())              # Re_τ = 180
d = MAC2(32, 48, 32; y = ClusteredSpacing(2.0))               # the first centres at y⁺ = 0.6
s = simulate(pb, d, RK3CN(); tend = 20.0, dt = 0.005)         # 5 min
```

## Steady states and their stability

`steady_state(pb, d)` finds the steady flow without following
it in time, by a Newton–Krylov method that forms no matrix: its equations are "one step leaves the
state as it is", for a step that takes the diffusion and the pressure implicitly, whose length only
preconditions them. From rest it goes through backward Euler steps in time that lengthen as the
residual falls. It also finds steady flows that are unstable, which `simulate` would leave, and
`from` starts it from another steady state, at a nearby Re say. `leading_modes(pb, d, state)` then
gives the least stable eigenvalues λ of the flow linearized about that state, whose disturbances
grow as e^{λt}, and their modes, by Arnoldi's method on the time scheme's own steps. Both work with
MAC2, in 2D and 3D, MAC4 and the DGSEM, with transported scalars and their buoyancy and with
immersed bodies, for a constant viscosity and density and without solid blocks
([src/steady.jl](../../src/steady.jl)):

```julia
pb, d = LidDrivenCavity(Re = 1000.0), MAC2(128)
s = steady_state(pb, d)                            # what simulate returns, but for the times
r = steady_state(LidDrivenCavity(Re = 2000.0), d; from = s.state)
m = leading_modes(pb, d, s.state; nev = 3)
m.values                                           # growth rates and angular frequencies, σ + iω
```
