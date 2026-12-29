# Architecture

The code separates what is solved, how space is discretized, and how time advances:

| Role | Abstract type | Available | Where |
|---|---|---|---|
| Problem | `Problem` | `LidDrivenCavity`, `BackwardFacingStep`, `DipoleWallCollision`, `ManufacturedSolution`, and with exact solutions `TaylorGreenVortex`, `CouetteFlow`, `PoiseuilleFlow`, `KovasznayFlow`, `StokesSecondProblem`; driven by buoyancy, `DifferentiallyHeatedCavity`, `RayleighBenard`; with two fluids, `StaticDrop`, `CapillaryWave`, `RisingBubble`, `RayleighTaylor`, `DamBreak`; with an immersed body, `CylinderInChannel` | [src/problems.jl](../../src/problems.jl), [src/buoyant_flows.jl](../../src/buoyant_flows.jl), [src/phase_field.jl](../../src/phase_field.jl), [src/two_fluids.jl](../../src/two_fluids.jl), [src/volume_of_fluid.jl](../../src/volume_of_fluid.jl), [src/bodies.jl](../../src/bodies.jl) |
| Boundary condition | `BoundaryCondition` | `NoSlip`, `FreeSlip`, `Periodic`, `Inflow`, `Outflow`, one per side | [src/boundary_conditions.jl](../../src/boundary_conditions.jl) |
| Transported scalar | `Scalar`, its conditions `ScalarCondition` | `Dirichlet` and `Neumann`, or `Periodic` where the flow is, one per side; a `Buoyancy`, through which it pushes the flow; a `CahnHilliard`, which makes it a phase field (`PhaseField`), or a `VolumeTracking`, which makes it a volume fraction (`VolumeOfFluid`, `PLIC()`) or a conservative level set (`ConservativeLevelSet`, `LevelSet()`), either with `TwoFluids` of their own densities and viscosities; `WithScalars` adds scalars to any problem | [src/scalars.jl](../../src/scalars.jl) |
| Viscosity model | `ViscosityModel` | `PrescribedViscosity`, `PowerLaw`, `Bingham`, `Carreau`; `WithViscosity` gives any problem one | [src/viscosity.jl](../../src/viscosity.jl) |
| Density model | `DensityModel` | `PrescribedDensity`, `ScalarDensity`; `WithDensity` gives any problem one; a phase field's or a volume fraction's `TwoFluids` gives the density and viscosity of its own | [src/density.jl](../../src/density.jl), [src/two_fluids.jl](../../src/two_fluids.jl) |
| Spatial discretization | `Discretization` | `MAC2`: second-order staggered finite volumes, any rectangle, uniform or stretched cells; `MAC4`: fourth-order staggered finite differences, unit square; `DGSEM`: discontinuous Galerkin spectral elements of any degree, any rectangle | [src/mac/](../../src/mac/), [src/dgsem/](../../src/dgsem/) |
| Time scheme | `TimeScheme` | `Euler`, `AB2`, `RK3`, `RK3CN` | [src/timestepping.jl](../../src/timestepping.jl) |

`simulate(problem, discretization, timescheme; tol, maxit, dt, tend, callback)` runs any combination. The
time schemes, the driver and the verification helpers call only the methods declared in
[src/interface.jl](../../src/interface.jl), so a discretization that implements them works with every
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
in [src/timestepping.jl](../../src/timestepping.jl), [src/driver.jl](../../src/driver.jl); see [the pressure in
time](#verification)).

MAC2, MAC4 and the DGSEM take their direct solves from one solver layer,
[src/mac/solvers.jl](../../src/mac/solvers.jl). Their pressure and viscous operators are separable,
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
  discretization with `supports_3d` (MAC2 and the DGSEM) solves it.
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
  `supports_phase_field` (MAC2 and the DGSEM); for the others `simulate` refuses a problem with one.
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
  `supports_turbulence` (MAC2, and the DGSEM but for `KEpsilon`'s wall functions); for the others `simulate` refuses a problem whose
  `viscosity_model` is a `TurbulenceModel`. The model is a viscosity model, so the momentum takes
  its eddy viscosity through `stress_divergence!`, from the model's fields in the state. After each
  step of the flow `simulate` calls `advance_turbulence!`, which advances the fields from t − dt to
  t with the new velocity and returns their residual, and a steady run waits for it too.
