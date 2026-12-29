# Adding a discretization

The steps below are what any new discretization goes through. Two complete examples follow them:
[src/mac/mac4.jl](../../src/mac/mac4.jl) shares MAC2's state layout and solver layer but has its own
operators, and the DGSEM ([src/dgsem/](../../src/dgsem/)) has a layout of its own, nodes element by
element, and takes only `DenseLine` and `FastDiag` from the solver layer, with a solver of its own
for long lines.

1. Put the new code in its own folder, include its files in
   [src/SwirlCFD.jl](../../src/SwirlCFD.jl) after the `mac/` block, and export the new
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

   | Method | Must | MAC2 | DGSEM ([src/dgsem/](../../src/dgsem/)) |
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
   | `supports_3d(d)` | optional: true if it solves problems in 3D (`is3d(pb)`, a domain `(Lx, Ly, Lz)` and six sides); without it, they are refused | `MAC2(Nx, Ny, Nz)`: every interface method on the box, the velocity a tuple `(U, V, W)` | `DGSEM(Kx, Ky, Kz, p)`: the same, every 1D operator along each direction |
   | `supports_boundary_conditions(d, pb)` | optional: true if it imposes `boundary_conditions(pb)`; without it, the cavity's walls only | every condition; with `psolver = :cg`, walls and inflows | every condition |
   | `supports_scalars(d, pb)` and the scalar methods | optional, for transported scalars: `scalar_fields(st)`, `apply_scalar_bc!`, `scalar_convection!` (∇·(uc)), `scalar_laplacian!`, `add_scalar_sources!`, `implicit_scalar_diffusion!` and `scalar_error`, each mirroring the velocity's; without them, problems with scalars are refused | cell centres with a ghost layer, fluxes through the velocity's faces, implicit diffusion by fast transforms | the velocity nodes, each scalar with lines ending as its conditions say; carried with an upwind flux by the velocity made continuous across the faces and divergence-free at the nodes; SIPG diffusion, implicit by fast diagonalization |
   | `supports_buoyancy(d, pb)` and `add_buoyancy!(F, d, ws, st, pb, t)` | optional, for scalars that push the flow: F += −β(c − c₀)g of every such scalar; without them, problems whose scalars have a buoyancy are refused | at the faces, the mean of the two cells either side | at the nodes, where the scalars are |
   | `supports_phase_field(d, pb)`, `phase_field_terms!(N, B, d, ws, st, pb, t)`, `implicit_phase_field!(d, ws, st, h, a, pb, t)` and `add_capillary_force!(F, d, ws, st, pb, t)` | optional, for phase fields: N = M∇²(λφ³/ε²), returning its largest diffusivity, and B = ∇⁴φ; φ ← (I − h(a − Mλ/ε²)∇² + hMλ∇⁴)⁻¹φ; F += μ∇φ; without them, problems with a phase field are refused | the five-point Laplacian twice, the implicit part one solve by fast transforms; the force on the faces, μ the mean of the two cells either side | φ at the velocity nodes, the interior-penalty Laplacian twice, the implicit part one solve by its lines' diagonalization; the force as ∇(μφ) − φ∇μ, the first with the pressure's gradient |
   | `supports_volume_of_fluid(d, pb)` and `advect_interface!(d, ws, st, pb, dt, half)` | optional, for a volume fraction: c advected over dt/2 with the state's velocity, at the step's start (`half = 1`) and end (`half = 2`); its surface tension through `add_capillary_force!`; without them, problems with a volume fraction are refused | PLIC segments with the mixed Youngs-centred normal, Weymouth & Yue's split sweeps, x then y and y then x; height-function curvature and balanced-force tension at the faces; a level set in flux form by SSP Runge–Kutta, reinitialized, its curvature from the inverted profile | refused |
   | `supports_bodies(d, pb)` | optional: true if it immerses `bodies(pb)`; without it, problems with bodies are refused | forcing points next to the surfaces, tied to them by interpolation along the normals, their forces found with the pressure in the projection (`project!`, `add_pressure_gradient!` and `update_pressure!` carry them) | refused |
   | `multipliers(st)` | optional: the state's arrays that a step finds as it finds the pressure, as multipliers of its constraints, which `simulate` extrapolates to the step's end; without it, the pressure alone | the pressure and the immersed bodies' forces | the pressure |
   | `supports_variable_viscosity(d, pb)`, `stress_divergence!(S, d, ws, st, pb, t)` and `update_pressure_variable!(d, ws, st, pb)` | optional, for a `viscosity_model(pb)`: S = ∇·[2ν S(u)] with ν from the model, returning the largest ν; RK3CN's p += ρ0(φ − (θ/2)∇·u*), θ = 2ν/ρ where p lives (ρ = ρ0 = 1 without a density); without them, problems with a model are refused | normal stresses at the cell centres, shear stresses at the nodes, each with the model's viscosity there; θ at the cell centres | the velocity's gradients with central fluxes, the stresses at the nodes with the model's viscosity there, their divergence with central fluxes and a penalty (its interior-penalty Laplacian where ν is constant, plus ν∇(∇·u)); θ at the pressure nodes, ν projected there |
   | `supports_turbulence(d, pb)`, `advance_turbulence!(d, ws, st, pb, t, dt)` and `turbulence_error(d, st, pb, t)` | optional, for a `TurbulenceModel`, which is also a viscosity model and so needs the variable viscosity's methods: the model's fields advanced from t − dt to t after the flow's step, returning their residual U max\|Δf\|/(dt max\|f\|), with a floor under max\|f\| for turbulence that decays away; their max errors against exact fields; without them, problems with a turbulence model are refused | k and ε at the cell centres with a ghost layer, explicit in substeps but for their point-implicit destruction, wall functions on no-slip walls; the low-Reynolds-number models' diffusion across y implicit | ν̃, k and ln ω or k and ε at the velocity nodes, their diffusion and terms linearly implicit; `KEpsilon`'s wall functions refused |
   | `supports_variable_density(d, pb)`, `update_density!(d, ws, st, pb, t)`, `divide_by_density!(F, d, ws, st)`, `add_pressure_acceleration!(d, ws, st, c)`, `settle_pressure!(d, ws, st, dt, pb, t; rtol)` and `update_pressure_variable!(d, ws, st, pb)` | optional, for a `density_model(pb)`: the density at t, keeping the one before, returning the least; F ./= ρ; u += c(1/ρ)∇p with the pressure term's density; the run's first projection, and with a volume fraction every one, repeated until it is the one with the coefficient 1/ρ, to the relative tolerance `rtol`; RK3CN's p += ρ0(φ − (θ/2)∇·u*), θ = ν/ρ where p lives (2ν/ρ with a viscosity model); without them, problems with a model are refused | ρ at the cell centres, a face taking the mean of the two cells either side, and the pressure term the mean of the (sub)step's start and end | ρ at the velocity nodes, where the scalars are, the pressure term the mean of the (sub)step's start and end; the first projection settled by conjugate gradients |

4. Verify it with the same calls used for MAC2, and add them to `test/` the way
   [test/test_interface.jl](../../test/test_interface.jl) does ([test/test_dgsem.jl](../../test/test_dgsem.jl)
   does it for the DGSEM):

   ```julia
   mms_convergence(K -> DGSEM(K, 3), (4, 8, 16))             # observed orders against the exact solution
   mms_temporal_order(DGSEM(8, 3), RK3())                    # the orders in time, velocity and pressure
   simulate(LidDrivenCavity(Re = 1000.0), DGSEM(16, 4), RK3CN(); tol = 1e-6)
   ```

   The last run can be scored against Botella & Peyret with the data and helpers in
   [lid_driven_cavity](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/lid_driven_cavity); `dg_centreline_errors` evaluates a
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
  ([dgsem_stability.jl](https://github.com/SwirlCFD/SwirlCFD-Verification/blob/main/convergence/dgsem_stability.jl)).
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
  ([lid_driven_cavity](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/validation/lid_driven_cavity)).

Useful references: Kopriva, *Implementing Spectral Methods for Partial Differential Equations*
(2009); Hesthaven & Warburton, *Nodal Discontinuous Galerkin Methods* (2008).
