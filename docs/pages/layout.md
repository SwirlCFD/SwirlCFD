# Layout

| Path | Role |
|------|------|
| [src/SwirlCFD.jl](../../src/SwirlCFD.jl) | module: includes and exports |
| [src/interface.jl](../../src/interface.jl) | `Problem` / `Discretization` / `TimeScheme` and the interface contract |
| [src/problems.jl](../../src/problems.jl) | `LidDrivenCavity`, `BackwardFacingStep`, `DipoleWallCollision`, the flows with exact solutions, `ManufacturedSolution`, the problem contract (domain, data) |
| [src/problems3.jl](../../src/problems3.jl) | problems in 3D: `Problem3D`, `LidDrivenCavity3D`, `BeltramiFlow`, `ManufacturedSolution3D`, `TurbulentChannel3D`, `Extruded` |
| [src/les.jl](../../src/les.jl) | large-eddy simulation: `LESModel`, `Smagorinsky`, `WALE`, `Vreman`, `DynamicSmagorinsky` |
| [src/boundary_conditions.jl](../../src/boundary_conditions.jl) | the boundary conditions, one per side, and the cavity's walls as every problem's default |
| [src/solids.jl](../../src/solids.jl) | solid blocks: `SolidBlock`, `WithSolids`, `solids` |
| [src/bodies.jl](../../src/bodies.jl) | immersed bodies: `ImmersedBody`, `Cylinder` (its signed distance, nearest surface point and velocity), `WithBodies`, `bodies`, `CylinderInChannel` |
| [src/scalars.jl](../../src/scalars.jl) | transported scalars: `Scalar` (with its turbulent Prandtl number), their conditions (`Dirichlet`, `Neumann`), `Buoyancy`, `WithScalars`, `manufactured_scalar`, `manufactured_buoyancy` |
| [src/buoyant_flows.jl](../../src/buoyant_flows.jl) | natural convection in free-fall units: `DifferentiallyHeatedCavity`, `RayleighBenard` |
| [src/viscosity.jl](../../src/viscosity.jl) | variable viscosity: the models (`PrescribedViscosity`, `PowerLaw`, `Bingham`, `Carreau`), `WithViscosity`, `manufactured_viscosity` |
| [src/density.jl](../../src/density.jl) | variable density: the models (`PrescribedDensity`, `ScalarDensity`), `WithDensity`, `manufactured_density` |
| [src/phase_field.jl](../../src/phase_field.jl) | phase fields: `PhaseField`, `StaticDrop`, `CapillaryWave`, `manufactured_phase_field` |
| [src/two_fluids.jl](../../src/two_fluids.jl) | two fluids of their own densities and viscosities: their models from a phase field's or a volume fraction's `TwoFluids`, `RisingBubble`, `RayleighTaylor`, the manufactured phase field's force with them |
| [src/volume_of_fluid.jl](../../src/volume_of_fluid.jl) | volumes of fluid: `VolumeOfFluid`, the initial shape, what a volume fraction refuses, `DamBreak` |
| [src/level_set.jl](../../src/level_set.jl) | conservative level sets: `ConservativeLevelSet` |
| [src/turbulence.jl](../../src/turbulence.jl) | turbulence models: `TurbulenceModel`, `KEpsilon` and its wall functions, the low-Reynolds-number `LaunderSharmaKEpsilon` and `ChienKEpsilon`, `TurbulentChannel`, `TurbulentBackwardStep`, `manufactured_turbulence` |
| [src/timestepping.jl](../../src/timestepping.jl) | `Euler` / `AB2` / `RK3` / `RK3CN`, written against the interface |
| [src/driver.jl](../../src/driver.jl) | `simulate` (with its `callback`), `solve_cavity` |
| [src/steady.jl](../../src/steady.jl) | `steady_state`, a Newton–Krylov solver, and `leading_modes`, the least stable modes about a steady flow |
| [src/verification.jl](../../src/verification.jl) | `mms_convergence`, `mms_temporal_order` |
| [src/threads.jl](../../src/threads.jl) | multithreading: loops spread over Julia's threads, `threading` |
| [src/mac/mac2.jl](../../src/mac/mac2.jl) | `MAC2`: the interface on the staggered grid, and the methods it shares with `MAC4` |
| [src/mac/grid.jl](../../src/mac/grid.jl) | MAC grid on a rectangle (`Grid`), its cells uniform or stretched along each direction (the spacings, and the axes that hold the faces, cell centres, widths and gaps), how each side ends it (closed, open or wrapped around), `Params`, `Fields` (the state and its grid) |
| [src/mac/solids.jl](../../src/mac/solids.jl) | solid blocks on the MAC grid: their cells and faces, the ghosts that make their sides walls, the capacitance-matrix correction of the pressure solve, the k-ε fields' ghosts inside them, and what MAC2 takes along with them |
| [src/mac/bodies.jl](../../src/mac/bodies.jl) | immersed bodies on the MAC grid: the forcing points and their ties to the surfaces, the capacitance matrix of their forces and its pseudo-inverse, the projection that holds them, the forces in the momentum, `body_force` |
| [src/mac/boundary.jl](../../src/mac/boundary.jl) | each side's condition on the grid: which faces are unknowns, where stencils find values beyond the arrays, and `apply_bc!` (known faces, ghost cells, periodic copies) |
| [src/mac/convection.jl](../../src/mac/convection.jl) | convective fluxes (central / blend / TVD limiters) |
| [src/mac/diffusion.jl](../../src/mac/diffusion.jl) | viscous Laplacian, on uniform and on stretched cells |
| [src/mac/stress.jl](../../src/mac/stress.jl) | the viscous stress with a variable viscosity: strain rates and viscosities at the cells and nodes, ∇·[2ν S(u)] at the faces |
| [src/mac/density.jl](../../src/mac/density.jl) | a variable density on the MAC grid: at the cells and faces, the viscous term over it, and the pressure term's gradient over it |
| [src/mac/phase_field.jl](../../src/mac/phase_field.jl) | MAC2's phase fields: the chemical potential, the Cahn–Hilliard terms, the implicit biharmonic solve, the capillary force |
| [src/mac/two_fluids.jl](../../src/mac/two_fluids.jl) | MAC2's two fluids: the viscosity from φ or c, the largest μ/ρ of the faces, the mass flux's term J·∇u |
| [src/mac/plic.jl](../../src/mac/plic.jl) | the PLIC interface in one cell: its area and intercept in closed form, the area in a box, the segment's ends, the mixed Youngs-centred normal |
| [src/mac/volume_of_fluid.jl](../../src/mac/volume_of_fluid.jl) | MAC2's volumes of fluid: the ghosts, Weymouth & Yue's sweeps, the height-function curvature, the balanced-force surface tension, the smoothed density, the initial fractions, `interface_segments`, `interface_curvature`, `advect_fraction` |
| [src/mac/level_set.jl](../../src/mac/level_set.jl) | MAC2's conservative level sets: the profile, the flux-form advection, the reinitialization, the curvature from the inverted profile, the 0.5-contour |
| [src/mac/pressure.jl](../../src/mac/pressure.jl) | divergence, Poisson operator, CG, projection |
| [src/mac/solvers.jl](../../src/mac/solvers.jl) | the solver layer: 1D line solvers (`FFTLine` for each pair of boundary conditions, `DenseLine`, symmetrized by weights on a stretched axis), the line of an axis of the grid (`solver_line`), and fast diagonalization (`FastDiag`) |
| [src/mac/poisson_fft.jl](../../src/mac/poisson_fft.jl) | direct pressure solve on the solver layer, its lines closed as the sides say (the default) |
| [src/mac/helmholtz.jl](../../src/mac/helmholtz.jl) | direct solve of the implicit viscous step on the solver layer, its lines closed as the sides say |
| [src/mac/scalar_transport.jl](../../src/mac/scalar_transport.jl) | MAC2's transported scalars: ghost cells from each side's condition, convective fluxes, Laplacian, the turbulent diffusion ∇·[(κ + ν_t/σ_t)∇c], sources, implicit diffusion on the solver layer, buoyancy at the faces, `wall_gradient` |
| [src/mac/turbulence.jl](../../src/mac/turbulence.jl) | MAC2's k-ε models: k and ε at the cell centres, the eddy and wall viscosities, their substeps, the wall cells' production and ε, `wall_shear_stress`; the low-Reynolds-number models' ghosts at a wall, y⁺, near-wall terms and implicit diffusion across y; the buoyancy's production of k, for the k-ω models too |
| [src/mac/stepsize.jl](../../src/mac/stepsize.jl) | default time steps on the MAC grid, from its narrowest cells |
| [src/mac/grid3.jl](../../src/mac/grid3.jl) | MAC grid on a box (`Grid3`), its fields (`Fields3`) and where their faces lie |
| [src/mac/boundary3.jl](../../src/mac/boundary3.jl) | each side's condition on the box: `apply_bc!` (known faces, ghost cells, periodic copies) |
| [src/mac/operators3.jl](../../src/mac/operators3.jl) | convection, the Laplacian (uniform and stretched cells), divergence and pressure gradient on the box |
| [src/mac/solvers3.jl](../../src/mac/solvers3.jl) | the direct pressure and implicit viscous solves on the box, by fast diagonalization of its three lines, and the projection |
| [src/mac/stress3.jl](../../src/mac/stress3.jl) | the eddy viscosity at the cells from the velocity gradient, the dynamic model's test filter and coefficients, and the stress ∇·[2(ν + ν_t)S] with its shear stresses at the edges |
| [src/mac/mac2_3d.jl](../../src/mac/mac2_3d.jl) | `MAC2` in 3D: the interface on the box, its default steps, centrelines and errors |
| [src/mac/mac4.jl](../../src/mac/mac4.jl) | `MAC4`: fourth-order operators, wall closures, fast-diagonalization pressure and viscous solves |
| [src/mac/stencils.jl](../../src/mac/stencils.jl) | Fornberg finite-difference weights, 1D operators with wall closures |
| [src/mac/device.jl](../../src/mac/device.jl) | `OnDevice`: MAC2 on a GPU, its solves, the sides' data and the interface; `on_host` |
| [src/mac/device3.jl](../../src/mac/device3.jl) | MAC2 in 3D on a GPU: its solves, the walls' velocities and the eddy viscosity's models there |
| [src/mac/device_transforms.jl](../../src/mac/device_transforms.jl) | the solver layer's cosine and sine transforms through complex FFTs, for GPUs |
| [ext/](../../ext/) | the package extension that launches the loops as kernels, loaded with KernelAbstractions.jl |
| [src/dgsem/basis.jl](../../src/dgsem/basis.jl) | DGSEM: LGL and Gauss nodes and weights, differentiation and interpolation |
| [src/dgsem/line.jl](../../src/dgsem/line.jl) | DGSEM: the 1D operators along a line of elements, of equal sizes or not, with Dirichlet, Neumann or periodic ends (interpolation of the pressure, gradient, divergence, interior-penalty Laplacian, the derivative with central fluxes) and their spectral radii |
| [src/dgsem/long_lines.jl](../../src/dgsem/long_lines.jl) | DGSEM: lines of many elements, the 1D operators applied by their bands and the Poisson and Helmholtz solves eliminating along the line |
| [src/dgsem/dgsem.jl](../../src/dgsem/dgsem.jl) | DGSEM: type (its elements' spacings), mesh (its lines ending as the boundary conditions say), state, workspace with the sides' data, problem data, default steps, centrelines and `point_value` |
| [src/dgsem/operators.jl](../../src/dgsem/operators.jl) | DGSEM: the sides' data, convection, viscous terms and solves, pressure gradient and projection |
| [src/dgsem/scalars.jl](../../src/dgsem/scalars.jl) | DGSEM: transported scalars (their sides' data, the velocity that carries them, upwind convection, SIPG diffusion and its implicit solve, sources), buoyancy at the nodes, `wall_gradient` |
| [src/dgsem/properties.jl](../../src/dgsem/properties.jl) | DGSEM: a variable viscosity (the stress from the velocity's gradients with central fluxes and a penalty) and a variable density (at the nodes, the pressure term's split, the first projection settled by conjugate gradients) |
| [src/dgsem/turbulence.jl](../../src/dgsem/turbulence.jl) | DGSEM: the step of the turbulence models' fields, Spalart–Allmaras (ν̃'s transport, terms and linearly implicit substeps), the scalars' diffusion with ν_t, `wall_shear_stress` |
| [src/dgsem/komega.jl](../../src/dgsem/komega.jl) | DGSEM: the k-ω models (k and ln ω, their terms, ω held next to the walls, the buoyancy's production) |
| [src/dgsem/kepsilon.jl](../../src/dgsem/kepsilon.jl) | DGSEM: the k-ε models without wall functions (their terms near a wall, k and ε̃ held on it) |
| [src/dgsem/phase_field.jl](../../src/dgsem/phase_field.jl) | DGSEM: phase fields and two fluids (the chemical potential, the Cahn–Hilliard terms and their implicit solve, the capillary force, the viscosity from φ, the mass flux's term) |
| [src/dgsem/box.jl](../../src/dgsem/box.jl) | DGSEM in 3D: the 1D operators along each direction of a box, its sides, solves, default steps, centrelines and errors |
| [docs/](../../docs/) | the documentation site: [docs/make.jl](../../docs/make.jl) builds it with Documenter.jl from the docstrings, listed in `docs/src/api/`, and from `docs/pages/`, the README, the roadmap and the changelog |
| [benchmark/](../../benchmark/) | the BenchmarkTools suite and the script that runs it and compares two runs |
| [test/](../../test/) | the test suite |
| [ROADMAP.md](../../ROADMAP.md) | the plan, step by step |
| [CHANGELOG.md](../../CHANGELOG.md) | the releases and their changes, how versions are numbered and released |
| [LICENSE](../../LICENSE) | the MIT licence |
| [.github/workflows/](../../.github/workflows/) | CI (tests, coverage, SwirlCFD-Verification's quick checks and a run of each benchmark), the documentation site and the release workflow |
| [codecov.yml](../../codecov.yml) | coverage checks on pull requests |
