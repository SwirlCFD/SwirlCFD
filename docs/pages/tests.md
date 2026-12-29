# Tests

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
the times in [test/runtests.jl](../../test/runtests.jl), where a new test file is listed with its own.

```bash
TEST_PART=1/4 julia --project=test test/runtests.jl    # the first of four parts
```

CI runs the suite on two threads on Linux, but on one where it measures coverage (`TEST_SET=threads`
apart) and on macOS, and [test/test_threads.jl](../../test/test_threads.jl) checks that runs on the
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
rest in one. Codecov's project and patch checks ([codecov.yml](../../codecov.yml)) report on pull requests
once all six have.

Pushes to master, a weekly run and runs on demand add two things that pull requests go without: the
suite on macOS, whose runners are scarce, on both versions, and the quick checks of
[SwirlCFD-Verification](https://github.com/SwirlCFD/SwirlCFD-Verification), coarse versions of its
flows with reference data, on the commit tested. A release waits for both. To check a branch before it
is merged, start them with `gh workflow run CI.yml --ref <branch>`. A change that breaks a check on
purpose needs it changed there first.
