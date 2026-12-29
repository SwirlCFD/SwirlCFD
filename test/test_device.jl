# MAC2 on a device (OnDevice), on JLArrays: arrays that live on the CPU but behave as a GPU's, which
# refuse to be read entry by entry and run KernelAbstractions' kernels on isbits arguments only. They
# have no FFT of their own, so FFTW's, through a copy, stands in for the device's.
using JLArrays, KernelAbstractions, FFTW, Random

struct CopiedPlan{P}
    plan::P
end
FFTW.plan_fft!(Z::JLArray, D::Integer) = CopiedPlan(FFTW.plan_fft!(Array(Z), D))
Base.:*(p::CopiedPlan, Z::JLArray) = copyto!(Z, p.plan * Array(Z))

@testset "the fast transforms through complex FFTs" begin
    kinds = (FFTW.REDFT10, FFTW.REDFT01, FFTW.RODFT10, FFTW.RODFT01, FFTW.REDFT11, FFTW.RODFT11, FFTW.REDFT00, FFTW.RODFT00,
             FFTW.R2HC, FFTW.HC2R)
    rng = MersenneTwister(1)
    for T in (Float64, Float32), kind in kinds, (nx, ny) in ((8, 6), (18, 10), (6, 32)), D in 1:2
        X = rand(rng, T, nx, ny)
        Y = SwirlCFD.transform!(JLArray(X), SwirlCFD.LineTransform(JLBackend(), T, kind, D, nx, ny), JLArray(X))
        R = FFTW.r2r(Float64.(X), kind, D)
        @test maximum(abs, Array(Y) - R) < 40eps(T) * maximum(abs, R)
    end
    for kind in (FFTW.REDFT10, FFTW.RODFT01, FFTW.REDFT00, FFTW.RODFT00, FFTW.R2HC, FFTW.HC2R)          # an odd number of points
        X = rand(rng, 9, 4)
        Y = SwirlCFD.transform!(JLArray(X), SwirlCFD.LineTransform(JLBackend(), Float64, kind, 1, 9, 4), JLArray(X))
        @test Array(Y) ≈ FFTW.r2r(X, kind, 1) rtol = 1e-14
    end
    @test_throws "even number of points" SwirlCFD.LineTransform(JLBackend(), Float64, FFTW.REDFT11, 1, 9, 4)
end

# Between them every kind of side, spacing, line solver, convection scheme and time scheme.
const DEVICE_CASES = (
    "walls, central, AB2" => (LidDrivenCavity(Re = 400.0, tramp = 0.1), MAC2(16), AB2()),
    "walls, a blend, Euler" => (LidDrivenCavity(Re = 100.0), MAC2(16, 12; scheme = Blend(0.3)), Euler()),
    "stretched, van Leer, RK3-CN" => (LidDrivenCavity(Re = 1000.0),
        MAC2(16, 12; scheme = VanLeer(), x = ClusteredSpacing(1.5), y = ClusteredSpacing(1.2; toward = :south)), RK3CN()),
    "inflow and outflow, Koren, RK3-CN" => (BackwardFacingStep(Re = 100.0), MAC2(32, 8; scheme = Koren()), RK3CN()),
    "outflow, stretched along y, MC, RK3" => (BackwardFacingStep(Re = 100.0), MAC2(32, 8; scheme = MC(), y = ClusteredSpacing(1.5)), RK3()),
    "periodic, superbee, RK3-CN" => (TaylorGreenVortex(), MAC2(16; scheme = Superbee()), RK3CN()),
    "periodic, stretched, RK3-CN" => (TaylorGreenVortex(), MAC2(16; x = MappedSpacing(ξ -> ξ + sinpi(2ξ) / 20)), RK3CN()),
    "an initial velocity, minmod, RK3" => (DipoleWallCollision(), MAC2(16; scheme = Minmod()), RK3()),
    "a forcing, RK3-CN" => (ManufacturedSolution(Re = 20.0), MAC2(16), RK3CN()),
    "a forcing in time, stretched, RK3" => (ManufacturedSolution(Re = 20.0, transient = true, generic = true),
        MAC2(16, 12; x = ClusteredSpacing(1.2), y = MappedSpacing(ξ -> ξ + sinpi(2ξ) / 20)), RK3()),
    "a constant forcing, periodic, RK3-CN" => (PoiseuilleFlow(periodic = true), MAC2(16, 8), RK3CN()),
    "inflow on all sides, RK3-CN" => (KovasznayFlow(), MAC2(16), RK3CN()),
    "a heated cavity, RK3-CN" => (DifferentiallyHeatedCavity(Ra = 1e4), MAC2(16), RK3CN()),
    "a heated cavity, stretched, van Leer, RK3" => (DifferentiallyHeatedCavity(Ra = 1e4),
        MAC2(16, 12; scalar_scheme = VanLeer(), x = ClusteredSpacing(1.5), y = ClusteredSpacing(1.2; toward = :south)), RK3()),
    "convection between plates, Koren, AB2" => (RayleighBenard(), MAC2(16, 8; scalar_scheme = Koren()), AB2()),
    "oblique buoyancy, a source, mixed sides in time, RK3-CN" => (
        manufactured_buoyancy(ManufacturedSolution(Re = 20.0, transient = true); transient = true,
                              sides = (; south = :neumann, east = :dirichlet, north = :dirichlet, west = :neumann)),
        MAC2(16, 12; x = ClusteredSpacing(1.2)), RK3CN()),
    "two scalars, periodic, a blend, RK3-CN" => (
        WithScalars(TaylorGreenVortex(), (; a = manufactured_scalar(TaylorGreenVortex()),
                                          b = manufactured_scalar(TaylorGreenVortex(); diffusivity = 0.02, transient = true))),
        MAC2(16; scalar_scheme = Blend(0.3)), RK3CN()),
    "3D, walls, ramped, AB2" => (LidDrivenCavity3D(Re = 200.0, tramp = 0.1), MAC2(8), AB2()),
    "3D, walls, stretched, RK3-CN" => (LidDrivenCavity3D(Re = 200.0),
        MAC2(12, 10, 8; x = ClusteredSpacing(1.5), y = ClusteredSpacing(1.2; toward = :south)), RK3CN()),
    "3D, periodic, RK3-CN" => (BeltramiFlow(), MAC2(8, 10, 6), RK3CN()),
    "3D, a forcing in time, stretched, RK3" => (ManufacturedSolution3D(Re = 20.0, transient = true),
        MAC2(8, 10, 12; z = ClusteredSpacing(1.5)), RK3()),
    ("3D, large-eddy simulation, $name" => (WithViscosity(TurbulentChannel3D(), m), MAC2(8, 12, 6; y = ClusteredSpacing(2.0)), ts)
     for (name, m, ts) in (("Smagorinsky, Euler", Smagorinsky(), Euler()),
                           ("Smagorinsky damped at the walls, RK3-CN", Smagorinsky(damping = (x, y, z) -> min(1.0, 20min(y, 2 - y))), RK3CN()),
                           ("WALE, AB2", WALE(), AB2()), ("Vreman, RK3", Vreman(), RK3()),
                           ("dynamic, AB2", DynamicSmagorinsky(), AB2()),
                           ("dynamic, averaged along the walls, RK3-CN", DynamicSmagorinsky(average = (:x, :z)), RK3CN())))...,
)

@testset "a run on a device is the CPU's: $name" for (name, (pb, d, ts)) in DEVICE_CASES
    # an eddy viscosity has no bounds known beforehand, and so the explicit schemes no default step
    dt = SwirlCFD.has_variable_viscosity(pb) ? 2e-4 : SwirlCFD.stable_dt(d, pb, ts)
    a = simulate(pb, d, ts; dt, tend = 6dt)
    N = ndims(a.state.U)
    for (T, tol) in ((Float64, 1e-12), (Float32, 1e-4))
        seen = 0
        b = simulate(pb, OnDevice(d, JLBackend(); precision = T), ts; dt, tend = 6dt, callback = (st, t, it) -> seen += st.U isa JLArray{T, N})
        h = on_host(b.state)
        @test seen == b.iters == a.iters == 6
        scale = maximum(abs, a.state.U)
        @test all(((X, Y),) -> maximum(abs, X - Y) < tol * scale, zip(SwirlCFD.velocity(h), SwirlCFD.velocity(a.state)))
        @test maximum(abs, h.P - a.state.P) <= 100tol * maximum(abs, a.state.P)
        scalars, expected = map(SwirlCFD.scalar_fields, (h, a.state))
        @test length(scalars) == length(expected) && all(C -> C isa JLArray{T, 2}, SwirlCFD.scalar_fields(b.state))
        for (C, A) in zip(scalars, expected)                  # but the corners, which nothing reads
            inner = CartesianIndices(A)[2:end-1, :] ∪ CartesianIndices(A)[:, 2:end-1]
            @test maximum(abs, C[inner] - A[inner]) < tol * maximum(abs, A[inner])
        end
        @test b.u_cl ≈ a.u_cl rtol = tol
        @test b.divmax < (T === Float64 ? 1e-11 : 1e-2)
    end
end

# The same forcing by functions of a device's kernel and by one it cannot run: the first problem is
# a plain value, the second holds an array. The third's function fails wherever it runs.
struct Stirred <: SwirlCFD.Problem end
struct StirredByTable <: SwirlCFD.Problem
    amplitude::Vector{Float64}
end
struct StirredBadly <: SwirlCFD.Problem end
const AnyStirred = Union{Stirred, StirredByTable, StirredBadly}
SwirlCFD.viscosity(::AnyStirred) = 0.05
SwirlCFD.velocity_scale(::AnyStirred) = 1.0
SwirlCFD.lid_speed(::AnyStirred, t) = 0.0
SwirlCFD.has_forcing(::AnyStirred) = true
SwirlCFD.forcing(::Stirred, x, y, t) = (2 * sinpi(y) * cos(t), 2 * x)
SwirlCFD.forcing(pb::StirredByTable, x, y, t) = (pb.amplitude[1] * sinpi(y) * cos(t), pb.amplitude[1] * x)
SwirlCFD.forcing(::StirredBadly, x, y, t) = error("no forcing at $x, $y")

@testset "a forcing runs on the device if it can" begin
    evaluator(pb, D) = SwirlCFD.workspace(D, pb, RK3CN()).forcing
    d = MAC2(16, 12; y = ClusteredSpacing(1.2))
    for T in (Float64, Float32)
        D = OnDevice(d, JLBackend(); precision = T)
        @test evaluator(Stirred(), D) isa SwirlCFD.DeviceForcing
        @test evaluator(ManufacturedSolution(), D) isa SwirlCFD.DeviceForcing
        @test evaluator(StirredByTable([2.0]), D) isa SwirlCFD.HostForcing
        @test evaluator(LidDrivenCavity(), D) === nothing
        # one value for both, added to what the arrays hold
        t, sizes = 0.7, ((17, 14), (18, 13))
        F = map((Stirred(), StirredByTable([2.0]))) do pb
            A = map(n -> fill!(JLArray{T}(undef, n...), 1), sizes)
            SwirlCFD.add_forcing!(A, D, SwirlCFD.workspace(D, pb, RK3CN()), pb, t)
            map(Array, A)
        end
        H = map(n -> ones(n...), sizes)
        SwirlCFD.add_forcing!(H, SwirlCFD.grid(d, Stirred()), Stirred(), t)
        for A in F, m in 1:2
            @test maximum(abs, A[m] - H[m]) <= 4eps(T)
        end
        @test_throws "no forcing at" simulate(StirredBadly(), D, RK3CN(); tend = 0.1)
    end
end

# A viscous solve with next to no viscosity gives its right-hand side back, however often it runs: in
# Float32 a velocity that went through the transforms whole would drift by a rounding error each time.
@testset "the viscous solves' rounding errors do not add up" begin
    x, y = (SwirlCFD.solver_line(SwirlCFD.UniformAxis(1 / n), n, :cell, :dirichlet, :neumann) for n in (16, 12))
    fd = SwirlCFD.DeviceDiag(JLBackend(), Float32, x, y)
    R = rand(MersenneTwister(1), Float32, 16, 12)
    X = JLArray(copy(R))
    for _ in 1:200
        SwirlCFD.solve_helmholtz!(X, X, fd, 1e-14)
    end
    @test maximum(abs, Array(X) - R) < 2eps(Float32)
end

# In 3D the forcing by a problem that holds an array, and a wall whose velocity varies along it and in
# time: its copy on the device follows the problem's function, and is left alone while that stands still.
struct Swept <: SwirlCFD.Problem3D
    amplitude::Vector{Float64}
end
SwirlCFD.viscosity(::Swept) = 0.05
SwirlCFD.velocity_scale(::Swept) = 1.0
SwirlCFD.has_forcing(::Swept) = true
SwirlCFD.forcing(pb::Swept, x, y, z, t) = (pb.amplitude[1] * sinpi(y) * cos(t), pb.amplitude[1] * x, z)
sweep(a, b, t) = (sinpi(a)^2 * sinpi(b) * min(t, 0.05), a * (1 - a) * b * min(t, 0.05))
SwirlCFD.boundary_conditions(::Swept) = (west = NoSlip(sweep), east = NoSlip(), south = NoSlip(), north = NoSlip(sweep),
                                         back = NoSlip(sweep), front = NoSlip())

@testset "a forcing by the CPU and walls that vary, in 3D" begin
    pb, d = Swept([2.0]), MAC2(8, 10, 6; x = ClusteredSpacing(1.2))
    D = OnDevice(d, JLBackend())
    ws = SwirlCFD.workspace(D, pb, RK3CN())
    @test ws.forcing isa SwirlCFD.HostForcing
    a, b = (simulate(pb, m, RK3CN(); dt = 0.01, tend = 0.1).state for m in (d, D))
    for (X, Y) in zip(SwirlCFD.velocity(on_host(b)), SwirlCFD.velocity(a))
        @test maximum(abs, X - Y) < 1e-12
    end
    wall = ws.walls.device.north.wall_velocity.values
    g = SwirlCFD.grid3(d, pb)
    SwirlCFD.set_walls!(ws.walls, g, 0.02)
    @test Array(wall[1])[4, 3] ≈ sweep(SwirlCFD.face_at(g.xaxis, 4), SwirlCFD.cell_at(g.zaxis, 3), 0.02)[1]
    @test Array(wall[2])[4, 3] ≈ sweep(SwirlCFD.cell_at(g.xaxis, 4), SwirlCFD.face_at(g.zaxis, 3), 0.02)[2]
    SwirlCFD.set_walls!(ws.walls, g, 0.06)
    fill!(wall[1], 7)
    SwirlCFD.set_walls!(ws.walls, g, 0.07)                 # the walls no longer change: nothing is copied
    @test all(==(7), Array(wall[1]))
end

@testset "the errors against an exact solution" begin
    pb, d = KovasznayFlow(), MAC2(16)
    D = OnDevice(d, JLBackend())
    a, b = simulate(pb, d, RK3CN(); tend = 0.2), simulate(pb, D, RK3CN(); tend = 0.2)
    @test SwirlCFD.velocity_error(D, b.state, pb, 0.2) ≈ SwirlCFD.velocity_error(d, a.state, pb, 0.2) rtol = 1e-10
    @test SwirlCFD.pressure_error(D, b.state, pb, 0.2) ≈ SwirlCFD.pressure_error(d, a.state, pb, 0.2) rtol = 1e-8
    pb, d = BeltramiFlow(), MAC2(8)
    D = OnDevice(d, JLBackend())
    a, b = simulate(pb, d, RK3CN(); tend = 0.1), simulate(pb, D, RK3CN(); tend = 0.1)
    @test SwirlCFD.velocity_error(D, b.state, pb, 0.1) ≈ SwirlCFD.velocity_error(d, a.state, pb, 0.1) rtol = 1e-10
    @test SwirlCFD.pressure_error(D, b.state, pb, 0.1) ≈ SwirlCFD.pressure_error(d, a.state, pb, 0.1) rtol = 1e-8
end

@testset "a run that diverges stops" begin
    @test_throws "simulation diverged" simulate(LidDrivenCavity(Re = 100.0), OnDevice(MAC2(16), JLBackend(); precision = Float32), AB2();
                                                dt = 1.0, tend = 400.0)
    @test SwirlCFD.maxabsdiff(JLArray([1.0, NaN]), JLArray([0.0, 1.0])) == Inf
    @test SwirlCFD.maxabsdiff(JLArray([1.0, -2.0]), JLArray([0.0, 1.0])) == 3
end

@testset "what a device refuses" begin
    @test OnDevice(MAC2(8), JLBackend()) isa OnDevice{Float64}
    @test OnDevice(MAC2(8), JLBackend(); precision = Float32) isa OnDevice{Float32}
    @test_throws "Float32 or Float64" OnDevice(MAC2(8), JLBackend(); precision = Float16)
    @test_throws "psolver = :fft" OnDevice(MAC2(8; psolver = :cg), JLBackend())
    @test_throws "only MAC2" OnDevice(MAC4(8), JLBackend())
    @test_throws "not a backend" OnDevice(MAC2(8), :gpu)
    D = OnDevice(MAC2(8), JLBackend())
    @test_throws "on the CPU only" steady_state(LidDrivenCavity(), D)
    @test_throws "on the CPU only" leading_modes(LidDrivenCavity(), D, nothing)
    @test_throws "viscosity" simulate(WithViscosity(LidDrivenCavity(), PowerLaw(consistency = 0.01, index = 1.5)), D)
    @test_throws "solid blocks" simulate(BackwardFacingStep(Re = 100.0, L = 10.0, inlet = 2.0), OnDevice(MAC2(96, 8), JLBackend()))
    @test_throws "bodies" simulate(CylinderInChannel(), OnDevice(MAC2(66, 48), JLBackend()))
end
