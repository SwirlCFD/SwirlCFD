# Conservative level sets (level_set.jl, mac/level_set.jl): the arguments and what they refuse; the
# profile's 0.5-contour, exact across a flat interface and second order around a circle; the
# curvature of circles from the profile, second order; advection that keeps each fluid's volume to
# rounding error and ψ within [0, 1], between walls and across periodic sides; the
# reinitialization, which brings a profile twice as wide back to the profile and keeps the volume;
# a drop at rest whose pressure jump converges and whose currents fall and decay; the fluids'
# density and viscosity, their projections settled; steps that allocate nothing; and the default
# step.
using Random

@testset "a level set's arguments and what it refuses" begin
    disk = SCFD.Disk(0.5, 0.5, 0.25)
    ψ = ConservativeLevelSet(shape = disk, tension = 2.0)
    vt = ψ.volume_tracking
    @test ψ.diffusivity == 0 && vt.tension == 2.0 && vt.fluids === nothing && !vt.smoothing && vt.method == LevelSet(width = 1.0)
    @test all(b -> b isa Neumann, ψ.bcs) && ConservativeLevelSet(shape = disk, width = 0.5).volume_tracking.method.width == 0.5
    @test VolumeOfFluid(shape = disk).volume_tracking.method === PLIC() && VolumeOfFluid(shape = disk).volume_tracking.smoothing
    for bad in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError LevelSet(width = bad)
    end
    @test_throws "not both" StaticDrop(vof = true, level_set = true)
    @test_throws "not both" RisingBubble(vof = true, level_set = true)
    @test SCFD.scalars(StaticDrop(level_set = true)).ψ.volume_tracking.method isa LevelSet
    @test SCFD.scalars(DamBreak(level_set = true)).ψ.volume_tracking.fluids == SCFD.scalars(DamBreak()).c.volume_tracking.fluids
    run(pb, d = MAC2(8)) = simulate(pb, d, RK3CN(); dt = 1e-3, tend = 1e-3)
    drop = StaticDrop(level_set = true)
    @test_throws "does not track volumes of fluid" run(drop, DGSEM(2, 3))
    @test_throws "uniform square cells" run(drop, MAC2(8, 6))
    @test_throws "only one volume fraction" run(WithScalars(LidDrivenCavity(), (; c = VolumeOfFluid(shape = disk),
                                                                                ψ = ConservativeLevelSet(shape = disk))))
    @test_throws "turbulent" run(WithViscosity(drop, KEpsilon()))
    @test run(drop).iters == 1
end

@testset "the profile's contour" begin
    bcs = map(_ -> Neumann(), SCFD.SIDE_NAMES)
    m = LevelSet()
    # ψ = (1 + tanh(d/2ε))/2 at the cells, ε = Δ
    g = SCFD.Grid(16, 16)
    C = zeros(18, 18)
    SCFD.initial_fraction!(C, g, SCFD.Disk(0.5, 0.5, 0.25), m)
    x, y = SCFD.centre(g, 5, 7)
    @test C[5, 7] ≈ (1 + tanh((0.25 - hypot(x - 0.5, y - 0.5)) * 16 / 2)) / 2
    # across a flat interface d is linear, so that the contour is exact
    e = 0.0
    for θ in 0:7:180
        n = (cosd(θ), sind(θ))
        dist(x, y) = 0.1 - ((x - 0.5) * n[1] + (y - 0.5) * n[2])
        C = zeros(34, 34)
        SCFD.initial_fraction!(C, SCFD.Grid(32, 32), dist, m)
        e = max(e, maximum(max(abs(dist(p...)), abs(dist(q...))) for (p, q) in interface_segments(C, SCFD.Grid(32, 32), bcs, m)))
    end
    @test e < 1e-14
    # around a circle of radius 0.15, within 1.05e-3, 3.13e-4 and 9.05e-5 on 32², 64² and 128² cells
    errs = map((32, 64, 128)) do N
        g = SCFD.Grid(N, N)
        C = zeros(N + 2, N + 2)
        SCFD.initial_fraction!(C, g, SCFD.Disk(0.5, 0.75, 0.15), m)
        dist(x, y) = abs(hypot(x - 0.5, y - 0.75) - 0.15)
        maximum(max(dist(p...), dist(q...), dist(((p .+ q) ./ 2)...)) for (p, q) in interface_segments(C, g, bcs, m))
    end
    @test errs[1] < 1.1e-3 && log2(errs[1] / errs[2]) > 1.7 && log2(errs[2] / errs[3]) > 1.7
end

# The largest |κR - 1| over the cells within two of a circle of radius 10, 20 and 40 cells, at 10
# random centres within a cell each: 0.0031, 0.00069 and 0.00016, second order.
@testset "the contour where four cells form a saddle" begin
    # high at two opposite cells and low at the other two: the segments of the square between their
    # centres cut off the low corners if its middle is high, and the high ones if it is low
    bcs = (south = Neumann(), east = Neumann(), north = Neumann(), west = Neumann())
    for (high, low) in ((0.9, 0.3), (0.7, 0.1)), swapped in (false, true)
        C = zeros(6, 6)
        C[3, 3] = C[4, 4] = swapped ? low : high
        C[4, 3] = C[3, 4] = swapped ? high : low
        segs = filter(s -> all(p -> all(x -> 0.374 < x < 0.626, p), s), interface_segments(C, SCFD.Grid(4, 4), bcs, SCFD.LevelSet()))
        @test length(segs) == 2
        for (p, q) in segs
            x, y = (p .+ q) ./ 2 .- 0.5                     # positive x*y towards the cells (3, 3) and (4, 4)
            @test ((x * y > 0) == swapped) == (high + low > 1)
        end
    end
end

@testset "the curvature of circles" begin
    rng = MersenneTwister(1)
    bcs = map(_ -> Neumann(), SCFD.SIDE_NAMES)
    m = LevelSet()
    errs = map((10, 20, 40)) do Rc
        N = 2Rc + 40
        g = SCFD.Grid(N, N)
        maximum(1:10) do _
            x0, y0 = (N / 2 + rand(rng)) / N, (N / 2 + rand(rng)) / N
            C = zeros(N + 2, N + 2)
            SCFD.initial_fraction!(C, g, SCFD.Disk(x0, y0, Rc / N), m)
            κ = interface_curvature(C, g, bcs, m)
            near = [(i, j) for i in 1:N, j in 1:N if abs(hypot((i - 0.5) / N - x0, (j - 0.5) / N - y0) * N - Rc) <= 2]
            @test all(((i, j),) -> !isnan(κ[i, j]), near)
            maximum(((i, j),) -> abs(κ[i, j] * Rc / N - 1), near)
        end
    end
    @test errs[1] < 0.0035
    @test log2(errs[1] / errs[2]) > 2 && log2(errs[2] / errs[3]) > 2
end

contour_error(r, dist) = maximum(max(abs(dist(p...)), abs(dist(q...)), abs(dist(((p .+ q) ./ 2)...)))
                                 for (p, q) in interface_segments(r.final, r.grid, r.bcs, r.method))

@testset "advection keeps the volumes" begin
    # Rider & Kothe's single vortex, its interface back within 0.15 and 0.047 of the circle on 64²
    # and 128² cells (one step per 1/N; observed 0.147 and 0.0457), and a disk carried diagonally
    # across the periodic unit square, back after one period within 0.007 and 0.0047 on 32² and 64²
    # cells (observed 0.0067 and 0.0045): each fluid's volume kept to rounding error and ψ within
    # [0, 1]
    vortex(x, y, t) = sinpi(x)^2 * sinpi(y)^2 * cospi(t / 8) / π
    method = LevelSet()
    errs = map((64, 128)) do N
        r = advect_fraction(SCFD.Disk(0.5, 0.75, 0.15), vortex; N, tend = 8.0, steps = 8N, method)
        @test abs(sum(inner(r.final)) / sum(inner(r.initial)) - 1) < 1e-13
        @test 0 <= minimum(r.final) && maximum(r.final) <= 1
        contour_error(r, (x, y) -> hypot(x - 0.5, y - 0.75) - 0.15)
    end
    @test errs[1] < 0.15 && errs[2] < 0.047
    errs = map((32, 64)) do N
        r = advect_fraction(SCFD.Disk(0.5, 0.5, 0.2), (x, y, t) -> y - x; N, tend = 1.0, steps = 4N, periodic = true, method)
        @test abs(sum(inner(r.final)) / sum(inner(r.initial)) - 1) < 1e-13
        @test 0 <= minimum(r.final) && maximum(r.final) <= 1
        contour_error(r, (x, y) -> hypot(x - 0.5, y - 0.5) - 0.2)
    end
    @test errs[1] < 0.007 && errs[2] < 0.0047
end

# The reinitialization, in calls of τ = Δ each that recompute the normals as a run's do, brings the
# profile of a flat interface twice as wide as ε = Δ back to within 0.011 of the profile by
# τ = 16Δ on 64² cells (observed 0.0100 across a vertical line and 0.0102 across one at 30°, from
# 0.15), away from the walls, which the second meets at an angle; each fluid's volume kept to
# rounding error. (Around a circle the volume kept puts the narrower profile's interface farther
# out, by 0.3Δ here.)
@testset "the reinitialization" begin
    N = 64
    g, bcs = SCFD.Grid(N, N), map(_ -> Neumann(), SCFD.SIDE_NAMES)
    A = SCFD.LevelSetArrays(g)
    away = 10:N-7
    for θ in (0, 30)
        dist(x, y) = 0.05 - ((x - 0.5) * cosd(θ) + (y - 0.5) * sind(θ))
        C, E = zeros(N + 2, N + 2), zeros(N + 2, N + 2)
        SCFD.level_set_profile!(C, g, dist, 2 / N)
        SCFD.level_set_profile!(E, g, dist, 1 / N)
        SCFD.vof_ghosts!(C, g, bcs)
        v = sum(inner(C))
        @test maximum(abs, C[away, away] .- E[away, away]) > 0.14
        @test all(_ -> SCFD.reinitialize_level_set!(C, A, g, bcs, 1 / N, 1 / N) == 8, 1:16)          # steps of Δ/8
        @test maximum(abs, C[away, away] .- E[away, away]) < 0.011
        @test abs(sum(inner(C)) / v - 1) < 1e-14
    end
    @test SCFD.reinitialize_level_set!(zeros(N + 2, N + 2), A, g, bcs, 1 / N, 0.0) == 0
end

# At rest the surface tension σκ∇ψ is a gradient only where κ is uniform, which the level set's is
# to second order: from the profile of a circle, the pressure at the drop's centre less that in the
# corner cell approaches σ/R = 4 at second order and more (by 0.0052 on 32² cells and 0.00049 on
# 64², densities 1 and 0.1), and the currents fall about fourfold (their largest 2.0e-3 and 5.0e-4)
# and decay (to 1.3e-6 by t = 2 on 64²), between walls and across periodic sides, with fluids of
# the same or their own densities and viscosities. (Over the band around the interface ψ is far
# from 0 and 1, and the pressure σκψ with it, which an average outside the drop would include.)
@testset "a drop at rest" begin
    centre_less_corner(P) = P[(size(P, 1) + 1) ÷ 2, (size(P, 2) + 1) ÷ 2] - P[1, 1]
    fluids = TwoFluids(densities = (1.0, 0.1), viscosities = (0.1, 0.01))
    drop(periodic, fl) = StaticDrop(; R = 0.25, viscosity = 0.1, tension = 1.0, level_set = true, periodic, fluids = fl)
    function run_drop(N, periodic, fl)
        peak = Ref(0.0)
        s = simulate(drop(periodic, fl), MAC2(N), RK3CN(); tend = 2.0,
                     callback = (st, t, it) -> (peak[] = max(peak[], maximum(abs, st.U), maximum(abs, st.V))))
        v0 = sum(inner(SCFD.initial_state(MAC2(N), drop(periodic, fl)).C.ψ))
        @test abs(sum(inner(s.state.C.ψ)) / v0 - 1) < 1e-13
        return abs(centre_less_corner(s.state.P) - 4), peak[], max(maximum(abs, s.state.U), maximum(abs, s.state.V))
    end
    e, peak = run_drop(32, false, nothing)
    @test e < 0.0055 && peak < 1.1e-3
    (e1, p1), (e2, p2, u2) = run_drop(32, false, fluids), run_drop(64, false, fluids)
    @test e1 < 0.0055 && e2 < 0.00055 && log2(e1 / e2) > 3
    @test p1 < 2.1e-3 && p2 < 5.1e-4 && u2 < 2e-6
    e, peak, u = run_drop(64, true, fluids)
    @test e < 0.00055 && peak < 5.1e-4 && u < 2e-6
end

@testset "two fluids of a level set" begin
    # the density linear in ψ itself, the viscosity harmonic, every projection settled
    pb = RisingBubble(case = 2, level_set = true)
    @test SCFD.density_model(pb) isa SCFD.FractionDensity{:ψ} && SCFD.viscosity_model(pb) isa SCFD.FractionViscosity{:ψ}
    @test SCFD.density_bounds(pb) == (1.0, 1000.0) && SCFD.settles_every_projection(pb)
    @test !SCFD.settles_every_projection(StaticDrop(level_set = true))
    d = MAC2(16)
    drop = StaticDrop(level_set = true, fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.5, 0.05)))
    st, ws = SCFD.initial_state(d, drop), SCFD.workspace(d, drop, RK3CN())
    @test SCFD.density_scalars(ws, st) === st.C
    # each projection is the one with the coefficient 1/ρ
    d = MAC2(32, 64)
    st, ws = SCFD.initial_state(d, pb), SCFD.workspace(d, pb, RK3CN())
    tw = SCFD.TimeWorkspace(SCFD.velocity(st), SCFD.scalar_fields(st), SCFD.pressure(st))
    SCFD.initial_pressure!(st, tw, ws, d, pb, 0.0, 0.01)
    t = 0.0
    for it in 1:5
        t = SCFD.advance!(st, tw, ws, d, pb, RK3CN(), it, t, 0.01)
    end
    @test SCFD.max_divergence(d, ws, st) < 1e-12
    V = copy(st.V)
    @test SCFD.settle_pressure!(d, ws, st, 2 * SCFD.RK3_α[3] * 0.01, pb, t; rtol = 1e-8) <= 1
    @test maximum(abs, st.V .- V) < 1e-4 * maximum(abs, V)
end

# The column [0, 1] × [0, 2] falls: its front runs out along the floor while the water's volume stays
# (the level set's to its profile's width), by t = 0.2 to x = 1.040 and 1.031.
@testset "a dam break starts to fall" begin
    f = SCFD.WaterColumn()
    @test f(0.5, 1.0) == 0.5 && f(0.9, 1.0) ≈ 0.1 && f(1.5, 1.0) == -0.5 && f(4.0, 6.0) == -5.0
    for level_set in (false, true)
        pb = DamBreak(; level_set)
        name, d = level_set ? :ψ : :c, MAC2(40, 20)
        volume(st) = sum(@view st.C[name][2:end-1, 2:end-1]) * st.grid.dx * st.grid.dy
        s = simulate(pb, d, RK3CN(); tend = 0.2)
        @test abs(volume(SCFD.initial_state(d, pb)) - 2) < (level_set ? 0.05 : 1e-6)
        @test volume(s.state) ≈ volume(SCFD.initial_state(d, pb)) rtol = 1e-12
        points = [p for seg in interface_segments(s.state, pb) for p in seg]
        @test 1.02 < maximum(first, points) < 1.06 && 1.95 < maximum(last, points) < 2.01
    end
end

@testset "a MAC2 step with a level set allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = SCFD.initial_state(d, pb), SCFD.workspace(d, pb, ts)
        tw = SCFD.TimeWorkspace(SCFD.velocity(st), SCFD.scalar_fields(st), SCFD.pressure(st))
        SCFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-4)
        SCFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-4, 1e-4)
        return @allocated SCFD.advance!(st, tw, ws, d, pb, ts, 3, 2e-4, 1e-4)
    end
    fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.5, 0.05))
    for periodic in (false, true), ts in (RK3CN(), AB2(), RK3(), Euler()), fl in (nothing, fluids)
        @test step_allocs(StaticDrop(; level_set = true, periodic, fluids = fl), MAC2(16), ts) == 0
    end
end

@testset "a level set's default step" begin
    # the capillary limit √3/ω, ω = √(σk³/(ρ₁ + ρ₂)) at k = π/h, as a volume fraction's
    k = π * 64
    @test SCFD.stable_dt(MAC2(64), StaticDrop(level_set = true, viscosity = 0.1), RK3CN()) ≈ sqrt(3) / sqrt(k^3 / 2)
    fluids = TwoFluids(densities = (1.0, 0.1), viscosities = (0.1, 0.01))
    @test SCFD.stable_dt(MAC2(64), StaticDrop(; level_set = true, viscosity = 0.1, fluids), RK3CN()) ≈ sqrt(3) / sqrt(k^3 / 1.1)
end
