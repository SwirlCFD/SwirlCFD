# The DGSEM in 3D (src/dgsem/box.jl): what it takes, its 1D operators along each direction of an array
# against their matrices, its solves, a 2D flow extruded along z against the DGSEM in 2D, the order p + 1
# on a manufactured solution and on an exact one, and steps that allocate nothing.
using LinearAlgebra: I as Id, kron

@testset "what the DGSEM takes in 3D" begin
    d = DGSEM(3, 4)
    @test (d.Kx, d.Ky, d.Kz) == (3, 3, 3) && DGSEM(3, 2, 4).Kz == 0 && DGSEM(3, 2, 5, 4).Kz == 5
    @test_throws ArgumentError DGSEM(3, 2, 0, 4)
    @test_throws ArgumentError simulate(LidDrivenCavity3D(), DGSEM(3, 3, 3), RK3CN(); tend = 0.01)       # 3 × 3 elements, in 2D
    @test_throws ErrorException simulate(WithViscosity(LidDrivenCavity3D(), WALE()), d, RK3CN(); tend = 0.01)
    @test simulate(LidDrivenCavity(), DGSEM(3, 2, 5, 3), RK3CN(); tend = 0.01).state.U ==
          simulate(LidDrivenCavity(), DGSEM(3, 2, 3), RK3CN(); tend = 0.01).state.U                      # Kz unused in 2D
end

@testset "the 3D operators along each direction" begin
    rng = MersenneTwister(1)
    for ends in DG_ENDS
        l = SCFD.BoxLine(dg_line(4, 3, 1.3, ends))
        for M in (l.Π, l.R, l.G, l.Dv, l.Lv), a in 1:3
            nr, nc = size(M.M)
            @test all(c -> all(r -> r in M.runs[c][1] || r in M.runs[c][2] || M.M[r, c] == 0, 1:nr), 1:nc)
            n = [3, 4, 5]; n[a] = nc
            A = randn(rng, n...)
            Ids = [Matrix(1.0Id, k, k) for k in n]
            Ids[a] = M.M
            K = kron(Ids[3], Ids[2], Ids[1])
            n[a] = nr
            B = randn(rng, n...)
            @test vec(SCFD.along!(copy(B), M, A, a)) ≈ K * vec(A) rtol = 1e-13
            @test vec(SCFD.along!(copy(B), M, A, a, -0.7, 1.0)) ≈ vec(B) - 0.7K * vec(A) rtol = 1e-13
        end
    end
end

# On a flow with every wall moving: the projection leaves no divergence, and (I - cν L) u = r is solved
# with the walls' velocities.
struct MovingWalls <: SCFD.Problem3D end
SCFD.viscosity(::MovingWalls) = 0.1
SCFD.velocity_scale(::MovingWalls) = 1.0
SCFD.boundary_conditions(::MovingWalls) =
    (west = NoSlip((y, z, t) -> (y, z^2)), east = NoSlip((y, z, t) -> (1.0, -y)), south = NoSlip((x, z, t) -> (z, x * z)),
     north = FreeSlip(), back = NoSlip((x, y, t) -> (x + y, 0.3)), front = NoSlip((x, y, t) -> (y, x)))
@testset "the solves of the DGSEM in 3D" begin
    pb, d = MovingWalls(), DGSEM(3, 2, 2, 3; y = ClusteredSpacing(0.7))
    st, ws = SCFD.initial_state(d, pb), SCFD.workspace(d, pb, RK3CN())
    rng, c = MersenneTwister(2), 0.03
    foreach(A -> A .= randn(rng, size(A)), SCFD.velocity(st))
    r = map(copy, SCFD.velocity(st))
    SCFD.implicit_viscous!(d, ws, st, c, pb, 0.0)
    L = map(zero, r)
    SCFD.laplacian!(L, d, ws, st, pb, 0.0)
    for (u, l, r) in zip(SCFD.velocity(st), L, r)
        @test u .- c .* l ≈ r rtol = 1e-10
    end
    SCFD.project!(d, ws, st, 0.1, pb, 0.0)
    @test SCFD.max_divergence(d, ws, st) < 1e-10
end

@testset "a 2D flow extruded along z repeats the DGSEM in 2D" begin
    cases = [(LidDrivenCavity(Re = 100.0), DGSEM(4, 3), DGSEM(4, 4, 2, 3)),
             (TaylorGreenVortex(periodic = true), DGSEM(3, 4), DGSEM(3, 3, 1, 4)),
             (TaylorGreenVortex(), DGSEM(3, 4, 3), DGSEM(3, 4, 3, 3)),
             (PoiseuilleFlow(), DGSEM(3, 4, 2; y = ClusteredSpacing(1.0)), DGSEM(3, 4, 2, 2; y = ClusteredSpacing(1.0)))]
    for (pb, d2, d3) in cases, ts in (Euler(), AB2(), RK3(), RK3CN())
        pb3 = Extruded(pb; Lz = 0.5)
        dt = 0.5 * SCFD.stable_dt(d3, pb3, ts)
        s2 = simulate(pb, d2, ts; tend = 20dt, dt)
        s3 = simulate(pb3, d3, ts; tend = 20dt, dt)
        scale = maximum(abs, s2.state.U) + maximum(abs, s2.state.V)
        @test maximum(abs, s3.state.U .- s2.state.U) < 1e-11 * scale
        @test maximum(abs, s3.state.V .- s2.state.V) < 1e-11 * scale
        @test maximum(abs, s3.state.W) < 1e-11 * scale
        @test maximum(abs, s3.state.P .- s2.state.P) < 1e-10 * (1 + maximum(abs, s2.state.P))
        @test maximum(abs, s3.u_cl .- s2.u_cl) < 1e-11 * scale && s3.yu == s2.yu
        @test s3.divmax < 1e-11 * scale * d3.Kx * 10
    end
end

# The velocity at order p + 1 and the pressure, of degree p - 1, at order p at least: across periodic
# sides at p = 2 (observed 2.98 and 2.36), and at p = 3 between walls (3.30 and 3.65) and on clustered
# elements of a box (3.63 and 3.55).
@testset "the DGSEM in 3D is of order p + 1" begin
    c = ClusteredSpacing(0.7)
    walls = ManufacturedSolution3D(Re = 10.0, transient = true)
    box = ManufacturedSolution3D(Re = 10.0, transient = true, Lx = 1.5, Lz = 0.75)
    for (pb, p, spacing, Ks, least) in ((BeltramiFlow(Re = 1.0), 2, UniformSpacing(), (4, 8), 2.8), (walls, 3, UniformSpacing(), (3, 6), 3.1),
                                        (box, 3, c, (3, 6), 3.1))
        r = mms_convergence(K -> DGSEM(K, p; x = spacing, y = spacing, z = spacing), Ks; pb, tend = 0.2)
        @test r.order_u[1] > least && r.order_p[1] > p
    end
end

@testset "a step of the DGSEM in 3D allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = SCFD.initial_state(d, pb), SCFD.workspace(d, pb, ts)
        tw = SCFD.TimeWorkspace(SCFD.velocity(st), SCFD.scalar_fields(st), nothing)
        SCFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        SCFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
        return @allocated SCFD.advance!(st, tw, ws, d, pb, ts, 3, 2e-3, 1e-3)
    end
    for ts in (Euler(), AB2(), RK3(), RK3CN()), pb in (LidDrivenCavity3D(), BeltramiFlow())
        @test step_allocs(pb, DGSEM(3, 2, 2, 3), ts) == 0
    end
end
