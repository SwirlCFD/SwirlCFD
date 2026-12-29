# Immersed bodies (src/bodies.jl, src/mac/bodies.jl): the bodies and the problems that carry them,
# MAC2's forcing points and the projection that holds them, and two exact solutions around a
# cylinder, at rest and turning, against which the velocity and the torque converge at second
# order. The steady state does not depend on the time scheme, and a step allocates nothing.
# Schäfer and Turek's cylinder in a channel is SwirlCFD-Verification's validation/cylinder_channel.

using Random
const SCFD = SwirlCFD

# A cylinder of radius R at (1/2, 1/2) in the unit box, turning at ω, the fluid far away turning
# rigidly at A: u_θ = A r + B/r with u_θ(R) = ωR, an exact steady solution of the Navier–Stokes
# equations at any viscosity (neither part has a viscous term), which the box's sides prescribe.
# The torque of the fluid on the cylinder is -4πνB (density 1).
struct TurningCylinder <: Problem
    A::Float64
    R::Float64
    ν::Float64
    ω::Float64
end
SCFD.domain(::TurningCylinder) = (1.0, 1.0)
SCFD.viscosity(pb::TurningCylinder) = pb.ν
SCFD.velocity_scale(pb::TurningCylinder) = 0.75 * abs(pb.A) + abs(pb.ω) * pb.R
SCFD.boundary_conditions(pb::TurningCylinder) =
    (south = SCFD.exact_inflow(pb, :south), east = SCFD.exact_inflow(pb, :east), north = SCFD.exact_inflow(pb, :north),
     west = SCFD.exact_inflow(pb, :west))
SCFD.has_exact_solution(::TurningCylinder) = true
SCFD.has_initial_velocity(::TurningCylinder) = true
SCFD.initial_velocity(pb::TurningCylinder, x, y) = SCFD.exact_solution(pb, x, y, 0.0)[1:2]
SCFD.bodies(pb::TurningCylinder) = (Cylinder((0.5, 0.5), pb.R; rotation = pb.ω),)
turning_B(pb) = (pb.ω - pb.A) * pb.R^2
function SCFD.exact_solution(pb::TurningCylinder, x, y, t)
    dx, dy = x - 0.5, y - 0.5
    r2 = dx^2 + dy^2
    r2 < pb.R^2 && return (0.0, 0.0, 0.0)
    B = turning_B(pb)
    w = pb.A + B / r2
    return (-w * dy, w * dx, pb.A^2 * r2 / 2 + pb.A * B * log(r2) - B^2 / (2 * r2))
end

# The largest velocity error outside the cylinder, and the torque on it from the bodies' forces.
function turning_errors(st, pb)
    g, bs = st.grid, bodies(pb)
    e = 0.0
    for j in 2:g.Ny+1, i in SCFD.u_unknowns(g)
        x, y = SCFD.uface(g, i, j)
        SCFD.inside_body(bs, x, y) || (e = max(e, abs(st.U[i, j] - SCFD.exact_solution(pb, x, y, 0.0)[1])))
    end
    for j in SCFD.v_unknowns(g), i in 2:g.Nx+1
        x, y = SCFD.vface(g, i, j)
        SCFD.inside_body(bs, x, y) || (e = max(e, abs(st.V[i, j] - SCFD.exact_solution(pb, x, y, 0.0)[2])))
    end
    B = st.B
    T = sum(k -> -B.F[k] * B.area[k] * (k <= B.nu ? -(B.y[k] - 0.5) : B.x[k] - 0.5), eachindex(B.F))
    return e, T
end

# What the forcing points' velocities miss of their constraints.
constraint_residual(A, st) =
    maximum(k -> abs(SCFD.constraint(k <= A.nu ? st.U : st.V, A.pts[k], A.stencil[k], A.w[k]) - A.g[k]), eachindex(A.pts))

@testset "immersed bodies and the problems that carry them" begin
    c = Cylinder((0.2, 0.3), 0.05)
    @test c.center === (0.2, 0.3) && c.radius === 0.05 && c.rotation === 0.0
    @test Cylinder((0, 0), 1; rotation = 2).rotation === 2.0
    for (center, r, ω) in (((0.0, 0.0), 0.0, 0.0), ((0.0, 0.0), -1.0, 0.0), ((0.0, NaN), 1.0, 0.0), ((0.0, 0.0), 1.0, Inf),
                           ((0.0, 0.0, 0.0), 1.0, 0.0))
        @test_throws ArgumentError Cylinder(center, r; rotation = ω)
    end
    @test SCFD.signed_distance(c, 0.2, 0.4) ≈ 0.05 && SCFD.signed_distance(c, 0.2, 0.3) == -0.05
    @test all(SCFD.closest_point(c, 0.3, 0.3) .≈ (0.25, 0.3, 1.0, 0.0))
    @test_throws ArgumentError SCFD.closest_point(c, 0.2, 0.3)
    @test all(SCFD.surface_velocity(Cylinder((1, 2), 1; rotation = 3), 1.0, 3.0, 0.0) .≈ (-3.0, 0.0))
    pb = PoiseuilleFlow(periodic = false)
    @test bodies(pb) == () && !SCFD.has_bodies(pb)
    w = WithBodies(pb, c)
    @test bodies(w) == (c,) && SCFD.has_bodies(w) && bodies(WithBodies(w, c)) == (c, c)
    @test_throws ArgumentError WithBodies(pb)
    @test SCFD.domain(w) == SCFD.domain(pb) && SCFD.viscosity(w) == SCFD.viscosity(pb) &&
          SCFD.boundary_conditions(w) == SCFD.boundary_conditions(pb)
    # the other features' wrappers keep the bodies
    @test bodies(WithViscosity(w, KEpsilon())) == (c,) && bodies(WithScalars(w, (; T = Scalar(diffusivity = 0.1, bcs = SCFD.all_sides(Neumann()))))) == (c,)
    @test bodies(WithSolids(w, SolidBlock((0, 1), (0, 0.5)))) == (c,) && solids(WithBodies(WithSolids(pb, SolidBlock((0, 1), (0, 0.5))), c)) != ()
    # Schäfer and Turek's three cases
    for (case, U) in ((1, 0.3), (2, 1.5), (3, 1.5))
        p = CylinderInChannel(; case)
        @test SCFD.domain(p) == (2.2, 0.41) && SCFD.viscosity(p) == 1e-3 && bodies(p) == (Cylinder((0.2, 0.2), 0.05),)
        inflow = SCFD.boundary_conditions(p).west.velocity
        @test inflow(0.205, case == 3 ? 4.0 : 1.0)[1] ≈ U && inflow(0.0, 4.0) == (0.0, 0.0)
        @test SCFD.boundary_conditions(p).east isa Outflow
    end
    @test SCFD.boundary_conditions(CylinderInChannel(case = 3)).west.velocity(0.205, 0.0)[1] == 0.0
    @test_throws ArgumentError CylinderInChannel(case = 4)
end

@testset "what MAC2 immerses bodies with, and the other discretizations refuse" begin
    pb = CylinderInChannel()
    for d in (MAC4(16), DGSEM(4, 2, 3))
        @test !SCFD.supports_bodies(d, pb) && SCFD.supports_bodies(d, PoiseuilleFlow())
        @test_throws ErrorException SCFD.check_bodies(d, pb)
    end
    @test SCFD.supports_bodies(MAC2(16), pb)
    tc = TurningCylinder(1.0, 0.2, 0.05, 2.0)
    for (p, d) in ((pb, MAC2(220, 40; x = ClusteredSpacing(1.0))), (tc, MAC2(32; psolver = :cg)),
                   (WithSolids(tc, SolidBlock((0.0, 0.25), (0.0, 0.125))), MAC2(32)),
                   (WithViscosity(pb, PowerLaw(consistency = 1e-3, index = 0.8, bounds = (0, 5))), MAC2(220, 40)),
                   (WithScalars(pb, (; T = Scalar(diffusivity = 1e-3, bcs = SCFD.all_sides(Neumann())))), MAC2(220, 40)),
                   (WithBodies(PoiseuilleFlow(periodic = false), Cylinder((0.5, 0.05), 0.04)), MAC2(32)),      # near a wall
                   (WithBodies(PoiseuilleFlow(periodic = false), Cylinder((0.4, 0.5), 0.1), Cylinder((0.62, 0.5), 0.1)), MAC2(32)))
        @test_throws ArgumentError SCFD.workspace(d, p, RK3())
    end
end

@testset "the projection holds the forcing points" begin
    for (pb, d) in ((CylinderInChannel(), MAC2(220, 40)), (TurningCylinder(1.0, 0.2, 0.05, 2.0), MAC2(32)),
                    (WithBodies(PoiseuilleFlow(periodic = false), Cylinder((0.3, 0.5), 0.12), Cylinder((0.7, 0.45), 0.1; rotation = 1.0)),
                     MAC2(48)))
        st, ws = SCFD.initial_state(d, pb), SCFD.workspace(d, pb, RK3())
        A, g = ws.bodies, st.grid
        # every forcing point lies outside the bodies with a neighbour inside
        for k in eachindex(A.pts)
            pos = k <= A.nu ? (i, j) -> SCFD.uface(g, i, j) : (i, j) -> SCFD.vface(g, i, j)
            i, j = A.pts[k][1], A.pts[k][2]
            @test !SCFD.inside_body(bodies(pb), pos(i, j)...) &&
                  any(((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1))) do (p, q); SCFD.inside_body(bodies(pb), pos(p, q)...) end
        end
        # a random field projected is solenoidal to rounding, and meets the constraints as nearly as
        # it can: a second projection changes nothing
        Random.seed!(1)
        st.U .= randn.(); st.V .= randn.()
        SCFD.apply_bc!(d, st, pb, 0.0)
        SCFD.project!(d, ws, st, 1e-2, pb, 0.0)
        D = zeros(g.Nx, g.Ny)
        SCFD.divergence!(D, st.U, st.V, g)
        @test maximum(abs, D) < 1e-11
        U, V = copy(st.U), copy(st.V)
        SCFD.project!(d, ws, st, 1e-2, pb, 0.0)
        @test maximum(abs, st.U .- U) < 1e-12 && maximum(abs, st.V .- V) < 1e-12 && maximum(abs, A.f) < 1e-10
    end
end

@testset "a cylinder at rest and turning: second order" begin
    for ω in (0.0, 2.0)
        pb = TurningCylinder(1.0, 0.2, 0.05, ω)
        Te = -4π * pb.ν * turning_B(pb)
        e = map((64, 128)) do N
            r = simulate(pb, MAC2(N), RK3CN(); tol = 1e-10, maxit = 20_000)
            @test r.residual < 1e-10 && r.divmax < 1e-12
            # the constraints met but for far less than the discretization's error
            @test constraint_residual(SCFD.workspace(MAC2(N), pb, RK3CN()).bodies, r.state) < 1e-6
            turning_errors(r.state, pb)
        end
        @test e[1][1] < 1.7e-3 && e[2][1] < 5.7e-4
        @test abs(e[1][2] / Te - 1) < 7.6e-3 && abs(e[2][2] / Te - 1) < 2.3e-3
        @test log2(abs(e[1][2] / Te - 1) / abs(e[2][2] / Te - 1)) > 1.7
    end
end

# Schäfer & Turek's case 1: C_D = 2F/(U²D) = 500F, with U = 0.2 and D = 0.1, 5.5795 by FEATFLOW and
# 5.844 here on 10 cells across the cylinder.
@testset "the force on a body" begin
    pb = CylinderInChannel(case = 1)
    s = simulate(pb, MAC2(220, 40), RK3CN(); tol = 1e-5)
    @test abs(500 * body_force(s.state, pb).x / 5.5795 - 1) < 0.05
    @test_throws ArgumentError body_force(s.state, pb, 2)
    @test_throws ArgumentError body_force(SCFD.initial_state(MAC2(8), LidDrivenCavity()), pb)
    # each body has its own force, in the order the problem lists them
    a, b = Cylinder((0.3, 0.5), 0.12), Cylinder((0.7, 0.45), 0.1; rotation = 2.0)
    pbs = [WithBodies(PoiseuilleFlow(periodic = false), c...) for c in ((a, b), (b, a))]
    ss = [simulate(pb, MAC2(48), RK3CN(); tend = 0.1) for pb in pbs]
    f, g = [[body_force(s.state, pb, n) for n in 1:2] for (s, pb) in zip(ss, pbs)]
    @test all(f[n].x > 0 && isapprox(collect(f[n]), collect(g[3-n]); rtol = 1e-8) for n in 1:2)
end

@testset "a steady state with bodies whatever the time scheme" begin
    pb = TurningCylinder(1.0, 0.2, 0.05, 2.0)
    rs = [simulate(pb, MAC2(32), ts; tol = 1e-11, maxit = 50_000) for ts in (RK3CN(), RK3(), AB2(), Euler())]
    for r in rs[2:end]
        @test maximum(abs, r.state.U .- rs[1].state.U) < 1e-8 && maximum(abs, r.state.B.F .- rs[1].state.B.F) < 1e-6
    end
end

@testset "a MAC2 step with immersed bodies allocates nothing" begin
    function measure_step(st, tw, ws, d, pb, ts)
        SCFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        return @allocated SCFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
    end
    function step_allocs(pb, d, ts)
        st, ws = SCFD.initial_state(d, pb), SCFD.workspace(d, pb, ts)
        return measure_step(st, SCFD.TimeWorkspace(SCFD.velocity(st), SCFD.scalar_fields(st)), ws, d, pb, ts)
    end
    for ts in (Euler(), AB2(), RK3(), RK3CN())
        @test step_allocs(CylinderInChannel(case = 3), MAC2(220, 40), ts) == 0
    end
end
