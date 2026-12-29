# The models that resolve the viscous sublayer without damping functions (src/komega.jl,
# src/spalart_allmaras.jl, src/mac/wall_resolved.jl, src/mac/komega.jl, src/mac/spalart_allmaras.jl):
# Wilcox's k-ω, Menter's SST and Spalart–Allmaras. Their constants and point functions, the slope of
# Spalart–Allmaras's terms, their conditions, the wall distances and ω's wall values, manufactured
# solutions (second order in space), and steps that allocate nothing. The channel against the DNS is
# the example SwirlCFD-Verification's validation/turbulent_channel.

# Conditions of k and ω for a channel without the wall treatment.
function own_bcs_channel()
    P = Periodic()
    return (k = (south = Dirichlet(0.0), east = P, north = Dirichlet(0.0), west = P),
            ω = (south = Dirichlet(1e3), east = P, north = Dirichlet(1e3), west = P))
end

@testset "the k-ω models" begin
    m = KOmega()
    @test (m.βstar, m.β0, m.γ, m.σk, m.σω, m.σd0, m.Clim) == (0.09, 0.0708, 13 / 25, 0.6, 0.5, 0.125, 7 / 8)
    @test !m.production_limiter && m.wall_treatment && m.scheme isa VanLeer && SCFD.wall_β(m) == 0.0708
    s = KOmegaSST()
    @test (s.σk1, s.σω1, s.β1, s.σk2, s.σω2, s.β2, s.a1) == (0.85, 0.5, 0.075, 1.0, 0.856, 0.0828, 0.31)
    @test s.γ1 ≈ 0.5532 atol = 1e-4                                                 # βi/β* - σωi κ²/√β*
    @test s.γ2 ≈ 0.4404 atol = 1e-4
    @test s.production_limiter && s.wall_treatment && SCFD.wall_β(s) == 0.075
    @test SCFD.field_names(m) == SCFD.field_names(s) == (:k, :ω)
    for bad in ((; β0 = -1.0), (; Clim = 0.0), (; σd0 = -0.1), (; γ = Inf))
        @test_throws ArgumentError KOmega(; bad...)
    end
    @test_throws ArgumentError KOmegaSST(a1 = 0.0)
    @test s.limiter === :vorticity && SCFD.rebuild(KOmegaSST(limiter = :strain)).limiter === :strain
    @test_throws ArgumentError KOmegaSST(limiter = :stress)
    @test_throws ArgumentError KOmega(initial = (k = 1.0,))                         # ω's too
    # ν_t = k/ω̂, the stress limiter ω̂ = max(ω, Clim √(γ̇²/β*)); SST's a1 k/max(a1 ω, Ω F2)
    @test SCFD.eddy_viscosity(m, 2.0, 4.0, 0.0) == 0.5
    @test SCFD.eddy_viscosity(m, 2.0, 4.0, 0.09 * (8 / 0.875)^2) ≈ 0.25
    @test SCFD.eddy_viscosity(m, 0.0, 4.0, 1.0) == 0 && SCFD.eddy_viscosity(m, -1.0, 4.0, 1.0) == 0
    @test SCFD.eddy_viscosity(s, 2.0, 4.0, 0.0, 1.0) ≈ 0.5
    @test SCFD.eddy_viscosity(s, 2.0, 4.0, 10.0, 1.0) ≈ 0.062 && SCFD.eddy_viscosity(s, 2.0, 4.0, 10.0, 0.0) ≈ 0.5
    # F1 and F2: one at a wall, zero away from every wall
    @test SCFD.sst_F1(s, 1e-2, 10.0, 1e-4, 1e-5, 0.0) ≈ 1 && SCFD.sst_F2(s, 1e-2, 10.0, 1e-4, 1e-5) ≈ 1
    @test SCFD.sst_F1(s, 1e-2, 10.0, Inf, 1e-5, 0.0) == 0 && SCFD.sst_F2(s, 1e-2, 10.0, Inf, 1e-5) == 0
    @test 0 < SCFD.sst_F1(s, 1e-2, 10.0, 0.3, 1e-5, 0.0) < 1
    @test SCFD.blend(1.0, 2.0, 3.0) == 2 && SCFD.blend(0.0, 2.0, 3.0) == 3
end

@testset "Spalart–Allmaras" begin
    m = SpalartAllmaras()
    @test (m.cb1, m.σ, m.cb2, m.κ, m.cw2, m.cw3, m.cv1, m.ct3, m.ct4, m.c2, m.c3) ==
          (0.1355, 2 / 3, 0.622, 0.41, 0.3, 2.0, 7.1, 1.2, 0.5, 0.7, 0.9)
    @test m.cw1 ≈ 3.2391 atol = 1e-4
    @test SCFD.field_names(m) == (:ν̃,)
    @test_throws ArgumentError SpalartAllmaras(cv1 = -1.0)
    @test_throws ArgumentError SpalartAllmaras(ct3 = -1.0)
    @test SpalartAllmaras(ct3 = 0).ct3 == 0                                         # SA-noft2
    @test SCFD.sa_fv1(m, 7.1) ≈ 0.5 && SCFD.sa_fv2(m, 0.0) == 1 && SCFD.sa_ft2(m, 0.0) == 1.2
    @test SCFD.eddy_viscosity(m, 7.1e-3, 1e-3) ≈ 3.55e-3 && SCFD.eddy_viscosity(m, -1.0, 1e-3) == 0
    # S̃'s limiter: continuous where it starts, S̄ = -c2 Ω, and S̃ between 0.1Ω and 0.3Ω beyond
    @test SCFD.sa_S̃(m, 1.0, -0.7) ≈ 0.3
    @test SCFD.sa_S̃(m, 1.0, -0.7 - 1e-9) ≈ 0.3 atol = 1e-8
    @test all(S̄ -> 0.1 < SCFD.sa_S̃(m, 2.0, S̄) / 2 < 0.3, (-1.5, -10.0, -1e6))
    # fw = 1 at r = 1, and r is capped at 10, where S̃ vanishes too
    @test SCFD.sa_fw(m, 0.41^2 * 0.25, 1.0, 0.5) ≈ 1
    @test SCFD.sa_fw(m, 1.0, 1e-9, 1.0) == SCFD.sa_fw(m, 1.0, 0.0, 1.0) ≈ SCFD.sa_fw(m, 10.0, 1 / 0.41^2, 1.0)
    # in the log layer, ν̃ = κ y u_τ and Ω = u_τ/(κ y), the terms balance the diffusion's
    # (1 + cb2) κ² u_τ²/σ (cw1's definition) as χ grows
    for y in (0.1, 1.0)
        P, E = SCFD.sa_rates(m, 0.41y, 1 / (0.41y), y, 0.41y / 1e4)
        @test abs((P - E) * 0.41y + 1.622 * 0.41^2 / m.σ) < 1e-3                  # 1.5e-4 observed
    end
    # away from every wall only the production remains
    P, E = SCFD.sa_rates(m, 1e-2, 2.0, Inf, 1e-3)
    @test P ≈ m.cb1 * 2 && E == 0
    # the slope of the terms Q = (P - E) ν̃ through every function of ν̃ in them, against differences
    Q(ν̃, Ω, d, ν) = ((P, E) = SCFD.sa_rates(m, ν̃, Ω, d, ν); (P - E) * ν̃)
    ν = 1 / 392.24
    for χ in (1e-3, 0.5, 2.9, 20.0, 100.0), Ω in (0.0, 1.0, 400.0), d in (1e-3, 0.0178, 1.0, Inf)
        ν̃ = χ * ν
        δ = 1e-6 * ν̃
        @test SCFD.sa_slope(m, ν̃, Ω, d, ν) ≈ (Q(ν̃ + δ, Ω, d, ν) - Q(ν̃ - δ, Ω, d, ν)) / 2δ rtol = 1e-6 atol = 1e-9
    end
    # in the buffer layer the destruction grows so steeply that the slope is many times the rate
    P, E = SCFD.sa_rates(m, 2.9ν, 0.84 / ν, 7ν, ν)
    @test -SCFD.sa_slope(m, 2.9ν, 0.84 / ν, 7ν, ν) > 10E
end

@testset "the conditions of the k-ω models and Spalart–Allmaras" begin
    channel = SCFD.boundary_conditions(TurbulentChannel())
    for m in (KOmega(), KOmegaSST())
        b = SCFD.turbulence_bcs(m, channel)
        @test b.k.south == Dirichlet(0.0) && b.k.north == Dirichlet(0.0) && b.ω.south isa Neumann
        @test b.k.east isa Periodic && b.ω.west isa Periodic
    end
    b = SCFD.turbulence_bcs(SpalartAllmaras(), channel)
    @test b.ν̃.south == Dirichlet(0.0) && b.ν̃.east isa Periodic
    inflow = (south = NoSlip(), east = Outflow(), north = FreeSlip(), west = Inflow((y, t) -> (1.0, 0.0)))
    for m in (KOmega(), KOmegaSST(), SpalartAllmaras())
        @test occursin("an inflow needs", errmsg(() -> SCFD.turbulence_bcs(m, inflow)))
    end
    b = SCFD.turbulence_bcs(SpalartAllmaras(), merge(inflow, (west = Periodic(), east = Periodic())))
    @test b.ν̃.north isa Neumann                                                    # a free-slip wall
    @test occursin("without the wall treatment", errmsg(() -> SCFD.turbulence_bcs(KOmega(wall_treatment = false), channel)))
    own = own_bcs_channel()
    @test SCFD.turbulence_bcs(KOmega(wall_treatment = false, bcs = own), channel) === own
    # the initial fields: by default k₀ = 1.5 (0.05 U)² and the length 0.07ℓ, ℓ = 1 the channel's length
    pb = TurbulentChannel(model = KOmega())
    k, ω = SCFD.initial_turbulence(KOmega(), pb)
    k0 = 1.5 * (0.05 * SCFD.velocity_scale(pb))^2
    @test k(0.3, 0.4) ≈ k0 && ω(0.3, 0.4) ≈ sqrt(k0) / (0.09^0.25 * 0.07)
    (ν̃,) = SCFD.initial_turbulence(SpalartAllmaras(), pb)
    @test ν̃(0.3, 0.4) ≈ 0.09^0.25 * sqrt(k0) * 0.07                                # the k-ε models' ν_t
    k, ω = SCFD.initial_turbulence(KOmega(initial = (k = 2.0, ω = (x, y) -> x + y)), pb)
    @test k(0.3, 0.4) == 2 && ω(0.3, 0.4) ≈ 0.7
end

@testset "the wall distances and ω's wall values" begin
    g = SCFD.grid(MAC2(4, 8), TurbulentChannel())                       # [0, 4] x [0, 2], cells 0.25 high
    flow = SCFD.boundary_conditions(TurbulentChannel())
    d = SCFD.wall_distances(g, flow, nothing)
    y = [SCFD.cell_at(g.yaxis, j) for j in 2:9]
    @test all(d[i, j] ≈ min(y[j-1], 2 - y[j-1]) for i in 2:5, j in 2:9)
    dn = SCFD.wall_cell_distances(g, flow)
    @test all(==(0.125), dn[2:5, [2, 9]]) && all(isinf, dn[2:5, 3:8])
    # a solid block's sides are walls too: distance to the rectangle [0.5, 1] x [0.25, 0.5]
    pb = WithSolids(PoiseuilleFlow(periodic = false), SolidBlock((0.5, 1.0), (0.25, 0.5)))
    g = SCFD.grid(MAC2(16, 8), pb)                                       # [0, 2] x [0, 1], cells 0.125
    d = SCFD.wall_distances(g, SCFD.boundary_conditions(pb), nothing)
    @test d[5, 4] ≈ 0.0625 && d[5, 6] ≈ hypot(0.0625, 0.0625) && d[7, 7] ≈ 0.1875 && d[12, 2] ≈ 0.0625
    dn = SCFD.wall_cell_distances(g, SCFD.boundary_conditions(pb))
    @test dn[5, 4] == dn[10, 5] == dn[7, 6] == dn[7, 3] == 0.0625 && isinf(dn[5, 6]) && isinf(dn[7, 4])   # not in it
    # the problem's own distance, as a manufactured solution has
    @test SCFD.wall_distance(manufactured_turbulence(model = KOmega())) isa SCFD.ManufacturedDistance
    @test SCFD.wall_distance(manufactured_turbulence()) === nothing && SCFD.wall_distance(TurbulentChannel()) === nothing
    d = SCFD.wall_distances(SCFD.grid(MAC2(8), ManufacturedSolution()), SCFD.boundary_conditions(ManufacturedSolution()),
                            (x, y) -> x + 2y)
    @test d[3, 4] ≈ 0.1875 + 2 * 0.3125
    # ω's sublayer value at the cells next to the walls, 6ν/(β y_p²), and none without the treatment
    pb = TurbulentChannel(model = KOmega())
    g = SCFD.grid(MAC2(4, 8), pb)
    ν = SCFD.viscosity(pb)
    for m in (KOmega(), KOmegaSST())
        ωw = SCFD.wall_omega(g, m, flow, ν)
        @test all(≈(6ν / (SCFD.wall_β(m) * 0.125^2)), ωw[2:5, [2, 9]]) && all(iszero, ωw[2:5, 3:8])
    end
    @test all(iszero, SCFD.wall_omega(g, KOmega(wall_treatment = false, bcs = own_bcs_channel()), flow, ν))
    # and the state starts with them
    st = SCFD.initial_state(MAC2(4, 8), pb)
    @test st.T.ω[3, 2] ≈ 6ν / (0.0708 * 0.125^2) && st.T.k[3, 3] > 0
end

@testset "MAC4 refuses the k-ω models and Spalart–Allmaras" begin
    for m in (KOmega(), KOmegaSST(), SpalartAllmaras())
        pb = WithViscosity(LidDrivenCavity(Re = 1e4), m)
        @test occursin("does not support turbulence models", errmsg(() -> simulate(pb, MAC4(8), RK3CN(); maxit = 1)))
        for d in (MAC2(8), DGSEM(3, 3))
            s = simulate(pb, d, RK3CN(); maxit = 2)
            @test s.iters == 2 && all(isfinite, s.state.U)
        end
    end
    @test occursin("does not support turbulence models",
                   errmsg(() -> simulate(WithViscosity(LidDrivenCavity(), KEpsilon()), DGSEM(2, 2), RK3CN(); maxit = 1)))
end

@testset "MAC2 is second order with the k-ω models and Spalart–Allmaras" begin
    for model in (KOmega(), KOmegaSST())
        pb = manufactured_turbulence(; model)
        m = SCFD.viscosity_model(pb)
        @test !m.wall_treatment && m.bcs.k.south isa Dirichlet && m.bcs.ω.north isa Dirichlet && SCFD.has_exact_solution(pb)
        @test m.exact.k(0.3, 0.6, 0.0) > 0 && m.exact.ω(0.3, 0.6, 0.0) > 0
        r = mms_convergence(n -> MAC2(n), (16, 32, 64); pb, tend = 0.5)
        # observed for both: u 2.13, 1.97; p 2.06, 2.01; k 2.26, 2.04 and 2.09, 2.10; ω 1.74, 2.05 and 1.73, 2.07
        @test all(>(1.9), r.order_u) && all(>(1.95), r.order_p)
        @test all(>(2.0), r.order_t.k) && all(>(1.7), r.order_t.ω) && r.order_t.ω[end] > 2
    end
    pb = manufactured_turbulence(; model = SpalartAllmaras())
    m = SCFD.viscosity_model(pb)
    @test m.bcs.ν̃.east isa Dirichlet && m.exact.ν̃(0.3, 0.6, 0.0) > 0
    r = mms_convergence(n -> MAC2(n), (16, 32, 64); pb, tend = 0.5)
    # observed: u 1.59, 1.96; p 0.89, 1.82; ν̃ 2.34, 2.12 (and on 64 to 128 cells 2.00, 1.99 and 2.05)
    @test r.order_u[end] > 1.9 && r.order_p[end] > 1.75 && all(>(2.0), r.order_t.ν̃)
    @test_throws ArgumentError manufactured_turbulence(; model = KOmega(), k0 = -1.0)
    @test_throws ArgumentError manufactured_turbulence(manufactured_viscosity(ManufacturedSolution()); model = KOmega())
end

# The DGSEM's Spalart–Allmaras (src/dgsem/turbulence.jl).
@testset "Spalart–Allmaras below zero" begin
    m, ν = SpalartAllmaras(), 1e-3
    # above zero the model's own terms; below it they push ν̃ back up, and join them continuously
    for ν̃ in (1e-4, 5e-3), Ω in (1.0, 50.0)
        P, E = SCFD.sa_rates(m, ν̃, Ω, 0.1, ν)
        @test SCFD.sa_terms(m, ν̃, Ω, 0.1, ν)[1] == (P - E) * ν̃
        Q, A = SCFD.sa_terms(m, -ν̃, Ω, 0.1, ν)
        slope = (SCFD.sa_terms(m, -ν̃ + 1e-9, Ω, 0.1, ν)[1] - SCFD.sa_terms(m, -ν̃ - 1e-9, Ω, 0.1, ν)[1]) / 2e-9
        @test Q > 0 && A > 0
        @test A ≈ -slope rtol = 1e-5
        @test SCFD.sa_terms(SpalartAllmaras(ct3 = 0), -ν̃, Ω, 0.1, ν)[1] == Q
        @test SCFD.sa_diffusivity(m, -ν̃, ν) > 0 && SCFD.sa_diffusivity(m, ν̃, ν) == (ν + ν̃) / m.σ
    end
    for s in (1, -1)
        @test abs(SCFD.sa_terms(m, s * 1e-12, 5.0, 0.1, ν)[1]) < 1e-10
        @test SCFD.sa_diffusivity(m, s * 1e-12, ν) ≈ ν / m.σ
    end
end

@testset "the DGSEM's diffusion of a variable diffusivity" begin
    # with a constant one it is the scalar's SIPG Laplacian, under Dirichlet, Neumann and periodic
    # sides with data, on equal elements and on unequal ones
    sides = (south = Neumann((x, t) -> cos(x)), east = Dirichlet((y, t) -> y^2), north = Dirichlet((x, t) -> x),
             west = Neumann(0.7))
    walls = (south = Dirichlet((x, t) -> sinpi(2x)), east = Periodic(), north = Neumann((x, t) -> cospi(2x)), west = Periodic())
    for (flow, bcs) in ((LidDrivenCavity(), sides), (PoiseuilleFlow(L = 1.0, periodic = true), walls)),
        d in (DGSEM(3, 2, 3), DGSEM(3, 4, 4; x = ClusteredSpacing(1.2), y = ClusteredSpacing(1.5)))
        pb = WithScalars(flow, (; c = Scalar(diffusivity = 1.0, bcs = bcs, initial = (x, y) -> sin(3x + 1) * exp(y))))
        st = SCFD.initial_state(d, pb)
        SCFD.scalar_side_data!(st, SCFD.scalars(pb), 0.0)
        C, c = st.C.c, st.cs.c
        qx, qy, S, L = (similar(C) for _ in 1:4)
        SCFD.scalar_gradient!(qx, qy, C, c)
        SCFD.diffusion!(S, C, fill(0.3, size(C)), qx, qy, c)
        SCFD.scalar_laplacian!(L, C, c)
        @test maximum(abs, S - 0.3L) < 1e-11 * maximum(abs, L)
    end
end

@testset "the DGSEM is of order p + 1 with Spalart–Allmaras" begin
    pb = manufactured_turbulence(; model = SpalartAllmaras())
    r = mms_convergence(K -> DGSEM(K, 3), (4, 8, 16); pb, tend = 0.5)
    # observed: u 2.96, 4.78; p 3.96, 5.70; ν̃ 3.12, 4.25, and with p = 2 ν̃ 3.67, 2.83, with p = 4 4.20, 6.20
    @test r.order_u[end] > 4 && r.order_p[end] > 4 && r.order_t.ν̃[end] > 4
    # and with a buoyant scalar, which diffuses with κ + ν_t/σ_t
    b = Buoyancy(expansion = 2.0, gravity = (0.6, -0.8), reference = 0.3)
    pb = manufactured_turbulence(; model = SpalartAllmaras(), buoyancy = b)
    r = mms_convergence(K -> DGSEM(K, 3), (2, 4, 8); pb, tend = 0.5)
    @test r.order_u[end] > 3.7 && r.order_c.c[end] > 3.7 && r.order_t.ν̃[end] > 3.7
end

@testset "the DGSEM's turbulent channel" begin
    pb = TurbulentChannel(Re_τ = 180.0, L = 0.2, model = SpalartAllmaras())
    st = simulate(pb, DGSEM(1, 6, 4; y = ClusteredSpacing(2.0)), RK3CN(); tol = 1e-3).state
    ref = simulate(pb, MAC2(4, 128; y = ClusteredSpacing(2.5)), RK3CN(); tol = 1e-3).state
    # the wall's stress balances the body force, and the profile is MAC2's
    for side in (:south, :north)
        @test SCFD.wall_shear_stress(st, pb, side) ≈ ones(5) rtol = 2e-3
    end
    @test maximum(st.U) ≈ maximum(ref.U) rtol = 5e-3
    @test maximum(SCFD.eddy_viscosity(st, pb)) ≈ maximum(SCFD.eddy_viscosity(ref, pb)) rtol = 0.02
    @test_throws ArgumentError SCFD.wall_shear_stress(st, pb, :west)
    @test_throws ArgumentError SCFD.wall_shear_stress(st, pb, :top)
end

# The DGSEM's k-ω models (src/dgsem/komega.jl).
@testset "where the DGSEM holds ω" begin
    pb, d = WithViscosity(LidDrivenCavity(Re = 1e3), KOmega()), DGSEM(2, 3)
    mesh, flow, c = SCFD.mesh(d, pb), SCFD.boundary_conditions(pb), 6e-3 / 0.0708
    y, Lw = mesh.y.x[2:4], SCFD.held_omega(SCFD.mesh(d, pb), KOmega(), SCFD.boundary_conditions(pb), 1e-3)
    # next to the walls ω's sublayer value, on them the extrapolated one, elsewhere none
    @test all(≈(log(c / y[1]^2)), Lw[2, 3:end-2]) && all(≈(log(c / y[1]^2)), Lw[3:end-2, end-1])
    @test all(==(-Inf), Lw[3:end-2, 3:end-2]) && all(isfinite, Lw[[1, 2, end-1, end], :]) && all(isfinite, Lw[:, [1, 2, end-1, end]])
    wall = Lw[4, 1]
    @test evalpoly(0.0, Tuple([1.0 y[1] y[1]^2; 1.0 y[2] y[2]^2; 1.0 y[3] y[3]^2] \ log.(c ./ y .^ 2))) ≈ wall
    @test Lw[1, 1] == Lw[1, 2] == wall && Lw[2, 2] ≈ log(c / y[1]^2) && Lw ≈ reverse(Lw) && Lw ≈ Lw'       # the corners
    @test all(==(-Inf), SCFD.held_omega(mesh, KOmega(wall_treatment = false), flow, 1e-3))
    # and a run keeps it
    ω = simulate(pb, d, RK3CN(); maxit = 5).state.T.ω
    @test all(ω[I] ≈ exp(Lw[I]) for I in eachindex(ω) if isfinite(Lw[I])) && all(>(0), ω)
end

@testset "the DGSEM is of order p + 1 with the k-ω models" begin
    # with a buoyant scalar C₃ takes the walls' own velocity there (nodal_buoyancy_production!): with the
    # slip that the weak condition leaves, ω's order fell to 2.40 and then 1.87
    b = Buoyancy(expansion = 2.0, gravity = (0.6, -0.8), reference = 0.3)
    for (model, buoyancy) in ((KOmega(), nothing), (KOmegaSST(), b))
        r = mms_convergence(K -> DGSEM(K, 3), (4, 8); pb = manufactured_turbulence(; model, buoyancy), tend = 0.5)
        # observed: u 3.13 and 4.21; k 4.50 and 4.04; ω 4.64 and 3.98 (from K = 8 to 16 4.09 to 4.89)
        @test r.order_u[end] > 2.9 && r.order_t.k[end] > 3.9 && r.order_t.ω[end] > 3.8
    end
end

@testset "the DGSEM's turbulent channel with the k-ω models" begin
    for model in (KOmega(), KOmegaSST())
        pb = TurbulentChannel(; Re_τ = 180.0, L = 0.2, model)
        st = simulate(pb, DGSEM(1, 6, 4; y = ClusteredSpacing(2.0)), RK3CN(); tol = 1e-3).state
        ref = simulate(pb, MAC2(4, 128; y = ClusteredSpacing(2.5)), RK3CN(); tol = 1e-3).state
        for side in (:south, :north)
            @test wall_shear_stress(st, pb, side) ≈ ones(5) rtol = 2e-3
        end
        @test maximum(st.U) ≈ maximum(ref.U) rtol = 0.01                         # 17.885 for 17.832, 17.736 for 17.732
        @test maximum(st.T.k) ≈ maximum(ref.T.k) rtol = 0.05
        @test maximum(SCFD.eddy_viscosity(st, pb)) ≈ maximum(SCFD.eddy_viscosity(ref, pb)) rtol = 0.05
    end
end

# SST's ν_t limited by the vorticity or by the strain rate: the same in a parallel shear flow, not in
# a strained one without vorticity; and the flow through a square from an inflow (test_turbulence.jl)
# settles with the strain rate, where the vorticity's zero in its core keeps it unsteady.
@testset "SST's limiter by the vorticity or the strain rate" begin
    Ω, γ̇ = KOmegaSST(), KOmegaSST(limiter = :strain)
    d = MAC2(8)
    function νt(model, u, v)                                                     # with ω small: limited
        pb = WithViscosity(LidDrivenCavity(), SCFD.rebuild(model; initial = (k = 1.0, ω = 1e-3)))
        st = SCFD.initial_state(d, pb)
        g = st.grid
        for I in CartesianIndices(st.U); st.U[I] = u(SCFD.uface(g, Tuple(I)...)...); end
        for I in CartesianIndices(st.V); st.V[I] = v(SCFD.vface(g, Tuple(I)...)...); end
        return SCFD.eddy_viscosity(st, pb)[3:6, 3:6]
    end
    shear(m) = νt(m, (x, y) -> 5y, (x, y) -> 0.0)
    strain(m) = νt(m, (x, y) -> 5x, (x, y) -> -5y)                               # γ̇ = 10, Ω = 0
    @test shear(Ω) ≈ shear(γ̇) && maximum(shear(Ω)) < 0.1                         # a1 k/(5F2)
    @test all(>(100), strain(Ω)) && maximum(strain(γ̇)) < 0.1
    kin = 1.5 * 0.05^2
    N, Z = Neumann(), Dirichlet(0.0)
    bcs = (k = (south = Z, east = N, north = Z, west = Dirichlet(kin)),
           ω = (south = N, east = N, north = N, west = Dirichlet(kin / 0.1)))     # ν_t = 10ν
    s = simulate(WithViscosity(TurbulentInflow(), KOmegaSST(; bcs, limiter = :strain)), MAC2(32), RK3CN();
                 tol = 1e-6, maxit = 200)
    @test s.residual < 1e-6
end

@testset "a step with the k-ω models or Spalart–Allmaras allocates nothing" begin
    # The steps behind a function barrier, as simulate's time loop takes them: the workspace's type
    # depends on the value of d.psolver, which Julia 1.10 infers for these models' workspaces as
    # MACWorkspace{...} where S, and it would call the steps dynamically.
    function measure_step(st, tw, ws, d, pb, ts)
        SCFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        SCFD.advance_turbulence!(d, ws, st, pb, 1e-3, 1e-3)
        return (@allocated SCFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)) +
               (@allocated SCFD.advance_turbulence!(d, ws, st, pb, 2e-3, 1e-3))
    end
    function step_allocs(pb, d, ts)
        st, ws = SCFD.initial_state(d, pb), SCFD.workspace(d, pb, ts)
        return measure_step(st, SCFD.TimeWorkspace(SCFD.velocity(st), SCFD.scalar_fields(st)), ws, d, pb, ts)
    end
    for model in (KOmega(), KOmegaSST(), KOmegaSST(limiter = :strain), SpalartAllmaras())
        for (pb, d) in ((TurbulentChannel(; model), MAC2(4, 16; y = ClusteredSpacing(2.0))),
                        (manufactured_turbulence(; model), MAC2(8)),
                        (WithViscosity(LidDrivenCavity(Re = 1e4), model), MAC2(8)))
            for ts in (RK3CN(), AB2())
                @test step_allocs(pb, d, ts) == 0
            end
        end
        # nor does simulate's loop: more steps, the same bytes
        pb, d = TurbulentChannel(; model), MAC2(4, 16; y = ClusteredSpacing(2.0))
        bytes(n) = @allocated simulate(pb, d, RK3CN(); dt = 1e-3, tol = 0.0, maxit = n)
        bytes(5)
        @test bytes(10) == bytes(20)
    end
    # nor does a step of the DGSEM with them
    for model in (KOmega(), KOmegaSST(), SpalartAllmaras())
        heated = WithViscosity(DifferentiallyHeatedCavity(Ra = 1e5), model)
        for (pb, ts) in ((manufactured_turbulence(; model), RK3CN()), (heated, RK3CN()), (heated, AB2()))
            @test step_allocs(pb, DGSEM(2, 3, 3; y = ClusteredSpacing(1.2)), ts) == 0
        end
    end
end

# A diverging run stops with the time loop's message, not in the models' substeps: where their rate is
# not finite they take none, and where it would take more than MAX_SUBSTEPS they stop the run.
@testset "the substeps of a diverging run" begin
    @test SCFD.turbulence_substeps(0.0, 1e-3) == 1 && SCFD.turbulence_substeps(1e3, 1e-3) == 3
    @test SCFD.turbulence_substeps(NaN, 1e-3) == SCFD.turbulence_substeps(Inf, 1e-3) == 0
    @test SCFD.turbulence_substeps(0.4 * SCFD.MAX_SUBSTEPS, 1.0) == SCFD.MAX_SUBSTEPS
    @test occursin("use a smaller dt", errmsg(() -> SCFD.turbulence_substeps(0.5 * SCFD.MAX_SUBSTEPS, 1.0)))
    # each model, the velocity spoilt after the first step
    for model in (KEpsilon(), LaunderSharmaKEpsilon(), KOmega(), KOmegaSST(), SpalartAllmaras())
        message(u) = errmsg(() -> simulate(TurbulentChannel(; model), MAC2(4, 16), Euler(); dt = 1e-3, maxit = 3,
                                           callback = (st, t, it) -> (st.U .= u; nothing)))
        @test startswith(message(NaN), "simulation diverged at step 2 ")
        @test occursin(r"^simulation diverged: .* substeps .* use a smaller dt$", message(1e12))
    end
end

# In a laminar flow the models' turbulence decays at a constant rate for ever; the run still ends, with
# the flow without a model. The fields' changes are relative to their maxima, down to a floor.
@testset "a run whose turbulence decays away ends" begin
    @test SCFD.relative_change([2.0, 1.0], [2.0, 0.5], 1.0) == 0.25
    @test SCFD.relative_change([1e-9, 0.0], [2e-9, 0.0], 10.0) ≈ 1e-9 / 1e-5
    @test isnan(SCFD.relative_change([NaN, 1.0], [1.0, 1.0], 1.0))
    laminar = simulate(LidDrivenCavity(Re = 100), MAC2(16), RK3CN(); tol = 1e-6)
    for model in (LaunderSharmaKEpsilon(), ChienKEpsilon(), KOmega(), KOmegaSST(), SpalartAllmaras())
        s = simulate(WithViscosity(LidDrivenCavity(Re = 100), model), MAC2(16), RK3CN(); tol = 1e-6, maxit = 2000)
        @test s.residual < 1e-6 && s.iters < 2000
        @test maximum(abs, s.state.U .- laminar.state.U) < 1e-5
    end
end
