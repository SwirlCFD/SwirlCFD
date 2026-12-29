# Phase fields on the DGSEM (src/dgsem/phase_field.jl): the Cahn–Hilliard terms and their implicit
# solve; a drop at rest staying at rest, in one fluid and in another; a capillary wave and the
# Rayleigh–Taylor instability against MAC2's; the order p + 1 on the manufactured phase field, with one
# fluid and with two; steps that allocate nothing.

@testset "the DGSEM's Cahn–Hilliard terms" begin
    # φ = cos(πx) cos(2πy), whose derivative and that of ∇²φ across the unit square's walls vanish
    pb = StaticDrop(width = 0.1, mobility = 0.01)
    s, ch = pb.scalars.φ, pb.scalars.φ.cahn_hilliard
    Mλ = ch.mobility * SCFD.mixing_energy(ch)
    for d in (DGSEM(4, 6), DGSEM(20, 2, 4))                       # and on a long line (long_lines.jl)
        st, ws = SCFD.initial_state(d, pb), SCFD.workspace(d, pb, RK3CN())
        x, y, φ = st.mesh.x, st.mesh.y, st.C.φ
        w(C) = sum(x.ω[I] * y.ω[J] * C[I, J] for I in 1:x.N, J in 1:y.N)
        for J in 1:y.N, I in 1:x.N
            φ[I, J] = cospi(x.x[I]) * cospi(2y.x[J])
        end
        N, B = (; φ = zero(φ)), (; φ = zero(φ))
        q = SCFD.phase_field_terms!(N, B, d, ws, st, pb, 0.0)
        @test q.φ ≈ 3Mλ / ch.width^2 * maximum(abs2, φ)
        # L²φ is accurate in the mean, not at the nodes on a face: its Rayleigh quotient is (5π²)²
        @test w(φ .* B.φ) / w(φ .* φ) ≈ (5π^2)^2 rtol = 1e-3
        @test abs(w(N.φ)) < 1e-9 && abs(w(B.φ)) < 1e-6            # nothing flows through the walls
        # the implicit solve inverts I - h(a - Mλ/ε²) L + h Mλ L², and keeps φ's integral
        h, a, L = 1e-3, 0.02, zero(φ)
        φ0 = copy(φ) .+ 0.1
        copyto!(φ, φ0)
        SCFD.implicit_phase_field!(d, ws, st, h, (; φ = a), pb, 0.0)
        SCFD.phase_field_terms!(N, B, d, ws, st, pb, 0.0)
        SCFD.scalar_laplacian!(L, φ, st.cs.φ)
        @test φ .- h * (a - Mλ / ch.width^2) .* L .+ h * Mλ .* B.φ ≈ φ0 rtol = 1e-8
        @test w(φ) ≈ w(φ0) rtol = 1e-10
    end
end

# At rest μ is uniform, and the force ∇(μφ) - φ∇μ then the gradient of a pressure, μφ at the
# pressure's degree.
@testset "a drop at rest on the DGSEM stays at rest" begin
    fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.5, 0.05))
    for (periodic, fluids) in ((false, nothing), (true, fluids))
        pb, d = StaticDrop(; width = 0.06, mobility = 0.03, periodic, fluids), DGSEM(5, 4)
        s = simulate(pb, d, RK3CN(); dt = 2e-3, tol = 1e-8)
        st, m = s.state, s.state.mesh
        μ, φ, φ0 = chemical_potential(st, pb, :φ), st.C.φ, SCFD.initial_state(d, pb).C.φ
        @test s.residual <= 1e-8 && maximum(μ) - minimum(μ) < 1e-7
        @test max(maximum(abs, st.U), maximum(abs, st.V)) < 1e-9
        @test abs(m.x.ω' * (φ .- φ0) * m.y.ω) < 1e-9
        P = st.P .- μ[1] .* SCFD.to_pressure_nodes!(zero(st.P), φ, m, zeros(m.x.Np, m.y.N))
        @test maximum(P) - minimum(P) < 1e-7
        # the pressure's jump, twice μ, is Laplace's σ/R but for the interface's width
        @test 2μ[1] ≈ 1 / 0.25 rtol = 0.12
    end
    @test_throws ArgumentError chemical_potential(SCFD.initial_state(DGSEM(2, 2), DifferentiallyHeatedCavity()),
                                                  DifferentiallyHeatedCavity(), :T)
end

# The amplitude of the first mode along x, 1 at x = 0, from the mean of φ over y.
wave_amplitude(φ, m) = sum(m.x.ω[I] * m.y.ω[J] * φ[I, J] * cospi(2m.x.x[I]) for I in 1:m.x.N, J in 1:m.y.N)
@testset "a capillary wave and the Rayleigh–Taylor instability on the DGSEM" begin
    pb, d = CapillaryWave(width = 2 / 32), DGSEM(6, 18, 4)
    ratio(s) = wave_amplitude(s.state.C.φ, s.state.mesh) / wave_amplitude(SCFD.initial_state(d, pb).C.φ, s.state.mesh)
    s = simulate(pb, d, RK3CN(); tend = 0.05)
    @test ratio(s) ≈ 0.905 atol = 0.01                           # MAC2 0.90 on 32 × 96 cells
    @test s.divmax < 1e-10
    pb, d = RayleighTaylor(width = 2 / 32), DGSEM(6, 24, 4)
    s = simulate(pb, d, RK3CN(); tend = 0.4)
    @test ratio(s) ≈ 1.15 atol = 0.02                            # MAC2 1.15 on 32 × 128
    @test s.divmax < 1e-10
end

@testset "the DGSEM is of order p + 1 with a phase field" begin
    fluids = TwoFluids(densities = (3.0, 1.0), viscosities = (0.03, 0.02))
    for fluids in (nothing, fluids)
        pb = manufactured_phase_field(ManufacturedSolution(); fluids)
        r = mms_convergence(K -> DGSEM(K, 3), (4, 8); pb, tend = 0.1, dt = 0.1 / 200)
        # observed to t = 0.2: u 4.31 and 4.44, p 4.77 and 4.69, φ 5.87 and 5.86
        @test r.order_u[1] > 3.8 && r.order_p[1] > 3.8 && r.order_c.φ[1] > 3.8
    end
end

@testset "a step of the DGSEM with a phase field allocates nothing" begin
    function step_allocs(pb, d, ts)
        st, ws = SCFD.initial_state(d, pb), SCFD.workspace(d, pb, ts)
        tw = SCFD.TimeWorkspace(SCFD.velocity(st), SCFD.scalar_fields(st), SCFD.pressure(st))
        SCFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-4)
        return @allocated SCFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-4, 1e-4)
    end
    fluids = TwoFluids(densities = (10.0, 1.0), viscosities = (0.5, 0.05))
    for fluids in (nothing, fluids), ts in (RK3CN(), AB2())
        @test step_allocs(StaticDrop(; width = 0.1, fluids), DGSEM(3, 2, 3), ts) == 0
    end
end

@testset "a phase field's default step on the DGSEM" begin
    # the capillary waves' limit on p + 1 nodes an element, and the φ³ term's with the explicit schemes
    pb = StaticDrop(width = 0.02, mobility = 0.1, viscosity = 0.1)
    ch = pb.scalars.φ.cahn_hilliard
    k = π * 10 * 4
    @test SCFD.stable_dt(DGSEM(10, 3), pb, RK3CN()) ≈ sqrt(3) / sqrt(k^3 / 2)
    @test SCFD.stable_dt(DGSEM(10, 3), pb, RK3()) <= 0.5 * 0.4 * ch.width^4 / (2ch.mobility * SCFD.mixing_energy(ch))
end
