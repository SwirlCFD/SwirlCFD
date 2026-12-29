# The Newton–Krylov steady solver and the least stable modes (steady.jl): the steady states against
# those simulate settles into, for every discretization and with scalars, bodies, an outflow and in
# 3D; a steady flow that is unstable, which simulate would leave; and the modes against known rates.
const E = SwirlCFD
const CENTRED = p -> p .- sum(p) / length(p)

# The largest difference of two runs' velocities, and of their pressures less their means.
function apart(a, b)
    u = maximum(maximum(abs, A .- B) for (A, B) in zip(E.velocity(a.state), E.velocity(b.state)))
    return u, maximum(abs, CENTRED(E.pressure(a.state)) .- CENTRED(E.pressure(b.state)))
end

@testset "GMRES" begin
    A = [4.0 1 0 2; -1 3 1 0; 0 2 5 1; 1 0 -2 6]
    b = [1.0, -2, 3, 0.5]
    z = zeros(4)
    @test E.gmres!(z, (w, v) -> E.mul!(w, A, v), b, zeros(4, 5), 1e-13)
    @test A * z ≈ b
    @test !E.gmres!(z, (w, v) -> E.mul!(w, A, v), b, zeros(4, 3), 1e-13)      # two vectors only: the least residual there
    K = [b A * b]
    @test z ≈ K * ((A * K) \ b)
    E.gmres!(z, (w, v) -> E.mul!(w, A, v), zeros(4), zeros(4, 5), 1e-13)
    @test iszero(z)
end

@testset "the steady states are those of the time schemes" begin
    @testset "$(nameof(typeof(d)))" for d in (MAC2(16), MAC2(16; scheme = VanLeer(), x = ClusteredSpacing(1.5)), MAC4(16), DGSEM(3, 4))
        pb = LidDrivenCavity(Re = 100.0)
        a = steady_state(pb, d)
        b = simulate(pb, d, RK3CN(); tol = 1e-9)
        @test a.residual <= 1e-9 && a.divmax < 1e-10
        eu, ep = apart(a, b)
        @test eu < 1e-8 && ep < 1e-7
        @test a.steps < 3b.iters / 3
        c = steady_state(pb, d; from = a.state)                             # already there
        @test c.iters == 0 && first(apart(a, c)) < 1e-14
    end
    @testset "a scalar and its buoyancy" begin
        pb = DifferentiallyHeatedCavity(Ra = 1e4)
        a, b = steady_state(pb, MAC2(16)), simulate(pb, MAC2(16), RK3CN(); tol = 1e-9)
        eu, ep = apart(a, b)
        @test a.residual <= 1e-9 && eu < 1e-7 && ep < 1e-7
        @test maximum(abs, a.state.C.T .- b.state.C.T) < 1e-7
    end
    @testset "an outflow" begin
        pb = BackwardFacingStep(Re = 200.0, L = 10.0)
        a, b = steady_state(pb, MAC2(80, 8)), simulate(pb, MAC2(80, 8), RK3CN(); tol = 1e-9)
        @test a.residual <= 1e-9 && first(apart(a, b)) < 1e-6
    end
    @testset "an immersed body" begin
        pb = CylinderInChannel(case = 1)
        d = MAC2(176, 32)
        a, b = steady_state(pb, d), simulate(pb, d, RK3CN(); tol = 1e-8)
        @test a.residual <= 1e-9 && first(apart(a, b)) < 1e-6
    end
    @testset "in 3D, $(nameof(typeof(d)))" for d in (MAC2(8), DGSEM(2, 2, 2, 4))
        pb = LidDrivenCavity3D(Re = 100.0)
        a, b = steady_state(pb, d), simulate(pb, d, RK3CN(); tol = 1e-9)
        @test a.residual <= 1e-9 && first(apart(a, b)) < 1e-7
    end
end

@testset "an unstable steady state" begin
    # On a 2:1 rectangle the steady manufactured flow is linearly unstable from Re ≈ 40 on
    # (SwirlCFD-Verification's convergence/mms_stability.jl, from the dense linearized operator), so that a run in time leaves it.
    ns = (16, 32)
    errs = map(ns) do n
        pb, d = ManufacturedSolution(Re = 60.0, Lx = 2.0), MAC2(2n, n)
        s = steady_state(pb, d)
        @test s.residual <= 1e-9
        n == 32 && @test real(leading_modes(pb, d, s.state; nev = 1).values[1]) > 0
        E.velocity_error(d, s.state, pb, 0.0)
    end
    @test 1.8 < log2(errs[1] / errs[2]) < 2.3
end

# A square of fluid at rest within walls at rest.
struct StillSquare <: Problem end
E.viscosity(::StillSquare) = 1.0
E.velocity_scale(::StillSquare) = 1.0
E.lid_speed(::StillSquare, t) = 0.0

# The cavity started from another run's velocity.
struct Restart{S} <: Problem
    pb::LidDrivenCavity
    st::S
end
E.viscosity(p::Restart) = E.viscosity(p.pb)
E.velocity_scale(p::Restart) = E.velocity_scale(p.pb)
E.lid_speed(p::Restart, t) = E.lid_speed(p.pb, t)
E.has_initial_velocity(::Restart) = true
function E.initial_velocity(p::Restart, x, y)
    n = size(p.st.U, 1) - 1
    i, j = round(Int, x * n), round(Int, y * n)                            # the face's own indices
    return p.st.U[min(i + 1, n + 1), clamp(ceil(Int, y * n) + 1, 1, n + 2)], p.st.V[clamp(ceil(Int, x * n) + 1, 1, n + 2), min(j + 1, n + 1)]
end

@testset "the least stable modes" begin
    @testset "a fluid at rest" begin
        # the slowest Stokes mode, whose rates on these cells are the dense operator's
        # (SwirlCFD-Verification's convergence/stokes_eigenvalue.jl; the square's own is 52.3447, ν = 1)
        rate(n) = -leading_modes(StillSquare(), MAC2(n), E.initial_state(MAC2(n), StillSquare()); nev = 1, dt = 2e-4).values[1]
        r = rate.((16, 32))
        @test maximum(abs ∘ imag, r) < 1e-4
        @test real(r[1]) ≈ 51.62 atol = 6e-3
        @test real(r[2]) ≈ 52.16 atol = 6e-3
    end
    @testset "an unstable flow" begin
        # the leading modes of the dense linearized operator (SwirlCFD-Verification's convergence/mms_stability.jl's, about this
        # discrete steady state rather than the exact solution)
        pb, d = ManufacturedSolution(Re = 60.0, Lx = 2.0), MAC2(32, 16)
        m = leading_modes(pb, d, steady_state(pb, d; tol = 1e-11).state; nev = 3, dt = 0.005)
        @test maximum(abs, m.values .- [0.3624020, -0.8526779, -1.8255376 + 3.8339388im]) < 5e-5
    end
    @testset "the onset of convection" begin
        # the critical mode's rates on 32 × 16 cells, from runs in time (SwirlCFD-Verification's validation/rayleigh_benard)
        for (Ra, σ) in ((1600.0, -0.015051), (1700.0, 0.005046), (1800.0, 0.023464))
            pb, d = RayleighBenard(; Ra, L = 2π / 3.117, periodic = true, perturbation = 0.0), MAC2(32, 16)
            m = leading_modes(pb, d, steady_state(pb, d).state; nev = 1)
            @test real(m.values[1]) ≈ σ atol = 2e-6
            @test abs(imag(m.values[1])) < 1e-6
        end
    end
    @testset "a cavity's modes" begin
        pb, d = LidDrivenCavity(Re = 400.0), MAC2(16)
        s = steady_state(pb, d; tol = 1e-11)
        m = leading_modes(pb, d, s.state; nev = 4)
        @test length(m.values) == length(m.modes) == 4 && issorted(real.(m.values); rev = true) && all(imag.(m.values) .>= 0)
        @test all(<=(1e-6), m.residuals)
        # an interval longer than a mode's half period cannot tell its frequency by itself
        l = leading_modes(pb, d, s.state; nev = 4, interval = 10.0, krylov = 60)
        @test maximum(imag, m.values) * 10 > 2π
        @test maximum(abs, l.values .- m.values) < 1e-4
        # a disturbance along a mode moves by e^{λt} in a run in time: its real part a and imaginary
        # part b, less ghosts, to e^{σt}(a cos ωt - b sin ωt)
        λ, n = m.values[argmax(imag.(m.values))], 25
        U = m.modes[argmax(imag.(m.values))].velocity[1]
        run(st) = simulate(Restart(pb, st), d, RK3CN(); dt = 0.04, tend = 0.04n).state.U
        moved(A) = (st = deepcopy(s.state); st.U .+= 1e-5 .* A[1]; st.V .+= 1e-5 .* A[2]; run(st))
        W = m.modes[argmax(imag.(m.values))].velocity
        δ = (moved(real.(W)) .- run(s.state)) ./ 1e-5
        @test maximum(abs, (δ .- real.(exp(λ * 0.04n) .* U))[2:16, 2:17]) < 2e-3 * maximum(abs, U)
    end
    @testset "with three discretizations" begin
        pb = LidDrivenCavity(Re = 100.0)
        ls = [leading_modes(pb, d, steady_state(pb, d).state; nev = 1).values[1] for d in (MAC2(32), MAC4(32), DGSEM(4, 5))]
        @test abs(ls[2] - ls[3]) < 2e-3 && abs(ls[1] - ls[3]) < 2e-2
    end
end

@testset "what they refuse" begin
    pb, d = LidDrivenCavity(Re = 100.0), MAC2(16)
    s = @test_logs (:warn, r"residual is .* after 1 iterations") steady_state(pb, d; maxit = 1)
    @test s.iters == 1 && s.residual > 1e-9
    @test_logs (:warn, r"ran out of its 5 vectors") steady_state(pb, d; maxit = 2, krylov = 5)
    @test_throws "same discretization" steady_state(pb, MAC2(8); from = s.state)
    @test_throws "nev" leading_modes(pb, d, s.state; nev = 0)
    @test_throws "interval" leading_modes(pb, d, s.state; interval = 0.0)
    @test_logs (:warn, r"residuals") leading_modes(pb, d, s.state; krylov = 3, interval = 0.05)
    @test_throws "solid blocks" steady_state(BackwardFacingStep(Re = 100.0, L = 10.0, inlet = 2.0), MAC2(96, 8))
    @test_throws "a turbulence model" steady_state(TurbulentChannel(), MAC2(4, 20))
    @test_throws "a variable viscosity" steady_state(WithViscosity(pb, PowerLaw(consistency = 0.01, index = 1.5)), d)
end
