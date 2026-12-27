# The DGSEM's long lines (src/dgsem/long_lines.jl), against the full matrices they stand for: the
# operators' bands, the solves that eliminate along the line, and steps on long meshes. The lines
# and their ends are test_dgsem.jl's.
const LONG = ICFD.LONG_LINE + 1

# The faces of K elements on [0, L], narrower toward the ends, the widest 3 times the narrowest.
long_faces(K, L) = [L * (s - 0.08 * sinpi(2s)) for s in range(0, 1, K + 1)]

rel(a, b) = maximum(abs, a - b) / maximum(abs, b)

@testset "the operators' bands on long lines" begin
    for p in (1, 2, 4), ends in DG_ENDS, l in (dg_line(LONG, p, 3.0, ends), dg_line(long_faces(LONG, 3.0), p, ends))
        for M in (l.Π, l.R, l.G, l.Dv, l.Dc, l.Lv)
            @test ICFD.is_long(M) && size(M.B, 1) <= 2 * (p + 1) + 1
            @test isempty(M.corners) || ends[1] === :periodic
            U, A = randn(size(M, 2), 4), randn(size(M, 1), 4)
            @test rel(ICFD.along_x!(copy(A), M, U), M.M * U) < 1e-13
            @test rel(ICFD.along_x!(copy(A), M, U, -0.7, 1.0), A - 0.7 * M.M * U) < 1e-13
            @test rel(ICFD.along_y!(copy(A'), U', M), (M.M * U)') < 1e-13
            @test rel(ICFD.along_y!(copy(A'), U', M, -0.7, 1.0), (A - 0.7 * M.M * U)') < 1e-13
        end
        @test !isempty(l.Lv.corners) == (ends[1] === :periodic)
    end
    @test !ICFD.is_long(dg_line(ICFD.LONG_LINE, 3).Lv)          # BLAS's products on fewer elements
end

# The solvers of two lines, a along x and b along y.
viscous_solver(a, b) = ICFD.LineSolver(ICFD.viscous_line(a), ICFD.viscous_line(b))
pressure_solver(a, b) = ICFD.LineSolver(ICFD.pressure_line(a), ICFD.pressure_line(b))

@testset "solves that eliminate along a long line" begin
    for p in (1, 2, 4), ends in DG_ENDS, across in DG_ENDS
        ends[1] === :periodic && continue
        l, s = dg_line(long_faces(LONG, 3.0), p, ends), dg_line(3, p, 1.0, across)
        for (a, b) in ((l, s), (s, l))
            fd = viscous_solver(a, b)
            @test fd.along == (a === l ? 1 : 2)
            R = randn(a.N, b.N)
            for c in (1e-6, 1e-3, 0.1, 1e-3, 2.0, 1e-6)          # more values than it keeps factors of
                X = ICFD.solve_helmholtz!(zero(R), R, fd, c)
                @test rel(X, ICFD.solve_helmholtz!(zero(R), R, fd.fd, c)) < 1e-9
                @test rel(X - c * (a.Lv.M * X + X * b.Lv.M'), R) < 1e-9
            end
            # L X = R but for R's part along the constants, where they are L's null space
            fd, R = pressure_solver(a, b), randn(a.Np, b.Np)
            X = ICFD.solve_poisson!(zero(R), R, fd)
            singular = !(:neumann in ends || :neumann in across)
            W = a.ωp .* b.ωp'
            singular && (R = R .- sum(W .* R) / sum(W))
            @test rel(a.Dv.M * (a.G.M * X) + (X * b.G.M') * b.Dv.M', R) < 1e-8
            singular && @test abs(sum(W .* X)) < 1e-10 * sum(W) * maximum(abs, X)
            @test rel(X, ICFD.solve_poisson!(zero(R), R, fd.fd)) < 1e-9
        end
    end
    # both long: the longer is eliminated; a long periodic line is not
    a, b, c = dg_line(LONG, 1), dg_line(LONG + 1, 1), dg_line(LONG + 2, 1, 1.0, (:periodic, :periodic))
    @test viscous_solver(a, b).along == 2 && viscous_solver(b, a).along == 1
    @test viscous_solver(a, c).along == 1 && viscous_solver(c, dg_line(2, 1)).along == 0
end

@testset "the DGSEM on long meshes" begin
    # the exact channel flow, through an inflow and an outflow, stays exact to rounding
    r = simulate(PoiseuilleFlow(periodic = false), DGSEM(LONG, 2, 3), RK3CN(); tend = 0.02, dt = 0.002)
    @test ICFD.velocity_error(DGSEM(LONG, 2, 3), r.state, PoiseuilleFlow(periodic = false), 0.02) < 1e-12
    # long along x or along y, the manufactured flow is resolved alike, and divergence-free
    for ts in (RK3CN(), RK3())
        e = map(((4.0, 1.0, DGSEM(LONG, 4, 3)), (1.0, 4.0, DGSEM(4, LONG, 3)))) do (Lx, Ly, d)
            pb = ManufacturedSolution(; generic = true, Lx, Ly)
            r = simulate(pb, d, ts; tend = 0.05)
            @test r.divmax < 1e-9
            ICFD.velocity_error(d, r.state, pb, 0.05)
        end
        @test all(<(0.19), e)                                    # 0.177 and 0.182, as by the full matrices
    end
    function step_allocs(pb, d, ts)
        st, ws = ICFD.initial_state(d, pb), ICFD.workspace(d, pb, ts)
        tw = ICFD.TimeWorkspace(ICFD.velocity(st))
        ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, 1e-3)
        return @allocated ICFD.advance!(st, tw, ws, d, pb, ts, 2, 1e-3, 1e-3)
    end
    lid = LidDrivenCavity(Re = 100.0, Lx = 4.0)
    for (pb, d) in ((lid, DGSEM(LONG, 2, 2)), (LidDrivenCavity(Re = 100.0, Ly = 4.0), DGSEM(2, LONG, 2)),
                    (TaylorGreenVortex(periodic = true), DGSEM(LONG, 2, 2))), ts in (RK3CN(), RK3())
        @test step_allocs(pb, d, ts) == 0
    end
end
