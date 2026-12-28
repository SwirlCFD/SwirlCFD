@testset "face reconstruction" begin
    @test IncompressibleCFD.face(Central(), 1.0, 3.0,  5.0) == 2.0
    @test IncompressibleCFD.face(Blend(1.0), 1.0, 3.0,  1.0) == 1.0   # upwind side is low side
    @test IncompressibleCFD.face(Blend(1.0), 1.0, 3.0, -1.0) == 3.0   # upwind side is high side
    @test IncompressibleCFD.face(Blend(0.0), 1.0, 3.0,  1.0) == 2.0   # γ = 0 is central
end

@testset "uniform flow has zero convection" begin
    g = Grid(8)
    U = ones(9, 10); V = zeros(10, 9)
    Cu = zero(U); Cv = zero(V)
    IncompressibleCFD.convection!(Cu, Cv, U, V, g, Central())
    @test maximum(abs, Cu) == 0.0
    @test maximum(abs, Cv) == 0.0
end

@testset "slope limiters satisfy the TVD constraints" begin
    for L in (VanLeer(), Koren(), Minmod(), Superbee(), MC())
        @test IncompressibleCFD.limiter(L, 1.0) ≈ 1.0            # 2nd order in smooth flow
        @test IncompressibleCFD.limiter(L, -1.0) == 0.0          # no new extrema
        @test IncompressibleCFD.limiter(L, 0.0) == 0.0
        for r in (0.1, 0.5, 1.0, 2.0, 5.0)
            ψ = IncompressibleCFD.limiter(L, r)
            @test 0.0 <= ψ <= min(2r, 2.0) + 1e-12      # inside the TVD region
        end
    end
end

# The constraints above admit every limiter, so pin each one's own curve (Sweby's diagram) at two
# slope ratios: a limiter swapped for another, or mistyped, then fails.
@testset "each limiter's formula" begin
    for (L, ψhalf, ψ3) in ((VanLeer(), 2 / 3, 1.5),       # 2r / (1 + r)
                           (Minmod(), 0.5, 1.0),          # min(r, 1)
                           (Koren(), 2 / 3, 2.0),         # min(2r, (1 + 2r) / 3, 2)
                           (Superbee(), 1.0, 2.0),        # max(min(2r, 1), min(r, 2))
                           (MC(), 0.75, 2.0))             # min(2r, (1 + r) / 2, 2)
        @test IncompressibleCFD.limiter(L, 0.5) ≈ ψhalf
        @test IncompressibleCFD.limiter(L, 3.0) ≈ ψ3
    end
end

@testset "facelim: central when smooth, upwind at extrema, the side's value on a side" begin
    s = VanLeer()
    @test IncompressibleCFD.facelim(s, 0.0, 1.0, 2.0, 3.0,  1.0) ≈ 1.5    # constant gradient -> central
    @test IncompressibleCFD.facelim(s, 3.0, 2.0, 1.0, 0.0, -1.0) ≈ 1.5    # same, flow reversed
    for vel in (1.0, -1.0)                                                # no far neighbour: on a closed side
        @test IncompressibleCFD.facelim(s, NaN, 1.0, 3.0, 4.0, vel) == IncompressibleCFD.facelim(s, 0.0, 1.0, 3.0, NaN, vel) == 2.0
    end
    @test IncompressibleCFD.facelim(s, 0.0, 2.0, 1.0, 5.0,  1.0) == 2.0   # local maximum -> upwind (ψ=0)
    @test IncompressibleCFD.facelim(s, 5.0, 5.0, 5.0, 5.0,  1.0) == 5.0   # flat -> upwind value
end

# Beyond a closed side the limiters read the normal velocity that continuity continues from the
# side's: a linear solenoidal field through inflows continues linearly, on stretched cells too. A
# free-slip wall gives the mirror image, -u, and a no-slip one u itself, where they go upwind.
@testset "the limiters' far neighbours beyond closed sides" begin
    E, y = IncompressibleCFD, ClusteredSpacing(1.5)
    q(x, y) = (0.3 + 0.8x - 0.5y, 0.2 + 0.7x - 0.8y)
    beyond(U, V, g) = (n = g.Nx; m = g.Ny;
        ([E.limited_u(U, V, g, i, j) for i in (0, n + 2), j in 2:m+1], [E.limited_v(U, V, g, i, j) for i in 2:n+1, j in (0, m + 2)]))
    function filled(g, bcs)
        U = [q(E.face_at(g.xaxis, i), E.cell_at(g.yaxis, j))[1] for i in 1:g.Nx+1, j in 1:g.Ny+2]
        V = [q(E.cell_at(g.xaxis, i), E.face_at(g.yaxis, j))[2] for i in 1:g.Nx+2, j in 1:g.Ny+1]
        E.apply_bc!(U, V, g, bcs, 0.0)
        return U, V
    end
    for sp in ((;), (x = ClusteredSpacing(2.0; toward = :west), y))
        g = Grid(6, 8, 1.5, 1.0; sp...)
        ax, ay = g.xaxis, g.yaxis
        through = (south = Inflow((x, t) -> q(x, 0.0)), east = Inflow((y, t) -> q(1.5, y)),
                   north = Inflow((x, t) -> q(x, 1.0)), west = Inflow((y, t) -> q(0.0, y)))
        fu, fv = beyond(filled(g, through)..., g)
        for (k, x) in enumerate((-E.width(ax, 2), 1.5 + E.width(ax, g.Nx + 1)))
            @test fu[k, :] ≈ [q(x, E.cell_at(ay, j))[1] for j in 2:g.Ny+1]
        end
        for (k, y) in enumerate((-E.width(ay, 2), 1.0 + E.width(ay, g.Ny + 1)))
            @test fv[:, k] ≈ [q(E.cell_at(ax, i), y)[2] for i in 2:g.Nx+1]
        end
        U, V = filled(g, (south = NoSlip(), east = NoSlip(), north = NoSlip(0.7), west = NoSlip()))
        fu, fv = beyond(U, V, g)
        @test fu ≈ U[[2, g.Nx], 2:g.Ny+1] && fv ≈ V[2:g.Nx+1, [2, g.Ny]]
    end
    s = simulate(TaylorGreenVortex(), MAC2(8), RK3CN(); tend = 0.1)       # solenoidal, between free-slip walls
    U, V, g = s.state.U, s.state.V, s.state.grid
    fu, fv = beyond(U, V, g)
    @test fu ≈ -U[[2, 8], 2:9] && fv ≈ -V[2:9, [2, 8]]
end

@testset "limiters leave uniform flow untouched" begin
    g = Grid(8)
    U = ones(9, 10); V = zeros(10, 9)
    for s in (VanLeer(), Koren(), Superbee())
        Cu = zero(U); Cv = zero(V)
        IncompressibleCFD.convection!(Cu, Cv, U, V, g, s)
        @test maximum(abs, Cu) == 0.0
        @test maximum(abs, Cv) == 0.0
    end
end

# With every wall at rest the square's reflections map solutions to solutions, so the discrete
# convection term must reflect with the field. Each face's upwind side is picked from its own
# velocity, and a wrong pick on any one family of faces (south faces of the v-flux, say) breaks the
# symmetry, while the cavity benchmarks barely notice it.
@testset "convection commutes with the reflections of the square" begin
    N = 12
    g = Grid(N)
    U = [sin(1.3i + 0.7j) + 0.3cos(2.1i * j / N) for i in 1:N+1, j in 1:N+2]      # no symmetry
    V = [cos(0.9i - 1.1j) + 0.2sin(1.7i + 0.4j^2 / N) for i in 1:N+2, j in 1:N+1]
    IncompressibleCFD.apply_bc!(U, V, g, walls(), 0.0)
    for s in (Central(), Blend(0.5), VanLeer(), Koren(), Minmod(), Superbee(), MC())
        Cu, Cv = zero(U), zero(V)
        IncompressibleCFD.convection!(Cu, Cv, U, V, g, s)
        # y -> 1 - y: u even, v odd (u row j <-> N + 3 - j, v row j <-> N + 2 - j)
        Cuy, Cvy = zero(U), zero(V)
        IncompressibleCFD.convection!(Cuy, Cvy, U[:, end:-1:1], -V[:, end:-1:1], g, s)
        @test Cuy[2:N, 2:N+1] ≈ Cu[2:N, N+1:-1:2] atol = 1e-12
        @test Cvy[2:N+1, 2:N] ≈ -Cv[2:N+1, N:-1:2] atol = 1e-12
        # x -> 1 - x: u odd, v even
        Cux, Cvx = zero(U), zero(V)
        IncompressibleCFD.convection!(Cux, Cvx, -U[end:-1:1, :], V[end:-1:1, :], g, s)
        @test Cux[2:N, 2:N+1] ≈ -Cu[N:-1:2, 2:N+1] atol = 1e-12
        @test Cvx[2:N+1, 2:N] ≈ Cv[N+1:-1:2, 2:N] atol = 1e-12
    end
end

@testset "van Leer reproduces the smooth Re=100 cavity" begin
    c = solve_cavity(N = 64, Re = 100.0, tol = 1e-7, scheme = Central())
    v = solve_cavity(N = 64, Re = 100.0, tol = 1e-7, scheme = VanLeer())
    @test v.divmax < 1e-6
    @test 0.7 < v.u_cl[end] < 1.0
    @test maximum(abs, v.u_cl .- c.u_cl) < 1.5e-2     # smooth flow: limiter ≈ central
end

@testset "van Leer stays bounded at Re=1000 where central would wiggle" begin
    s = solve_cavity(N = 48, Re = 1000.0, scheme = VanLeer(), maxit = 2500, tol = 1e-9)
    @test all(isfinite, s.fields.U) && all(isfinite, s.fields.V)
    @test maximum(abs, s.fields.U) < 3.0              # TVD: bounded, no oscillatory blow-up
    @test s.divmax < 1e-6
end