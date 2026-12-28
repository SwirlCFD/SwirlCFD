@testset "face reconstruction" begin
    @test SwirlCFD.face(Central(), 1.0, 3.0,  5.0) == 2.0
    @test SwirlCFD.face(Blend(1.0), 1.0, 3.0,  1.0) == 1.0   # upwind side is low side
    @test SwirlCFD.face(Blend(1.0), 1.0, 3.0, -1.0) == 3.0   # upwind side is high side
    @test SwirlCFD.face(Blend(0.0), 1.0, 3.0,  1.0) == 2.0   # γ = 0 is central
end

@testset "uniform flow has zero convection" begin
    g = Grid(8)
    U = ones(9, 10); V = zeros(10, 9)
    Cu = zero(U); Cv = zero(V)
    SwirlCFD.convection!(Cu, Cv, U, V, g, Central())
    @test maximum(abs, Cu) == 0.0
    @test maximum(abs, Cv) == 0.0
end

@testset "slope limiters satisfy the TVD constraints" begin
    for L in (VanLeer(), Koren(), Minmod(), Superbee(), MC())
        @test SwirlCFD.limiter(L, 1.0) ≈ 1.0            # 2nd order in smooth flow
        @test SwirlCFD.limiter(L, -1.0) == 0.0          # no new extrema
        @test SwirlCFD.limiter(L, 0.0) == 0.0
        for r in (0.1, 0.5, 1.0, 2.0, 5.0)
            ψ = SwirlCFD.limiter(L, r)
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
        @test SwirlCFD.limiter(L, 0.5) ≈ ψhalf
        @test SwirlCFD.limiter(L, 3.0) ≈ ψ3
    end
end

@testset "facelim: central when smooth, upwind at extrema, the side's value on a side" begin
    s = VanLeer()
    @test SwirlCFD.facelim(s, 0.0, 1.0, 2.0, 3.0,  1.0) ≈ 1.5    # constant gradient -> central
    @test SwirlCFD.facelim(s, 3.0, 2.0, 1.0, 0.0, -1.0) ≈ 1.5    # same, flow reversed
    for vel in (1.0, -1.0)                                                # no far neighbour: on a closed side
        @test SwirlCFD.facelim(s, NaN, 1.0, 3.0, 4.0, vel) == SwirlCFD.facelim(s, 0.0, 1.0, 3.0, NaN, vel) == 2.0
    end
    @test SwirlCFD.facelim(s, 0.0, 2.0, 1.0, 5.0,  1.0) == 2.0   # local maximum -> upwind (ψ=0)
    @test SwirlCFD.facelim(s, 5.0, 5.0, 5.0, 5.0,  1.0) == 5.0   # flat -> upwind value
end

# On a stretched axis the limiters compare slopes and take the value at the face's own place: cells of
# the widths w, whose neighbours differ up to ninefold, and the faces between them.
@testset "the limiters follow a stretched axis" begin
    E = SwirlCFD
    f = [0.0, 0.1, 0.4, 0.5, 1.4, 1.6, 1.9, 2.8, 3.0]
    ring = Grid(8, 2, 3.0, 1.0, (west = E.Wrapped(), east = E.Wrapped(), south = E.Closed(), north = E.Closed());
                x = MappedSpacing(ξ -> f[round(Int, 8ξ)+1] / 3))
    a, W, n = ring.xaxis, E.Wrapped(), 8
    limiters = (VanLeer(), Koren(), Minmod(), Superbee(), MC())
    cells, faces = (k -> E.cell_distances(a, W, W, n, k)), (k -> E.face_distances(a, W, W, n, k))
    # the distances from the positions a period on either side
    cell(k) = E.cell_at(a, mod(k - 2, n) + 2) + 3.0 * fld(k - 2, n)
    face(k) = f[mod(k - 1, n)+1] + 3.0 * fld(k - 1, n)
    @test all(k -> collect(cells(k)) ≈ diff([cell(k - 1), cell(k), face(k), cell(k + 1), cell(k + 2)]), 1:n+1)
    @test all(k -> collect(faces(k)) ≈ diff([face(k - 2), face(k - 1), cell(k), face(k), face(k + 1)]), 2:n+2)
    # beyond the other ends, the image of the cells inside; the distances of equal cells
    C, O = E.Closed(), E.Open()
    @test all(e -> E.cell_distances(a, e, e, n, 1)[1] == a.d[2] && E.cell_distances(a, e, e, n, n + 1)[4] == a.d[n], (C, O))
    @test E.face_distances(a, O, O, n, 1)[1] == a.w[2] && E.face_distances(a, O, O, n, n + 2)[4] == a.w[n+1]
    @test E.cell_distances(Grid(8).xaxis, C, C, 8, 3) === E.face_distances(Grid(8).xaxis, C, C, 8, 3) === nothing
    for s in limiters
        for vel in (1.0, -1.0)
            # a straight line gives its own value at the face; equal distances, the uniform formula
            @test all(k -> isapprox(E.facelim(s, cell(k - 1), cell(k), cell(k + 1), cell(k + 2), vel, cells(k)), face(k); atol = 1e-14), 1:n+1)
            @test all(k -> E.facelim(s, face(k - 2), face(k - 1), face(k), face(k + 1), vel, faces(k)) ≈ cell(k), 2:n+2)
            for q in ((0.0, 1.0, 3.0, 4.0), (0.0, 2.0, 1.0, 5.0), (1.0, 1.0, 1.0, 2.0), (0.0, 3.0, 4.0, 4.5))
                @test E.facelim(s, q..., vel, (0.2, 0.1, 0.1, 0.2)) ≈ E.facelim(s, q..., vel) == E.facelim(s, q..., vel, nothing)
            end
            @test E.facelim(s, NaN, 1.0, 3.0, 4.0, vel, (0.2, 0.1, 0.3, 0.2)) == 2.0         # on a closed side
        end
        # A profile carried round the ring by Euler, at the largest step for which the scheme is TVD,
        # half the narrowest cell's: its total variation never grows and it stays within its bounds.
        for (values, lines) in ((k -> cells(k), k -> a.w[k+1]), (k -> faces(k + 1), k -> a.d[k+1])), vel in (1.0, -1.0)
            q = [0.0, 1.0, 1.0, 0.2, 0.7, 0.0, 0.0, 0.4]
            at(k) = q[mod(k - 1, n)+1]
            variation() = sum(k -> abs(at(k + 1) - at(k)), 1:n)
            tv, ok = variation(), true
            for _ in 1:60
                # flux k lies between the values k-1 and k, value k in a volume of the width lines(k)
                F = [vel * E.facelim(s, at(k - 2), at(k - 1), at(k), at(k + 1), vel, values(k)) for k in 1:n+1]
                q = [q[k] - 0.05 * (F[k+1] - F[k]) / lines(k) for k in 1:n]
                ok &= variation() <= tv + 1e-13 && all(-1e-14 .<= q .<= 1 + 1e-14)
                tv = variation()
            end
            @test ok
        end
    end
end

# Beyond a closed side the limiters read the normal velocity that continuity continues from the
# side's: a linear solenoidal field through inflows continues linearly, on stretched cells too. A
# free-slip wall gives the mirror image, -u, and a no-slip one u itself, where they go upwind.
@testset "the limiters' far neighbours beyond closed sides" begin
    E, y = SwirlCFD, ClusteredSpacing(1.5)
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
        SwirlCFD.convection!(Cu, Cv, U, V, g, s)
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
    SwirlCFD.apply_bc!(U, V, g, walls(), 0.0)
    for s in (Central(), Blend(0.5), VanLeer(), Koren(), Minmod(), Superbee(), MC())
        Cu, Cv = zero(U), zero(V)
        SwirlCFD.convection!(Cu, Cv, U, V, g, s)
        # y -> 1 - y: u even, v odd (u row j <-> N + 3 - j, v row j <-> N + 2 - j)
        Cuy, Cvy = zero(U), zero(V)
        SwirlCFD.convection!(Cuy, Cvy, U[:, end:-1:1], -V[:, end:-1:1], g, s)
        @test Cuy[2:N, 2:N+1] ≈ Cu[2:N, N+1:-1:2] atol = 1e-12
        @test Cvy[2:N+1, 2:N] ≈ -Cv[2:N+1, N:-1:2] atol = 1e-12
        # x -> 1 - x: u odd, v even
        Cux, Cvx = zero(U), zero(V)
        SwirlCFD.convection!(Cux, Cvx, -U[end:-1:1, :], V[end:-1:1, :], g, s)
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