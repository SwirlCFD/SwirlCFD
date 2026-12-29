# The DGSEM in 3D: the Discretization interface (interface.jl) on Kx x Ky x Kz elements of a box, for a
# problem in 3D (problems3.jl). The scheme is that of 2D (operators.jl), every operator a 1D operator of
# line.jl along one direction, summed over the three; the velocity has degree p at the LGL nodes and the
# pressure degree p - 1 at the Gauss nodes along each. The projection's operator, Dv G along each
# direction, and each component's Laplacian are inverted by fast diagonalization (FastDiag3,
# mac/solvers3.jl), so the projected velocity is discretely divergence-free to rounding here too.
# The sides are walls, free-slip or periodic. Scalars, and a variable viscosity or density, stay in 2D.

# A 1D operator's matrix with, for each column, the rows of its nonzero entries: those of the
# element and of the ones beside it, in two runs where a periodic line closes on itself.
struct BoxOperator
    M::Matrix{Float64}
    runs::Vector{NTuple{2, UnitRange{Int}}}
end
function BoxOperator(M::AbstractMatrix)
    runs = map(axes(M, 2)) do c
        rows = findall(!iszero, view(M, :, c))
        isempty(rows) && return (1:0, 1:0)
        gap, k = length(rows) == 1 ? (0, 0) : findmax(diff(rows))      # the two runs part at the widest gap
        gap > 1 ? (rows[1]:rows[k], rows[k+1]:rows[end]) : (rows[1]:rows[end], 1:0)
    end
    return BoxOperator(Matrix(M), runs)
end

# A line of line.jl with its operators so.
struct BoxLine
    l::DGLine
    Π::BoxOperator
    R::BoxOperator
    G::BoxOperator
    Dv::BoxOperator
    Lv::BoxOperator
end
BoxLine(l::DGLine) = BoxLine(l, map(m -> BoxOperator(m.M), (l.Π, l.R, l.G, l.Dv, l.Lv))...)

# The box's lines: normal[a] along direction a (1, 2 and 3: x, y and z) ends as the velocity normal to
# the sides across it, and carries the pressure's operators; tangential[a] ends as the two tangential
# components do.
struct DGBox
    normal::NTuple{3, BoxLine}
    tangential::NTuple{3, BoxLine}
end
component_line(m::DGBox, c, a) = c == a ? m.normal[a] : m.tangential[a]

function box(d::DGSEM, pb)
    d.Kz > 0 || throw(ArgumentError("DGSEM(Kx, Ky, p) covers a problem in 2D; for one in 3D give three element counts, " *
                                    "DGSEM(Kx, Ky, Kz, p), or DGSEM(K, p) for K³ elements"))
    L, b, lines = domain(pb), boundary_conditions(pb), DGLine[]
    faces = (element_faces(d.x, d.Kx, L[1], :west, :east), element_faces(d.y, d.Ky, L[2], :south, :north),
             element_faces(d.z, d.Kz, L[3], :back, :front))
    line(a, ends) = BoxLine(find_line!(lines, d, (d.Kx, d.Ky, d.Kz)[a], L[a], ends, faces[a]))
    sides = ((b.west, b.east), (b.south, b.north), (b.back, b.front))
    return DGBox(ntuple(a -> line(a, normal_end.(grid_end.(sides[a]))), 3), ntuple(a -> line(a, tangential_end.(sides[a])), 3))
end

field(m::DGBox) = zeros(ntuple(a -> m.normal[a].l.N, 3))
pressure_field(m::DGBox) = zeros(ntuple(a -> m.normal[a].l.Np, 3))
nodexyz(m::DGBox, I) = ntuple(a -> m.normal[a].l.x[I[a]], 3)
pressure_nodexyz(m::DGBox, I) = ntuple(a -> m.normal[a].l.xp[I[a]], 3)

# The velocity, A[I, J, K] at the node (x_I, y_J, z_K), and the pressure at the Gauss nodes, laid out as in
# 2D (DGState); with buffers of the products that take one's nodes to the other's.
struct DGState3
    U::Array{Float64, 3}
    V::Array{Float64, 3}
    W::Array{Float64, 3}
    P::Array{Float64, 3}
    T1::Array{Float64, 3}       # velocity nodes along x, pressure nodes along y and z
    T2::Array{Float64, 3}       # velocity nodes along x and y, pressure nodes along z
    mesh::DGBox
end
function DGState3(m::DGBox)
    (nx, ny, nz), (_, py, pz) = size(field(m)), size(pressure_field(m))
    return DGState3(field(m), field(m), field(m), pressure_field(m), zeros(nx, py, pz), zeros(nx, ny, pz), m)
end
velocity(s::DGState3) = (s.U, s.V, s.W)
pressure(s::DGState3) = s.P

# A side's data at the nodes along it, its two directions in the order x, y, z: a wall's velocity along
# each; and s and c of the tangential components' exterior state s Q + c g (exterior_coefficients,
# operators.jl). The normal velocity of every side is zero, and its exterior state -W.
struct DGSide3
    g::NTuple{2, Matrix{Float64}}
    s::Float64
    c::Float64
end
function box_side(a::BoxLine, b::BoxLine, bc)
    _, _, s, c = exterior_coefficients(bc)
    return DGSide3((zeros(a.l.N, b.l.N), zeros(a.l.N, b.l.N)), s, c)
end

struct DGWorkspace3{S, F}
    mesh::DGBox
    sides::S                    # (west, east, south, north, back, front)
    Φ::Array{Float64, 3}        # pressure increment, written by project!
    div::Array{Float64, 3}      # divergence of u*, written by project!, read by update_pressure!
    b::Array{Float64, 3}        # right-hand side of the pressure solve
    R::Array{Float64, 3}        # of the viscous solves
    p::F                        # the projection's solver
    v::NTuple{3, F}             # and each component's viscous one
end

function check_box(d::DGSEM, pb)
    has_scalars(pb) && error("the DGSEM in 3D does not transport scalars")
    has_variable_density(pb) && error("the DGSEM in 3D does not support a variable density")
    has_variable_viscosity(pb) && error("the DGSEM in 3D does not support a variable viscosity, a model of large-eddy simulation's either")
    return nothing
end

function workspace3(d::DGSEM, pb, ts)
    check_boundary_conditions(d, pb)
    check_box(d, pb)
    m, b = box(d, pb), boundary_conditions(pb)
    x, y, z = m.normal
    sides = (west = box_side(y, z, b.west), east = box_side(y, z, b.east), south = box_side(x, z, b.south),
             north = box_side(x, z, b.north), back = box_side(x, y, b.back), front = box_side(x, y, b.front))
    viscous(c) = FastDiag3(ntuple(a -> viscous_line(component_line(m, c, a).l).dense, 3)...)
    return DGWorkspace3(m, sides, pressure_field(m), pressure_field(m), pressure_field(m), field(m),
                        FastDiag3(ntuple(a -> pressure_line(m.normal[a].l).dense, 3)...), ntuple(viscous, 3))
end

function initial_state3(d::DGSEM, pb)
    check_box(d, pb)
    st = DGState3(box(d, pb))
    has_initial_velocity(pb) || return st
    for I in CartesianIndices(st.U)
        st.U[I], st.V[I], st.W[I] = initial_velocity(pb, nodexyz(st.mesh, I)...)
    end
    return st
end

# The walls' velocities at t (the sides are written out, as in 2D, so that nothing allocates).
function side_data!(s::NamedTuple, b, m::DGBox, t)
    x, y, z = m.normal[1].l.x, m.normal[2].l.x, m.normal[3].l.x
    side_data!(s.west, b.west, y, z, t)
    side_data!(s.east, b.east, y, z, t)
    side_data!(s.south, b.south, x, z, t)
    side_data!(s.north, b.north, x, z, t)
    side_data!(s.back, b.back, x, y, t)
    side_data!(s.front, b.front, x, y, t)
    return nothing
end
function side_data!(s::DGSide3, bc::NoSlip, x1, x2, t)
    g1, g2 = s.g
    for J in eachindex(x2), I in eachindex(x1)
        g1[I, J], g2[I, J] = bc.wall_velocity(x1[I], x2[J], t)
    end
    return nothing
end
side_data!(::DGSide3, ::Union{FreeSlip, Periodic}, x1, x2, t) = nothing

# The sides across direction a, and the data along them of the component c ≠ a.
@inline across_sides(s, a) = a == 1 ? (s.west, s.east) : a == 2 ? (s.south, s.north) : (s.back, s.front)
@inline along_side(s::DGSide3, a, c) = s.g[c < a ? c : c - 1]

# --- 1D operators along one direction -----------------------------------------------------------
# An array along direction a is n1 x n x n3, n1 the product of the sizes before a and n3 of those
# after: the entry (i, r, k) is A[i + n1 (r - 1) + n1 n (k - 1)].
@inline before(A, a) = a == 1 ? 1 : a == 2 ? size(A, 1) : size(A, 1) * size(A, 2)
@inline after(A, a) = a == 3 ? 1 : a == 2 ? size(A, 3) : size(A, 2) * size(A, 3)

# B = α M A + β B, M along direction a, with β = 0 or 1.
function along!(B, m::BoxOperator, A, a, α = 1.0, β = 0.0)
    M, runs, n1, n3 = m.M, m.runs, before(A, a), after(A, a)
    nr, nc = size(M)
    β == 0 && fill!(B, 0.0)
    @inbounds for k in 0:n3-1, c in 1:nc, run in runs[c]
        if a == 1
            v, o = α * A[c+nc*k], nr * k
            @simd ivdep for r in run
                B[o+r] += M[r, c] * v
            end
        else
            oA = n1 * (c - 1 + nc * k)
            for r in run
                v, oB = α * M[r, c], n1 * (r - 1 + nr * k)
                @simd ivdep for i in 1:n1
                    B[oB+i] += v * A[oA+i]
                end
            end
        end
    end
    return B
end

# --- Convection --------------------------------------------------------------------------------
# As in 2D: each component Q carried by the velocity W along each direction, in skew-symmetric form
# with the local Lax–Friedrichs dissipation.
function convection!(C, d::DGSEM, ws, st::DGState3, pb, t)
    side_data!(ws.sides, boundary_conditions(pb), ws.mesh, t)
    u = velocity(st)
    for c in 1:3
        fill!(C[c], 0.0)
        for a in 1:3
            convect!(C[c], u[a], u[c], st.mesh.normal[a].l, a, c, across_sides(ws.sides, a)...)
        end
    end
    return nothing
end

function convect!(C, W, Q, l::DGLine, a, c, lo::DGSide3, hi::DGSide3)
    (; n, N, Dj, ω), n1, n3 = l, before(C, a), after(C, a)
    @inbounds for k in 0:n3-1, e in 1:l.K, m in 1:n
        oe = n1 * ((e - 1) * n + N * k)                         # ½ Σ_m D_jm (W_m Q_m + W_j Q_m)
        om = oe + n1 * (m - 1)
        if a == 1
            Wm, Qm = W[om+1], Q[om+1]
            @simd ivdep for j in 1:n
                C[oe+j] += 0.5 * Dj[j, m, e] * Qm * (Wm + W[oe+j])
            end
        else
            for j in 1:n
                D, oj = 0.5 * Dj[j, m, e], oe + n1 * (j - 1)
                @simd ivdep for i in 1:n1
                    C[oj+i] += D * Q[om+i] * (W[om+i] + W[oj+i])
                end
            end
        end
    end
    @inbounds for k in 0:n3-1
        for f in 1:(l.ends[1] === :periodic ? l.K : l.K - 1)     # the last joins the line's ends
            ra, rb = f * n, mod(f * n, N) + 1
            oa, ob = n1 * (ra - 1 + N * k), n1 * (rb - 1 + N * k)
            @simd ivdep for i in 1:n1
                ca, cb = face_terms(W[oa+i], W[ob+i], Q[oa+i], Q[ob+i])
                C[oa+i] += ca / ω[ra]
                C[ob+i] += cb / ω[rb]
            end
        end
        l.ends[1] === :periodic && continue
        o1, oN, os = n1 * N * k, n1 * (N - 1 + N * k), n1 * k
        for i in 1:n1
            w, q = W[o1+i], Q[o1+i]
            C[o1+i] += face_terms(-w, w, c == a ? -q : lo.s * q + lo.c * along_side(lo, a, c)[os+i], q)[2] / ω[1]
            w, q = W[oN+i], Q[oN+i]
            C[oN+i] += face_terms(w, -w, q, c == a ? -q : hi.s * q + hi.c * along_side(hi, a, c)[os+i])[1] / ω[N]
        end
    end
    return nothing
end

# --- Viscous terms ----------------------------------------------------------------------------
function laplacian!(L, d::DGSEM, ws, st::DGState3, pb, t)
    side_data!(ws.sides, boundary_conditions(pb), ws.mesh, t)
    u = velocity(st)
    for c in 1:3
        component_laplacian!(L[c], ws, u[c], c)
    end
    return nothing
end

# Lv along each direction, and the walls' velocities.
function component_laplacian!(L, ws::DGWorkspace3, u, c)
    for a in 1:3
        line = component_line(ws.mesh, c, a)
        along!(L, line.Lv, u, a, 1.0, a == 1 ? 0.0 : 1.0)
        a == c && continue
        lo, hi = across_sides(ws.sides, a)
        add_side!(L, line.l.lo, along_side(lo, a, c), a)
        add_side!(L, line.l.hi, along_side(hi, a, c), a)
    end
    return L
end

# L += w g, w along direction a and g the data over the other two.
function add_side!(L, w, g, a)
    n1, n = before(L, a), length(w)
    @inbounds for k in 0:after(L, a)-1, r in 1:n
        w[r] == 0 && continue
        o, os = n1 * (r - 1 + n * k), n1 * k
        @simd ivdep for i in 1:n1
            L[o+i] += w[r] * g[os+i]
        end
    end
    return nothing
end

function implicit_viscous!(d::DGSEM, ws, st::DGState3, c, pb, t)
    side_data!(ws.sides, boundary_conditions(pb), ws.mesh, t)
    u = velocity(st)
    for k in 1:3
        add_increment!(u[k], component_laplacian!(ws.R, ws, u[k], k), ws.v[k], c)
    end
    return nothing
end

# --- Pressure ---------------------------------------------------------------------------------
# u += c ∇p: G along the component's direction and Π along the others, z last.
function add_gradient!(st::DGState3, P, c)
    (x, y, z), T1, T2 = st.mesh.normal, st.T1, st.T2
    along!(T1, x.G, P, 1)
    along!(T2, y.Π, T1, 2)
    along!(st.U, z.Π, T2, 3, c, 1.0)
    along!(T1, x.Π, P, 1)
    along!(T2, y.G, T1, 2)
    along!(st.V, z.Π, T2, 3, c, 1.0)
    along!(T2, y.Π, T1, 2)
    along!(st.W, z.G, T2, 3, c, 1.0)
    return nothing
end

# D = ∇·u at the pressure nodes: Dv along each component's direction and R along the others.
function divergence!(D, st::DGState3)
    (x, y, z), T1, T2 = st.mesh.normal, st.T1, st.T2
    along!(T2, z.R, st.U, 3)
    along!(T1, y.R, T2, 2)
    along!(D, x.Dv, T1, 1)
    along!(T2, z.R, st.V, 3)
    along!(T1, y.Dv, T2, 2)
    along!(T2, z.Dv, st.W, 3)
    along!(T1, y.R, T2, 2, 1.0, 1.0)
    along!(D, x.R, T1, 1, 1.0, 1.0)
    return D
end

add_pressure_gradient!(d::DGSEM, st::DGState3, c) = add_gradient!(st, st.P, c)

function project!(d::DGSEM, ws, st::DGState3, dt, pb, t)
    divergence!(ws.div, st)
    @. ws.b = ws.div / dt
    solve_poisson!(ws.Φ, ws.b, ws.p)
    add_gradient!(st, ws.Φ, -dt)
    return nothing
end

function update_pressure!(d::DGSEM, ws::DGWorkspace3, st::DGState3, nu_cn)
    @. st.P += ws.Φ - 0.5 * nu_cn * ws.div
    return nothing
end

max_divergence(d::DGSEM, ws, st::DGState3) = maximum(abs, divergence!(ws.b, st))

function add_forcing!(F, d::DGSEM, ws::DGWorkspace3, pb, t)
    for I in CartesianIndices(F[1])
        f = forcing(pb, nodexyz(ws.mesh, I)..., t)
        F[1][I] += f[1]
        F[2][I] += f[2]
        F[3][I] += f[3]
    end
    return nothing
end

# --- Steps, profiles and errors -----------------------------------------------------------------
# The default steps of 2D (stable_dt, dgsem.jl), with the radii of three directions.
function stable_dt3(d::DGSEM, pb, ts)
    m, U, ν = box(d, pb), velocity_scale(pb), viscosity(pb)
    λc = U * sum(b -> b.l.ρc, m.normal)
    λv = ν * maximum(c -> sum(a -> component_line(m, c, a).l.ρv, 1:3), 1:3)
    return dg_safety(ts) * dg_dt(ts, λc, λv, ν / U^2)
end

# u along the vertical centreline x = Lx/2, z = Lz/2, and v along the horizontal one y = Ly/2, z = Lz/2.
function centerlines(d::DGSEM, st::DGState3)
    x, y, z = map(b -> b.l, st.mesh.normal)
    w = line_weights(z, z.L / 2)
    middle(A) = dropdims(sum(A .* reshape(w, 1, 1, :), dims = 3), dims = 3)
    yu, u_cl = line_profile(x, y, middle(st.U))
    xv, v_cl = line_profile(y, x, permutedims(middle(st.V)))
    return (; yu, u_cl, xv, v_cl)
end

# A velocity component's polynomial at (x, y, z), as in 2D.
function point_value(st::DGState3, A, x, y, z)
    wx, wy, wz = map((b, s) -> line_weights(b.l, s), st.mesh.normal, (x, y, z))
    return sum(A[I] * wx[I[1]] * wy[I[2]] * wz[I[3]] for I in CartesianIndices(A))
end

function check_state_domain(st::DGState3, pb)
    L = map(b -> b.l.L, st.mesh.normal)
    L == domain(pb) || error("the state covers $(join(L, " × ")), but the problem's domain is $(domain(pb))")
    return nothing
end

function velocity_error(d::DGSEM, st::DGState3, pb, t)
    check_exact(pb)
    check_state_domain(st, pb)
    e = 0.0
    for I in CartesianIndices(st.U)
        u, v, w, _ = exact_solution(pb, nodexyz(st.mesh, I)..., t)
        e = max(e, abs(st.U[I] - u), abs(st.V[I] - v), abs(st.W[I] - w))
    end
    return e
end

function pressure_mean(m::DGBox, P)
    x, y, z = map(b -> b.l, m.normal)
    return sum(P[I] * x.ωp[I[1]] * y.ωp[I[2]] * z.ωp[I[3]] for I in CartesianIndices(P)) / (x.L * y.L * z.L)
end

function pressure_error(d::DGSEM, st::DGState3, pb, t)
    check_exact(pb)
    check_state_domain(st, pb)
    m = st.mesh
    pex = [exact_solution(pb, pressure_nodexyz(m, I)..., t)[4] for I in CartesianIndices(st.P)]
    return maximum(abs, (st.P .- pressure_mean(m, st.P)) .- (pex .- pressure_mean(m, pex)))
end
