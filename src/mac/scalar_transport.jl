# Transported scalars on the MAC2 grid (the state's C, grid.jl): each at the cell centres with one
# ghost layer, carried in flux form through the faces where U and V live (U[f, j] lies between
# C[f, j] and C[f+1, j], V[i, f] between C[i, f] and C[i, f+1]) and diffused by the five-point
# Laplacian. The ghosts carry each side's condition (scalar_bc!): 2g - c beyond a Dirichlet side,
# so that the value on the side is g; c + h q beyond a Neumann one, so that the outward derivative
# is q; and the cell a period away across a periodic one.

# The scalar's Laplacian on the cell centres, a cell line of the solver layer along each direction
# ending as its sides' conditions say, for its implicit diffusion.
scalar_fastdiag(g::Grid, bcs) =
    FastDiag(solver_line(g.xaxis, g.Nx, :cell, scalar_end(bcs.west), scalar_end(bcs.east)),
             solver_line(g.yaxis, g.Ny, :cell, scalar_end(bcs.south), scalar_end(bcs.north)))

# Beyond a side, from the value c of the cell next to it, the distance h between its centre and the
# ghost's (the cell's width, the ghost being its mirror image) and the position s along the side:
# the ghost; the scalar on the side itself, as the convective fluxes take it; and the part of the
# ghost's term in the Laplacian of that cell that does not depend on c (2g/(h w) and q/w, w being
# the cell's width: 2g/h² and q/h on a uniform grid), which an implicit solve moves to the
# right-hand side. A periodic side has none of these.
@inline ghost(bc::Dirichlet, c, h, s, t) = 2 * bc.value(s, t) - c
@inline ghost(bc::Neumann, c, h, s, t) = c + h * bc.derivative(s, t)
@inline ghost(::Periodic, c, h, s, t) = c
@inline side_value(bc::Dirichlet, c, h, s, t) = bc.value(s, t)
@inline side_value(bc::Neumann, c, h, s, t) = c + h * bc.derivative(s, t) / 2
@inline side_value(::Periodic, c, h, s, t) = c
@inline ghost_source(bc::Dirichlet, h, w, s, t) = 2 * bc.value(s, t) / (w * h)
@inline ghost_source(bc::Neumann, h, w, s, t) = bc.derivative(s, t) / w
@inline ghost_source(::Periodic, h, w, s, t) = zero(h)
# The position s along a side at the centre of cell k of the axis it lies along. The data of a side on
# a device are an array, and s the index in it (SideValues, device.jl).
Base.@propagate_inbounds side_position(bc, a, k) = cell_at(a, k)

function scalar_bc!(C, g::Grid, bcs, t)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; west, east, south, north) = bcs
    each_cell_in_order(C, 1:1, 2:Ny+1) do _, j
        @inbounds begin
            C[1, j] = west isa Periodic ? C[Nx+1, j] : ghost(west, C[2, j], gap(ax, 1), side_position(west, ay, j), t)
            C[Nx+2, j] = east isa Periodic ? C[2, j] : ghost(east, C[Nx+1, j], gap(ax, Nx + 1), side_position(east, ay, j), t)
        end
    end
    each_cell_in_order(C, 2:Nx+1, 1:1) do i, _
        @inbounds begin
            C[i, 1] = south isa Periodic ? C[i, Ny+1] : ghost(south, C[i, 2], gap(ay, 1), side_position(south, ax, i), t)
            C[i, Ny+2] = north isa Periodic ? C[i, 2] : ghost(north, C[i, Ny+1], gap(ay, Ny + 1), side_position(north, ax, i), t)
        end
    end
    return nothing
end

# The scalar at cell i of row j, and at cell j of column i, as the limiters' far neighbours read it:
# across a periodic side, a period away; next to the other sides the ghosts are as far as they reach.
@inline scalar_along_x(C, g::Grid, i, j) = i < 1 ? C[i+g.Nx, j] : i > g.Nx + 2 ? C[i-g.Nx, j] : C[i, j]
@inline scalar_along_y(C, g::Grid, i, j) = j < 1 ? C[i, j+g.Ny] : j > g.Ny + 2 ? C[i, j-g.Ny] : C[i, j]

@inline scalar_face(s::ConvectionScheme, LL, L, R, RR, vel, x) = face(s, L, R, vel)
@inline scalar_face(s::Limiter, LL, L, R, RR, vel, x) = facelim(s, LL, L, R, RR, vel, x)

# The convective flux through face f of row j along x, and of column i along y: the velocity there
# times the scalar there, which on a side that is not periodic is the side's own value, and
# elsewhere the scheme's face value. A wall's flux is zero, its normal velocity being zero.
Base.@propagate_inbounds function flux_x(C, U, g::Grid, bcs, s, f, j, t)
    u, Nx, ax = U[f, j], g.Nx, g.xaxis
    f == 1 && !(bcs.west isa Periodic) &&
        return u * side_value(bcs.west, C[2, j], gap(ax, 1), side_position(bcs.west, g.yaxis, j), t)
    f == Nx + 1 && !(bcs.east isa Periodic) &&
        return u * side_value(bcs.east, C[Nx+1, j], gap(ax, Nx + 1), side_position(bcs.east, g.yaxis, j), t)
    return u * scalar_face(s, scalar_along_x(C, g, f - 1, j), C[f, j], C[f+1, j], scalar_along_x(C, g, f + 2, j), u,
                           cell_distances(ax, g.ends.west, g.ends.east, Nx, f))
end
Base.@propagate_inbounds function flux_y(C, V, g::Grid, bcs, s, i, f, t)
    v, Ny, ay = V[i, f], g.Ny, g.yaxis
    f == 1 && !(bcs.south isa Periodic) &&
        return v * side_value(bcs.south, C[i, 2], gap(ay, 1), side_position(bcs.south, g.xaxis, i), t)
    f == Ny + 1 && !(bcs.north isa Periodic) &&
        return v * side_value(bcs.north, C[i, Ny+1], gap(ay, Ny + 1), side_position(bcs.north, g.xaxis, i), t)
    return v * scalar_face(s, scalar_along_y(C, g, i, f - 1), C[i, f], C[i, f+1], scalar_along_y(C, g, i, f + 2), v,
                           cell_distances(ay, g.ends.south, g.ends.north, Ny, f))
end

# K = div(u c) - c div(u) on the cells, as (fe - fw + r fn - r fs - c (ue - uw + r vn - r vs)) / Δx
# with Δx and Δy the cell's widths, r = Δx / Δy. Every projection leaves div(u) at rounding error,
# and then K is div(u c): a face shared by two cells gives both the same flux, so the scalar is
# conserved but for what crosses the sides. The second term keeps a uniform scalar uniform when the
# velocity is not solenoidal, as at an impulsive start through an inflow, whose first step convects
# with the fluid still at rest inside the domain (as OpenFOAM's bounded schemes do). On a stretched
# grid the face values are the velocity's (convection.jl): plain means, but for the limiters.
function scalar_convection!(K, C, U, V, g::Grid, bcs, s::ConvectionScheme, t)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    each_cell_in_order(K, 2:Nx+1, 2:Ny+1) do i, j
        @inbounds begin
            fe, fw = flux_x(C, U, g, bcs, s, i, j, t), flux_x(C, U, g, bcs, s, i - 1, j, t)
            fn, fs = flux_y(C, V, g, bcs, s, i, j, t), flux_y(C, V, g, bcs, s, i, j - 1, t)
            dx = width(ax, i)
            r = dx / width(ay, j)
            div = U[i, j] - U[i-1, j] + r * V[i, j] - r * V[i, j-1]
            K[i, j] = (fe - fw + r * fn - r * fs - C[i, j] * div) / dx
        end
    end
    return nothing
end

# Five-point Laplacian on the cells, as for the velocity (diffusion.jl), the ghosts in place.
function scalar_laplacian!(L, C, g::UniformGrid)
    Nx, Ny = g.Nx, g.Ny
    ih2 = 1 / g.dx^2
    r2 = (g.dx / g.dy)^2
    c0 = 2 + 2r2
    each_cell(L, 2:Nx+1, 2:Ny+1) do i, j
        @inbounds L[i, j] = (C[i+1, j] + C[i-1, j] + r2 * C[i, j+1] + r2 * C[i, j-1] - c0 * C[i, j]) * ih2
    end
    return nothing
end

# On a stretched grid, the divergence of the gradient over each cell, as for the velocity.
function scalar_laplacian!(L, C, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    each_cell(L, 2:Nx+1, 2:Ny+1) do i, j
        @inbounds begin
            lx = ((C[i+1, j] - C[i, j]) / gap(ax, i) - (C[i, j] - C[i-1, j]) / gap(ax, i - 1)) / width(ax, i)
            ly = ((C[i, j+1] - C[i, j]) / gap(ay, j) - (C[i, j] - C[i, j-1]) / gap(ay, j - 1)) / width(ay, j)
            L[i, j] = lx + ly
        end
    end
    return nothing
end

# In a turbulent flow, ∇·(D∇c) on the cells, D = κ + ν_t/σ_t with ν_t at the cells, ghosts included
# as the turbulence model leaves them, and at a face the mean of the two cells either side. The
# models that resolve the viscous sublayer mirror ν_t through a no-slip wall, where it vanishes, so
# the flux through the wall is the molecular one; the k-ε model's wall functions have no thermal
# counterpart, and with them the eddy viscosity of the cell next to the wall carries it. Returns
# the largest D at a face.
function turbulent_diffusion!(S, C, νt, κ, σ, g::Grid)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    Dmax = κ
    @inbounds for j in 2:Ny+1, i in 2:Nx+1
        De, Dw = κ + (νt[i, j] + νt[i+1, j]) / (2σ), κ + (νt[i-1, j] + νt[i, j]) / (2σ)
        Dn, Ds = κ + (νt[i, j] + νt[i, j+1]) / (2σ), κ + (νt[i, j-1] + νt[i, j]) / (2σ)
        sx = (De * (C[i+1, j] - C[i, j]) / gap(ax, i) - Dw * (C[i, j] - C[i-1, j]) / gap(ax, i - 1)) / width(ax, i)
        sy = (Dn * (C[i, j+1] - C[i, j]) / gap(ay, j) - Ds * (C[i, j] - C[i, j-1]) / gap(ay, j - 1)) / width(ay, j)
        S[i, j] = sx + sy
        Dmax = max(Dmax, De, Dw, Dn, Ds)
    end
    return Dmax
end

function add_scalar_source!(F, g::Grid, s::Scalar, t)
    s.source === nothing && return nothing
    @inbounds for j in 2:g.Ny+1, i in 2:g.Nx+1
        F[i, j] += s.source(centre(g, i, j)..., t)
    end
    return nothing
end

# Replace the cells of C (which hold the right-hand side on entry) by the solution of
# (I - c L) C = r, the boundary data taken at t. The ghosts are not updated: call scalar_bc!.
function scalar_implicit!(C, fd, R, g::Grid, bcs, c, t)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; west, east, south, north) = bcs
    each_cell((i, j) -> (@inbounds R[i, j] = C[i+1, j+1]; nothing), R, 1:Nx, 1:Ny)
    each_cell_in_order(R, 1:1, 1:Ny) do _, j
        @inbounds begin
            R[1, j] += c * ghost_source(west, gap(ax, 1), width(ax, 2), side_position(west, ay, j + 1), t)
            R[Nx, j] += c * ghost_source(east, gap(ax, Nx + 1), width(ax, Nx + 1), side_position(east, ay, j + 1), t)
        end
    end
    each_cell_in_order(R, 1:Nx, 1:1) do i, _
        @inbounds begin
            R[i, 1] += c * ghost_source(south, gap(ay, 1), width(ay, 2), side_position(south, ax, i + 1), t)
            R[i, Ny] += c * ghost_source(north, gap(ay, Ny + 1), width(ay, Ny + 1), side_position(north, ax, i + 1), t)
        end
    end
    solve_helmholtz!(R, R, fd, c)
    each_cell((i, j) -> (@inbounds C[i+1, j+1] = R[i, j]; nothing), R, 1:Nx, 1:Ny)
    return nothing
end

# The buoyancy of one scalar at the velocity's unknown faces, (bx, by)(c - c₀) with c the mean of
# the two cells either side of the face: second order, and next to a side that is not periodic one
# of them is the ghost, so the mean is the side's own value there (scalar_bc! must have run).
function add_buoyancy!(Fu, Fv, C, g::Grid, b::Buoyancy)
    bx, by, c0 = map(q -> convert(eltype(C), q), (buoyancy_vector(b)..., b.reference))
    if bx != 0
        each_cell((i, j) -> (@inbounds Fu[i, j] += bx * ((C[i, j] + C[i+1, j]) / 2 - c0); nothing), Fu, u_unknowns(g), 2:g.Ny+1)
    end
    if by != 0
        each_cell((i, j) -> (@inbounds Fv[i, j] += by * ((C[i, j] + C[i, j+1]) / 2 - c0); nothing), Fv, 2:g.Nx+1, v_unknowns(g))
    end
    return nothing
end
add_buoyancy!(Fu, Fv, C, g::Grid, ::Nothing) = nothing

# The interface (interface.jl), one scalar after another. The workspace holds the problem's scalars,
# so the time loop does not build them again; `map` runs over them without allocating.
apply_scalar_bc!(d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t) =
    (map((C, s) -> scalar_bc!(C, st.grid, s.bcs, t), st.C, ws.scalars); nothing)
# A volume fraction has a scheme of its own (advect_interface!, mac/volume_of_fluid.jl), so the
# scalars' steps leave it alone: its convection is zero here, its diffusivity zero and it has no
# source, so they add nothing to it, and its implicit diffusion is skipped.
scalar_convection!(K, d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t) =
    (map((Kc, C, s) -> s.volume_tracking === nothing ?
                       scalar_convection!(Kc, C, st.U, st.V, st.grid, s.bcs, d.scalar_scheme, t) : (fill!(Kc, 0.0); nothing),
         K, st.C, ws.scalars); nothing)
scalar_laplacian!(L, d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t) =
    (map((Lc, C) -> scalar_laplacian!(Lc, C, st.grid), L, st.C); nothing)
scalar_diffusion!(S, d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t) =
    map((Sc, C, s) -> turbulent_diffusion!(Sc, C, ws.turb.νt, s.diffusivity, s.turbulent_prandtl, st.grid), S, st.C,
        ws.scalars)
add_scalar_sources!(F, d::MAC2, ws::MACWorkspace, pb::Problem, t) =
    (map((Fc, s) -> add_scalar_source!(Fc, ws.grid, s, t), F, ws.scalars); nothing)
implicit_scalar_diffusion!(d::MAC2, ws::MACWorkspace, st::Fields, c, pb::Problem, t) =
    (map((C, fd, s, ck) -> diffuse_implicitly!(C, fd, ws.sr, st.grid, s, ck, t), st.C, ws.shz, ws.scalars, c); nothing)
# A phase field's diffusion is part of its own implicit solve (implicit_phase_field!,
# phase_field.jl), and a volume fraction has none.
diffuse_implicitly!(C, fd, R, g::Grid, s::Scalar, c, t) =
    s.cahn_hilliard === nothing && s.volume_tracking === nothing ? scalar_implicit!(C, fd, R, g, s.bcs, c, t) : nothing
add_buoyancy!(F::Tuple, d::MAC2, ws::MACWorkspace, st::Fields, pb::Problem, t) =
    (map((C, s) -> add_buoyancy!(F[1], F[2], C, st.grid, s.buoyancy), st.C, ws.scalars); nothing)

# The derivative of the scalar `name` along the outward normal of `side`, at the centre of each of
# its faces in order along it, from the ghost beyond it: (ghost − cell)/h, h being the distance
# between their centres (the width of the cell next to the side), the gradient that the diffusive
# flux through the side uses. On a Neumann side it is the side's data. On a Dirichlet side it is
# first order in general, but second order where the scalar's normal second derivative vanishes:
# along a no-slip wall at rest held at a uniform value, without a source, the equation leaves
# ∂²c/∂n² = −∂²c/∂s² = 0. The ghosts must be up to date, as simulate leaves them.
"""
    wall_gradient(state, name, side)

The derivative of the scalar `name` along the outward normal of `side` (`:south`, `:east`, `:north`
or `:west`), as the diffusive flux through the side takes it: on MAC2 at the centre of each face
along the side, on the DGSEM at the nodes along it.
"""
function wall_gradient(st::Fields, name::Symbol, side::Symbol)
    C, g = st.C[name], st.grid
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    side === :west && return [(C[1, j] - C[2, j]) / gap(ax, 1) for j in 2:Ny+1]
    side === :east && return [(C[Nx+2, j] - C[Nx+1, j]) / gap(ax, Nx + 1) for j in 2:Ny+1]
    side === :south && return [(C[i, 1] - C[i, 2]) / gap(ay, 1) for i in 2:Nx+1]
    side === :north && return [(C[i, Ny+2] - C[i, Ny+1]) / gap(ay, Ny + 1) for i in 2:Nx+1]
    throw(ArgumentError("side must be :south, :east, :north or :west; got :$side"))
end

function scalar_error(d::AbstractMAC, st::Fields, pb::Problem, t)
    check_state_domain(st, pb)
    check_exact_scalars(pb)
    sc = scalars(pb)
    g = st.grid
    return map(st.C, sc) do C, s
        e = 0.0
        for j in 2:g.Ny+1, i in 2:g.Nx+1
            e = max(e, abs(C[i, j] - s.exact(centre(g, i, j)..., t)))
        end
        e
    end
end
