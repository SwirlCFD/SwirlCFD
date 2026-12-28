"""
    ConvectionScheme

How `MAC2` interpolates what the flow carries to the faces of the cells: `Central`, `Blend` or a
`Limiter`.
"""
abstract type ConvectionScheme end

"""
    Central()

Central differences: second order, and conserving kinetic energy, but oscillating where a layer is
thinner than the cells resolve.
"""
struct Central <: ConvectionScheme end

"""
    Blend(γ)

A fixed blend of central differences (γ = 0) and first-order upwind ones (γ = 1).
"""
struct Blend{T<:AbstractFloat} <: ConvectionScheme
    γ::T
    function Blend(γ::Real)
        0 <= γ <= 1 || throw(ArgumentError("γ must be in [0, 1]"))
        return new{typeof(float(γ))}(γ)
    end
end

# Value of the transported quantity at a face between cells with values a (low side)
# and b (high side); vel is the transporting velocity at that face.
@inline face(::Central, a, b, vel) = (a + b) / 2
@inline face(s::Blend, a, b, vel) = (a + b) / 2 - s.γ / 2 * sign(vel) * (b - a)

# Conservative convective terms  d(uu)/dx + d(vu)/dy  and  d(uv)/dx + d(vv)/dy, each as
# (fe - fw + r fn - r fs) / Δx with Δx and Δy the control volume's widths, r = Δx / Δy (grid.jl), on
# the unknown faces. Only the normal neighbours of a face on an open or wrapped side lie beyond the
# arrays (convected_u and convected_v, boundary.jl). The control volume of U[i, j] spans halves of
# the cells either side of face i, so the velocity carrying its flux through the north and south
# sides is their v weighted by the cells' widths (flux_mean, the plain mean on a uniform grid): the
# control volume then balances mass whenever both cells do, and central convection conserves
# kinetic energy on a stretched grid too, its convected values being plain means (Verstappen &
# Veldman 2003). Likewise for V's control volumes.
function convection!(Cu::AbstractMatrix, Cv::AbstractMatrix, U, V, g::Grid, s::ConvectionScheme)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; west, east, south, north) = g.ends
    each_cell(Cu, unknown_faces(west, east, Nx), 2:Ny+1) do i, j
        @inbounds begin
            Ue, Uw = convected_u(U, g, i + 1, j), convected_u(U, g, i - 1, j)
            ue = (U[i, j] + Ue) / 2;   uw = (Uw + U[i, j]) / 2
            vn = flux_mean(ax, i, V[i, j], V[i+1, j]);   vs = flux_mean(ax, i, V[i, j-1], V[i+1, j-1])
            fe = ue * face(s, U[i, j],  Ue, ue)
            fw = uw * face(s, Uw, U[i, j],  uw)
            fn = vn * face(s, U[i, j],   U[i, j+1], vn)
            fs = vs * face(s, U[i, j-1], U[i, j],   vs)
            dx = gap(ax, i)
            r = dx / width(ay, j)
            Cu[i, j] = (fe - fw + r * fn - r * fs) / dx
        end
    end
    each_cell(Cv, 2:Nx+1, unknown_faces(south, north, Ny)) do i, j
        @inbounds begin
            Vn, Vs = convected_v(V, g, i, j + 1), convected_v(V, g, i, j - 1)
            ue = flux_mean(ay, j, U[i, j], U[i, j+1]);   uw = flux_mean(ay, j, U[i-1, j], U[i-1, j+1])
            vn = (V[i, j] + Vn) / 2;   vs = (Vs + V[i, j]) / 2
            fe = ue * face(s, V[i, j],   V[i+1, j], ue)
            fw = uw * face(s, V[i-1, j], V[i, j],   uw)
            fn = vn * face(s, V[i, j],  Vn, vn)
            fs = vs * face(s, Vs, V[i, j],  vs)
            dx = width(ax, i)
            r = dx / gap(ay, j)
            Cv[i, j] = (fe - fw + r * fn - r * fs) / dx
        end
    end
    return nothing
end

# --- Flux-limited (TVD) high-resolution convection ----------------------------
# Generalises the fixed-γ `Blend` to a solution-adaptive slope limiter: second
# order where the solution is smooth, bounded (total-variation-diminishing) at
# sharp layers. Unlike central differencing it stays non-oscillatory at high
# cell-Reynolds-number |u|h/ν, so the cavity can be driven to Re ≫ 100.

"""
    Limiter <: ConvectionScheme

A flux-limited (TVD) scheme, second order where the solution is smooth and free of oscillations at
sharp layers: `VanLeer`, `Koren`, `Minmod`, `Superbee` or `MC`.
"""
abstract type Limiter <: ConvectionScheme end

"""
    VanLeer()

Van Leer's limiter, ψ(r) = (r + |r|)/(1 + |r|) for the ratio r of the slopes.
"""
struct VanLeer  <: Limiter end

"""
    Koren()

Koren's limiter, ψ(r) = max(0, min(2r, (1 + 2r)/3, 2)) for the ratio r of the slopes.
"""
struct Koren    <: Limiter end

"""
    Minmod()

The minmod limiter, ψ(r) = max(0, min(1, r)) for the ratio r of the slopes: the most diffusive of
the five.
"""
struct Minmod   <: Limiter end

"""
    Superbee()

The superbee limiter, ψ(r) = max(0, min(2r, 1), min(r, 2)) for the ratio r of the slopes: the least
diffusive of the five.
"""
struct Superbee <: Limiter end

"""
    MC()

The monotonized central limiter, ψ(r) = max(0, min(2r, (1 + r)/2, 2)) for the ratio r of the slopes.
"""
struct MC       <: Limiter end   # monotonized central

# ψ(r): slope limiter of the upwind-to-local gradient ratio r. Each gives ψ(r)=0
# for r ≤ 0 (no new extrema) and ψ(1)=1 (recovers 2nd-order central in smooth flow).
@inline limiter(::VanLeer,  r) = (r + abs(r)) / (1 + abs(r))
@inline limiter(::Minmod,   r) = max(zero(r), min(one(r), r))
@inline limiter(::Koren,    r) = max(zero(r), min(2r, (1 + 2r) / 3, 2one(r)))
@inline limiter(::Superbee, r) = max(zero(r), max(min(2r, one(r)), min(r, 2one(r))))
@inline limiter(::MC,       r) = max(zero(r), min(2r, (1 + r) / 2, 2one(r)))

# Array read that returns NaN out of bounds: next to a wall or an inflow, U along y and V along x
# have a ghost beyond the side but nothing beyond it, which marks the face as lying on the side.
@inline nanread(A, i, j) = checkbounds(Bool, A, i, j) ? (@inbounds A[i, j]) : eltype(A)(NaN)

# Limited value at the face between nodes L (index k) and R (index k+1), given the
# two further neighbours LL (k-1) and RR (k+2) and the transporting velocity. Without one of them
# (NaN) the face lies on a closed side, between a ghost and the cell next to it, whose mean is the
# side's own velocity.
@inline function facelim(s::Limiter, LL, L, R, RR, vel)
    isnan(LL + RR) && return (L + R) / 2
    if vel >= 0
        uU, uD, uUU = L, R, LL           # flow L → R: upwind is L, far-upwind LL
    else
        uU, uD, uUU = R, L, RR           # flow R → L: upwind is R, far-upwind RR
    end
    d = uD - uU
    iszero(d) && return uU                            # flat
    r = (uU - uUU) / d
    return uU + limiter(s, r) / 2 * d
end

# The same on a stretched axis, x = (a, bL, bR, c) being the distances from LL to L, from L to the
# face, from the face to R and from R to RR. r is the ratio of the slopes, each difference over the
# distance between its points, which is 1 on a linear profile however the widths jump, and the face's
# value lies ψ(r) times the slope from L to R away from the upwind one, at the face's own place: at
# r = 1 on the line from L to R, not at its middle as with central convection. Where the face lies
# nearer the downwind point than the upwind one, 2 ≥ ψ could carry the value past the downwind one,
# which bounds it; the bound on ψ is over 1, so it does not touch a smooth profile. A step within the
# limit of the narrowest cells keeps the scheme TVD, as on uniform ones: the flux difference over a
# cell of width w is at most 1 + w/d times the upwind difference, d the distance to the upwind point.
@inline facelim(s::Limiter, LL, L, R, RR, vel, ::Nothing) = facelim(s, LL, L, R, RR, vel)
@inline function facelim(s::Limiter, LL, L, R, RR, vel, (a, bL, bR, c)::NTuple{4, Real})
    isnan(LL + RR) && return (L + R) / 2
    uU, uD, uUU, b, far = vel >= 0 ? (L, R, LL, bL, a) : (R, L, RR, bR, c)
    d = uD - uU
    iszero(d) && return uU
    gap = bL + bR
    r = (uU - uUU) / d * (gap / far)
    return uU + min(b / gap * limiter(s, r), one(d)) * d
end

# These distances for the face f of a line of n cells between the values in cells f-1 … f+2 (U along
# y, V along x and the scalars), and for the centre of cell c between the values on faces c-2 … c+1
# (U along x, V along y). Beyond the arrays the widths go on as the values there do: a period away
# across a wrapped end; as the mirror image for the values in cells; and for those on faces, which
# lie a cell beyond (convected_u, limited_u), as wide as the cell next to the end.
@inline cell_distances(::UniformAxis, lo, hi, n, f) = nothing
@inline face_distances(::UniformAxis, lo, hi, n, c) = nothing
Base.@propagate_inbounds function cell_distances(a::StretchedAxis, lo, hi, n, f)
    before = f > 1 ? f - 1 : lo isa Wrapped ? n : 2
    after = f <= n ? f + 1 : hi isa Wrapped ? 2 : n
    return (gap(a, before), width(a, f) / 2, width(a, f + 1) / 2, gap(a, after))
end
Base.@propagate_inbounds function face_distances(a::StretchedAxis, lo, hi, n, c)
    before = c > 1 ? c - 1 : lo isa Wrapped ? n : 2
    after = c <= n + 1 ? c + 1 : hi isa Wrapped ? 3 : n + 1
    return (width(a, before), width(a, c) / 2, width(a, c) / 2, width(a, after))
end

# The far neighbours beyond the arrays are U's and V's along their faces (cell_index) as well as
# across them (limited_u, limited_v, boundary.jl).
function convection!(Cu::AbstractMatrix, Cv::AbstractMatrix, U, V, g::Grid, s::Limiter)
    Nx, Ny, ax, ay = g.Nx, g.Ny, g.xaxis, g.yaxis
    (; west, east, south, north) = g.ends
    cx(i) = cell_index(west, east, Nx, i)       # V along x, U along y: cells
    cy(j) = cell_index(south, north, Ny, j)
    Base.@propagate_inbounds along_x(i) = cell_distances(ax, west, east, Nx, i)       # face i, between cells
    Base.@propagate_inbounds along_y(j) = cell_distances(ay, south, north, Ny, j)
    Base.@propagate_inbounds across_x(i) = face_distances(ax, west, east, Nx, i)      # cell i, between faces
    Base.@propagate_inbounds across_y(j) = face_distances(ay, south, north, Ny, j)
    each_cell(Cu, unknown_faces(west, east, Nx), 2:Ny+1) do i, j
        @inbounds begin
            Ue, Uw = convected_u(U, g, i + 1, j), convected_u(U, g, i - 1, j)
            ue = (U[i, j] + Ue) / 2;   uw = (Uw + U[i, j]) / 2
            vn = flux_mean(ax, i, V[i, j], V[i+1, j]);   vs = flux_mean(ax, i, V[i, j-1], V[i+1, j-1])
            fe = ue * facelim(s, Uw, U[i, j], Ue, limited_u(U, V, g, i + 2, j), ue, across_x(i + 1))
            fw = uw * facelim(s, limited_u(U, V, g, i - 2, j), Uw, U[i, j], Ue, uw, across_x(i))
            fn = vn * facelim(s, U[i, j-1], U[i, j], U[i, j+1], nanread(U, i, cy(j + 2)), vn, along_y(j))
            fs = vs * facelim(s, nanread(U, i, cy(j - 2)), U[i, j-1], U[i, j], U[i, j+1], vs, along_y(j - 1))
            dx = gap(ax, i)
            r = dx / width(ay, j)
            Cu[i, j] = (fe - fw + r * fn - r * fs) / dx
        end
    end
    each_cell(Cv, 2:Nx+1, unknown_faces(south, north, Ny)) do i, j
        @inbounds begin
            Vn, Vs = convected_v(V, g, i, j + 1), convected_v(V, g, i, j - 1)
            ue = flux_mean(ay, j, U[i, j], U[i, j+1]);   uw = flux_mean(ay, j, U[i-1, j], U[i-1, j+1])
            vn = (V[i, j] + Vn) / 2;   vs = (Vs + V[i, j]) / 2
            fe = ue * facelim(s, V[i-1, j], V[i, j], V[i+1, j], nanread(V, cx(i + 2), j), ue, along_x(i))
            fw = uw * facelim(s, nanread(V, cx(i - 2), j), V[i-1, j], V[i, j], V[i+1, j], uw, along_x(i - 1))
            fn = vn * facelim(s, Vs, V[i, j], Vn, limited_v(U, V, g, i, j + 2), vn, across_y(j + 1))
            fs = vs * facelim(s, limited_v(U, V, g, i, j - 2), Vs, V[i, j], Vn, vs, across_y(j))
            dx = width(ax, i)
            r = dx / gap(ay, j)
            Cv[i, j] = (fe - fw + r * fn - r * fs) / dx
        end
    end
    return nothing
end