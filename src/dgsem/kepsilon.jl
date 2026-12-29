# The k-ε models (turbulence.jl) on the DGSEM: the standard model without wall functions, and Launder and
# Sharma's and Chien's low-Reynolds-number ones. k and ε (or ε̃) sit at the velocity nodes, each with
# its lines and side data (DGScalar), and are transported as ν̃ is (dgsem/turbulence.jl).
#
# A polynomial may undershoot zero where they fall steeply. Where k or ε falls below a thousandth of its
# mean in an element after a stage, it is scaled toward the mean until it no longer does
# (limit_negative!). Without this, turbulence growing back from a low level did not spread through a
# channel on coarse meshes, as ν_t and the production vanish where either is not positive; and with
# zero as the least value, ε came out at rounding error, 10⁻¹⁹, where k was 10⁻⁶, and k²/ε blew up.
# Where both are positive the destruction, implicit, cannot take them below zero.
#
# A low-Reynolds-number model's k and ε̃ are held at the walls' values, zero by default, at the nodes on
# a no-slip wall. Their terms are 0/0 there, and the limit of Launder and Sharma's D, set by the nodes next
# to the wall alone, drove k at the wall to -0.6 u_τ² with nothing to stop it. D takes the gradient of
# √k, which is smooth up to the wall where k grows as y².
struct DGKEpsilon{B, C, F}
    bcs::B                      # (k = sides, ε = sides)
    ck::C                       # the lines and side data of k and ε
    cε::C
    cr::C                       # and those of √k
    fk::F                       # their solvers (I - c Lv ⊕ Lv)⁻¹
    fε::F
    d::Matrix{Float64}          # the distance to the nearest wall at the nodes, zero on one
    wall::Matrix{Int}           # which it is: 1 to 4 for south, north, west and east, 0 for none
    held::NTuple{4, Bool}       # whether k and ε̃ are held on each
    uτ::NTuple{4, Vector{Float64}}  # the friction velocity along each
    yp::Matrix{Float64}         # y⁺ at the nodes
    G::Matrix{Float64}          # γ̇² there
    H::Matrix{Float64}          # |∇∇u|²
    q::Matrix{Float64}          # |∇√k|²
    R::Matrix{Float64}          # √k
    Dk::Matrix{Float64}         # the diffusivities
    Dε::Matrix{Float64}
    kx::Matrix{Float64}         # the gradients, then the fluxes
    ky::Matrix{Float64}
    εx::Matrix{Float64}
    εy::Matrix{Float64}
    Kk::Matrix{Float64}         # the convection of the stage and of the one before
    Kkold::Matrix{Float64}
    Kε::Matrix{Float64}
    Kεold::Matrix{Float64}
    rk::Matrix{Float64}         # the terms of k and ε but for the diffusion
    rε::Matrix{Float64}
    ak::Matrix{Float64}         # 1 + h times the rates at which they are destroyed
    aε::Matrix{Float64}
    S::Matrix{Float64}          # the diffusion, then the increment
    Sk::Matrix{Float64}         # the model's sources at the step's start
    Sε::Matrix{Float64}
    B::Matrix{Float64}          # the buoyancy's production per unit of ν_t, and C3 times it
    B3::Matrix{Float64}
    kold::Matrix{Float64}       # k and ε before the step, for the residual
    εold::Matrix{Float64}
end

const WALL_SIDES = (:south, :north, :west, :east)       # in the order of DGKEpsilon's

function turbulence_workspace(d::DGSEM, m::AbstractKEpsilon, pb, mesh::DGMesh, solver)
    flow, lines = boundary_conditions(pb), DGLine[mesh.x, mesh.y, mesh.xt, mesh.yt]
    bcs = turbulence_bcs(m, flow)
    ck, cε, cr = (scalar_line(d, lines, domain(pb)..., c) for c in (bcs.k, bcs.ε, bcs.k))
    # the standard model has no terms of the walls' own
    low_re = m isa LowReKEpsilon
    held = Tuple(low_re && flow[side] isa NoSlip for side in WALL_SIDES)
    for (side, h) in zip(WALL_SIDES, held)
        h && !(bcs.k[side] isa Dirichlet && bcs.ε[side] isa Dirichlet) &&
            throw(ArgumentError("on the DGSEM a low-Reynolds-number k-ε model takes Dirichlet conditions on a no-slip wall; " *
                                "the $side side has none for k or ε"))
    end
    dist = low_re ? wall_distances(mesh, flow, nothing) : fill(Inf, mesh.x.N, mesh.y.N)
    M, N = size(dist)
    # exactly zero on the walls, whose nodes are held
    held[1] && (dist[:, 1] .= 0.0)
    held[2] && (dist[:, N] .= 0.0)
    held[3] && (dist[1, :] .= 0.0)
    held[4] && (dist[M, :] .= 0.0)
    return DGKEpsilon(bcs, ck, cε, cr, solver(ck), solver(cε), dist, nearest_walls(mesh, flow), held,
                      wall_buffers(M, N), (field(mesh) for _ in 11:fieldcount(DGKEpsilon))...)
end

function nearest_walls(m::DGMesh, flow)
    wall(side, s) = flow[side] isa NoSlip ? s : Inf
    nearest(x, y) = ((s, i) = findmin((wall(:south, y), wall(:north, m.y.L - y), wall(:west, x), wall(:east, m.x.L - x)));
                     isfinite(s) ? i : 0)
    return [nearest(x, y) for x in m.x.x, y in m.y.x]
end

turbulence_arrays(m::DGMesh, ::AbstractKEpsilon) = (k = field(m), ε = field(m))

# y⁺ = u_τ d/ν at the nodes for Chien's model, u_τ² = ν |∂u_t/∂n| at the point nearest on the nearest wall.
nodal_yplus!(tf::DGKEpsilon, m, uy, vx, ν) = nodal_yplus!(tf.yp, tf.uτ, tf.d, tf.wall, m, uy, vx, ν)
function nodal_yplus!(yp, uτ, d, wall, ::ChienKEpsilon, uy, vx, ν)
    M, N = size(yp)
    @inbounds for I in 1:M
        uτ[1][I], uτ[2][I] = sqrt(ν * abs(uy[I, 1])), sqrt(ν * abs(uy[I, N]))
    end
    @inbounds for J in 1:N
        uτ[3][J], uτ[4][J] = sqrt(ν * abs(vx[1, J])), sqrt(ν * abs(vx[M, J]))
    end
    @inbounds for J in 1:N, I in 1:M
        w = wall[I, J]
        yp[I, J] = w == 0 ? Inf : uτ[w][w <= 2 ? I : J] * d[I, J] / ν
    end
    return nothing
end
nodal_yplus!(yp, uτ, d, wall, ::AbstractKEpsilon, uy, vx, ν) = nothing

@inline nodal_eddy_viscosity(m::KEpsilon, k, ε, ν, yp) = k > 0 && ε > 0 ? eddy_viscosity(m, k, ε) : 0.0
@inline nodal_eddy_viscosity(m::LowReKEpsilon, k, ε, ν, yp) = k > 0 && ε > 0 ? eddy_viscosity(m, k, ε, ν, yp) : 0.0
@inline nodal_f2(::KEpsilon, k, ε, ν) = 1.0
@inline nodal_f2(m::LowReKEpsilon, k, ε, ν) = damping_2(m.damping, k^2 / (ν * ε))

# The near-wall terms of k's equation and ε's at a node off the walls, each as its value Q and the rate A of
# the part that destroys the field.
@inline near_wall(::KEpsilon, k, ε, νt, ν, d, yp, H, q) = (0.0, 0.0, 0.0, 0.0)
@inline function near_wall(::LaunderSharmaKEpsilon, k, ε, νt, ν, d, yp, H, q)
    D = 2ν * q
    return (k > 0 ? (-D, D / k) : (0.0, 0.0))..., 2ν * νt * H, 0.0
end
@inline function near_wall(::ChienKEpsilon, k, ε, νt, ν, d, yp, H, q)
    a, b = 2ν / d^2, 2ν / d^2 * exp(-yp / 2)
    return -a * k, a, -b * ε, b
end

# q = |∇√k|² at the nodes.
root!(g, c) = (@. g = sqrt(max(c, 0.0)); nothing)
function root_gradient!(q, tf::DGKEpsilon, k, c::DGScalar, gx, gy)
    (; R, cr) = tf
    @. R = sqrt(max(k, 0.0))
    root!(cr.south, c.south)                            # of a Neumann side's nothing is read
    root!(cr.east, c.east)
    root!(cr.north, c.north)
    root!(cr.west, c.west)
    scalar_gradient!(gx, gy, R, cr)
    @. q = gx^2 + gy^2
    return nothing
end

# --- The step -------------------------------------------------------------------------------------
function start_turbulence!(tf::DGKEpsilon, m, ws::DGWorkspace, st::DGState, pb, t)
    copyto!(tf.kold, st.T.k)
    copyto!(tf.εold, st.T.ε)
    ux, uy, vx, vy = tf.kx, tf.ky, tf.εx, tf.εy
    velocity_gradient!(ux, uy, vx, vy, st, ws.sides)
    @. tf.G = 2ux^2 + 2vy^2 + (uy + vx)^2
    nodal_yplus!(tf, m, uy, vx, viscosity(pb))
    if m isa LaunderSharmaKEpsilon
        # the squares of the second derivatives, the mixed ones counted twice
        fill!(tf.H, 0.0)
        x, y, S = st.mesh.x, st.mesh.y, tf.S
        for (cx, cy) in ((ux, uy), (vx, vy))
            along_x!(S, x.Dc, cx)
            @. tf.H += S^2
            along_y!(S, cx, y.Dc)
            @. tf.H += 2S^2
            along_y!(S, cy, y.Dc)
            @. tf.H += S^2
        end
    end
    buoyancy_production!(tf, ws, st, pb)
    if m.sources !== nothing
        nodal_source!(tf.Sk, st.mesh, m.sources.k, t)
        nodal_source!(tf.Sε, st.mesh, m.sources.ε, t)
    end
    return nothing
end

# A step h of k and ε from the time t, with ν̃'s stages (dgsem/turbulence.jl).
function turbulence_substep!(st::DGState, tf::DGKEpsilon, ws::DGWorkspace, m::AbstractKEpsilon, ν, h, t)
    k, ε = st.T.k, st.T.ε
    (; ck, cε, d, yp, G, H, q, Dk, Dε, kx, ky, εx, εy, Kk, Kkold, Kε, Kεold, rk, rε, ak, aε, S, Sk, Sε, B, B3) = tf
    for (γ, ρ) in zip(RK3_γ, RK3_ρ)
        α = γ + ρ
        t += α * h
        scalar_side_data!(ck, tf.bcs.k, t)
        scalar_side_data!(cε, tf.bcs.ε, t)
        copyto!(Kkold, Kk)
        copyto!(Kεold, Kε)
        if m isa LowReKEpsilon
            hold_walls!(k, ck, tf.held)
            hold_walls!(ε, cε, tf.held)
        end
        convect_scalar!(Kk, k, ws.ur, ws.vr, ck)
        convect_scalar!(Kε, ε, ws.ur, ws.vr, cε)
        m isa LaunderSharmaKEpsilon && root_gradient!(q, tf, k, ck, kx, ky)
        Dk0, Dε0 = 0.0, 0.0
        @inbounds for I in eachindex(k)
            if d[I] == 0                            # held on a wall
                rk[I], rε[I], ak[I], aε[I], Dk[I], Dε[I] = 0.0, 0.0, 1.0, 1.0, ν, ν
                continue
            end
            kI, εI = k[I], ε[I]
            both = kI > 0 && εI > 0
            νt = both ? nodal_eddy_viscosity(m, kI, εI, ν, yp[I]) : 0.0
            rate = both ? εI / kI : 0.0
            f2 = both ? nodal_f2(m, kI, εI, ν) : 0.0
            Dk[I], Dε[I] = ν + νt / m.σk, ν + νt / m.σε
            Dk0, Dε0 = max(Dk0, Dk[I]), max(Dε0, Dε[I])
            P, b = νt * G[I], νt * B[I]
            Qk, Ak, Qε, Aε = near_wall(m, kI, εI, νt, ν, d[I], yp[I], H[I], q[I])
            bε = m.C1 * rate * νt * B3[I]
            Ak += rate + (b < 0 ? -b / kI : 0.0)
            Aε += m.C2 * f2 * rate + (bε < 0 ? -bε / εI : 0.0)
            rk[I] = α * (P + b - rate * kI + Qk + Sk[I]) - γ * Kk[I] - ρ * Kkold[I]
            rε[I] = α * (rate * (m.C1 * P - m.C2 * f2 * εI) + bε + Qε + Sε[I]) - γ * Kε[I] - ρ * Kεold[I]
            ak[I], aε[I] = 1 + α * h * Ak, 1 + α * h * Aε
        end
        scalar_gradient!(kx, ky, k, ck)
        diffusion!(S, k, Dk, kx, ky, ck)
        @. S = ifelse(d > 0, S, 0.0)
        increment!(k, S, rk, ak, tf.fk, h, α, Dk0)
        scalar_gradient!(εx, εy, ε, cε)
        diffusion!(S, ε, Dε, εx, εy, cε)
        @. S = ifelse(d > 0, S, 0.0)
        increment!(ε, S, rε, aε, tf.fε, h, α, Dε0)
        limit_negative!(k, d, st.mesh)
        limit_negative!(ε, d, st.mesh)
        if m isa LowReKEpsilon
            hold_walls!(k, ck, tf.held)
            hold_walls!(ε, cε, tf.held)
        end
    end
    return nothing
end

# Where C falls below LEAST_FRACTION of an element's mean at a node off the walls held, scale its
# departure from the mean so that it does not (as Zhang & Shu 2010 keep a density positive), which keeps
# the mean; an element whose mean is not positive is set to zero. A field resolved up to a wall, where it
# grows as y², stays above that at p up to about 12, and is left as it is.
const LEAST_FRACTION = 1e-3
function limit_negative!(C, d, m::DGMesh)
    x, y = m.x, m.y
    @inbounds for f in 1:y.K, e in 1:x.K
        Is, Js, lo, mean = element(e, x.n), element(f, y.n), Inf, 0.0
        for J in Js, I in Is
            d[I, J] > 0 && (lo = min(lo, C[I, J]))
            mean += x.ω[I] * y.ω[J] * C[I, J]
        end
        mean = max(mean / (x.h[e] * y.h[f]), 0.0)
        least = LEAST_FRACTION * mean
        lo < least || continue
        θ = mean > 0 ? (mean - least) / (mean - lo) : 0.0
        for J in Js, I in Is
            C[I, J] = max(mean + θ * (C[I, J] - mean), least)
        end
    end
    return nothing
end

# C at the nodes on the sides held, as c's sides give it.
function hold_walls!(C, c::DGScalar, held)
    M, N = size(C)
    held[1] && (view(C, :, 1) .= c.south)
    held[2] && (view(C, :, N) .= c.north)
    held[3] && (view(C, 1, :) .= c.west)
    held[4] && (view(C, M, :) .= c.east)
    return nothing
end

turbulence_change(tf::DGKEpsilon, st, pb) =
    max(relative_change(st.T.k, tf.kold, velocity_scale(pb)^2),
        relative_change(st.T.ε, tf.εold, velocity_scale(pb)^3 / min(domain(pb)...)))
diffusion_buffers(tf::DGKEpsilon) = (tf.Dk, tf.kx, tf.ky)

function nodal_viscosity!(ν, st::DGState, ux, uy, vx, vy, model::AbstractKEpsilon, pb, t, tf)
    (; k, ε), ν0, νmax = st.T, viscosity(pb), 0.0
    nodal_yplus!(tf, model, uy, vx, ν0)
    @inbounds for I in eachindex(ν)
        n = ν0 + nodal_eddy_viscosity(model, k[I], ε[I], ν0, tf.yp[I])
        ν[I], νmax = n, max(νmax, n)
    end
    return νmax
end

# As the k-ω models' (komega.jl).
function nodal_eddy_viscosity(st::DGState, m::AbstractKEpsilon, pb)
    mesh, flow, ν = st.mesh, boundary_conditions(pb), viscosity(pb)
    sides = flow_sides(mesh, flow)
    side_data!(sides, flow, mesh, 0.0)
    ux, uy, vx, vy, yp = (field(mesh) for _ in 1:5)
    velocity_gradient!(ux, uy, vx, vy, st, sides)
    M, N = size(yp)
    nodal_yplus!(yp, wall_buffers(M, N), wall_distances(mesh, flow, nothing), nearest_walls(mesh, flow), m, uy, vx, ν)
    return map((k, ε, y) -> nodal_eddy_viscosity(m, k, ε, ν, y), st.T.k, st.T.ε, yp)
end
wall_buffers(M, N) = (zeros(M), zeros(M), zeros(N), zeros(N))
