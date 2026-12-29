# The k-ω models (komega.jl) on the DGSEM: k and ω at the velocity nodes, each with its lines and side
# data (DGScalar), transported as ν̃ is (turbulence.jl).
#
# ω varies over orders of magnitude next to a wall, and no polynomial of high degree through its values
# would stay positive. Its logarithm is what is transported instead (Bassi, Ghidoni, Perbellini,
# Rebay et al. 2014): with L = ln ω its equation over ω is
#   ∂L/∂t + u·∇L = ∇·(D_ω ∇L) + D_ω |∇L|² + P_ω/ω - β ω + (cross-diffusion)/ω,
# and ω = exp(L) at the nodes is positive whatever L. The state holds ω.
#
# k may undershoot zero. There ν_t and its production vanish, and its destruction β* ω k pushes it back
# up, so nothing is clipped, as for ν̃.
#
# With the wall treatment the nodes next to a no-slip side keep ω's value in the sublayer, 6ν/(β y²), as
# the cells there do on MAC2. On the wall itself ω is infinite, and no finite value of L there alone
# gives ω its height in the first element: it came out at a third of it with the first node's value on
# the wall, and the channel's bulk velocity a tenth too low. L on the wall is the extrapolated
# value of the element's other nodes (held_omega).
struct DGKOmega{B, C, F}
    bcs::B                      # (k = sides, ω = sides), ω's with the wall treatment's values
    ck::C                       # the lines and side data of k and of L
    cω::C
    fk::F                       # their solvers (I - c Lv ⊕ Lv)⁻¹
    fω::F
    d::Matrix{Float64}          # the distance to the nearest wall at the nodes
    Lw::Matrix{Float64}         # ln ω where the wall treatment holds it, -Inf elsewhere (held_omega)
    G::Matrix{Float64}          # γ̇² there
    Ω::Matrix{Float64}          # and the vorticity's magnitude
    L::Matrix{Float64}          # ln ω
    Dk::Matrix{Float64}         # the diffusivities
    Dω::Matrix{Float64}
    kx::Matrix{Float64}         # the gradients, then the fluxes
    ky::Matrix{Float64}
    Lx::Matrix{Float64}
    Ly::Matrix{Float64}
    Kk::Matrix{Float64}         # the convection of the stage and of the one before
    Kkold::Matrix{Float64}
    KL::Matrix{Float64}
    KLold::Matrix{Float64}
    rk::Matrix{Float64}         # the terms of k and L but for the diffusion
    rL::Matrix{Float64}
    ak::Matrix{Float64}         # 1 + h times the rates at which they are destroyed
    aL::Matrix{Float64}
    S::Matrix{Float64}          # the diffusion, then the increment
    Sk::Matrix{Float64}         # the model's sources at the step's start
    Sω::Matrix{Float64}
    B::Matrix{Float64}          # the buoyancy's production per unit of ν_t, and the part ω takes
    B3::Matrix{Float64}
    kold::Matrix{Float64}       # k and ω before the step, for the residual
    ωold::Matrix{Float64}
end

function turbulence_workspace(d::DGSEM, m::AbstractKOmega, pb, mesh::DGMesh, solver)
    flow, lines = boundary_conditions(pb), DGLine[mesh.x, mesh.y, mesh.xt, mesh.yt]
    b = turbulence_bcs(m, flow)
    # a wall that holds ω gives L there its value (log_data!)
    wall(s) = m.wall_treatment && flow[s] isa NoSlip ? Dirichlet(1.0) : b.ω[s]
    bcs = (k = b.k, ω = (south = wall(:south), east = wall(:east), north = wall(:north), west = wall(:west)))
    ck, cω = (scalar_line(d, lines, domain(pb)..., c) for c in bcs)
    return DGKOmega(bcs, ck, cω, solver(ck), solver(cω), wall_distances(mesh, flow, wall_distance(pb)),
                    held_omega(mesh, m, flow, viscosity(pb)), (field(mesh) for _ in 1:24)...)
end

# With the wall treatment, L at the nodes it is held at and -Inf at the others: next to each no-slip wall,
# at the distance y₁, the logarithm of ω's sublayer value 6ν/(β y²), and on the wall the value there of the
# polynomial of degree p - 1 that takes this logarithm at the other nodes of the wall's element. Where
# two walls hold a node, the larger value.
function held_omega(mesh::DGMesh, m::AbstractKOmega, flow, ν)
    Lw = fill(-Inf, mesh.x.N, mesh.y.N)
    m.wall_treatment || return Lw
    c, x, y = log(6ν / wall_β(m)), mesh.x, mesh.y
    # wall and next: the nodes on the wall and next to it, d the distances of its element's others
    function hold!(wall, next, d)
        wall .= max.(wall, c - 2dot(extrapolation(d), log.(d)))
        next .= max.(next, c - 2log(d[1]))
    end
    flow.south isa NoSlip && hold!(view(Lw, :, 1), view(Lw, :, 2), y.x[2:y.n])
    flow.north isa NoSlip && hold!(view(Lw, :, y.N), view(Lw, :, y.N - 1), y.L .- y.x[y.N-1:-1:y.N-y.n+1])
    flow.west isa NoSlip && hold!(view(Lw, 1, :), view(Lw, 2, :), x.x[2:x.n])
    flow.east isa NoSlip && hold!(view(Lw, x.N, :), view(Lw, x.N - 1, :), x.L .- x.x[x.N-1:-1:x.N-x.n+1])
    return Lw
end
# The weights over the points d that give at 0 the value of the polynomial through them.
extrapolation(d) = [prod((d[j] / (d[j] - d[i]) for j in eachindex(d) if j != i); init = 1.0) for i in eachindex(d)]

# The side data of L = ln ω from ω's: ln of a value, or L's own where it is held, and an outward
# derivative over ω there.
function log_side_data!(c::DGScalar, bcs, L, Lw, t)
    scalar_side_data!(c, bcs, t)
    M, N = size(L)
    log_data!(c.south, bcs.south, view(L, :, 1), view(Lw, :, 1))
    log_data!(c.north, bcs.north, view(L, :, N), view(Lw, :, N))
    log_data!(c.west, bcs.west, view(L, 1, :), view(Lw, 1, :))
    log_data!(c.east, bcs.east, view(L, M, :), view(Lw, M, :))
    return nothing
end
log_data!(g, ::Dirichlet, L, Lw) = (@. g = ifelse(Lw > -Inf, Lw, log(g)); nothing)
log_data!(g, ::Neumann, L, Lw) = (@. g *= exp(-L); nothing)
log_data!(g, ::Periodic, L, Lw) = nothing

turbulence_arrays(m::DGMesh, ::AbstractKOmega) = (k = field(m), ω = field(m))

# ν_t at a node from k, ω and the velocity's γ̇² and Ω there; on a wall SST's F2 is 1, its limit.
@inline nodal_eddy_viscosity(m::KOmega, k, ω, G, Ω, d, ν) = eddy_viscosity(m, k, ω, G)
@inline nodal_eddy_viscosity(m::KOmegaSST, k, ω, G, Ω, d, ν) =
    eddy_viscosity(m, k, ω, m.limiter === :strain ? sqrt(G) : Ω, d > 0 ? sst_F2(m, k, ω, d, ν) : 1.0)

# SST's F1 at a node, 1 on a wall; the diffusivities of k and ω, and the terms of L's equation at a node:
# ω's production, destruction and cross-diffusion, each over ω, kL = ∇k·∇L being ∇k·∇ω/ω.
@inline nodal_F1(m::KOmega, k, ω, d, ν, kL) = 1.0
@inline nodal_F1(m::KOmegaSST, k, ω, d, ν, kL) = d > 0 ? sst_F1(m, k, ω, d, ν, kL * ω) : 1.0
@inline function nodal_diffusivities(m::KOmega, k, ω, νt, F1, ν)
    r = max(k, 0.0) / ω
    return ν + m.σk * r, ν + m.σω * r
end
@inline nodal_diffusivities(m::KOmegaSST, k, ω, νt, F1, ν) =
    (ν + blend(F1, m.σk1, m.σk2) * νt, ν + blend(F1, m.σω1, m.σω2) * νt)
@inline log_omega_terms(m::KOmega, ω, G, F1, kL) =
    (m.γ * G / max(ω, m.Clim * sqrt(G / m.βstar)), m.β0 * ω, m.σd0 * max(kL, 0.0) / ω, m.γ)
@inline function log_omega_terms(m::KOmegaSST, ω, G, F1, kL)
    γ = blend(F1, m.γ1, m.γ2)
    return γ * G / ω, blend(F1, m.β1, m.β2) * ω, 2(1 - F1) * m.σω2 * kL / ω, γ
end

# --- The step -------------------------------------------------------------------------------------
# A step h of k and L from the time t: the stages, and the linearly implicit diffusion and terms, are ν̃'s
# (turbulence.jl). L's terms change by at most their rate: production raises and destruction lowers ln ω
# by no more than 1 a stage, however long it is.
function turbulence_substep!(st::DGState, tf::DGKOmega, ws::DGWorkspace, m::AbstractKOmega, ν, h, t)
    k, ω = st.T.k, st.T.ω
    (; ck, cω, d, G, Ω, Lw, L, Dk, Dω, kx, ky, Lx, Ly, Kk, Kkold, KL, KLold, rk, rL, ak, aL, S, Sk, Sω, B, B3) = tf
    for (γ, ρ) in zip(RK3_γ, RK3_ρ)
        α = γ + ρ
        t += α * h
        scalar_side_data!(ck, tf.bcs.k, t)
        log_side_data!(cω, tf.bcs.ω, L, Lw, t)
        copyto!(Kkold, Kk)
        copyto!(KLold, KL)
        convect_scalar!(Kk, k, ws.ur, ws.vr, ck)
        convect_scalar!(KL, L, ws.ur, ws.vr, cω)
        scalar_gradient!(kx, ky, k, ck)
        scalar_gradient!(Lx, Ly, L, cω)
        Dk0, Dω0 = 0.0, 0.0
        @inbounds for I in eachindex(k)
            kI, ωI, GI = k[I], ω[I], G[I]
            kL = kx[I] * Lx[I] + ky[I] * Ly[I]
            n = nodal_eddy_viscosity(m, kI, ωI, GI, Ω[I], d[I], ν)
            F1 = nodal_F1(m, kI, ωI, d[I], ν, kL)
            Dk[I], Dω[I] = nodal_diffusivities(m, kI, ωI, n, F1, ν)
            Dk0, Dω0 = max(Dk0, Dk[I]), max(Dω0, Dω[I])
            P = n * GI
            Pk = m.production_limiter ? min(P, 20 * m.βstar * ωI * max(kI, 0.0)) : P
            Pω, Eω, C, γω = log_omega_terms(m, ωI, GI, F1, kL)
            # the buoyancy's: ν_t B in k's equation, and (ν_t/k)((γ + 1) B3 - B) in L's
            b = n * B[I]
            bω = n > 0 ? n / kI * ((γω + 1) * B3[I] - B[I]) : 0.0
            Ak, AL = m.βstar * ωI, Pω + Eω + abs(C) + abs(bω)
            b < 0 && (Ak -= b / kI)
            rk[I] = α * (Pk + b - m.βstar * ωI * kI + Sk[I]) - γ * Kk[I] - ρ * Kkold[I]
            rL[I] = α * (Pω - Eω + C + bω + Dω[I] * (Lx[I]^2 + Ly[I]^2) + Sω[I] / ωI) - γ * KL[I] - ρ * KLold[I]
            ak[I], aL[I] = 1 + α * h * Ak, 1 + α * h * AL
        end
        diffusion!(S, k, Dk, kx, ky, ck)
        increment!(k, S, rk, ak, tf.fk, h, α, Dk0)
        diffusion!(S, L, Dω, Lx, Ly, cω)
        @. S = ifelse(Lw > -Inf, 0.0, S)            # no increment where L is held
        @. rL = ifelse(Lw > -Inf, 0.0, rL)
        increment!(L, S, rL, aL, tf.fω, h, α, Dω0)
        @. L = ifelse(Lw > -Inf, Lw, L)
        @. ω = exp(L)
    end
    return nothing
end

# --- The step ---------------------------------------------------------------------------------------
# What the substeps take from the step's flow: γ̇², Ω and the buoyancy's production at its end, k, ω and
# their sources at its start t.
function start_turbulence!(tf::DGKOmega, m, ws::DGWorkspace, st::DGState, pb, t)
    (; k, ω) = st.T
    copyto!(tf.kold, k)
    copyto!(tf.ωold, ω)
    @. tf.L = ifelse(tf.Lw > -Inf, tf.Lw, log(ω))
    ux, uy, vx, vy = tf.kx, tf.ky, tf.Lx, tf.Ly
    velocity_gradient!(ux, uy, vx, vy, st, ws.sides)
    @. tf.G = 2ux^2 + 2vy^2 + (uy + vx)^2
    @. tf.Ω = abs(vx - uy)
    buoyancy_production!(tf, ws, st, pb)
    if m.sources !== nothing
        nodal_source!(tf.Sk, st.mesh, m.sources.k, t)
        nodal_source!(tf.Sω, st.mesh, m.sources.ω, t)
    end
    return nothing
end

# The buoyancy's production per unit of ν_t in tf.B, and C3 times it in tf.B3, tf the k-ω or k-ε models'.
function buoyancy_production!(tf, ws::DGWorkspace, st::DGState, pb)
    has_buoyancy(pb) || return nothing
    fill!(tf.B, 0.0)
    fill!(tf.B3, 0.0)
    map((C, c, s) -> nodal_buoyancy_production!(tf, C, c, s, st, ws.sides, boundary_conditions(pb)), st.C, st.cs, ws.scalars)
    return nothing
end

# A scalar's part of them (as add_buoyancy_production!, mac/turbulence.jl). C3 depends on the velocity's
# direction, which on a wall at rest the slip that the weak condition leaves would set: a node on a wall
# takes the wall's velocity.
function nodal_buoyancy_production!(tf, C, c::DGScalar, s::Scalar, st::DGState, sides, flow)
    s.buoyancy === nothing && return nothing
    bx, by = buoyancy_vector(s.buoyancy)
    nb = hypot(bx, by)
    nb > 0 || return nothing
    ex, ey = bx / nb, by / nb
    (; B, B3, kx, ky) = tf
    scalar_gradient!(kx, ky, C, c)
    @inbounds for I in CartesianIndices(B)
        b = -(bx * kx[I] + by * ky[I]) / s.turbulent_prandtl
        u, v = velocity_at_node(st, sides, flow, Tuple(I)...)
        along, across = abs(u * ex + v * ey), abs(u * ey - v * ex)
        B[I] += b
        B3[I] += tanh(along / max(across, floatmin())) * b
    end
    return nothing
end
@inline function velocity_at_node(st::DGState, s, flow, I, J)
    M, N = size(st.U)
    @inbounds begin
        J == 1 && flow.south isa NoSlip && return s.south.t[I], s.south.n[I]
        J == N && flow.north isa NoSlip && return s.north.t[I], s.north.n[I]
        I == 1 && flow.west isa NoSlip && return s.west.n[J], s.west.t[J]
        I == M && flow.east isa NoSlip && return s.east.n[J], s.east.t[J]
        return st.U[I, J], st.V[I, J]
    end
end

turbulence_change(tf::DGKOmega, st, pb) =
    max(relative_change(st.T.k, tf.kold, velocity_scale(pb)^2),
        relative_change(st.T.ω, tf.ωold, velocity_scale(pb) / min(domain(pb)...)))
diffusion_buffers(tf::DGKOmega) = (tf.Dk, tf.kx, tf.ky)

# ν_t at the nodes, from the gradient of the state's velocity and the sides' data at t = 0.
function nodal_eddy_viscosity(st::DGState, m::AbstractKOmega, pb)
    mesh, flow, ν = st.mesh, boundary_conditions(pb), viscosity(pb)
    sides = flow_sides(mesh, flow)
    side_data!(sides, flow, mesh, 0.0)
    ux, uy, vx, vy = (field(mesh) for _ in 1:4)
    velocity_gradient!(ux, uy, vx, vy, st, sides)
    d = wall_distances(mesh, flow, wall_distance(pb))
    return map(st.T.k, st.T.ω, ux, uy, vx, vy, d) do k, ω, ux, uy, vx, vy, d
        nodal_eddy_viscosity(m, k, ω, 2ux^2 + 2vy^2 + (uy + vx)^2, abs(vx - uy), d, ν)
    end
end
