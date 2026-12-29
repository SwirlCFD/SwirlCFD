# The Spalart–Allmaras model (spalart_allmaras.jl) on the DGSEM: ν̃ is of degree p at the velocity
# nodes, laid out as a scalar with its lines and side data (DGScalar, dgsem.jl). The momentum takes
# the stress of properties.jl with ν + ν_t at the nodes.
#
# Convection is the scalars' (scalars.jl), carried by the reconstructed velocity. The diffusion
# ∇·(D ∇ν̃), D = (ν + ν̃)/σ at the nodes, is built as the stress is: the gradient in strong form with
# the central flux and the sides' data, the flux D ∇ν̃ and its divergence likewise, and the penalty that
# makes the whole the SIPG Laplacian's where D is constant. The terms take the same gradient for
# (cb2/σ) |∇ν̃|² and the vorticity from the velocity's.
#
# A polynomial of high degree undershoots zero where ν̃ falls steeply, at the edge of a boundary layer
# or on a coarse mesh. ν̃ then follows the equation that Allmaras, Johnson & Spalart (2012) continue the
# model with below zero (sa_terms), whose terms all push ν̃ back up, and ν_t is zero there. No
# value is clipped, so the scheme keeps its order and a steady state stays one.
#
# On a wall the terms' rates are 0/0. In the sublayer ν̃ grows as y, and with fv2 = fw = r = 1 and
# S̃ ν̃ = (ν̃/κd)² there, production less destruction tends to (cb1/κ² - cw1) (∂ν̃/∂n)²: that is taken at
# the nodes on a wall.
#
# After each step of the flow ν̃ takes one of its own, or several (advance_turbulence!), with the new
# velocity. Its substeps are RK3's in Spalart, Moser & Rogers's form for the convection, and on each
# stage of length h the diffusion and the terms Q are linearly implicit,
#   (1 + h A) (I - h D₀ Lv) δ = h (-convection + ∇·(D ∇ν̃) + Q),  ν̃ += δ,
# D₀ the largest D and Lv the constant-coefficient Laplacian that fast diagonalization inverts, and A
# the rate at which the terms destroy ν̃, as MAC2 takes it (mac/spalart_allmaras.jl). Each factor
# damps, whatever h, and where the right-hand side vanishes nothing changes, so that the steady state
# does not depend on the step. In time the substeps are first order, as MAC2's are.
struct DGSpalartAllmaras{B, F}
    bcs::B                      # ν̃'s conditions on each side
    c::DGScalar                 # its lines and side data
    fd::F                       # the solver (I - c Lv ⊕ Lv)⁻¹ along its lines
    d::Matrix{Float64}          # the distance to the nearest wall at the nodes
    Ω::Matrix{Float64}          # the vorticity's magnitude
    D::Matrix{Float64}          # the diffusivity (ν + ν̃)/σ, and a scalar's in scalar_diffusion!
    qx::Matrix{Float64}         # a gradient, then its flux
    qy::Matrix{Float64}
    K::Matrix{Float64}          # the convection of the stage and of the one before
    Kold::Matrix{Float64}
    S::Matrix{Float64}          # the diffusion, then the increment
    R::Matrix{Float64}          # the model's source at the step's start
    r::Matrix{Float64}          # the stage's terms but for the diffusion
    a::Matrix{Float64}          # 1 + h A
    old::Matrix{Float64}        # ν̃ before the step, for the residual
end

function turbulence_workspace(d::DGSEM, model::SpalartAllmaras, pb, m::DGMesh, solver)
    flow = boundary_conditions(pb)
    b = turbulence_bcs(model, flow).ν̃
    c = scalar_line(d, DGLine[m.x, m.y, m.xt, m.yt], domain(pb)..., b)
    return DGSpalartAllmaras(b, c, solver(c), wall_distances(m, flow, wall_distance(pb)), (field(m) for _ in 1:11)...)
end

# The distance from each node to the nearest no-slip side, Inf without one, or the problem's own.
function wall_distances(m::DGMesh, flow, f)
    Lx, Ly = m.x.L, m.y.L
    wall(side, s) = flow[side] isa NoSlip ? s : Inf
    distance(x, y) = min(wall(:south, y), wall(:north, Ly - y), wall(:west, x), wall(:east, Lx - x))
    return [f === nothing ? distance(x, y) : Float64(f(x, y)) for x in m.x.x, y in m.y.x]
end

# --- The interface --------------------------------------------------------------------------------
# Every model but for the wall functions, which are written for cells next to a wall.
supports_turbulence(::DGSEM, pb) = !uses_wall_functions(viscosity_model(pb))
uses_wall_functions(m) = m isa KEpsilon && m.wall_functions

turbulence_arrays(m::DGMesh, ::SpalartAllmaras) = (ν̃ = field(m),)

function initial_turbulence!(st::DGState, pb)
    for (F, f) in zip(st.T, initial_turbulence(viscosity_model(pb), pb)), I in CartesianIndices(F)
        F[I] = f(nodexy(st.mesh, Tuple(I)...)...)
    end
    return nothing
end

function advance_turbulence!(d::DGSEM, ws::DGWorkspace, st::DGState, pb, t, dt)
    m = viscosity_model(pb)
    side_data!(ws, pb, t)
    convecting_velocity!(ws, st)
    start_turbulence!(ws.turb, m, ws, st, pb, t - dt)
    # the convection's substeps, each at most RK3CN's step at the velocity reached
    x, y = st.mesh.x, st.mesh.y
    rate = maximum(abs, ws.ur) * x.ρc + maximum(abs, ws.vr) * y.ρc
    n = turbulence_substeps(0.4 * rate / (dg_safety(RK3CN()) * dg_dt(RK3CN(), 1.0, 0.0, 0.0)), dt)
    n == 0 && return NaN
    h = dt / n
    for q in 1:n
        turbulence_substep!(st, ws.turb, ws, m, viscosity(pb), h, t - dt + (q - 1) * h)
    end
    return velocity_scale(pb) * turbulence_change(ws.turb, st, pb) / dt
end

function nodal_source!(F, m::DGMesh, source, t)
    for I in CartesianIndices(F)
        F[I] = source(nodexy(m, Tuple(I)...)..., t)
    end
    return nothing
end

# X += δ, the stage of length α h with the increment δ of (1 + h A) (I - h D₀ Lv) δ = h (α S + r), S X's
# diffusion, r its other terms and a = 1 + h A.
function increment!(X, S, r, a, fd, h, α, D0)
    @inbounds for I in eachindex(X)
        S[I] = h * (α * S[I] + r[I]) / a[I]
    end
    solve_helmholtz!(S, S, fd, α * h * D0)
    X .+= S
    return nothing
end

# What the substeps take from the step's flow, and ν̃ and its source at the step's start t.
function start_turbulence!(tf::DGSpalartAllmaras, m, ws::DGWorkspace, st::DGState, pb, t)
    copyto!(tf.old, st.T.ν̃)
    vorticity!(tf.Ω, tf.qx, tf.qy, st, ws.sides)
    m.sources === nothing || nodal_source!(tf.R, st.mesh, m.sources.ν̃, t)
    return nothing
end
turbulence_change(tf::DGSpalartAllmaras, st, pb) = relative_change(st.T.ν̃, tf.old, 1000viscosity(pb))

# A step h of ν̃ from the time t. The stages' lengths α h add up to h, and the sides' data are those at
# each stage's end.
function turbulence_substep!(st::DGState, tf::DGSpalartAllmaras, ws::DGWorkspace, m::SpalartAllmaras, ν, h, t)
    ν̃ = st.T.ν̃
    (; c, d, Ω, D, qx, qy, K, Kold, S, R, r, a) = tf
    for (γ, ρ) in zip(RK3_γ, RK3_ρ)
        α = γ + ρ
        t += α * h
        scalar_side_data!(c, tf.bcs, t)
        copyto!(Kold, K)
        convect_scalar!(K, ν̃, ws.ur, ws.vr, c)
        D0 = 0.0
        scalar_gradient!(qx, qy, ν̃, c)
        @inbounds for I in eachindex(ν̃)
            q2 = qx[I]^2 + qy[I]^2
            Q, A = d[I] > 0 ? sa_terms(m, ν̃[I], Ω[I], d[I], ν) : ((m.cb1 / m.κ^2 - m.cw1) * q2, 0.0)
            r[I] = α * (Q + m.cb2 / m.σ * q2 + R[I]) - γ * K[I] - ρ * Kold[I]
            a[I] = 1 + α * h * A
            D[I] = sa_diffusivity(m, ν̃[I], ν)
            D0 = max(D0, D[I])
        end
        diffusion!(S, ν̃, D, qx, qy, c)
        increment!(ν̃, S, r, a, tf.fd, h, α, D0)
    end
    return nothing
end

# --- The diffusion of a variable diffusivity ---------------------------------------------------------
# (qx, qy) = ∇C of a scalar in strong form with the central flux, and the data of c's sides on its
# :dirichlet ends.
function scalar_gradient!(qx, qy, C, c::DGScalar)
    along_x!(qx, c.x.Dc, C)
    end_data_x!(qx, C, c.x, c.west, c.east)
    along_y!(qy, C, c.y.Dc)
    end_data_y!(qy, C, c.y, c.south, c.north)
    return nothing
end

# S = ∇·(D ∇C), from C's gradient in (qx, qy), which become the fluxes; the outward derivatives of c's
# sides set the flux on the :neumann ends.
function diffusion!(S, C, D, qx, qy, c::DGScalar)
    x, y = c.x, c.y
    qx .*= D
    qy .*= D
    along_x!(S, x.Dc, qx)
    along_y!(S, qy, y.Dc, 1.0, 1.0)
    neumann_x!(S, qx, x, D, nothing)
    neumann_y!(S, qy, y, D, nothing)
    M, N = size(S)
    @inbounds for J in 1:N
        x.ends[1] === :neumann && (S[1, J] += D[1, J] * c.west[J] / x.ω[1])
        x.ends[2] === :neumann && (S[M, J] += D[M, J] * c.east[J] / x.ω[M])
    end
    @inbounds for I in 1:M
        y.ends[1] === :neumann && (S[I, 1] += D[I, 1] * c.south[I] / y.ω[1])
        y.ends[2] === :neumann && (S[I, N] += D[I, N] * c.north[I] / y.ω[N])
    end
    penalty_x!(S, C, x, D, 1.0, c.west, c.east)
    penalty_y!(S, C, y, D, 1.0, c.south, c.north)
    return S
end

diffusion_buffers(tf::DGSpalartAllmaras) = (tf.D, tf.qx, tf.qy)

# The scalars' in a turbulent flow (scalars.jl), of the diffusivity κ + ν_t/σ_t, ν_t = ν - ν(pb) being
# the last stress_divergence!'s.
function scalar_diffusion!(S, d::DGSEM, ws::DGWorkspace, st::DGState, pb, t)
    scalar_side_data!(st, ws.scalars, t)
    D, qx, qy = diffusion_buffers(ws.turb)
    νm, ν = ws.visc.ν, viscosity(pb)
    return map(S, st.C, st.cs, ws.scalars) do Sc, C, c, s
        κ, σt = s.diffusivity, s.turbulent_prandtl
        @. D = κ + (νm - ν) / σt
        scalar_gradient!(qx, qy, C, c)
        diffusion!(Sc, C, D, qx, qy, c)
        maximum(D)
    end
end

# --- The velocity's part, and measures ---------------------------------------------------------------
# Ω = |v_x - u_y| at the nodes, from the gradients the stress takes (properties.jl).
function vorticity!(Ω, vx, uy, st::DGState, s)
    m = st.mesh
    along_y!(uy, st.U, m.yt.Dc)
    end_data_y!(uy, st.U, m.yt, s.south.t, s.north.t)
    along_x!(vx, m.xt.Dc, st.V)
    end_data_x!(vx, st.V, m.xt, s.west.t, s.east.t)
    @. Ω = abs(vx - uy)
    return nothing
end

# ν_t at the velocity nodes.
eddy_viscosity(st::DGState, pb::Problem) = nodal_eddy_viscosity(st, viscosity_model(pb), pb)
nodal_eddy_viscosity(st::DGState, m::SpalartAllmaras, pb) = map(ν̃ -> eddy_viscosity(m, ν̃, viscosity(pb)), st.T.ν̃)

# Max errors of the model's fields at the nodes, as MAC2's (mac/turbulence.jl).
function turbulence_error(d::DGSEM, st::DGState, pb, t)
    check_state_domain(st, pb)
    m, names = viscosity_model(pb), keys(st.T)
    m.exact !== nothing || error("$(nameof(typeof(pb))) has no exact $(join(names, " and "))")
    return map(NamedTuple{names}(names)) do f
        maximum(abs(st.T[f][I] - m.exact[f](nodexy(st.mesh, Tuple(I)...)..., t)) for I in CartesianIndices(st.T[f]))
    end
end

# The flux of the tangential velocity through the wall that the stress takes there: ν times its
# derivative into the fluid, less the penalty on its departure from the wall's velocity.
function wall_shear_stress(st::DGState, pb::Problem, side::Symbol)
    side in SIDES || throw(ArgumentError("side must be :south, :east, :north or :west; got :$side"))
    bc = boundary_conditions(pb)[side]
    bc isa NoSlip || throw(ArgumentError("the $side side is no wall"))
    m, ν = st.mesh, viscosity(pb)
    across = side === :west || side === :east
    A, l, s = across ? (st.V, m.xt, m.y.x) : (st.U, m.yt, m.x.x)
    g = [bc.wall_velocity(ξ, 0.0) for ξ in s]
    return -ν .* outward_derivative(A, l, g, across, side === :east || side === :north)
end
