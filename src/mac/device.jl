# MAC2 on a GPU, or any device that KernelAbstractions.jl drives. OnDevice(MAC2(...), backend) is a
# discretization of its own behind the interface (interface.jl), so the time schemes and simulate
# take it unchanged. Its state is MAC2's, Fields, with arrays of the device; the loops over the cells
# are MAC2's own (convection.jl, diffusion.jl, pressure.jl, scalar_transport.jl), which each_cell
# (threads.jl) launches as kernels for such arrays. What differs is here, and for 3D in device3.jl:
#   - the fast transforms go through complex FFTs (device_transforms.jl), and the dense lines through
#     the device's matrix product (DeviceDiag);
#   - the sides' velocities and the scalars' data there, functions of the problem's, run on the CPU, in
#     Float64, and are copied to the device when they have changed (DeviceSides, DeviceScalar); its
#     forcing and the scalars' sources run on the device if they can there, and otherwise on the CPU
#     too (DeviceForcing, HostForcing);
#   - the numbers are of the type T, Float32 on a device without Float64, such as Apple's GPUs.
# The package extension ext/SwirlCFDKernelAbstractionsExt.jl, loaded with KernelAbstractions, adds
# the methods that need it: each_cell and each_entry for the device's arrays, device_zeros, on_device
# and device_wait.
"""
    OnDevice(d, backend; precision = nothing)

The discretization `d`, a [`MAC2`](@ref) in 2D or 3D, run on a GPU: `backend` is a KernelAbstractions.jl
backend, such as `CUDABackend()` from CUDA.jl or `MetalBackend()` from Metal.jl. Use it as any other
discretization once KernelAbstractions is loaded, which the GPU's package does.

- `precision`: the type of the numbers, `Float64` or `Float32`; by default Float64 where the device
  has it, and Float32 otherwise, as on Apple's GPUs. In Float32 a steady run's residual stops falling
  near 10⁻⁷ U/dt, U being the velocity scale: give `simulate` a `tol` above that, or a `tend`.

It takes every boundary condition, convection scheme, spacing and time scheme of `MAC2`, for a fluid of
constant density, in 2D also of constant viscosity, with scalars and their buoyancy, but without solid
blocks or immersed bodies. In 3D it takes every [`LESModel`](@ref). The state's arrays live on the device; [`on_host`](@ref) copies them back.

A problem's [`SwirlCFD.forcing`](@ref) is evaluated on the device if it can run there: the problem
must be a plain value (`isbits(pb)`), and the function must neither allocate nor, on a device without
Float64, compute with Float64 numbers; `x`, `y` and `t` come as Float32 there. Otherwise it is
evaluated on the CPU and copied at every substep, which is slower. The same goes for a scalar's
source, whose function must be a plain value too.

# Examples

```julia
using SwirlCFD, Metal
s = simulate(LidDrivenCavity(Re = 1000.0), OnDevice(MAC2(512), MetalBackend()), RK3CN(); tol = 1e-3)
on_host(s.state).U
```
"""
struct OnDevice{T<:AbstractFloat, D<:MAC2, B} <: Discretization
    d::D
    backend::B
end

function OnDevice(d::MAC2, backend; precision::Union{Nothing, Type} = nothing)
    d.psolver === :fft ||
        throw(ArgumentError("on a device MAC2 solves for the pressure directly: psolver = :fft, not :$(d.psolver)"))
    T = something(precision, default_precision(backend))
    T in (Float32, Float64) || throw(ArgumentError("the precision must be Float32 or Float64; got $T"))
    T === Float64 && default_precision(backend) === Float32 &&
        throw(ArgumentError("$(nameof(typeof(backend))) has no Float64: leave out precision, or give Float32"))
    return OnDevice{T, typeof(d), typeof(backend)}(d, backend)
end
OnDevice(d::Discretization, backend; kw...) =
    throw(ArgumentError("only MAC2 runs on a device, not $(nameof(typeof(d)))"))

# What the extension defines for KernelAbstractions' backends: the default precision, an array of
# zeros, a copy of a CPU's array (of the grid's axes too), and waiting for the kernels launched.
default_precision(backend) =
    throw(ArgumentError("$(repr(backend)) is not a backend of KernelAbstractions.jl, or that package is not loaded: " *
                        "load it or the GPU's own (CUDA, Metal, ...) first"))
function device_zeros end
function on_device end
function device_wait end

"""
    on_host(state)

The state of a run on a device ([`OnDevice`](@ref)) with its arrays copied to the CPU, in Float64.
"""
on_host(st::Fields) =
    Fields(Matrix{Float64}(Array(st.U)), Matrix{Float64}(Array(st.V)), Matrix{Float64}(Array(st.P)),
           map(C -> Matrix{Float64}(Array(C)), st.C), st.grid, st.T, st.B)

precision_of(::OnDevice{T}) where {T} = T

# --- The solver layer: a FastDiag whose lines are fast transforms or dense matrices on the device ---

struct DeviceDiag{X, Y, M}
    x::X                        # along x, and
    y::Y                        # along y: (; fwd, bwd), LineTransforms or dense matrices
    Λ::M                        # eigenvalues of L, λx_i + λy_j
    S::M
    T::M
    norm::Float64               # 1 / (scale_x scale_y)
    null::Int                   # linear index of the null mode of L, 0 if L is regular
end

function device_lines(backend, ::Type{T}, l::FFTLine, D, nx, ny, buffers) where {T}
    return (fwd = LineTransform(backend, T, l.fwd, D, nx, ny, buffers), bwd = LineTransform(backend, T, l.bwd, D, nx, ny, buffers))
end
device_lines(backend, ::Type{T}, l::DenseLine, D, nx, ny, buffers) where {T} =
    D == 1 ? (fwd = on_device(backend, T.(l.Si)), bwd = on_device(backend, T.(l.S))) :
             (fwd = on_device(backend, T.(permutedims(l.Si))), bwd = on_device(backend, T.(permutedims(l.S))))

function DeviceDiag(backend, ::Type{T}, x, y, buffers = Dict{Any, Any}()) where {T}
    nx, ny = length(x.λ), length(y.λ)
    Λ = [x.λ[i] + y.λ[j] for i in 1:nx, j in 1:ny]
    null = x.null > 0 && y.null > 0 ? LinearIndices(Λ)[x.null, y.null] : 0
    return DeviceDiag(device_lines(backend, T, x, 1, nx, ny, buffers), device_lines(backend, T, y, 2, nx, ny, buffers),
                      on_device(backend, T.(Λ)), device_zeros(backend, T, (nx, ny)), device_zeros(backend, T, (nx, ny)),
                      1 / (scale(x) * scale(y)), null)
end

# B = the transform of A along x or along y, B another array than A.
apply_line!(B, l::AbstractMatrix, A, ::Val{1}) = mul!(B, l, A)
apply_line!(B, l::AbstractMatrix, A, ::Val{2}) = mul!(B, A, l)
apply_line!(B, l::LineTransform, A, ::Val) = transform!(B, l, A)

function analyze!(fd::DeviceDiag, R)
    apply_line!(fd.T, fd.x.fwd, R, Val(1))
    return apply_line!(fd.S, fd.y.fwd, fd.T, Val(2))
end
function synthesize!(X, fd::DeviceDiag)
    apply_line!(fd.T, fd.x.bwd, fd.S, Val(1))
    return apply_line!(X, fd.y.bwd, fd.T, Val(2))
end

# The coefficients of the solution of L X = R, without the null mode if L is singular, from R's.
function divide_by_eigenvalues!(fd, ::Type{T}) where {T}
    S, Λ, a, null = fd.S, fd.Λ, T(fd.norm), fd.null
    each_entry(S) do k
        @inbounds S[k] = k == null ? zero(a) : a * S[k] / Λ[k]
    end
    return nothing
end
# Those of X - R, X being the solution of (I - c L) X = R.
function scale_to_change!(fd, ::Type{T}, c) where {T}
    S, Λ, a, c = fd.S, fd.Λ, T(fd.norm), T(c)
    each_entry(S) do k
        @inbounds S[k] *= a * (c * Λ[k] / (1 - c * Λ[k]))
    end
    return nothing
end

solve_poisson!(X, R, fd::DeviceDiag) = (analyze!(fd, R); divide_by_eigenvalues!(fd, eltype(X)); synthesize!(X, fd))

# The solution as R plus the change that the solve makes, with 1 / (1 - cλ) = 1 + cλ / (1 - cλ), so that
# only the change goes through the transforms: in Float32 their rounding errors, which all but scale
# what they transform, would otherwise add up in the velocity from step to step.
function solve_helmholtz!(X, R, fd::DeviceDiag, c)
    analyze!(fd, R)
    scale_to_change!(fd, eltype(X), c)
    S = fd.S
    apply_line!(fd.T, fd.x.bwd, S, Val(1))
    apply_line!(S, fd.y.bwd, fd.T, Val(2))
    each_entry(X) do k
        @inbounds X[k] = R[k] + S[k]
    end
    return X
end

# --- The sides' data ---------------------------------------------------------------------------

# What a side's condition prescribes, on the device: the normal velocity at the centres of the cells
# along it, counted with the ghosts (zero but for an inflow), and the tangential one at the faces. The
# condition's functions fill h_normal and h_tangent on the CPU, which are copied when they change.
struct DeviceSide{K, V, T}
    tangential::K               # Val(:dirichlet), Val(:neumann) or Val(:periodic) (tangential_end)
    normal::V
    tangent::V
    h_normal::Vector{T}
    h_tangent::Vector{T}
    fresh::Vector{T}            # the values at the time asked for, before they are compared
end

function DeviceSide(backend, ::Type{T}, bc, n) where {T}
    return DeviceSide(Val(tangential_end(bc)), device_zeros(backend, T, (n + 2,)), device_zeros(backend, T, (n + 1,)),
                      zeros(T, n + 2), zeros(T, n + 1), zeros(T, n + 2))
end

function set_side!(s::DeviceSide, bc, normal::F, tangent::G, axis, n, t) where {F, G}
    bc isa Inflow && refresh!(s.normal, s.h_normal, s.fresh, i -> normal(bc, cell_at(axis, i), t), 2:n+1)
    bc isa Union{NoSlip, Inflow} && refresh!(s.tangent, s.h_tangent, s.fresh, i -> tangent(bc, face_at(axis, i), t), 1:n+1)
    return nothing
end
function refresh!(A, host, fresh, f::F, r) where {F}
    changed = false
    for i in r
        fresh[i] = f(i)
        changed |= fresh[i] !== host[i]
    end
    changed || return nothing
    copyto!(host, firstindex(host), fresh, 1, length(host))
    copyto!(A, host)
    return nothing
end

struct DeviceSides{B, S, G}
    bcs::B                      # the problem's conditions
    sides::S                    # (; west, east, south, north) of DeviceSide
    host::G                     # the grid on the CPU, for the positions
end
DeviceSides(backend, ::Type{T}, g::Grid, bcs) where {T} =
    DeviceSides(bcs, (west = DeviceSide(backend, T, bcs.west, g.Ny), east = DeviceSide(backend, T, bcs.east, g.Ny),
                      south = DeviceSide(backend, T, bcs.south, g.Nx), north = DeviceSide(backend, T, bcs.north, g.Nx)), g)

inflow_u(bc, s, t) = bc.velocity(s, t)[1]
inflow_v(bc, s, t) = bc.velocity(s, t)[2]
function set_sides!(D::DeviceSides, t)
    (; bcs, sides, host) = D
    set_side!(sides.west, bcs.west, inflow_u, v_wall_velocity, host.yaxis, host.Ny, t)
    set_side!(sides.east, bcs.east, inflow_u, v_wall_velocity, host.yaxis, host.Ny, t)
    set_side!(sides.south, bcs.south, inflow_v, u_wall_velocity, host.xaxis, host.Nx, t)
    set_side!(sides.north, bcs.north, inflow_v, u_wall_velocity, host.xaxis, host.Nx, t)
    return nothing
end

# The ghost beyond a side of a tangential velocity: w the side's, a the value next to it inside and b
# the one a period away.
@inline side_ghost(::Val{:dirichlet}, w, a, b) = 2w - a
@inline side_ghost(::Val{:neumann}, w, a, b) = a
@inline side_ghost(::Val{:periodic}, w, a, b) = b

# apply_bc! of boundary.jl in three launches: the west and east sides, then the south and north ones,
# whose ghosts of U continue the faces the first ones set, then V's four corner ghosts beyond closed
# south and north sides.
function apply_bc!(U::AbstractMatrix, V::AbstractMatrix, g::Grid, D::DeviceSides, t)
    set_sides!(D, t)
    Nx, Ny, (; west, east, south, north) = g.Nx, g.Ny, g.ends
    # each side's values are taken out here, as a kernel holds arrays of the device only
    kw, ke, ks, kn = D.sides.west.tangential, D.sides.east.tangential, D.sides.south.tangential, D.sides.north.tangential
    nw, ne, ns, nn = D.sides.west.normal, D.sides.east.normal, D.sides.south.normal, D.sides.north.normal
    tw, te, ts, tn = D.sides.west.tangent, D.sides.east.tangent, D.sides.south.tangent, D.sides.north.tangent
    each_cell(V, 1:1, 1:Ny+1) do _, j
        @inbounds begin
            if j > 1
                west isa Closed && (U[1, j] = nw[j])
                west isa Wrapped && (U[1, j] = U[Nx+1, j])
                east isa Closed && (U[Nx+1, j] = ne[j])
            end
            V[1, j] = side_ghost(kw, tw[j], V[2, j], V[Nx+1, j])
            V[Nx+2, j] = side_ghost(ke, te[j], V[Nx+1, j], V[2, j])
        end
    end
    each_cell(U, 1:Nx+2, 1:1) do i, _
        @inbounds begin
            south isa Closed && (V[i, 1] = ns[i])
            south isa Wrapped && (V[i, 1] = V[i, Ny+1])
            north isa Closed && (V[i, Ny+1] = nn[i])
            if i <= Nx + 1
                U[i, 1] = side_ghost(ks, ts[i], U[i, 2], U[i, Ny+1])
                U[i, Ny+2] = side_ghost(kn, tn[i], U[i, Ny+1], U[i, 2])
            end
        end
    end
    south isa Closed || north isa Closed || return nothing
    each_cell(V, 1:1, 1:2) do _, m
        @inbounds if (m == 1 ? south : north) isa Closed
            j = m == 1 ? 1 : Ny + 1
            V[1, j] = side_ghost(kw, tw[j], V[2, j], V[Nx+1, j])
            V[Nx+2, j] = side_ghost(ke, te[j], V[Nx+1, j], V[2, j])
        end
    end
    return nothing
end
check_ends(g::Grid, D::DeviceSides) = check_ends(g, D.bcs)

# The known values' part of the implicit viscous solve's right-hand side (helmholtz.jl), from the
# sides' data at the time of the last set_sides!.
function add_wall_source_u!(ru, hz, g, c, D::DeviceSides, t)
    nx, ny = size(ru)
    ax, ay, Nx, Ny, xr, yr = g.xaxis, g.yaxis, g.Nx, g.Ny, hz.u_xr, hz.u_yr
    ts, tn, nw, ne = D.sides.south.tangent, D.sides.north.tangent, D.sides.west.normal, D.sides.east.normal
    s, n = D.sides.south.tangential === Val(:dirichlet), D.sides.north.tangential === Val(:dirichlet)
    w, e = D.bcs.west isa Inflow, D.bcs.east isa Inflow
    s && each_cell((i, _) -> (@inbounds ru[i, 1] += c * 2 * ts[xr[i]] / (width(ay, 2) * gap(ay, 1)); nothing), ru, 1:nx, 1:1)
    n && each_cell((i, _) -> (@inbounds ru[i, ny] += c * 2 * tn[xr[i]] / (width(ay, Ny + 1) * gap(ay, Ny + 1)); nothing), ru, 1:nx, 1:1)
    w && each_cell((_, j) -> (@inbounds ru[1, j] += c * nw[yr[j]] / (width(ax, 2) * gap(ax, 2)); nothing), ru, 1:1, 1:ny)
    e && each_cell((_, j) -> (@inbounds ru[nx, j] += c * ne[yr[j]] / (width(ax, Nx + 1) * gap(ax, Nx)); nothing), ru, 1:1, 1:ny)
    return nothing
end
function add_wall_source_v!(rv, hz, g, c, D::DeviceSides, t)
    nx, ny = size(rv)
    ax, ay, Nx, Ny, xr, yr = g.xaxis, g.yaxis, g.Nx, g.Ny, hz.v_xr, hz.v_yr
    tw, te, ns, nn = D.sides.west.tangent, D.sides.east.tangent, D.sides.south.normal, D.sides.north.normal
    w, e = D.sides.west.tangential === Val(:dirichlet), D.sides.east.tangential === Val(:dirichlet)
    s, n = D.bcs.south isa Inflow, D.bcs.north isa Inflow
    w && each_cell((_, j) -> (@inbounds rv[1, j] += c * 2 * tw[yr[j]] / (width(ax, 2) * gap(ax, 1)); nothing), rv, 1:1, 1:ny)
    e && each_cell((_, j) -> (@inbounds rv[nx, j] += c * 2 * te[yr[j]] / (width(ax, Nx + 1) * gap(ax, Nx + 1)); nothing), rv, 1:1, 1:ny)
    s && each_cell((i, _) -> (@inbounds rv[i, 1] += c * ns[xr[i]] / (width(ay, 2) * gap(ay, 2)); nothing), rv, 1:nx, 1:1)
    n && each_cell((i, _) -> (@inbounds rv[i, ny] += c * nn[xr[i]] / (width(ay, Ny + 1) * gap(ay, Ny)); nothing), rv, 1:nx, 1:1)
    return nothing
end

# --- The scalars ---------------------------------------------------------------------------------

# A scalar on the device: its conditions with the sides' data as arrays there (SideValues), which the
# conditions' functions fill on the CPU and are copied when they change; its source, a DeviceForcing
# or a HostForcing; and its implicit diffusion's DeviceDiag, or nothing.
struct DeviceScalar{S, B, H, F, D}
    scalar::S                   # the problem's
    bcs::B
    host::H                     # (values, fresh) of each side, on the CPU
    source::F
    fd::D
end

# In place of a condition's function of (s, t): its value at the cell k along the side, at the time of
# the last set_sides!.
struct SideValues{V}
    values::V
end
Base.@propagate_inbounds (v::SideValues)(k, t) = v.values[k]
Base.@propagate_inbounds side_position(::Union{Dirichlet{<:SideValues}, Neumann{<:SideValues}}, a, k) = k

on_side(bc::Dirichlet, v) = Dirichlet(v)
on_side(bc::Neumann, v) = Neumann(v)
on_side(bc::Periodic, v) = bc

function DeviceScalar(backend, ::Type{T}, g::Grid, s::Scalar, implicit) where {T}
    n = (; west = g.Ny, east = g.Ny, south = g.Nx, north = g.Nx)
    bcs = map(side -> s.bcs[side], (; west = :west, east = :east, south = :south, north = :north))
    source = s.source === nothing ? nothing : forcing_evaluator(backend, T, g, s, ((g.Nx + 2, g.Ny + 2),))
    fd = nothing
    if implicit
        h = scalar_fastdiag(g, s.bcs)
        fd = DeviceDiag(backend, T, h.x, h.y)
    end
    return DeviceScalar(s, map((bc, m) -> on_side(bc, SideValues(device_zeros(backend, T, (m + 2,)))), bcs, n),
                        map(m -> (values = zeros(T, m + 2), fresh = zeros(T, m + 2)), n), source, fd)
end

side_data(bc::Dirichlet) = bc.value
side_data(bc::Neumann) = bc.derivative
set_side!(::Periodic, bc, host, axis, n, t) = nothing
function set_side!(device::ScalarCondition, bc, host, axis, n, t)
    f = side_data(bc)
    return refresh!(side_data(device).values, host.values, host.fresh, k -> f(cell_at(axis, k), t), 2:n+1)
end
function set_sides!(s::DeviceScalar, g::Grid, t)
    (; bcs, host) = s
    set_side!(bcs.west, s.scalar.bcs.west, host.west, g.yaxis, g.Ny, t)
    set_side!(bcs.east, s.scalar.bcs.east, host.east, g.yaxis, g.Ny, t)
    set_side!(bcs.south, s.scalar.bcs.south, host.south, g.xaxis, g.Nx, t)
    set_side!(bcs.north, s.scalar.bcs.north, host.north, g.xaxis, g.Nx, t)
    return nothing
end

# --- The forcing, and the scalars' sources -------------------------------------------------------

# The problem's forcing evaluated on the device, at the positions of a grid whose numbers are Float64
# where the device has it, whatever the run's precision, so that the values are the CPU's.
struct DeviceForcing{G}
    grid::G
end

# The forcing evaluated on the CPU over the whole grid and copied at every (sub)step: a run with one
# spends most of its time there.
struct HostForcing{G, H, D}
    grid::G                     # the grid on the CPU
    cpu::H
    device::D
end

# How the forcing of pb, or the source of a scalar, is evaluated, for arrays of these sizes: on the
# device if a first call there succeeds. It does not if the device cannot take the problem, which holds
# an array, say, or compile the function: the launch throws then. An error of the function's own shows
# on the CPU, where its message is of use.
function forcing_evaluator(backend, ::Type{T}, g, pb, sizes) where {T}
    device = map(n -> device_zeros(backend, T, n), sizes)
    f = DeviceForcing(to_device(backend, to_precision(default_precision(backend), g)))
    try
        add_forcing!(device, f, pb, 0.0)
        device_wait(backend)                           # an error while the kernels run may show only here
        return f
    catch e
        e isa InterruptException && rethrow()
        return HostForcing(g, map(n -> zeros(T, n), sizes), device)
    end
end

function add_forcing!(F::Tuple, f::DeviceForcing, pb::Problem, time)
    U, V = F
    g = f.grid
    t = convert(typeof(g.dx), time)
    each_cell((i, j) -> (@inbounds U[i, j] += forcing(pb, uface(g, i, j)..., t)[1]; nothing), U, u_unknowns(g), 2:g.Ny+1)
    each_cell((i, j) -> (@inbounds V[i, j] += forcing(pb, vface(g, i, j)..., t)[2]; nothing), V, 2:g.Nx+1, v_unknowns(g))
    return nothing
end

function add_forcing!(F::Tuple, f::DeviceForcing, s::Scalar, time)
    (C,), g, source = F, f.grid, s.source
    t = convert(typeof(g.dx), time)
    each_cell((i, j) -> (@inbounds C[i, j] += source(centre(g, i, j)..., t); nothing), C, 2:g.Nx+1, 2:g.Ny+1)
    return nothing
end
add_forcing!(F::Tuple, g::Grid, s::Scalar, t) = add_scalar_source!(only(F), g, s, t)

function add_forcing!(F::Tuple, f::HostForcing, pb, t)
    foreach(A -> fill!(A, 0), f.cpu)
    add_forcing!(f.cpu, f.grid, pb, t)
    for (A, D, H) in zip(F, f.device, f.cpu)
        copyto!(D, H)
        A .+= D
    end
    return nothing
end

# --- The interface -------------------------------------------------------------------------------

struct DeviceWorkspace{G, C, S, H, M, D, F, SC, K, R}
    grid::G                     # the grid on the device, its numbers of the type T
    scheme::C                   # the convection scheme, likewise
    solver::S                   # FFTSolver of a DeviceDiag; project! leaves div(u*) in solver.D
    hz::H                       # Helmholtz of two of them for implicit viscosity, otherwise nothing
    Φ::M                        # pressure increment
    sides::D
    forcing::F                  # with a forcing, a DeviceForcing or a HostForcing, otherwise nothing
    scalar_scheme::SC           # the scalars' convection scheme, its numbers of the type T
    scalars::K                  # a DeviceScalar for each scalar
    sr::R                       # right-hand side and solution of a scalar's implicit solve, or nothing
end

grid(d::OnDevice, pb::Problem) = grid(d.d, pb)
supports_domain(::OnDevice, Lx, Ly) = true
supports_boundary_conditions(d::OnDevice, pb) = supports_boundary_conditions(d.d, pb)
supports_3d(d::OnDevice) = supports_3d(d.d)
# In 2D the viscosity is constant; in 3D it may be large-eddy simulation's (check3).
supports_variable_viscosity(d::OnDevice, pb) = is3d(pb) || !has_variable_viscosity(pb)
supports_scalars(d::OnDevice, pb) = supports_scalars(d.d, pb)
supports_buoyancy(d::OnDevice, pb) = supports_buoyancy(d.d, pb)

to_precision(::Type{T}, a::UniformAxis) where {T} = UniformAxis(T(a.h))
to_precision(::Type{T}, a::StretchedAxis) where {T} = StretchedAxis(T.(a.f), T.(a.c), T.(a.w), T.(a.d))
to_precision(::Type{T}, g::Grid) where {T} =
    Grid(g.Nx, g.Ny, T(g.Lx), T(g.Ly), T(g.dx), T(g.dy), g.ends, to_precision(T, g.xaxis), to_precision(T, g.yaxis), g.solids)
to_precision(::Type{T}, s::ConvectionScheme) where {T} = s
to_precision(::Type{T}, s::Blend) where {T} = Blend(T(s.γ))

to_device(backend, a::UniformAxis) = a
to_device(backend, a::StretchedAxis) = StretchedAxis(map(f -> on_device(backend, getfield(a, f)), fieldnames(StretchedAxis))...)
to_device(backend, g::Grid) =
    Grid(g.Nx, g.Ny, g.Lx, g.Ly, g.dx, g.dy, g.ends, to_device(backend, g.xaxis), to_device(backend, g.yaxis), g.solids)

function workspace(d::OnDevice, pb::Problem, ts::TimeScheme)
    foreach(check -> check(d, pb), (check_domain, check_boundary_conditions, check_scalars, check_turbulence, check_viscosity,
                                    check_density, check_solids, check_bodies))
    is3d(pb) && return workspace3(d, pb, ts)
    T, b, g, bcs = precision_of(d), d.backend, grid(d, pb), boundary_conditions(pb)
    matrix(n, m) = device_zeros(b, T, (n, m))
    on_backend(fd::FastDiag) = DeviceDiag(b, T, fd.x, fd.y)
    solver = FFTSolver(on_backend(FFTSolver(g).fd), matrix(g.Nx, g.Ny), matrix(g.Nx, g.Ny), nothing)
    hz = nothing
    if uses_implicit_viscous(ts)
        h = Helmholtz(g, bcs)
        hz = Helmholtz(on_backend(h.u), on_backend(h.v), matrix(size(h.ru)...), matrix(size(h.rv)...), h.u_xr, h.u_yr, h.v_xr, h.v_yr)
    end
    forcing = has_forcing(pb) ? forcing_evaluator(b, T, g, pb, ((g.Nx + 1, g.Ny + 2), (g.Nx + 2, g.Ny + 1))) : nothing
    implicit = uses_implicit_viscous(ts)
    sc = map(s -> DeviceScalar(b, T, g, s, implicit), scalars(pb))
    return DeviceWorkspace(to_device(b, to_precision(T, g)), to_precision(T, d.d.scheme), solver, hz, matrix(g.Nx, g.Ny),
                           DeviceSides(b, T, g, bcs), forcing, to_precision(T, d.d.scalar_scheme), sc,
                           implicit && has_scalars(pb) ? matrix(g.Nx, g.Ny) : nothing)
end

function initial_state(d::OnDevice, pb::Problem)
    is3d(pb) && return initial_state3(d, pb)
    st, T = initial_state(d.d, pb), precision_of(d)
    copy_over(A) = on_device(d.backend, T.(A))
    return Fields(copy_over(st.U), copy_over(st.V), copy_over(st.P), map(copy_over, st.C), st.grid, st.T, st.B)
end

apply_bc!(d::OnDevice, ws::DeviceWorkspace, st::Fields, pb::Problem, t) = apply_bc!(st.U, st.V, ws.grid, ws.sides, t)
convection!(C::Tuple, d::OnDevice, ws::DeviceWorkspace, st::Fields, pb::Problem, t) =
    convection!(C[1], C[2], st.U, st.V, ws.grid, ws.scheme)
laplacian!(L::Tuple, d::OnDevice, ws::DeviceWorkspace, st::Fields, pb::Problem, t) =
    laplacian!(L[1], L[2], st.U, st.V, ws.grid)
add_pressure_gradient!(d::OnDevice, ws::DeviceWorkspace, st::Fields, c) =
    add_pressure_gradient!(st.U, st.V, st.P, ws.grid, convert(eltype(st.U), c))
project!(d::OnDevice, ws::DeviceWorkspace, st::Fields, dt, pb::Problem, t) =
    (project!(st.U, st.V, ws.Φ, ws.solver, ws.grid, convert(eltype(st.U), dt), ws.sides, t); nothing)
update_pressure!(d::OnDevice, ws::DeviceWorkspace, st::Fields, nu_cn) =
    add_pressure_increment!(st.P, ws.Φ, ws.solver.D, convert(eltype(st.P), nu_cn / 2))
function implicit_viscous!(d::OnDevice, ws::DeviceWorkspace, st::Fields, c, pb::Problem, t)
    set_sides!(ws.sides, t)
    return helmholtz!(st.U, st.V, ws.hz, ws.grid, convert(eltype(st.U), c), ws.sides, t)
end

add_forcing!(F::Tuple, d::OnDevice, ws::DeviceWorkspace, pb::Problem, t) = add_forcing!(F, ws.forcing, pb, t)

# The scalars, one after another, by the CPU's loops (scalar_transport.jl) with the sides' data in place.
function apply_scalar_bc!(d::OnDevice, ws::DeviceWorkspace, st::Fields, pb::Problem, t)
    each_scalar(st.C, ws.scalars) do C, s
        set_sides!(s, st.grid, t)
        scalar_bc!(C, ws.grid, s.bcs, convert(eltype(C), t))
    end
    return nothing
end
function scalar_convection!(K, d::OnDevice, ws::DeviceWorkspace, st::Fields, pb::Problem, t)
    each_scalar(K, st.C, ws.scalars) do Kc, C, s
        set_sides!(s, st.grid, t)
        scalar_convection!(Kc, C, st.U, st.V, ws.grid, s.bcs, ws.scalar_scheme, convert(eltype(C), t))
    end
    return nothing
end
scalar_laplacian!(L, d::OnDevice, ws::DeviceWorkspace, st::Fields, pb::Problem, t) =
    each_scalar((Lc, C) -> scalar_laplacian!(Lc, C, ws.grid), L, st.C)
add_scalar_sources!(F, d::OnDevice, ws::DeviceWorkspace, pb::Problem, t) =
    each_scalar((Fc, s) -> s.source === nothing ? nothing : add_forcing!((Fc,), s.source, s.scalar, t), F, ws.scalars)
function implicit_scalar_diffusion!(d::OnDevice, ws::DeviceWorkspace, st::Fields, c, pb::Problem, t)
    each_scalar(st.C, ws.scalars, c) do C, s, ck
        set_sides!(s, st.grid, t)
        scalar_implicit!(C, s.fd, ws.sr, ws.grid, s.bcs, convert(eltype(C), ck), convert(eltype(C), t))
    end
    return nothing
end
add_buoyancy!(F::Tuple, d::OnDevice, ws::DeviceWorkspace, st::Fields, pb::Problem, t) =
    each_scalar((C, s) -> add_buoyancy!(F[1], F[2], C, ws.grid, s.scalar.buoyancy), st.C, ws.scalars)
scalar_error(d::OnDevice, st::Fields, pb::Problem, t) = scalar_error(d.d, on_host(st), pb, t)

stable_dt(d::OnDevice, pb::Problem, ts::TimeScheme) = stable_dt(d.d, pb, ts)
centerlines(d::OnDevice, st::Union{Fields, Fields3}) = centerlines(d.d, on_host(st))
max_divergence(d::OnDevice, ws, st::Union{Fields, Fields3}) = max_divergence(d.d, ws, on_host(st))
velocity_error(d::OnDevice, st::Union{Fields, Fields3}, pb::Problem, t) = velocity_error(d.d, on_host(st), pb, t)
pressure_error(d::OnDevice, st::Union{Fields, Fields3}, pb::Problem, t) = pressure_error(d.d, on_host(st), pb, t)
