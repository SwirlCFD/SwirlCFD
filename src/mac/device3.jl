# MAC2 in 3D on a device (device.jl): the loops of operators3.jl, boundary3.jl and stress3.jl launched
# there by each_cell, the solves by fast diagonalization with the device's transforms, and the walls'
# velocities as arrays, which the problem's functions fill on the CPU.

# --- The solver layer: FastDiag3's directions one after another ----------------------------------

# Each direction's transform is one of matrices (device_lines): the first and the last see an array of
# nx × ny × nz numbers as one of nx × (ny nz) or (nx ny) × nz, and the second goes through a copy with
# the first two dimensions swapped, as FFT libraries for GPUs do not take a middle dimension alone.
struct DeviceDiag3{X, Y, Z, A}
    x::X                        # (; fwd, bwd) along each direction, LineTransforms or dense matrices
    y::Y
    z::Z
    Λ::A                        # eigenvalues of L
    S::A
    T::A
    norm::Float64
    null::Int                   # linear index of the null mode of L, 0 if L is regular
end

function DeviceDiag3(backend, ::Type{T}, fd::FastDiag3, buffers) where {T}
    nx, ny, nz = size(fd.Λ)
    zeros3() = device_zeros(backend, T, (nx, ny, nz))
    return DeviceDiag3(device_lines(backend, T, fd.x, 1, nx, ny * nz, buffers), device_lines(backend, T, fd.y, 1, ny, nx * nz, buffers),
                       device_lines(backend, T, fd.z, 2, nx * ny, nz, buffers), on_device(backend, T.(fd.Λ)), zeros3(), zeros3(),
                       fd.norm, fd.null)
end

# B[j, i, k] = A[i, j, k], B's numbers in the order of an array with the first two dimensions swapped.
function swap_dims!(B, A, (n1, n2, n3))
    B, A = reshape(B, n2, n1, n3), reshape(A, n1, n2, n3)
    each_cell((j, i, k) -> (@inbounds B[j, i, k] = A[i, j, k]; nothing), B, 1:n2, 1:n1, 1:n3)
    return nothing
end
by_first(A, n) = reshape(A, n, length(A) ÷ n)
by_last(A, n) = reshape(A, length(A) ÷ n, n)

# fd.S = the coefficients of R.
function analyze!(fd::DeviceDiag3, R)
    (; S, T) = fd
    nx, ny, nz = size(S)
    apply_line!(by_first(S, nx), fd.x.fwd, by_first(R, nx), Val(1))
    swap_dims!(T, S, (nx, ny, nz))
    apply_line!(by_first(S, ny), fd.y.fwd, by_first(T, ny), Val(1))
    swap_dims!(T, S, (ny, nx, nz))
    apply_line!(by_last(S, nz), fd.z.fwd, by_last(T, nz), Val(2))
    return S
end
# X, which may be fd.T, = the array of the coefficients fd.S.
function synthesize!(X, fd::DeviceDiag3)
    (; S, T) = fd
    nx, ny, nz = size(S)
    apply_line!(by_last(T, nz), fd.z.bwd, by_last(S, nz), Val(2))
    swap_dims!(S, T, (nx, ny, nz))
    apply_line!(by_first(T, ny), fd.y.bwd, by_first(S, ny), Val(1))
    swap_dims!(S, T, (ny, nx, nz))
    apply_line!(by_first(X, nx), fd.x.bwd, by_first(S, nx), Val(1))
    return X
end

solve_poisson!(X, R, fd::DeviceDiag3) = (analyze!(fd, R); divide_by_eigenvalues!(fd, eltype(X)); synthesize!(X, fd))

# As in 2D, R plus the change that the solve makes.
function solve_helmholtz!(X, R, fd::DeviceDiag3, c)
    analyze!(fd, R)
    scale_to_change!(fd, eltype(X), c)
    D = synthesize!(fd.T, fd)
    each_entry(k -> (@inbounds X[k] = R[k] + D[k]; nothing), X)
    return X
end

# --- The walls' velocities -----------------------------------------------------------------------

# In place of a no-slip wall's function of (s1, s2, t): its two components, each where the velocity's
# unknowns next to the wall need it (wall_value), at the time of the last set_walls!.
struct WallValues{A}
    values::NTuple{2, A}
end
Base.@propagate_inbounds wall_value(bc::NoSlip{<:WallValues}, a1, a2, i1, i2, t, c) = bc.wall_velocity.values[c][i1, i2]

struct DeviceWalls{B, C, H}
    bcs::B                      # the problem's conditions
    device::C                   # the same with WallValues
    host::H                     # the CPU's copies: (; values, fresh) for each moving wall, otherwise nothing
    time::Base.RefValue{Float64}
end

# Whether a side has values to set: a no-slip wall that is not at rest by construction.
moving(bc) = bc isa NoSlip && bc.wall_velocity !== at_rest

wall_axes(g::Grid3) = (west = (g.yaxis, g.zaxis), east = (g.yaxis, g.zaxis), south = (g.xaxis, g.zaxis), north = (g.xaxis, g.zaxis),
                       back = (g.xaxis, g.yaxis), front = (g.xaxis, g.yaxis))

function device_walls(backend, ::Type{T}, g::Grid3, bcs) where {T}
    n = (west = (g.Ny, g.Nz), east = (g.Ny, g.Nz), south = (g.Nx, g.Nz), north = (g.Nx, g.Nz), back = (g.Nx, g.Ny), front = (g.Nx, g.Ny))
    sizes((n1, n2)) = ((n1 + 1, n2 + 2), (n1 + 2, n2 + 1))
    sides = map(side -> bcs[side], (west = :west, east = :east, south = :south, north = :north, back = :back, front = :front))
    device = map((bc, m) -> bc isa NoSlip ? NoSlip(WallValues(map(s -> device_zeros(backend, T, s), sizes(m)))) : bc, sides, n)
    host = map((bc, m) -> moving(bc) ? map(s -> (values = zeros(T, s), fresh = zeros(T, s)), sizes(m)) : nothing, sides, n)
    return DeviceWalls(sides, device, host, Ref(NaN))
end

# The walls' velocities at time t, by the problem's functions on the CPU's grid g.
function set_walls!(w::DeviceWalls, g::Grid3, t)
    w.time[] === Float64(t) && return nothing
    map(w.bcs, w.device, w.host, wall_axes(g)) do bc, device, host, (a1, a2)
        host === nothing || foreach(c -> set_wall!(device.wall_velocity.values[c], host[c], bc, a1, a2, t, c), 1:2)
        nothing
    end
    w.time[] = t
    return nothing
end
function set_wall!(A, (; values, fresh), bc, a1, a2, t, c)
    for j in axes(fresh, 2), i in axes(fresh, 1)
        fresh[i, j] = wall_value(bc, a1, a2, i, j, t, c)
    end
    fresh == values && return nothing
    copyto!(values, fresh)
    copyto!(A, values)
    return nothing
end

# --- The eddy viscosity's models -----------------------------------------------------------------

# A function of the position as its values at the cells: a damping, which does not change in time.
struct CellValues{A}
    values::A
end
Base.@propagate_inbounds (v::CellValues)(i, j, k) = v.values[i, j, k]
Base.@propagate_inbounds model_position(::Smagorinsky{<:CellValues}, g::Grid3, i, j, k) = (i, j, k)

device_model(backend, ::Type{T}, g::Grid3, m::Smagorinsky{Nothing}) where {T} = Smagorinsky(T(m.constant), nothing)
function device_model(backend, ::Type{T}, g::Grid3, m::Smagorinsky) where {T}
    f = [T(m.damping(centre(g, i, j, k)...)) for i in 1:g.Nx+2, j in 1:g.Ny+2, k in 1:g.Nz+2]
    return Smagorinsky(T(m.constant), CellValues(on_device(backend, f)))
end
device_model(backend, ::Type{T}, g::Grid3, m::WALE) where {T} = WALE(T(m.constant))
device_model(backend, ::Type{T}, g::Grid3, m::Vreman) where {T} = Vreman(T(m.constant))
device_model(backend, ::Type{T}, g::Grid3, m::DynamicSmagorinsky) where {T} = DynamicSmagorinsky(m.averaged, T(m.max_coefficient))
device_model(backend, ::Type{T}, g::Grid3, m::LESModel) where {T} = m

# --- The interface -------------------------------------------------------------------------------

struct DeviceWorkspace3{G, S, H, A, W, V, F}
    grid::G                     # the grid on the device, its numbers of the type T
    solver::S                   # FFTSolver3 of a DeviceDiag3; project! leaves div(u*) in solver.D
    hz::H                       # Helmholtz3 of three of them for implicit viscosity, otherwise nothing
    Φ::A                        # pressure increment
    walls::W
    visc::V                     # EddyViscosity3 with a viscosity model, otherwise nothing
    forcing::F                  # with a forcing, a DeviceForcing or a HostForcing, otherwise nothing
end

on_host(st::Fields3) = Fields3(map(A -> Array{Float64, 3}(Array(A)), (st.U, st.V, st.W, st.P))..., st.grid)

to_precision(::Type{T}, g::Grid3) where {T} =
    Grid3(g.Nx, g.Ny, g.Nz, T(g.Lx), T(g.Ly), T(g.Lz), T(g.dx), T(g.dy), T(g.dz), g.ends, to_precision(T, g.xaxis),
          to_precision(T, g.yaxis), to_precision(T, g.zaxis))
to_device(backend, g::Grid3) =
    Grid3(g.Nx, g.Ny, g.Nz, g.Lx, g.Ly, g.Lz, g.dx, g.dy, g.dz, g.ends, to_device(backend, g.xaxis), to_device(backend, g.yaxis),
          to_device(backend, g.zaxis))

function workspace3(d::OnDevice, pb::Problem, ts::TimeScheme)
    check3(d.d, pb)
    T, b, g, bcs = precision_of(d), d.backend, grid3(d.d, pb), boundary_conditions(pb)
    check_ends(g, bcs)
    allocate(n...) = device_zeros(b, T, n)
    allocate(n::Tuple) = device_zeros(b, T, n)
    buffers = Dict{Any, Any}()                          # the transforms' complex arrays, which the solves share
    on_backend(fd::FastDiag3) = DeviceDiag3(b, T, fd, buffers)
    solver = FFTSolver3(on_backend(FFTSolver3(g).fd), allocate(g.Nx, g.Ny, g.Nz), allocate(g.Nx, g.Ny, g.Nz))
    hz = nothing
    if uses_implicit_viscous(ts)
        h = Helmholtz3(g, bcs)
        hz = Helmholtz3(map(on_backend, (h.u, h.v, h.w))..., map(r -> allocate(size(r)), (h.ru, h.rv, h.rw))..., h.ur, h.vr, h.wr)
    end
    visc = has_variable_viscosity(pb) ? EddyViscosity3(g, device_model(b, T, g, viscosity_model(pb)), allocate) : nothing
    sizes = ((g.Nx + 1, g.Ny + 2, g.Nz + 2), (g.Nx + 2, g.Ny + 1, g.Nz + 2), (g.Nx + 2, g.Ny + 2, g.Nz + 1))
    forcing = has_forcing(pb) ? forcing_evaluator(b, T, g, pb, sizes) : nothing
    return DeviceWorkspace3(to_device(b, to_precision(T, g)), solver, hz, allocate(g.Nx, g.Ny, g.Nz), device_walls(b, T, g, bcs), visc, forcing)
end

function initial_state3(d::OnDevice, pb::Problem)
    st, T = initial_state3(d.d, pb), precision_of(d)
    return Fields3(map(A -> on_device(d.backend, T.(A)), (st.U, st.V, st.W, st.P))..., st.grid)
end

function add_forcing!(F::NTuple{3, Any}, f::DeviceForcing, pb::Problem, time)
    U, V, W = F
    g = f.grid
    t = convert(typeof(g.dx), time)
    each_cell((i, j, k) -> (@inbounds U[i, j, k] += forcing(pb, uface(g, i, j, k)..., t)[1]; nothing), U, u_unknowns(g), 2:g.Ny+1, 2:g.Nz+1)
    each_cell((i, j, k) -> (@inbounds V[i, j, k] += forcing(pb, vface(g, i, j, k)..., t)[2]; nothing), V, 2:g.Nx+1, v_unknowns(g), 2:g.Nz+1)
    each_cell((i, j, k) -> (@inbounds W[i, j, k] += forcing(pb, wface(g, i, j, k)..., t)[3]; nothing), W, 2:g.Nx+1, 2:g.Ny+1, w_unknowns(g))
    return nothing
end

function apply_bc!(d::OnDevice, ws::DeviceWorkspace3, st::Fields3, pb::Problem, t)
    set_walls!(ws.walls, st.grid, t)
    return apply_bc!(st.U, st.V, st.W, ws.grid, ws.walls.device, convert(eltype(st.U), t))
end
convection!(C::Tuple, d::OnDevice, ws::DeviceWorkspace3, st::Fields3, pb::Problem, t) =
    convection!(C[1], C[2], C[3], st.U, st.V, st.W, ws.grid)
laplacian!(L::Tuple, d::OnDevice, ws::DeviceWorkspace3, st::Fields3, pb::Problem, t) =
    laplacian!(L[1], L[2], L[3], st.U, st.V, st.W, ws.grid)
add_pressure_gradient!(d::OnDevice, ws::DeviceWorkspace3, st::Fields3, c) =
    add_pressure_gradient!(st.U, st.V, st.W, st.P, ws.grid, convert(eltype(st.U), c))
function implicit_viscous!(d::OnDevice, ws::DeviceWorkspace3, st::Fields3, c, pb::Problem, t)
    T = eltype(st.U)
    set_walls!(ws.walls, st.grid, t)
    return helmholtz!(st.U, st.V, st.W, ws.hz, ws.grid, convert(T, c), ws.walls.device, convert(T, t))
end
function stress_divergence!(S::Tuple, d::OnDevice, ws::DeviceWorkspace3, st::Fields3, pb::Problem, t)
    νmax = eddy_viscosity!(ws.visc, st.U, st.V, st.W, ws.grid, convert(eltype(st.U), viscosity(pb)))
    viscous_stress!(S[1], S[2], S[3], ws.visc, st.U, st.V, st.W, ws.grid)
    return Float64(νmax)
end
add_forcing!(F::Tuple, d::OnDevice, ws::DeviceWorkspace3, pb::Problem, t) = add_forcing!(F, ws.forcing, pb, t)
function project!(d::OnDevice, ws::DeviceWorkspace3, st::Fields3, dt, pb::Problem, t)
    T = eltype(st.U)
    set_walls!(ws.walls, st.grid, t)
    project!(st.U, st.V, st.W, ws.Φ, ws.solver, ws.grid, convert(T, dt), ws.walls.device, convert(T, t))
    return nothing
end
update_pressure!(d::OnDevice, ws::DeviceWorkspace3, st::Fields3, nu_cn) =
    add_pressure_increment!(st.P, ws.Φ, ws.solver.D, convert(eltype(st.P), nu_cn / 2))
update_pressure_variable!(d::OnDevice, ws::DeviceWorkspace3, st::Fields3, pb::Problem) =
    add_pressure_increment!(st.P, ws.Φ, ws.solver.D, ws.visc)
