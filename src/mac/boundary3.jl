# Boundary conditions on MAC2's 3D grid (grid3.jl): walls (NoSlip, FreeSlip) close a side, and
# periodic sides wrap the grid around (boundary_conditions.jl). apply_bc! sets what they fix: the
# normal velocity on a wall's faces, the tangential velocities' ghosts beyond it, and the copies
# across periodic sides. The x sides go first, then y and z, each over the whole of the other two
# directions, ghosts included, so that the ghosts along the box's edges are set too (no stencil
# reads them, but they stay finite and repeat across periodic sides).

grid_ends3(bcs) = (west = grid_end(bcs.west), east = grid_end(bcs.east), south = grid_end(bcs.south), north = grid_end(bcs.north),
                   back = grid_end(bcs.back), front = grid_end(bcs.front))

function check_ends(g::Grid3, bcs)
    g.ends === grid_ends3(bcs) ||
        throw(ArgumentError("the grid ends as $(g.ends), but the boundary conditions end it as $(grid_ends3(bcs))"))
    return nothing
end

# Component c, the first or the second along the side, of a no-slip wall's velocity, at the indices i1
# and i2 of the axes a1 and a2 the side lies along: on a face along its own direction, at a cell along
# the other. On a device it is an entry of an array (WallValues, device3.jl).
@inline at(a, i, onface) = onface ? face_at(a, i) : cell_at(a, i)
Base.@propagate_inbounds wall_value(bc::NoSlip, a1, a2, i1, i2, t, c) =
    bc.wall_velocity(at(a1, i1, c == 1), at(a2, i2, c == 2), t)[c]

# A tangential velocity's ghost beyond a wall, from the value inside: 2 u_wall - u on a no-slip wall
# moving at u_wall, u on a free-slip one.
Base.@propagate_inbounds wall_ghost(bc::NoSlip, inner, a1, a2, i1, i2, t, c) = 2 * wall_value(bc, a1, a2, i1, i2, t, c) - inner
@inline wall_ghost(::FreeSlip, inner, a1, a2, i1, i2, t, c) = inner

function apply_bc!(U::AbstractArray{<:Real, 3}, V, W, g::Grid3, bcs::NamedTuple, t)
    check_ends(g, bcs)
    x_side!(U, V, W, g, bcs.west, true, t)
    x_side!(U, V, W, g, bcs.east, false, t)
    y_side!(U, V, W, g, bcs.south, true, t)
    y_side!(U, V, W, g, bcs.north, false, t)
    z_side!(U, V, W, g, bcs.back, true, t)
    z_side!(U, V, W, g, bcs.front, false, t)
    return nothing
end

# --- x sides (west, lo = true; east): U is normal, V and W tangential ------------------------

function x_side!(U, V, W, g::Grid3, bc::Union{NoSlip, FreeSlip}, lo::Bool, t)
    Nx, Ny, Nz, ay, az = g.Nx, g.Ny, g.Nz, g.yaxis, g.zaxis
    f, gh, in = lo ? (1, 1, 2) : (Nx + 1, Nx + 2, Nx + 1)
    each_cell(U, 1:Ny+2, 1:Nz+2) do j, k
        @inbounds U[f, j, k] = zero(eltype(U))
    end
    each_cell_in_order(V, 1:Ny+1, 1:Nz+2) do j, k
        @inbounds V[gh, j, k] = wall_ghost(bc, V[in, j, k], ay, az, j, k, t, 1)
    end
    each_cell_in_order(W, 1:Ny+2, 1:Nz+1) do j, k
        @inbounds W[gh, j, k] = wall_ghost(bc, W[in, j, k], ay, az, j, k, t, 2)
    end
    return nothing
end

function x_side!(U, V, W, g::Grid3, ::Periodic, lo::Bool, t)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    if lo                                        # U[Nx+1, :, :] is unknown, U[1, :, :] its copy
        each_cell(U, 1:Ny+2, 1:Nz+2) do j, k
            @inbounds U[1, j, k] = U[Nx+1, j, k]
        end
        each_cell(V, 1:Ny+1, 1:Nz+2) do j, k
            @inbounds V[1, j, k] = V[Nx+1, j, k]
        end
        each_cell(W, 1:Ny+2, 1:Nz+1) do j, k
            @inbounds W[1, j, k] = W[Nx+1, j, k]
        end
    else
        each_cell(V, 1:Ny+1, 1:Nz+2) do j, k
            @inbounds V[Nx+2, j, k] = V[2, j, k]
        end
        each_cell(W, 1:Ny+2, 1:Nz+1) do j, k
            @inbounds W[Nx+2, j, k] = W[2, j, k]
        end
    end
    return nothing
end

# --- y sides (south, lo = true; north): V is normal, U and W tangential ----------------------

function y_side!(U, V, W, g::Grid3, bc::Union{NoSlip, FreeSlip}, lo::Bool, t)
    Nx, Ny, Nz, ax, az = g.Nx, g.Ny, g.Nz, g.xaxis, g.zaxis
    f, gh, in = lo ? (1, 1, 2) : (Ny + 1, Ny + 2, Ny + 1)
    each_cell(V, 1:Nx+2, 1:Nz+2) do i, k
        @inbounds V[i, f, k] = zero(eltype(V))
    end
    each_cell_in_order(U, 1:Nx+1, 1:Nz+2) do i, k
        @inbounds U[i, gh, k] = wall_ghost(bc, U[i, in, k], ax, az, i, k, t, 1)
    end
    each_cell_in_order(W, 1:Nx+2, 1:Nz+1) do i, k
        @inbounds W[i, gh, k] = wall_ghost(bc, W[i, in, k], ax, az, i, k, t, 2)
    end
    return nothing
end

function y_side!(U, V, W, g::Grid3, ::Periodic, lo::Bool, t)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    if lo
        each_cell(V, 1:Nx+2, 1:Nz+2) do i, k
            @inbounds V[i, 1, k] = V[i, Ny+1, k]
        end
        each_cell(U, 1:Nx+1, 1:Nz+2) do i, k
            @inbounds U[i, 1, k] = U[i, Ny+1, k]
        end
        each_cell(W, 1:Nx+2, 1:Nz+1) do i, k
            @inbounds W[i, 1, k] = W[i, Ny+1, k]
        end
    else
        each_cell(U, 1:Nx+1, 1:Nz+2) do i, k
            @inbounds U[i, Ny+2, k] = U[i, 2, k]
        end
        each_cell(W, 1:Nx+2, 1:Nz+1) do i, k
            @inbounds W[i, Ny+2, k] = W[i, 2, k]
        end
    end
    return nothing
end

# --- z sides (back, lo = true; front): W is normal, U and V tangential -----------------------

function z_side!(U, V, W, g::Grid3, bc::Union{NoSlip, FreeSlip}, lo::Bool, t)
    Nx, Ny, Nz, ax, ay = g.Nx, g.Ny, g.Nz, g.xaxis, g.yaxis
    f, gh, in = lo ? (1, 1, 2) : (Nz + 1, Nz + 2, Nz + 1)
    each_cell(W, 1:Nx+2, 1:Ny+2) do i, j
        @inbounds W[i, j, f] = zero(eltype(W))
    end
    each_cell_in_order(U, 1:Nx+1, 1:Ny+2) do i, j
        @inbounds U[i, j, gh] = wall_ghost(bc, U[i, j, in], ax, ay, i, j, t, 1)
    end
    each_cell_in_order(V, 1:Nx+2, 1:Ny+1) do i, j
        @inbounds V[i, j, gh] = wall_ghost(bc, V[i, j, in], ax, ay, i, j, t, 2)
    end
    return nothing
end

function z_side!(U, V, W, g::Grid3, ::Periodic, lo::Bool, t)
    Nx, Ny, Nz = g.Nx, g.Ny, g.Nz
    if lo
        each_cell(W, 1:Nx+2, 1:Ny+2) do i, j
            @inbounds W[i, j, 1] = W[i, j, Nz+1]
        end
        each_cell(U, 1:Nx+1, 1:Ny+2) do i, j
            @inbounds U[i, j, 1] = U[i, j, Nz+1]
        end
        each_cell(V, 1:Nx+2, 1:Ny+1) do i, j
            @inbounds V[i, j, 1] = V[i, j, Nz+1]
        end
    else
        each_cell(U, 1:Nx+1, 1:Ny+2) do i, j
            @inbounds U[i, j, Nz+2] = U[i, j, 2]
        end
        each_cell(V, 1:Nx+2, 1:Ny+1) do i, j
            @inbounds V[i, j, Nz+2] = V[i, j, 2]
        end
    end
    return nothing
end
