# What OnDevice (src/mac/device.jl) takes from KernelAbstractions.jl: the loops over the cells as
# kernels, for arrays other than the CPU's, and the device's arrays.
module SwirlCFDKernelAbstractionsExt
using SwirlCFD, KernelAbstractions
using KernelAbstractions: Backend, get_backend, supports_float64, synchronize
using Adapt: Adapt, adapt

@kernel inbounds = true function cell_kernel!(f)
    i, j = @index(Global, NTuple)
    f(i, j)
end
@kernel inbounds = true function entry_kernel!(f)
    k = @index(Global, Linear)
    f(k)
end

# The kernels of one task run in the order they are launched, so nothing waits here: reading an array
# back does.
function SwirlCFD.each_cell(f::F, A::AbstractArray, is, js) where {F}
    isempty(is) || isempty(js) || cell_kernel!(get_backend(A))(f; ndrange = (is, js))
    return nothing
end
function SwirlCFD.each_entry(f::F, A::AbstractArray) where {F}
    entry_kernel!(get_backend(A))(f; ndrange = length(A))
    return nothing
end

SwirlCFD.default_precision(b::Backend) = supports_float64(b) ? Float64 : Float32
SwirlCFD.device_wait(b::Backend) = synchronize(b)
SwirlCFD.device_zeros(b::Backend, ::Type{T}, dims) where {T} = KernelAbstractions.zeros(b, T, dims...)
function SwirlCFD.on_device(b::Backend, A::Array)
    B = KernelAbstractions.allocate(b, eltype(A), size(A)...)
    copyto!(B, A)
    return B
end

# A kernel's closure holds the grid, whose axes may hold arrays, and the scalars' conditions, whose
# data are arrays (SideValues).
Adapt.adapt_structure(to, bc::SwirlCFD.Dirichlet) = SwirlCFD.Dirichlet(adapt(to, bc.value))
Adapt.adapt_structure(to, bc::SwirlCFD.Neumann) = SwirlCFD.Neumann(adapt(to, bc.derivative))
Adapt.adapt_structure(to, v::SwirlCFD.SideValues) = SwirlCFD.SideValues(adapt(to, v.values))
Adapt.adapt_structure(to, a::SwirlCFD.StretchedAxis) =
    SwirlCFD.StretchedAxis(adapt(to, a.f), adapt(to, a.c), adapt(to, a.w), adapt(to, a.d))
Adapt.adapt_structure(to, g::SwirlCFD.Grid) =
    SwirlCFD.Grid(g.Nx, g.Ny, g.Lx, g.Ly, g.dx, g.dy, g.ends, adapt(to, g.xaxis), adapt(to, g.yaxis), g.solids)

end
