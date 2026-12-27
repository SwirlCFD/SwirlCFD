# Long lines: the 1D operators of line.jl and the direct solves on a line of many elements. An
# element's nodes are coupled to those of the elements beside it alone, so each operator's matrix is
# a narrow band, where a product with the full matrix costs O(N²) for each line of nodes across it,
# and so does a change to the eigenvectors' basis. On more than LONG_LINE elements the operators are
# applied by their bands and the solves eliminate along the line, both in O(N); on fewer the products
# with the full matrices, by BLAS, are as fast. (At p = 4 a step's operators and solves take about as
# long either way on 16 to 20 elements along x, less by the bands on one BLAS thread, more on four.)
const LONG_LINE = 16

# A 1D operator M, applied along x (along_x!) or along y (along_y!). On a long line column k of M is
# B[:, k] in the rows from first[k] on, and the entries that a periodic line's face at L = 0 adds in
# the opposite corners are listed apart, as (row, column, value). On another line B is empty.
struct LineMatrix <: AbstractMatrix{Float64}
    M::Matrix{Float64}
    first::Vector{Int}
    B::Matrix{Float64}
    corners::Vector{Tuple{Int, Int, Float64}}
end

function LineMatrix(M::Matrix{Float64}, K::Int)
    K > LONG_LINE || return LineMatrix(M, Int[], zeros(0, 0), Tuple{Int, Int, Float64}[])
    nr, nc = size(M) .÷ K                       # rows and columns to an element
    inside(i, k) = abs(cld(i, nr) - cld(k, nc)) <= 1
    entries = findall(!iszero, M)
    corners = [(i, k, M[i, k]) for (i, k) in Tuple.(entries) if !inside(i, k)]
    lo, hi = fill(size(M, 1), size(M, 2)), ones(Int, size(M, 2))
    for (i, k) in Tuple.(entries)
        inside(i, k) && ((lo[k], hi[k]) = (min(lo[k], i), max(hi[k], i)))
    end
    w = maximum(hi .- lo) + 1
    first = min.(lo, size(M, 1) - w + 1)
    B = [inside(first[k] + i - 1, k) ? M[first[k]+i-1, k] : 0.0 for i in 1:w, k in axes(M, 2)]
    return LineMatrix(M, first, B, corners)
end

Base.size(m::LineMatrix) = size(m.M)
Base.@propagate_inbounds Base.getindex(m::LineMatrix, i::Int, k::Int) = m.M[i, k]
is_long(m::LineMatrix) = !isempty(m.B)

# A = α M U + β A, with β = 0 or 1. (BLAS is called directly: mul! with an α known only at run time
# allocates on Julia 1.10.)
function along_x!(A, m::LineMatrix, U, α = 1.0, β = 0.0)
    is_long(m) || return BLAS.gemm!('N', 'N', α, m.M, U, β, A)
    B, first = m.B, m.first
    β == 0 && fill!(A, 0.0)
    @inbounds for J in axes(U, 2)
        for k in axes(U, 1)
            o, c = first[k] - 1, α * U[k, J]
            @simd ivdep for i in axes(B, 1)
                A[o+i, J] += B[i, k] * c
            end
        end
        for (i, k, v) in m.corners
            A[i, J] += α * v * U[k, J]
        end
    end
    return A
end

# A = α U Mᵀ + β A, with β = 0 or 1.
function along_y!(A, U, m::LineMatrix, α = 1.0, β = 0.0)
    is_long(m) || return BLAS.gemm!('N', 'T', α, U, m.M, β, A)
    B, first = m.B, m.first
    β == 0 && fill!(A, 0.0)
    @inbounds for k in axes(U, 2), i in axes(B, 1)
        add_column!(A, first[k] - 1 + i, U, k, α * B[i, k])
    end
    for (i, k, v) in m.corners
        add_column!(A, i, U, k, α * v)
    end
    return A
end

@inline function add_column!(A, i, U, k, c)
    @inbounds @simd ivdep for I in axes(U, 1)
        A[I, i] += c * U[I, k]
    end
    return nothing
end

# A line as the solver below takes it: an operator A, the weights ω that make it symmetric, its
# eigenvectors, and whether the line may be eliminated (viscous_line and pressure_line, line.jl).
struct SolverLine
    A::Matrix{Float64}
    ω::Vector{Float64}
    dense::DenseLine
    long::Bool
end

# The solver of L = A_x ⊗ I + I ⊗ A_y for two of the DGSEM's lines, each operator symmetric in its
# line's weights ω and negative semidefinite. Where neither line is long, or the long one is
# periodic, it is fast diagonalization (FastDiag, solvers.jl). Else the longer such line is
# eliminated instead of diagonalized: in the basis of the other's eigenvectors, L is A + λ_j along
# the line for each eigenvalue λ_j, and
#   Helmholtz's (I - c L) X = R is (ω (1 - c λ_j) + c H) X = ω R,
#   Poisson's          L X = R     (-ω λ_j       +   H) X = -ω R,    H = -ω A,
# whose matrices are symmetric and positive definite, with H's band: L D Lᵀ needs no pivoting. All j
# are eliminated side by side, j the first index of the arrays. A singular L is singular for one j
# alone, where the solution is a constant along the line: that part of R is dropped, the last
# unknown set to zero, and then the mean taken out, as fast diagonalization drops the null mode.
struct LineSolver{F}
    fd::F                       # fast diagonalization of L
    along::Int                  # the direction eliminated: 1 (x), 2 (y), or 0 for fast diagonalization
    ω::Vector{Float64}          # the eliminated line's weights
    H::Matrix{Float64}          # H's lower band, H[k, i] the entry in row i + k - 1 of column i
    Z::Matrix{Float64}          # the right-hand side and the solution in the other line's basis
    poisson::Array{Float64, 3}  # the factors of Poisson's matrices (factorize!), made by the first solve
    helmholtz::Vector{Array{Float64, 3}}    # and of Helmholtz's for the last values of c: a scheme's
    c::Vector{Float64}          # substeps take three in turn, the same in every step unless ν varies
    oldest::Base.RefValue{Int}  # the one to replace next
    ready::Base.RefValue{Bool}  # whether Poisson's are made
end

function LineSolver(x::SolverLine, y::SolverLine)
    fd = FastDiag(x.dense, y.dense)
    nx, ny = length(x.ω), length(y.ω)
    along = x.long && (!y.long || nx >= ny) ? 1 : y.long ? 2 : 0
    along == 0 && return LineSolver(fd, 0, Float64[], zeros(0, 0), zeros(0, 0), zeros(0, 0, 0), Array{Float64, 3}[], Float64[],
                                    Ref(1), Ref(false))
    (; A, ω), m = along == 1 ? (x, ny) : (y, nx)
    H = lower_band(-(ω .* A))
    F() = zeros(m, size(H)...)
    return LineSolver(fd, along, ω, H, zeros(m, length(ω)), F(), [F() for _ in 1:3], fill(NaN, 3), Ref(1), Ref(false))
end

# The lower band of a symmetric matrix, its entries that are rounding errors left out (Dv G's
# beyond the band are, of products that cancel).
function lower_band(H)
    N, tiny = size(H, 1), 1e-13 * maximum(abs, H)
    h = maximum(i[1] - i[2] for i in CartesianIndices(H) if abs(H[i]) > tiny)
    return [i + k <= N ? (H[i+k, i] + H[i, i+k]) / 2 : 0.0 for k in 0:h, i in 1:N]
end

# The line whose eigenvectors a solve takes, across the eliminated one.
across(s::LineSolver) = s.along == 1 ? s.fd.y : s.fd.x

# F = L D Lᵀ of ω (a - b λ_j) + c H for every j: 1/D in F[j, 1, i], and L's entry in row i + k - 1 of
# column i in F[j, k, i]. null is the j whose matrix is singular (0: none), its last pivot zero.
function factorize!(F, s::LineSolver, a, b, c, null = 0)
    H, ω, λ = s.H, s.ω, across(s).λ
    m, w, N = size(F)
    @inbounds for i in 1:N
        for k in 1:w, j in 1:m
            F[j, k, i] = c * H[k, i]
        end
        for j in 1:m
            F[j, 1, i] += ω[i] * (j == null ? 0.0 : a - b * λ[j])
        end
    end
    @inbounds for i in 1:N
        for j in 1:m
            F[j, 1, i] = i == N && j == null ? 0.0 : 1 / F[j, 1, i]
        end
        top = min(w, N - i + 1)
        for k in 2:top, l in k:top
            @simd ivdep for j in 1:m
                F[j, l-k+1, i+k-1] -= F[j, l, i] * F[j, k, i] * F[j, 1, i]
            end
        end
        for k in 2:top
            @simd ivdep for j in 1:m
                F[j, k, i] *= F[j, 1, i]
            end
        end
    end
    return F
end

# Z becomes the solution of L D Lᵀ X = Z.
function substitute!(Z, F)
    m, w, N = size(F)
    @inbounds for i in 1:N, k in 2:min(w, N - i + 1)
        @simd ivdep for j in 1:m
            Z[j, i+k-1] -= F[j, k, i] * Z[j, i]
        end
    end
    @inbounds for i in N:-1:1
        @simd ivdep for j in 1:m
            Z[j, i] *= F[j, 1, i]
        end
        for k in 2:min(w, N - i + 1)
            @simd ivdep for j in 1:m
                Z[j, i] -= F[j, k, i] * Z[j, i+k-1]
            end
        end
    end
    return Z
end

# Z = a R in the basis of the other line's eigenvectors, and back.
to_modes!(s::LineSolver, R, a) = s.along == 1 ? mul!(s.Z, s.fd.y.Si, transpose(R), a, 0.0) : mul!(s.Z, s.fd.x.Si, R, a, 0.0)
from_modes!(X, s::LineSolver) = s.along == 1 ? mul!(X, transpose(s.Z), transpose(s.fd.y.S)) : mul!(X, s.fd.x.S, s.Z)

function weigh!(Z, ω)
    @inbounds for i in axes(Z, 2), j in axes(Z, 1)
        Z[j, i] *= ω[i]
    end
    return Z
end

# Take the weighted mean along the line out of row j.
function remove_mean!(Z, ω, j)
    mean = sum(ω[i] * Z[j, i] for i in eachindex(ω)) / sum(ω)
    for i in eachindex(ω)
        Z[j, i] -= mean
    end
    return Z
end

function solve_poisson!(X, R, s::LineSolver)
    s.along == 0 && return solve_poisson!(X, R, s.fd)
    null = s.fd.null > 0 ? across(s).null : 0
    if !s.ready[]
        factorize!(s.poisson, s, 0.0, 1.0, 1.0, null)
        s.ready[] = true
    end
    to_modes!(s, R, -1.0)
    null > 0 && remove_mean!(s.Z, s.ω, null)
    substitute!(weigh!(s.Z, s.ω), s.poisson)
    null > 0 && remove_mean!(s.Z, s.ω, null)
    return from_modes!(X, s)
end

function solve_helmholtz!(X, R, s::LineSolver, c)
    s.along == 0 && return solve_helmholtz!(X, R, s.fd, c)
    k = findfirst(==(c), s.c)
    if k === nothing                            # factorize in place of the oldest
        k = s.oldest[]
        s.oldest[] = mod1(k + 1, length(s.c))
        factorize!(s.helmholtz[k], s, 1.0, c, c)
        s.c[k] = c
    end
    to_modes!(s, R, 1.0)
    substitute!(weigh!(s.Z, s.ω), s.helmholtz[k])
    return from_modes!(X, s)
end
