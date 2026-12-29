# The fast real transforms of the solver layer (solvers.jl) through complex FFTs, for the devices whose
# FFT libraries have no real-to-real transforms (cuFFT, Metal's). Each of FFTW's kinds that a line
# solver uses is one forward complex FFT of M points between two maps: load, the k-th complex number
# of a line from its N real ones, and unload, the k-th real result from the FFT. They give FFTW's
# unnormalized transforms of the same kind, its halfcomplex order included:
#   kind                 M     by
#   REDFT10 / REDFT01    N     the even entries followed by the odd ones reversed (Makhoul 1980)
#   RODFT10 / RODFT01    N     the same, of (-1)^j x_j in, or out, and in reverse order
#   REDFT11 / RODFT11    N/2   pairs of entries from the two ends as one complex number
#   RODFT00              2N+2  the odd extension
#   REDFT00              2N-2  the even extension
#   R2HC / HC2R          N     the line itself
# j and k below count from 0, X(j) is entry j of the line, and w its factors (twiddles).
function fft_points(kind, N)
    kind in (FFTW.REDFT11, FFTW.RODFT11) && isodd(N) &&
        throw(ArgumentError("a transform of kind $kind through a complex FFT takes an even number of points; got $N"))
    kind in (FFTW.REDFT11, FFTW.RODFT11) && return N ÷ 2
    kind == FFTW.RODFT00 && return 2N + 2
    kind == FFTW.REDFT00 && return 2N - 2
    return N
end
function twiddles(kind, N)
    kind in (FFTW.REDFT10, FFTW.REDFT01, FFTW.RODFT10, FFTW.RODFT01) && return [cispi(-k / 2N) for k in 0:N-1]
    kind in (FFTW.REDFT11, FFTW.RODFT11) && return [cispi(-k / 4N) for k in 0:2N]
    return ComplexF64[]
end

const DCT2, DCT3, DCT4, DCT1 = Val(FFTW.REDFT10), Val(FFTW.REDFT01), Val(FFTW.REDFT11), Val(FFTW.REDFT00)
const DST2, DST3, DST4, DST1 = Val(FFTW.RODFT10), Val(FFTW.RODFT01), Val(FFTW.RODFT11), Val(FFTW.RODFT00)
const TO_HALFCOMPLEX, FROM_HALFCOMPLEX = Val(FFTW.R2HC), Val(FFTW.HC2R)

@inline alternate(k, x) = iseven(k) ? x : -x                 # (-1)^k x

# Where entry k of the line stands once its even entries go first and its odd ones follow reversed,
# and which entry stands at j.
@inline shuffled(j, N) = 2j < N ? 2j : 2 * (N - 1 - j) + 1
@inline place(k, N) = iseven(k) ? k ÷ 2 : N - 1 - k ÷ 2

@inline load(::typeof(DCT2), X, w, j, N) = complex(X(shuffled(j, N)))
@inline unload(::typeof(DCT2), F, w, k, N) = 2 * real(w[k+1] * F(k))
@inline load(::typeof(DST2), X, w, j, N) = (m = shuffled(j, N); complex(alternate(m, X(m))))
@inline unload(::typeof(DST2), F, w, k, N) = 2 * real(w[N-k] * F(N - 1 - k))

@inline load(::typeof(DCT3), X, w, j, N) = j == 0 ? complex(X(0)) : w[j+1] * complex(X(j), X(N - j))
@inline unload(::typeof(DCT3), F, w, k, N) = real(F(place(k, N)))
@inline load(::typeof(DST3), X, w, j, N) = j == 0 ? complex(X(N - 1)) : w[j+1] * complex(X(N - 1 - j), X(j - 1))
@inline unload(::typeof(DST3), F, w, k, N) = alternate(k, real(F(place(k, N))))

@inline load(::typeof(DCT4), X, w, j, N) = w[4j+2] * complex(X(2j), X(N - 1 - 2j))
@inline load(::typeof(DST4), X, w, j, N) = w[4j+2] * complex(X(N - 1 - 2j), X(2j))
@inline function unload(::typeof(DCT4), F, w, k, N)
    m = iseven(k) ? k ÷ 2 : (N - 1 - k) ÷ 2
    c = w[4m+1] * F(m)
    return iseven(k) ? 2 * real(c) : -2 * imag(c)
end
@inline unload(::typeof(DST4), F, w, k, N) = alternate(k, unload(DCT4, F, w, k, N))

@inline load(::typeof(DST1), X, w, j, N) = j == 0 || j == N + 1 ? complex(zero(X(0))) : j <= N ? complex(X(j - 1)) : complex(-X(2N + 1 - j))
@inline unload(::typeof(DST1), F, w, k, N) = -imag(F(k + 1))
@inline load(::typeof(DCT1), X, w, j, N) = complex(X(j < N ? j : 2N - 2 - j))
@inline unload(::typeof(DCT1), F, w, k, N) = real(F(k))

@inline load(::typeof(TO_HALFCOMPLEX), X, w, j, N) = complex(X(j))
@inline unload(::typeof(TO_HALFCOMPLEX), F, w, k, N) = 2k <= N ? real(F(k)) : imag(F(N - k))
@inline load(::typeof(FROM_HALFCOMPLEX), X, w, j, N) =            # the conjugate, whose forward FFT is the inverse one
    j == 0 || 2j == N ? complex(X(j)) : 2j < N ? complex(X(j), -X(N - j)) : complex(X(N - j), X(j))
@inline unload(::typeof(FROM_HALFCOMPLEX), F, w, k, N) = real(F(k))

# The transform of one kind along dimension D of real matrices nx × ny on a device: the FFT's array Z
# and its plan, made by the device's own library through AbstractFFTs' interface.
struct LineTransform{K, D, V, Z, P}
    N::Int
    w::V
    Z::Z
    plan::P
end

# Transforms of the same size may share Z and the plan, kept in `buffers`, as one ends before the next.
function LineTransform(backend, ::Type{T}, kind, D, nx, ny, buffers = Dict{Any, Any}()) where {T}
    N = D == 1 ? nx : ny
    M = fft_points(kind, N)
    w = on_device(backend, Vector{Complex{T}}(twiddles(kind, N)))
    n = D == 1 ? (M, ny) : (nx, M)
    Z, plan = get!(buffers, (T, D, n)) do
        A = device_zeros(backend, Complex{T}, n)
        (A, FFTW.plan_fft!(A, D))
    end
    return LineTransform{kind, D, typeof(w), typeof(Z), typeof(plan)}(N, w, Z, plan)
end

# Y = the transform of X (Y may be X itself).
function transform!(Y, t::LineTransform{K, 1}, X) where {K}
    (; N, w, Z) = t
    each_cell(Z, 1:size(Z, 1), 1:size(Z, 2)) do k, m
        @inbounds Z[k, m] = load(Val(K), j -> (@inbounds X[j+1, m]), w, k - 1, N)
    end
    t.plan * Z
    each_cell(Y, 1:N, 1:size(Z, 2)) do k, m
        @inbounds Y[k, m] = unload(Val(K), j -> (@inbounds Z[j+1, m]), w, k - 1, N)
    end
    return Y
end
function transform!(Y, t::LineTransform{K, 2}, X) where {K}
    (; N, w, Z) = t
    each_cell(Z, 1:size(Z, 1), 1:size(Z, 2)) do m, k
        @inbounds Z[m, k] = load(Val(K), j -> (@inbounds X[m, j+1]), w, k - 1, N)
    end
    t.plan * Z
    each_cell(Y, 1:size(Z, 1), 1:N) do m, k
        @inbounds Y[m, k] = unload(Val(K), j -> (@inbounds Z[m, j+1]), w, k - 1, N)
    end
    return Y
end
