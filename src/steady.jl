# Steady states without stepping in time to them, and the stability of a steady flow: a
# Newton–Krylov solver (steady_state) and the least stable eigenvalues of the flow linearized about
# a state (leading_modes). Both are written against the Discretization interface (interface.jl), as
# the time schemes are, and form no matrix: they use only steps from one state to another.
#
# The unknowns x are the state's own arrays: the velocity, the scalars and the multipliers (the
# pressure, and MAC2's immersed bodies' forces), with whatever ghosts they hold.
#
# steady_state solves G(x) = x, G being one step of length dt that takes convection, forcing and
# buoyancy explicitly from x (forward Euler) and the diffusion implicitly (backward Euler), with the
# incremental projection and its viscous correction (imex_step!). Whatever dt, x = G(x) only where the
# discrete steady equations hold: the step's length moves neither the solution nor its error. What a
# long step does is precondition them: as dt grows, G(x) - x tends to the steady equations' residual
# multiplied by the inverse of the Stokes operator, diffusion and pressure, which the discretizations
# solve directly (Tuckerman 1989), so that GMRES has only the convection left to deal with. A
# longer step than that also amplifies the convection of the large scales, so dt stays near
# STOKES_STEP domain widths over the velocity scale.
#
# Newton's method from a state far from the solution, such as rest, overshoots. So each iteration
# is one Newton step of a backward Euler step in time, of a length τ that grows as the residual falls
# (pseudo-transient continuation; Kelley & Keyes 1998): the term -(u - uₙ)/τ joins the explicit ones,
# and dt shortens to 1/(1/dt + 1/τ). Once τ is long this is Newton's method, and converges as it does.
# An iteration that more than doubles the residual is taken back, and tried again with a shorter τ.
struct StepMap{P, D, S, W, T, A}
    pb::P
    d::D
    st::S                       # the state the steps are taken in
    ws::W
    tw::T
    arrays::A                   # its unknowns, its own arrays
    t::Float64                  # the time the boundary data and the forcing are taken at
    steps::Base.RefValue{Int}   # steps taken
end
function StepMap(pb, d, ts, t)
    st = initial_state(d, pb)
    ws = workspace(d, pb, ts)
    tw = TimeWorkspace(velocity(st), scalar_fields(st), nothing)
    m = StepMap(pb, d, st, ws, tw, unknowns(st), t, Ref(0))
    impose!(m)
    return m
end
unknowns(st) = (velocity(st)..., values(scalar_fields(st))..., multipliers(st)...)
# How many of a vector's entries are the velocity's and the scalars', before the multipliers'.
moving(m::StepMap) = sum(length, velocity(m.st)) + sum(length, values(scalar_fields(m.st)); init = 0)

function impose!(m::StepMap)
    apply_bc!(m.d, m.st, m.pb, m.t)
    has_scalars(m.pb) && apply_scalar_bc!(m.d, m.ws, m.st, m.pb, m.t)
    return nothing
end

# The state's unknowns as one vector, and back.
function gather!(x, m::StepMap)
    o = 0
    for A in m.arrays
        copyto!(x, o + 1, A, 1, length(A))
        o += length(A)
    end
    return x
end
function scatter!(m::StepMap, x)
    o = 0
    for A in m.arrays
        copyto!(A, 1, x, o + 1, length(A))
        o += length(A)
    end
    return m.st
end

# F = G(x) - x, for a step of length dt; with τ, the step also takes -(u - uₙ)/τ, xn holding uₙ,
# for the velocity and the scalars.
function imex_step!(F, m::StepMap, x, dt, τ = Inf, xn = x)
    (; pb, d, st, ws, tw, t) = m
    m.steps[] += 1
    scatter!(m, x)
    u, cs, ν = velocity(st), scalar_fields(st), viscosity(pb)
    convection!(tw.C, d, ws, st, pb, t)
    for (E, C) in zip(tw.F, tw.C)
        @. E = -C
    end
    has_forcing(pb) && add_forcing!(tw.F, d, ws, pb, t)
    has_buoyancy(pb) && add_buoyancy!(tw.F, d, ws, st, pb, t)
    if !isempty(cs)
        scalar_convection!(tw.Cs, d, ws, st, pb, t)
        scalar_rhs!(tw, d, ws, pb, t, true)
    end
    for (X, E) in zip(u, tw.F)
        @. X += dt * E
    end
    each_scalar((X, E) -> (@. X += dt * E; nothing), cs, tw.Fs)
    if isfinite(τ)
        o = 0
        for A in Iterators.take(m.arrays, length(u) + length(cs)), i in eachindex(A)
            o += 1
            @inbounds A[i] -= dt / τ * (x[o] - xn[o])
        end
    end
    if !isempty(cs)
        implicit_scalar_diffusion!(d, ws, st, map(κ -> dt * κ, diffusivities(pb)), pb, t)
        apply_scalar_bc!(d, ws, st, pb, t)
    end
    add_pressure_gradient!(d, st, -dt)
    implicit_viscous!(d, ws, st, dt * ν, pb, t)
    apply_bc!(d, st, pb, t)
    project!(d, ws, st, dt, pb, t)
    update_pressure!(d, ws, st, 2ν)
    gather!(F, m)
    F .-= x
    return F
end

# w less its components along V's first k columns, which h takes. Rounding costs one pass some of
# their orthogonality, which a second restores: Arnoldi's method needs it, GMRES to the loose
# tolerances here does not.
function orthogonalize!(w, V, h, k, passes)
    fill!(h, 0.0)
    for _ in 1:passes
        c = view(V, :, 1:k)' * w
        mul!(w, view(V, :, 1:k), c, -1.0, 1.0)
        view(h, 1:k) .+= c
    end
    return norm(w)
end

# z with A z ≈ b by GMRES (Saad & Schultz 1986), A given as A!(w, v), w = A v: until the residual is
# rtol of b's, or V's columns are spent. Returns whether it got there.
function gmres!(z, A!, b, V, rtol)
    n = size(V, 2) - 1
    β = norm(b)
    fill!(z, 0.0)
    β == 0 && return true
    view(V, :, 1) .= b ./ β
    H, g, rot, h = zeros(n, n), zeros(n + 1), Vector{NTuple{2, Float64}}(undef, n), zeros(n)
    g[1] = β
    w, k = similar(b), 0
    while k < n && abs(g[k+1]) > rtol * β
        k += 1
        A!(w, view(V, :, k))
        η = orthogonalize!(w, V, h, k, 1)
        view(V, :, k + 1) .= w ./ η
        for i in 1:k-1                              # the earlier Givens rotations, then one of its own
            c, s = rot[i]
            h[i], h[i+1] = c * h[i] + s * h[i+1], c * h[i+1] - s * h[i]
        end
        r = hypot(h[k], η)
        c, s = rot[k] = (h[k] / r, η / r)
        h[k] = r
        view(H, 1:k, k) .= view(h, 1:k)
        g[k], g[k+1] = c * g[k], -s * g[k]
    end
    mul!(z, view(V, :, 1:k), UpperTriangular(view(H, 1:k, 1:k)) \ view(g, 1:k))
    return abs(g[k+1]) <= rtol * β
end

# The preconditioner's longest step, in flow times (flow_time). On the cavity's 64² cells at
# Re = 1000 to 5000, 5 took 0.7 to 1 times the steps that 1 did.
const STOKES_STEP = 5.0
# The domain's shortest side over the velocity scale, or its square over ν for a fluid at rest.
function flow_time(pb)
    L, U = minimum(domain(pb)), velocity_scale(pb)
    return U > 0 ? L / U : L^2 / viscosity(pb)
end

function check_steppable(d, pb, who)
    d isa OnDevice && throw(ArgumentError("$who runs on the CPU only: give it the discretization itself, not OnDevice, " *
                                          "and a state from a device through on_host"))
    refuse(what) = throw(ArgumentError("$who takes a fluid of constant viscosity and density only, and $(nameof(typeof(pb))) has $what"))
    has_turbulence(pb) && refuse("a turbulence model")
    has_variable_viscosity(pb) && refuse("a variable viscosity")
    has_variable_density(pb) && refuse("a variable density")
    has_phase_field(pb) && refuse("a phase field")
    has_volume_of_fluid(pb) && refuse("a volume fraction")
    return nothing
end

"""
    steady_state(pb, d; from = nothing, tol = 1e-9, maxit = 100, krylov = 500, verbose = false)

The steady state of the problem `pb` on the discretization `d`, by a Newton–Krylov method instead of
steps in time: the state that `simulate` would settle into, found with far fewer solves, and also
where the flow is unstable and `simulate` would never settle. The boundary data and the forcing are
those at the end of the problem's `ramp_time`.

- `from`: a state to start from, on the same grid, such as the steady state at a nearby Reynolds
  number; by default the problem's initial state;
- `tol`: the residual to reach, max|Δu|/dt and the same for every scalar over one step of `RK3CN`'s
  default length, as `simulate` measures it;
- `maxit`: the most Newton iterations;
- `krylov`: the most vectors each iteration's linear solver (GMRES) keeps, each as large as the state.
  It takes more of them the higher the Reynolds number and the finer the grid, and where it runs out
  Newton's method converges slowly or not at all, of which a warning tells;
- `verbose`: print the residual at every iteration.

Takes a fluid of constant viscosity and density, with any scalars that are not phase fields or volume
fractions, and no solid blocks. It runs on the CPU, not on a GPU ([`OnDevice`](@ref)). Where a problem
has several steady states, the one it finds depends on `from`.

Returns a `NamedTuple` as `simulate` does: the centreline profiles (`yu`, `u_cl`, `xv`, `v_cl`), the
number of iterations `iters`, the `steps` they took (each one convection term, viscous solve and
projection, a third of one of `RK3CN`'s), the last `residual`, which is above `tol` if it did not
converge, `divmax`, the `discretization` and the `state`.

# Examples

```julia
d = MAC2(128)
a = steady_state(LidDrivenCavity(Re = 1000.0), d)
b = steady_state(LidDrivenCavity(Re = 2000.0), d; from = a.state)
```
"""
function steady_state(pb::Problem, d::Discretization; from = nothing, tol = 1e-9, maxit = 100, krylov = 500, verbose = false)
    check_problem(d, pb)
    check_steppable(d, pb, "steady_state")
    has_solids(pb) && throw(ArgumentError("steady_state does not take solid blocks: it solves for the viscous term, " *
                                          "which their sides would change"))
    m = StepMap(pb, d, RK3CN(), float(ramp_time(pb)))
    from === nothing || continue_from!(m, from)
    x = gather!(zeros(sum(length, m.arrays)), m)
    it, res = newton!(x, m, tol, maxit, krylov, time_step(d, pb, RK3CN(), nothing), verbose)
    st = scatter!(m, x)
    return (; centerlines(d, st)..., iters = it, steps = m.steps[], residual = res,
              divmax = max_divergence(d, m.ws, st), discretization = d, state = st)
end

# The map's state set to another run's, with this problem's boundary data.
function continue_from!(m::StepMap, from)
    A = unknowns(from)
    map(size, A) == map(size, m.arrays) ||
        throw(ArgumentError("`from` must be a state of the same discretization and scalars: its arrays have the sizes " *
                            "$(map(size, A)), and this problem's $(map(size, m.arrays))"))
    map(copyto!, m.arrays, A)
    impose!(m)
    return nothing
end

function newton!(x, m::StepMap, tol, maxit, krylov, dt0, verbose)
    n = length(x)
    F, Fp, xp, z = zeros(n), zeros(n), zeros(n), zeros(n)
    V = Matrix{Float64}(undef, n, min(krylov, n) + 1)       # its memory is taken up only as its columns fill
    k0 = moving(m)
    residual(y) = (imex_step!(Fp, m, y, dt0); maximum(abs, view(Fp, 1:k0)) / dt0)
    T = flow_time(m.pb)
    a0 = T / max(velocity_scale(m.pb), floatmin())           # makes the residual one in flow units
    res = residual(x)
    τ, it, short = T, 0, 0
    while res > tol && it < maxit && τ > 1e-6T
        it += 1
        dt = 1 / (1 / (STOKES_STEP * T) + 1 / τ)
        imex_step!(F, m, x, dt)
        nx = norm(x)
        A!(w, v) = begin                                     # (1 - G') v, by a difference of G
            ε = 1e-7 * (1 + nx) / norm(v)
            @. xp = x + ε * v
            imex_step!(Fp, m, xp, dt, τ, x)
            @. w = (F - Fp) / ε
        end
        gmres!(z, A!, F, V, clamp(res * a0, 1e-3, 0.05)) || (short += 1)
        @. xp = x + z
        new = residual(xp)
        verbose && println("it=$it  steps=$(m.steps[])  time step=$τ  residual=$new", new <= 2res ? "" : "  (taken back)")
        if new <= 2res                                       # false for a NaN too
            τ = min(1.5τ * clamp(res / new, 0.5, 10.0), 1e12 * T)
            copyto!(x, xp)
            res = new
        else
            τ /= 5
        end
    end
    res <= tol || @warn "steady_state: the residual is $res after $it iterations, above tol = $tol" *
                        (short > 0 ? "; in $short of them the linear solver ran out of its $krylov vectors: give it more (krylov)" : "")
    return it, res
end

# The flow over n steps of the time scheme ts from x, into y. The steps are counted from 2, as a run's
# first one would find its pressure anew (initial_pressure!), and here the pressure is the state's.
function flow_map!(y, m::StepMap, ts, x, dt, n)
    scatter!(m, x)
    t = m.t
    for k in 1:n
        t = advance!(m.st, m.tw, m.ws, m.d, m.pb, ts, k + 1, t, dt)
        impose!(m)
    end
    m.steps[] += n
    return gather!(y, m)
end

"""
    leading_modes(pb, d, state; nev = 2, ts = RK3CN(), dt = nothing, interval = nothing,
                  krylov = 150, tol = 1e-6, verbose = false)

The least stable modes of the flow linearized about the steady `state` of the problem `pb` on the
discretization `d`: small disturbances that grow or decay as e^{λt}, Re λ their growth rate and Im λ
their angular frequency. The flow is linearly stable if every Re λ is negative; where the largest
crosses zero with Im λ ≠ 0, a Hopf bifurcation sets off an oscillation.

- `state`: the steady state, from [`steady_state`](@ref);
- `nev`: how many modes, a complex pair counting as one and given by its λ with Im λ ≥ 0;
- `ts`: the time scheme, `RK3CN()` or `RK3()`, and `dt` its step, its default one if not given: the
  λ are those of the discrete flow, with the scheme's error in time;
- `interval`: the time over which the flow is followed for each vector of the Krylov space, by
  default half the domain's shortest side L over the velocity scale, or L²/(50ν) if that is shorter,
  so that no mode sought decays to rounding. A longer one takes fewer vectors and more steps;
- `krylov`: the most vectors, each as large as the state;
- `tol`: the largest residual of a λ, in its own units;
- `verbose`: print the eigenvalues as they converge.

Takes the problems that `steady_state` takes. A steady state that is not converged spoils the
result: solve for it to a `tol` well below the λ sought.

Returns a `NamedTuple` of the eigenvalues `values`, by decreasing growth rate, their `residuals`, the
`modes`, a `NamedTuple` each of the complex arrays `velocity`, `scalars` and `pressure` laid out as the
state's, and the time scheme's `steps`.

# Examples

```julia
pb, d = LidDrivenCavity(Re = 1000.0), MAC2(64)
s = steady_state(pb, d)
leading_modes(pb, d, s.state).values
```
"""
function leading_modes(pb::Problem, d::Discretization, state; nev = 2, ts::Union{RK3, RK3CN} = RK3CN(), dt = nothing,
                       interval = nothing, krylov = 150, tol = 1e-6, verbose = false)
    check_problem(d, pb)
    check_steppable(d, pb, "leading_modes")
    nev >= 1 || throw(ArgumentError("nev must be at least 1; got $nev"))
    interval === nothing || interval > 0 || throw(ArgumentError("interval must be positive; got $interval"))
    m = StepMap(pb, d, ts, float(ramp_time(pb)))
    continue_from!(m, state)
    x = gather!(zeros(sum(length, m.arrays)), m)
    dt_ = time_step(d, pb, ts, dt)
    T = interval === nothing ? min(flow_time(pb) / 2, minimum(domain(pb))^2 / (50 * viscosity(pb))) : interval
    n = max(1, round(Int, T / dt_))
    λs, rs, X = arnoldi(m, ts, x, dt_, n, nev, krylov, tol, verbose)
    any(>(tol), rs) && @warn "leading_modes: the residuals $(rs) are above tol = $tol after $krylov vectors; " *
                             "give it more, or a longer interval"
    return (; values = λs, residuals = rs, modes = [split_mode(m, X[:, j]) for j in axes(X, 2)], steps = m.steps[])
end

# A vector's parts, laid out as the state's arrays.
function split_mode(m::StepMap, v)
    o = Ref(0)
    parts = map(m.arrays) do A
        P = reshape(v[o[]+1:o[]+length(A)], size(A))
        o[] += length(A)
        P
    end
    k, cs = length(velocity(m.st)), scalar_fields(m.st)
    c = parts[k+1:k+length(cs)]
    return (; velocity = parts[1:k], scalars = cs isa NamedTuple ? NamedTuple{keys(cs)}(c) : c, pressure = parts[k+length(cs)+1])
end

# Arnoldi's method (Arnoldi 1951) on the flow over n steps, linearized about the steady state x by
# differences: its eigenvalues μ = e^{λ n dt} of largest modulus, which it finds first, are those of
# the least stable λ, so that no λ need be guessed (the time-stepper approach: Edwards et al.
# 1994). A pressure that is only defined up to a constant gives an eigenvalue 1 whose mode is the
# constant, without a velocity: it is left out. An angular frequency is only known from μ up to a
# multiple of 2π/(n dt), so one step more, whose own multiple is far larger, tells which it is.
function arnoldi(m::StepMap, ts, x, dt, n, nev, krylov, tol, verbose)
    N, k0, T = length(x), moving(m), n * dt
    kmax = min(krylov, N)
    V, H, h = Matrix{Float64}(undef, N, kmax + 1), zeros(kmax + 1, kmax), zeros(kmax)
    y0, xp, w = zeros(N), zeros(N), zeros(N)
    linear!(w, v, y0, steps, ε) = begin
        @. xp = x + ε * v
        flow_map!(w, m, ts, xp, dt, steps)
        @. w = (w - y0) / ε
    end
    flow_map!(y0, m, ts, x, dt, n)
    ε = 1e-6 * (1 + norm(x))
    # A start without symmetry, the same in every run, made by the flow itself of a rough disturbance,
    # so that it is divergence-free and has the boundary conditions' ghosts. The entries that the flow
    # leaves alone, ghosts in corners that no operator reads, would each be a mode with λ = 0: they
    # start, and so stay, zero.
    start = [k <= k0 ? sin(1.7k + 0.3k^2 % 6.1) : 0.0 for k in 1:N]
    start ./= norm(start)
    linear!(w, start, y0, n, ε)
    @. w = ifelse(abs(w - start) <= 1e-4 * abs(start), 0.0, w)
    view(V, :, 1) .= w ./ norm(w)
    k = 0
    while true
        k += 1
        linear!(w, view(V, :, k), y0, n, ε)
        η = orthogonalize!(w, V, h, k, 2)
        view(H, 1:k, k) .= view(h, 1:k)
        H[k+1, k] = η
        view(V, :, k + 1) .= w ./ η
        k % 10 == 0 || k == kmax || continue
        E = eigen(H[1:k, 1:k])
        found, r = Int[], Float64[]
        for j in sortperm(abs.(E.values); rev = true)
            length(found) == nev && break
            imag(E.values[j]) >= 0 || continue
            sum(abs2, view(V, 1:k0, 1:k) * E.vectors[:, j]) > 1e-8 || continue        # the constant pressure's
            push!(found, j)
            push!(r, η * abs(E.vectors[k, j]) / (abs(E.values[j]) * T))
        end
        verbose && println("vectors=$k  steps=$(m.steps[])  λ=$(log.(complex.(E.values[found])) ./ T)  residuals=$r")
        (length(found) == nev && maximum(r) <= tol) || k == kmax || continue
        X = view(V, :, 1:k) * complex(E.vectors[:, found])
        λs = log.(complex.(E.values[found])) ./ T
        flow_map!(y0, m, ts, x, dt, 1)
        for (j, λ) in enumerate(λs)
            v = view(X, :, j)
            re, im = similar(x), similar(x)
            linear!(re, real.(v), y0, 1, ε)
            linear!(im, imag.(v), y0, 1, ε)
            ω = angle(dot(v, complex.(re, im))) / dt
            λs[j] = complex(real(λ), imag(λ) + 2π / T * round((ω - imag(λ)) * T / 2π))
            imag(λs[j]) < 0 && (λs[j] = conj(λs[j]); v .= conj.(v))
        end
        return λs, r, X
    end
end
