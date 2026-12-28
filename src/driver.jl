"""
    simulate(pb, d, ts = AB2(); tol = 1e-7, maxit = 400_000, dt = nothing, tend = nothing,
             verbose = false, callback = nothing)

Run the problem `pb` with the discretization `d` and the time scheme `ts`, to a steady state or,
with `tend`, as a transient that ends exactly at that time.

- `tol`: a steady run stops when max|Δu|/dt, and the same for every scalar, is at most `tol`,
  though not before the problem's `ramp_time`;
- `maxit`: the most steps a steady run takes;
- `dt`: the time step, by default the time scheme's own for this problem and discretization. With
  `tend` it is reduced, if need be, to a whole number of steps;
- `verbose`: print the residual every 1000 steps;
- `callback`: called as `callback(state, t, it)` after every step, to record what the flow does on
  the way. It must leave the state as it is.

Returns a `NamedTuple` of the centreline profiles (`yu`, `u_cl`, `xv`, `v_cl`), the number of steps
`iters`, the last `residual`, `dt`, the final time `t`, the largest divergence `divmax`, the
`discretization` and the `state`.

# Examples

```julia
s = simulate(LidDrivenCavity(Re = 1000.0), MAC2(128; scheme = VanLeer()), RK3CN(); tol = 1e-5)
s.u_cl                # u along the vertical centreline, at the heights s.yu
```
"""
function simulate(pb::Problem, d::Discretization, ts::TimeScheme = AB2();
                  tol = 1e-7, maxit = 400_000, dt = nothing, tend = nothing, verbose = false, callback = nothing)
    check_problem(d, pb)
    st = initial_state(d, pb)
    all(map(===, velocity(st), velocity(st))) ||
        error("velocity(state) must return the state's own arrays (or views of them), not copies: ",
              "the time schemes update them in place")
    ws = workspace(d, pb, ts)
    tw = TimeWorkspace(velocity(st), scalar_fields(st), has_variable_density(pb) ? pressure(st) : nothing)
    dt_ = time_step(d, pb, ts, dt)
    if tend !== nothing                  # end exactly at tend: shrink dt to a whole number of steps
        isfinite(tend) && tend > 0 || throw(ArgumentError("tend must be positive and finite; got $tend"))
        n = tend / dt_
        if n < 0.5 || abs(n - round(n)) > 1e-9 * n
            dt_ = tend / ceil(Int, n)
        end
    end
    it, t, res = run!(st, tw, ws, d, pb, ts, dt_, tol, maxit, tend, verbose, callback)
    return (; centerlines(d, st)..., iters = it, residual = res, dt = dt_, t = t,
              divmax = max_divergence(d, ws, st), discretization = d, state = st)
end

# Whether the discretization solves the problem: an error says what it does not take.
function check_problem(d, pb)
    check_domain(d, pb)
    check_boundary_conditions(d, pb)
    check_scalars(d, pb)
    check_turbulence(d, pb)                         # before the viscosity's: a turbulence model is one
    check_viscosity(d, pb)
    check_density(d, pb)
    check_solids(d, pb)
    check_bodies(d, pb)
    return nothing
end

# dt if given, else the time scheme's default on this discretization; either must be positive and
# finite. A zero velocity scale makes some defaults Inf, and NaN when the viscosity is zero too (a
# cavity whose lid is at rest has ν = |ulid| / Re = 0).
function time_step(d, pb, ts, dt)
    if dt !== nothing
        dt_ = float(dt)
        isfinite(dt_) && dt_ > 0 || throw(ArgumentError("dt must be positive and finite; got $dt"))
        return dt_
    end
    dt_ = stable_dt(d, pb, ts)
    isfinite(dt_) && dt_ > 0 ||
        error("the default time step of $(nameof(typeof(ts))) on $(nameof(typeof(d))) is $dt_ for this problem ",
              "(velocity scale $(velocity_scale(pb)), ",
              has_variable_viscosity(pb) ? "viscosity between $(join(viscosity_bounds(pb), " and "))" : "viscosity $(viscosity(pb))",
              has_variable_density(pb) ? ", density between $(join(density_bounds(pb), " and "))" : "",
              has_scalars(pb) ? ", scalar diffusivities $(diffusivities(pb))" : "", "); pass dt explicitly",
              ts isa Union{Euler, AB2} &&
                  any(s -> iszero(s.diffusivity) && s.cahn_hilliard === nothing && s.volume_tracking === nothing, scalars(pb)) ?
                  ". Euler and AB2 have a default step for a scalar without diffusion only if a TVD limiter " *
                  "convects it (MAC2(n; scalar_scheme = VanLeer())); RK3 and RK3CN have one with any scheme" : "")
    return dt_
end

# The time loop, behind a function barrier so it compiles for the concrete workspace type.
#
# The pressure a step leaves is its mean over the step's last (sub)step, centred pressure_lag(ts, it)
# of a step before the step's end (timestepping.jl), so at the step's end it is only first-order
# accurate. After each step the loop leaves in the state the pressure extrapolated linearly to the
# step's end from the last two steps' (after the first step, the step's own), second order in time,
# and so for every multiplier of the state (multipliers, interface.jl: MAC2's bodies' forces too);
# the callback and the result see those. Each step starts from the scheme's own multipliers,
# kept apart, so the velocity and the scalars are the time scheme's, bit for bit.
function run!(st, tw, ws, d, pb, ts, dt, tol, maxit, tend, verbose, callback)
    transient = tend !== nothing
    nsteps = transient ? round(Int, tend / dt) : maxit
    u1, cs = first(velocity(st)), scalar_fields(st)
    t = 0.0
    apply_bc!(d, ws, st, pb, t)
    isempty(cs) || apply_scalar_bc!(d, ws, st, pb, t)
    # A prescribed initial velocity is not discretely divergence-free; projecting it once keeps the
    # first pressure increment from absorbing div(u0)/dt.
    has_initial_velocity(pb) && project!(d, ws, st, dt, pb, t)
    ms = multipliers(st)
    own, prev = map(copy, ms), map(copy, ms)        # the scheme's after the last step and the one before
    c_prev = 0.0                                    # the time the one before is centred at
    res = Inf
    it = 0
    while it < nsteps && (transient || res > tol || t < ramp_time(pb))
        it += 1
        it > 1 && map(copyto!, ms, own)
        tw.old .= u1
        isempty(cs) || each_scalar((O, C) -> (O .= C; nothing), tw.olds, cs)
        t = advance!(st, tw, ws, d, pb, ts, it, t, dt)
        res = maxabsdiff(u1, tw.old) / dt
        isempty(cs) || (res = max(res, scalar_residual(cs, tw.olds, dt)))
        has_turbulence(pb) && (res = max(res, advance_turbulence!(d, ws, st, pb, t, dt)))
        isfinite(res) || error("simulation diverged at step $it (t = $t, dt = $dt); use a smaller dt")
        own, prev = prev, own
        map(copyto!, own, ms)
        c = t - pressure_lag(ts, it) * dt
        it > 1 && extrapolate!(ms, own, prev, (t - c) / (c - c_prev))
        c_prev = c
        verbose && it % 1000 == 0 && println("it=$it  t=$t  residual=$res")
        callback === nothing || callback(st, t, it)
    end
    return it, t, res
end

# M = A + w (A - B) entry by entry, on the threads in use, for each M of ms and the A and B with it.
extrapolate!(ms::Tuple, as::Tuple, bs::Tuple, w) = (map((M, A, B) -> extrapolate!(M, A, B, w), ms, as, bs); nothing)
function extrapolate!(M::AbstractArray, A::AbstractArray, B::AbstractArray, w)
    w = convert(eltype(M), w)
    each_entry(M) do e
        @inbounds M[e] = A[e] + w * (A[e] - B[e])
    end
    return nothing
end

# The largest |a - b|, without a temporary array. On a device (any array but an Array) a NaN counts as
# Inf, since the device's max may lose it.
maxabsdiff(a::Array, b::Array) = maximum(abs(x - y) for (x, y) in zip(a, b))
maxabsdiff(a, b) = mapreduce((x, y) -> finite_or_inf(abs(x - y)), max, a, b)
finite_or_inf(x) = isfinite(x) ? x : oftype(x, Inf)
# The largest max|Δc| / dt over the scalars, NaN if any is NaN.
scalar_residual(cs, olds, dt) = foldl(max, map((C, O) -> maxabsdiff(C, O) / dt, values(cs), values(olds)); init = 0.0)

"""
    solve_cavity(; N = 64, Nx = N, Ny = N, Lx = 1.0, Ly = 1.0, Re = 100.0, ulid = 1.0, tol = 1e-7,
                 maxit = 400_000, scheme = Central(), tscheme = AB2(), dt = nothing, tend = nothing,
                 tramp = 0.0, psolver = :fft, verbose = false)

The lid-driven cavity on `MAC2`, a shorthand for
`simulate(LidDrivenCavity(...), MAC2(...), tscheme)`. Returns what `simulate` does, with the state's
`grid` and the `fields` besides.
"""
function solve_cavity(; N = 64, Nx = N, Ny = N, Lx = 1.0, Ly = 1.0, Re = 100.0, ulid = 1.0, tol = 1e-7, maxit = 400_000, scheme::ConvectionScheme = Central(), tscheme::TimeScheme = AB2(), dt = nothing, tend = nothing, tramp = 0.0, psolver::Symbol = :fft, verbose = false)
    d = MAC2(Nx, Ny; scheme = scheme, psolver = psolver)
    s = simulate(LidDrivenCavity(Re, ulid, tramp, Lx, Ly), d, tscheme; tol, maxit, dt, tend, verbose)
    return (; s..., grid = s.state.grid, fields = s.state)
end
