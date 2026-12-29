# Verification against the manufactured solution (problems.jl), or any problem with an exact
# solution, for any discretization: the helpers build discretizations with `make(n)` (n = cells per
# side, or elements per side for a DGSEM) and use only the interface, so the same calls check every
# discretization (see docs/pages/adding_a_discretization.md).

order_of(e, ns) = [log(e[k-1] / e[k]) / log(ns[k] / ns[k-1]) for k in 2:length(ns)]

# A NamedTuple named like scalars(pb), holding f(name) for each scalar (empty without scalars).
per_scalar(f, pb) = (names = keys(scalars(pb)); NamedTuple{names}(map(f, names)))

"""
    mms_convergence(make, ns; pb = ManufacturedSolution(), ts = RK3CN(), tol = 1e-10,
                    maxit = 400_000, tend = nothing, dt = nothing)

The largest errors of the velocity and the pressure against the exact solution of `pb` on the
discretizations `make(n)`, for each `n` in `ns`, and the observed orders between them, at the steady
state or, with `tend`, at that time.

Returns a `NamedTuple` of the errors `eu` and `ep` with their orders `order_u` and `order_p`, and by
name those of each scalar, `ec` and `order_c`, and of a turbulence model's fields, `et` and
`order_t`.

# Examples

```julia
mms_convergence(n -> MAC2(n), (16, 32, 64)).order_u        # about 2
mms_convergence(K -> DGSEM(K, 3), (4, 8, 16)).order_u      # about 4
```
"""
function mms_convergence(make, ns; pb = ManufacturedSolution(), ts = RK3CN(), tol = 1e-10, maxit = 400_000,
                         tend = nothing, dt = nothing)
    errs = map(ns) do n
        d = make(n)
        s = simulate(pb, d, ts; tol, maxit, tend, dt)
        tend === nothing && s.residual > tol &&
            @warn "n = $n stopped at residual $(s.residual) > tol = $tol; its errors include iteration error"
        (velocity_error(d, s.state, pb, s.t), pressure_error(d, s.state, pb, s.t),
         has_scalars(pb) ? scalar_error(d, s.state, pb, s.t) : (;),
         has_turbulence(pb) ? turbulence_error(d, s.state, pb, s.t) : (;))
    end
    eu, ep = getindex.(errs, 1), getindex.(errs, 2)
    ec = per_scalar(name -> map(e -> e[3][name], errs), pb)
    names = keys(first(errs)[4])
    et = NamedTuple{names}(map(name -> map(e -> e[4][name], errs), names))
    return (; ns, eu, ep, order_u = order_of(eu, ns), order_p = order_of(ep, ns),
              ec, order_c = map(e -> order_of(e, ns), ec), et, order_t = map(e -> order_of(e, ns), et))
end

"""
    mms_temporal_order(d, ts; pb = ManufacturedSolution(transient = true), T = 0.5, ns = nothing,
                       nref = nothing)

The order in time of the scheme `ts` on the discretization `d`: the solutions at `T` in n steps, for
each n in `ns`, against a reference in `nref` steps on the same discretization, so that the error in
space cancels. By default the largest step is the scheme's own default one.

Returns the errors `e` of the first velocity component and `ep` of the pressure with their orders
`order` and `order_p`, and by name those of each scalar, `ec` and `order_c`.
"""
function mms_temporal_order(d::Discretization, ts::TimeScheme; pb = ManufacturedSolution(transient = true),
                            T = 0.5, ns = nothing, nref = nothing)
    if ns === nothing
        n0 = ceil(Int, T / stable_dt(d, pb, ts))
        ns = (n0, 2n0, 4n0)
    end
    nref = something(nref, 16 * last(ns))
    function run(n)
        st = simulate(pb, d, ts; dt = T / n, tend = T).state
        return first(velocity(st)), pressure(st), scalar_fields(st)
    end
    uref, pref, cref = run(nref)
    sols = map(run, ns)
    e = [maximum(abs, u .- uref) for (u, _, _) in sols]
    ep = [maximum(abs, p .- pref) for (_, p, _) in sols]
    ec = per_scalar(name -> [maximum(abs, c[name] .- cref[name]) for (_, _, c) in sols], pb)
    return (; ns, e, order = order_of(e, ns), ep, order_p = order_of(ep, ns), ec, order_c = map(x -> order_of(x, ns), ec))
end
