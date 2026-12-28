# Running a simulation

`simulate` runs a [problem](problems.md) with a [discretization](discretizations.md) and a time scheme.

```@docs
simulate
solve_cavity
```

## Steady states and their stability

`steady_state` finds a steady flow without following it in time, and `leading_modes` the small
disturbances that grow the fastest, or decay the slowest, about it.

```@docs
steady_state
leading_modes
```

## Time schemes

```@docs
TimeScheme
Euler
AB2
RK3
RK3CN
```
