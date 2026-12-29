# Performance

The pressure solve is a direct cosine transform, so the cost of a run is set by how many steps
it takes. Each scheme has a default step (`stable_dt`); where it is not positive and finite, as
for RK3-CN when the velocity scale is zero, `simulate` asks for `dt`. RK3-CN takes the viscous
terms implicitly and its step is limited by the CFL condition alone, with safety factors measured
on the cavity; one of its steps costs five (van Leer) to seven (central) AB2 steps. AB2's step is
0.7 times the exact limit of the linear problem at |u| = |v| = U, or a bound just below it: with a
limiter, dt (4U/h + 8ν/h²) ≤ 1, convection and viscosity together; with central convection
dt ≤ h²/8ν and dt³ ≤ νh²/(2U⁴), since AB2's growth on the imaginary axis is of fourth order in the
frequency. On the cavity (N = 32 to 128, Re = 30 to 10⁴) it keeps a margin of at least 1.4. Steps
to a steady state at the default steps (residual 1e-6 at Re = 100, 1e-5 at Re = 1000):

| Case | AB2: dt | steps | RK3-CN: dt | steps |
|---|---|---|---|---|
| Re = 100, central, N = 64 | 2.14e-3 | 10,306 | 2.03e-2 | 1,086 |
| Re = 100, central, N = 128 | 5.34e-4 | 41,208 | 1.01e-2 | 2,169 |
| Re = 1000, van Leer, N = 64 | 2.42e-3 | 30,460 | 1.08e-2 | 6,822 |
| Re = 1000, van Leer, N = 128 | 1.09e-3 | 69,416 | 5.41e-3 | 13,961 |

Both schemes reach the same steady solution (to 1.2e-7 on the centreline). At Re = 100 viscosity
limits AB2, whose step scales with h², so RK3-CN's advantage grows with N: counting its steps' higher
cost, its run costs about 1.4 times less on 64 × 64 cells and 2.7 times less on 128 × 128. At
Re = 1000 AB2 takes about five steps to RK3-CN's one, so the two cost about the same.

MAC4's pressure and viscous solves are direct too: fast diagonalization takes four N × N matrix
products, which on four BLAS threads cost 1.1–1.2 times MAC2's cosine-transform solve at
N = 128–256 (about four times on one thread). A MAC4 step with RK3-CN costs 1.2 MAC2 steps at
N = 128 and 1.3 at N = 256 on four BLAS threads (1.3 and 2.1 on one; medians on GitHub's Linux
runners), and its default step is 0.6 times MAC2's, so a unit of simulated time costs 2.0 to 2.2
times as much on the same grid. The accuracy more than pays for it: on the cavity at Re = 1000,
MAC4 at N = 128 reached the steady state in 70 s, against 371 s for MAC2 with van Leer at N = 256,
with a centreline error 7.5 times smaller, before its loops ran on vector instructions, which about
halved the time of its step.

The timings and stability margins come from the studies in SwirlCFD-Verification's
[convergence/](https://github.com/SwirlCFD/SwirlCFD-Verification/tree/main/convergence).

## Multithreading

With several threads, `julia -t 4` or `JULIA_NUM_THREADS=4`, MAC2 spreads the loops of its kernels
over them, a block of columns, of planes in 3D or of entries to each thread, and so do the fast
transforms of its pressure and viscous solves, a block of lines to each
([src/threads.jl](../../src/threads.jl)). Each entry is computed as on one thread, and the sums and
largest values are taken on one, so a run gives the same bits on any number of threads. Loops over
fewer than 131 072 entries (362² cells) stay on one thread, where the threads would cost more than
they save (on an Apple M3 a lower threshold made steps on 128² to 256² cells slower on several
threads than on one), and `SwirlCFD.threading(false)` keeps every loop on one thread
(`threading(true)` brings the threads back). On one thread a step of MAC2 allocates nothing; on
several, each loop that spreads allocates its tasks, a few hundred bytes. Threads pay only while
they have cores to themselves: when other programs keep the cores busy, each loop waits for its
threads, and a run can take longer than on one thread.

The rest still runs on one thread: the scalars' transport, the turbulence models and a variable
viscosity in 2D, the volume fraction's and the level set's advection, the bodies' and the solid
blocks' corrections, in 3D the fast transforms and a Smagorinsky model's damping by a function, MAC4
(whose matrix products use BLAS's own threads) and the DGSEM.

On long channels the DGSEM's linear operators and direct solves cost O(N) for each line of N nodes
along the channel, not O(N²): on lines of more than 16 elements the operators are applied by their
bands, since elements couple only to their neighbours, and the solves eliminate along the line, each
eigenvector across it a banded symmetric system, where the shorter lines take matrix products and
fast diagonalization. The two agree to rounding. A periodic line's operators are applied by their
bands too, but its solves stay dense. On the backward-facing step, one RK3-CN step took, before and
after (medians on GitHub's Linux runners, each pair on the same machine):

| Elements | BLAS threads | matrix products | bands | ratio |
|---|---|---|---|---|
| 30 × 4, p = 4 | 1 | 1.80 ms | 1.10 ms | 1.6 |
| 30 × 4, p = 4 | 4 | 0.97 ms | 0.77 ms | 1.3 |
| 60 × 4, p = 8 | 1 | 32.8 ms | 8.4 ms | 3.9 |
| 60 × 4, p = 8 | 4 | 16.9 ms | 7.2 ms | 2.4 |

A BenchmarkTools suite in [benchmark/](../../benchmark/) times MAC2's kernels on the cavity's flow at
Re = 1000 on 128² and 512² cells, MAC4's on 64² to 256², the DGSEM's on long lines of elements, and
one step of each kind of run: the time schemes, stretched cells, a scalar with buoyancy, a
turbulence model, a volume of fluid, an immersed body, MAC2 in 3D alone and with the dynamic model,
MAC4 and the DGSEM.
[benchmark/run.jl](../../benchmark/run.jl) runs it, saves the medians and compares them with an earlier
run's; CI runs each benchmark once, so that the suite keeps working:

```bash
julia --project=benchmark -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=benchmark benchmark/run.jl          # the medians in benchmark/results.json
julia --project=benchmark benchmark/run.jl new.json benchmark/results.json   # and their ratios to an earlier run's
julia -t 4 --project=benchmark benchmark/run.jl     # on four threads
julia --project=benchmark benchmark/run.jl --only=DGSEM   # those whose group or step names the DGSEM
gh workflow run Timings.yml --ref <branch> -f benchmarks=DGSEM   # them on a GitHub runner, <branch> against master
```

## On a GPU

`OnDevice(MAC2(...), backend)` runs MAC2 on a GPU, in 2D and in 3D, through
[KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl): load the GPU's own package
and give its backend, `CUDABackend()` for CUDA.jl, `MetalBackend()` for Metal.jl:

```julia
using SwirlCFD, Metal                              # or CUDA
s = simulate(LidDrivenCavity(Re = 1000.0), OnDevice(MAC2(512), MetalBackend()), RK3CN(); tol = 1e-3)
on_host(s.state).U                                 # the state's arrays live on the GPU; this copies them back
```

It runs the CPU's own loops, launched as kernels, and takes every boundary condition, convection
scheme, spacing and time scheme, for a fluid of constant density, in 2D also of constant viscosity,
with scalars and their buoyancy, but without solid blocks or immersed bodies, and in 3D with every
model of large-eddy simulation. The sides' data, functions of the problem's, still run on the CPU,
and their values are copied when they change. A forcing or a
scalar's source runs on the GPU if the problem is a plain value (`isbits(pb)`) and the function does
not allocate; if not, it runs on the CPU and its values are copied over the whole grid at every
substep, which slows the run down. A GPU without Float64, such as Apple's, runs it only if it
computes in the type of `x`, `y` and `t`, which are Float32 there: a literal `0.5` or a Float64
field of the problem is enough to send it to the CPU. The numbers are Float64 where the GPU has it
and Float32 otherwise, as on Apple's, or as `precision` says. In Float32 a steady run's residual
stops falling near 10⁻⁷ U/Δt, so give it a `tol` above that, or a `tend`. KernelAbstractions.jl is
an optional dependency: without it nothing of this loads
([src/mac/device.jl](../../src/mac/device.jl), [src/mac/device3.jl](../../src/mac/device3.jl),
[ext/](../../ext/)).
