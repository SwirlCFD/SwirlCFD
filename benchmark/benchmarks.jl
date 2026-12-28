# The benchmark suite, BenchmarkTools' SUITE: MAC2's and MAC4's kernels on the lid-driven cavity's
# developed flow at Re = 1000, the DGSEM's on long lines of elements (dgsem/long_lines.jl), and one step of
# each kind of run (the time schemes, a scalar with buoyancy, a turbulence model, a volume of fluid,
# an immersed body, MAC2 in 3D alone and with the dynamic model of large eddies, MAC4 and the
# DGSEM), each from a state a few steps into its run. A step changes the state it times, as a run
# does. run.jl runs the suite and compares it with an earlier run.
using BenchmarkTools, IncompressibleCFD
const ICFD = IncompressibleCFD

const SUITE = BenchmarkGroup()

# The benchmarks to run, those whose name (group / benchmark) holds this text (run.jl's --only):
# the runs of the others are not set up.
const ONLY = @isdefined(only_benchmarks) ? only_benchmarks : ""

# A run's state after `steps` steps, with the workspaces a step needs.
function developed(pb, d, ts; steps = 10)
    dt = ICFD.stable_dt(d, pb, ts)
    st = simulate(pb, d, ts; tend = steps * dt).state
    ws = ICFD.workspace(d, pb, ts)
    tw = ICFD.TimeWorkspace(ICFD.velocity(st), ICFD.scalar_fields(st),
                            ICFD.has_variable_density(pb) ? ICFD.pressure(st) : nothing)
    ICFD.advance!(st, tw, ws, d, pb, ts, 1, 0.0, dt)           # the first step, which some schemes start apart
    return (; pb, d, ts, st, ws, tw, dt)
end

# MAC2's kernels, each alone.
for N in (128, 512)
    occursin(ONLY, "MAC2 kernels, $(N)²") || continue
    r = developed(LidDrivenCavity(Re = 1000.0), MAC2(N), RK3CN())
    (; pb, d, st, ws, tw) = r
    g = SUITE["MAC2 kernels, $(N)²"] = BenchmarkGroup()
    g["convection, central"] = @benchmarkable ICFD.convection!($(tw.C), $d, $ws, $st, $pb, 0.0)
    g["convection, van Leer"] = @benchmarkable ICFD.convection!($(tw.C[1]), $(tw.C[2]), $(st.U), $(st.V), $(st.grid), VanLeer())
    g["Laplacian"] = @benchmarkable ICFD.laplacian!($(tw.L), $d, $ws, $st, $pb, 0.0)
    g["divergence"] = @benchmarkable ICFD.divergence!($(ws.solver.D), $(st.U), $(st.V), $(st.grid))
    g["pressure solve"] = @benchmarkable ICFD.solve_pressure!($(ws.Φ), $(ws.solver.b), $(ws.solver.fd), $(ws.solver.cap))
    g["implicit viscous solve"] = @benchmarkable ICFD.implicit_viscous!($d, $ws, $st, 1e-4, $pb, 0.0)
    g["projection"] = @benchmarkable ICFD.project!($d, $ws, $st, $(r.dt), $pb, 0.0)
end

# MAC4's, whose operators are those of its interface (mac/mac4.jl).
for N in (64, 128, 256)
    occursin(ONLY, "MAC4 kernels, $(N)²") || continue
    r = developed(LidDrivenCavity(Re = 1000.0), MAC4(N), RK3CN())
    (; pb, d, st, ws, tw) = r
    g = SUITE["MAC4 kernels, $(N)²"] = BenchmarkGroup()
    g["convection"] = @benchmarkable ICFD.convection!($(tw.C), $d, $ws, $st, $pb, 0.0)
    g["Laplacian"] = @benchmarkable ICFD.laplacian!($(tw.L), $d, $ws, $st, $pb, 0.0)
    g["divergence"] = @benchmarkable ICFD.divergence4!($(ws.div), $(st.U), $(st.V), $d)
    g["implicit viscous solve"] = @benchmarkable ICFD.implicit_viscous!($d, $ws, $st, 1e-4, $pb, 0.0)
    g["projection"] = @benchmarkable ICFD.project!($d, $ws, $st, $(r.dt), $pb, 0.0)
end

# The DGSEM's kernels on K elements by 4 along the backward-facing step's channel, and on a tall
# cavity's 4 by 32. Convection works element by element, whatever the lines' length.
for (pb, Kx, Ky, p) in ((BackwardFacingStep(), 20, 4, 4), (BackwardFacingStep(), 30, 4, 4), (BackwardFacingStep(), 60, 4, 8),
                        (LidDrivenCavity(Re = 1000.0), 4, 32, 8))
    occursin(ONLY, "DGSEM kernels, $(Kx) × $(Ky) × p$(p)") || continue
    r = developed(pb, DGSEM(Kx, Ky, p), RK3CN(); steps = 3)
    (; d, st, ws, tw) = r
    g = SUITE["DGSEM kernels, $(Kx) × $(Ky) × p$(p)"] = BenchmarkGroup()
    g["convection"] = @benchmarkable ICFD.convection!($(tw.C), $d, $ws, $st, $pb, 0.0)
    g["Laplacian"] = @benchmarkable ICFD.laplacian!($(tw.L), $d, $ws, $st, $pb, 0.0)
    g["implicit viscous solve"] = @benchmarkable ICFD.implicit_viscous!($d, $ws, $st, 1e-4, $pb, 0.0)
    g["projection"] = @benchmarkable ICFD.project!($d, $ws, $st, $(r.dt), $pb, 0.0)
end

# A step as simulate's time loop takes it (driver.jl): the flow's, then a turbulence model's.
function step!(r)
    (; st, tw, ws, d, pb, ts, dt) = r
    t = ICFD.advance!(st, tw, ws, d, pb, ts, 2, 0.0, dt)
    ICFD.has_turbulence(pb) && ICFD.advance_turbulence!(d, ws, st, pb, t, dt)
    return nothing
end

# One step of each kind of run.
const STEPS = [
    "cavity, MAC2 128², RK3CN" => () -> developed(LidDrivenCavity(Re = 1000.0), MAC2(128), RK3CN()),
    "cavity, MAC2 256², RK3CN" => () -> developed(LidDrivenCavity(Re = 1000.0), MAC2(256), RK3CN()),
    "cavity, MAC2 512², RK3CN" => () -> developed(LidDrivenCavity(Re = 1000.0), MAC2(512), RK3CN()),
    "cavity, MAC2 1024², RK3CN" => () -> developed(LidDrivenCavity(Re = 1000.0), MAC2(1024), RK3CN(); steps = 3),
    "cavity, MAC2 512², RK3" => () -> developed(LidDrivenCavity(Re = 1000.0), MAC2(512), RK3()),
    "cavity, MAC2 512², AB2, van Leer" => () -> developed(LidDrivenCavity(Re = 1000.0), MAC2(512; scheme = VanLeer()), AB2()),
    "cavity, MAC2 256², stretched, RK3CN" =>
        () -> developed(LidDrivenCavity(Re = 1000.0), MAC2(256; x = ClusteredSpacing(1.5), y = ClusteredSpacing(1.5)), RK3CN()),
    "heated cavity, MAC2 256², RK3CN" => () -> developed(DifferentiallyHeatedCavity(Ra = 1e6, Pr = 0.71), MAC2(256), RK3CN()),
    "turbulent channel, k-ε, MAC2 64 × 256, RK3CN" =>
        () -> developed(TurbulentChannel(Re_τ = 395, L = 4, model = ChienKEpsilon()), MAC2(64, 256), RK3CN()),
    "dam break, volume of fluid, MAC2 320 × 160, RK3CN" =>
        () -> developed(DamBreak(), MAC2(320, 160; scheme = VanLeer()), RK3CN()),
    "cylinder in a channel, MAC2 880 × 164, RK3CN" => () -> developed(CylinderInChannel(case = 2), MAC2(880, 164), RK3CN()),
    "cubic cavity, MAC2 48³, RK3CN" => () -> developed(LidDrivenCavity3D(Re = 1000.0), MAC2(48), RK3CN()),
    "channel, dynamic model, MAC2 32 × 48 × 32, RK3CN" =>
        () -> developed(WithViscosity(TurbulentChannel3D(), DynamicSmagorinsky(average = (:x, :z))),
                        MAC2(32, 48, 32; y = ClusteredSpacing(2.0)), RK3CN()),
    "cavity, MAC4 128², RK3CN" => () -> developed(LidDrivenCavity(Re = 1000.0), MAC4(128), RK3CN()),
    "cavity, MAC4 256², RK3CN" => () -> developed(LidDrivenCavity(Re = 1000.0), MAC4(256), RK3CN()),
    "cavity, MAC4 256², RK3" => () -> developed(LidDrivenCavity(Re = 1000.0), MAC4(256), RK3()),
    "cavity, DGSEM 16² × p4, RK3CN" => () -> developed(LidDrivenCavity(Re = 1000.0), DGSEM(16, 4), RK3CN()),
    "backward-facing step, DGSEM 30 × 4 × p4, RK3CN" => () -> developed(BackwardFacingStep(), DGSEM(30, 4, 4), RK3CN()),
    "backward-facing step, DGSEM 60 × 4 × p8, RK3CN" => () -> developed(BackwardFacingStep(), DGSEM(60, 4, 8), RK3CN(); steps = 3),
]
let g = SUITE["steps"] = BenchmarkGroup()
    for (name, setup) in STEPS
        occursin(ONLY, "steps / " * name) || continue
        r = setup()
        g[name] = @benchmarkable step!($r)
    end
end
