# Default time steps on the MAC grid, from the cell size, the velocity scale U = |p.ulid| and ν = p.nu.

# On cells of Δx by Δy the limits below depend on two lengths, both equal to Δx on square cells:
# h_c for convection, |u|/Δx + |v|/Δy <= U(1/Δx + 1/Δy) = 2U/h_c, and h_ν for diffusion, the
# five-point Laplacian's spectral radius being 4(1/Δx² + 1/Δy²) = 8/h_ν². Square cells take the
# first branch, which repeats the square-grid arithmetic exactly (the general formula can differ
# from it in the last bit). On a stretched grid Δx and Δy are the narrowest cells' widths, which
# bound both, since a stretched Laplacian's rows have no larger weights than a uniform one's of
# those cells (Gershgorin).
function hconv(g::Grid)
    dx, dy = min_width(g.xaxis), min_width(g.yaxis)
    return dx == dy ? dx : 2 / (1 / dx + 1 / dy)
end
# A parallel flow (is_parallel, problems.jl), along x with v = 0, crosses no cells along y, however
# narrow, so its h_c is Δx: the step of square cells as wide, on which the safety factors below were
# measured. That is half of what |u|/Δx <= U alone would allow, since those factors count on the
# cavity's |u| + |v| staying well below 2U, while here |u| reaches U and more (the turbulent
# channel's centreline velocity is 1.2 times its scale). Cells longer than half the domain's smaller
# side count as that long, as in the turbulence models' substeps (turbulence.jl).
hconv(g::Grid, pb::Problem) = is_parallel(pb) ? convective_width(min_width(g.xaxis), g) : hconv(g)
function hvisc2(g::Grid)                                                            # h_ν²
    dx, dy = min_width(g.xaxis), min_width(g.yaxis)
    return dx == dy ? dx^2 : 2 / (1 / dx^2 + 1 / dy^2)
end

# Euler's step is half the smaller of its viscous limit h_ν²/4ν and 2ν/U², which its instability with
# central convection asks for: a mode of frequency ω grows by ω²dt/2 a unit time, and viscosity damps
# it by at least νω²/U². It needs no convective limit h_c/U of its own, since the smaller of a h_ν²/ν
# and bν/U² is at most their geometric mean √(ab) h_ν/U, whatever ν. With ab = 1/2 that is at most
# h_c/U on every grid: h_ν ≤ h_c in 2D, h_ν ≤ √1.5 h_c in 3D and h_ν ≤ √2 h_c where a parallel flow's
# h_c is Δx.
stable_dt(g::Union{Grid, Grid3}, p::Params, ::Euler; safety = 0.5) = safety * min(hvisc2(g) / (4p.nu), 2p.nu / p.ulid^2)

# Schemes whose step does not depend on the convection scheme or on h_c ignore them.
stable_dt(g::Union{Grid, Grid3}, p::Params, ts::TimeScheme, ::ConvectionScheme; hc = nothing, kw...) = stable_dt(g, p, ts; kw...)

# AB2 is far less unstable on the imaginary axis than Euler: a mode of frequency ω grows by ω⁴dt³/4 a
# unit time. In n dimensions viscosity damps it by at least νω²/(nU²), and central convection's ω is
# at most 2U/h_c, so the mode is stable while dt³ ≤ ν h_c²/(nU⁴), and the viscous modes while
# dt ≤ h_ν²/8ν. An upwind-biased scheme's eigenvalues lie at worst (first-order upwind) in the disc
# reaching -4U/h_c, and the Laplacian adds -8ν/h_ν²; AB2 reaches -1, so dt (4U/h_c + 8ν/h_ν²) ≤ 1.
# Blend, between the two, keeps both. These follow the exact limit of the linear problem at u = v = U
# (the second to three digits, the first within 20%). On the impulsively started cavity (N = 32 to
# 128, Re = 30 to 10⁴) AB2 stayed stable to 1.0 times them at worst, at Re ≤ 100, and to 2 to 4
# times them at Re = 1000; the safety factor keeps a margin of 1.4
# (SwirlCFD-Verification's convergence/ab2_stability.jl). The step half the smaller of h_ν²/8ν and ν/U², which
# earlier versions took, is as safe on the cavity and longer in places where viscosity and convection
# limit a limiter's step alike, so the longer of the two is taken.
const AB2_SAFETY = 0.7
dimensions(::Grid) = 2
dimensions(::Grid3) = 3
ab2_convection(g, U, ν, hc) = cbrt(ν * hc^2 / (dimensions(g) * U^4))
ab2_joint(g, p, hc) = 1 / (4abs(p.ulid) / hc + 8p.nu / hvisc2(g))
ab2_limit(::Central, g, p, hc) = min(ab2_convection(g, p.ulid, p.nu, hc), hvisc2(g) / (8p.nu))
ab2_limit(::Limiter, g, p, hc) = ab2_joint(g, p, hc)
ab2_limit(::Blend, g, p, hc) = min(ab2_convection(g, p.ulid, p.nu, hc), ab2_joint(g, p, hc))
stable_dt(g::Union{Grid, Grid3}, p::Params, ::AB2, cs::ConvectionScheme; safety = AB2_SAFETY, hc = hconv(g)) =
    max(safety * ab2_limit(cs, g, p, hc), 0.5 * min(hvisc2(g) / (8p.nu), p.nu / p.ulid^2))
stable_dt(g::Union{Grid, Grid3}, p::Params, ts::AB2; kw...) = stable_dt(g, p, ts, Central(); kw...)

# A scalar's step (MAC2's stable_dt), p.nu being its diffusivity. Convected by a TVD limiter, a
# scalar needs no diffusion to be stable with Euler either, so its step drops the last limit, which
# central convection needs: the limiter's upwind bias spreads the eigenvalues over a disc reaching
# -2(|u|/Δx + |v|/Δy), inside Euler's stability region while (|u|/Δx + |v|/Δy) dt <= 1. The velocity's
# own step, which keeps that last limit with ν > 0, holds it to 0.71 on square cells.
scalar_stable_dt(g::Grid, p::Params, ts::TimeScheme, cs::ConvectionScheme; kw...) = stable_dt(g, p, ts, cs; kw...)
scalar_stable_dt(g::Grid, p::Params, ts::Euler, ::Limiter; kw...) = limiter_dt(g, p, ts; kw...)
limiter_dt(g::Grid, p::Params, ::Euler; safety = 0.5, hc = hconv(g)) = safety * min(hc / abs(p.ulid), hvisc2(g) / (4p.nu))

# RK3 is stable to |λ dt| = √3 on the imaginary axis and 2.51 on the negative real axis.
# Central convection has |λ| <= |u| / Δx + |v| / Δy <= 2U / h_c and the Laplacian 8ν / h_ν².
# Upwind-biased convection (Blend and the TVD limiters) spreads the eigenvalues over a disc
# reaching -2(|u| / Δx + |v| / Δy), which lowers RK3's linear limit to (|u| + |v|) dt / h <= 1.26
# on square cells, about 0.73 of the central one. The safety factors were measured on the cavity
# (impulsive start, N = 32-256, Re = 100-1000, cell Reynolds number 0.4-31;
# SwirlCFD-Verification's convergence/rk3_stability.jl reruns the worst cases) and keep a margin of at least 1.4x (1.3x for
# Minmod). RK3CN ignores the viscous limit, so at Re << 1, where Crank–Nicolson barely damps the
# stiffest modes, AB2 converges faster.
rk_safety(::RK3,   ::Central)          = 0.7
rk_safety(::RK3,   ::ConvectionScheme) = 0.4
rk_safety(::RK3CN, ::Central)          = 1.5
rk_safety(::RK3CN, ::ConvectionScheme) = 0.8

stable_dt(g::Union{Grid, Grid3}, p::Params, ts::RK3, cs::ConvectionScheme; safety = rk_safety(ts, cs), hc = hconv(g)) =
    safety * min(sqrt(3) * hc / (2abs(p.ulid)), 2.51 * hvisc2(g) / (8p.nu))
stable_dt(g::Union{Grid, Grid3}, p::Params, ts::RK3CN, cs::ConvectionScheme; safety = rk_safety(ts, cs), hc = hconv(g)) =
    safety * sqrt(3) * hc / (2abs(p.ulid))

# A phase field's step (MAC2's stable_dt). Its convection and its diffusivity κ limit it as a
# scalar's, except that under Euler and AB2 central convection is stabilized by the net diffusion
# where |φ| = 1, κ + 2Mλ/ε², rather than by κ alone. The capillary force is explicit. On an interface between fluids of the momentum
# equation's unit density, capillary waves of wavenumber k have the frequency ω = √(σk³/2), largest
# at k = π/h on the narrowest cells. RK3's region reaches √3 up the imaginary axis, so dt ≤ √3/ω;
# Euler's and AB2's miss it, so the viscosity must damp the waves, at the rate νk²: dt ≤
# 2νk²/(ν²k⁴ + ω²) for Euler and half that for AB2. A diffuse interface damps the waves much shorter
# than its width by the Cahn–Hilliard terms, which RK3CN takes implicitly, so the limit is
# conservative there: on 64² and 128² cells a drop oscillating at ν = 1e-4 and 1e-3 (ε = 0.01 to
# 0.04, M = 1e-4 to 1e-2) was stable with RK3CN at 5.8 to 33 times it, and blew up at 8.2 to 46
# times, the true limit set by the interface's width and the mobility rather than by the cells.
# The explicit schemes take M(λ/ε²)∇²φ³ explicitly and the rest of the Cahn–Hilliard terms by
# backward Euler. A mode of the Laplacian's eigenvalue -Λ then grows by the factor
# (1 - 3hkφ²Λ)/(1 - hkΛ + hkε²Λ²) per step, k = Mλ/ε², whose magnitude stays at most 1 while
# hkΛ(3φ² + 1 - ε²Λ) ≤ 2. The left side is largest at Λ = (3φ² + 1)/(2ε²), so h ≤ 8ε²/(k(3φ² + 1)²),
# ε⁴/(2Mλ) at |φ| = 1. On a drop oscillating with ε = 0.02 on 64² cells the limit is 1.0 to 1.33
# times that for Euler, 0.61 to 0.74 for RK3 and 0.32 to 0.40 for AB2, and the steps below keep a
# margin of at least 1.5. RK3CN takes the φ³ term in its predictor–corrector and needs no such limit.
capillary_dt(ω, damping, ::Union{RK3, RK3CN}) = sqrt(3) / ω
capillary_dt(ω, damping, ::Euler) = 2damping / (damping^2 + ω^2)
capillary_dt(ω, damping, ::AB2) = damping / (damping^2 + ω^2)

cahn_hilliard_dt(ε, Mλ, ::RK3CN) = Inf
cahn_hilliard_dt(ε, Mλ, ::Euler; safety = 0.5) = safety * ε^4 / (2Mλ)
cahn_hilliard_dt(ε, Mλ, ::RK3; safety = 0.4) = safety * ε^4 / (2Mλ)
cahn_hilliard_dt(ε, Mλ, ::AB2; safety = 0.2) = safety * ε^4 / (2Mλ)

phase_convection_dt(g, U, κ, κn, ts::Union{RK3, RK3CN}, cs) = scalar_stable_dt(g, Params(U / κ, U, κ), ts, cs)
phase_convection_dt(g, U, κ, κn, ts::Euler, ::Limiter) = limiter_dt(g, Params(U / κ, U, κ), ts)
phase_convection_dt(g, U, κ, κn, ts::AB2, cs::Limiter) = stable_dt(g, Params(U / κ, U, κ), ts, cs)
phase_convection_dt(g, U, κ, κn, ts::Euler, ::ConvectionScheme; safety = 0.5) =
    min(limiter_dt(g, Params(U / κ, U, κ), ts), safety * 2κn / U^2)
phase_convection_dt(g, U, κ, κn, ts::AB2, ::ConvectionScheme) =
    min(0.5 * hconv(g) / U, AB2_SAFETY * min(hvisc2(g) / 8κ, ab2_convection(g, U, κn, hconv(g))))

# A volume fraction's step (MAC2's stable_dt). Its advection takes half a step at a time and moves
# the interface by at most half a cell in each at the velocity scale U, dt ≤ h/U (faster faces
# split the half-step, mac/volume_of_fluid.jl). Its surface tension is explicit and limits the step
# as a phase field's does, through capillary waves of wavenumber π/h on the narrowest cells; with
# RK3, √3/ω is 0.78 times the bound √(ρ̄h³/(πσ)) of Popinet (2009), ρ̄ the mean density.
function volume_fraction_dt(g::Grid, s, U, ν, ts::TimeScheme)
    vt = s.volume_tracking
    h = min(min_width(g.xaxis), min_width(g.yaxis))
    dt = h / U
    vt.tension > 0 || return dt
    k = π / h
    ω = sqrt(vt.tension * k^3 / capillary_density(vt))
    return min(dt, capillary_dt(ω, capillary_viscosity(vt, ν) * k^2, ts))
end

function phase_field_stable_dt(g::Grid, s, U, ν, ts::TimeScheme, cs::ConvectionScheme)
    ch, κ = s.cahn_hilliard, s.diffusivity
    Mλ, ε = ch.mobility * mixing_energy(ch), ch.width
    k = π / min(min_width(g.xaxis), min_width(g.yaxis))
    ω = sqrt(ch.tension * k^3 / capillary_density(ch))
    return min(phase_convection_dt(g, U, κ, κ + 2Mλ / ε^2, ts, cs), capillary_dt(ω, capillary_viscosity(ch, ν) * k^2, ts),
               cahn_hilliard_dt(ε, Mλ, ts))
end
