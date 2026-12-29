# Phase fields (phase_field.jl) on the DGSEM: φ is a scalar at the velocity nodes, of the velocity's
# degree (dgsem/scalars.jl), and the Cahn–Hilliard terms take its interior-penalty Laplacian L twice.
# Nothing flows through a Neumann() side of it, so with μ = (λ/ε²)(φ³ - φ) - λLφ neither φ nor μ
# does. The implicit solve takes the same L, which its lines' fast diagonalization diagonalizes,
# long lines too (long_lines.jl keeps it), and as L is symmetric in the nodes' weights μ is the
# derivative of a discrete free energy. The equation is
#   ∂φ/∂t = -∇·(u φ) + N + (κ - Mλ/ε²) Lφ - Mλ L²φ,   N = M (λ/ε²) Lφ³.
#
# The capillary force μ∇φ is taken as ∇(μφ) - φ∇μ, the first term as the pressure's gradient G of μφ
# projected to the pressure's degree, the second with the central fluxes of Dc (line.jl). At rest μ is
# a constant, the second vanishes, and the first is the gradient of a pressure: a drop at rest stays at
# rest, as on MAC2. Nodal values of μ∇φ are the gradient of no discrete pressure, and stir the fluid.
struct DGPhase
    P::Matrix{Float64}          # Lφ
    Q::Matrix{Float64}          # φ³, then μφ
    μ::Matrix{Float64}
    gx::Matrix{Float64}         # ∇μ, and the pressure's gradient of μφ
    gy::Matrix{Float64}
    p::Matrix{Float64}          # μφ at the pressure nodes
end
DGPhase(m::DGMesh) = DGPhase((field(m) for _ in 1:5)..., pressure_field(m))

supports_phase_field(::DGSEM, pb) = true

phase_field_terms!(N, B, d::DGSEM, ws::DGWorkspace, st::DGState, pb, t) =
    map((Nc, Bc, C, c, s) -> phase_field_terms!(Nc, Bc, C, c, ws.phase, s.cahn_hilliard), N, B, st.C, st.cs, ws.scalars)
function phase_field_terms!(N, B, C, c::DGScalar, ph::DGPhase, ch::CahnHilliard)
    k = ch.mobility * mixing_energy(ch) / ch.width^2
    @. ph.Q = k * C^3
    scalar_laplacian!(N, ph.Q, c)
    scalar_laplacian!(ph.P, C, c)
    scalar_laplacian!(B, ph.P, c)
    return 3k * maximum(abs2, C)
end
phase_field_terms!(N, B, C, c::DGScalar, ph, ::Nothing) = 0.0

# The other scalars are left alone.
implicit_phase_field!(d::DGSEM, ws::DGWorkspace, st::DGState, h, a, pb, t) =
    each_scalar((C, s, ls, ak) -> phase_field_implicit!(C, ls, ws.R, s.cahn_hilliard, ak, h), st.C, ws.scalars, ws.sd, a)
function phase_field_implicit!(C, ls::LineSolver, R, ch::CahnHilliard, a, h)
    Mλ = ch.mobility * mixing_energy(ch)
    copyto!(R, C)
    solve_biharmonic!(C, R, ls.fd, h * (a - Mλ / ch.width^2), h * Mλ)
    return nothing
end
phase_field_implicit!(C, ls, R, ::Nothing, a, h) = nothing

# μ = (λ/ε²)(φ³ - φ) - λLφ at the nodes, P holding Lφ.
function chemical_potential!(Mu, C, P, c::DGScalar, ch::CahnHilliard)
    λ = mixing_energy(ch)
    k = λ / ch.width^2
    scalar_laplacian!(P, C, c)
    @. Mu = k * (C^3 - C) - λ * P
    return nothing
end

add_capillary_force!(F::Tuple, d::DGSEM, ws::DGWorkspace, st::DGState, pb, t) =
    each_scalar((C, c, s) -> capillary_force!(F[1], F[2], C, c, ws, st, s.cahn_hilliard), st.C, st.cs, ws.scalars)
capillary_force!(Fu, Fv, C, c::DGScalar, ws, st, ::Nothing) = nothing
function capillary_force!(Fu, Fv, C, c::DGScalar, ws::DGWorkspace, st::DGState, ch::CahnHilliard)
    (; P, Q, μ, gx, gy, p), m = ws.phase, st.mesh
    chemical_potential!(μ, C, P, c, ch)
    along_x!(gx, c.x.Dc, μ)
    along_y!(gy, μ, c.y.Dc)
    ch.fluids === nothing || add_mass_flux_term!(Fu, Fv, gx, gy, ws, st, ch)
    @. gx = -C * gx
    @. gy = -C * gy
    @. Q = μ * C
    to_pressure_nodes!(p, Q, m, st.buf)
    add_gradient!(gx, gy, m, p, 1.0, st.buf)
    if ws.dens === nothing
        Fu .+= gx
        Fv .+= gy
    else
        @. Fu += gx / ws.dens.ρ
        @. Fv += gy / ws.dens.ρ
    end
    return nothing
end

# --- Two fluids (two_fluids.jl) ---------------------------------------------------------------
# Dong & Shen's (2012) term -(1/ρ) J·∇u, J = -((ρ₁ - ρ₂)/2) M ∇μ (as mac/two_fluids.jl), from ∇μ in
# gx and gy, at the nodes. The velocity's gradient goes to the viscosity's arrays, whose stresses the
# step has taken by now.
function add_mass_flux_term!(Fu, Fv, gx, gy, ws::DGWorkspace, st::DGState, ch::CahnHilliard{TwoFluids})
    (; ux, uy, vx, vy), ρ = ws.visc, ws.dens.ρ
    ρ1, ρ2 = ch.fluids.densities
    k = (ρ1 - ρ2) / 2 * ch.mobility
    velocity_gradient!(ux, uy, vx, vy, st, ws.sides)
    @. Fu += k * (gx * ux + gy * uy) / ρ
    @. Fv += k * (gx * vx + gy * vy) / ρ
    return nothing
end

# μ(φ) at the nodes.
function nodal_viscosity!(ν, st::DGState, ux, uy, vx, vy, m::PhaseViscosity{N}, pb, t, tf) where {N}
    φ, νmax = st.C[N], 0.0
    @inbounds for I in eachindex(ν)
        n = phase_mix(m.viscosities, φ[I])
        ν[I], νmax = n, max(νmax, n)
    end
    return νmax
end

# The largest μ/ρ at the nodes, from the last updates of both, μ the largest at the node and those next
# to it: the stress reaches a light node from the heavy fluid's, and across a thin interface between
# fluids 1000:1 the step diverges with the nodes' own quotients.
function largest_kinematic_viscosity(d::DGSEM, ws::DGWorkspace, st::DGState)
    ν, ρ, m = ws.visc.ν, ws.dens.ρ, 0.0
    M, N = size(ν)
    @inbounds for J in 1:N, I in 1:M
        n = 0.0
        for j in max(J - 1, 1):min(J + 1, N), i in max(I - 1, 1):min(I + 1, M)
            n = max(n, ν[i, j])
        end
        m = max(m, n / ρ[I, J])
    end
    return m
end

"""
    chemical_potential(state, pb, name)

With a state of the `DGSEM`, the chemical potential of the phase field `name` at its nodes.
"""
function chemical_potential(st::DGState, pb::Problem, name::Symbol)
    s = scalars(pb)[name]
    s.cahn_hilliard === nothing && throw(ArgumentError("scalar $name is not a phase field"))
    Mu = field(st.mesh)
    chemical_potential!(Mu, st.C[name], similar(Mu), st.cs[name], s.cahn_hilliard)
    return Mu
end

# A phase field's limit on the default step: its capillary waves', as MAC2's (phase_field_stable_dt,
# mac/stepsize.jl), with p + 1 nodes to an element as cells, and with the explicit schemes the φ³
# term's. The viscosity ν damps the waves with Euler and AB2, and Mλ/ε² their convection.
function phase_field_dt(d::DGSEM, c::DGScalar, s::Scalar, U, λc, ν, ts::TimeScheme)
    ch = s.cahn_hilliard
    Mλ = ch.mobility * mixing_energy(ch)
    k = π * (d.p + 1) / min(minimum(c.x.h), minimum(c.y.h))
    ω, κ = sqrt(ch.tension * k^3 / capillary_density(ch)), s.diffusivity
    return min(capillary_dt(ω, capillary_viscosity(ch, ν) * k^2, ts), cahn_hilliard_dt(ch.width, Mλ, ts),
               dg_dt(ts, λc, κ * (c.x.ρv + c.y.ρv), (κ + 2Mλ / ch.width^2) / U^2))
end
