# Two immiscible fluids told apart by a conservative level set (Olsson & Kreiss 2005): the volume
# fraction ψ of fluid 1 smoothed across the interface into the profile
#   ψ = ½(1 + tanh(d/(2ε))),
# d being the signed distance from the interface, positive in fluid 1, and ε = wΔ for cells of side
# Δ and a width of w cells (1 by default). The flow carries ψ in flux form,
#   ∂ψ/∂t + ∇·(u ψ) = 0,
# so that each fluid's volume is conserved, and a reinitialization restores the profile that the
# advection smears; MAC2's schemes are in mac/level_set.jl. The interface is the 0.5-contour, the
# surface tension σ pushes the flow with the force σκ∇ψ, balanced as a volume fraction's is
# (volume_of_fluid.jl), and the fluids have the problem's density 1 and viscosity or, with
# fluids = TwoFluids(; densities, viscosities), their own, ρ linear and μ harmonic in ψ, clamped to
# [0, 1], as for a volume fraction but without smoothing. The time schemes advect ψ by half a step
# at each step's start and end, as they advect a volume fraction (advect_interface!,
# timestepping.jl).

"""
    ConservativeLevelSet(; shape, tension = 0.0, fluids = nothing, bcs, width = 1.0)

A conservative level set (Olsson & Kreiss 2005), a `Scalar` ψ that tells two immiscible fluids
apart: the volume fraction of fluid 1 smoothed across the interface into the profile
½(1 + tanh(d/(2ε))), d being the signed distance from the interface and ε `width` cells. Fluid 1
fills the region where `shape(x, y) > 0` at first, `shape` being that distance, or close to it near
the interface. `tension`, `fluids` and `bcs` are as for `VolumeOfFluid`. With a `width` of 0.5 the
currents around a drop at rest do not settle.
"""
ConservativeLevelSet(; shape, tension::Real = 0.0, fluids::Union{Nothing, TwoFluids} = nothing,
                     bcs::NamedTuple = map(_ -> Neumann(), SIDE_NAMES), width::Real = 1.0) =
    Scalar(; diffusivity = 0.0, bcs, initial = FluidShape(shape), volume_tracking = VolumeTracking(; tension, fluids, method = LevelSet(; width)))
