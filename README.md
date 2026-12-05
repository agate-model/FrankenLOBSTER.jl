# FrankenLOBSTER.jl

FrankenLOBSTER is a size-structured phytoplankton, zooplankton, and heterotrophic bacterioplankton model built using [Agate.jl](https://github.com/agate-model/Agate.jl) and [OceanBioME.jl](https://github.com/OceanBioME/OceanBioME.jl).

FrankenLOBSTER defines the plankton community, biological interactions, size-dependent traits, and physiological processes, including phytoplankton growth, bacterial consumption, grazing, exudation, excretion, and mortality. Agate provides the framework for defining these processes, realising size-dependent parameters, compiling biological tracer tendencies, and serialising model configurations.

Through Agate's `NPDPlankton` interface, FrankenLOBSTER serves as the living plankton component of OceanBioME's `LOBSTER` biogeochemical model. OceanBioME provides the surrounding nutrient and detrital cycling, including nitrate, ammonium, dissolved and particulate organic matter, nitrification, remineralisation, and particulate sinking. The plankton processes exchange nitrogen with these pools to form a coupled, nitrogen-conserving ecosystem model.

OceanBioME's integration with [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl) allows FrankenLOBSTER to be used in both zero-dimensional box models and spatially resolved ocean simulations, coupling biological processes with physical transport, mixing, and environmental forcing.

## Usage

```julia
using FrankenLOBSTER
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER, DissolvedParticulate
using Oceananigans: RectilinearGrid
using Oceananigans.Architectures: CPU

grid = RectilinearGrid(CPU(); size=(1, 1, 4), extent=(1, 1, 40))
plankton = FrankenLOBSTER.construct(; grid)

detritus = DissolvedParticulate(grid;
    dissolved_remineralisation_rate=0.0,
    dissolved_fraction_of_remineralisation=(1.0, 1.0),
)

bgc = LOBSTER(grid; plankton, detritus)

plankton, recipe = FrankenLOBSTER.construct_plus_recipe(:toymodel; grid)
replayed = FrankenLOBSTER.construct(recipe; grid)
```

`construct(:default)` retains the full 2P/2Z/1H model with saturating grazing.
`construct(:toymodel)` selects formulation:
P₁ = 0.6 µm, P₂ = 1.2 µm, Z₁ = 6 µm, Z₂ = 12 µm and H₁ = 0.6 µm,
with the exact food web Z₁ → {P₁, H₁}, Z₂ → P₂. The reference defaults
include `light_half_saturation=55` W m⁻², P₁/P₂ Q₁₀ = 1.88/1,
zero phytoplankton exudation and grazer excretion, inhibition
of nitrate uptake by ammonium = 0, effectively disabled ammonium growth, and
a closed bottom. As in the
historical fit, P₂ and the associated Z₂ diameter can be varied using
`size_structure`; fitted rates can be supplied using `parameters`.

`size_structure`, `parameters` and `settings` are recorded alongside the
formulation in an Agate recipe and are reproduced on replay. The older
`grazing=:linear` keyword is retained for compatibility with existing
`:FrankenLOBSTERLinear` recipes; the named formulation API exposes
`:default` and `:toymodel`.

OceanBioME supplies the associated detritus/nutrient configuration. The
historical box used POM → DOM remineralisation of `5.88e-6` s⁻¹,
zero direct DOM remineralisation, equal small/large POM partitioning, and
zero sinking. These controls are configured on `DissolvedParticulate` and
`LOBSTER`, independently of the plankton recipe.

The [Agate documentation](https://agate-model.github.io/Agate.jl/dev/)
contains the end-to-end FrankenLOBSTER/OceanBioME tutorial.
