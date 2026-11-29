# FrankenLOBSTER.jl

FrankenLOBSTER is a size-structured phytoplankton, zooplankton, and heterotrophic bacterioplankton model built using [Agate.jl](https://github.com/agate-model/Agate.jl) and [OceanBioME.jl](https://github.com/OceanBioME/OceanBioME.jl).

FrankenLOBSTER defines the plankton community, biological interactions, size-dependent traits, and physiological processes, including phytoplankton growth, bacterial consumption, grazing, exudation, excretion, and mortality. Agate provides the framework for defining these processes, realising size-dependent parameters, compiling biological tracer tendencies, and serialising model configurations.

Through Agate's `NPDPlankton` interface, FrankenLOBSTER serves as the living plankton component of OceanBioME's `LOBSTER` biogeochemical model. OceanBioME provides the surrounding nutrient and detrital cycling, including nitrate, ammonium, dissolved and particulate organic matter, nitrification, remineralisation, and particulate sinking. The plankton processes exchange nitrogen with these pools to form a coupled, nitrogen-conserving ecosystem model.

OceanBioME's integration with [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl) allows FrankenLOBSTER to be used in both zero-dimensional box models and spatially resolved ocean simulations, coupling biological processes with physical transport, mixing, and environmental forcing.

## Usage

```julia
using FrankenLOBSTER
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using Oceananigans: RectilinearGrid
using Oceananigans.Architectures: CPU

grid = RectilinearGrid(CPU(); size=(1, 1, 4), extent=(1, 1, 40))
plankton = FrankenLOBSTER.construct(; grid)
bgc = LOBSTER(grid; plankton)

plankton, recipe = FrankenLOBSTER.construct_plus_recipe(; grid)
replayed = FrankenLOBSTER.construct(recipe; grid)
```

The default community contains two phytoplankton SizeClasses (`P`), two
zooplankton SizeClasses (`Z`), and one heterotrophic bacterioplankton SizeClass
(`H`). `size_structure`, `parameters`, `settings`, `sinking_tracers`, and
`open_bottom` can be configured through `construct` and recorded in a recipe.

`grazing_dissolved_fraction` controls the fraction of unassimilated grazing
nitrogen routed to DOM; the balance enters particulate organic matter (POM).
Linear and quadratic mortality share the dissolved fraction for each plankton
group. Linear mortality rates (s⁻¹) and temperature responses are controlled by
`phytoplankton_linear_mortality_rate`, `zooplankton_linear_mortality_rate`,
`bacterioplankton_linear_mortality_rate`, and their corresponding
`*_linear_mortality_q10` parameters. Linear rates and the dissolved grazing
fraction default to zero; linear mortality Q10 values default to one.

The [Agate documentation](https://agate-model.github.io/Agate.jl/dev/)
contains the end-to-end FrankenLOBSTER/OceanBioME tutorial.
