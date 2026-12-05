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
plankton = FrankenLOBSTER.construct(:default; grid)

detritus = DissolvedParticulate(grid;
    dissolved_remineralisation_rate=0.0,
    dissolved_fraction_of_remineralisation=(1.0, 1.0),
)

bgc = LOBSTER(grid; plankton, detritus)

plankton, recipe = FrankenLOBSTER.construct_plus_recipe(:toymodel; grid)
replayed = FrankenLOBSTER.construct(recipe; grid)
```

Both `:default` and `:toymodel` use a 2P/2Z/1H community. `:default` uses
saturating grazing; `:toymodel` selects the calibrated mass-action grazing,
prescribed food web, and scientific defaults. `size_structure`, `parameters`,
`settings`, `sinking_tracers`, and `open_bottom` are recorded in the recipe
alongside the formulation. The two scientific presets are maintained in
[`src/default.jl`](src/default.jl) and [`src/toymodel.jl`](src/toymodel.jl): each
specifies its own PFTs, processes, complete numerical parameter defaults, and
settings, with shared construction helpers in `definition.jl` and `parameters.jl`.

The [Agate documentation](https://agate-model.github.io/Agate.jl/dev/)
contains the end-to-end FrankenLOBSTER/OceanBioME tutorial.
