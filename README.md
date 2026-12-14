# FrankenLOBSTER.jl

FrankenLOBSTER is a size-structured phytoplankton, zooplankton, and heterotrophic bacterioplankton model built using [Agate.jl](https://github.com/agate-model/Agate.jl) and [OceanBioME.jl](https://github.com/OceanBioME/OceanBioME.jl).

FrankenLOBSTER defines the plankton community, biological interactions, size-dependent traits, and physiological processes, including phytoplankton growth, bacterial consumption, grazing, exudation, excretion, and mortality. Agate provides the framework for defining these processes, realising size-dependent parameters, compiling biological tracer tendencies, and serialising model configurations.

Through Agate's `NPDPlankton` interface, FrankenLOBSTER supplies the living plankton component of OceanBioME's `LOBSTER` biogeochemical model, together with a configured native detritus component. OceanBioME provides the surrounding nutrient and detrital cycling, including nitrate, ammonium, dissolved and particulate organic matter, nitrification, remineralisation, and particulate sinking. The plankton processes exchange nitrogen with these pools to form a coupled, nitrogen-conserving ecosystem model.

OceanBioME's integration with [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl) allows FrankenLOBSTER to be used in both zero-dimensional box models and spatially resolved ocean simulations, coupling biological processes with physical transport, mixing, and environmental forcing.

Phytoplankton nitrogen uptake follows Parker (1993): ammonium uptake has a Monod
response and nitrate uptake is inhibited hyperbolically by ammonium. Both use the
same `ammonia_half_saturation` parameter, so their combined nitrogen limitation
is bounded by one for nonnegative nutrient concentrations. The existing
size-dependent nitrate and ammonium half-saturations remain configurable.

## Usage

This checkout uses the Agate revision pinned in `Project.toml` and OceanBioME 0.21.
From the repository root, run the following setup in `julia --project=.` before loading the model.

```julia
using Pkg, TOML
if VERSION < v"1.11"
    source = TOML.parsefile("Project.toml")["sources"]["Agate"]
    Pkg.add(url=source["url"], rev=source["rev"])
end
Pkg.instantiate()
```

```julia
using FrankenLOBSTER
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using Oceananigans: RectilinearGrid
using Oceananigans.Architectures: CPU

grid = RectilinearGrid(CPU(); size=(1, 1, 4), extent=(1, 1, 40))
plankton, detritus = FrankenLOBSTER.construct(; grid)
bgc = LOBSTER(grid; plankton, detritus)
```

Equivalently, `LOBSTER(grid; FrankenLOBSTER.construct(; grid)...)` assembles
both components. Pass OceanBioME options, such as light attenuation, nutrients,
carbonate chemistry or sediments, directly to `LOBSTER`.

The default community contains two phytoplankton size classes (`P`), two
zooplankton size classes (`Z`), and one heterotrophic bacterioplankton size class
(`H`). Configure the living community with `size_structure`, `grazing`,
`parameters`, `settings`, and `sinking_tracers`.

### Detritus

FrankenLOBSTER sets the scientific configuration of OceanBioME's native
`DissolvedParticulate` component. Its constant dissolved remineralisation
represents background bacterial recycling alongside the explicit bacteria.
All particulate remineralisation enters the dissolved pool by default.

| Detritus parameter | Default |
| --- | --- |
| Dissolved remineralisation rate | 0.10 d⁻¹ |
| Small and large particulate remineralisation rates | 0.12 d⁻¹ each |
| Particulate waste partition | (0.5, 0.5) |
| Fraction of particulate remineralisation routed to DOM | (1.0, 1.0) |
| Small and large particulate sinking speeds | 3 and 200 m d⁻¹ |

The remineralisation rates are provisional values informed by the earlier
implicit-bacteria calibration. Rates supplied to the constructor are in s⁻¹,
and sinking speeds in m s⁻¹. Override the native parameter names in
`detritus_parameters` (two-element tuples are ordered `sPOM`, `bPOM`):

```julia
components = FrankenLOBSTER.construct(; grid,
    parameters=(maximum_growth_rate=(P_1=1e-5,),),
    detritus_parameters=(
        dissolved_remineralisation_rate=0.08 / 86400,
        particulate_remineralisation_rate=(0.10 / 86400, 0.15 / 86400),
        sinking_speeds=(0.0, 0.0),
    ),
    open_bottom=false,
)
bgc = LOBSTER(grid; components..., open_bottom=false)
```

For independent component construction, use `construct_plankton` and
`construct_detritus`. The former also works without a grid when no plankton
sinking is specified. The detritus component requires a grid to realize the
particle sinking fields. The native constructor can also be used directly for
specialized spatial sinking fields.

### Save a configuration

The coupled recipe captures the Agate plankton recipe and all detritus
parameters, including their default values and sinking speeds. The grid and
execution settings are supplied again on replay. Use the same provider revision,
dependency environment and host LOBSTER configuration to reproduce a simulation.

```julia
components, recipe = FrankenLOBSTER.construct_plus_recipe(; grid)
FrankenLOBSTER.export_recipe("frankenlobster.json", recipe)
replayed = FrankenLOBSTER.construct(
    FrankenLOBSTER.import_recipe("frankenlobster.json"); grid,
)
bgc = LOBSTER(grid; replayed...)
```

Agate's `Construction.export_recipe` and `Construction.import_recipe` operate
on the plankton recipe alone; use `construct_plankton_plus_recipe` and
`construct_plankton(recipe; grid)` for that workflow.

### Process diagnostics

For calibration, Agate exposes the underlying process diagnostics directly:

```julia
using Agate.Diagnostics: biogeochemical_diagnostics, NPP, Growth, GrazingLoss

rates = biogeochemical_diagnostics(plankton, (NPP, Growth, GrazingLoss);
    tracer=:P_1, specific=true)
state = (NO₃=2.0, NH₄=0.2, DOM=0.1,
    solid_waste=0.0, inorganic_waste=0.0, dissolved_waste=0.0,
    P_1=0.02, P_2=0.01, Z_1=0.005, Z_2=0.005, H_1=0.01)
rates(plankton, state; auxiliary=(PAR=100.0, T=20.0))
```

Here `NPP` is production before the growth-release allocation, `Growth` is the
retained growth contribution, and `GrazingLoss` is the positive prey loss rate.
Specific rates are in s⁻¹, including when the selected phytoplankton biomass
is zero (for the configured grazing formulation with positive half-saturation).

The [Agate documentation](https://agate-model.github.io/Agate.jl/dev/)
contains the end-to-end FrankenLOBSTER/OceanBioME tutorial.
