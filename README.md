# FrankenLOBSTER.jl

FrankenLOBSTER is a size-structured phytoplankton, zooplankton, and heterotrophic
bacterioplankton model for [Agate.jl](https://github.com/agate-model/Agate.jl).
It composes with OceanBioME's `LOBSTER` nutrient and detritus model, which
supplies nitrate, ammonium, dissolved and particulate organic matter, and the
surrounding biogeochemical processes.

FrankenLOBSTER owns the model's scientific components, processes, parameter
and settings defaults, construction interface, and scientific tests. Agate
supplies model compilation, recipe serialization, and the reusable
`NPDPlankton`/OceanBioME integration.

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
Phytoplankton growth uses Monod light limitation, `PAR / (PAR + light_half_saturation)`,
with a default half-saturation of 33 W m⁻².

Temperature responses use `Q10^((T - reference_temperature) / 10)`, with a
reference temperature of 20 °C by default. `temperature_q10` controls
phytoplankton growth. Bacterial uptake, grazing and quadratic mortality
have independent temperature responses:

```julia
plankton = FrankenLOBSTER.construct(; parameters=(
    bacterial_uptake_q10=1.5,
    grazing_q10=(Z_1=1.5, Z_2=2.0),
    phytoplankton_mortality_q10=1.5,
    zooplankton_mortality_q10=1.5,
    bacterioplankton_mortality_q10=1.5,
    phytoplankton_mortality_dissolved_fraction=0.5,
    zooplankton_mortality_dissolved_fraction=0.5,
    bacterioplankton_mortality_dissolved_fraction=0.5,
))
```

The Q10 parameters for bacterial uptake, grazing and mortality default to 1
and accept a scalar, a vector in realized SizeClass order, or a named
SizeClass override. Each mortality fraction is a scalar in [0, 1] for its
plankton group: the specified share enters DOM and the balance enters
particulate organic matter. The default fraction is 0 (all particulate).
Zooplankton excretion follows a temperature-independent linear law.
Bacterial uptake and DON half-saturation allometries can be overridden with
Agate's `AllometricParam(PowerLaw(); prefactor, exponent)` through
`bacterial_maximum_uptake_rate` and `bacterial_dom_affinity_trait`, respectively.

The [Agate documentation](https://agate-model.github.io/Agate.jl/dev/)
contains the end-to-end FrankenLOBSTER/OceanBioME tutorial.

## Development and tests

From the repository root, using Julia 1.11 or later:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

The test suite covers construction, recipe replay, model settings,
OceanBioME nutrient/detritus exchange, closed nitrogen budgets, and Enzyme
parameter gradients. An optional CUDA smoke test checks the composed NPD model:

```bash
FRANKENLOBSTER_TEST_CUDA=1 julia --project=. -e 'using Pkg; Pkg.test()'
```

## License

MIT, with copyright terms inherited from the original Agate.jl implementation.
