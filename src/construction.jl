import Agate.Construction
import Agate.Integrations
using OceanBioME.Models.NutrientsPlanktonDetritusModels: DissolvedParticulate
import JSON

function Integrations.npd_configuration(::FrankenLOBSTERFamily, _runtime)
    return (;
        nutrient_tracers = (:NO₃, :NH₄),
        consumed_detritus = (:DOM,),
        dependencies = (:T,),
    )
end

function _construction_inputs(;
    size_structure = DEFAULT_SIZE_STRUCTURE,
    grazing::Symbol = :saturating,
    parameters::NamedTuple = (;),
    settings::NamedTuple = (;),
    grid = nothing,
    arch = nothing,
    scalar_type = nothing,
    sinking_tracers = nothing,
    open_bottom::Bool = true,
)
    family = FrankenLOBSTERFamily(grazing, parameters)
    _validate_grazing_overrides(parameters)
    plankton_pfts = Construction.plankton_realization(family, size_structure)
    realization = (;
        plankton_pfts,
        parameter_overrides = parameters,
        setting_overrides = settings,
        sinking_tracers,
        open_bottom,
    )
    return (; family, realization, execution = (; grid, arch, scalar_type))
end

"""
    construct_plankton(; size_structure=DEFAULT_SIZE_STRUCTURE, grazing=:saturating,
                parameters=(;), settings=(;),
                grid=nothing, arch=nothing, scalar_type=nothing,
                sinking_tracers=nothing, open_bottom=true) -> NPDPlankton

Construct a size-structured phytoplankton, zooplankton, and heterotrophic bacterioplankton
community for composition with OceanBioME's `LOBSTER` nutrient and detritus model.
The returned `Agate.Integrations.NPDPlankton` wraps the compiled Agate runtime, while
OceanBioME manages nutrient (`NO₃`, `NH₄`), and dissolved organic matter (`DOM`),
and small and large particulate organic matter (`sPOM`, `bPOM`).

The light-attenuation model supplies `PAR`.

The default `size_structure` has PFTs `P` (two sizes: 0.6 and 1.2 μm), `Z` (two
sizes: 6 and 12 μm), and `H` (one size: 0.6 μm).

Keywords
--------
- `size_structure`: a NamedTuple with `phytoplankton`, `zooplankton`, and
  `bacterioplankton` PFT mappings. Each PFT accepts an explicit diameter vector or
  a range `(n, min_esd, max_esd, spacing)`.
- `grazing=:saturating`: preferential grazing; `:linear` selects exact mass-action
  grazing with `linear_grazing_rate` instead of `maximum_predation_rate` and
  `grazing_half_saturation`.
- `parameters=(;)`: biological parameter overrides (e.g. the partial
  `(maximum_growth_rate=(P_1=1e-5,),)` override). Shared physiological grazing
  fractions are `zooplankton_assimilation`, `zooplankton_excretion_fraction` and
  `ammonium_fraction_of_zooplankton_excretion`; net yield and waste fractions
  are derived from these inputs. Parker (1993) nitrate inhibition and Monod
  ammonium uptake share `ammonia_half_saturation`; both nitrogen half-saturation
  parameters must be positive. Mortality goes entirely to particulate waste by
  default. Set `mortality_particulate_fraction` to a scalar, named class fractions
  or `darwin_mortality_partition()` for size-dependent routing of both mortality terms.
- `settings=(;)`: model-level conversion-factor overrides. The defaults are
  `chlorophyll_ratio=1.31` and `carbon_ratio=6.56`.
- `grid=nothing`: Oceananigans grid; required when configuring `sinking_tracers`.
- `arch=nothing`, `scalar_type=nothing`: optional runtime architecture and scalar type.
- `sinking_tracers=nothing`, `open_bottom=true`: sinking configuration.

Use this constructor for independent plankton calculations. Use `construct`
for the coupled FrankenLOBSTER configuration.
"""
function construct_plankton(; kwargs...)
    inputs = _construction_inputs(; kwargs...)
    return Integrations.construct_npd_plankton(
        inputs.family;
        inputs.realization...,
        inputs.execution...,
    )
end

"""
    construct_plankton_plus_recipe(; kwargs...) -> plankton, recipe

Construct FrankenLOBSTER plankton with the same keywords as `construct_plankton` and return its
`ModelRecipe`.
The recipe records canonical PFT realization, biological parameter and model-setting
overrides, grazing formulation (via family identity), and sinking configuration.
Replay supplies the grid, architecture, and scalar type separately.
"""
function construct_plankton_plus_recipe(; kwargs...)
    inputs = _construction_inputs(; kwargs...)
    return Integrations.construct_npd_plankton_plus_recipe(
        inputs.family;
        inputs.realization...,
        inputs.execution...,
    )
end

"""
    construct_plankton(recipe::Construction.ModelRecipe; grid=nothing, arch=nothing,
              scalar_type=nothing) -> NPDPlankton

Replay a FrankenLOBSTER recipe into an OceanBioME-compatible plankton component.
The recipe family is checked against the explicitly selected model before construction.
Provide a `grid` when the recipe configures sinking tracers.
"""
function construct_plankton(
    recipe::Construction.ModelRecipe;
    grid = nothing,
    arch = nothing,
    scalar_type = nothing,
)
    grazing = recipe.family === :FrankenLOBSTERLinear ? :linear : :saturating
    family = FrankenLOBSTERFamily(grazing, recipe.parameter_overrides)
    _validate_grazing_overrides(recipe.parameter_overrides)
    return Integrations.construct_npd_plankton(family, recipe; grid, arch, scalar_type)
end

# Provisional rates motivated by the previous implicit-H1 calibration at 20 °C.
# All particulate breakdown supplies DOM. The two particle speeds are the
# native OceanBioME DissolvedParticulate defaults, in m/s.
const DEFAULT_DETRITUS_PARAMETERS = (
    dissolved_remineralisation_rate = 0.1 / 86400,
    particulate_remineralisation_rate = (0.12 / 86400, 0.12 / 86400),
    dissolved_waste_partitioning = 1.0,
    particulate_waste_partitioning = (0.5, 0.5),
    dissolved_fraction_of_remineralisation = (1.0, 1.0),
    sinking_speeds = (3 / 86400, 200 / 86400),
)

function _detritus_parameters(overrides::NamedTuple)
    all(k -> haskey(DEFAULT_DETRITUS_PARAMETERS, k), keys(overrides)) || throw(
        ArgumentError(
            "Unknown detritus parameter; use the native DissolvedParticulate keyword names",
        ),
    )
    p = merge(DEFAULT_DETRITUS_PARAMETERS, overrides)
    # Keep the one-DOM / two-POM geometry fixed and use portable numeric inputs.
    scalar(x) = x isa Real && !(x isa Bool) && isfinite(x) && x >= 0
    for name in (:dissolved_remineralisation_rate, :dissolved_waste_partitioning)
        scalar(p[name]) || throw(ArgumentError("$name must be a finite nonnegative scalar"))
    end
    for name in (
        :particulate_remineralisation_rate,
        :particulate_waste_partitioning,
        :dissolved_fraction_of_remineralisation,
        :sinking_speeds,
    )
        x = p[name]
        (x isa Tuple || x isa AbstractVector) && length(x) == 2 && all(scalar, x) ||
            throw(ArgumentError("$name must contain two finite nonnegative values"))
        p = merge(p, NamedTuple{(name,)}((Tuple(x),)))
    end
    isone(p.dissolved_waste_partitioning) ||
        throw(ArgumentError("DOM waste partition must equal one"))
    isapprox(sum(p.particulate_waste_partitioning), 1) ||
        throw(ArgumentError("Particulate waste partition must sum to one"))
    all(x -> x <= 1, p.dissolved_fraction_of_remineralisation) ||
        throw(ArgumentError("Dissolved fractions must lie in [0, 1]"))
    return p
end

"""
    construct_detritus(; grid, detritus_parameters=(;), open_bottom=true)

Construct the native OceanBioME `DissolvedParticulate` component for FrankenLOBSTER.
`detritus_parameters` overrides `DEFAULT_DETRITUS_PARAMETERS` using the native
keyword names. Rates are constant in s⁻¹ and sinking speeds in m s⁻¹ (positive
downward). The two-element tuples are ordered `(sPOM, bPOM)`. The default
provisional DON and PON remineralisation rates are 0.1 and 0.12 d⁻¹ respectively;
all PON remineralisation enters DOM, and solid waste is partitioned equally.
Set `sinking_speeds=(0.0, 0.0)` for boxes without particle export.
"""
function construct_detritus(;
    grid,
    detritus_parameters::NamedTuple = (;),
    open_bottom::Bool = true,
)
    return DissolvedParticulate(
        grid;
        _detritus_parameters(detritus_parameters)...,
        open_bottom,
    )
end

"""
    construct(; grid, detritus_parameters=(;), open_bottom=true, kwargs...)

Return a named tuple `(plankton=..., detritus=...)` for composition with
OceanBioME's `LOBSTER(grid; FrankenLOBSTER.construct(; grid)...)`.
Plankton keywords are described in `construct_plankton` and detritus
parameters in `construct_detritus`. `open_bottom` applies to both
components. Pass host options such as light, nutrients and sediments directly
to `LOBSTER`. The grid determines the detritus scalar type and architecture.
"""
function construct(;
    grid,
    detritus_parameters::NamedTuple = (;),
    open_bottom::Bool = true,
    kwargs...,
)
    detritus = construct_detritus(; grid, detritus_parameters, open_bottom)
    plankton = construct_plankton(; grid, open_bottom, kwargs...)
    return (; plankton, detritus)
end

"""
    construct_plus_recipe(; grid, detritus_parameters=(;), open_bottom=true, kwargs...)

Return `(components, recipe)` for the coupled configuration. The recipe
contains the Agate plankton recipe and the complete resolved detritus inputs.
Use `export_recipe` and `import_recipe` to save and load it.
"""
function construct_plus_recipe(;
    grid,
    detritus_parameters::NamedTuple = (;),
    open_bottom::Bool = true,
    kwargs...,
)
    detritus_parameters = _detritus_parameters(detritus_parameters)
    detritus = DissolvedParticulate(grid; detritus_parameters..., open_bottom)
    plankton, recipe = construct_plankton_plus_recipe(; grid, open_bottom, kwargs...)
    return (; plankton, detritus), (; plankton = recipe, detritus_parameters)
end

"""
    construct(recipe::NamedTuple; grid, arch=nothing, scalar_type=nothing)

Reconstruct both components from a coupled FrankenLOBSTER recipe using the
provided grid and execution settings. Host LOBSTER options are supplied separately.
"""
function construct(recipe::NamedTuple; grid, arch = nothing, scalar_type = nothing)
    plankton = construct_plankton(recipe.plankton; grid, arch, scalar_type)
    detritus = construct_detritus(;
        grid,
        detritus_parameters = recipe.detritus_parameters,
        open_bottom = recipe.plankton.open_bottom,
    )
    return (; plankton, detritus)
end

"""Save a coupled FrankenLOBSTER recipe as JSON, including its Agate plankton recipe."""
function export_recipe(path::AbstractString, recipe::NamedTuple)
    p = _detritus_parameters(recipe.detritus_parameters)
    # Widen Float32 values before writing JSON so replay on a wider grid
    # retains the original numerical inputs.
    p = map(x -> x isa Tuple ? map(Float64, x) : Float64(x), p)
    document = (;
        schema = "frankenlobster-1",
        plankton = Construction.encode_recipe(recipe.plankton),
        detritus_parameters = p,
    )
    open(path, "w") do io
        JSON.json(io, document; pretty = 4, omit_empty = false)
        println(io)
    end
    return path
end

"""Load a coupled FrankenLOBSTER JSON recipe and verify the nested Agate recipe."""
function import_recipe(path::AbstractString)
    document = JSON.parsefile(path)
    get(document, "schema", nothing) == "frankenlobster-1" ||
        throw(ArgumentError("Expected a FrankenLOBSTER coupled recipe"))
    raw = document["detritus_parameters"]
    all(k -> haskey(raw, string(k)), keys(DEFAULT_DETRITUS_PARAMETERS)) &&
    length(raw) == length(DEFAULT_DETRITUS_PARAMETERS) ||
        throw(ArgumentError("Incomplete detritus recipe"))
    p = (; (k => raw[string(k)] for k in keys(DEFAULT_DETRITUS_PARAMETERS))...)
    return (;
        plankton = Construction.decode_recipe(document["plankton"]),
        detritus_parameters = _detritus_parameters(p),
    )
end
