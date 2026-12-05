import Agate.Construction
import Agate.Integrations

function Integrations.npd_configuration(::FrankenLOBSTERFamily, _runtime)
    return (;
        nutrient_tracers=(:NO₃, :NH₄), consumed_detritus=(:DOM,), dependencies=(:T,),
    )
end

function _construction_inputs(;
    size_structure=nothing,
    formulation::Symbol=:default,
    grazing::Union{Nothing,Symbol}=nothing,
    parameters::NamedTuple=(;),
    settings::NamedTuple=(;),
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
    sinking_tracers=nothing,
    open_bottom::Union{Nothing,Bool}=nothing,
)
    grazing === nothing || formulation === :default || throw(
        ArgumentError("Specify either formulation or grazing, not both")
    )
    # The old grazing keyword keeps its original family identity for recipe replay.
    family = isnothing(grazing) ? FrankenLOBSTERFamily() : FrankenLOBSTERFamily(grazing)
    selected = select_formulation(family, Val(formulation))
    open_bottom = something(open_bottom, formulation !== :toymodel)
    _validate_grazing_overrides(parameters)
    plankton_pfts = Construction.plankton_realization(
        selected, isnothing(size_structure) ? _default_size_structure(selected) : size_structure
    )
    realization = (;
        plankton_pfts,
        formulation,
        parameter_overrides=parameters,
        setting_overrides=settings,
        sinking_tracers,
        open_bottom,
    )
    return (; family, realization, execution=(; grid, arch, scalar_type))
end

"""
    construct([formulation=:default]; size_structure=nothing,
                grazing=nothing,
                parameters=(;), settings=(;),
                grid=nothing, arch=nothing, scalar_type=nothing,
                sinking_tracers=nothing, open_bottom=nothing) -> NPDPlankton

Construct a size-structured phytoplankton, zooplankton, and heterotrophic bacterioplankton
community for composition with OceanBioME's `LOBSTER` nutrient and detritus model.
The returned `Agate.Integrations.NPDPlankton` wraps the compiled Agate runtime, while
OceanBioME manages nutrient (`NO₃`, `NH₄`), and dissolved organic matter (`DOM`), 
and small and large particulate organic matter (`sPOM`, `bPOM`).

The light-attenuation model supplies `PAR`.

Both named formulations use the calibrated 2P/2Z/1H food web: `P` (0.6, 1.2 μm),
`Z` (6, 12 μm) and `H` (0.6 μm). The second phytoplankton diameter and its
associated grazer diameter can be fitted through `size_structure`.

Keywords
--------
- `size_structure`: a NamedTuple overriding the selected formulation's PFT defaults,
  with `phytoplankton`, `zooplankton`, and `bacterioplankton` PFT mappings. Each PFT
  accepts an explicit diameter vector or
  a range `(n, min_esd, max_esd, spacing)`.
- `formulation=:default`: full model with preferential saturating grazing;
  `:toymodel` selects the calibrated Blackledge-style food web with mass-action
  grazing, P₁-only temperature response, and its historical scientific defaults.
- `grazing`: legacy keyword for `:saturating` or `:linear` with its original recipe identity.
- `parameters=(;)`: biological parameter overrides (e.g. the partial
  `(maximum_growth_rate=(P_1=1e-5,),)` override). Shared physiological grazing
  fractions are `zooplankton_assimilation`, `zooplankton_excretion_fraction` and
  `ammonium_fraction_of_zooplankton_excretion`; net yield and waste fractions
  are derived from these inputs.
- `settings=(;)`: model-level conversion-factor overrides (carbon ratio 6.56,
  chlorophyll ratio 1.31 for both formulations).
- `grid=nothing`: Oceananigans grid; required when configuring `sinking_tracers`.
- `arch=nothing`, `scalar_type=nothing`: optional runtime architecture and scalar type.
- `sinking_tracers=nothing`, `open_bottom=nothing`: sinking configuration; defaults
  to a closed bottom for `:toymodel` and an open bottom for `:default`.

Pass the result as `plankton` to `LOBSTER(grid; plankton, ...)`.
"""
function construct(; kwargs...)
    inputs = _construction_inputs(; kwargs...)
    return Integrations.construct_npd_plankton(
        inputs.family; inputs.realization..., inputs.execution...
    )
end
construct(formulation::Symbol; kwargs...) = construct(; formulation, kwargs...)

"""
    construct_plus_recipe(; kwargs...) -> plankton, recipe

Construct FrankenLOBSTER with the same keywords as `construct` and return its
`ModelRecipe`.
The recipe records canonical PFT realization, biological parameter and model-setting
overrides, named formulation, and sinking configuration. Replay supplies the grid,
architecture, and scalar type separately. Historical `FrankenLOBSTERLinear` recipes
continue to replay using their original family identity.
"""
function construct_plus_recipe(; kwargs...)
    inputs = _construction_inputs(; kwargs...)
    return Integrations.construct_npd_plankton_plus_recipe(
        inputs.family; inputs.realization..., inputs.execution...
    )
end
construct_plus_recipe(formulation::Symbol; kwargs...) =
    construct_plus_recipe(; formulation, kwargs...)

"""
    construct(recipe::Construction.ModelRecipe; grid=nothing, arch=nothing,
              scalar_type=nothing) -> NPDPlankton

Replay a FrankenLOBSTER recipe into an OceanBioME-compatible plankton component.
The recipe family is checked against the explicitly selected model before construction.
Provide a `grid` when the recipe configures sinking tracers.
"""
function construct(
    recipe::Construction.ModelRecipe; grid=nothing, arch=nothing, scalar_type=nothing
)
    family = if recipe.family === :FrankenLOBSTERLinear
        FrankenLOBSTERFamily(:linear)
    else
        FrankenLOBSTERFamily()
    end
    _validate_grazing_overrides(recipe.parameter_overrides)
    return Integrations.construct_npd_plankton(family, recipe; grid, arch, scalar_type)
end
