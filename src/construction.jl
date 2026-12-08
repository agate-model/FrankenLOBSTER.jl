import Agate.Construction
import Agate.Integrations

function Integrations.npd_configuration(::FrankenLOBSTERFamily, _runtime)
    return (;
        nutrient_tracers=(:NO₃, :NH₄), consumed_detritus=(:DOM,), dependencies=(:T,),
    )
end

function _construction_inputs(;
    size_structure=DEFAULT_SIZE_STRUCTURE,
    grazing::Symbol=:saturating,
    parameters::NamedTuple=(;),
    settings::NamedTuple=(;),
    grid=nothing,
    arch=nothing,
    scalar_type=nothing,
    sinking_tracers=nothing,
    open_bottom::Bool=true,
)
    family = FrankenLOBSTERFamily(grazing)
    _validate_grazing_overrides(parameters)
    plankton_pfts = Construction.plankton_realization(family, size_structure)
    realization = (;
        plankton_pfts,
        parameter_overrides=parameters,
        setting_overrides=settings,
        sinking_tracers,
        open_bottom,
    )
    return (; family, realization, execution=(; grid, arch, scalar_type))
end

"""
    construct(; size_structure=DEFAULT_SIZE_STRUCTURE, grazing=:saturating,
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
  parameters must be positive.
- `settings=(;)`: model-level conversion-factor overrides. The defaults are
  `chlorophyll_ratio=1.31` and `carbon_ratio=6.56`.
- `grid=nothing`: Oceananigans grid; required when configuring `sinking_tracers`.
- `arch=nothing`, `scalar_type=nothing`: optional runtime architecture and scalar type.
- `sinking_tracers=nothing`, `open_bottom=true`: sinking configuration.

Pass the result as `plankton` to `LOBSTER(grid; plankton, ...)`.
"""
function construct(; kwargs...)
    inputs = _construction_inputs(; kwargs...)
    return Integrations.construct_npd_plankton(
        inputs.family; inputs.realization..., inputs.execution...
    )
end

"""
    construct_plus_recipe(; kwargs...) -> plankton, recipe

Construct FrankenLOBSTER with the same keywords as `construct` and return its
`ModelRecipe`.
The recipe records canonical PFT realization, biological parameter and model-setting
overrides, grazing formulation (via family identity), and sinking configuration.
Replay supplies the grid, architecture, and scalar type separately.
"""
function construct_plus_recipe(; kwargs...)
    inputs = _construction_inputs(; kwargs...)
    return Integrations.construct_npd_plankton_plus_recipe(
        inputs.family; inputs.realization..., inputs.execution...
    )
end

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
