import Agate.Parameters:
    parameter_definitions, Parameter, ConstructionParameter, DerivedDefault,
    DiameterIndexedVectorDefault, BroadcastConsumerAcrossResources, derive_default
import Agate.ModelFamilies: ModelSetting, setting_definitions

using Agate.Library.Allometry: AllometricParam, PowerLaw, SplitPowerLaw
using Agate.Parameters: AllometricPalatability
using Agate.Components: component_entities

const _GRAZING_TRAITS = (
    :zooplankton_assimilation, :zooplankton_excretion_fraction,
    :ammonium_fraction_of_zooplankton_excretion,
)
const _DERIVED_GRAZING_PARAMETERS = (
    :assimilation_matrix, :grazing_waste_dom_fraction, :grazing_waste_ammonium_fraction,
)

@inline function _check_grazing_fraction(name, value)
    value isa Real && !(value isa Bool) && isfinite(value) && 0 <= value <= 1 ||
        throw(ArgumentError("$name must be a finite scalar in [0, 1]"))
    return nothing
end

function _validate_grazing_overrides(parameters)
    for name in _DERIVED_GRAZING_PARAMETERS
        hasproperty(parameters, name) && throw(ArgumentError(
            "$name is derived; specify zooplankton_assimilation, " *
            "zooplankton_excretion_fraction and ammonium_fraction_of_zooplankton_excretion instead",
        ))
    end
    for name in _GRAZING_TRAITS
        hasproperty(parameters, name) && _check_grazing_fraction(name, getproperty(parameters, name))
    end
    return nothing
end

# Physical assimilation y, metabolic release e, NH4 share a. Agate partitions
# the unretained stream, so its weights are normalized by total unretained N.
@inline function _grazing_weights(y, e, a)
    _check_grazing_fraction(:zooplankton_assimilation, y)
    _check_grazing_fraction(:zooplankton_excretion_fraction, e)
    _check_grazing_fraction(:ammonium_fraction_of_zooplankton_excretion, a)
    release = y * e
    eta = y * (one(y) - e)
    waste = (one(y) - y) + release
    if iszero(waste) || eta == one(eta)
        return (; eta, dom=zero(y), ammonium=zero(y))
    end
    q = release / waste
    ammonium = q * a
    # Compute the other share by subtraction to avoid a sum above one from roundoff.
    dom = min(q - ammonium, one(q) - ammonium)
    return (; eta, dom, ammonium)
end

struct GrazingAllocation{Destination} end

@inline _grazing_weights(p::NamedTuple) = _grazing_weights(
    p.zooplankton_assimilation, p.zooplankton_excretion_fraction,
    p.ammonium_fraction_of_zooplankton_excretion,
)

function derive_default(::GrazingAllocation{:eta}, _owner, layout, p::NamedTuple)
    eta = _grazing_weights(p).eta
    nconsumers = length(component_entities(layout, :Z))
    nresources = length(component_entities(layout, :P)) + length(component_entities(layout, :H))
    return fill(eta, nconsumers, nresources)
end

function derive_default(::GrazingAllocation{Destination}, _owner, layout, p::NamedTuple) where {Destination}
    return getproperty(_grazing_weights(p), Destination)
end

"""Turn formulation-owned numerical defaults into Agate parameter definitions."""
function _parameter_specs(values; grazing_parameters, palatability)
    day = 86400
    law(prefactor, exponent) = AllometricParam(PowerLaw(); prefactor, exponent)
    split_law(prefactor, small_exponent, large_exponent) = AllometricParam(
        SplitPowerLaw(); prefactor, breakpoint=3.0, small_exponent, large_exponent,
    )
    diameter_default(value) = DiameterIndexedVectorDefault(value; default=0)

    # FrankenLOBSTER combines size-dependent traits with Monod light and LOBSTER nutrient responses.
    # Continuous Follett/Blackledge growth scaling, with K_N proportional to growth * V^0.37.
    maximum_growth = split_law(values.growth[1] / day, values.growth[2], values.growth[3])
    nitrate_affinity = split_law(values.nitrate_affinity...)
    ammonia_half_saturation = values.ammonia_half_saturation isa Tuple ?
        diameter_default(split_law(values.ammonia_half_saturation...)) :
        values.ammonia_half_saturation
    bacterial_uptake = law(values.bacterial_uptake[1] / day, values.bacterial_uptake[2])
    bacterial_affinity = law(values.bacterial_affinity...)

    return (;
        maximum_growth_rate=Parameter(diameter_default(maximum_growth)),
        nitrate_half_saturation=Parameter(diameter_default(nitrate_affinity)),
        ammonia_half_saturation=Parameter(ammonia_half_saturation),
        nitrate_ammonia_inhibition=Parameter(values.nitrate_ammonia_inhibition),
        light_half_saturation=Parameter(values.light_half_saturation),
        temperature_q10=Parameter(values.temperature_q10 isa AbstractArray ?
            copy(values.temperature_q10) : values.temperature_q10),
        reference_temperature=Parameter(values.reference_temperature),
        phytoplankton_exudation_fraction=Parameter(values.phytoplankton_exudation_fraction),
        ammonium_fraction_of_exudate=Parameter(values.ammonium_fraction_of_exudate),
        phytoplankton_mortality_rate=Parameter(values.phytoplankton_mortality_rate),
        phytoplankton_mortality_q10=Parameter(values.phytoplankton_mortality_q10),
        phytoplankton_linear_mortality_rate=Parameter(values.phytoplankton_linear_mortality_rate),
        phytoplankton_linear_mortality_q10=Parameter(values.phytoplankton_linear_mortality_q10),
        zooplankton_mortality_rate=Parameter(values.zooplankton_mortality_rate),
        zooplankton_mortality_q10=Parameter(values.zooplankton_mortality_q10),
        zooplankton_linear_mortality_rate=Parameter(values.zooplankton_linear_mortality_rate),
        zooplankton_linear_mortality_q10=Parameter(values.zooplankton_linear_mortality_q10),
        bacterial_maximum_uptake_rate=Parameter(diameter_default(bacterial_uptake)),
        bacterial_uptake_q10=Parameter(values.bacterial_uptake_q10),
        bacterial_dom_half_saturation=Parameter(DerivedDefault(
            BroadcastConsumerAcrossResources(); deps=(:bacterial_dom_affinity_trait,)
        )),
        bacterial_substrate_preference=Parameter(values.bacterial_substrate_preference),
        bacterial_assimilation=Parameter(values.bacterial_assimilation),
        bacterioplankton_mortality_rate=Parameter(values.bacterioplankton_mortality_rate),
        bacterioplankton_mortality_q10=Parameter(values.bacterioplankton_mortality_q10),
        bacterioplankton_linear_mortality_rate=Parameter(values.bacterioplankton_linear_mortality_rate),
        bacterioplankton_linear_mortality_q10=Parameter(values.bacterioplankton_linear_mortality_q10),
        grazing_parameters...,
        grazing_q10=Parameter(values.grazing_q10),
        palatability_matrix=palatability,
        zooplankton_assimilation=ConstructionParameter(values.zooplankton_assimilation),
        zooplankton_excretion_fraction=ConstructionParameter(values.zooplankton_excretion_fraction),
        ammonium_fraction_of_zooplankton_excretion=ConstructionParameter(values.ammonium_fraction_of_zooplankton_excretion),
        assimilation_matrix=Parameter(DerivedDefault(
            GrazingAllocation{:eta}(); deps=_GRAZING_TRAITS,
        )),
        grazing_waste_dom_fraction=Parameter(DerivedDefault(
            GrazingAllocation{:dom}(); deps=_GRAZING_TRAITS,
        )),
        grazing_waste_ammonium_fraction=Parameter(DerivedDefault(
            GrazingAllocation{:ammonium}(); deps=_GRAZING_TRAITS,
        )),
        optimum_predator_prey_ratio=ConstructionParameter(
            diameter_default(values.optimum_predator_prey_ratio); axes=:plankton
        ),
        specificity=ConstructionParameter(diameter_default(values.specificity); axes=:plankton),
        bacterial_dom_affinity_trait=ConstructionParameter(
            diameter_default(bacterial_affinity); axes=:plankton
        ),
    )
end

_grazing_rate_parameter(grazing) = Parameter(DiameterIndexedVectorDefault(
    AllometricParam(PowerLaw(); prefactor=grazing[1] / 86400, exponent=grazing[2]); default=0,
))
