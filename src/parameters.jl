import Agate.Parameters:
    parameter_definitions, Parameter, ConstructionParameter, DerivedDefault,
    DiameterIndexedVectorDefault, BroadcastConsumerAcrossResources, derive_default
import Agate.ModelFamilies: ModelSetting, setting_definitions

using Agate.Library.Allometry: AllometricParam, PowerLaw, SplitPowerLaw
using Agate.Parameters: AllometricPalatability
using Agate.Components: component_entities

setting_definitions(::FrankenLOBSTERFamily) = (
    chlorophyll_ratio=ModelSetting(1.31; domain=:nonnegative),
    carbon_ratio=ModelSetting(6.56; domain=:positive),
)
# Scientific starting values from the 2P/2Z/1H mass-action Blackledge calibration.
# P₂ size, physiological rates and all settings remain explicitly overridable.
_formulation_parameters(::FrankenLOBSTERFamily) = (;)
_formulation_parameters(::FrankenLOBSTERFamily{:toymodel}) = (
    light_half_saturation=Parameter(55.0),
    ammonia_half_saturation=Parameter(1e12),
    nitrate_ammonia_inhibition=Parameter(0.0),
    temperature_q10=Parameter([1.88, 1.0]),
    phytoplankton_exudation_fraction=Parameter(0.0),
    zooplankton_excretion_fraction=ConstructionParameter(0.0),
    # Rows Z₁,Z₂; columns P₁,P₂,H₁. Exact prescribed calibration food web.
    palatability_matrix=Parameter([1.0 0.0 1.0; 0.0 1.0 0.0]),
)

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

"""LOBSTER3-like defaults expressed through Agate size-trait machinery."""
function parameter_definitions(family::FrankenLOBSTERFamily)
    day = 86400
    law(prefactor, exponent) = AllometricParam(PowerLaw(); prefactor, exponent)
    split_law(prefactor, small_exponent, large_exponent) = AllometricParam(
        SplitPowerLaw(); prefactor, breakpoint=3.0, small_exponent, large_exponent,
    )
    diameter_default(value) = DiameterIndexedVectorDefault(value; default=0)

    # FrankenLOBSTER combines size-dependent traits with Monod light and LOBSTER nutrient responses.
    # Continuous Follett/Blackledge growth scaling, with K_N proportional to growth * V^0.37.
    maximum_growth = split_law(1.2066 / day, 0.28, -0.10)
    nitrate_affinity = split_law(0.028154, 0.65, 0.27)
    ammonia_affinity = split_law(0.5 * 0.028154, 0.65, 0.27)
    bacterial_uptake = law(1.836 / day, 0.28)
    bacterial_affinity = law(0.04284, 0.65)

    grazing_rate = Parameter(diameter_default(law(15.9 / day, -0.16)))
    grazing_parameters = if family isa Union{
        FrankenLOBSTERFamily{:linear}, FrankenLOBSTERFamily{:toymodel}
    }
        (linear_grazing_rate=grazing_rate,)
    else
        (maximum_predation_rate=grazing_rate, grazing_half_saturation=Parameter(1.0))
    end

    return merge((;
        maximum_growth_rate=Parameter(diameter_default(maximum_growth)),
        nitrate_half_saturation=Parameter(diameter_default(nitrate_affinity)),
        ammonia_half_saturation=Parameter(diameter_default(ammonia_affinity)),
        nitrate_ammonia_inhibition=Parameter(3.0),
        light_half_saturation=Parameter(33.0),
        temperature_q10=Parameter(1.88),
        reference_temperature=Parameter(20.0),
        phytoplankton_exudation_fraction=Parameter(0.05),
        ammonium_fraction_of_exudate=Parameter(0.75),
        phytoplankton_mortality_rate=Parameter(5.8e-7),
        phytoplankton_mortality_q10=Parameter(1.0),
        phytoplankton_linear_mortality_rate=Parameter(0.0),
        phytoplankton_linear_mortality_q10=Parameter(1.0),
        zooplankton_mortality_rate=Parameter(2.31e-6),
        zooplankton_mortality_q10=Parameter(1.0),
        zooplankton_linear_mortality_rate=Parameter(0.0),
        zooplankton_linear_mortality_q10=Parameter(1.0),
        bacterial_maximum_uptake_rate=Parameter(diameter_default(bacterial_uptake)),
        bacterial_uptake_q10=Parameter(1.0),
        bacterial_dom_half_saturation=Parameter(DerivedDefault(
            BroadcastConsumerAcrossResources(); deps=(:bacterial_dom_affinity_trait,)
        )),
        bacterial_substrate_preference=Parameter(1.0),
        bacterial_assimilation=Parameter(0.1),
        bacterioplankton_mortality_rate=Parameter(5.8e-7),
        bacterioplankton_mortality_q10=Parameter(1.0),
        bacterioplankton_linear_mortality_rate=Parameter(0.0),
        bacterioplankton_linear_mortality_q10=Parameter(1.0),
        grazing_parameters...,
        grazing_q10=Parameter(1.0),
        palatability_matrix=Parameter(DerivedDefault(
            AllometricPalatability(); deps=(:optimum_predator_prey_ratio, :specificity)
        )),
        zooplankton_assimilation=ConstructionParameter(0.7),
        zooplankton_excretion_fraction=ConstructionParameter(0.10),
        ammonium_fraction_of_zooplankton_excretion=ConstructionParameter(0.5),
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
            diameter_default(10.0); axes=:plankton
        ),
        specificity=ConstructionParameter(diameter_default(0.3); axes=:plankton),
        bacterial_dom_affinity_trait=ConstructionParameter(
            diameter_default(bacterial_affinity); axes=:plankton
        ),
    ), _formulation_parameters(family))
end
