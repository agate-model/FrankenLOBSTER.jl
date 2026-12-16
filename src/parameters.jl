import Agate.Parameters:
    parameter_definitions,
    Parameter,
    ConstructionParameter,
    DerivedDefault,
    DiameterIndexedVectorDefault,
    BroadcastConsumerAcrossResources,
    derive_default,
    prepare_default
import Agate.ModelFamilies: ModelSetting, setting_definitions

using Agate.Library.Allometry: AllometricParam, PowerLaw, SplitPowerLaw
import Agate.Library.Allometry:
    allometric_relationship_identifier, allometric_relationship_from_identifier
using Agate.Parameters: AllometricPalatability
using Agate.Components: component_entities

struct DarwinMortalityPartition end

function (::DarwinMortalityPartition)(coeffs, diameter)
    f = coeffs.intercept + coeffs.slope * log10(diameter)
    return clamp(f, zero(f), one(f))
end

allometric_relationship_identifier(::DarwinMortalityPartition) =
    :frankenlobster_darwin_mortality
allometric_relationship_from_identifier(::Val{:frankenlobster_darwin_mortality}) =
    DarwinMortalityPartition()

"""
    darwin_mortality_partition()

Use as `mortality_particulate_fraction` to approximate Darwin's EXPORTFRACMORT
and EXPORTFRACMORT2 from the dying plankton's equivalent spherical diameter
in µm. Outside the reference range (0.419–1636 µm), extrapolate in log diameter
and bound the particulate fraction to [0, 1]. The remainder enters DOM.
"""
darwin_mortality_partition() =
    AllometricParam(DarwinMortalityPartition(); intercept = 0.0877674, slope = 0.183041)

setting_definitions(::FrankenLOBSTERFamily) = (
    chlorophyll_ratio = ModelSetting(1.31; domain = :nonnegative),
    carbon_ratio = ModelSetting(6.56; domain = :positive),
)

const _GRAZING_TRAITS = (
    :zooplankton_assimilation,
    :zooplankton_excretion_fraction,
    :ammonium_fraction_of_zooplankton_excretion,
)
const _DERIVED_GRAZING_PARAMETERS =
    (:assimilation_matrix, :grazing_waste_dom_fraction, :grazing_waste_ammonium_fraction)

@inline function _check_grazing_fraction(name, value)
    value isa Real && !(value isa Bool) && isfinite(value) && 0 <= value <= 1 ||
        throw(ArgumentError("$name must be a finite scalar in [0, 1]"))
    return nothing
end

function _validate_grazing_overrides(parameters)
    for name in _DERIVED_GRAZING_PARAMETERS
        hasproperty(parameters, name) && throw(
            ArgumentError(
                "$name is derived; specify zooplankton_assimilation, " *
                "zooplankton_excretion_fraction and ammonium_fraction_of_zooplankton_excretion instead",
            ),
        )
    end
    for name in _GRAZING_TRAITS
        hasproperty(parameters, name) &&
            _check_grazing_fraction(name, getproperty(parameters, name))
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
        return (; eta, dom = zero(y), ammonium = zero(y))
    end
    q = release / waste
    ammonium = q * a
    # Compute the other share by subtraction to avoid a sum above one from roundoff.
    dom = min(q - ammonium, one(q) - ammonium)
    return (; eta, dom, ammonium)
end

struct GrazingAllocation{Destination} end

@inline _grazing_weights(p::NamedTuple) = _grazing_weights(
    p.zooplankton_assimilation,
    p.zooplankton_excretion_fraction,
    p.ammonium_fraction_of_zooplankton_excretion,
)

# Resolve structural dimensions at construction; the numerical kernels retain
# only the dimensions needed to realize the grazing parameters.
function _grazing_kernel(::GrazingAllocation{:eta}, layout)
    nconsumers = length(component_entities(layout, :Z))
    nresources =
        length(component_entities(layout, :P)) + length(component_entities(layout, :H))
    return p -> fill(_grazing_weights(p).eta, nconsumers, nresources)
end

_grazing_kernel(::GrazingAllocation{Destination}, _layout) where {Destination} =
    p -> getproperty(_grazing_weights(p), Destination)

function derive_default(allocation::GrazingAllocation, _owner, layout, p::NamedTuple)
    return _grazing_kernel(allocation, layout)(p)
end

function prepare_default(allocation::GrazingAllocation, _owner, layout, _parameter)
    return _grazing_kernel(allocation, layout)
end

"""LOBSTER3-like defaults expressed through Agate size-trait machinery."""
function parameter_definitions(family::FrankenLOBSTERFamily)
    day = 86400
    law(prefactor, exponent) = AllometricParam(PowerLaw(); prefactor, exponent)
    split_law(prefactor, small_exponent, large_exponent) = AllometricParam(
        SplitPowerLaw();
        prefactor,
        breakpoint = 3.0,
        small_exponent,
        large_exponent,
    )
    diameter_default(value) = DiameterIndexedVectorDefault(value; default = 0)

    # FrankenLOBSTER combines size-dependent traits with Monod light and Parker (1993) nitrogen uptake.
    # Continuous Follett/Blackledge growth scaling, with K_N proportional to growth * V^0.37.
    maximum_growth = split_law(1.2066 / day, 0.28, -0.10)
    nitrate_affinity = split_law(0.028154, 0.65, 0.27)
    ammonia_affinity = split_law(0.5 * 0.028154, 0.65, 0.27)
    bacterial_uptake = law(1.836 / day, 0.28)
    bacterial_affinity = law(0.04284, 0.65)

    grazing_rate = Parameter(diameter_default(law(15.9 / day, -0.16)))
    grazing_parameters = if family isa FrankenLOBSTERFamily{:linear}
        (linear_grazing_rate = grazing_rate,)
    else
        (maximum_predation_rate = grazing_rate, grazing_half_saturation = Parameter(1.0))
    end

    mortality_parameters = if family.partition_mortality
        (
            mortality_particulate_fraction = Parameter(
                DiameterIndexedVectorDefault(1.0; default = 1.0),
            ),
        )
    else
        (;)
    end

    return (;
        maximum_growth_rate = Parameter(diameter_default(maximum_growth)),
        nitrate_half_saturation = Parameter(diameter_default(nitrate_affinity)),
        ammonia_half_saturation = Parameter(diameter_default(ammonia_affinity)),
        light_half_saturation = Parameter(33.0),
        temperature_q10 = Parameter(1.88),
        reference_temperature = Parameter(20.0),
        phytoplankton_exudation_fraction = Parameter(0.05),
        ammonium_fraction_of_exudate = Parameter(0.75),
        mortality_parameters...,
        phytoplankton_mortality_rate = Parameter(5.8e-7),
        phytoplankton_mortality_q10 = Parameter(1.0),
        phytoplankton_linear_mortality_rate = Parameter(0.0),
        phytoplankton_linear_mortality_q10 = Parameter(1.0),
        zooplankton_mortality_rate = Parameter(2.31e-6),
        zooplankton_mortality_q10 = Parameter(1.0),
        zooplankton_linear_mortality_rate = Parameter(0.0),
        zooplankton_linear_mortality_q10 = Parameter(1.0),
        bacterial_maximum_uptake_rate = Parameter(diameter_default(bacterial_uptake)),
        bacterial_uptake_q10 = Parameter(1.0),
        bacterial_dom_half_saturation = Parameter(
            DerivedDefault(
                BroadcastConsumerAcrossResources();
                deps = (:bacterial_dom_affinity_trait,),
            ),
        ),
        bacterial_substrate_preference = Parameter(1.0),
        bacterial_assimilation = Parameter(0.1),
        bacterioplankton_mortality_rate = Parameter(5.8e-7),
        bacterioplankton_mortality_q10 = Parameter(1.0),
        bacterioplankton_linear_mortality_rate = Parameter(0.0),
        bacterioplankton_linear_mortality_q10 = Parameter(1.0),
        grazing_parameters...,
        grazing_q10 = Parameter(1.0),
        palatability_matrix = Parameter(
            DerivedDefault(
                AllometricPalatability();
                deps = (:optimum_predator_prey_ratio, :specificity),
            ),
        ),
        zooplankton_assimilation = ConstructionParameter(0.7),
        zooplankton_excretion_fraction = ConstructionParameter(0.10),
        ammonium_fraction_of_zooplankton_excretion = ConstructionParameter(0.5),
        assimilation_matrix = Parameter(
            DerivedDefault(GrazingAllocation{:eta}(); deps = _GRAZING_TRAITS),
        ),
        grazing_waste_dom_fraction = Parameter(
            DerivedDefault(GrazingAllocation{:dom}(); deps = _GRAZING_TRAITS),
        ),
        grazing_waste_ammonium_fraction = Parameter(
            DerivedDefault(GrazingAllocation{:ammonium}(); deps = _GRAZING_TRAITS),
        ),
        optimum_predator_prey_ratio = ConstructionParameter(
            diameter_default(10.0);
            axes = :plankton,
        ),
        specificity = ConstructionParameter(diameter_default(0.3); axes = :plankton),
        bacterial_dom_affinity_trait = ConstructionParameter(
            diameter_default(bacterial_affinity);
            axes = :plankton,
        ),
    )
end
