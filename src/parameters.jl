import Agate.Parameters:
    parameter_definitions, Parameter, ConstructionParameter, DerivedDefault,
    DiameterIndexedVectorDefault, BroadcastConsumerAcrossResources
import Agate.ModelFamilies: ModelSetting, setting_definitions

using Agate.Library.Allometry: AllometricParam, PowerLaw, SplitPowerLaw
using Agate.Parameters: AllometricPalatability

setting_definitions(::FrankenLOBSTERFamily) = (
    chlorophyll_ratio=ModelSetting(1.31; domain=:nonnegative),
    carbon_ratio=ModelSetting(6.56; domain=:positive),
)

"""LOBSTER3-like defaults expressed through Agate size-trait machinery."""
function parameter_definitions(::FrankenLOBSTERFamily)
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

    return (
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
        phytoplankton_mortality_dissolved_fraction=Parameter(0.0),
        phytoplankton_linear_mortality_rate=Parameter(0.0),
        phytoplankton_linear_mortality_q10=Parameter(1.0),
        zooplankton_excretion_rate=Parameter(5.8e-7),
        ammonium_fraction_of_zooplankton_excretion=Parameter(0.5),
        zooplankton_mortality_rate=Parameter(2.31e-6),
        zooplankton_mortality_q10=Parameter(1.0),
        zooplankton_mortality_dissolved_fraction=Parameter(0.0),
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
        bacterioplankton_mortality_dissolved_fraction=Parameter(0.0),
        bacterioplankton_linear_mortality_rate=Parameter(0.0),
        bacterioplankton_linear_mortality_q10=Parameter(1.0),
        maximum_predation_rate=Parameter(diameter_default(law(15.9 / day, -0.16))),
        grazing_q10=Parameter(1.0),
        grazing_dissolved_fraction=Parameter(0.0),
        grazing_half_saturation=Parameter(1.0),
        palatability_matrix=Parameter(DerivedDefault(
            AllometricPalatability(); deps=(:optimum_predator_prey_ratio, :specificity)
        )),
        assimilation_matrix=Parameter(0.7),
        optimum_predator_prey_ratio=ConstructionParameter(
            diameter_default(10.0); axes=:plankton
        ),
        specificity=ConstructionParameter(diameter_default(0.3); axes=:plankton),
        bacterial_dom_affinity_trait=ConstructionParameter(
            diameter_default(bacterial_affinity); axes=:plankton
        ),
    )
end
