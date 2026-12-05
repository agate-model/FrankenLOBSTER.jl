using Oceananigans.Units: day

"""Full FrankenLOBSTER formulation with preferential saturating grazing."""
const DEFAULT_SIZE_STRUCTURE = (
    phytoplankton=(P=(n=2, min_esd=0.6, max_esd=1.2, spacing=:linear),),
    zooplankton=(Z=(n=2, min_esd=6.0, max_esd=12.0, spacing=:linear),),
    bacterioplankton=(H=(n=1, min_esd=0.6, max_esd=0.6, spacing=:linear),),
)

_default_size_structure(::FrankenLOBSTERFamily{:default}) = DEFAULT_SIZE_STRUCTURE
_default_open_bottom(::FrankenLOBSTERFamily{:default}) = true

const DEFAULT_COMPONENTS = _components(DEFAULT_SIZE_STRUCTURE)
default_components(::FrankenLOBSTERFamily{:default}) = DEFAULT_COMPONENTS

const DEFAULT_PROCESSES = _processes(_grazing(PreferentialGrazing(), (
    maximum_rate=:maximum_predation_rate, half_saturation=:grazing_half_saturation,
)))
default_processes(::FrankenLOBSTERFamily{:default}) = DEFAULT_PROCESSES

# Independent scientific defaults: changing this formulation does not alter the other.
const DEFAULT_PARAMETER_VALUES = (
    growth=(1.2066 / day, 0.28, -0.10),  # low/high volume exponents
    nitrate_affinity=(0.028154, 0.65, 0.27),
    ammonia_half_saturation=(0.5 * 0.028154, 0.65, 0.27),
    bacterial_uptake=(1.836 / day, 0.28),
    bacterial_affinity=(0.04284, 0.65),
    grazing=(15.9 / day, -0.16),  # volume exponent
    grazing_half_saturation=1.0,
    nitrate_ammonia_inhibition=3.0,
    light_half_saturation=33.0,
    temperature_q10=1.88,
    reference_temperature=20.0,
    phytoplankton_exudation_fraction=0.05,
    ammonium_fraction_of_exudate=0.75,
    phytoplankton_mortality_rate=5.8e-7,
    phytoplankton_mortality_q10=1.0,
    phytoplankton_linear_mortality_rate=0.0,
    phytoplankton_linear_mortality_q10=1.0,
    zooplankton_mortality_rate=2.31e-6,
    zooplankton_mortality_q10=1.0,
    zooplankton_linear_mortality_rate=0.0,
    zooplankton_linear_mortality_q10=1.0,
    bacterial_uptake_q10=1.0,
    bacterial_substrate_preference=1.0,
    bacterial_assimilation=0.1,
    bacterioplankton_mortality_rate=5.8e-7,
    bacterioplankton_mortality_q10=1.0,
    bacterioplankton_linear_mortality_rate=0.0,
    bacterioplankton_linear_mortality_q10=1.0,
    grazing_q10=1.0,
    zooplankton_assimilation=0.7,
    zooplankton_excretion_fraction=0.10,
    ammonium_fraction_of_zooplankton_excretion=0.5,
    optimum_predator_prey_ratio=10.0,
    specificity=0.3,
)

parameter_definitions(::FrankenLOBSTERFamily{:default}) = _parameter_specs(
    DEFAULT_PARAMETER_VALUES;
    grazing_parameters=(
        maximum_predation_rate=_grazing_rate_parameter(DEFAULT_PARAMETER_VALUES.grazing),
        grazing_half_saturation=Parameter(DEFAULT_PARAMETER_VALUES.grazing_half_saturation),
    ),
    palatability=Parameter(DerivedDefault(
        AllometricPalatability(); deps=(:optimum_predator_prey_ratio, :specificity),
    )),
    palatability_traits=(
        optimum_predator_prey_ratio=ConstructionParameter(
            DiameterIndexedVectorDefault(DEFAULT_PARAMETER_VALUES.optimum_predator_prey_ratio; default=0);
            axes=:plankton,
        ),
        specificity=ConstructionParameter(
            DiameterIndexedVectorDefault(DEFAULT_PARAMETER_VALUES.specificity; default=0);
            axes=:plankton,
        ),
    ),
)

setting_definitions(::FrankenLOBSTERFamily{:default}) = (
    chlorophyll_ratio=ModelSetting(1.31; domain=:nonnegative),
    carbon_ratio=ModelSetting(6.56; domain=:positive),
)
