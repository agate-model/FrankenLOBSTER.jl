using Oceananigans.Units: day

"""Fitted 2P/2Z/1H calibration model with exact mass-action grazing."""
const TOYMODEL_SIZE_STRUCTURE = (
    phytoplankton=(P=(n=2, min_esd=0.6, max_esd=1.2, spacing=:linear),),
    zooplankton=(Z=(n=2, min_esd=6.0, max_esd=12.0, spacing=:linear),),
    bacterioplankton=(H=(n=1, min_esd=0.6, max_esd=0.6, spacing=:linear),),
)

_default_size_structure(::FrankenLOBSTERFamily{:toymodel}) = TOYMODEL_SIZE_STRUCTURE
_default_open_bottom(::FrankenLOBSTERFamily{:toymodel}) = false

const TOYMODEL_COMPONENTS = _components(TOYMODEL_SIZE_STRUCTURE)
default_components(::FrankenLOBSTERFamily{:toymodel}) = TOYMODEL_COMPONENTS

const TOYMODEL_PROCESSES = _processes(_grazing(LinearGrazing(), (rate=:linear_grazing_rate,)))
default_processes(::FrankenLOBSTERFamily{:toymodel}) = TOYMODEL_PROCESSES

# Independent historical calibration defaults; P₂ and rate parameters remain overridable.
const TOYMODEL_PARAMETER_VALUES = (
    growth=(1.2066 / day, 0.28, -0.10),  # low/high volume exponents
    nitrate_affinity=(0.028154, 0.65, 0.27),
    ammonia_half_saturation=1e12,
    bacterial_uptake=(1.836 / day, 0.28),
    bacterial_affinity=(0.04284, 0.65),
    grazing=(15.9 / day, -0.16),  # volume exponent
    nitrate_ammonia_inhibition=0.0,
    light_half_saturation=55.0,
    temperature_q10=[1.88, 1.0],
    reference_temperature=20.0,
    phytoplankton_exudation_fraction=0.0,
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
    zooplankton_excretion_fraction=0.0,
    ammonium_fraction_of_zooplankton_excretion=0.5,
    optimum_predator_prey_ratio=10.0,
    specificity=0.3,
)

parameter_definitions(::FrankenLOBSTERFamily{:toymodel}) = _parameter_specs(
    TOYMODEL_PARAMETER_VALUES;
    grazing_parameters=(
        linear_grazing_rate=_grazing_rate_parameter(TOYMODEL_PARAMETER_VALUES.grazing),
    ),
    # Rows Z₁,Z₂; columns P₁,P₂,H₁.
    palatability=Parameter([1.0 0.0 1.0; 0.0 1.0 0.0]),
)

setting_definitions(::FrankenLOBSTERFamily{:toymodel}) = (
    chlorophyll_ratio=ModelSetting(1.31; domain=:nonnegative),
    carbon_ratio=ModelSetting(6.56; domain=:positive),
)
