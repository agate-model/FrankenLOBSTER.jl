using Agate.ModelFamilies: AbstractModelFamily
using Agate.Components: Plankton, Pool
using Agate.Processes:
    Growth,
    Light,
    Consumption,
    Mortality,
    Products,
    AbstractFactor,
    AbstractFormulation,
    ParameterRequirement,
    NutrientResponse,
    Monod,
    Parker1993,
    Temperature,
    Q10,
    PreferentialGrazing,
    LinearGrazing,
    HeterotrophicConsumption,
    LinearMortality,
    QuadraticMortality

import Agate.ModelFamilies: component_definitions, process_definitions, plankton_roles
import Agate.Construction: family_id
import Agate.Processes: authored_parameter_bindings, parameter_requirements, factor_value

struct FrankenLOBSTERFamily{Grazing} <: AbstractModelFamily
    partition_mortality::Bool
end
FrankenLOBSTERFamily{G}() where {G} = FrankenLOBSTERFamily{G}(false)
function FrankenLOBSTERFamily(grazing::Symbol = :saturating, parameters::NamedTuple = (;))
    grazing in (:saturating, :linear) ||
        throw(ArgumentError("grazing must be :saturating or :linear"))
    return FrankenLOBSTERFamily{grazing}(
        hasproperty(parameters, :mortality_particulate_fraction),
    )
end
family_id(::FrankenLOBSTERFamily{:saturating}) = :FrankenLOBSTER
family_id(::FrankenLOBSTERFamily{:linear}) = :FrankenLOBSTERLinear
plankton_roles(::FrankenLOBSTERFamily) =
    (phytoplankton = :P, zooplankton = :Z, bacterioplankton = :H)

const DEFAULT_SIZE_STRUCTURE = (
    phytoplankton = (P = (n = 2, min_esd = 0.6, max_esd = 1.2, spacing = :linear),),
    zooplankton = (Z = (n = 2, min_esd = 6.0, max_esd = 12.0, spacing = :linear),),
    bacterioplankton = (; H = [0.6]),
)

_nitrogen_plankton(size_structure) = Plankton(;
    states = (nitrogen = :nitrogen,),
    reference_state = :nitrogen,
    size_structure,
)

# NO3, NH4, and DOM are external material state; T is read as a physical driver.
# Waste pools are NPD exchange accumulators.
const FRANKENLOBSTER_COMPONENTS = (
    NO₃ = Pool(:nitrogen),
    NH₄ = Pool(:nitrogen),
    DOM = Pool(:nitrogen),
    solid_waste = Pool(:nitrogen),
    inorganic_waste = Pool(:nitrogen),
    dissolved_waste = Pool(:nitrogen),
    P = _nitrogen_plankton(DEFAULT_SIZE_STRUCTURE.phytoplankton.P),
    Z = _nitrogen_plankton(DEFAULT_SIZE_STRUCTURE.zooplankton.Z),
    H = _nitrogen_plankton(DEFAULT_SIZE_STRUCTURE.bacterioplankton.H),
)
component_definitions(::FrankenLOBSTERFamily) = FRANKENLOBSTER_COMPONENTS

_temperature_factor(axis, q10) = Temperature(
    Q10(axis);
    driver = :T,
    bindings = (; q10, reference_temperature = :reference_temperature),
)

const _P_GROWTH_FACTORS = (
    light = Light(
        Monod();
        driver = :PAR,
        bindings = (half_saturation = :light_half_saturation,),
    ),
    temperature = _temperature_factor(:plankton, :temperature_q10),
)
const _EXUDATE_PRODUCTS = Products(
    (dissolved = :dissolved_waste, inorganic = :inorganic_waste);
    fractions = (inorganic = :ammonium_fraction_of_exudate,),
)

function _p_growth(resource, response)
    return Growth(;
        plankton = :P,
        reference_resource = resource,
        bindings = (
            maximum_rate = :maximum_growth_rate,
            product_fraction = :phytoplankton_exudation_fraction,
        ),
        factors = merge(_P_GROWTH_FACTORS, (nutrients = response,)),
        products = _EXUDATE_PRODUCTS,
    )
end

_n_mortality(formulation, plankton, rate, q10) = Mortality(
    formulation;
    plankton,
    bindings = (; rate),
    factors = (temperature = _temperature_factor(:plankton, q10),),
    products = :solid_waste,
)

# Agate's Products fractions are scalar. Complementary factors let the two
# destinations share the same mortality law, rate and temperature response.
struct MortalityShare{Destination} <: AbstractFormulation end
struct MortalityPartition{F} <: AbstractFactor
    formulation::F
end
authored_parameter_bindings(::MortalityPartition) =
    (fraction = :mortality_particulate_fraction,)
parameter_requirements(::MortalityShare) =
    (ParameterRequirement(:fraction, (:plankton,); domain = :unit_interval),)
@inline factor_value(::MortalityShare{:solid_waste}, f) = f
@inline factor_value(::MortalityShare{:dissolved_waste}, f) = one(f) - f

function _partition_mortality(processes)
    routes = Pair{Symbol,Any}[]
    for (name, process) in pairs(processes)
        if process isa Mortality
            for destination in (:solid_waste, :dissolved_waste)
                partition = MortalityPartition(MortalityShare{destination}())
                push!(
                    routes,
                    Symbol(name, :_, destination) => Mortality(
                        process.formulation;
                        process.plankton,
                        process.bindings,
                        factors = (; process.factors..., partition),
                        products = destination,
                    ),
                )
            end
        else
            push!(routes, name => process)
        end
    end
    return (; routes...)
end

function _grazing(formulation, rate_bindings)
    return Consumption(
        formulation;
        consumers = :Z,
        resources = (:P, :H),
        bindings = merge(
            rate_bindings,
            (palatability = :palatability_matrix, assimilation = :assimilation_matrix),
        ),
        factors = (temperature = _temperature_factor(:consumer, :grazing_q10),),
        unassimilated_products = Products(
            (
                dissolved = :dissolved_waste,
                inorganic = :inorganic_waste,
                solid = :solid_waste,
            );
            fractions = (
                dissolved = :grazing_waste_dom_fraction,
                inorganic = :grazing_waste_ammonium_fraction,
            ),
        ),
    )
end

const FRANKENLOBSTER_PROCESSES = (
    nitrate_growth_P = _p_growth(
        :NO₃,
        NutrientResponse(
            Parker1993();
            resource = :NO₃,
            inhibitor = :NH₄,
            bindings = (
                half_saturation = :nitrate_half_saturation,
                inhibitor_half_saturation = :ammonia_half_saturation,
            ),
        ),
    ),
    ammonia_growth_P = _p_growth(
        :NH₄,
        NutrientResponse(
            Monod();
            resource = :NH₄,
            bindings = (half_saturation = :ammonia_half_saturation,),
        ),
    ),
    consumption_H_on_DOM = Consumption(
        HeterotrophicConsumption();
        consumers = :H,
        resources = :DOM,
        bindings = (
            maximum_rate = :bacterial_maximum_uptake_rate,
            half_saturation = :bacterial_dom_half_saturation,
            substrate_preference = :bacterial_substrate_preference,
            assimilation = :bacterial_assimilation,
        ),
        factors = (temperature = _temperature_factor(:consumer, :bacterial_uptake_q10),),
        unassimilated_products = :inorganic_waste,
    ),
    grazing_Z_on_living = _grazing(
        PreferentialGrazing(),
        (
            maximum_rate = :maximum_predation_rate,
            half_saturation = :grazing_half_saturation,
        ),
    ),
    mortality_P = _n_mortality(
        QuadraticMortality(),
        :P,
        :phytoplankton_mortality_rate,
        :phytoplankton_mortality_q10,
    ),
    linear_mortality_P = _n_mortality(
        LinearMortality(),
        :P,
        :phytoplankton_linear_mortality_rate,
        :phytoplankton_linear_mortality_q10,
    ),
    mortality_Z = _n_mortality(
        QuadraticMortality(),
        :Z,
        :zooplankton_mortality_rate,
        :zooplankton_mortality_q10,
    ),
    linear_mortality_Z = _n_mortality(
        LinearMortality(),
        :Z,
        :zooplankton_linear_mortality_rate,
        :zooplankton_linear_mortality_q10,
    ),
    mortality_H = _n_mortality(
        QuadraticMortality(),
        :H,
        :bacterioplankton_mortality_rate,
        :bacterioplankton_mortality_q10,
    ),
    linear_mortality_H = _n_mortality(
        LinearMortality(),
        :H,
        :bacterioplankton_linear_mortality_rate,
        :bacterioplankton_linear_mortality_q10,
    ),
)

const _PARTITIONED_PROCESSES = _partition_mortality(FRANKENLOBSTER_PROCESSES)
_base_processes(family::FrankenLOBSTERFamily) =
    family.partition_mortality ? _PARTITIONED_PROCESSES : FRANKENLOBSTER_PROCESSES

process_definitions(family::FrankenLOBSTERFamily{:saturating}) = _base_processes(family)
process_definitions(family::FrankenLOBSTERFamily{:linear}) = merge(
    _base_processes(family),
    (grazing_Z_on_living = _grazing(LinearGrazing(), (rate = :linear_grazing_rate,)),),
)
