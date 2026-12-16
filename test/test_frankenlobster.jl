using Agate.Library.Allometry: resolve_param
using Agate.Diagnostics: biogeochemical_diagnostics, MortalityLoss
using Oceananigans.Architectures: CPU
using Oceananigans.Grids: RectilinearGrid
using Oceananigans.Fields: ConstantField
using Oceananigans.Biogeochemistry: required_biogeochemical_tracers
using OceanBioME: PrescribedPhotosyntheticallyActiveRadiation
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels:
    Nutrients, NitrateAmmonia

@testset "FrankenLOBSTER defaults" begin
    plankton = FrankenLOBSTER.construct_plankton()
    @test required_biogeochemical_tracers(plankton) == (:P_1, :P_2, :Z_1, :Z_2, :H_1)
    p = plankton.runtime.parameters
    V = (π / 6) .* [0.6, 1.2].^3
    @test p.maximum_growth_rate .* 86400 ≈ 1.2066 .* V.^0.28
    @test p.nitrate_half_saturation ≈ 0.028154 .* V.^0.65
    @test p.ammonia_half_saturation ≈ p.nitrate_half_saturation ./ 2
    @test p.assimilation_matrix ≈ fill(0.63, 2, 3)

    # A single P_1 in the dark sends all mortality to particles by default.
    state = map(t -> Float64(t === :P_1), required_biogeochemical_tracers(plankton.runtime))
    args = (0.0, 0.0, 0.0, 0.0, state..., 0.0, 20.0)
    @test plankton.runtime(Val(:solid_waste), args...) ≈ 5.8e-7
    @test iszero(plankton.runtime(Val(:dissolved_waste), args...))
end

@testset "FrankenLOBSTER allocations" begin
    for (y, e, a) in ((0.65, 0.2, 0.3), (1.0, 0.0, 0.5), (0.0, 0.2, 0.3))
        (; eta, dom, ammonium) = FrankenLOBSTER._grazing_weights(y, e, a)
        waste = 1 - eta
        @test [eta, waste * dom, waste * ammonium, waste * (1 - dom - ammonium)] ≈
              [y * (1 - e), y * e * (1 - a), y * e * a, 1 - y]
    end
    @test_throws ArgumentError FrankenLOBSTER._grazing_weights(1.1, 0.1, 0.5)
    law = FrankenLOBSTER.darwin_mortality_partition()
    @test resolve_param(Float64, law, 10.0) ≈ 0.2708084
    @test resolve_param(Float64, law, 0.1) == 0
    @test resolve_param(Float64, law, 1e6) == 1
end

_cell(x) = fill(x, 1, 1, 1)
function _fields(; NO₃=0.0, NH₄=0.0, T=20.0, DOM=0.0, sPOM=0.0, bPOM=0.0,
                 P_1=0.0, P_2=0.0, Z_1=0.0, Z_2=0.0, H_1=0.0)
    return map(_cell, (; NO₃, NH₄, T, DOM, sPOM, bPOM, P_1, P_2, Z_1, Z_2, H_1))
end

@testset "FrankenLOBSTER coupled recipe and nitrogen fluxes" begin
    grid = RectilinearGrid(CPU(); size=(1, 1, 1), extent=(1, 1, 1))
    parameters = (
        maximum_growth_rate=1.0, nitrate_half_saturation=1.0, ammonia_half_saturation=2.0,
        phytoplankton_linear_mortality_rate=0.1, phytoplankton_mortality_rate=(P_1=0.01, P_2=0.02),
        zooplankton_linear_mortality_rate=0.2, zooplankton_mortality_rate=0.03,
        bacterioplankton_linear_mortality_rate=0.3, bacterioplankton_mortality_rate=0.04,
        mortality_particulate_fraction=FrankenLOBSTER.darwin_mortality_partition(),
    )
    original, recipe = FrankenLOBSTER.construct_plus_recipe(;
        grid, parameters, grazing=:linear, open_bottom=false,
        detritus_parameters=(particulate_waste_partitioning=(0.25, 0.75), sinking_speeds=(0.0, 0.0)),
    )
    components = mktemp() do path, io
        close(io)
        FrankenLOBSTER.export_recipe(path, recipe)
        FrankenLOBSTER.construct(FrankenLOBSTER.import_recipe(path); grid)
    end
    @test components.plankton.runtime.parameters == original.plankton.runtime.parameters
    bgc = LOBSTER(
        grid; components..., open_bottom=false,
        nutrients=Nutrients(; nitrogen=NitrateAmmonia(; nitrification_rate=0.0)),
        light_attenuation=PrescribedPhotosyntheticallyActiveRadiation(ConstantField(33.0)),
    ).underlying_biogeochemistry
    tracers = (:P_1, :P_2, :Z_1, :Z_2, :H_1, :NO₃, :NH₄, :DOM, :sPOM, :bPOM)
    aux = (PAR=_cell(33.0),)
    fluxes(state) = [bgc(1, 1, 1, grid, Val(t), (; time=0.0), state, aux) for t in tracers]

    # Separate predators and prey to isolate both mortality terms without grazing.
    fractions = 0.0877674 .+ 0.183041 .* log10.([0.6, 1.2, 6.0, 12.0, 0.6])
    for (state, losses) in (
        (_fields(; P_1=1.0, P_2=2.0, H_1=3.0), [0.11, 0.28, 0.0, 0.0, 1.26]),
        (_fields(; Z_1=1.0, Z_2=2.0), [0.0, 0.0, 0.23, 0.52, 0.0]),
    )
        pon = sum(losses .* fractions)
        @test fluxes(state) ≈ [-losses; 0.0; 0.0; sum(losses) - pon; 0.25 * pon; 0.75 * pon]
    end

    # The two routing branches must report a single total mortality loss.
    plankton = components.plankton
    mortality = biogeochemical_diagnostics(plankton, MortalityLoss; tracer=:P_2)
    names = required_biogeochemical_tracers(plankton.runtime)
    state = (; (t => (t === :P_2 ? 2.0 : 0.0) for t in names)...)
    @test only(mortality(plankton, state; auxiliary=(PAR=33.0, T=20.0))) ≈ 0.28

    # Subtract the nutrient-free losses to isolate uptake and exudation.
    growth = fluxes(_fields(; P_1=2.0, NO₃=1.0, NH₄=2.0)) - fluxes(_fields(; P_1=2.0))
    @test growth ≈ [0.95 * 0.75, 0, 0, 0, 0, -0.25, -0.5 + 0.0375 * 0.75, 0.0125 * 0.75, 0, 0]

    mixed = _fields(; T=27.0, NO₃=2.0, NH₄=0.3, DOM=0.8, sPOM=0.2, bPOM=0.1,
                    P_1=0.12, P_2=0.05, Z_1=0.06, Z_2=0.02, H_1=0.08)
    @test sum(fluxes(mixed)) ≈ 0.0 atol=1e-12
end
