using Test
using Agate.Library.Allometry: AllometricParam, PowerLaw
using Agate.Diagnostics:
    biogeochemical_diagnostics, NPP, Growth, GrowthRelease, GrazingLoss, MortalityLoss
using Oceananigans.Architectures: CPU
using Oceananigans.Grids: RectilinearGrid
using Oceananigans.Fields: ConstantField, ZeroField, interior
using Oceananigans.Biogeochemistry:
    biogeochemical_drift_velocity,
    required_biogeochemical_auxiliary_fields, required_biogeochemical_tracers

using OceanBioME: chlorophyll, PrescribedPhotosyntheticallyActiveRadiation
using OceanBioME.Models.NutrientsPlanktonDetritusModels:
    DissolvedParticulate, LOBSTER, NutrientsPlanktonDetritus, nutrient_uptake,
    solid_waste, dissolved_waste, inorganic_waste
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels:
    Nutrients, NitrateAmmonia, PO₄

const _GRID = RectilinearGrid(CPU(); size=(1, 1, 1), extent=(1, 1, 1))
_cell(x) = fill(x, 1, 1, 1)
_light(x=1.0) = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(x))

function _fields(; NO₃=0.0, NH₄=0.0, T=20.0, DOM=0.0, sPOM=0.0, bPOM=0.0,
                 P_1=0.0, P_2=0.0, Z_1=0.0, Z_2=0.0, H_1=0.0)
    state = (; NO₃, NH₄, T, DOM, sPOM, bPOM, P_1, P_2, Z_1, Z_2, H_1)
    return NamedTuple{keys(state)}(map(_cell, values(state)))
end

const _CONTROLLED = (
    maximum_growth_rate=(P_1=1.0, P_2=1.0), nitrate_half_saturation=(P_1=1.0, P_2=1.0),
    ammonia_half_saturation=(P_1=2.0, P_2=0.5),
    light_half_saturation=(P_1=1.0, P_2=1.0),
    temperature_q10=(P_1=2.0, P_2=2.0), reference_temperature=20.0,
    phytoplankton_mortality_rate=(P_1=0.0, P_2=0.0),
    zooplankton_mortality_rate=(Z_1=0.0, Z_2=0.0),
    bacterial_maximum_uptake_rate=(H_1=2.0,), bacterial_dom_half_saturation=reshape([1.0], 1, 1),
    bacterial_substrate_preference=reshape([1.0], 1, 1), bacterial_assimilation=reshape([0.25], 1, 1),
    bacterioplankton_mortality_rate=(H_1=0.0,),
)

function _controlled(; parameters=(;), grazing=:saturating, kP=0.0, nitrification_rate=0.0)
    rate = grazing === :linear ? (linear_grazing_rate=0.0,) : (maximum_predation_rate=0.0,)
    plankton = FrankenLOBSTER.construct(;
        grid=_GRID, grazing, parameters=merge(_CONTROLLED, rate, parameters), open_bottom=false,
    )
    detritus = DissolvedParticulate(
        _GRID; dissolved_remineralisation_rate=0.0,
        particulate_remineralisation_rate=(kP, kP), dissolved_fraction_of_remineralisation=(1.0, 1.0),
        particulate_waste_partitioning=(0.5, 0.5), sinking_speeds=(0.0, 0.0), open_bottom=false,
    )
    return LOBSTER(
        _GRID; plankton, nutrients=Nutrients(; nitrogen=NitrateAmmonia(; nitrification_rate)),
        light_attenuation=_light(), detritus, open_bottom=false,
    ).underlying_biogeochemistry
end

@testset "FrankenLOBSTER composition and replay" begin
    size_structure = (
        phytoplankton=(pico=[0.5], nano=[2.0]), zooplankton=(micro=[8.0], meso=[20.0]),
        bacterioplankton=(heterotroph=[0.4, 0.8],),
    )
    parameters = (
        zooplankton_assimilation=0.65, maximum_growth_rate=(nano_1=1e-5,),
        bacterial_uptake_q10=1.5, phytoplankton_mortality_q10=(nano_1=2.0,),
        zooplankton_excretion_fraction=0.2,
        ammonium_fraction_of_zooplankton_excretion=0.3,
        phytoplankton_linear_mortality_rate=1e-6,
        phytoplankton_linear_mortality_q10=(nano_1=1.5,),
    )
    settings = (chlorophyll_ratio=1.5,)
    plankton, recipe = FrankenLOBSTER.construct_plus_recipe(;
        grid=_GRID, arch=CPU(), scalar_type=Float32, size_structure, parameters, settings,
        sinking_tracers=(nano_1=0.1,), open_bottom=false,
    )
    encoded = Agate.Construction.encode_recipe(recipe)
    decoded = Agate.Construction.decode_recipe(encoded)
    replayed = FrankenLOBSTER.construct(decoded; grid=_GRID, arch=CPU(), scalar_type=Float32)
    wrong_family = Agate.Construction.ModelRecipe(
        :FrankenLOBSTER, recipe.plankton_pfts, recipe.parameter_overrides, recipe.setting_overrides,
        recipe.sinking_tracers, recipe.open_bottom,
    )
    @test_throws r"Recipe family" FrankenLOBSTER.construct(wrong_family)
    direct32 = FrankenLOBSTER.construct(; arch=CPU(), scalar_type=Float32)
    bgc = LOBSTER(_GRID; plankton)

    # The NPD composite must forward plankton sinking to Agate, while native
    # OceanBioME detritus drift retains its own dispatch.
    npd = bgc.underlying_biogeochemistry
    sinking = biogeochemical_drift_velocity(npd, Val(:nano_1)).w
    @test sinking === biogeochemical_drift_velocity(plankton, Val(:nano_1)).w
    @test sinking === biogeochemical_drift_velocity(bgc, Val(:nano_1)).w
    @test biogeochemical_drift_velocity(npd, Val(:pico_1)).w == ZeroField()
    @test biogeochemical_drift_velocity(npd, Val(:sPOM)).w ===
          biogeochemical_drift_velocity(bgc, Val(:sPOM)).w

    # The single-layer grid above has a closed bottom, which can suppress
    # sinking at every face. Test nonzero transport in a resolved open column.
    column_grid = RectilinearGrid(CPU(), Float32; size=(1, 1, 4), extent=(1f0, 1f0, 40f0))
    column_plankton = FrankenLOBSTER.construct(;
        grid=column_grid, sinking_tracers=(P_1=0.1f0,), open_bottom=true
    )
    column_npd = LOBSTER(column_grid; plankton=column_plankton).underlying_biogeochemistry
    column_drift = biogeochemical_drift_velocity(column_npd, Val(:P_1)).w
    @test any(v -> v < 0, Array(interior(column_drift)))

    @test required_biogeochemical_tracers(plankton) ==
          (:nano_1, :pico_1, :meso_1, :micro_1, :heterotroph_1, :heterotroph_2)
    @test size(plankton.runtime.parameters.bacterial_dom_half_saturation) == (2, 1)
    @test plankton.runtime.parameters.bacterial_uptake_q10 == Float32[1.5, 1.5]
    @test plankton.runtime.parameters.phytoplankton_mortality_q10 == Float32[2, 1]
    @test :T ∉ required_biogeochemical_tracers(plankton.runtime)
    @test required_biogeochemical_auxiliary_fields(plankton.runtime) == (:PAR, :T)
    @test required_biogeochemical_auxiliary_fields(plankton) == (:PAR,)
    @test all(t -> t in required_biogeochemical_tracers(bgc), (:NO₃, :NH₄, :DOM, :sPOM, :bPOM, :T))
    @test chlorophyll(plankton, (tracers=(nano_1=_cell(2.0), pico_1=_cell(1.0)),))[1, 1, 1] ≈ 4.5
    @test recipe.setting_overrides == settings
    @test encoded["family"] == "FrankenLOBSTERParker1993"
    @test encoded["realization"]["setting_overrides"]["chlorophyll_ratio"] == 1.5
    mktemp() do path, io
        close(io)
        Agate.Construction.export_recipe(path, recipe)
        @test Agate.Construction.import_recipe(path) == recipe
    end

    I = Agate.Introspection
    @test I.plankton_diameters(direct32) == Float32[0.6, 1.2, 6.0, 12.0, 0.6]
    for inspect in (
        I.model_settings, I.pfts, I.parameter_names, I.plankton_tracers,
        I.plankton_diameters, I.model_summary,
    )
        @test inspect(plankton) == inspect(plankton.runtime)
    end
    @test plankton.settings == I.model_settings(plankton)
    @test plankton.settings === plankton.runtime.metadata.model_settings
    @test I.parameter_domains(plankton, :assimilation_matrix) ==
          I.parameter_domains(plankton.runtime, :assimilation_matrix)
    @test I.interaction_matrix(plankton, :assimilation_matrix) ==
          I.interaction_matrix(plankton.runtime, :assimilation_matrix)

    @test (replayed.runtime.parameters, replayed.settings) == (plankton.runtime.parameters, plankton.settings)
    @test eltype(plankton.runtime.parameters.maximum_growth_rate) === Float32
    @test eltype(direct32.runtime.parameters.maximum_growth_rate) === Float32
    p = plankton.runtime.parameters
    @test size(p.assimilation_matrix) == (2, 4)
    @test p.assimilation_matrix ≈ fill(0.65f0 * 0.8f0, 2, 4)
    @test p.grazing_waste_dom_fraction isa Float32
    @test p.grazing_waste_ammonium_fraction isa Float32
    @test direct32.runtime.parameters.assimilation_matrix ≈ fill(0.63f0, 2, 3)
    @test recipe.parameter_overrides.zooplankton_assimilation == 0.65
    changed = merge(parameters, (zooplankton_excretion_fraction=0.0,))
    linear, linear_recipe = FrankenLOBSTER.construct_plus_recipe(;
        grid=_GRID, grazing=:linear, size_structure, parameters=changed, settings,
        scalar_type=Float32,
    )
    @test linear_recipe.family === :FrankenLOBSTERLinearParker1993
    @test !hasproperty(linear.runtime.parameters, :grazing_half_saturation)
    @test !hasproperty(p, :nitrate_ammonia_inhibition)
    @test linear.runtime.parameters.assimilation_matrix == fill(0.65f0, 2, 4)
    @test iszero(linear.runtime.parameters.grazing_waste_dom_fraction)
    @test iszero(linear.runtime.parameters.grazing_waste_ammonium_fraction)
    @test FrankenLOBSTER.construct(
        Agate.Construction.decode_recipe(Agate.Construction.encode_recipe(linear_recipe));
        grid=_GRID, scalar_type=Float32,
    ).runtime.parameters == linear.runtime.parameters
    @test_throws ArgumentError FrankenLOBSTER.construct(; grazing=:unsupported)
    bad_recipe = Agate.Construction.ModelRecipe(
        recipe.family, recipe.plankton_pfts,
        merge(recipe.parameter_overrides, (assimilation_matrix=0.5,)),
        recipe.setting_overrides, recipe.sinking_tracers, recipe.open_bottom,
    )
    @test_throws ArgumentError FrankenLOBSTER.construct(bad_recipe)
    @test_throws ArgumentError FrankenLOBSTER.construct(
        settings=(unknown=1.0,)
    )
    @test_throws ArgumentError FrankenLOBSTER.construct(sinking_tracers=(P_1=0.1,))
    for parameters in (
        (grazing_q10=0.0,), (phytoplankton_linear_mortality_rate=-1.0,),
        (nitrate_ammonia_inhibition=3.0,), (nitrate_half_saturation=0.0,),
        (ammonia_half_saturation=0.0,),
        (zooplankton_linear_mortality_q10=0.0,),
        (zooplankton_excretion_rate=0.0,), (grazing_dissolved_fraction=0.0,),
        (phytoplankton_mortality_dissolved_fraction=0.0,),
        (zooplankton_mortality_dissolved_fraction=0.0,),
        (bacterioplankton_mortality_dissolved_fraction=0.0,),
        (assimilation_matrix=fill(0.7, 2, 3),), (grazing_waste_dom_fraction=0.1,),
        (grazing_waste_ammonium_fraction=0.1,),
    )
        @test_throws ArgumentError FrankenLOBSTER.construct(; parameters)
    end
    for name in FrankenLOBSTER._GRAZING_TRAITS, value in (-0.1, 1.1, NaN, Inf, [0.4, 0.5], (Z_1=0.4,))
        @test_throws ArgumentError FrankenLOBSTER.construct(;
            parameters=NamedTuple{(name,)}((value,)),
        )
    end
end

@testset "FrankenLOBSTER allometry" begin
    diameters = [0.6, 1.2, 3.0, 20.0]
    size_structure = (
        phytoplankton=(P=diameters,), zooplankton=(Z=[6.0, 12.0],),
        bacterioplankton=(H=[0.6, 1.2],),
    )
    p = FrankenLOBSTER.construct(; size_structure, scalar_type=Float64).runtime.parameters
    V = (π / 6) .* diameters.^3
    V₀ = V[3]
    growth = 1.2066 .* min.(V, V₀).^0.28 .* max.(V ./ V₀, 1.0).^(-0.10)
    nitrate = (0.028154 / 1.2066) .* growth .* V.^0.37
    @test p.maximum_growth_rate[1:4] ≈ growth ./ 86400
    @test p.nitrate_half_saturation[1:4] ≈ nitrate
    @test p.ammonia_half_saturation[1:4] ≈ nitrate ./ 2

    # Changing the uptake and half-saturation allometric prefactors preserves
    # their size dependence and the existing derived consumer-resource matrix.
    scaled = FrankenLOBSTER.construct(; size_structure, scalar_type=Float64, parameters=(
        bacterial_maximum_uptake_rate=AllometricParam(
            PowerLaw(); prefactor=2 * 1.836 / 86400, exponent=0.28,
        ),
        bacterial_dom_affinity_trait=AllometricParam(
            PowerLaw(); prefactor=0.5 * 0.04284, exponent=0.65,
        ),
    )).runtime.parameters
    @test scaled.bacterial_maximum_uptake_rate ≈ 2 .* p.bacterial_maximum_uptake_rate
    @test scaled.bacterial_dom_half_saturation ≈ 0.5 .* p.bacterial_dom_half_saturation
end

@testset "FrankenLOBSTER LOBSTER exchange" begin
    bgc = _controlled()
    # Validate configured exchange routes against the native NPD component
    # tracers before Oceananigans sets up its prognostic fields.
    make_npd(; nutrients=bgc.nutrients, detritus=bgc.detritus, plankton=bgc.plankton) =
        NutrientsPlanktonDetritus{Float64}(
            nutrients, plankton, detritus, bgc.inorganic_carbon, bgc.oxygen
        )
    @test required_biogeochemical_tracers(make_npd()) == required_biogeochemical_tracers(bgc)
    reordered = Agate.Integrations.NPDPlankton(
        bgc.plankton.runtime;
        owned_components=(:P, :Z, :H), phytoplankton_components=(:P,),
        nutrient_tracers=(:NO₃, :NH₄), consumed_detritus=(:DOM,),
        dependencies=(:T,),
        exchange_tracers=(inorganic=:inorganic_waste,
                          dissolved=:dissolved_waste, solid=:solid_waste),
    )
    @test required_biogeochemical_tracers(make_npd(; plankton=reordered)) ==
          required_biogeochemical_tracers(make_npd())
    phosphate_npd = make_npd(;
        nutrients=Nutrients(; nitrogen=NitrateAmmonia(), phosphate=PO₄)
    )
    @test :PO₄ in required_biogeochemical_tracers(phosphate_npd)
    aux = (PAR=_cell(1.0),)
    exchanged_state = _fields(; NO₃=1.0, DOM=0.3, P_1=2.0, Z_1=1.0)
    for hook in (solid_waste, dissolved_waste, inorganic_waste)
        @test hook(1, 1, 1, _GRID, reordered, make_npd(; plankton=reordered), exchanged_state, aux) ≈
              hook(1, 1, 1, _GRID, bgc.plankton, bgc, exchanged_state, aux)
    end
    tendency(tracer, fields) = bgc(1, 1, 1, _GRID, Val(tracer), (; time=0.0), fields, aux)
    uptake(tracer, fields, auxiliary=aux) = nutrient_uptake(
        1, 1, 1, _GRID, Val(tracer), bgc.plankton, bgc, fields, auxiliary
    )

    @test uptake(:DOM, _fields()) == 0
    # OceanBioME's elemental Val methods must remain unambiguous and retain
    # stoichiometric demand when the element lacks an explicit Agate equation.
    fallback_state = _fields(; NO₃=1.0, P_1=2.0)
    total_n_uptake = uptake(:NO₃, fallback_state) + uptake(:NH₄, fallback_state)
    @test nutrient_uptake(
        1, 1, 1, _GRID, Val(:PO₄), bgc.plankton, phosphate_npd,
        merge(fallback_state, (PO₄=_cell(1.0),)), aux,
    ) ≈ total_n_uptake / 16
    for (nutrient, ratio) in (
        (:N, 1.0), (:PO₄, 1 / 16), (:Fe, 0.0032 / 16),
        (:Si, 0.0), (:C, bgc.plankton.settings.carbon_ratio),
    )
        @test nutrient_uptake(
            1, 1, 1, _GRID, Val(nutrient), bgc.plankton, bgc, fallback_state, aux
        ) ≈ ratio * total_n_uptake
    end

    state = _fields(; NO₃=1.0, NH₄=1.0, DOM=1.0, P_1=1.0, Z_1=1.0)
    @test all(
        tracer -> isfinite(tendency(tracer, state)),
        (:P_1, :P_2, :Z_1, :Z_2, :H_1, :NO₃, :NH₄, :DOM, :sPOM, :bPOM),
    )

    nitrate = _fields(; NO₃=1.0, P_1=2.0)
    gross = uptake(:NO₃, nitrate)
    @test [gross, tendency(:P_1, nitrate), tendency(:NH₄, nitrate), tendency(:DOM, nitrate)] ≈
          [0.5, 0.95 * gross, 0.0375 * gross, 0.0125 * gross]
    @test [uptake(:NO₃, nitrate, (PAR=_cell(I),)) for I in (0.0, 3.0)] ≈ [0.0, 0.75]

    # The controlled maximum uptake times light limitation is one for biomass 2.
    # Distinct ammonium half-saturations expose incorrect sharing or plankton axes.
    for (tracer, KA) in ((:P_1, 2.0), (:P_2, 0.5)), (N, A) in (
        (0.0, 0.0), (1.0, 0.0), (0.0, KA), (1.0, KA), (10.0, 10.0),
    )
        fields = merge(_fields(; NO₃=N, NH₄=A), NamedTuple{(tracer,)}((_cell(2.0),)))
        actual = (uptake(:NO₃, fields), uptake(:NH₄, fields))
        expected = (N / (1 + N) * KA / (KA + A), A / (KA + A))
        @test collect(actual) ≈ collect(expected)
        @test all(>=(0), actual) && sum(actual) <= 1 + eps(Float64)
        @test tendency(tracer, fields) ≈ 0.95 * sum(expected)
    end
    @test [tendency(t, _fields(; DOM=3.0, H_1=2.0)) for t in (:DOM, :H_1, :NH₄)] ≈ [-3.0, 0.75, 2.25]

    selective_temperature = _controlled(; parameters=(temperature_q10=(P_1=2.0, P_2=1.0),))
    warm = _fields(; NO₃=1.0, T=30.0, P_1=1.0, P_2=1.0)
    p1 = selective_temperature(1, 1, 1, _GRID, Val(:P_1), (; time=0.0), warm, aux)
    p2 = selective_temperature(1, 1, 1, _GRID, Val(:P_2), (; time=0.0), warm, aux)
    @test p1 ≈ 2 * p2
end

@testset "FrankenLOBSTER thermal consumption and mortality" begin
    aux = (PAR=_cell(1.0),)
    tendency(bgc, tracer, fields) = bgc(1, 1, 1, _GRID, Val(tracer), (; time=0.0), fields, aux)
    tracers = (:P_1, :P_2, :Z_1, :Z_2, :H_1, :DOM, :NH₄, :sPOM, :bPOM)

    # Same gross grazing calculation, different allocation endpoints. Distinct prey
    # biomasses, consumer rates and Q10 values expose swapped axes or lost products.
    for grazing in (:saturating, :linear), (y, e, a) in (
        (0.65, 0.2, 0.3), (0.65, 0.0, 0.3), (0.0, 0.2, 0.3),
        (1.0, 0.0, 0.5), (0.65, 1.0, 0.3), (1.0, 1.0, 0.3),
        (0.65, 0.2, 0.0), (0.65, 0.2, 1.0),
    )
        rate = grazing === :linear ? (linear_grazing_rate=[1.0, 2.0],) :
            (maximum_predation_rate=[1.0, 2.0], grazing_half_saturation=[1.0, 1.0])
        bgc = _controlled(; grazing, parameters=merge(rate, (
            bacterial_uptake_q10=2.0, grazing_q10=(Z_1=2.0, Z_2=3.0),
            palatability_matrix=[1.0 0.0 1.0; 0.0 1.0 0.0],
            zooplankton_assimilation=y, zooplankton_excretion_fraction=e,
            ammonium_fraction_of_zooplankton_excretion=a,
        )))
        interior_case = (y, e, a) == (0.65, 0.2, 0.3)
        p = bgc.plankton.runtime.parameters
        @test p.assimilation_matrix ≈ fill(y * (1 - e), 2, 3)
        if y == 1 && e == 0
            @test iszero(p.grazing_waste_dom_fraction) && iszero(p.grazing_waste_ammonium_fraction)
        end
        for T in (interior_case ? (10.0, 20.0, 30.0) : (20.0,))
            fields = _fields(; T, DOM=3.0, P_1=1.0, P_2=2.0, H_1=3.0, Z_1=2.0, Z_2=1.0)
            ΔT = (T - 20) / 10
            uptake = 4.5 * 2.0^ΔT
            g1 = 2 * 2.0^ΔT / (grazing === :linear ? 1 : 5)
            g2 = 4 * 3.0^ΔT / (grazing === :linear ? 1 : 3)
            G = 4g1 + g2
            excretion = y * e * G
            egestion = (1 - y) * G
            eta = y * (1 - e)
            expected = [-g1, -g2, eta * 4g1, eta * g2, 0.25 * uptake - 3g1,
                        -uptake + (1 - a) * excretion, 0.75 * uptake + a * excretion,
                        0.5 * egestion, 0.5 * egestion]
            actual = [tendency(bgc, t, fields) for t in tracers]
            @test actual ≈ expected
            @test sum(actual) ≈ 0.0 atol=1e-12
        end
        # Positive predators without food cannot excrete metabolically.
        if interior_case
            no_food = _fields(; Z_1=2.0, Z_2=1.0)
            @test all(t -> iszero(tendency(bgc, t, no_food)), tracers)
        end
    end

    # Independent linear and quadratic temperature controls; all mortality is POM.
    for (thermal, q10, linear_rates, linear_q10) in (
        ((;), (1.0, 1.0, 1.0, 1.0, 1.0),
         (0.0, 0.0, 0.0, 0.0, 0.0), (1.0, 1.0, 1.0, 1.0, 1.0)),
        ((phytoplankton_mortality_q10=(P_1=2.0, P_2=3.0),
          zooplankton_mortality_q10=2.0, bacterioplankton_mortality_q10=4.0,
          phytoplankton_linear_mortality_rate=(P_1=0.5, P_2=1.5),
          zooplankton_linear_mortality_rate=0.25,
          bacterioplankton_linear_mortality_rate=0.2,
          phytoplankton_linear_mortality_q10=(P_1=1.5, P_2=4.0),
          zooplankton_linear_mortality_q10=3.0,
          bacterioplankton_linear_mortality_q10=2.0),
         (2.0, 3.0, 2.0, 2.0, 4.0),
         (0.5, 1.5, 0.25, 0.25, 0.2), (1.5, 4.0, 3.0, 3.0, 2.0)),
    )
        bgc = _controlled(; parameters=merge((
            phytoplankton_mortality_rate=[1.0, 1.0], zooplankton_mortality_rate=[1.0, 1.0],
            bacterioplankton_mortality_rate=[1.0],
        ), thermal))
        for T in (10.0, 20.0, 30.0)
            fields = _fields(; T, P_1=1.0, P_2=2.0, Z_1=3.0, Z_2=4.0, H_1=5.0)
            biomass = [1.0, 2.0, 3.0, 4.0, 5.0]
            ΔT = (T - 20) / 10
            losses = biomass.^2 .* (q10 .^ ΔT) .+ biomass .* linear_rates .* (linear_q10 .^ ΔT)
            actual = [tendency(bgc, tracer, fields) for tracer in tracers]
            @test actual ≈ [-losses; 0.0; 0.0; 0.5 * sum(losses); 0.5 * sum(losses)]
        end
    end
end

@testset "FrankenLOBSTER closed nitrogen budget" begin
    bgc = _controlled(; kP=0.1, nitrification_rate=0.03, parameters=(
        maximum_predation_rate=(Z_1=1.0, Z_2=0.5),
        phytoplankton_mortality_rate=(P_1=0.01, P_2=0.02),
        zooplankton_mortality_rate=(Z_1=0.01, Z_2=0.02),
        bacterioplankton_mortality_rate=(H_1=0.01,),
        bacterial_uptake_q10=2.0, grazing_q10=1.5,
        phytoplankton_mortality_q10=1.5, zooplankton_mortality_q10=2.0,
        bacterioplankton_mortality_q10=1.5,
        zooplankton_excretion_fraction=0.2,
        ammonium_fraction_of_zooplankton_excretion=0.3,
        phytoplankton_linear_mortality_rate=0.02,
        zooplankton_linear_mortality_rate=0.01,
        bacterioplankton_linear_mortality_rate=0.01,
        phytoplankton_linear_mortality_q10=2.0,
        zooplankton_linear_mortality_q10=1.5,
        bacterioplankton_linear_mortality_q10=2.0,
    ))
    state = _fields(;
        T=27.0, NO₃=2.0, NH₄=0.3, DOM=0.8, sPOM=0.2, bPOM=0.1,
        P_1=0.12, P_2=0.05, Z_1=0.06, Z_2=0.02, H_1=0.08,
    )
    nitrogen_tracers = (:NO₃, :NH₄, :DOM, :sPOM, :bPOM, :P_1, :P_2, :Z_1, :Z_2, :H_1)
    aux = (PAR=_cell(1.0),)
    fluxes = map(nitrogen_tracers) do tracer
        bgc(1, 1, 1, _GRID, Val(tracer), (; time=0.0), state, aux)
    end
    @test all(isfinite, fluxes)
    @test isapprox(sum(fluxes), 0.0; atol=1e-12)

    # Reuse the mixed-nitrogen, nonzero-grazer fixture to verify the public
    # rate diagnostics needed by calibration, even at zero focal biomass.
    plankton = bgc.plankton
    runtime = plankton.runtime
    p = runtime.parameters
    s = (;
        (name => (hasproperty(state, name) ? only(state[name]) : 0.0)
         for name in required_biogeochemical_tracers(runtime))...,
    )
    auxiliary = (PAR=1.0, T=only(state.T))
    selectors = (NPP, Growth, GrowthRelease, GrazingLoss, MortalityLoss)
    specific = biogeochemical_diagnostics(plankton, selectors; tracer=:P_1, specific=true)
    absolute = biogeochemical_diagnostics(plankton, selectors; tracer=:P_1)
    ΔT = (auxiliary.T - 20) / 10
    # Independent expectations from the controlled growth and loss parameters.
    production = 0.5 * 2.0^ΔT * (
        s.NO₃ / (1 + s.NO₃) * 2 / (2 + s.NH₄) + s.NH₄ / (2 + s.NH₄)
    )
    palatability = p.palatability_matrix
    for P_1 in (s.P_1, 0.0)
        inputs = merge(s, (; P_1))
        food = palatability * [P_1, s.P_2, s.H_1]
        grazing = 1.5^ΔT * sum(
            palatability[:, 1] .* [s.Z_1, 0.5 * s.Z_2] ./ (p.grazing_half_saturation .+ food)
        )
        mortality = 0.02 * 2.0^ΔT + 0.01 * 1.5^ΔT * P_1
        expected = [production, 0.95 * production, 0.05 * production, grazing, mortality]
        @test collect(values(specific(plankton, inputs; auxiliary))) ≈ expected
        @test collect(values(absolute(plankton, inputs; auxiliary))) ≈ expected .* P_1
    end

    # Integrate the full host reaction system with all inorganic pools dynamic.
    # A short explicit step is sufficient for this controlled-rate fixture.
    N0 = sum(only(getproperty(state, t)) for t in nitrogen_tracers)
    dt = 0.01
    for step in 1:100
        tendencies = map(nitrogen_tracers) do tracer
            bgc(1, 1, 1, _GRID, Val(tracer), (; time=(step - 1) * dt), state, aux)
        end
        for (tracer, rate) in zip(nitrogen_tracers, tendencies)
            getproperty(state, tracer)[1, 1, 1] += dt * rate
        end
    end
    concentrations = [only(getproperty(state, t)) for t in nitrogen_tracers]
    @test all(isfinite, concentrations) && all(>=(0), concentrations)
    @test sum(concentrations) ≈ N0 rtol=1e-12
end
