using Test
using Agate.Library.Allometry: AllometricParam, PowerLaw
using Agate.Diagnostics:
    biogeochemical_diagnostics, NPP, Growth, GrowthRelease, GrazingLoss, MortalityLoss
using Oceananigans.Architectures: CPU
using Oceananigans.Grids: RectilinearGrid
using Oceananigans.Fields: ConstantField, ZeroField, interior
using Oceananigans.Biogeochemistry:
    biogeochemical_drift_velocity,
    required_biogeochemical_auxiliary_fields,
    required_biogeochemical_tracers

using OceanBioME: chlorophyll, PrescribedPhotosyntheticallyActiveRadiation
using OceanBioME.Models.NutrientsPlanktonDetritusModels:
    DissolvedParticulate, LOBSTER, nutrient_uptake
using OceanBioME.Models.NutrientsPlanktonDetritusModels.NutrientsModels:
    Nutrients, NitrateAmmonia

const _GRID = RectilinearGrid(CPU(); size = (1, 1, 1), extent = (1, 1, 1))
_cell(x) = fill(x, 1, 1, 1)
_light(x = 1.0) = PrescribedPhotosyntheticallyActiveRadiation(ConstantField(x))

function _fields(;
    NO₃ = 0.0,
    NH₄ = 0.0,
    T = 20.0,
    DOM = 0.0,
    sPOM = 0.0,
    bPOM = 0.0,
    P_1 = 0.0,
    P_2 = 0.0,
    Z_1 = 0.0,
    Z_2 = 0.0,
    H_1 = 0.0,
)
    state = (; NO₃, NH₄, T, DOM, sPOM, bPOM, P_1, P_2, Z_1, Z_2, H_1)
    return NamedTuple{keys(state)}(map(_cell, values(state)))
end

const _CONTROLLED = (
    maximum_growth_rate = (P_1 = 1.0, P_2 = 1.0),
    nitrate_half_saturation = (P_1 = 1.0, P_2 = 1.0),
    ammonia_half_saturation = (P_1 = 2.0, P_2 = 0.5),
    light_half_saturation = (P_1 = 1.0, P_2 = 1.0),
    temperature_q10 = (P_1 = 2.0, P_2 = 1.0),
    reference_temperature = 20.0,
    phytoplankton_mortality_rate = (P_1 = 0.0, P_2 = 0.0),
    zooplankton_mortality_rate = (Z_1 = 0.0, Z_2 = 0.0),
    bacterial_maximum_uptake_rate = (H_1 = 2.0,),
    bacterial_dom_half_saturation = reshape([1.0], 1, 1),
    bacterial_substrate_preference = reshape([1.0], 1, 1),
    bacterial_assimilation = reshape([0.25], 1, 1),
    bacterioplankton_mortality_rate = (H_1 = 0.0,),
)

function _controlled(;
    parameters = (;),
    grazing = :saturating,
    kP = 0.0,
    kD = 0.0,
    nitrification_rate = 0.0,
)
    rate =
        grazing === :linear ? (linear_grazing_rate = 0.0,) : (maximum_predation_rate = 0.0,)
    plankton, detritus = FrankenLOBSTER.construct(;
        grid = _GRID,
        grazing,
        parameters = merge(_CONTROLLED, rate, parameters),
        open_bottom = false,
        detritus_parameters = (
            dissolved_remineralisation_rate = kD,
            particulate_remineralisation_rate = (kP, kP),
            sinking_speeds = (0.0, 0.0),
        ),
    )
    return LOBSTER(
        _GRID;
        plankton,
        nutrients = Nutrients(; nitrogen = NitrateAmmonia(; nitrification_rate)),
        light_attenuation = _light(),
        detritus,
        open_bottom = false,
    ).underlying_biogeochemistry
end

@testset "FrankenLOBSTER composition and replay" begin
    grid =
        RectilinearGrid(CPU(), Float32; size = (1, 1, 4), extent = (1.0f0, 1.0f0, 40.0f0))
    size_structure = (
        phytoplankton = (pico = [0.5], nano = [2.0]),
        zooplankton = (micro = [8.0], meso = [20.0]),
        bacterioplankton = (heterotroph = [0.4, 0.8],),
    )
    parameters = (
        zooplankton_assimilation = 0.65,
        maximum_growth_rate = (nano_1 = 1e-5,),
        bacterial_uptake_q10 = 1.5,
        phytoplankton_mortality_q10 = (nano_1 = 2.0,),
        zooplankton_excretion_fraction = 0.2,
        ammonium_fraction_of_zooplankton_excretion = 0.3,
        phytoplankton_linear_mortality_rate = 1e-6,
        phytoplankton_linear_mortality_q10 = (nano_1 = 1.5,),
    )
    settings = (chlorophyll_ratio = 1.5,)
    detritus_parameters = (
        dissolved_remineralisation_rate = 2.0f-6,
        particulate_remineralisation_rate = (3e-6, 4e-6),
        sinking_speeds = (1e-4, 2e-4),
        particulate_waste_partitioning = (0.25, 0.75),
        dissolved_fraction_of_remineralisation = (0.2, 0.8),
    )
    components, recipe = FrankenLOBSTER.construct_plus_recipe(;
        grid,
        scalar_type = Float32,
        size_structure,
        parameters,
        settings,
        detritus_parameters,
        sinking_tracers = (nano_1 = 0.1f0,),
        open_bottom = true,
    )
    (; plankton, detritus) = components
    @test detritus isa DissolvedParticulate
    @test detritus.dissolved_remineralisation_rate === 2.0f-6
    @test detritus.particulate_remineralisation_rate === (3.0f-6, 4.0f-6)
    @test detritus.dissolved_fraction_of_remineralisation == (0.2f0, 0.8f0)
    @test detritus.particulate_waste_partitioning == (0.25f0, 0.75f0)
    p = plankton.runtime.parameters
    @test required_biogeochemical_tracers(plankton) ==
          (:nano_1, :pico_1, :meso_1, :micro_1, :heterotroph_1, :heterotroph_2)
    @test required_biogeochemical_auxiliary_fields(plankton.runtime) == (:PAR, :T)
    @test required_biogeochemical_auxiliary_fields(plankton) == (:PAR,)
    @test :T ∉ required_biogeochemical_tracers(plankton.runtime)
    @test p.maximum_growth_rate[1] ≈ 1.0f-5
    @test p.bacterial_uptake_q10 == Float32[1.5, 1.5]
    @test p.phytoplankton_mortality_q10 == Float32[2, 1]
    @test p.phytoplankton_linear_mortality_q10 == Float32[1.5, 1]
    @test size(p.bacterial_dom_half_saturation) == (2, 1)
    @test p.assimilation_matrix ≈ fill(0.65f0 * 0.8f0, 2, 4)
    @test p.grazing_waste_dom_fraction isa Float32 &&
          p.grazing_waste_ammonium_fraction isa Float32
    @test eltype(p.maximum_growth_rate) === Float32
    @test !hasproperty(p, :nitrate_ammonia_inhibition)
    @test chlorophyll(plankton, (tracers = (nano_1 = _cell(2.0), pico_1 = _cell(1.0)),))[1] ≈
          4.5

    bgc = LOBSTER(grid; components...)
    npd = bgc.underlying_biogeochemistry
    @test all(
        t -> t in required_biogeochemical_tracers(bgc),
        (:NO₃, :NH₄, :DOM, :sPOM, :bPOM, :T),
    )
    sinking = biogeochemical_drift_velocity(plankton, Val(:nano_1)).w
    @test sinking === biogeochemical_drift_velocity(npd, Val(:nano_1)).w
    @test sinking === biogeochemical_drift_velocity(bgc, Val(:nano_1)).w
    @test any(v -> v < 0, Array(interior(sinking)))
    @test biogeochemical_drift_velocity(npd, Val(:pico_1)).w == ZeroField()

    @test recipe.plankton.family === :FrankenLOBSTER
    @test recipe.plankton.setting_overrides == settings
    mktemp() do path, io
        close(io)
        FrankenLOBSTER.export_recipe(path, recipe)
        decoded = FrankenLOBSTER.import_recipe(path)
        @test decoded == recipe
        replayed = FrankenLOBSTER.construct(decoded; grid, scalar_type = Float32)
        @test (replayed.plankton.runtime.parameters, replayed.plankton.settings) ==
              (p, plankton.settings)
        for name in keys(recipe.detritus_parameters)
            name === :sinking_speeds && continue # speeds are realized as fields
            @test getproperty(replayed.detritus, name) == getproperty(detritus, name)
        end
        for (tracer, velocity) in zip((:sPOM, :bPOM), replayed.detritus.sinking_velocities)
            w = Array(interior(biogeochemical_drift_velocity(bgc, Val(tracer)).w))
            @test any(<(0), w)
            @test w == Array(interior(velocity.w))
        end
    end
    r = recipe.plankton
    wrong_family = Agate.Construction.ModelRecipe(
        :Other,
        r.plankton_pfts,
        r.parameter_overrides,
        r.setting_overrides,
        r.sinking_tracers,
        r.open_bottom,
    )
    @test_throws r"Recipe family" FrankenLOBSTER.construct_plankton(wrong_family)

    linear, recipe = FrankenLOBSTER.construct_plankton_plus_recipe(;
        grazing = :linear,
        scalar_type = Float64,
        parameters = (zooplankton_assimilation = 1.0, zooplankton_excretion_fraction = 0.0),
    )
    @test recipe.family === :FrankenLOBSTERLinear
    p = linear.runtime.parameters
    @test !hasproperty(p, :grazing_half_saturation)
    @test p.assimilation_matrix == ones(2, 3)
    @test iszero(p.grazing_waste_dom_fraction) && iszero(p.grazing_waste_ammonium_fraction)
    @test FrankenLOBSTER.construct_plankton(recipe; scalar_type = Float64).runtime.parameters ==
          p
    @test_throws ArgumentError FrankenLOBSTER.construct_plankton(; grazing = :unsupported)
    for parameters in (
        (nitrate_ammonia_inhibition = 3.0,),
        (nitrate_half_saturation = 0.0,),
        (ammonia_half_saturation = 0.0,),
        (grazing_q10 = 0.0,),
        (phytoplankton_linear_mortality_rate = -1.0,),
        (zooplankton_assimilation = 1.1,),
        (assimilation_matrix = 0.5,),
    )
        @test_throws ArgumentError FrankenLOBSTER.construct_plankton(; parameters)
    end
end

@testset "FrankenLOBSTER detritus defaults" begin
    detritus = FrankenLOBSTER.construct_detritus(; grid = _GRID)
    @test detritus.dissolved_remineralisation_rate * 86400 ≈ 0.1
    @test collect(detritus.particulate_remineralisation_rate) .* 86400 ≈ [0.12, 0.12]
    @test detritus.dissolved_fraction_of_remineralisation == (1, 1)
    @test detritus.particulate_waste_partitioning == (0.5, 0.5)
    for detritus_parameters in (
        (dissolved_remineralisation_rate = -1.0,),
        (particulate_waste_partitioning = (0.1, 0.1),),
        (dissolved_fraction_of_remineralisation = (1.0, 1.1),),
        (typo = 1.0,),
    )
        @test_throws ArgumentError FrankenLOBSTER.construct_detritus(;
            grid = _GRID,
            detritus_parameters,
        )
    end
end

@testset "FrankenLOBSTER grazing allocation" begin
    # Check provider-specific allocation directly, without compiling a model per endpoint.
    for (y, e, a) in (
        (0.65, 0.2, 0.3),
        (0.65, 0.0, 0.3),
        (0.0, 0.2, 0.3),
        (1.0, 0.0, 0.5),
        (0.65, 1.0, 0.3),
        (1.0, 1.0, 0.3),
        (0.65, 0.2, 0.0),
        (0.65, 0.2, 1.0),
    )
        (; eta, dom, ammonium) = FrankenLOBSTER._grazing_weights(y, e, a)
        waste = 1 - eta
        @test [eta, waste * dom, waste * ammonium, waste * (1 - dom - ammonium)] ≈
              [y * (1 - e), y * e * (1 - a), y * e * a, 1 - y]
        if iszero(waste)
            @test iszero(dom) && iszero(ammonium)
        end
    end
    for name in FrankenLOBSTER._GRAZING_TRAITS,
        value in (-0.1, 1.1, NaN, Inf, [0.4, 0.5], (Z_1 = 0.4,))

        @test_throws ArgumentError FrankenLOBSTER._validate_grazing_overrides(
            NamedTuple{(name,)}((value,)),
        )
    end
    for name in FrankenLOBSTER._DERIVED_GRAZING_PARAMETERS
        @test_throws ArgumentError FrankenLOBSTER._validate_grazing_overrides(
            NamedTuple{(name,)}((0.5,)),
        )
    end
end

@testset "FrankenLOBSTER allometry" begin
    diameters = [0.6, 1.2, 3.0, 20.0]
    size_structure = (
        phytoplankton = (P = diameters,),
        zooplankton = (Z = [6.0, 12.0],),
        bacterioplankton = (H = [0.6, 1.2],),
    )
    p =
        FrankenLOBSTER.construct_plankton(; size_structure, scalar_type = Float64).runtime.parameters
    V = (π / 6) .* diameters .^ 3
    V₀ = V[3]
    growth = 1.2066 .* min.(V, V₀) .^ 0.28 .* max.(V ./ V₀, 1.0) .^ (-0.10)
    nitrate = (0.028154 / 1.2066) .* growth .* V .^ 0.37
    @test p.maximum_growth_rate[1:4] ≈ growth ./ 86400
    @test p.nitrate_half_saturation[1:4] ≈ nitrate
    @test p.ammonia_half_saturation[1:4] ≈ nitrate ./ 2

    # Changing the uptake and half-saturation allometric prefactors preserves
    # their size dependence and the existing derived consumer-resource matrix.
    scaled = FrankenLOBSTER.construct_plankton(;
        size_structure,
        scalar_type = Float64,
        parameters = (
            bacterial_maximum_uptake_rate = AllometricParam(
                PowerLaw();
                prefactor = 2 * 1.836 / 86400,
                exponent = 0.28,
            ),
            bacterial_dom_affinity_trait = AllometricParam(
                PowerLaw();
                prefactor = 0.5 * 0.04284,
                exponent = 0.65,
            ),
        ),
    ).runtime.parameters
    @test scaled.bacterial_maximum_uptake_rate ≈ 2 .* p.bacterial_maximum_uptake_rate
    @test scaled.bacterial_dom_half_saturation ≈ 0.5 .* p.bacterial_dom_half_saturation
end

@testset "FrankenLOBSTER LOBSTER exchange" begin
    bgc = _controlled()
    @test Agate.Introspection.plankton_diameters(bgc.plankton) ≈ [0.6, 1.2, 6.0, 12.0, 0.6]
    p = bgc.plankton.runtime.parameters
    @test p.assimilation_matrix ≈ fill(0.63, 2, 3)
    for parameter in (
        :phytoplankton_mortality_q10,
        :zooplankton_mortality_q10,
        :bacterioplankton_mortality_q10,
        :phytoplankton_linear_mortality_q10,
        :zooplankton_linear_mortality_q10,
        :bacterioplankton_linear_mortality_q10,
    )
        @test all(isone, getproperty(p, parameter))
    end
    aux = (PAR = _cell(1.0),)
    tendency(tracer, fields) = bgc(1, 1, 1, _GRID, Val(tracer), (; time = 0.0), fields, aux)
    uptake(tracer, fields, auxiliary = aux) =
        nutrient_uptake(1, 1, 1, _GRID, Val(tracer), bgc.plankton, bgc, fields, auxiliary)

    @test uptake(:DOM, _fields()) == 0
    fallback_state = _fields(; NO₃ = 1.0, P_1 = 2.0)
    for (nutrient, ratio) in (
        (:N, 1.0),
        (:PO₄, 1 / 16),
        (:Fe, 0.0032 / 16),
        (:Si, 0.0),
        (:C, bgc.plankton.settings.carbon_ratio),
    )
        @test uptake(nutrient, fallback_state) ≈ ratio * uptake(:NO₃, fallback_state)
    end

    nitrate = _fields(; NO₃ = 1.0, P_1 = 2.0)
    gross = uptake(:NO₃, nitrate)
    @test [
        gross,
        tendency(:P_1, nitrate),
        tendency(:NH₄, nitrate),
        tendency(:DOM, nitrate),
    ] ≈ [0.5, 0.95 * gross, 0.0375 * gross, 0.0125 * gross]
    @test [uptake(:NO₃, nitrate, (PAR = _cell(I),)) for I in (0.0, 3.0)] ≈ [0.0, 0.75]

    # The controlled maximum uptake times light limitation is one for biomass 2.
    # Distinct ammonium half-saturations expose incorrect sharing or plankton axes.
    for (tracer, KA) in ((:P_1, 2.0), (:P_2, 0.5)),
        (N, A) in ((0.0, 0.0), (1.0, 0.0), (0.0, KA), (1.0, KA), (10.0, 10.0))

        fields = merge(_fields(; NO₃ = N, NH₄ = A), NamedTuple{(tracer,)}((_cell(2.0),)))
        actual = (uptake(:NO₃, fields), uptake(:NH₄, fields))
        expected = (N / (1 + N) * KA / (KA + A), A / (KA + A))
        @test collect(actual) ≈ collect(expected)
        @test all(>=(0), actual) && sum(actual) <= 1 + eps(Float64)
        @test tendency(tracer, fields) ≈ 0.95 * sum(expected)
    end
    @test [tendency(t, _fields(; DOM = 3.0, H_1 = 2.0)) for t in (:DOM, :H_1, :NH₄)] ≈ [-3.0, 0.75, 2.25]

    warm = _fields(; NO₃ = 1.0, T = 30.0, P_1 = 1.0, P_2 = 1.0)
    @test tendency(:P_1, warm) ≈ 2 * tendency(:P_2, warm)
end

@testset "FrankenLOBSTER thermal consumption and mortality" begin
    aux = (PAR = _cell(1.0),)
    tendency(bgc, tracer, fields) =
        bgc(1, 1, 1, _GRID, Val(tracer), (; time = 0.0), fields, aux)
    tracers = (:P_1, :P_2, :Z_1, :Z_2, :H_1, :DOM, :NH₄, :sPOM, :bPOM)

    y, e, a = 0.65, 0.2, 0.3
    for grazing in (:saturating, :linear)
        rate =
            grazing === :linear ? (linear_grazing_rate = [1.0, 2.0],) :
            (maximum_predation_rate = [1.0, 2.0], grazing_half_saturation = [1.0, 1.0])
        bgc = _controlled(;
            grazing,
            parameters = merge(
                rate,
                (
                    bacterial_uptake_q10 = 2.0,
                    grazing_q10 = (Z_1 = 2.0, Z_2 = 3.0),
                    palatability_matrix = [1.0 0.0 1.0; 0.0 1.0 0.0],
                    zooplankton_assimilation = y,
                    zooplankton_excretion_fraction = e,
                    ammonium_fraction_of_zooplankton_excretion = a,
                ),
            ),
        )
        eta = y * (1 - e)
        for T in (10.0, 20.0, 30.0)
            fields = _fields(;
                T,
                DOM = 3.0,
                P_1 = 1.0,
                P_2 = 2.0,
                H_1 = 3.0,
                Z_1 = 2.0,
                Z_2 = 1.0,
            )
            ΔT = (T - 20) / 10
            uptake = 4.5 * 2.0^ΔT
            g1 = 2 * 2.0^ΔT / (grazing === :linear ? 1 : 5)
            g2 = 4 * 3.0^ΔT / (grazing === :linear ? 1 : 3)
            G = 4g1 + g2
            excretion, egestion = y * e * G, (1 - y) * G
            expected = [
                -g1,
                -g2,
                eta * 4g1,
                eta * g2,
                0.25 * uptake - 3g1,
                -uptake + (1 - a) * excretion,
                0.75 * uptake + a * excretion,
                0.5 * egestion,
                0.5 * egestion,
            ]
            @test [tendency(bgc, t, fields) for t in tracers] ≈ expected
        end
        no_food = _fields(; Z_1 = 2.0, Z_2 = 1.0)
        @test all(t -> iszero(tendency(bgc, t, no_food)), tracers)
    end

    mortality = (
        phytoplankton_mortality_rate = 1.0,
        zooplankton_mortality_rate = 1.0,
        bacterioplankton_mortality_rate = 1.0,
        phytoplankton_mortality_q10 = (P_1 = 2.0, P_2 = 3.0),
        zooplankton_mortality_q10 = 2.0,
        bacterioplankton_mortality_q10 = 4.0,
        phytoplankton_linear_mortality_rate = (P_1 = 0.5, P_2 = 1.5),
        zooplankton_linear_mortality_rate = 0.25,
        bacterioplankton_linear_mortality_rate = 0.2,
        phytoplankton_linear_mortality_q10 = (P_1 = 1.5, P_2 = 4.0),
        zooplankton_linear_mortality_q10 = 3.0,
        bacterioplankton_linear_mortality_q10 = 2.0,
    )
    bgc = _controlled(; parameters = mortality)
    routed = _controlled(;
        parameters = (;
            mortality...,
            mortality_particulate_fraction = FrankenLOBSTER.darwin_mortality_partition(),
        ),
    )
    fractions = 0.0877674 .+ 0.183041 .* log10.([0.6, 1.2, 6.0, 12.0, 0.6])
    @test routed.plankton.runtime.parameters.mortality_particulate_fraction ≈ fractions
    biomass = [1.0, 2.0, 3.0, 4.0, 5.0]
    for T in (10.0, 20.0, 30.0)
        fields = _fields(; T, P_1 = 1.0, P_2 = 2.0, Z_1 = 3.0, Z_2 = 4.0, H_1 = 5.0)
        ΔT = (T - 20) / 10
        losses =
            biomass .^ 2 .* [2, 3, 2, 2, 4] .^ ΔT .+
            biomass .* [0.5, 1.5, 0.25, 0.25, 0.2] .* [1.5, 4, 3, 3, 2] .^ ΔT
        @test [tendency(bgc, t, fields) for t in tracers] ≈ [-losses; 0.0; 0.0; 0.5 * sum(losses); 0.5 * sum(losses)]
        pon = sum(losses .* fractions)
        fluxes = [tendency(routed, t, fields) for t in tracers]
        @test fluxes ≈ [-losses; sum(losses) - pon; 0.0; 0.5 * pon; 0.5 * pon]
        @test sum(fluxes) ≈ 0.0 atol=1e-12
    end
end

@testset "FrankenLOBSTER mortality partition and replay" begin
    law = FrankenLOBSTER.darwin_mortality_partition()
    @test Agate.Library.Allometry.resolve_param(Float64, law, 0.1) == 0
    @test Agate.Library.Allometry.resolve_param(Float64, law, 1e6) == 1
    for fraction in (-0.1, (Z_2 = 1.1,), NaN)
        @test_throws ArgumentError FrankenLOBSTER.construct_plankton(;
            parameters = (mortality_particulate_fraction = fraction,),
        )
    end
    partial = FrankenLOBSTER.construct_plankton(;
        parameters = (mortality_particulate_fraction = (P_1 = 0.0, H_1 = 0.4),),
    )
    @test partial.runtime.parameters.mortality_particulate_fraction == [0, 1, 1, 1, 0.4]

    size_structure =
        merge(FrankenLOBSTER.DEFAULT_SIZE_STRUCTURE, (phytoplankton = (P = [0.6, 10.0],),))
    original, recipe = FrankenLOBSTER.construct_plus_recipe(;
        grid = _GRID,
        size_structure,
        grazing = :linear,
        open_bottom = false,
        parameters = (
            phytoplankton_mortality_rate = 1.0,
            mortality_particulate_fraction = law,
        ),
        detritus_parameters = (particulate_waste_partitioning = (0.25, 0.75),),
    )
    replayed = mktemp() do path, io
        close(io)
        FrankenLOBSTER.export_recipe(path, recipe)
        FrankenLOBSTER.construct(FrankenLOBSTER.import_recipe(path); grid = _GRID)
    end
    for components in (original, replayed)
        bgc = LOBSTER(
            _GRID;
            components...,
            light_attenuation = _light(0.0),
            open_bottom = false,
        ).underlying_biogeochemistry
        fields = _fields(; P_2 = 1.0)
        fluxes = [
            bgc(1, 1, 1, _GRID, Val(t), (; time = 0.0), fields, (PAR = _cell(0.0),)) for
            t in (:P_2, :DOM, :sPOM, :bPOM)
        ]
        @test fluxes ≈ [-1.0, 1 - 0.2708084, 0.25 * 0.2708084, 0.75 * 0.2708084]
    end
end

@testset "FrankenLOBSTER closed nitrogen budget ($mode)" for mode in (:solid, :darwin)
    routing =
        mode === :solid ? (;) :
        (mortality_particulate_fraction = FrankenLOBSTER.darwin_mortality_partition(),)
    bgc = _controlled(;
        kP = 0.1,
        kD = 0.2,
        nitrification_rate = 0.03,
        parameters = (;
            routing...,
            maximum_predation_rate = (Z_1 = 1.0, Z_2 = 0.5),
            phytoplankton_mortality_rate = (P_1 = 0.01, P_2 = 0.02),
            zooplankton_mortality_rate = (Z_1 = 0.01, Z_2 = 0.02),
            bacterioplankton_mortality_rate = (H_1 = 0.01,),
            bacterial_uptake_q10 = 2.0,
            grazing_q10 = 1.5,
            phytoplankton_mortality_q10 = 1.5,
            zooplankton_mortality_q10 = 2.0,
            bacterioplankton_mortality_q10 = 1.5,
            zooplankton_excretion_fraction = 0.2,
            ammonium_fraction_of_zooplankton_excretion = 0.3,
            phytoplankton_linear_mortality_rate = 0.02,
            zooplankton_linear_mortality_rate = 0.01,
            bacterioplankton_linear_mortality_rate = 0.01,
            phytoplankton_linear_mortality_q10 = 2.0,
            zooplankton_linear_mortality_q10 = 1.5,
            bacterioplankton_linear_mortality_q10 = 2.0,
        ),
    )
    state = _fields(;
        T = 27.0,
        NO₃ = 2.0,
        NH₄ = 0.3,
        DOM = 0.8,
        sPOM = 0.2,
        bPOM = 0.1,
        P_1 = 0.12,
        P_2 = 0.05,
        Z_1 = 0.06,
        Z_2 = 0.02,
        H_1 = 0.08,
    )
    nitrogen_tracers = (:NO₃, :NH₄, :DOM, :sPOM, :bPOM, :P_1, :P_2, :Z_1, :Z_2, :H_1)
    aux = (PAR = _cell(1.0),)
    fluxes(t = 0.0) = map(
        tracer -> bgc(1, 1, 1, _GRID, Val(tracer), (; time = t), state, aux),
        nitrogen_tracers,
    )
    organic = _fields(; DOM = 2.0, sPOM = 1.0, bPOM = 3.0)
    for T in (5.0, 25.0)
        organic.T[1, 1, 1] = T
        @test [
            bgc(1, 1, 1, _GRID, Val(t), (; time = 0.0), organic, aux) for
            t in (:DOM, :NH₄, :sPOM, :bPOM)
        ] ≈ [0.0, 0.4, -0.1, -0.3] atol=1e-12
    end
    initial_fluxes = fluxes()
    @test all(isfinite, initial_fluxes)
    @test sum(initial_fluxes) ≈ 0.0 atol=1e-12

    # Reuse the mixed-nitrogen, nonzero-grazer fixture to verify the public
    # rate diagnostics needed by calibration, even at zero focal biomass.
    plankton = bgc.plankton
    runtime = plankton.runtime
    p = runtime.parameters
    s = (;
        (
            name => (hasproperty(state, name) ? only(state[name]) : 0.0) for
            name in required_biogeochemical_tracers(runtime)
        )...
    )
    auxiliary = (PAR = 1.0, T = only(state.T))
    selectors = (NPP, Growth, GrowthRelease, GrazingLoss, MortalityLoss)
    specific =
        biogeochemical_diagnostics(plankton, selectors; tracer = :P_1, specific = true)
    absolute = biogeochemical_diagnostics(plankton, selectors; tracer = :P_1)
    ΔT = (auxiliary.T - 20) / 10
    # Independent expectations from the controlled growth and loss parameters.
    production =
        0.5 * 2.0^ΔT * (s.NO₃ / (1 + s.NO₃) * 2 / (2 + s.NH₄) + s.NH₄ / (2 + s.NH₄))
    palatability = p.palatability_matrix
    for P_1 in (s.P_1, 0.0)
        inputs = merge(s, (; P_1))
        food = palatability * [P_1, s.P_2, s.H_1]
        grazing =
            1.5^ΔT * sum(
                palatability[:, 1] .* [s.Z_1, 0.5 * s.Z_2] ./
                (p.grazing_half_saturation .+ food),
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
    for step = 1:100
        for (tracer, rate) in zip(nitrogen_tracers, fluxes((step - 1) * dt))
            getproperty(state, tracer)[1, 1, 1] += dt * rate
        end
    end
    concentrations = [only(getproperty(state, t)) for t in nitrogen_tracers]
    @test all(isfinite, concentrations) && all(>=(0), concentrations)
    @test sum(concentrations) ≈ N0 rtol=1e-12
end
