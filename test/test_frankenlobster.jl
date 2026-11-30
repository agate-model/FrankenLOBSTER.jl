using Test
using Agate.Library.Allometry: AllometricParam, PowerLaw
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
    ammonia_half_saturation=(P_1=1.0, P_2=1.0), nitrate_ammonia_inhibition=0.1,
    light_half_saturation=(P_1=1.0, P_2=1.0),
    temperature_q10=(P_1=2.0, P_2=2.0), reference_temperature=20.0,
    phytoplankton_mortality_rate=(P_1=0.0, P_2=0.0), maximum_predation_rate=(Z_1=0.0, Z_2=0.0),
    zooplankton_excretion_rate=(Z_1=1.0, Z_2=1.0), zooplankton_mortality_rate=(Z_1=0.0, Z_2=0.0),
    bacterial_maximum_uptake_rate=(H_1=2.0,), bacterial_dom_half_saturation=reshape([1.0], 1, 1),
    bacterial_substrate_preference=reshape([1.0], 1, 1), bacterial_assimilation=reshape([0.25], 1, 1),
    bacterioplankton_mortality_rate=(H_1=0.0,),
)

function _controlled(; parameters=(;))
    plankton = FrankenLOBSTER.construct(; grid=_GRID, parameters=merge(_CONTROLLED, parameters))
    detritus = DissolvedParticulate(
        _GRID; dissolved_remineralisation_rate=0.0,
        particulate_remineralisation_rate=(0.0, 0.0), sinking_speeds=(0.0, 0.0),
    )
    return LOBSTER(
        _GRID; plankton, nutrients=Nutrients(; nitrogen=NitrateAmmonia(; nitrification_rate=0.0)),
        light_attenuation=_light(), detritus,
    ).underlying_biogeochemistry
end

@testset "FrankenLOBSTER composition and replay" begin
    size_structure = (
        phytoplankton=(pico=[0.5], nano=[2.0]), zooplankton=(micro=[8.0], meso=[20.0]),
        bacterioplankton=(heterotroph=[0.4, 0.8],),
    )
    parameters = (
        assimilation_matrix=fill(0.65, 2, 4), maximum_growth_rate=(nano_1=1e-5,),
        bacterial_uptake_q10=1.5, phytoplankton_mortality_q10=(nano_1=2.0,),
        phytoplankton_mortality_dissolved_fraction=0.25,
        grazing_dissolved_fraction=0.6,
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
        :Other, recipe.plankton_pfts, recipe.parameter_overrides, recipe.setting_overrides,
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
    @test encoded["family"] == "FrankenLOBSTER"
    @test encoded["realization"]["setting_overrides"]["chlorophyll_ratio"] == 1.5
    mktemp() do path, io
        close(io)
        Agate.Construction.export_recipe(path, recipe)
        @test Agate.Construction.import_recipe(path) == recipe
    end

    I = Agate.Introspection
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
    @test_throws ArgumentError FrankenLOBSTER.construct(
        settings=(unknown=1.0,)
    )
    @test_throws ArgumentError FrankenLOBSTER.construct(sinking_tracers=(P_1=0.1,))
    for parameters in (
        (grazing_q10=0.0,), (phytoplankton_mortality_dissolved_fraction=1.1,),
        (grazing_dissolved_fraction=1.1,), (phytoplankton_linear_mortality_rate=-1.0,),
        (zooplankton_linear_mortality_q10=0.0,),
    )
        @test_throws ArgumentError FrankenLOBSTER.construct(; parameters)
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

    mixed = _fields(; NO₃=10.0, NH₄=10.0, P_1=2.0)
    @test uptake(:NO₃, mixed) + uptake(:NH₄, mixed) ≈
          10 / 11 * (exp(-1) + 1)
    @test [tendency(t, _fields(; Z_1=2.0)) for t in (:Z_1, :NH₄, :DOM)] ≈ [-2.0, 1.0, 1.0]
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
    pon(bgc, fields) = tendency(bgc, :sPOM, fields) + tendency(bgc, :bPOM, fields)

    # Blackledge topology: Z1 shares P1 and H; Z2 consumes P2.
    # Resource columns follow the P1, P2, H storage order.
    for (parameters, uptake_q10, grazing_q10, f_grazing) in (
        ((;), 1.0, (1.0, 1.0), 0.0),
        ((bacterial_uptake_q10=2.0, grazing_q10=(Z_1=2.0, Z_2=3.0),
          grazing_dissolved_fraction=0.6), 2.0, (2.0, 3.0), 0.6),
    )
        bgc = _controlled(; parameters=merge((
            maximum_predation_rate=[1.0, 1.0], grazing_half_saturation=[1.0, 1.0],
            palatability_matrix=[1.0 0.0 1.0; 0.0 1.0 0.0], assimilation_matrix=fill(0.5, 2, 3),
            zooplankton_excretion_rate=[0.0, 0.0],
        ), parameters))
        for T in (10.0, 20.0, 30.0)
            fields = _fields(; T, DOM=3.0, P_1=1.0, P_2=1.0, H_1=1.0, Z_1=1.0, Z_2=1.0)
            ΔT = (T - 20) / 10
            uptake = 1.5 * uptake_q10^ΔT
            g1 = grazing_q10[1]^ΔT / 3
            g2 = grazing_q10[2]^ΔT / 2
            actual = [tendency(bgc, tracer, fields) for tracer in (:P_1, :P_2, :Z_1, :Z_2, :H_1, :DOM, :NH₄)]
            waste = g1 + 0.5 * g2
            @test actual ≈ [-g1, -g2, g1, 0.5 * g2, 0.25 * uptake - g1,
                            -uptake + f_grazing * waste, 0.75 * uptake]
            @test pon(bgc, fields) ≈ (1 - f_grazing) * waste
        end
    end

    # Distinct group fractions and class coefficients expose incorrect bindings
    # as well as incorrect temperature scaling or loss of nitrogen.
    for (thermal, q10, fractions, linear_rates, linear_q10) in (
        ((;), (1.0, 1.0, 1.0, 1.0, 1.0), (0.0, 0.0, 0.0),
         (0.0, 0.0, 0.0, 0.0, 0.0), (1.0, 1.0, 1.0, 1.0, 1.0)),
        ((phytoplankton_mortality_q10=(P_1=2.0, P_2=3.0),
          zooplankton_mortality_q10=2.0, bacterioplankton_mortality_q10=4.0,
          phytoplankton_mortality_dissolved_fraction=0.25,
          zooplankton_mortality_dissolved_fraction=1.0,
          bacterioplankton_mortality_dissolved_fraction=0.5,
          phytoplankton_linear_mortality_rate=(P_1=0.5, P_2=1.5),
          zooplankton_linear_mortality_rate=0.25,
          bacterioplankton_linear_mortality_rate=0.2,
          phytoplankton_linear_mortality_q10=(P_1=1.5, P_2=4.0),
          zooplankton_linear_mortality_q10=3.0,
          bacterioplankton_linear_mortality_q10=2.0),
         (2.0, 3.0, 2.0, 2.0, 4.0), (0.25, 1.0, 0.5),
         (0.5, 1.5, 0.25, 0.25, 0.2), (1.5, 4.0, 3.0, 3.0, 2.0)),
    )
        bgc = _controlled(; parameters=merge((
            phytoplankton_mortality_rate=[1.0, 1.0], zooplankton_mortality_rate=[1.0, 1.0],
            bacterioplankton_mortality_rate=[1.0],
        ), thermal))
        fP, fZ, fH = fractions
        for T in (10.0, 20.0, 30.0)
            fields = _fields(; T, P_1=1.0, P_2=2.0, Z_1=3.0, Z_2=4.0, H_1=5.0)
            biomass = [1.0, 2.0, 3.0, 4.0, 5.0]
            ΔT = (T - 20) / 10
            losses = biomass.^2 .* (q10 .^ ΔT) .+ biomass .* linear_rates .* (linear_q10 .^ ΔT)
            don = sum(losses .* [fP, fP, fZ, fZ, fH])
            # Z excretion remains linear and temperature-independent: 3 + 4,
            # split equally between DOM and ammonium in the controlled model.
            actual = [tendency(bgc, tracer, fields) for tracer in (:P_1, :P_2, :Z_1, :Z_2, :H_1, :DOM, :NH₄)]
            @test actual ≈ [-losses .- [0, 0, 3, 4, 0]; don + 3.5; 3.5]
            @test pon(bgc, fields) ≈ sum(losses) - don
        end
    end
end

@testset "FrankenLOBSTER closed nitrogen budget" begin
    bgc = _controlled(; parameters=(
        maximum_predation_rate=(Z_1=1.0, Z_2=0.5),
        phytoplankton_mortality_rate=(P_1=0.01, P_2=0.02),
        zooplankton_mortality_rate=(Z_1=0.01, Z_2=0.02),
        bacterioplankton_mortality_rate=(H_1=0.01,),
        bacterial_uptake_q10=2.0, grazing_q10=1.5,
        phytoplankton_mortality_q10=1.5, zooplankton_mortality_q10=2.0,
        bacterioplankton_mortality_q10=1.5,
        phytoplankton_mortality_dissolved_fraction=0.75,
        zooplankton_mortality_dissolved_fraction=0.5,
        bacterioplankton_mortality_dissolved_fraction=0.9,
        grazing_dissolved_fraction=0.6,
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
end
