using Test

@testset "FrankenLOBSTER named formulations and recipes" begin
    C = Agate.Construction
    I = Agate.Introspection
    standard, standard_recipe = FrankenLOBSTER.construct_plus_recipe(:default; scalar_type=Float32)
    toy, toy_recipe = FrankenLOBSTER.construct_plus_recipe(:toymodel; scalar_type=Float32)
    p = toy.runtime.parameters

    @test standard_recipe.family === toy_recipe.family === :FrankenLOBSTER
    @test (standard_recipe.formulation, toy_recipe.formulation) == (:default, :toymodel)
    @test standard_recipe.open_bottom && !toy_recipe.open_bottom
    @test I.plankton_tracers(standard) == I.plankton_tracers(toy) ==
          [:P_1, :P_2, :Z_1, :Z_2, :H_1]
    @test I.plankton_diameters(toy) ≈ Float32[0.6, 1.2, 6.0, 12.0, 0.6]
    @test I.plankton_diameters(toy) == I.plankton_diameters(standard)
    @test !hasproperty(p, :maximum_predation_rate)
    @test !hasproperty(p, :grazing_half_saturation)
    @test eltype(p.linear_grazing_rate) === Float32
    @test p.linear_grazing_rate ≈ Float32[
        15.9 / 86400 * (π * d^3 / 6)^(-0.16) for d in (6.0, 12.0)
    ]
    @test p.light_half_saturation == fill(55f0, 2)
    @test p.ammonia_half_saturation == fill(1f12, 2)
    @test iszero(p.nitrate_ammonia_inhibition)
    @test p.temperature_q10 ≈ Float32[1.88, 1.0]
    @test iszero(sum(p.phytoplankton_exudation_fraction))
    @test p.assimilation_matrix ≈ fill(0.7f0, 2, 3)
    @test iszero(p.grazing_waste_dom_fraction)
    @test iszero(p.grazing_waste_ammonium_fraction)
    @test p.palatability_matrix == Float32[1 0 1; 0 1 0]
    @test toy.settings == standard.settings == (chlorophyll_ratio=1.31f0, carbon_ratio=6.56f0)

    # Verify the preset against the pre-existing calibrated model definition.
    historical = FrankenLOBSTER.construct(;
        grazing=:linear, scalar_type=Float32, open_bottom=false,
        parameters=(;
            light_half_saturation=55.0, ammonia_half_saturation=1e12,
            nitrate_ammonia_inhibition=0.0,
            temperature_q10=(P_1=1.88, P_2=1.0),
            phytoplankton_exudation_fraction=0.0,
            zooplankton_excretion_fraction=0.0,
            palatability_matrix=[1.0 0.0 1.0; 0.0 1.0 0.0],
        ),
    )
    @test p == historical.runtime.parameters

    # The second phytoplankton diameter is fitted, with Z₂ = 10 P₂.
    sizes = (
        phytoplankton=(P=[0.6, 4.0],),
        zooplankton=(Z=[6.0, 40.0],),
        bacterioplankton=(H=[0.6],),
    )
    modified, recipe = FrankenLOBSTER.construct_plus_recipe(:toymodel;
        size_structure=sizes, parameters=(light_half_saturation=42.0,
                                          zooplankton_assimilation=0.65),
        settings=(carbon_ratio=8.0,), scalar_type=Float32,
    )
    @test I.plankton_tracers(modified) == I.plankton_tracers(toy)
    @test modified.runtime.parameters.palatability_matrix == p.palatability_matrix
    @test modified.runtime.parameters.linear_grazing_rate[2] != p.linear_grazing_rate[2]
    @test modified.runtime.parameters.assimilation_matrix ≈ fill(0.65f0, 2, 3)
    @test modified.settings.carbon_ratio == 8f0

    encoded = C.encode_recipe(recipe)
    @test encoded["family"] == "FrankenLOBSTER"
    @test encoded["formulation"] == "toymodel"
    @test C.decode_recipe(encoded) == recipe
    replay = FrankenLOBSTER.construct(C.decode_recipe(encoded); scalar_type=Float32)
    @test I.plankton_diameters(replay) == I.plankton_diameters(modified)
    @test replay.runtime.parameters == modified.runtime.parameters
    @test replay.settings == modified.settings
    mktemp() do path, io
        close(io)
        C.export_recipe(path, recipe)
        @test C.import_recipe(path) == recipe
    end
    @test C.encode_recipe(toy_recipe)["content_hash"] !=
          C.encode_recipe(standard_recipe)["content_hash"]

    @test FrankenLOBSTER.construct(; formulation=:toymodel, scalar_type=Float32).runtime.parameters == p
    @test_throws r"unknown model formulation" FrankenLOBSTER.construct(:linear)
    @test_throws r"unknown model formulation" FrankenLOBSTER.construct(:unknown)
    @test_throws ArgumentError FrankenLOBSTER.construct(; formulation=:toymodel, grazing=:linear)

    # Legacy grazing=:linear is supported only through its historical keyword API.
    legacy, old_recipe = FrankenLOBSTER.construct_plus_recipe(; grazing=:linear, scalar_type=Float32)
    @test old_recipe.family === :FrankenLOBSTERLinear
    @test old_recipe.formulation === :default
    @test FrankenLOBSTER.construct(
        C.decode_recipe(C.encode_recipe(old_recipe)); scalar_type=Float32
    ).runtime.parameters == legacy.runtime.parameters
    # Schema-v0.3 fixtures omitted the formulation field entirely.
    v03 = C.encode_recipe(old_recipe)
    v03["schema"] = "agate.model_recipe.v0.3"
    delete!(v03, "formulation")
    v03["content_hash"] = C._recipe_hash(
        :FrankenLOBSTERLinear, v03["realization"];
        schema="agate.model_recipe.v0.3",
    )
    @test FrankenLOBSTER.construct(
        C.decode_recipe(v03); scalar_type=Float32
    ).runtime.parameters == legacy.runtime.parameters
end
