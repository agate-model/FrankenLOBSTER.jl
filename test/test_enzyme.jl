using Agate
using Enzyme
using ForwardDiff
using FrankenLOBSTER
using Test
using Oceananigans.Biogeochemistry:
    required_biogeochemical_tracers, required_biogeochemical_auxiliary_fields

@testset "Enzyme FrankenLOBSTER Agate-core gradients" begin
    state = (
        NO₃=2.0, NH₄=0.2, DOM=0.1,
        solid_waste=0.0, inorganic_waste=0.0, dissolved_waste=0.0,
        P_1=0.02, P_2=0.01, Z_1=0.005, Z_2=0.005, H_1=0.01,
    )
    drivers = (; PAR=100.0, T=20.0)
    for formulation in (:default, :toymodel)
        bgc = FrankenLOBSTER.construct(formulation; scalar_type=Float64).runtime
        active = Agate.Runtime.active_parameters(
            bgc; maximum_growth_rate=(:P_1,), nitrate_ammonia_inhibition=true
        )
        args = (
            0.0, 0.0, 0.0, 0.0,
            (getproperty(state, name) for name in required_biogeochemical_tracers(bgc))...,
            (getproperty(drivers, name) for name in required_biogeochemical_auxiliary_fields(bgc))...,
        )
        diagnostic = p -> Agate.Runtime.parameterized(
            bgc, p; active_parameters=active
        )(Val(:P_1), args...)

        p0 = copy(active.values)
        gradient = zeros(length(p0))
        Enzyme.autodiff(
            Enzyme.set_runtime_activity(Enzyme.Reverse), Enzyme.Const(diagnostic),
            Enzyme.Active, Enzyme.Duplicated(p0, gradient),
        )
        @test all(isfinite, gradient)
        @test gradient[1] > 0 && gradient[2] < 0
        @test isapprox(gradient, ForwardDiff.gradient(diagnostic, p0); rtol=1e-5, atol=1e-10)
    end
end

# Differentiate the independent construction traits, so all three coupled
# runtime outputs are recomputed together rather than activated separately.
function _weighted_grazing_traits(tau, parameter_map, weights)
    p = parameter_map(tau)
    result = zero(eltype(p))
    for i in eachindex(p, weights)
        result += p[i] * weights[i]
    end
    return result
end

@testset "Feeding allocation construction-trait gradients" begin
    _, recipe = FrankenLOBSTER.construct_plus_recipe(; scalar_type=Float64)
    traits = Agate.Construction.active_traits(
        FrankenLOBSTER.FrankenLOBSTERFamily(), recipe;
        scalar_type=Float64,
        trait_selection=(zooplankton_assimilation=true, zooplankton_excretion_fraction=true,
                         ammonium_fraction_of_zooplankton_excretion=true),
    )
    tau = copy(traits.values)
    f = traits.parameter_map
    @test f(tau) == Agate.Construction.realize_trait_parameters(traits, tau) == traits.active_parameters.values
    @test length(traits.active_parameters) == 8 # six net yields and two waste fractions
    weights = collect(range(1.0, 2.0; length=length(traits.active_parameters)))
    h = 1e-5
    fd = map(eachindex(tau)) do i
        plus, minus = copy(tau), copy(tau)
        plus[i] += h
        minus[i] -= h
        (_weighted_grazing_traits(plus, f, weights) -
         _weighted_grazing_traits(minus, f, weights)) / (2h)
    end
    # Independent reference derivative of the normalized allocation. Use the
    # labels to select the weights, irrespective of the runtime parameter order.
    labels = traits.active_parameters.labels
    eta_weight = sum(
        w for (label, w) in zip(labels, weights) if startswith(label, "assimilation_matrix[")
    )
    dom_weight = weights[findfirst(==("grazing_waste_dom_fraction"), labels)]
    ammonium_weight = weights[findfirst(==("grazing_waste_ammonium_fraction"), labels)]
    function expected(t)
        y, e, a = t
        eta = y * (1 - e)
        released_share = y * e / (1 - eta)
        return eta_weight * eta +
               released_share * (dom_weight * (1 - a) + ammonium_weight * a)
    end
    @test fd ≈ ForwardDiff.gradient(expected, tau) rtol=1e-5 atol=1e-8

    # Enzyme 0.13.221 on Julia 1.10 fails in zero_single_allocation while
    # differentiating the captured Agate ModelLayout. The primal map and its
    # numerical derivatives are still tested above on every Julia version.
    if VERSION < v"1.11" && Base.pkgversion(Enzyme) == v"0.13.221"
        @test_skip "Enzyme reverse mode through the construction-trait map"
    else
        gradient = zeros(length(tau))
        Enzyme.autodiff(
            Enzyme.set_runtime_activity(Enzyme.Reverse), Enzyme.Const(_weighted_grazing_traits),
            Enzyme.Active, Enzyme.Duplicated(copy(tau), gradient),
            Enzyme.Const(f), Enzyme.Const(weights),
        )
        @test gradient ≈ fd rtol=1e-5 atol=1e-8
    end
end
