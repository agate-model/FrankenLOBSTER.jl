using FrankenLOBSTER
using CUDA
using Test
using OceanBioME: PrescribedPhotosyntheticallyActiveRadiation
using OceanBioME.Models.NutrientsPlanktonDetritusModels: LOBSTER
using Oceananigans: RectilinearGrid, NonhydrostaticModel, Clock, Center, set!, time_step!
using Oceananigans.Architectures: GPU, array_type
using Oceananigans.Biogeochemistry: biogeochemical_drift_velocity
using Oceananigans.Fields: FunctionField, ZeroField, interior
using Oceananigans.Grids: Periodic, Bounded

@inline gpu_smoke_PAR(x, y, z, t) = 100.0f0 * exp(0.2f0 * z)

@testset "CUDA smoke: FrankenLOBSTER NPD integration" begin
    functional = CUDA.functional()
    @test functional
    if functional
        grid = RectilinearGrid(
            GPU(),
            Float32;
            topology = (Periodic, Periodic, Bounded),
            size = (2, 2, 4),
            x = (0.0f0, 2.0f0),
            y = (0.0f0, 2.0f0),
            z = (-4.0f0, 0.0f0),
        )
        # Sinking through the composed OceanBioME NPD model.
        franken_sinking_rate = 0.2f0 / 86400.0f0
        plankton, detritus = FrankenLOBSTER.construct(;
            grid,
            scalar_type = Float32,
            parameters = (
                bacterial_uptake_q10 = 1.5,
                grazing_q10 = 1.5,
                phytoplankton_mortality_q10 = 1.5,
                zooplankton_excretion_fraction = 0.2,
                ammonium_fraction_of_zooplankton_excretion = 0.3,
                phytoplankton_linear_mortality_rate = 0.06912 / 86400,
                zooplankton_linear_mortality_rate = 0.01728 / 86400,
                bacterioplankton_linear_mortality_rate = 0.01728 / 86400,
                phytoplankton_linear_mortality_q10 = 1.5,
                zooplankton_linear_mortality_q10 = 1.5,
                bacterioplankton_linear_mortality_q10 = 1.5,
            ),
            sinking_tracers = (P_1 = franken_sinking_rate,),
            open_bottom = true,
        )
        @test plankton.runtime.parameters.palatability_matrix isa array_type(GPU())
        @test plankton.runtime.parameters.bacterial_dom_half_saturation isa
              array_type(GPU())
        @test Array(plankton.runtime.parameters.assimilation_matrix) ≈ fill(0.56f0, 2, 3)
        @test plankton.runtime.parameters.grazing_waste_dom_fraction isa Float32
        @test plankton.settings == plankton.runtime.metadata.model_settings

        franken_clock = Clock(; time = zero(grid))
        franken_PAR =
            FunctionField{Center,Center,Center}(gpu_smoke_PAR, grid; clock = franken_clock)
        franken_bgc = LOBSTER(
            grid;
            plankton,
            detritus,
            light_attenuation = PrescribedPhotosyntheticallyActiveRadiation(franken_PAR),
        )
        franken_npd = franken_bgc.underlying_biogeochemistry
        franken_drift = biogeochemical_drift_velocity(franken_npd, Val(:P_1)).w
        @test parent(franken_drift) isa array_type(GPU())
        @test any(v -> v < 0, Array(parent(franken_drift)))
        @test biogeochemical_drift_velocity(franken_npd, Val(:Z_1)).w == ZeroField()

        franken_model =
            NonhydrostaticModel(grid; clock = franken_clock, biogeochemistry = franken_bgc)
        set!(
            franken_model;
            NO₃ = 2.0f0,
            NH₄ = 0.2f0,
            DOM = 0.1f0,
            sPOM = 0.1f0,
            bPOM = 0.1f0,
            P_1 = 0.02f0,
            P_2 = 0.01f0,
            Z_1 = 0.005f0,
            Z_2 = 0.005f0,
            H_1 = 0.01f0,
            T = 25.0f0,
        )
        time_step!(franken_model, 60.0f0)
        @test franken_model.clock.iteration == 1
        for tracer in (:P_1, :Z_1, :H_1, :NO₃, :NH₄, :DOM, :sPOM, :bPOM)
            @test all(isfinite, Array(interior(getproperty(franken_model.tracers, tracer))))
        end
    end
end
