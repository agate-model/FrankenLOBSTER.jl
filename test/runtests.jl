using Test
using Agate
using FrankenLOBSTER

include("test_frankenlobster.jl")
include("test_named_formulations.jl")
include("test_enzyme.jl")

if lowercase(get(ENV, "FRANKENLOBSTER_TEST_CUDA", "0")) in ("1", "true", "yes")
    include("gpu/smoke.jl")
end
