using Singular

using Singular.Random: Random, MersenneTwister
const rng = MersenneTwister()

using Singular.RandomExtensions: make

import Singular.AbstractAlgebra
import Singular.Nemo

using Test
using Libdl: dllist

@testset "selected native wrapper is loaded" begin
    wrapper = Singular.libsingular_julia()
    @test any(path -> isfile(path) && samefile(path, wrapper), dllist())
end

include("Aqua.jl")
include("ClosureBoxes.jl")

include("number-test.jl")
include("poly-test.jl")
include("ideal-test.jl")
include("map-test.jl")
include("matrix-test.jl")
include("resolution-test.jl")
include("module-test.jl")
include("call_interpreter-test.jl")
include("caller-test.jl")
include("libsingular-test.jl")
