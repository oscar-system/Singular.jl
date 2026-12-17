module libSingular

using CxxWrap

import ..Singular: libflint, AbstractAlgebra, Setup

# CxxWrap generates Julia methods from the native interface during precompilation.
for (dir, _, files) in walkdir(joinpath(@__DIR__, "..", "deps", "src"))
   Base.include_dependency(dir)
   for file in files
      Base.include_dependency(joinpath(dir, file))
   end
end

const _libsingular_julia = Ref(Setup.locate_libsingular())
libsingular_julia() = _libsingular_julia[]

const Singular = parentmodule(@__MODULE__)

@wrapmodule(libsingular_julia)

function __init__()
   # A cached module may have been built with a different wrapper.
   _libsingular_julia[] = Setup.locate_libsingular()
   @initcxx
   initialize_jl_c_types(@__MODULE__)
end

include("libsingular/LibSingularTypes.jl")

include("libsingular/errors.jl")

include("libsingular/coeffs.jl")

include("libsingular/rings.jl")

include("libsingular/matrices.jl")

include("libsingular/ideals.jl")

include("libsingular/resolutions.jl")

end # module
