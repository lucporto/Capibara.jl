module CAPIBARA

using LinearAlgebra
using JuMP
using MosekTools
using Ket
using Serialization

import Polyhedra

include("basic.jl")
include("polytopes.jl")
include("measurements.jl")
include("steering.jl")
include("inequalities.jl")
include("chsh.jl")
include("nonlocaity.jl")

end # module CAPIBARA
