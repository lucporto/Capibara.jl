module CAPIBARA

using JuMP
using Ket
using LinearAlgebra
using StaticArrays
using Serialization
using Combinatorics

import HiGHS
import Hypatia
import Polyhedra
import BellPolytopes

include("basic.jl")
include("states.jl")
include("polytopes.jl")
include("measurements.jl")
include("steering.jl")
include("inequalities.jl")
include("chsh.jl")
include("nonlocality.jl")

end # module CAPIBARA
