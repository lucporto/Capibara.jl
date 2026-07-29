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

function capibara(ρ::AbstractMatrix; noise = I(4)/4)
    fmt(x) = round(x; digits = 5)
    println("Computing entanglement visibility...")
    η_sep = visibility_entanglement(ρ; noise)
    if η_sep ≥ 1
        println("The state `ρ` is separable")
        return η_sep
    else
        println("Computing steering visibility...")
        η_steering_lower = visibility_steering_lp(ρ; noise)
        if η_steering_lower ≥ 1
            println("\nThe state `η * ρ + (1 - η) * noise` is:\n
            Separable for η ≤ $(fmt(η_sep)) \n
            LHS for η ≤ $(fmt(η_steering_lower))\n")
            return η_sep, η_steering_lower
        end
        η_steering_upper = visibility_steering_lp(ρ; noise, upper=true)
        println("Computing steering visibility for any 3 measurements...")
        η_steering_3_lower = visibility_steering_finite(ρ, 3, measurements_polyhedronisme(25); noise)
        η_steering_3_upper = visibility_steering_finite(ρ, 3, measurements_polyhedronisme(25); noise, upper=true)
        println("Computing steering visibility for any 2 measurements...")
        η_steering_2_lower = visibility_steering_finite(ρ, 2, measurements_polyhedronisme(81); noise)
        η_steering_2_upper = visibility_steering_finite(ρ, 2, measurements_polyhedronisme(81); noise, upper=true)
        println("Computing nonlocality visibility...")
        η_nonlocality_lower = visibility_nonlocality_lp(ρ; noise)
        η_nonlocality_upper = visibility_nonlocality_lp(ρ; noise, upper=true)
        println("\nThe state `η * ρ + (1 - η) * noise` is:\n
            Separable for η ≤ $(fmt(η_sep)) \n
            LHS for η ≤ $(fmt(η_steering_lower)) and steerable for η > $(fmt(η_steering_upper)) \n
            LHS₃ for η ≤ $(fmt(η_steering_3_lower)) and steerable with 3 measurements for η > $(fmt(η_steering_3_upper)) \n
            LHS₂ for η ≤ $(fmt(η_steering_2_lower)) and steerable with 2 measurements for η > $(fmt(η_steering_2_upper)) \n
            LHV for η ≤ $(fmt(η_nonlocality_lower)) and Bell nonlocal for η > $(fmt(η_nonlocality_upper))\n")
    end
    return η_sep, η_steering_lower, η_steering_upper, η_steering_2_lower, η_steering_2_upper, η_steering_3_lower, η_steering_3_upper, η_nonlocality_lower, η_nonlocality_upper
end
export capibara

end # module CAPIBARA
