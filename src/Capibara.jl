module Capibara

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
include("entanglement.jl")
include("steering.jl")
include("inequalities.jl")
include("chsh.jl")
include("nonlocality.jl")

function capibara(ρ::AbstractMatrix; noise = I(4)/4)
    fmt(x) = round(x; digits = 5)
    #Entanglement
    println("Computing entanglement visibility...")
    η_sep = visibility_entanglement(ρ; noise)
    if η_sep ≥ 1
        _print_report(;η_sep)
        return η_sep
    else
        #Steering
        println("Computing steering visibility...")
        η_steering_lower = visibility_steering_lp(ρ; noise)
        if η_steering_lower ≥ 1
            _print_report(;η_sep, η_steering_lower)
            return η_sep, η_steering_lower
        end
        η_steering_upper = visibility_steering_lp(ρ; noise, upper=true)
        
        #Steering 3 measurements
        println("Computing steering visibility for any 3 measurements...")
        η_steering3_lower = visibility_steering_finite(ρ, 3, measurements_polyhedronisme(25); noise)
        η_steering3_upper = visibility_steering_finite(ρ, 3, measurements_polyhedronisme(25); noise, upper=true)
        
        #Steering 2 measurements
        println("Computing steering visibility for any 2 measurements...")
        η_steering2_lower = visibility_steering_finite(ρ, 2, measurements_polyhedronisme(81); noise)
        η_steering2_upper = visibility_steering_finite(ρ, 2, measurements_polyhedronisme(81); noise, upper=true)
        
        #Nonlocality (LP method)
        println("Computing nonlocality visibility...")
        η_nonlocality_lower = visibility_nonlocality_lp(ρ; noise)
        η_nonlocality_upper = visibility_nonlocality_lp(ρ; noise, upper=true)

        #Nonlocality (Positive maps method)
        η_max = max(η_steering_lower, η_nonlocality_lower)
        η_nonlocality_lower_cc = visibility_nonlocality_cc(ρ, vcat(states_lhv(), [η_max * ρ + (1 - η_max) * noise]); noise)

        _print_report(; η_sep, η_steering_lower, η_steering_upper, η_steering3_lower, η_steering3_upper, η_steering2_lower, η_steering2_upper, η_nonlocality_lower, η_nonlocality_upper, η_nonlocality_lower_cc)
    end
    return η_sep, η_steering_lower, η_steering_upper, η_steering2_lower, η_steering2_upper, η_steering3_lower, η_steering3_upper, η_nonlocality_lower, η_nonlocality_upper
end
export capibara

fmt(x) = isnothing(x) ? "—" : string(round(x; digits=5))

function _print_report(;
    η_sep,
    η_steering_lower=nothing,
    η_steering_upper=nothing,
    η_steering3_lower=nothing,
    η_steering3_upper=nothing,
    η_steering2_lower=nothing,
    η_steering2_upper=nothing,
    η_nonlocality_lower=nothing,
    η_nonlocality_upper=nothing,
    η_nonlocality_lower_cc=nothing
)

    println()
    println("════════════════════════════════════════════════════")
    println(" Visibility hierarchy for ηρ + (1 − η) * Id / 4")
    println("════════════════════════════════════════════════════")

    println("Entanglement (PPT Criterion)")
    println("    Separable    η ≤ $(fmt(η_sep))")
    println("    Entangled    η > $(fmt(η_sep))")

    if !isnothing(η_steering_lower)
        println()
        println("Steering (LP method)")
        println("    LHS          η ≤ $(fmt(η_steering_lower))")
        !isnothing(η_steering_upper) &&
            println("    Steerable    η > $(fmt(η_steering_upper))")
    end

    if !isnothing(η_steering3_lower)
        println()
        println("Steering - 3 measurements (finite SDP method)")
        println("    LHS₃         η ≤ $(fmt(η_steering3_lower))")
        println("    Steerable    η > $(fmt(η_steering3_upper))")
    end

    if !isnothing(η_steering2_lower)
        println()
        println("Steering - 2 measurements (finite SDP method)")
        println("    LHS₂         η ≤ $(fmt(η_steering2_lower))")
        println("    Steerable    η > $(fmt(η_steering2_upper))")
    end

    if !isnothing(η_nonlocality_lower)
        println()
        println("Bell nonlocality (LP method)")
        println("    LHV          η ≤ $(fmt(η_nonlocality_lower))")
        println("    Nonlocal     η > $(fmt(η_nonlocality_upper))")
    end

    if !isnothing(η_nonlocality_lower)
        println()
        println("Bell nonlocality (Positive maps method)")
        println("    LHV          η ≤ $(fmt(η_nonlocality_lower_cc))")
    end

    println("════════════════════════════════════════════════════")
end

end # module Capibara
