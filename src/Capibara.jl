module Capibara

using JuMP
using Ket
using LinearAlgebra
using StaticArrays
using Serialization
using Combinatorics
using PrettyTables
using Printf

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

"""
    capibara(
        ρ::AbstractMatrix;
        noise = I(4)/4,
        digits = 4,
        level = 1,
        lp_solver = HiGHS.Optimizer,
        sdp_solver = Hypatia.Optimizer)

Computes and displays bounds on the critical visibilites of entanglement, steering and nonlocality for the state `η * ρ + (1 - η) * noise`.

Ohter arguments:
- `digits`: number of displayed digits for each visibility.
- `level`: controls the precision of the underlying bounds, the higher the level the more precise are the computed bounds and the more demanding are the underlying methods.
- `lp_solver`: determines the solver for underlying linear programs.
- `sdp_solver`: determines the solver the underlying semidefinite programs.
"""
function capibara(ρ::AbstractMatrix; noise = I(4)/4, digits=4, level = 1, lp_solver = HiGHS.Optimizer, sdp_solver = Hypatia.Optimizer)
    @assert level ∈ [1,2,3]
    if level == 1
        M_steering_lp = measurements_polyhedronisme(81)
        polytope_steering_lp = polytope_spherical_covering(162)

        M_steering3 = measurements_polyhedronisme(33)
        M_steering2 = measurements_polyhedronisme(97)

        M_nonlocality_outer = measurements_polyhedronisme(25)

        M_nonlocality_lp_a = measurements_icosahedron(ComplexF64)
        M_nonlocality_lp_b = measurements_polyhedronisme(136)
    elseif level == 2
        M_steering_lp = measurements_polyhedronisme(136)
        polytope_steering_lp = polytope_spherical_covering(212)

        M_steering3 = measurements_polyhedronisme(46)
        M_steering2 = measurements_polyhedronisme(181)

        M_nonlocality_outer = measurements_polyhedronisme(33)

        M_nonlocality_lp_a = measurements_tetrakis_hexahedron(ComplexF64)
        M_nonlocality_lp_b = measurements_polyhedronisme(136)
    elseif level == 3
        M_steering_lp = measurements_polyhedronisme(181)
        polytope_steering_lp = polytope_spherical_covering(272)

        M_steering3 = measurements_polyhedronisme(61)
        M_steering2 = measurements_polyhedronisme(406)

        M_nonlocality_outer = measurements_polyhedronisme(61)

        M_nonlocality_lp_a = measurements_heptagonal_antiprism(ComplexF64)
        M_nonlocality_lp_b = measurements_polyhedronisme(136)
    end
    
    println("Computing entaglement visibility...")
    η_ent = visibility_entanglement(ρ; noise)
    if η_ent == 1
        print_report(ρ, noise, η_ent; digits)
        return
    end
    println("Computing steering visibility for all projective measurements...")
    η_steering_low = visibility_steering_lp(ρ, M_steering_lp, polytope_steering_lp; noise, time_limit=300, solver=lp_solver)
    if η_steering_low ≥ 1
        print_report(ρ, noise, η_ent, η_steering_low; digits)
        return
    end
    η_steering_up = visibility_steering_lp(ρ, M_steering_lp, polytope_steering_lp; noise, upper=true, time_limit = 300, solver=lp_solver)
    println("Computing steering visibility for any 3 measurements...")
    η_steering3_low = visibility_steering_finite(ρ, 3, M_steering3; noise, solver=sdp_solver)
    if η_steering3_low ≥ 1
        η_steering3_up = 1.
        
        η_steering2_low = 1.
        η_steering2_up = 1.
        
        η_nonlocality2 = 1.
        η_nonlocality3_low = 1.
        η_nonlocality3_up = 1.
    else
        η_steering3_up = visibility_steering_finite(ρ, 3, M_steering3; noise, upper=true, solver=sdp_solver)
        println("Computing steering visibility for any 2 measurements...")
        η_steering2_low = visibility_steering_finite(ρ, 2, M_steering2; noise, solver=sdp_solver)
        if η_steering2_low ≥ 1
            η_steering2_up = 1.
            η_nonlocality2 = 1.
        else
            η_steering2_up = visibility_steering_finite(ρ, 2, M_steering2; noise, upper=true, solver=sdp_solver)
        end
        println("Computing nonlocality visibility for any 3 measurements...")
        i3322 = tensor_probability(game_inn22(), (2,2,3,3))
        i3322_local_bound = bound_local(i3322)
        η_nonlocality3_low = visibility_inequality_outer(ρ, i3322, i3322_local_bound, M_nonlocality_outer; noise)
        if η_nonlocality3_low == 1
            η_nonlocality3_up = 1.
            η_nonlocality2 = 1.
        else
            η_nonlocality2 = visibility_chsh(ρ; noise)
            η_nonlocality3_up = min(η_nonlocality2, visibility_inequality_seesaw(ρ, i3322, i3322_local_bound; noise))
        end
    end
    println("Computing nonlocality visibility for all projective measurements...")
    η_nonlocality_lower1 = visibility_nonlocality_lp(ρ, M_nonlocality_lp_a, M_nonlocality_lp_b; noise, time_limit=300, solver=lp_solver)
    η_nonlocality_lower2 = visibility_nonlocality_lp(ρ, M_nonlocality_lp_b, M_nonlocality_lp_a; noise, time_limit=300, solver=lp_solver)
    η_nonlocality_lower3 = visibility_nonlocality_posmap(ρ, states_lhv(); noise, solver=sdp_solver)
    η_nonlocality_low = max(η_nonlocality_lower1, η_nonlocality_lower2, η_nonlocality_lower3)
    if η_nonlocality_low ≥ 1
        η_nonlocality_up = 1.
    else
        η_nonlocality_upper1 = visibility_nonlocality_lp(ρ, M_nonlocality_lp_a, M_nonlocality_lp_b; noise, upper=true, time_limit=300, solver=lp_solver)
        η_nonlocality_upper2 = visibility_nonlocality_lp(ρ, M_nonlocality_lp_b, M_nonlocality_lp_a; noise, upper=true, time_limit=300, solver=lp_solver)
        η_nonlocality_up = min(η_nonlocality_upper1, η_nonlocality_upper2, η_nonlocality3_up, η_nonlocality2)
    end
    print_report(ρ, noise, η_ent, η_steering_low, η_steering_up, η_steering2_low, η_steering2_up, η_steering3_low, η_steering3_up, η_nonlocality_low, η_nonlocality_up, η_nonlocality2, η_nonlocality3_low, η_nonlocality3_up; digits)
    return
end
export capibara

function _print_matrix_with_name(A, name, digits=4)
    formatter(z, _, _) = isreal(z) ? @sprintf("%.*f", digits, real(z)) : @sprintf("%.*f%+.*fim", digits, real(z), digits, imag(z))
    s = pretty_table(String, A; show_column_labels = false, table_format = text_table_format__matrix, formatters = [formatter])

    lines = split(chomp(s), '\n')
    middle = length(lines) ÷ 2
    prefix = "$name = "

    for (i, line) in enumerate(lines)
        println(i == middle ? prefix : " "^textwidth(prefix), line)
    end
end

_print_line(l::Integer) = println("─"^l)

function print_report(
    ρ::AbstractMatrix,
    noise::AbstractMatrix,
    η_ent,
    η_steering_low = nothing,
    η_steering_up = nothing,
    η_steering2_low = nothing,
    η_steering2_up = nothing,
    η_steering3_low = nothing,
    η_steering3_up = nothing,
    η_nonlocality_low = nothing,
    η_nonlocality_up = nothing,
    η_chsh = nothing,
    η_nonlocality3_low = nothing,
    η_nonlocality3_up = nothing;
    digits = 4,
    line_width = 80)
    _print_line(line_width)
    println("Critical visibilities for ηρ + (1 - η) noise")
    _print_matrix_with_name(ρ, "ρ", digits)
    _print_matrix_with_name(noise, "noise", digits)
    _print_line(line_width)
    
    println("Entanglement\n")
    @printf("   Separable for η ≤ %.*f\n", digits, η_ent)
    η_ent ≈ 1 && return
    @printf("   Entangled for η > %.*f\n", digits, η_ent)
    _print_line(line_width)

    println("Steering from Alice to Bob\n")
    if η_steering2_low !== nothing
        println("   Two measurement settings for Alice")
        @printf("       Unsteerable for η ≤ %.*f\n", digits, η_steering2_low)
        η_steering2_low < 1 && @printf("       Steerable for η > %.*f\n", digits, η_steering2_up)
        println()
    end
    if η_steering3_low !== nothing
        println("   Three measurement settings for Alice")
        @printf("       Unsteerable for η ≤ %.*f\n", digits, η_steering3_low)
        η_steering3_low < 1 && @printf("       Steerable for η > %.*f\n", digits, η_steering3_up)
        println()
    end

    println("   All projective measurements")
    @printf("       Unsteerable for η ≤ %.*f\n", digits, η_steering_low)
    η_steering_low ≥ 1 && return
    @printf("       Steerable for η > %.*f\n", digits, η_steering_up)
    _print_line(line_width)

    println("Bell nonlocality\n")
    println("   Two measurement settings per party")
    @printf("       Local for η ≤ %.*f\n", digits, η_chsh)
    if η_chsh < 1
        @printf("       Nonlocal for η > %.*f\n", digits, η_chsh)
    end

    println("\n   Three measurement settings per party")
    @printf("       Local for η ≤ %.*f\n", digits, η_nonlocality3_low)
    if η_nonlocality3_low < 1
        @printf("       Nonlocal for η > %.*f\n", digits, η_nonlocality3_up)
    end

    println("\n   All projective measurements")
    @printf("       Local for η ≤ %.*f\n", digits, η_nonlocality_low)
    η_nonlocality_low ≥ 1 && return
    @printf("       Nonlocal for η > %.*f\n", digits, η_nonlocality_up)
    return
end

end # module Capibara
