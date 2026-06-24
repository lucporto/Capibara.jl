using Serialization
using CAPIBARA
using Ket
using MosekTools

ρ = deserialize("examples/random_states.dat")
lower_visibility = zeros(length(ρ))
pol = polytope_spherical_covering(92)
for i ∈ eachindex(ρ)
    println("Computing visibility for $i state...")
    if eigmin(partial_transpose(ρ[i], 1, [2,2])) ≥ -1e-7
        lower_visibility[i] = 1
        println("State $i is separable\n")
    else
        lower_visibility[i] = visibility_steering_cr(ρ[i], pol; solver = Mosek.Optimizer)
        println("State $i has visibility ≥ $(lower_visibility[i])\n")
    end
end
serialize("examples/lower_cr_pol92sc.dat", lower_visibility)