using Serialization
using CAPIBARA
using Ket
using MosekTools

ρ = deserialize("examples/random_states.dat")
lower_visibility = zeros(length(ρ))
upper_visibility = zeros(length(ρ))
M = measurements_polyhedronisme(81)
s = shrinking_factor(M)
for i ∈ eachindex(ρ)
    println("Computing visibility for $i state...")
    if eigmin(partial_transpose(ρ[i], 1, [2,2])) ≥ -1e-7
        lower_visibility[i] = 1
        upper_visibility[i] = 1
        println("State $i is separable\n")
    else
        upper_visibility[i] = visibility_steering_finite(ρ[i], 2, M; solver = Mosek.Optimizer)
        lower_visibility[i] = s * upper_visibility[i]
        println("State $i has visibility ∈ [$(lower_visibility[i]), $(upper_visibility[i])]\n")
    end
end
serialize("examples/lower_finite_2.dat", lower_visibility)
serialize("examples/upper_finite_2.dat", upper_visibility)