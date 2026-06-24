using Serialization
using CAPIBARA
using Ket
using MosekTools

ρ = deserialize("examples/random_states.dat")
lower_visibility = deserialize("examples/lower_cr_pol122sc.dat")
upper_visibility = deserialize("examples/upper_cr_pol92sc.dat")
pol = polytope_spherical_covering(122)
for i ∈ eachindex(ρ)
    if (lower_visibility[i] ≤ 1 - 1e-7) && (upper_visibility[i] ≥ 1 + 1e-7)
        println("Improving upper bound of state $i...")
        upper_visibility[i] = visibility_steering_cr(ρ[i], pol; upper = true, solver = Mosek.Optimizer)
        println("State $i has visibility ≤ $(upper_visibility[i])\n")
    end
end
serialize("examples/upper_cr_pol122sc.dat", upper_visibility)