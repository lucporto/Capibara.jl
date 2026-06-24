using Serialization
using CAPIBARA
using Ket
using MosekTools

ρ = deserialize("examples/random_states.dat")
lower_visibility = deserialize("examples/lower_lhv_lp_ico_136pol.dat")
upper_visibility = ones(length(ρ))
Ma = measurements_icosahedron()
Mb = measurements_polyhedronisme(136)
for i ∈ eachindex(ρ)
    if (lower_visibility[i] ≤ 1 - 1e-7)
        println("Computing LHV visibility of state $i...")
        upper_visibility[i] = visibility_nonlocality_lp(ρ[i], Ma, Mb; upper=true, solver = Mosek.Optimizer)
        println("State $i has visibility ≤ $(upper_visibility[i])\n")
    end
end
serialize("examples/upper_lhv_lp_ico_136pol.dat", upper_visibility)