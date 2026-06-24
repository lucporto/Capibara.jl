using Serialization
using CAPIBARA
using Ket
using MosekTools

ρ = deserialize("examples/random_states.dat")
lower_visibility = deserialize("examples/lower_cr_pol162sc.dat")
Ma = measurements_icosahedron()
Mb = measurements_polyhedronisme(136)
for i ∈ eachindex(ρ)
    if lower_visibility[i] ≤ 1 - 1e-7
        println("Computing LHV visibility of state $i...")
        lower1 = visibility_nonlocality_lp(ρ[i], Ma, Mb; solver = Mosek.Optimizer)
        lower2 = visibility_nonlocality_lp(ρ[i], Mb, Ma; solver = Mosek.Optimizer)
        lower_visibility[i] = max(lower1, lower2)
        println("State $i has visibility ≥ $(lower_visibility[i])\n")
    end
end
serialize("examples/lower_lhv_lp_ico_136pol.dat", lower_visibility)