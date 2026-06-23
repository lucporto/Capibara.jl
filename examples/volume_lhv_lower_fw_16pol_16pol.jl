using Serialization
using CAPIBARA
using Ket

ρ = deserialize("examples/random_states.dat")
lower_visibility = deserialize("examples/lower_lhv_lp_ico_136pol.dat")
M = measurements_polyhedronisme(16)
for i ∈ eachindex(ρ)
    if lower_visibility[i] ≤ 1 - 1e-7
        println("Computing LHV visibility of state $i...")
        new_visibility = visibility_nonlocality_fw(ρ[i], M, M; upper=true) #upper only for testing error
        if new_visibility > lower_visibility[i]
            lower_visibility[i] = new_visibility
            println("State $i has visibility ≥ $(lower_visibility[i])\n")
        else
            println("The Frank-Wolf method has not improved the visibility ≥ $(lower_visibility[i])\n")
        end
    end
end
serialize("examples/lower_lhv_fw_16pol_16pol.dat", lower_visibility)