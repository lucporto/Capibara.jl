using Serialization
using Ket
using CAPIBARA

ρ = deserialize("examples/random_states.dat")
i3322 = tensor_probability(game_inn22(), (2,2,3,3))
i3322_upper = zeros(length(ρ))
M = measurements_icosahedron()
for i ∈ eachindex(ρ)
    println("Computing upper bound on the i3322 value of $i state...")
    i3322_upper[i] = inequality_score_upper(ρ[i], i3322, M)
    println("State $i has i3322 value ≤ $(i3322_upper[i])\n")
end
serialize("examples/i3322_upper_ico.dat", i3322_upper)