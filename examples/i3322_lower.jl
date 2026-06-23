using Serialization
using Ket
using CAPIBARA

ρ = deserialize("examples/random_states.dat")
i3322 = tensor_probability(game_inn22(), (2,2,3,3))
i3322_lower = zeros(length(ρ))
for i ∈ eachindex(ρ)
    println("Computing i3322 value of $i state...")
    i3322_lower[i] = inequality_score_lower(ρ[i], i3322)
    println("State $i has i3322 value ≥ $(i3322_lower[i])\n")
end
serialize("examples/i3322_lower.dat", i3322_lower)