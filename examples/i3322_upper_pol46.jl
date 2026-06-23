using Serialization
using Ket
using CAPIBARA

ρ = deserialize("examples/random_states.dat")
i3322 = tensor_probability(game_inn22(), (2,2,3,3))
i3322_upper = deserialize("examples/i3322_upper_ico.dat")
M = measurements_polyhedronisme(46)
for i ∈ eachindex(ρ)
    if i3322_upper[i] > 1
        println("Improving upper bound on the i3322 value of $i state...")
        i3322_upper[i] = inequality_score_upper(ρ[i], i3322, M)
        println("State $i has i3322 value ≤ $(i3322_upper[i])\n")
    end
end
serialize("examples/i3322_upper_pol46.dat", i3322_upper)