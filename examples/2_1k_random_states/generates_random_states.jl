using Ket
using Serialization

n = 1000
ρ = [random_state(4) for _ in 1:n]
serialize("examples/1_1k_random_states/1k_random_states.dat", ρ)