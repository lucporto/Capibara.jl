using Ket
using Serialization

n = 10000
ρ = [random_state(4) for _ in 1:n]
serialize("examples/random_states.dat", ρ)