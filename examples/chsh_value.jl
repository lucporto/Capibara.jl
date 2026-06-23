using Serialization
using CAPIBARA

ρ = deserialize("examples/random_states.dat")
chsh_value = zeros(length(ρ))
for i ∈ eachindex(ρ)
    println("Computing CHSH value of $i state...")
    chsh_value[i] = max_chsh(ρ[i])
    println("State $i has CHSH value = $(chsh_value[i])\n")
end
serialize("examples/chsh_value.dat", chsh_value)