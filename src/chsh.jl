#Computes the maximum value of a CHSH of a given state (Horodecki criterion)
function max_chsh(ρ::AbstractMatrix)
    T = [dot(kron(pauli(i), pauli(j)), ρ) for i in 1:3, j in 1:3]
    λ = sort(abs.(eigvals(T*transpose(T))))
    S = 2sqrt(λ[end] + λ[end-1])
    return S
end
export max_chsh

#function chsh_visibility(ρ::AbstractMatrix; noise::AbstractMatrix = I(4)/4)
#    if max_chsh(ρ) <= 2
#        return 1.
#    end
#   #What is the best way of doing this?
#   #using Roots
#    f(η) = max_chsh(η*ρ + (1 - η) * noise) - 2
#    η_range = (0.0001, 1.)
#    return find_zero(f, η_range)
#end
#export chsh_visibility
