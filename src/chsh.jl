"""
    max_chsh(ρ::AbstractMatrix{T}) where {T}

Uses the Horodecki criterion to compute the maximal violation of the Clauser-Horne-Shimony-Holt (CHSH) inequality for the state `ρ`.

Reference: Horodecki, Horodecki, Horodecki, [Phys. Lett. A (1995)](https://doi.org/10.1016/0375-9601(95)00214-N)
"""
function max_chsh(ρ::AbstractMatrix{T}) where {T}
    C = @SMatrix [real(dot(pauli(complex(T), [i, j]), ρ)) for i ∈ 1:3, j ∈ 1:3]
    λ = eigvals(Symmetric(C * C'))
    S = 2*sqrt(λ[3] + λ[2])
    return S
end
export max_chsh

#What is the best way to implement visibility_nonlocality_chsh ?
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
