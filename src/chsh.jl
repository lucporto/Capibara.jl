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
