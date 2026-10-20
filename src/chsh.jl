"""
    max_chsh(ρ::AbstractMatrix{T}) where {T}

Uses the Horodecki criterion to compute the maximal violation of the Clauser-Horne-Shimony-Holt (CHSH) inequality for the state `ρ`.

Reference: Horodecki, Horodecki, Horodecki, [Phys. Lett. A (1995)](https://doi.org/10.1016/0375-9601(95)00214-N)
"""
function max_chsh(ρ::AbstractMatrix{T}) where {T}
    @assert size(ρ) == (4, 4)
    C = @SMatrix [real(dot(pauli(complex(T), [i, j]), ρ)) for i ∈ 1:3, j ∈ 1:3]
    λ = eigvals(Symmetric(C * C'))
    S = 2*sqrt(λ[3] + λ[2])
    return S
end
export max_chsh

"""
    visibility_chsh(ρ::AbstractMatrix; noise = I(4)/4, atol = 1e-10)

Computes the maximum `η` ∈ [0, 1] for which `η * ρ + (1 - η) * noise` does not violate the CHSH inequality.
The noise is assumed not to violate the CHSH inequality, and defaults to the maximally mixed state.
"""
function visibility_chsh(ρ::AbstractMatrix; noise = I(4)/4, atol = 1e-10)
    @assert size(ρ) == (4, 4)
    is_separable(ρ) && return 1.0
    lower = 0.0
    upper = 1.0
    while upper - lower > atol
        η = (lower + upper) / 2
        (η == lower || η == upper) && break
        if max_chsh(η * ρ + (1 - η) * noise) ≤ 2
            lower = η
        else
            upper = η
        end
    end
    return lower
end
export visibility_chsh
