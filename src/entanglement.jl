"""
    is_separable(ρ::AbstractMatrix)

Determines if a two-qubit state `ρ` is separable by checking if its partial transpose is positive semidefinite.
"""
function is_separable(ρ::AbstractMatrix{T}) where {T <:Number}
    @assert size(ρ) == (4, 4)
    return eigmin(partial_transpose(Hermitian(ρ), 1, [2, 2])) ≥ -Ket._rtol(T)
end
export is_separable

"""
    visibility_entanglement(ρ::AbstractMatrix; noise = I(4)/4, atol = 1e-12)

Computes the maximum `η` ∈ [0, 1] for which `η * ρ + (1 - η) * noise` is separable.
The noise is assumed to be a separable state, and defaults to the maximally mixed state.

`atol` controls the bisection interval width. The separability test uses a separate
eigenvalue tolerance, so `atol` does not guarantee the same accuracy in the returned visibility.
"""
function visibility_entanglement(ρ::AbstractMatrix{T}; noise = I(4)/4, atol = 1e-12) where {T <:Number}
    @assert size(ρ) == (4, 4)
    noise_t = partial_transpose(Hermitian(noise), 1, [2, 2])
    eigmin(noise_t) ≥ -Ket._rtol(T) || throw(ArgumentError("Noise must be a separable state."))
    
    ρ_t = partial_transpose(Hermitian(ρ), 1, [2, 2])
    eigmin(ρ_t) ≥ -Ket._rtol(T) && return 1.0

    lower = 0.0
    upper = 1.0
    while upper - lower > atol
        η = (lower + upper) / 2
        (η == lower || η == upper) && break
        if eigmin(η * ρ_t + (1 - η) * noise_t) ≥ -Ket._rtol(T)
            lower = η
        else
            upper = η
        end
    end
    return lower
end
export visibility_entanglement
