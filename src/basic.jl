function bloch_operator(v::AbstractVector{T}) where {T <: Real}
    length(v) != 3 && throw(ArgumentError("v must be 3-dimensional"))
    return Hermitian(pauli(Complex{T}, 0) / 2 + sum(v[i] * pauli(Complex{T}, i) / 2 for i ∈ 1:3))
end
export bloch_operator

function bloch_vector(A::AbstractMatrix)
    size(A) != (2,2) && throw(ArgumentError("A must be 2x2"))
    !(A ≈ A') && throw(ArgumentError("A must be hermitian"))
    !(tr(A) ≈ 1) && throw(ArgumentError("A must have unit trace"))
    T = eltype(A) 
    if T <: Real
        T = Complex{T}
    end
    return [real(tr(pauli(T, i) * A)) for i ∈ 1:3]
end
export bloch_vector

function dichotomic_measurement(A::AbstractMatrix)
    return [A, I(size(A, 1)) - A]
end
export dichotomic_measurement

function shrinking_factor(vertices::Vector{<:Vector{<:Real}})
    return Polyhedra.maximum_radius_with_center(Polyhedra.doubledescription(Polyhedra.vrep(vertices)), [0, 0, 0])
end
shrinking_factor(all_ρ::Vector{<:AbstractMatrix}) = shrinking_factor(bloch_vector.(all_ρ))
shrinking_factor(all_Aax::Vector{<:Measurement}) = shrinking_factor(reduce(vcat, all_Aax))
export shrinking_factor

function assemblage(ρ::AbstractMatrix, M::Vector{<:Vector{<:AbstractMatrix}})
    return [Hermitian(partial_trace(kron(M[x][a], I(2)) * ρ, 1, [2,2])) for a ∈ 1:2, x ∈ eachindex(M)]
end
export assemblage
