function shrinking_factor(vertices::Vector{<:AbstractVector{<:Real}})
    return Polyhedra.maximum_radius_with_center(Polyhedra.doubledescription(Polyhedra.vrep(vertices)), [0, 0, 0])
end
shrinking_factor(all_ρ::Vector{<:AbstractMatrix}) = shrinking_factor([bloch_vector(ρ)[2:end] for ρ ∈ all_ρ])
shrinking_factor(all_Aax::Vector{<:Measurement}) = shrinking_factor(reduce(vcat, all_Aax))
export shrinking_factor

function assemblage(ρ::AbstractMatrix, M::Vector{<:Vector{<:AbstractMatrix}})
    return [Hermitian(partial_trace(kron(M[x][a], I(2)) * ρ, 1, [2, 2])) for a ∈ 1:2, x ∈ eachindex(M)]
end
export assemblage
