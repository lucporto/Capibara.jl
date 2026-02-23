"""
    steering_assemblage(ρ::AbstractMatrix, M::Vector{<:Vector{<:AbstractMatrix}})

Applies the dichotomic measurements `M` on Alice's share of a bipartite state `ρ` to form a steering assemblage.
"""
function steering_assemblage(ρ::AbstractMatrix, M::AbstractVector{<:AbstractVector{<:AbstractMatrix}})
    return [Hermitian(partial_trace(kron(M[x][a], I(2)) * ρ, 1, [2, 2])) for a ∈ 1:2, x ∈ eachindex(M)]
end
export steering_assemblage

"""
    shrinking_factor(vertices::AbstractVector{<:AbstractVector{T}}) where {T<:Real}

Computes the radius of the largest sphere contained in the polytope formed by `vertices`.
"""
function shrinking_factor(vertices::AbstractVector{<:AbstractVector{T}}) where {T<:Real}
    return Polyhedra.maximum_radius_with_center(
        Polyhedra.doubledescription(Polyhedra.vrep(vertices)),
        zero(vertices[1])
    )
end
shrinking_factor(all_ρ::AbstractVector{<:AbstractMatrix}) = shrinking_factor(map(ρ -> bloch_vector(ρ)[2:end], all_ρ))
shrinking_factor(all_Aax::AbstractVector{<:Measurement}) = shrinking_factor(reduce(vcat, all_Aax))
export shrinking_factor
