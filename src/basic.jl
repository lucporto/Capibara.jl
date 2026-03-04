"""
    steering_assemblage(ρ::AbstractMatrix, M::Vector{<:Vector{<:AbstractMatrix}})

Applies the dichotomic measurements `M` on Alice's share of a two-qubit state `ρ` to form a steering assemblage.
"""
function steering_assemblage(
    ρ::AbstractMatrix{T1},
    M::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}}
) where {T1, T2}
    m = length(M)
    T = promote_type(T1, T2)
    σ = Matrix{Hermitian{T, Matrix{T}}}(undef, 2, m)
    for x ∈ 1:m, a ∈ 1:2
        A = zeros(T, 2, 2)
        for j ∈ 1:2, i ∈ 1:j, k ∈ 1:2, l ∈ 1:2
            A[i, j] += M[x][a][k, l] * ρ[2*(l-1)+i, 2*(k-1)+j]
        end
        σ[a, x] = Hermitian(A)
    end
    return σ
end
export steering_assemblage

"""
    shrinking_factor(vertices::AbstractVector{<:AbstractVector{T}})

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
