"""
    steering_assemblage(
        ρ::AbstractMatrix{T1},
        M::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}},
        dims::AbstractVector{<:Integer} = Ket._equal_sizes(ρ))

Applies the measurements `M` on Alice's share of a bipartite state `ρ` to form a steering assemblage.
"""
function steering_assemblage(
    ρ::AbstractMatrix{T1},
    M::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}},
    dims::AbstractVector{<:Integer} = Ket._equal_sizes(ρ)
) where {T1,T2}
    dA = dims[1]
    dB = dims[2]
    m = length(M)
    o = length(M[1])
    @assert all(x -> x == o, length.(M)) #Assumes measurements with the same number of outcomes
    T = promote_type(T1, T2)
    σ = Matrix{Hermitian{T,Matrix{T}}}(undef, o, m)
    for x ∈ 1:m, a ∈ 1:o
        A = zeros(T, dB, dB)
        for j ∈ 1:dB, i ∈ 1:j, k ∈ 1:dA, l ∈ 1:dA
            A[i, j] += M[x][a][k, l] * ρ[dB*(l-1)+i, dB*(k-1)+j]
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
function shrinking_factor(vertices::AbstractVector{<:AbstractVector})
    return Polyhedra.maximum_radius_with_center(
        Polyhedra.doubledescription(Polyhedra.vrep(vertices)),
        zero(vertices[1])
    )
end
function shrinking_factor(all_ρ::AbstractVector{<:AbstractMatrix{T}}) where {T}
    d = size(all_ρ[1], 1)
    return shrinking_factor([bloch_vector(ρ, gellmann(T, d))[2:end] for ρ ∈ all_ρ])
end
shrinking_factor(all_Aax::AbstractVector{<:Vector{<:AbstractMatrix}}) = shrinking_factor(reduce(vcat, all_Aax))
export shrinking_factor
