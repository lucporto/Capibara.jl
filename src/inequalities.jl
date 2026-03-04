"""
    unsteerable_bound(W::AbstractMatrix{<:AbstractMatrix{T}})

Computes the unsteerable bound of a bipartite steering witness `W`.
"""
function unsteerable_bound(W::AbstractMatrix{<:AbstractMatrix{T}}) where {T<:Number}
    k, m = size(W)
    n = size(W[1, 1], 1)

    op = zeros(T, n, n)
    strategy = Vector{Int}(undef, m)
    bound = typemin(real(T))
    for λ ∈ 0:(k^m-1)
        digits!(strategy, λ; base = k)
        fill!(op, zero(T))
        for x ∈ 1:m
            op .+= W[strategy[x]+1, x]
        end
        temp = eigmax(Hermitian(op))
        if temp > bound
            bound = temp
        end
    end
    return bound
end
export unsteerable_bound

"""
    optimize_measurements(ρ::AbstractMatrix{T1}, W::AbstractMatrix{<:AbstractMatrix{T2}}; return_measurements = true)

Computes the maximum value of the steering witness `W` with the given state `ρ`.
If `return_measurements = true`, also returns the optimal measurements.
"""
function optimize_measurements(
    ρ::AbstractMatrix{T1},
    W::AbstractMatrix{<:AbstractMatrix{T2}};
    return_measurements = true
) where {T1<:Number,T2<:Number}
    ρ = permute_systems(ρ, [2, 1], [2, 2])
    W_reduced = steering_assemblage(ρ, collect.(eachcol(W)))
    score = zero(real(promote_type(T1, T2)))
    if return_measurements
        M = [[Hermitian(zeros(promote_type(T1, T2), 2, 2)) for a ∈ axes(W, 1)] for x ∈ axes(W, 2)]
        for x ∈ axes(W, 2)
            score += tr(W_reduced[2, x])
            Δ_W = W_reduced[1, x] - W_reduced[2, x]
            eig_decomp = eigen(Δ_W)
            max_eig = eig_decomp.values[end]
            if max_eig < 0
                M[x][1] = 0
            else
                trΔ_W = tr(Δ_W)
                if max_eig < trΔ_W
                    M[x][1] = I(2)
                    score += trΔ_W
                else
                    M[x][1] = ketbra(eig_decomp.vectors[:, end])
                    score += max_eig
                end
            end
            M[x][2] = I(2) - M[x][1]
        end
        return score, M
    else
        for x ∈ axes(W, 2)
            Δ_W = W_reduced[1, x] - W_reduced[2, x]
            score += max(0, tr(Δ_W), eigmax(Δ_W)) + tr(W_reduced[2,x])
        end
        return score
    end
    
end
export optimize_measurements
