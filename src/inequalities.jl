"""
    unsteerable_bound(W::AbstractMatrix{<:AbstractMatrix{T}})

Computes the maximum value of `dot(σ, W)` for unsteerable assemblages `σ`.
"""
function unsteerable_bound(W::AbstractMatrix{<:AbstractMatrix{T}}) where {T}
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
    local_bound_mip(G::AbstractArray{<:Real,4}; solver = HiGHS.Optimizer)

Computes the local bound of a Bell functional `G`` using a mixed-integer programming-based method.
"""
function local_bound_mip(G::AbstractArray{<:Real,4}; return_strategy = false, verbose = false, solver = HiGHS.Optimizer)
    oA, oB, mA, mB = size(G)
    model = Model(solver)
    verbose || set_silent(model)
    # deterministic strategy
    @variable(model, DS[1:oA, 1:oB, 1:mA, 1:mB], Bin)
    for x ∈ 1:mA, y ∈ 1:mB
        # normalisation
        @constraint(model, sum(DS[:, :, x, y]) == 1)
        # no-signalling
        if x > 1
            for b ∈ 1:oB
                @constraint(model, sum(DS[:, b, x, y]) == sum(DS[:, b, 1, y]))
            end
        end
        if y > 1
            for a ∈ 1:oA
                @constraint(model, sum(DS[a, :, x, y]) == sum(DS[a, :, x, 1]))
            end
        end
    end
    @objective(model, Max, dot(G, DS))
    optimize!(model)
    is_solved_and_feasible(model) || @warn raw_status(model)
    if return_strategy
        return objective_value(model), value.(DS)
    else
        return objective_value(model)
    end
end
export local_bound_mip

"""
    inequality_score_steering(ρ::AbstractMatrix{T1}, W::AbstractMatrix{<:AbstractMatrix{T2}}; return_measurements = false)

Computes the maximum value of the steering witness `W` with the given state `ρ`.
That is, finds the measurements `M` such that the expression `dot(σ, W)` where `σ[a, x] = Trₐ(M[x][a] ⊗ I ρ)` is maximized.
If `return_measurements = true`, also returns the measurements `M`.
"""
function inequality_score_steering(
    ρ::AbstractMatrix{T1},
    W::AbstractMatrix{<:AbstractMatrix{T2}};
    return_measurements = false
) where {T1,T2}
    @assert size(ρ) == (4,4)
    @assert size(W, 1) == 2
    ρ = permute_systems(ρ, [2, 1], [2, 2])
    W_reduced = steering_assemblage(ρ, eachcol(W))
    M = [[Hermitian(zeros(promote_type(T1, T2), 2, 2)) for _ ∈ axes(W, 1)] for _ ∈ axes(W, 2)]
    _optimize_measurements!(W_reduced, M)
    score = sum(real(dot(M[x][a], W_reduced[a, x])) for a ∈ 1:2, x ∈ axes(W, 2))
    if return_measurements
        return score, M
    else
        return score
    end
end
export inequality_score_steering

"""
    inequality_score_seesaw(
    ρ::AbstractMatrix{T1},
    G::AbstractArray{T2, 4},
    Ma::Vector{<:AbstractVector{<:AbstractMatrix{T3}}};
    min_increase = 1e-5,
    max_iter = 20,
    return_measurements = false,
    verbose = false
) where {T1,T2<:Real,T3}

Computes a lower bound on the maximum value of the Bell functional `G` with the given state `ρ` using the seesaw heuristic.
That is, searches for the measurements `A` and `B` such that `p[a, b, x, y] = Tr(A[x][a] ⊗ B[y][b] ρ)` maximizes `dot(p, G)`.
`Ma` is the initial guess for Alice's measurements.

Other arguments:
- `min_increase`: determines minimal increase so that the algorithm executes a new iteration.
- `max_iter`: determines the maximal number of iterations of the algorithm.
- `return_measurements`: if `true`, returns the measurements `A` and `B`.
- `verbose`: if `true`, prints the value of the functional at each step of the algorithm.

Reference: Pál and Vértesi, [arXiv:1006.3032](https://arxiv.org/abs/1006.3032)
"""
function inequality_score_seesaw(
    ρ::AbstractMatrix{T1},
    G::AbstractArray{T2, 4},
    Ma::Vector{<:AbstractVector{<:AbstractMatrix{T3}}};
    min_increase = 1e-5,
    max_iter = 20,
    return_measurements = false,
    verbose = false
) where {T1,T2<:Real,T3}
    @assert size(ρ) == (4, 4)
    @assert size(G, 1) == size(G, 2) == 2
    T = complex(promote_type(T1, T2, T3))
    scenario = size(G)
    ins = scenario[3:4]
    ρ_swapped = permute_systems(ρ, [2, 1])
    Ma = [[Hermitian(Matrix{T}(M)) for M ∈ measurement] for measurement ∈ Ma]
    Mb = [[Hermitian(zeros(T, 2, 2)) for _ ∈ 1:2] for _ ∈ 1:ins[2]]

    old_score = typemin(real(T))
    local σ_a, σ_b, Wa, Wb, new_score
    i = 1
    while true
        σ_a = steering_assemblage(ρ, Ma)
        Wb = [sum(G[a, b, x, y] * σ_a[a, x] for a ∈ 1:2, x ∈ 1:ins[1]) for b ∈ 1:2, y ∈ 1:ins[2]]
        _optimize_measurements!(Wb, Mb)
        σ_b = steering_assemblage(ρ_swapped, Mb)
        Wa = [sum(G[a, b, x, y] * σ_b[b, y] for b ∈ 1:2, y ∈ 1:ins[2]) for a ∈ 1:2, x ∈ 1:ins[1]]
        _optimize_measurements!(Wa, Ma)
        new_score = dot(tensor_probability(ρ, Ma, Mb), G)
        if (new_score - old_score) ≤ min_increase || i ≥ max_iter
            break
        end
        verbose && println(new_score)
        old_score = new_score
        i += 1
    end
    return return_measurements ? (new_score, Ma, Mb) : new_score
end

"""
    inequality_score_seesaw(
    ρ::AbstractMatrix{T1},
    G::AbstractArray{T2, 4};
    n_trials = 100,
    min_increase = 1e-5,
    max_iter = 20,
    return_measurements = false,
    verbose = false
) where {T1,T2<:Real}

Computes a lower bound on the maximum value of the Bell functional `G` with the given state `ρ` using the seesaw heuristic.
That is, searches for the measurements `A` and `B` such that `p[a, b, x, y] = Tr(A[x][a] ⊗ B[y][b] ρ)` maximizes `dot(p, G)`.
Returns the best score found across all runs.

Other arguments:
- `n_trials`: total number of trials.
- `min_increase`: determines minimal increase so that the algorithm executes a new iteration.
- `max_iter`: determines the maximal number of iterations of the algorithm.
- `return_measurements`: if `true`, returns the measurements `A` and `B`.
- `verbose`: if `true`, prints the value of the functional at each step of the algorithm.

Reference: Pál and Vértesi, [arXiv:1006.3032](https://arxiv.org/abs/1006.3032)
"""
function inequality_score_seesaw(
    ρ::AbstractMatrix{T1},
    G::AbstractArray{T2, 4};
    n_trials = 100,
    min_increase = 1e-5,
    max_iter = 20,
    return_measurements = false,
    verbose = false
) where {T1,T2<:Real}
    T = complex(promote_type(T1, T2))
    scenario = size(G)
    ins = scenario[3:4]
    Ma = measurements_half_fibonacci(T, ins[1])
    score, Ma, Mb = inequality_score_seesaw(ρ, G, Ma; min_increase, max_iter, return_measurements = true, verbose)
    for _ ∈ 2:n_trials
        tmp_score, tmp_Ma, tmp_Mb = inequality_score_seesaw(ρ, G, measurements_projective_random(T, ins[1]); min_increase, max_iter, return_measurements = true, verbose)
        if tmp_score > score
            score, Ma, Mb = tmp_score, tmp_Ma, tmp_Mb
        end
    end
    return return_measurements ? (score, Ma, Mb) : score
end
export inequality_score_seesaw

"""
    inequality_score_outer(
    ρ::AbstractMatrix{T1},
    G::AbstractArray{T2, 4},
    Ma::AbstractVector{<:AbstractVector{<:AbstractMatrix{T3}}} = measurements_icosahedron()
) where {T1, T2<:Real, T3}

Computes an upper bound on the maximum value of the Bell functional `G` with the given state `ρ`.
That is, computes a value greater than `dot(p, G)` for any `p[a, b, x, y] = Tr(A[x][a] ⊗ B[y][b] ρ)` where `A` and `B` are any valid measurements. 
"""
function inequality_score_outer(
    ρ::AbstractMatrix{T1},
    G::AbstractArray{T2, 4},
    Ma::AbstractVector{<:AbstractVector{<:AbstractMatrix{T3}}} = measurements_icosahedron()
) where {T1, T2<:Real, T3}
    @assert size(ρ) == (4, 4)
    @assert size(G, 1) == size(G, 2) == 2
    scenario = size(G)
    ins = scenario[3:4]

    s = shrinking_factor(Ma)
    newM = [[Ma[x][a] / s + (1-1/s)*tr(Ma[x][a])*I(2)/2 for a ∈ eachindex(Ma[x])] for x ∈ eachindex(Ma)]
    anti_newM = [[newM[x][2], newM[x][1]] for x ∈ eachindex(newM)]
    ids = [[Ma[1][1] + Ma[1][2], 0 * Ma[1][1]], [0 * Ma[1][1], Ma[1][1] + Ma[1][2]]]
    ext_newM = vcat(newM, anti_newM, ids)

    max_score = typemin(real(promote_type(T1, T2, T3)))
    current_M = [similar(ext_newM[1]) for _ ∈ 1:ins[1]]
    for idx in CartesianIndices(ntuple(_ -> length(ext_newM), ins[1]))
        for j ∈ 1:ins[1]
            current_M[j] = ext_newM[idx.I[j]]
        end
        σ = steering_assemblage(ρ, current_M)
        W = [sum(G[a, b, x, y] * σ[a, x] for a ∈ 1:2, x ∈ 1:ins[1]) for b ∈ 1:2, y ∈ 1:ins[2]]
        current_score = _compute_inequality_score(W)
        if current_score > max_score
            max_score = current_score
        end
    end
    return max_score
end
export inequality_score_outer

"""
    visibility_inequality_seesaw(
        ρ::AbstractMatrix{<:Number},
        G::AbstractArray{<:Real, 4},
        bound = bound_local(G);
        noise = I(4)/4,
        atol = 1e-5,
        score_atol = 1e-10,
        n_trials = 100,
        min_increase = 1e-5,
        max_iter = 20,
        return_measurements = false,
        verbose = false)

Computes `η_upper` such that for any `η > η_upper`, the state `η * ρ + (1 - η) * noise` violates the inequality `dot(p, G) ≤ bound`.
The inequality `G` must have two outcomes per party.
The default noise is the maximally mixed state.

Other arguments:
- `atol`: precision of the returned visibility.
- `score_atol`: a score must exceed `bound + score_atol` to count as a violation.
- `n_trials`: total number of see-saw trials at each tested visibility.
- `min_increase`, `max_iter`: convergence controls for each see-saw search.
- `return_measurements`: if `true`, returns `(η, M_A, M_B)` with measurements witnessing violation at the returned `η`, or `(1.0, nothing, nothing)` if none is found.
- `verbose`: prints each tested visibility and score.
"""
function visibility_inequality_seesaw(
    ρ::AbstractMatrix{<:Number},
    G::AbstractArray{<:Real, 4},
    bound = bound_local(G);
    noise::AbstractMatrix{<:Number} = I(4)/4,
    atol = 1e-5,
    score_atol = 1e-10,
    n_trials::Integer = 100,
    min_increase = 1e-5,
    max_iter = 20,
    return_measurements = false,
    verbose = false
)
    if is_separable(ρ)
        return return_measurements ? (1.0, nothing, nothing) : 1.0
    end
    score, M_A, M_B = inequality_score_seesaw(ρ, G; n_trials, min_increase, max_iter, return_measurements = true)
    verbose && println("η = 1.0, score = $score")
    if score ≤ bound + score_atol
        return return_measurements ? (1.0, nothing, nothing) : 1.0
    end

    lower = 0.0
    upper = 1.0
    while upper - lower > atol
        η = (lower + upper) / 2
        (η == lower || η == upper) && break
        score, current_A, current_B = inequality_score_seesaw(η * ρ + (1 - η) * noise, G; n_trials, min_increase, max_iter, return_measurements = true)
        verbose && println("η = $η, score = $score")
        if score > bound + score_atol
            upper = η
            M_A, M_B = current_A, current_B
        else
            lower = η
        end
    end
    return return_measurements ? (upper, M_A, M_B) : upper
end
export visibility_inequality_seesaw

"""
    visibility_inequality_outer(
        ρ::AbstractMatrix{<:Number},
        G::AbstractArray{<:Real, 4},
        bound = bound_local(G),
        M::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron();
        noise::AbstractMatrix{<:Number} = I(4)/4,
        atol = 1e-5,
        score_atol = 1e-10,
        verbose = false)

Computes `η_lower` such that for any `η ≤ η_lower`, the state `η * ρ + (1 - η) * noise` does not violate the Bell inequality `dot(p, G) ≤ bound`.
The inequality `G` must have two outcomes per party, and `noise` must be separable.
The default noise is the maximally mixed state.

Other arguments:
- `atol`: stopping width of the bisection interval, not the error of the outer approximation.
- `score_atol`: a score must exceed `bound + score_atol` to count as a violation.
- `verbose`: prints each tested visibility and score.
"""
function visibility_inequality_outer(
    ρ::AbstractMatrix{<:Number},
    G::AbstractArray{<:Real, 4},
    bound = bound_local(G),
    Ma::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron();
    noise::AbstractMatrix{<:Number} = I(4)/4,
    atol = 1e-5,
    score_atol = 1e-10,
    verbose = false
)
    (is_separable(ρ)) && return 1.0
    score = inequality_score_outer(ρ, G, Ma)
    verbose && println("η = 1.0, score = $score")
    score ≤ bound + score_atol && return 1.0

    lower = 0.0
    upper = 1.0
    while upper - lower > atol
        η = (lower + upper) / 2
        (η == lower || η == upper) && break
        score = inequality_score_outer(η * ρ + (1 - η) * noise, G, Ma)
        verbose && println("η = $η, score = $score")
        if score ≤ bound + score_atol
            lower = η
        else
            upper = η
        end
    end
    return lower
end
function visibility_inequality_outer(
    ρ::AbstractMatrix{<:Number},
    G::AbstractArray{<:Real, 4},
    Ma::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}};
    noise::AbstractMatrix{<:Number} = I(4)/4,
    atol = 1e-5,
    score_atol = 1e-10,
    verbose = false
)
    return visibility_inequality_outer(ρ, G, bound_local(G), Ma; noise, atol, score_atol, verbose)
end
export visibility_inequality_outer

"""
    _compute_inequality_score(σ::AbstractMatrix{<:AbstractMatrix{T}}) where {T})

Computes the optimal value of the expression `sum(dot(M[x][a], σ[a, x]) for a ∈ 1:2, x ∈ axes(σ, 2))` for valid measurements `M`.
"""
function _compute_inequality_score(σ::AbstractMatrix{<:AbstractMatrix{T}}) where {T}
    score = zero(real(T))
    for x ∈ axes(σ, 2)
        Δ_σ = Hermitian(σ[1, x] - σ[2, x])
        score += max(0, tr(Δ_σ), eigmax(Δ_σ)) + tr(Hermitian(σ[2, x]))
    end
    return score
end

"""
    _optimize_measurements!(
    σ::AbstractMatrix{<:AbstractMatrix},
    M::AbstractVector{<:AbstractVector{<:AbstractMatrix}}
)

Finds the measurements `M` that maximize the expression `sum(dot(M[x][a], σ[a, x]) for a ∈ 1:2, x ∈ axes(σ, 2))`.
"""
function _optimize_measurements!(
    σ::AbstractMatrix{<:AbstractMatrix},
    M::AbstractVector{<:AbstractVector{<:AbstractMatrix}}
)
    for x ∈ axes(σ, 2)
        Δ_σ = Hermitian(σ[1, x] - σ[2, x])
        eig_decomp = eigen(Δ_σ)
        max_eig = eig_decomp.values[end]
        if max_eig ≥ 0
            trΔ_σ = tr(Δ_σ)
            if max_eig < trΔ_σ
                M[x][1].data .= I(2)
            else
                M[x][1] = ketbra(eig_decomp.vectors[:, end])
            end
        else
            M[x][1].data .= 0
        end
        M[x][2] = I(2) - M[x][1]
        cleanup!.(M[x])
    end
end

#useful for visibility_steering_seesaw
function _inequality_score_sdp(
    ρ::AbstractMatrix{<:Number},
    W::AbstractMatrix{<:AbstractMatrix{<:Number}};
    return_measurements = false,
    verbose = false,
    solver = Hypatia.Optimizer
)
    o, m = size(W)

    model = Model(solver)
    verbose || set_silent(model)

    M = [[@variable(model, [1:2, 1:2] ∈ HermitianPSDCone()) for _ ∈ 1:o] for _ ∈ 1:m]
    σ = @expression(model, steering_assemblage(ρ, M))
    @constraint(model, [x ∈ 1:m], sum(M[x][a] for a ∈ 1:2) == I)
    @objective(model, Max, real(dot(σ, W)))
    optimize!(model)
    is_solved_and_feasible(model) || @warn raw_status(model)
    if return_measurements
        return objective_value(model), broadcast(x -> cleanup!.(value.(x)), M) 
    else
        return objective_value(model)
    end
end
