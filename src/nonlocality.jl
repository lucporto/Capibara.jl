"""
    visibility_nonlocality_lp(
    ρ::AbstractMatrix{T1},
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{T3}}} = measurements_polyhedronisme(136);
    noise::AbstractMatrix = I(4)/4,
    upper = false,
    verbose = false,
    time_limit = 0,
    solver = HiGHS.Optimizer)

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden variable model for all dichotomic measurements using a linear programming-based method (see reference below).
The quality of this bound is dictated by the sets of measurements `M_A` and `M_B`.
By default, `noise = Id/4`.

Other arguments:
- `upper`: if `true`, computes instead an upper bound for such an `η`.
- `verbose`: determines whether solver output is printed.
- `time_limit`: if `time_limit > 0` sets the corresponding time limit (in seconds) for the solver.
- `solver`: determines the solver for the underlying linear program.

References:
- Hirsch, Quintino, Vertési, Pusey, Brunner [arXiv:1512.00262](https://arxiv.org/abs/1512.00262)
- Cavalcanti, Guerini, Rabelo, Skrzypczyk [arXiv:1512.00277](https://arxiv.org/abs/1512.00277)
"""
function visibility_nonlocality_lp(
    ρ::AbstractMatrix{<:Number},
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_polyhedronisme(136);
    noise::AbstractMatrix{<:Number} = I(4)/4,
    upper = false,
    verbose = false,
    time_limit = 0,
    solver = HiGHS.Optimizer
)
    @assert size(ρ) == (4, 4)
    is_separable(ρ) && return 1.0
    if !upper
        s_A = shrinking_factor(M_A)
        s_B = shrinking_factor(M_B)
        newM_A = [[M_A[x][a] / s_A + (1-1/s_A)*tr(M_A[x][a])*I(2)/2 for a ∈ eachindex(M_A[x])] for x ∈ eachindex(M_A)]
        newM_B = [[M_B[y][b] / s_B + (1-1/s_B)*tr(M_B[y][b])*I(2)/2 for b ∈ eachindex(M_B[y])] for y ∈ eachindex(M_B)]
    else
        newM_A = M_A
        newM_B = M_B
    end
    FP = tensor_probability(ρ, newM_A, newM_B)
    FP_noise = tensor_probability(noise, newM_A, newM_B)
    return _visibility_nonlocality_behaviour_lp(FP, FP_noise; upper, verbose, time_limit, solver)
end
export visibility_nonlocality_lp

"""
    visibility_nonlocality_fw(
    ρ::AbstractMatrix{<:Number},
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_polyhedronisme(16),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_polyhedronisme(16);
    noise::AbstractMatrix = I(4)/4,
    upper = false,
    marg = true,
    time_limit = 120,
    digits = 5,
    tol = 1e-10)

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden variable model for all dichotomic measurements using a Frank-Wolfe algorithm (see reference below).
The quality of this bound is dictated by the sets of measurements `M_A` and `M_B`.
By default, `noise = Id/4`.

Other arguments:
- `upper`: if `true`, returns a heuristic upper bound and the corresponding inequality. This upper bound is not granted to be correct, an inequality is also returned to verify the result. For separable inputs, returns `(1.0, nothing)`.
- `marg`: if `false`, the algorithm does not consider the single party correlators.
- `time_limit`: sets the corresponding time limit (in seconds) for the algorithm.
- `digits`: number of digits of the computed answer, `5` by default.

Reference: Designolle, Iommazzo, Besançon, Knebel, Gelß, Pokutta [arXiv:2302.04721](https://arxiv.org/abs/2302.04721)
"""
function visibility_nonlocality_fw(
    ρ::AbstractMatrix{T},
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_polyhedronisme(16),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_polyhedronisme(16);
    noise::AbstractMatrix{<:Number} = I(4)/4,
    upper = false,
    marg = true,
    time_limit = 120,
    digits = 5,
    tol = 10Base.rtoldefault(real(T)),
    kwargs...
) where {T<:Number}
    @assert size(ρ) == (4, 4)
    if is_separable(ρ)
        return upper ? (1.0, nothing) : 1.0
    end
    if !upper
        s_A = shrinking_factor(M_A)
        s_B = shrinking_factor(M_B)
        newM_A = [[M_A[x][a] / s_A + (1-1/s_A)*tr(M_A[x][a])*I(2)/2 for a ∈ eachindex(M_A[x])] for x ∈ eachindex(M_A)]
        newM_B = [[M_B[y][b] / s_B + (1-1/s_B)*tr(M_B[y][b])*I(2)/2 for b ∈ eachindex(M_B[y])] for y ∈ eachindex(M_B)]
    else
        newM_A = M_A
        newM_B = M_B
    end
    FC = BellPolytopes.move_marg(tensor_correlation(ρ, newM_A, newM_B))
    FC_noise = BellPolytopes.move_marg(tensor_correlation(noise, newM_A, newM_B))
    lower_bound, upper_bound, lhv_model, ineq = BellPolytopes.nonlocality_threshold(FC, 0, 1.1; marg, o=FC_noise, time_limit, digits, epsilon=tol, kwargs...)

    if upper
        isnothing(ineq) && return 1.0, nothing
        return upper_bound, tensor_probability(BellPolytopes.move_marg(ineq, 1))
    else
        FC_lhv_model = sum(lhv_model[λ][1] * lhv_model[λ][2] for λ ∈ eachindex(lhv_model))
        error_matrix = lower_bound * FC + (1 - lower_bound) * FC_noise - FC_lhv_model
        ϵ = dot(error_matrix, error_matrix)
        ϵ > 2tol && @warn "The LHV model found by the Frank-Wolfe algorithm is at square distance $ϵ of the noisy behavior"
        return lower_bound
    end 
end
export visibility_nonlocality_fw

"""
    visibility_nonlocality_posmap(
    ρ::AbstractMatrix{<:Number},
    σ_local::Vector{<:AbstractMatrix{<:Number}};
    noise::AbstractMatrix = I(4)/4,
    verbose = false,
    solver = Hypatia.Optimizer)

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden variable model for all dichotomic measurements using the local states `σ_local`.
By default, `noise = Id/4`.

Other arguments:
- `verbose`: determines whether solver output is printed.
- `solver`: determines the solver for the underlying semidefinite program.

Reference: Villegas-Aguilar et al. [arXiv:2309.06501](https://arxiv.org/abs/2309.06501)
"""
function visibility_nonlocality_posmap(
    ρ::AbstractMatrix{<:Number},
    σ_local::Vector{<:AbstractMatrix{<:Number}};
    noise::AbstractMatrix{<:Number} = I(4)/4,
    verbose = false,
    solver = Hypatia.Optimizer
)
    @assert size(ρ) == (4, 4)
    is_separable(ρ) && return 1.0
    n = length(σ_local)

    model = Model(solver)
    verbose || set_silent(model)

    @variable(model, η)
    @variable(model, q_a[1:n] ≥ 0)
    @variable(model, q_b[1:n] ≥ 0)
    Λ_a1 = [@variable(model, [1:4, 1:4] in HermitianPSDCone()) for _ ∈ 1:n]
    Λ_a2 = [@variable(model, [1:4, 1:4] in HermitianPSDCone()) for _ ∈ 1:n]
    Λ_b1 = [@variable(model, [1:4, 1:4] in HermitianPSDCone()) for _ ∈ 1:n]
    Λ_b2 = [@variable(model, [1:4, 1:4] in HermitianPSDCone()) for _ ∈ 1:n]

    #Choi matrices for maps acting on Alice and Bob are defined following different conventions, for convenience when applying them
    Λ_a = [@expression(model, Λ_a1[i] + partial_transpose(Λ_a2[i], 2, [2, 2])) for i ∈ 1:n]
    Λ_b = [@expression(model, Λ_b1[i] + partial_transpose(Λ_b2[i], 1, [2, 2])) for i ∈ 1:n]
    σ_Λa = @expression(model,sum(partial_trace(kron(I(2), partial_transpose(σ_local[i], 1, [2, 2]))*kron(Λ_a[i], I(2)), 2, [2, 2, 2]) for i ∈ 1:n))
    σ_Λb = @expression(model,sum(partial_trace(kron(partial_transpose(σ_local[i], 2, [2, 2]), I(2))*kron(I(2), Λ_b[i]), 2, [2, 2, 2]) for i ∈ 1:n))
    σ_PPT = @expression(model, Hermitian(η * ρ + (1 - η) * noise - σ_Λa - σ_Λb))

    for i ∈ 1:n
        @constraint(model, partial_trace(Λ_a[i], 1, [2, 2]) .== q_a[i] * I(2)/2)
        @constraint(model, partial_trace(Λ_b[i], 2, [2, 2]) .== q_b[i] * I(2)/2)
    end
    @constraint(model, σ_PPT ∈ HermitianPSDCone())
    @constraint(model, partial_transpose(σ_PPT, 2, [2, 2]) ∈ HermitianPSDCone())

    @objective(model, Max, η)
    optimize!(model)
    is_solved_and_feasible(model) || @warn raw_status(model)
    return objective_value(model)
end
export visibility_nonlocality_posmap

"""
    visibility_nonlocality_finite(
    ρ::AbstractMatrix{<:Number},
    n::Integer,
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron();
    noise::AbstractMatrix{<:Number} = I(4)/4,
    upper = false,
    return_measurements = false,
    solver = HiGHS.Optimizer)

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden variable model for all sets of `n` dichotomic measurements on Alice's side.
The quality of this bound is dictated by the measurements `M_A` and `M_B`.
By default, `noise = Id/4`.

Other arguments:
- `upper`: if `true`, computes instead an upper bound for such an `η`.
- `return_measurements`: if `true`, returns a subset of `M_A` containing `n` measurements for which the resulting behaviour with the state `ρ` has lower nonlocality visibility. For separable inputs, returns the first `n` measurements.
- `solver`: determines the solver for the underlying linear program. 
"""
function visibility_nonlocality_finite(
    ρ::AbstractMatrix{<:Number},
    n::Integer,
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron();
    noise::AbstractMatrix{<:Number} = I(4)/4,
    upper = false,
    return_measurements = false,
    solver = HiGHS.Optimizer
)
    @assert size(ρ) == (4, 4)
    if is_separable(ρ)
        return return_measurements ? (1.0, M_A[1:n]) : 1.0
    end
    if !upper
        s_A = shrinking_factor(M_A)
        s_B = shrinking_factor(M_B)
        newM_A = [[M_A[x][a] / s_A + (1-1/s_A)*tr(M_A[x][a])*I(2)/2 for a ∈ eachindex(M_A[x])] for x ∈ eachindex(M_A)]
        newM_B = [[M_B[y][b] / s_B + (1-1/s_B)*tr(M_B[y][b])*I(2)/2 for b ∈ eachindex(M_B[y])] for y ∈ eachindex(M_B)]
    else
        newM_A = M_A
        newM_B = M_B
    end
    min_η = Inf

    current_M_A = [similar(M_A[1]) for _ ∈ 1:n]
    optimal_idx = zeros(Int, n)
    for idx in combinations(1:length(M_A), n)
        for j ∈ 1:n
            current_M_A[j] = newM_A[idx[j]]
        end
        FP = tensor_probability(ρ, current_M_A, newM_B)
        FP_noise = tensor_probability(noise, current_M_A, newM_B)
        current_η = _visibility_nonlocality_behaviour_lp(FP, FP_noise; upper, solver)
        if current_η < min_η
            optimal_idx = idx
            min_η = current_η
        end
    end
    if return_measurements
        return min_η, M_A[optimal_idx]
    else
        return min_η
    end
end

"""
    visibility_nonlocality_finite(
    ρ::AbstractMatrix{<:Number},
    n_A::Integer,
    n_B::Integer,
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron();
    noise::AbstractMatrix{<:Number} = I(4)/4,
    upper = false,
    return_measurements = false,
    solver = HiGHS.Optimizer)

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden state model for all sets of `n_A` dichotomic measurements on Alice's side and `n_B` dichotomic measurements on Bob's side.
The quality of this bound is dictated by the measurements `M_A` and `M_B`. If only one measurement set is provided, uses it for both Alice and Bob.
By default, `noise = Id/4`.

Other arguments:
- `upper`: if `true`, computes instead an upper bound for such an `η`.
- `return_measurements`: if `true`, returns a subset of `M_A` containing `n_A` measurements and a subset of `M_B` containing `n_B` measurements for which the resulting behaviour with the state `ρ` has lower nonlocality visibility. For separable inputs, returns the first `n_A` and `n_B` measurements, respectively.
- `solver`: determines the solver for the underlying linear program. 
"""
function visibility_nonlocality_finite(
    ρ::AbstractMatrix{<:Number},
    n_A::Integer,
    n_B::Integer,
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}},
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}};
    noise::AbstractMatrix{<:Number} = I(4)/4,
    upper = false,
    return_measurements = false,
    solver = HiGHS.Optimizer
)
    @assert size(ρ) == (4, 4)
    if is_separable(ρ)
        return return_measurements ? (1.0, M_A[1:n_A], M_B[1:n_B]) : 1.0
    end
    if !upper
        s_A = shrinking_factor(M_A)
        s_B = shrinking_factor(M_B)
        newM_A = [[M_A[x][a] / s_A + (1-1/s_A)*tr(M_A[x][a])*I(2)/2 for a ∈ eachindex(M_A[x])] for x ∈ eachindex(M_A)]
        newM_B = [[M_B[y][b] / s_B + (1-1/s_B)*tr(M_B[y][b])*I(2)/2 for b ∈ eachindex(M_B[y])] for y ∈ eachindex(M_B)]
    else
        newM_A = M_A
        newM_B = M_B
    end
    min_η = Inf

    current_M_A = [similar(M_A[1]) for _ ∈ 1:n_A]
    current_M_B = [similar(M_B[1]) for _ ∈ 1:n_B]
    optimal_idx_A = zeros(Int, n_A)
    optimal_idx_B = zeros(Int, n_B)
    for idx_A in combinations(1:length(M_A), n_A)
        for j ∈ 1:n_A
            current_M_A[j] = newM_A[idx_A[j]]
        end
        for idx_B in combinations(1:length(M_B), n_B)
            for j ∈ 1:n_B
                current_M_B[j] = newM_B[idx_B[j]]
            end
            FP = tensor_probability(ρ, current_M_A, current_M_B)
            FP_noise = tensor_probability(noise, current_M_A, current_M_B)
            current_η = _visibility_nonlocality_behaviour_lp(FP, FP_noise; upper, solver)
            if current_η < min_η
                optimal_idx_A = idx_A
                optimal_idx_B = idx_B
                min_η = current_η
            end
        end
    end
    if return_measurements
        return min_η, M_A[optimal_idx_A], M_B[optimal_idx_B]
    else
        return min_η
    end
end
function visibility_nonlocality_finite(
    ρ::AbstractMatrix{<:Number},
    n_A::Integer,
    n_B::Integer,
    M::AbstractVector{<:AbstractVector{<:AbstractMatrix{<:Number}}} = measurements_icosahedron();
    noise::AbstractMatrix{<:Number} = I(4)/4,
    upper = false,
    return_measurements = false,
    solver = HiGHS.Optimizer
)
    return visibility_nonlocality_finite(ρ, n_A, n_B, M, M; noise, upper, return_measurements, solver)
end
export visibility_nonlocality_finite

function _visibility_nonlocality_behaviour_lp(
    FP::Array{<:Real,4},
    noise::Array{<:Real, 4} = fill(1/prod(size(FP)[1:2]), size(FP));
    upper=false,
    verbose = false,
    time_limit = 0.,
    solver = HiGHS.Optimizer
)
    tmp_ins = size(FP)[3:4]
    if tmp_ins[1] < tmp_ins[2]
        tmp_ins = tmp_ins[[2, 1]]::NTuple{2,Int}
        FP = permutedims(FP, [2, 1, 4, 3])
        noise = permutedims(noise, [2, 1, 4, 3])
    end
    ins = tmp_ins
    num_strategies = 2^ins[2]

    model = Model(solver)
    verbose || set_silent(model)
    if time_limit > 0
        set_time_limit_sec(model, time_limit)
    end

    @variable(model, η)
    @variable(model, π[1:num_strategies])
    p = [@variable(model, [1:ins[1]], lower_bound = 0) for _ ∈ 1:num_strategies]

    last_p = [@expression(model, π[λ] - p[λ][x]) for λ ∈ 1:num_strategies, x ∈ 1:ins[1]]
    jumpT = typeof(1 * η)
    local_model = [zero(jumpT) for _ ∈ CartesianIndices(size(FP))]
    base = fill(2, ins[2])
    strategy = Vector{Int}(undef, ins[2])
    for λ ∈ 1:num_strategies
        strategy = Ket._digits(λ - 1; base)
        for y ∈ 1:ins[2]
            b = strategy[y] + 1
            for x ∈ 1:ins[1]
                add_to_expression!(local_model[1, b, x, y], p[λ][x])
                add_to_expression!(local_model[2, b, x, y], last_p[λ, x])
            end
        end
    end

    @constraint(model, η * FP + (1 - η) * noise == local_model)
    @constraint(model, last_p .≥ 0)
    @constraint(model, η ≤ 2)

    @objective(model, Max, η)
    optimize!(model)
    if is_solved_and_feasible(model)
        return objective_value(model)
    else
        @warn raw_status(model)
        if upper
            return 1.0
        else
            return 0.0
        end
    end
end
