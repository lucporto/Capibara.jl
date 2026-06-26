"""
    visibility_nonlocality_lp(
    ρ::AbstractMatrix{T1},
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{T3}}} = measurements_icosahedron();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    verbose = false,
    time_limit = 0.,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2, T3))}
) where {T1<:Number,T2<:Number,T3<:Number}

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden variable model for all dichotomic measurements using a linear programming-based method (see reference below).
The quality of this bound is dictated by the sets of measurements `M_A` and `M_B`.
By default, `noise = Id/2 ⊗ Trₐ(ρ)`.

Other arguments:
- `upper`: if `true`, computes instead an upper bound for such an `η`.
- `verbose`: determines whether solver output is printed.
- `time_limit`: if `time_limit > 0` sets the corresponding time limit (in seconds) for the solver.
- `solver`: determines the solver for the underlying linear program. 
"""
function visibility_nonlocality_lp(
    ρ::AbstractMatrix{T1},
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{T3}}} = measurements_icosahedron();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    verbose = false,
    time_limit = 0.,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2, T3))}
) where {T1<:Number,T2<:Number,T3<:Number}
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

function visibility_nonlocality_fw(
    ρ::AbstractMatrix{T1},
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{T3}}} = measurements_icosahedron();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    tol = 1e-10,
) where {T1<:Number,T2<:Number,T3<:Number}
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
    lower_bound, upper_bound, lhv_model, _ = BellPolytopes.nonlocality_threshold(FC, 0, 1.1; marg=true, o=FC_noise, digits=5)

    FC_lhv_model = sum(lhv_model[λ][1] * lhv_model[λ][2] for λ ∈ eachindex(lhv_model))
    error_matrix = lower_bound * FC + (1 - lower_bound) * FC_noise - FC_lhv_model
    ϵ = dot(error_matrix, error_matrix)
    ϵ > tol && @warn "The LHV model found by the Frank-Wolfe algorithm is at a distance $ϵ of the noisy behavior"
    if upper
        return upper_bound
    else
        return lower_bound
    end 
end
export visibility_nonlocality_fw

function _visibility_nonlocality_behaviour_lp(
    FP::Array{T1,4},
    noise::Array{T2, 4} = fill(1/prod(size(FP)[1:2]), size(FP));
    upper=false,
    verbose = false,
    time_limit = 0.,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))}
) where {T1<:Real, T2<:Real}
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
            return Ket._solver_type(promote_type(T1, T2))(1.1)
        else
            return Ket._solver_type(promote_type(T1, T2))(0.)
        end
    end
end
