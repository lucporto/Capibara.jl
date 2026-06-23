function visibility_nonlocality_lp(
    ρ::AbstractMatrix{T1},
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{T3}}} = measurements_icosahedron();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    verbose = false,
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
    noise = tensor_probability(noise, newM_A, newM_B)
    return _visibility_nonlocality_behaviour_lp(FP, noise; verbose, solver)
end
export visibility_nonlocality_lp

function _visibility_nonlocality_behaviour_lp(
    FP::Array{T1,4},
    noise::Array{T2, 4} = fill(1/prod(size(FP)[1:2]), size(FP));
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))}
) where {T1<:Real, T2<:Real}
    ins = size(FP)[3:4]
    if ins[1] < ins[2]
        ins = ins[[2, 1]]
        FP = permutedims(FP, [2, 1, 4, 3])
        noise = permutedims(noise, [2, 1, 4, 3])
    end
    num_strategies = 2^ins[2]

    model = Model(solver)
    verbose || set_silent(model)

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

    @objective(model, Max, η)
    optimize!(model)
    is_solved_and_feasible(model) || @warn raw_status(model)
    return objective_value(model)
end

function visibility_nonlocality_fw(
    ρ::AbstractMatrix{T1},
    M_A::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron(),
    M_B::AbstractVector{<:AbstractVector{<:AbstractMatrix{T3}}} = measurements_icosahedron();
    upper = false,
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
    FC = tensor_correlation(ρ, newM_A, newM_B)
    lower_bound, upper_bound, _, _ = BellPolytopes.nonlocality_threshold(BellPolytopes.move_marg(FC), 0, 1.1; digits=5)
    if upper
        return upper_bound
    else
        return lower_bound
    end 
end
export visibility_nonlocality_fw
