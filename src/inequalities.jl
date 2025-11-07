function unsteerable_bound(W::Matrix{<:AbstractMatrix})
    k, m = size(W)
    bound = typemin(Float64)
    for λ ∈ 1:k^m
        strategy = digits(λ; base = k, pad = m)
        op = sum(W[strategy[x] + 1, x] for x ∈ 1:m)
        temp = maximum(eigvals(op))
        if temp > bound
            bound = temp
        end
    end
    return bound
end
export unsteerable_bound

function optimize_measurements(
    ρ::AbstractMatrix{T},
    W::Matrix{<:AbstractMatrix};
    return_measurements = true,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T <: Number}
    k, m = size(W)

    model = Model(solver)
    set_silent(model)

    M = [[@variable(model, [1:2, 1:2] ∈ HermitianPSDCone()) for a ∈ 1:k] for x ∈ 1:m]
    σ = [@expression(model, partial_trace(kron(M[x][a], I(2)) * ρ, 1, [2,2])) for a ∈ 1:k, x ∈ 1:m]
    @constraint(model, [x ∈ 1:m], sum(M[x]) == I(2))
    @objective(model, Max, real(dot(σ, W)))
    
    optimize!(model) 
    is_solved_and_feasible(model) || error(raw_status(model))
    if return_measurements
        return objective_value(model), broadcast(x -> value.(x), M)
    else
        return objective_value(model)
    end
end
export optimize_measurements
