function local_visibility(
    ρ::AbstractMatrix{T},
    σ_local::Vector{<:AbstractMatrix};
    noise::AbstractMatrix = I(4)/4,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T<:Number}
    n = length(σ_local)

    model = Model(solver)
    set_silent(model)

    η = @variable(model)

    Λ_a1 = [@variable(model, [1:4, 1:4] in HermitianPSDCone()) for _ ∈ 1:n]
    Λ_a2 = [@variable(model, [1:4, 1:4] in HermitianPSDCone()) for _ ∈ 1:n]
    Λ_b1 = [@variable(model, [1:4, 1:4] in HermitianPSDCone()) for _ ∈ 1:n]
    Λ_b2 = [@variable(model, [1:4, 1:4] in HermitianPSDCone()) for _ ∈ 1:n]

    @variable(model, q_a[1:n] .≥ 0)
    @variable(model, q_b[1:n] .≥ 0)

    Λ_a = [@expression(model, Λ_a1[i] + partial_transpose(Λ_a2[i], 2, [2, 2])) for i ∈ 1:n]
    Λ_b = [@expression(model, Λ_b1[i] + partial_transpose(Λ_b2[i], 1, [2, 2])) for i ∈ 1:n]

    σ_Λa = @expression(
        model,
        sum([
            partial_trace(kron(I(2), partial_transpose(σ_local[i], 1, [2, 2]))*kron(Λ_a[i], I(2)), 2, [2, 2, 2]) for
            i ∈ 1:n
        ])
    )
    σ_Λb = @expression(
        model,
        sum([
            partial_trace(kron(partial_transpose(σ_local[i], 2, [2, 2]), I(2))*kron(I(2), Λ_b[i]), 2, [2, 2, 2]) for
            i ∈ 1:n
        ])
    )

    σ_PPT = @expression(model, Hermitian(η * ρ + (1 - η) * noise - σ_Λa - σ_Λb))

    for i ∈ 1:n
        @constraint(model, partial_trace(Λ_a[i], 1, [2, 2]) .== q_a[i] * I(2)/2)
        @constraint(model, partial_trace(Λ_b[i], 2, [2, 2]) .== q_b[i] * I(2)/2)
    end
    @constraint(model, σ_PPT ∈ HermitianPSDCone())
    @constraint(model, partial_transpose(σ_PPT, 2, [2, 2]) ∈ HermitianPSDCone())

    @objective(model, Max, η)

    optimize!(model)

    is_solved_and_feasible(model) || error(raw_status(model))
    return objective_value(model)
end
export local_visibility

# SD: not sure if we agreed on a name here
function local_bound_mip(FP::AbstractArray{T,4}; solver = HiGHS.Optimizer) where {T<:Real}
    oA, oB, mA, mB = size(FP)
    model = Model(solver)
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
    @objective(model, Max, dot(FP, DS))
    optimize!(model)
    is_solved_and_feasible(model) || @warn raw_status(model)
    return objective_value(model), value.(DS)
end
export local_bound_mip
