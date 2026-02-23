function steering_visibility_lp(
    ρ::AbstractMatrix{T},
    M::Vector{<:Vector{<:AbstractMatrix}} = measurements_icosahedron(),
    polytope::Vector{<:AbstractMatrix} = bloch_operator.(polytope_spherical_covering(612));
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    certificate = false,
    solver = HiGHS.Optimizer
) where {T<:Number}
    m = length(M)
    o = length(M[1])
    n = length(polytope)

    if upper
        s = shrinking_factor(polytope)
        polytope = bloch_operator.(bloch_vector.(polytope)/s)
    else
        s = shrinking_factor(M)
        M = [povm_dichotomic(bloch_operator(bloch_vector(M[x][1])/s)) for x ∈ 1:m]
    end

    model = Model(solver)
    set_silent(model)

    p = [@variable(model, [1:o, 1:m], lower_bound = 0.0) for _ ∈ 1:n]
    @variable(model, η)
    @variable(model, π[1:n] .>= 0)

    noisy_ρ = @expression(model, η * ρ + (1 - η) * noise)

    @constraint(model, [i in 1:n, x ∈ 1:m], sum(p[i][a, x] for a ∈ 1:o) == π[i])
    @constraint(
        model,
        ineq[a in 1:o, x ∈ 1:m],
        partial_trace(kron(M[x][a], I(2)) * noisy_ρ, 1, [2, 2]) .== sum(p[i][a, x] * polytope[i] for i ∈ 1:n)
    )
    upper && @constraint(model, η ≤ 2)

    @objective(model, Max, η)
    optimize!(model)
    primal_status(model) == FEASIBLE_POINT || error(raw_status(model))
    is_solved_and_feasible(model) || @warn("Something went wrong, but the answer is feasible: $(raw_status(model))")

    if certificate
        if upper
            return objective_value(model), -dual.(ineq)
        else
            return objective_value(model), value.(p)
        end
    else
        return objective_value(model)
    end
end
export steering_visibility_lp

#Only upper bounds!
function steering_visibility_seesaw(
    ρ::AbstractMatrix{T},
    M::Vector{<:Vector{<:AbstractMatrix}} = measurements_icosahedron();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    tol = 10^-8,
    max_iter = 1000,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T<:Number}
    η_old, W = steering_visibility_sdp(ρ, M; noise, upper = true, certificate = true, solver)
    η_new = 0
    improvement = 2 * tol
    n_iter = 0
    while (improvement > tol) && (n_iter < max_iter)
        _, M = optimize_measurements(ρ, W)
        η_new, W = steering_visibility_sdp(ρ, M; noise, upper = true, certificate = true, solver)
        improvement = abs(η_new - η_old)
        n_iter += 1
        η_old = η_new
    end
    return η_new
end
export steering_visibility_seesaw

#Review this function and think about whether it is worth using incompatibility_robustness from Ket
#I think it is not, because of the noise models we are dealing with
function visibility_steering_sdp(
    ρ::AbstractMatrix{T},
    M::Vector{<:Vector{<:AbstractMatrix}} = measurements_icosahedron();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    certificate = false,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T<:Number}
    m = length(M)
    N = 2^m
    if !upper
        s = shrinking_factor(M)
        #Do we want warnings here?
        M = [povm_dichotomic(bloch_operator(bloch_vector(M[x][1])/s)) for x ∈ 1:m]
    end

    model = Model(solver)
    set_silent(model)

    @variable(model, η)
    σ = [@variable(model, [1:2, 1:2] ∈ HermitianPSDCone()) for _ ∈ 1:N]

    lhs_model = [[zero(typeof(σ[1][1])) for _ ∈ 1:2, _ ∈ 1:2] for _ ∈ 1:2, _ ∈ 1:m]
    for λ ∈ 1:N
        strategy = digits(λ-1; base = 2, pad = m)
        for x ∈ 1:m
            a = strategy[x] + 1
            add_to_expression!.(lhs_model[a, x], σ[λ])
        end
    end

    @constraint(
        model,
        ineq[a ∈ 1:2, x ∈ 1:m],
        Hermitian(partial_trace(kron(M[x][a], I(2)) * (η * ρ + (1 - η) * noise), 1, [2, 2])) ==
        Hermitian(lhs_model[a, x])
    )

    @objective(model, Max, η)
    optimize!(model)
    is_solved_and_feasible(model) || error(raw_status(model))
    if certificate
        if upper
            return objective_value(model), -dual.(ineq)
        else
            return objective_value(model), value.(σ)
        end
    else
        return objective_value(model)
    end
end
export visibility_steering_sdp

"""
    visibility_steering_cr(
        ρ::AbstractMatrix{T},
        polytope::Vector{SVector{3, T2}} = polytope_spherical_covering(92);
        upper = false,
        solver = Hypatia.Optimizer{Ket._solver_type(T)}) 

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) Id ⊗ Trₐ(ρ)` admits a local hidden state model for all dichotomic measurements.
If `upper = true`, computes an upper bound for such an `η`.

Reference: Ngyuen et. al, [arxiv:1808.09349](https://arxiv.org/abs/1808.09349)
"""
function visibility_steering_cr(
    ρ::AbstractMatrix{T},
    polytope::AbstractVector{SVector{3,T2}} = polytope_spherical_covering(92);
    upper = false,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T<:Number,T2<:Real}
    n = length(polytope)
    if upper
        s = shrinking_factor(polytope)
        polytope = polytope ./ s
    end

    F = kron(I(2), sqrt(inv(partial_trace(ρ, 1, [2, 2]))))
    ρ = F * ρ * F
    ρ ./= tr(ρ)

    a = @SVector [real(dot(partial_trace(ρ, 2, [2, 2]), pauli(i))) for i ∈ 1:3]
    C = @SMatrix [real(dot(ρ, kron(pauli(i), pauli(j)))) for i ∈ 1:3, j ∈ 1:3]

    model = Model(solver)
    set_silent(model)

    @variable(model, r)
    @variable(model, probs[1:n] ≥ 0)

    for i ∈ 1:(n-2), j ∈ (i+1):(n-1), k ∈ (j+1):n
        normal, offset = plane(polytope[i], polytope[j], polytope[k])
        inv_denom = inv(norm(C * normal - offset * a))
        @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[l] for l ∈ 1:n) ≥ r)
    end
    @constraint(model, sum(probs) == 1)
    for i ∈ 1:3
        @constraint(model, sum(probs[j] * polytope[j][i] for j ∈ 1:n) == 0)
    end

    @objective(model, Max, r)
    optimize!(model)
    is_solved_and_feasible(model) || error(raw_status(model))
    return objective_value(model)
end
function visibility_steering_cr(
    ρ::AbstractMatrix{T},
    polytope::AbstractVector{<:AbstractVector{T2}};
    upper = false,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T<:Number,T2<:Real}
    all(v -> length(v) == 3, polytope) || throw(ArgumentError("The elements of polytope must be vectors of length 3"))
    return visibility_steering_cr(ρ, SVector{3,T2}.(polytope); upper, solver)
end
function visibility_steering_cr(
    ρ::AbstractMatrix{T},
    polytope::AbstractVector{<:AbstractMatrix};
    upper = false,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T<:Number}
    R = real(T)
    vertices = Vector{SVector{3,R}}(undef, length(polytope))
    for i ∈ eachindex(polytope)
        b = bloch_vector(polytope[i])
        vertices[i] = SVector{3,R}(b[2], b[3], b[4])
    end
    return visibility_steering_cr(ρ, vertices; upper, solver)
end
export visibility_steering_cr

#Given three points in 3d, returns the plane that passes through them (in the form dot(normal, x) = offset)
function plane(p1::SVector{3,<:Real}, p2::SVector{3,<:Real}, p3::SVector{3,<:Real})
    a = p2 - p1
    b = p3 - p1
    normal = cross(a, b)
    offset = dot(p1, normal)
    return normal, offset
end

function visibility_steering_cr_dual(
    ρ::AbstractMatrix{T},
    polytope::AbstractVector{SVector{3,T2}} = polytope_spherical_covering(92);
    upper = false,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T<:Number,T2<:Real}
    n = length(polytope)
    if upper
        s = shrinking_factor(polytope)
        polytope = polytope ./ s
    end

    F = kron(I(2), sqrt(inv(partial_trace(ρ, 1, [2, 2]))))
    ρ = F * ρ * F
    ρ ./= tr(ρ)

    a = @SVector [real(dot(partial_trace(ρ, 2, [2, 2]), pauli(i))) for i ∈ 1:3]
    C = @SMatrix [real(dot(ρ, kron(pauli(i), pauli(j)))) for i ∈ 1:3, j ∈ 1:3]

    model = Model(solver)
    set_silent(model)

    @variable(model, x ≥ 0)
    @variable(model, y[1:3])
    @variable(model, z[1:binomial(n, 3)] ≥ 0)

    f = Matrix{Float64}(undef, length(z), n)
    q = 1
    for i ∈ 1:(n-2), j ∈ (i+1):(n-1), k ∈ (j+1):n
        normal, offset = plane(polytope[i], polytope[j], polytope[k])
        inv_denom = inv(norm(C * normal - offset * a))
        for p ∈ eachindex(polytope)
            f[q, p] = abs(dot(normal, polytope[p]) - offset) * inv_denom
        end
        q += 1
    end
    for i ∈ 1:n
        @constraint(
            model,
            x + dot(y, polytope[1] - polytope[i]) + sum(z[q] * (f[q, 1] - f[q, i]) for q ∈ axes(f, 1)) ≥ 0
        )
    end
    @constraint(model, sum(z) == 1)

    @objective(model, Min, x + dot(y, polytope[1]) + sum(z[q] * f[q, 1] for q ∈ axes(f, 1)))
    optimize!(model)
    is_solved_and_feasible(model) || error(raw_status(model))
    return objective_value(model)
end
export visibility_steering_cr_dual
