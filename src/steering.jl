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

"""
    visibility_steering_seesaw(
    ρ::AbstractMatrix{T1},
    M::Vector{<:Vector{<:AbstractMatrix{T2}}} = measurements_icosahedron();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    min_decrease = 10^-5,
    max_iter = 100,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))}
)

Computes an upper bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden state model for `length(M)` dichotomic measurements using a seesaw algorithm.

Reference: Bavaresco, Quintino, Guerini, Maciel, Cavalcanti, Terra Cunha [arXiv:1704.02994](https://arxiv.org/abs/1704.02994)
"""
function visibility_steering_seesaw(
    ρ::AbstractMatrix{T1},
    M::Vector{<:Vector{<:AbstractMatrix{T2}}} = measurements_icosahedron();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    min_decrease = 10^-5,
    max_iter = 20,
    return_variables = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))}
) where {T1<:Number,T2<:Number}
    η_old, W = visibility_steering_sdp(ρ, M; noise, upper = true, return_certificate = true, solver)
    R = typeof(η_old)
    η_new = zero(R)
    decrease = typemax(R)
    n_iter = 0
    while (decrease > min_decrease) && (n_iter < max_iter)
        verbose && println(η_old)
        _, M = inequality_score(ρ, W; return_measurements = true)
        η_new, W = visibility_steering_sdp(ρ, M; noise, upper = true, return_certificate = true, solver)
        decrease = abs(η_new - η_old)
        n_iter += 1
        η_old = η_new
    end
    if return_variables
        return η_new, W, M
    else
        return η_new
    end
end
export visibility_steering_seesaw

"""
    _visibility_steering_assemblage(
        σ::AbstractMatrix{<:AbstractMatrix{T1}},
        σ_noise::AbstractMatrix{<:AbstractMatrix{T2}};
        return_variables = false,
        verbose = false,
        solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))})

Computes the maximum `η` for which the steering assemblage `η * σ + (1 - η) σ_noise` admits a local hidden state model. 
If `σ_noise` is not given, assumes depolarizing noise.
If `return_variables = true`, also returns a local hidden state model and a steering witness.

Reference: Skrzypczyk, Navascues, Cavalcanti, [arXiv:1311.4590](https://arxiv.org/abs/1311.4590)
"""
function _visibility_steering_assemblage(
    σ::AbstractMatrix{<:AbstractMatrix{T1}},
    σ_noise::AbstractMatrix{<:AbstractMatrix{T2}};
    return_variables = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))}
) where {T1<:Number,T2<:Number}
    o, m = size(σ)
    d = size(σ[1], 1)

    model = Model(solver)
    verbose || set_silent(model)

    X = [@variable(model, [1:d, 1:d] ∈ HermitianMatrixSpace()) for a ∈ 1:o, x ∈ 1:m]
    jumpT = typeof(real(1 * X[1, 1][1]))
    lhs = zero(jumpT)
    rhs = zero(jumpT)

    add_to_expression!(lhs, 1)
    for x ∈ 1:m, a ∈ 1:o
        add_to_expression!(lhs, dot(X[a, x], σ[a, x]))
        add_to_expression!(rhs, dot(X[a, x], σ_noise[a, x]))
    end

    @constraint(model, lhs == rhs)
    con = @constraint(
        model,
        [j ∈ CartesianIndices(ntuple(x -> o, m))],
        sum(X[j.I[x], x] for x ∈ 1:m) ∈ HermitianPSDCone()
    )

    @objective(model, Min, lhs)
    optimize!(model)
    is_solved_and_feasible(model) || @warn raw_status(model)
    if return_variables
        return objective_value(model), dual.(con), -value.(X)
    else
        return objective_value(model)
    end
end
function _visibility_steering_assemblage(
    σ::AbstractMatrix{<:AbstractMatrix{T}};
    return_variables = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T<:Number}
    o, m = size(σ)
    d = size(σ[1], 1)
    return _visibility_steering_assemblage(σ, [tr(σ[a, x]) * I(d) / d for a ∈ 1:o, x ∈ 1:m]; return_variables, verbose, solver)
end

"""
    visibility_steering_sdp(
        ρ::AbstractMatrix{T1},
        M::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron();
        noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
        upper = false,
        return_certificate = false,
        verbose = false,
        solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))})

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden state model for all dichotomic measurements using the semidefinite program-based method.
If `upper = true`, computes an upper bound for such an `η`.
If `return_certificate = true`, returns either a local hidden state model (in case `upper = false`), or a steering witness (in case `upper = true`).

References:
- Hirsch, Quintino, Vertési, Pusey, Brunner [arXiv:1512.00262](https://arxiv.org/abs/1512.00262)
- Cavalcanti, Guerini, Rabelo, Skrzypczyk [arXiv:1512.00277](https://arxiv.org/abs/1512.00277)
"""
function visibility_steering_sdp(
    ρ::AbstractMatrix{T1},
    M::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    return_certificate = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))}
) where {T1<:Number,T2<:Number}
    newM = if upper
        M
    else
        s = shrinking_factor(M)
        [[M[x][a] / s + (1-1/s)*tr(M[x][a])*I(2)/2 for a ∈ eachindex(M[x])] for x ∈ eachindex(M)]
    end
    σ = steering_assemblage(ρ, newM)
    σ_noise = steering_assemblage(noise, newM)

    if return_certificate
        η, lhs_model, witness = _visibility_steering_assemblage(σ, σ_noise; return_variables = true, verbose, solver)
        if upper
            return η, witness
        else
            return η, lhs_model
        end
    else
        return _visibility_steering_assemblage(σ, σ_noise; return_variables = false, verbose, solver)
    end
end
export visibility_steering_sdp

"""
    visibility_steering_cr(
        ρ::AbstractMatrix{T},
        polytope::AbstractVector{SVector{3, T2}} = polytope_spherical_covering(92);
        return_model = false,
        upper = false,
        verbose = false,
        solver = Hypatia.Optimizer{Ket._solver_type(T)}) 

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) Id ⊗ Trₐ(ρ)` admits a local hidden state model for all dichotomic measurements using the critical radius method.
If `upper = true`, computes an upper bound for such an `η`.
If `return_model = true`, returns a local hidden state model, based on the states of `polytope`.

Reference: Ngyuen, Nguyen, Gühne, [arXiv:1808.09349](https://arxiv.org/abs/1808.09349)
"""
function visibility_steering_cr(
    ρ::AbstractMatrix{T1},
    polytope::AbstractVector{SVector{3,T2}} = polytope_spherical_covering(92);
    return_model = false,
    upper = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(real(T1), T2))}
) where {T1<:Number,T2<:Real}
    @assert size(ρ) == (4, 4)
    n = length(polytope)
    if upper
        s = shrinking_factor(polytope)
        polytope = polytope ./ s
    end

    F = kron(I(2), sqrt(inv(partial_trace(ρ, 1, [2, 2]))))
    ρ = F * ρ * F
    ρ ./= tr(ρ)

    a = SVector{3}(bloch_vector(partial_trace(ρ, 2, [2, 2]))[2:end])
    C = @SMatrix [real(dot(ρ, pauli(T1, [i, j]))) for i ∈ 1:3, j ∈ 1:3]

    model = Model(solver)
    verbose || set_silent(model)

    @variable(model, r)
    @variable(model, probs[1:n] ≥ 0)

    normal = zeros(T2, 3)
    for i ∈ 1:n, j ∈ (i+1):n, k ∈ (j+1):n
        offset = plane!(normal, polytope[i], polytope[j], polytope[k])
        inv_denom = inv(norm(C * normal - offset * a))
        @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[l] for l ∈ 1:n) ≥ r)
    end
    @constraint(model, sum(probs) == 1)
    for i ∈ 1:3
        @constraint(model, sum(probs[j] * polytope[j][i] for j ∈ 1:n) == 0)
    end

    @objective(model, Max, r)
    optimize!(model)
    is_solved_and_feasible(model) || @warn raw_status(model)
    (!upper && return_model) && return objective_value(model), value.(probs)
    return objective_value(model)
end
function visibility_steering_cr(
    ρ::AbstractMatrix{T1},
    polytope::AbstractVector{<:AbstractVector{T2}};
    return_model = false,
    upper = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(real(T1), T2))}
) where {T1<:Number,T2<:Real}
    @assert all(v -> length(v) == 3, polytope)
    return visibility_steering_cr(ρ, SVector{3,T2}.(polytope); return_model, upper, verbose, solver)
end
function visibility_steering_cr(
    ρ::AbstractMatrix{T1},
    polytope::AbstractVector{<:AbstractMatrix{T2}};
    return_model = false,
    upper = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(real(promote_type(T1, T2)))}
) where {T1<:Number,T2<:Number}
    @assert all(v -> size(v) == (2, 2), polytope)
    R = real(promote_type(T1, T2))
    vertices = Vector{SVector{3,R}}(undef, length(polytope))
    for i ∈ eachindex(polytope)
        b = bloch_vector(polytope[i])
        vertices[i] = SVector{3,R}(b[2], b[3], b[4])
    end
    return visibility_steering_cr(ρ, vertices; return_model, upper, verbose, solver)
end
export visibility_steering_cr

#Given three three-dimensional vectors, returns the plane that passes through them (in the form dot(normal, x) = offset)
function plane!(normal, p1::SVector{3,<:Real}, p2::SVector{3,<:Real}, p3::SVector{3,<:Real})
    normal[1] = (p2[2]-p1[2])*(p3[3]-p1[3])-(p2[3]-p1[3])*(p3[2]-p1[2])
    normal[2] = (p2[3]-p1[3])*(p3[1]-p1[1])-(p2[1]-p1[1])*(p3[3]-p1[3])
    normal[3] = (p2[1]-p1[1])*(p3[2]-p1[2])-(p2[2]-p1[2])*(p3[1]-p1[1])
    return dot(p1, normal)
end
