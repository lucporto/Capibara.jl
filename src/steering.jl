function steering_visibility_lp(
    ρ::AbstractMatrix,
    M::Vector{<:Vector{<:AbstractMatrix}} = icosahedron_measurements(),
    polytope::Vector{<:AbstractMatrix} = bloch_operator.(spherical_covering_polytope(612));
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2,2])),
    upper = false,
    certificate = false,
    solver = Mosek.Optimizer
)
    m = length(M)
    o = length(M[1])
    n = length(polytope)

    if !upper
        s = shrinking_factor(M)
        M = [dichotomic_measurement(bloch_operator(bloch_vector(M[x][1])/s)) for x ∈ 1:m]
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
        partial_trace(kron(M[x][a], I(2)) * noisy_ρ, 1, [2,2]) .== sum(p[i][a, x] * Matrix(polytope[i]) for i ∈ 1:n)
    )
    upper && @constraint(model, η ≤ 2)

    @objective(model, Max, η)

    optimize!(model)
    primal_status(model) == FEASIBLE_POINT || throw(error(raw_status(model)))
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
    ρ::AbstractMatrix, 
    M::Vector{<:Vector{<:AbstractMatrix}} = icosahedron_measurements(); 
    noise = I(4)/4,
    tol = 10^-8, 
    max_iter = 1000,
    solver = Mosek.Optimizer
)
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

function steering_visibility_sdp(
    ρ::AbstractMatrix, 
    M::Vector{<:Vector{<:AbstractMatrix}} = icosahedron_measurements(); 
    noise::AbstractMatrix = I(4)/4, 
    upper = false,
    certificate = false,
    solver = Mosek.Optimizer
)
    m = length(M)
    N = 2^m
    if !upper
        s = shrinking_factor(M)
        M = [dichotomic_measurement(bloch_operator(bloch_vector(M[x][1])/s)) for x ∈ 1:m]
    end

    model = Model(solver)
    set_silent(model)

    @variable(model, η)
    σ = [@variable(model, [1:2, 1:2] ∈ HermitianPSDCone()) for _ ∈ 1:N]

    lhs_model = [[zero(eltype(σ[1])) for _ ∈ 1:2, _ ∈ 1:2] for _ ∈ 1:2, _ ∈ 1:m]
    for λ ∈ 1:N
        strategy = digits(λ; base = 2, pad = m)
        for x ∈ 1:m
            a = strategy[x] + 1
            for i ∈ 1:2, j ∈ 1:2
                add_to_expression!(lhs_model[a, x][i,j], σ[λ][i,j])
            end
        end
    end

    @constraint(
        model, 
        ineq[a ∈ 1:2, x ∈ 1:m], 
        Hermitian(partial_trace(kron(M[x][a], I(2)) * (η * ρ + (1 - η) * noise), 1, [2,2])) == Hermitian(lhs_model[a, x])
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
export steering_visibility_sdp

function steering_visibility_cr(ρ::AbstractMatrix, polytope::Vector{<:Vector{<:Real}} = spherical_covering_polytope(92); upper = false, solver = Mosek.Optimizer)
    if upper 
        polytope = polytope/shrinking_factor(polytope)
    end
    normals, offsets = all_planes(polytope)

    F = kron(I(2), sqrt(inv(partial_trace(ρ, 1, [2, 2]))))
    ρ = F * ρ * F
    ρ ./= tr(ρ)

    a = bloch_vector(partial_trace(ρ, 2, [2,2]))
    T = Matrix{Float64}(undef, 3, 3)
    for i ∈ 1:3, j ∈ 1:3
            T[i, j] = real(tr(ρ * kron(pauli(i), pauli(j))))
    end

    model = Model(solver)
    set_silent(model)

    @variable(model, r)
    @variable(model, probs[eachindex(polytope)] .>= 0)

    b = [
        @expression(
            model,
            sum(
                probs[j] * abs(-offsets[i] + normals[i]' * polytope[j]) / norm(-offsets[i] * a + T * normals[i]) for
                j ∈ eachindex(polytope)
            )
        ) for i ∈ eachindex(normals)
    ]
    @constraint(model, [i in eachindex(normals)], b[i] ≥ r)
    @constraint(model, sum(probs) == 1)
    @constraint(model, sum(probs[j] * polytope[j] for j ∈ eachindex(polytope)) .== 0)

    @objective(model, Max, r)

    optimize!(model)
    is_solved_and_feasible(model) || error(raw_status(model))
    return objective_value(model)
end
steering_visibility_cr(ρ::AbstractMatrix, polytope::Vector{<:AbstractMatrix}; upper = false, solver = Mosek.Optimizer) = critical_radius(ρ, bloch_vector.(polytope); upper, solver)
export steering_visibility_cr

#Given three points in 3d, returns the plane that passes through them
function plane(points::Vector{<:Vector{<:Real}})
    a = points[2] - points[1]
    b = points[3] - points[1]
    normal = cross(a, b)
    offset = dot(points[1], normal)
    return normal, offset
end

#Given a finite set of points, returns all triples composed of such points
function all_triples(points::AbstractVector{T}) where {T}
    n = length(points)
    triples = Vector{Vector{T}}(undef, binomial(n, 3))
    count = 1
    for i ∈ 1:(n-2)
        for j ∈ (i+1):(n-1)
            for k ∈ (j+1):n
                triples[count] = [points[i], points[j], points[k]]
                count += 1
            end
        end
    end
    return triples
end

#Given a finite set of points in 3d, all_planes gets all the planes that pass through at least three of those points
function all_planes(points::Vector{Vector{T}}) where {T<:Real}
    triples = all_triples(points)
    n = length(triples)
    normals = Vector{Vector{T}}(undef, n)
    offsets = Vector{T}(undef, n)
    for i ∈ 1:n
        normals[i], offsets[i] = plane(triples[i])
    end
    return normals, offsets
end
