"""
    visibility_steering_cr(
        ρ::AbstractMatrix{T1},
        polytope::AbstractVector{<:AbstractVector{T2}} = polytope_spherical_covering(92);
        upper = false,
        verbose = false,
        solver = HiGHS.Optimizer{Ket._solver_type(promote_type(real(T1), T2))})

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) Id/2 ⊗ Trₐ(ρ)` admits a local hidden state model for all dichotomic measurements using the critical radius method (see reference below).
The quality of this bound is dictated by `polytope`, which is a vector of 3-dimensional vectors used to approximate the unit sphere.
For convenience, the elements of `polytope` can also be specified as the corresponding 2x2 matrices (Bloch operators).

Other arguments:
- `upper`: if `true`, computes instead an upper bound for such an `η`.
- `verbose`: determines whether solver output is printed.
- `solver`: determines the solver for the underlying linear program.

Reference: Ngyuen, Nguyen, Gühne, [arXiv:1808.09349](https://arxiv.org/abs/1808.09349)
"""
function visibility_steering_cr(
    ρ::AbstractMatrix{T1},
    polytope::AbstractVector{<:AbstractVector{T2}} = polytope_spherical_covering(72);
    upper = false,
    verbose = false,
    solver = HiGHS.Optimizer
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
        offset = _plane!(normal, polytope[i], polytope[j], polytope[k])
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
    return objective_value(model)
end
function visibility_steering_cr(
    ρ::AbstractMatrix{T1},
    polytope::AbstractVector{<:AbstractMatrix{T2}};
    upper = false,
    verbose = false,
    solver = HiGHS.Optimizer
) where {T1<:Number,T2<:Number}
    @assert all(v -> size(v) == (2, 2), polytope)
    R = real(promote_type(T1, T2))
    vertices = Vector{SVector{3,R}}(undef, length(polytope))
    for i ∈ eachindex(polytope)
        b = bloch_vector(polytope[i])
        vertices[i] = SVector{3,R}(b[2], b[3], b[4])
    end
    return visibility_steering_cr(ρ, vertices; upper, verbose, solver)
end
export visibility_steering_cr

"""
    visibility_steering_sdp(
        ρ::AbstractMatrix{T1},
        M::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron();
        noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
        upper = false,
        return_witness = false,
        verbose = false,
        solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))})

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden state model for all dichotomic measurements using the semidefinite program-based method (see the references below).
The quality of this bound is dictated by the set of measurements `M`.
By default, `noise = Id/2 ⊗ Trₐ(ρ)`.

Other arguments:
- `upper`: if `true`, computes instead an upper bound for such an `η`.
- `return_witness`: if `true`, returns a steering witness.
- `verbose`: determines whether solver output is printed.
- `solver`: determines the solver for the underlying semidefinite program.

References:
- Hirsch, Quintino, Vertési, Pusey, Brunner [arXiv:1512.00262](https://arxiv.org/abs/1512.00262)
- Cavalcanti, Guerini, Rabelo, Skrzypczyk [arXiv:1512.00277](https://arxiv.org/abs/1512.00277)
"""
function visibility_steering_sdp(
    ρ::AbstractMatrix{T1},
    M::AbstractVector{<:AbstractVector{<:AbstractMatrix{T2}}} = measurements_icosahedron();
    noise::AbstractMatrix{<:Number} = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    return_witness = false,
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
    return _visibility_steering_assemblage(σ, σ_noise; return_witness, verbose, solver)
end
export visibility_steering_sdp

"""
    visibility_steering_finite(
        ρ::AbstractMatrix{T1},
        n::Integer,
        M::Vector{<:Vector{<:AbstractMatrix{T2}}} = measurements_polyhedronisme(16);
        noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
        upper = false,
        return_measurements = false,
        solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))})

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden state model for all sets of `n` dichotomic measurements.
The quality of this bound is dictated by the measurements `M`.
By default, `noise = Id/2 ⊗ Trₐ(ρ)`.

Other arguments:
- `upper`: if `true`, computes instead an upper bound for such an `η`.
- `return_measurements`: if `true`, returns a subset of `M` containing `n` measurements for which the resulting assemblage with the state `ρ` has lower steering visibility.  
- `solver`: determines the solver for the underlying semidefinite program. 

Reference: Bavaresco, Quintino, Guerini, Maciel, Cavalcanti, Terra Cunha, [arXiv:1704.02994](https://arxiv.org/abs/1704.02994)
"""
function visibility_steering_finite(
    ρ::AbstractMatrix{T1},
    n::Integer,
    M::Vector{<:Vector{<:AbstractMatrix{T2}}} = measurements_polyhedronisme(16);
    noise::AbstractMatrix{<:Number} = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    return_measurements = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))}
) where {T1<:Number, T2<:Number}
    newM = if upper
        M
    else
        s = shrinking_factor(M)
        [[M[x][a] / s + (1-1/s)*tr(M[x][a])*I(2)/2 for a ∈ eachindex(M[x])] for x ∈ eachindex(M)]
    end
    min_η = typemax(real(promote_type(T1, T2)))

    current_M = [similar(newM[1]) for _ ∈ 1:n]
    optimal_idx = zeros(Int, n)
    for idx in combinations(1:length(newM), n)
        for j ∈ 1:n
            current_M[j] = newM[idx[j]]
        end
        σ = steering_assemblage(ρ, current_M)
        σ_noise = steering_assemblage(noise, current_M)
        current_η = _visibility_steering_assemblage(σ, σ_noise; solver)
        if current_η < min_η
            optimal_idx = idx
            min_η = current_η
        end
    end
    if return_measurements
        return min_η, M[optimal_idx]
    else
        return min_η
    end
end
export visibility_steering_finite

"""
    visibility_steering_lp(
        ρ::AbstractMatrix{T1},
        M::Vector{<:Vector{<:AbstractMatrix{T2}}} = measurements_polyhedronisme(136),
        polytope::Vector{<:AbstractVector{T3}} = polytope_spherical_covering(272);
        noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
        upper = false,
        verbose = false,
        time_limit = 0.,
        solver = HiGHS.Optimizer{Ket._solver_type(promote_type(T1, T2, T3))})

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden state model for all dichotomic measurements using a linear programming-based method (see reference below).
The quality of this bound is dictated by both the set of measurements `M` and the vector of qubit states `polytope`.
For convenience, the elements of `polytope` can specified by either 2x2 matrices or the corresponding 3-dimensional Bloch vectors.
By default, `noise = Id/2 ⊗ Trₐ(ρ)`.

Other arguments:
- `upper`: if `true`, computes instead an upper bound for such an `η`.
- `verbose`: determines whether solver output is printed.
- `time_limit`: if `time_limit > 0` sets the corresponding time limit (in seconds) for the solver.
- `solver`: determines the solver for the underlying linear program. 

Reference: Porto, Designolle, Pokutta, Quintino, [arXiv:2506.03045](https://arxiv.org/abs/2506.03045)
"""
function visibility_steering_lp(
    ρ::AbstractMatrix{<:Number},
    M::Vector{<:Vector{<:AbstractMatrix{<:Number}}} = measurements_polyhedronisme(81),
    polytope::Vector{<:AbstractVector{<:Number}} = polytope_spherical_covering(162);
    noise::AbstractMatrix{<:Number} = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    verbose = false,
    time_limit = 0.,
    solver = HiGHS.Optimizer
)
    return visibility_steering_lp(ρ, M, bloch_operator.(polytope); noise, upper, verbose, time_limit, solver)
end
function visibility_steering_lp(
    ρ::AbstractMatrix{T1},
    M::Vector{<:Vector{<:AbstractMatrix{T2}}},
    polytope::Vector{<:AbstractMatrix{T3}};
    noise::AbstractMatrix{<:Number} = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    upper = false,
    verbose = false,
    time_limit = 0.,
    solver = HiGHS.Optimizer
) where {T1<:Number, T2<:Number, T3<:Number}
    o = length(M[1]) 
    @assert all(x -> x == o, length.(M)) #Assumes all measurements have the same number of outcomes
    m = length(M)
    n = length(polytope)

    new_polytope = if upper
        s_pol = shrinking_factor(polytope)
        [p / s_pol + (1-1/s_pol)*tr(p)*I(2)/2 for p ∈ polytope]
    else
        polytope
    end

    newM = if upper
        M
    else
        s_M = shrinking_factor(M)
        [[M[x][a] / s_M + (1-1/s_M)*tr(M[x][a])*I(2)/2 for a ∈ eachindex(M[x])] for x ∈ eachindex(M)]
    end

    model = Model(solver)
    verbose || set_silent(model)
    if time_limit > 0
        set_time_limit_sec(model, time_limit)
    end

    p = [@variable(model, [1:o, 1:m], lower_bound = 0.0) for _ ∈ 1:n]
    @variable(model, η)
    @variable(model, π[1:n] .≥ 0)

    noisy_σ = @expression(model, steering_assemblage(η * ρ + (1 - η) * noise, newM))

    @constraint(model, [i in 1:n, x ∈ 1:m], sum(p[i][a, x] for a ∈ 1:o) == π[i])
    @constraint(
        model,
        ineq[a in 1:o, x ∈ 1:m],
        noisy_σ[a, x] .== sum(p[i][a, x] * Matrix(new_polytope[i]) for i ∈ 1:n)
    )
    upper && @constraint(model, η ≤ 2)

    @objective(model, Max, η)
    optimize!(model)
    if is_solved_and_feasible(model)
        return objective_value(model)
    else
        @warn raw_status(model)
        if upper
            return Ket._solver_type(promote_type(T1, T2, T3))(1)
        else
            return Ket._solver_type(promote_type(T1, T2, T3))(0)
        end
    end
end
export visibility_steering_lp

"""
    visibility_steering_seesaw(
    ρ::AbstractMatrix{T1},
    M::Vector{<:Vector{<:AbstractMatrix{T2}}} = measurements_bidu_small();
    noise::AbstractMatrix = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    min_decrease = 10^-5,
    max_iter = 20,
    return_measurements = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))})

Computes a lower bound for the maximum `η` for which `η * ρ + (1 - η) noise` admits a local hidden state model for all sets of `length(M)` dichotomic measurements using a seesaw algorithm (see reference below).
The quality of this bound is dictated by the measurements `M`.
By default, `noise = Id/2 ⊗ Trₐ(ρ)`.

Other arguments:
- `min_decrease`: minimum decrease on the visibility `η` for the alternating optimization procedure to keep going.
- `max_iter`: maximum number of iterations of the alternating optimization procedure.
- `return_measurements`: if `true`, returns a set of measurements that certify the given upper bound.
- `verbose`: determine whether the values for each iteration are printed.
- `solver`: determines the solver for the underlying semidefinite program.  

Reference: Bavaresco, Quintino, Guerini, Maciel, Cavalcanti, Terra Cunha [arXiv:1704.02994](https://arxiv.org/abs/1704.02994)
"""
function visibility_steering_seesaw(
    ρ::AbstractMatrix{T1},
    M::Vector{<:Vector{<:AbstractMatrix{T2}}} = measurements_bidu_small();
    noise::AbstractMatrix{<:Number} = kron(I(2) / 2, partial_trace(ρ, 1, [2, 2])),
    min_decrease = 10^-5,
    max_iter = 20,
    return_measurements = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))}
) where {T1<:Number,T2<:Number}
    η0, W = visibility_steering_sdp(ρ, M; noise, upper = true, return_witness = true, solver)
    local η, M0
    i = 0
    while true
        i += 1
        _, M = _inequality_score_sdp(ρ, W; return_measurements=true, solver) #inequality_score produces some instabilities
        η, W = visibility_steering_sdp(ρ, M; noise, upper = true, return_witness = true, solver)
        if η0 - η ≤ min_decrease || i > max_iter
            if η0 ≤ η
                η = η0
                if i > 1
                    M = M0
                end
            end
            break
        end
        verbose && println(η)
        η0 = η
        M0 = M
    end
    if return_measurements
        return η, M
    else
        return η
    end
end
export visibility_steering_seesaw

"""
    _visibility_steering_assemblage(
        σ::AbstractMatrix{<:AbstractMatrix{T1}},
        σ_noise::AbstractMatrix{<:AbstractMatrix{T2}};
        return_witness = false,
        verbose = false,
        solver = Hypatia.Optimizer{Ket._solver_type(promote_type(T1, T2))})

Computes the maximum `η` for which the steering assemblage `η * σ + (1 - η) σ_noise` admits a local hidden state model. 
If `σ_noise` is not given, assumes depolarizing noise.
If `return_witness = true`, also returns a steering witness.

Reference: Skrzypczyk, Navascues, Cavalcanti, [arXiv:1311.4590](https://arxiv.org/abs/1311.4590)
"""
function _visibility_steering_assemblage(
    σ::AbstractMatrix{<:AbstractMatrix{T1}},
    σ_noise::AbstractMatrix{<:AbstractMatrix{T2}};
    return_witness = false,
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
    @constraint(model,[j ∈ CartesianIndices(ntuple(x -> o, m))], sum(X[j.I[x], x] for x ∈ 1:m) ∈ HermitianPSDCone())

    @objective(model, Min, lhs)
    optimize!(model)
    is_solved_and_feasible(model) || @warn raw_status(model)
    if return_witness
        return objective_value(model), -cleanup!.(value.(X))
    else
        return objective_value(model)
    end
end
function _visibility_steering_assemblage(
    σ::AbstractMatrix{<:AbstractMatrix{T}};
    return_witness = false,
    verbose = false,
    solver = Hypatia.Optimizer{Ket._solver_type(T)}
) where {T<:Number}
    o, m = size(σ)
    d = size(σ[1], 1)
    return _visibility_steering_assemblage(σ, [tr(σ[a, x]) * I(d) / d for a ∈ 1:o, x ∈ 1:m]; return_witness, verbose, solver)
end

"""
    _plane!(normal, p1::AbstractVector{<:Real}, p2::AbstractVector{<:Real}, p3::AbstractVector{<:Real})

Computes the plane that passes through the three 3-dimnsional real vector `p1`, `p2` and `p3`.
The vector normal to the place is stored in `normal`, and the function returns `dot(p1, normal)`.
"""
function _plane!(normal, p1::AbstractVector{<:Real}, p2::AbstractVector{<:Real}, p3::AbstractVector{<:Real})
    normal[1] = (p2[2]-p1[2])*(p3[3]-p1[3])-(p2[3]-p1[3])*(p3[2]-p1[2])
    normal[2] = (p2[3]-p1[3])*(p3[1]-p1[1])-(p2[1]-p1[1])*(p3[3]-p1[3])
    normal[3] = (p2[1]-p1[1])*(p3[2]-p1[2])-(p2[2]-p1[2])*(p3[1]-p1[1])
    return dot(p1, normal)
end

function visibility_steering_cr_sym(
    ρ::AbstractMatrix{T1},
    p::Integer,
    q::Integer;
    upper = false,
    verbose = false,
    solver = HiGHS.Optimizer
) where {T1<:Number}
    @assert size(ρ) == (4, 4)
    polytope = polytope_symmetric(p, q)
    n = length(polytope)
    if upper
        s = shrinking_factor(polytope)
        polytope = polytope ./ s
    end
    polytope_matrix = reshape(polytope[3:end], q, p)

    p_idx = Vector{Integer}(undef, n)
    p_idx[1] = 1
    p_idx[2] = p+2
    for i ∈ 3:n
        p_idx[i] = 2 + (i - 3) ÷ q
    end

    F = kron(I(2), sqrt(inv(partial_trace(ρ, 1, [2, 2]))))
    ρ = F * ρ * F
    ρ ./= tr(ρ)

    a = SVector{3}(bloch_vector(partial_trace(ρ, 2, [2, 2]))[2:end])
    C = @SMatrix [real(dot(ρ, pauli(T1, [i, j]))) for i ∈ 1:3, j ∈ 1:3]

    model = Model(solver)
    verbose || set_silent(model)

    @variable(model, r)
    @variable(model, probs[1:p+2] ≥ 0)

    normal = zeros(Float64, 3)
    for lat ∈ 1:p
        #Planes passing through both poles
        offset = _plane!(normal, polytope[1], polytope[2], polytope_matrix[1, lat])
        inv_denom = inv(norm(C * normal - offset * a))
        @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[p_idx[l]] for l ∈ 1:n) ≥ r)

        #Planes passing through a single pole and two points in the same latitude
        for long ∈ 2:q
            #North pole
            offset = _plane!(normal, polytope[1], polytope_matrix[1, lat], polytope_matrix[long, lat])
            inv_denom = inv(norm(C * normal - offset * a))
            @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[p_idx[l]] for l ∈ 1:n) ≥ r)

            #South pole
            offset = _plane!(normal, polytope[2], polytope_matrix[1, lat], polytope_matrix[long, lat])
            inv_denom = inv(norm(C * normal - offset * a))
            @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[p_idx[l]] for l ∈ 1:n) ≥ r)
        end
        
        for lat2 ∈ (lat+1):p
            for long ∈ 1:q
                #Planes passing through a single pole and two points in different latitutes
                #North pole
                offset = _plane!(normal, polytope[1], polytope_matrix[1, lat], polytope_matrix[long, lat2])
                inv_denom = inv(norm(C * normal - offset * a))
                @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[p_idx[l]] for l ∈ 1:n) ≥ r)
                #South pole
                offset = _plane!(normal, polytope[2], polytope_matrix[1, lat], polytope_matrix[long, lat2])
                inv_denom = inv(norm(C * normal - offset * a))
                @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[p_idx[l]] for l ∈ 1:n) ≥ r)
                
                #Planes passing through three points in different latitutes
                for lat3 ∈ (lat2+1):p
                    for long2 ∈ 1:q
                        offset = _plane!(normal, polytope_matrix[1, lat], polytope_matrix[long, lat2], polytope_matrix[long2, lat3])
                        inv_denom = inv(norm(C * normal - offset * a))
                        @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[p_idx[l]] for l ∈ 1:n) ≥ r)
                    end
                end

                #Planes passing through two points in the same latitute and one point in another latitude
                for long2 ∈ 2:q
                    offset = _plane!(normal, polytope_matrix[1, lat], polytope_matrix[long2, lat], polytope_matrix[long, lat2])
                    inv_denom = inv(norm(C * normal - offset * a))
                    @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[p_idx[l]] for l ∈ 1:n) ≥ r)
                    
                    offset = _plane!(normal, polytope_matrix[1, lat2], polytope_matrix[long2, lat2], polytope_matrix[long, lat])
                    inv_denom = inv(norm(C * normal - offset * a))
                    @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[p_idx[l]] for l ∈ 1:n) ≥ r)
                end
            end
        end

        #Planes passing through three points in the same latitude
        offset = _plane!(normal, polytope_matrix[1, lat], polytope_matrix[2, lat], polytope_matrix[3, lat])
        inv_denom = inv(norm(C * normal - offset * a))
        @constraint(model, sum(abs(dot(normal, polytope[l]) - offset) * inv_denom * probs[p_idx[l]] for l ∈ 1:n) ≥ r)
    end

    @constraint(model, sum(probs[p_idx[j]] for j ∈ 1:n) == 1)
    for i ∈ 1:3
        @constraint(model, sum(probs[p_idx[j]] * polytope[j][i] for j ∈ 1:n) == 0)
    end

    @objective(model, Max, r)
    optimize!(model)
    is_solved_and_feasible(model) || @warn raw_status(model)
    return objective_value(model)
end
export visibility_steering_cr_sym

function _polytope_symmetric_matrix(::Type{T}, p::Integer, q::Integer) where {T}
    vertices = polytope_symmetric(T, p, q)
    return reshape(vertices[3:end], q, p)
end
_polytope_symmetric_matrix(p, q) = _polytope_symmetric_matrix(Float64, p, q)
