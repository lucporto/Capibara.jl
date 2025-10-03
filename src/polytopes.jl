function icosahedron(::Type{T}) where {T <: Number}
    ϕ = (1 + sqrt(T(5))) / 2
    vertices = [[0, 1, ϕ], [0, 1, -ϕ], [1, ϕ, 0], [1, -ϕ, 0], [ϕ, 0, 1], [ϕ, 0, -1]] ./ sqrt(2 + ϕ)
    return vcat(vertices, -vertices)
end
icosahedron() = icosahedron(Float64)
export icosahedron

function fibonacci(::Type{T}, m::Integer) where {T <: Number}
    vertices = Vector{Vector{T}}(undef, m)
    ϕ = pi * (sqrt(T(5)) - 1)
    for i ∈ 1:m
        z = 1 - 2 * T(i - 1) / (m - 1)
        radius = sqrt(1 - z^2)
        θ = ϕ * (i - 1)
        x = radius * cos(θ)
        y = radius * sin(θ)
        vertices[i] = [x, y, z]
    end
    return vertices
end
fibonacci(m::Integer) = fibonacci(Float64, m)
export fibonacci

function half_fibonacci(::Type{T}, m::Integer) where {T <: Number}
    vertices = Vector{Vector{T}}(undef, m)
    ϕ = pi * (sqrt(T(5)) - 1)
    for i ∈ 1:m
        z = 1 - T(i - 1) / (m - 1)
        radius = sqrt(1 - z^2)
        θ = ϕ * (i - 1)
        x = radius * cos(θ)
        y = radius * sin(θ)
        vertices[i] = [x, y, z]
    end
    return vertices
end
half_fibonacci(m::Integer) = half_fibonacci(Float64, m)
export half_fibonacci

function polytope_spherical_covering(::Type{T}, m::Integer) where {T <: Real}
    @assert m ∈ [72, 92, 122, 132, 162, 432, 612, 1032, 5532, 8192]
    pol = Vector{Vector{T}}(undef, m)
    pol .= deserialize(string(@__DIR__, "/../data/polytopes/spherical_covering$(m).dat"))
    return pol
end
polytope_spherical_covering(m::Integer) = polytope_spherical_covering(Float64, m)
export polytope_spherical_covering