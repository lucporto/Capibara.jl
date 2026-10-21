"""
    polytope(m::Integer)

Returns a vector of `m` 3-dimensional unit vectors, with a distribution on the sphere obtained with different recipes depending on the value of `m`:
- `m=18` or `m=26`: see [`polytope_ruiz`]
- `m` ∈ [72, 92, 122, 132, 162, 192, 212, 272, 432, 612, 1032, 5532, 8192]: see [`polytope_spherical_covering`]
- Otherwise, see [`polytope_fibonacci`]

The input `m` must be at least `2`.
"""
function polytope(m::Integer)
    if m ∈ [18, 26]
        return polytope_ruiz(Float64, m)
    elseif m ∈ [72, 92, 122, 132, 162, 192, 212, 272, 432, 612, 1032, 5532, 8192]
        return polytope_spherical_covering(m)
    end
    return polytope_fibonacci(Float64, m)
end
export polytope

"""
    polytope_icosahedron([T = Float64])

Produces a vector of 3-dimensional vectors forming an icosahedron.
"""
function polytope_icosahedron(::Type{T}) where {T}
    ϕ = (1 + sqrt(T(5))) / 2
    scale = inv(sqrt(T(2) + ϕ))
    coords = ((0, 1, ϕ), (0, 1, -ϕ), (1, ϕ, 0), (1, -ϕ, 0), (ϕ, 0, 1), (ϕ, 0, -1))

    verts = Vector{SVector{3,T}}(undef, 12)
    for i ∈ 1:6
        v = scale * SVector{3,T}(coords[i])
        verts[i] = v
        verts[i+6] = -v
    end
    return verts
end
polytope_icosahedron() = polytope_icosahedron(Float64)
export polytope_icosahedron

"""
    polytope_ruiz([T = Float64,] m::Integer)

Produces a vector of `m` 3-dimensional unit vectors, considered in Ruiz, [Master's thesis: Local entangled states certification](https://hdl.handle.net/20.500.12733/14247).
The input `m` must be `18` or `26`.
"""
function polytope_ruiz(::Type{T}, m::Integer) where {T}
    @assert m ∈ [18, 26]
    s = sqrt(T(2))
    coords = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1/s, 1/s), (0, -1/s, 1/s), (1/s, 0, 1/s), (-1/s, 0, 1/s), (1/s, 1/s, 0), (-1/s, 1/s, 0), (1/2, 1/2, 1/s), (-1/2, 1/2, 1/s), (1/2, 1/2, -1/s), (1/2, -1/2, 1/s))

    n = m ÷ 2
    verts = Vector{SVector{3,T}}(undef, m)
    for i ∈ 1:n
        v = SVector{3,T}(coords[i])
        verts[i] = v
        verts[i+n] = -v
    end
    return verts
end
polytope_ruiz(m::Integer) = polytope_ruiz(Float64, m)
export polytope_ruiz

"""
    polytope_fibonacci([T = Float64,] m::Integer)

Produce a vector of `m` 3-dimensional vectors distributed in the sphere according to the Fibonacci lattice.

Reference: [Fibonacci lattices](https://observablehq.com/@meetamit/fibonacci-lattices)
"""
function polytope_fibonacci(::Type{T}, m::Integer) where {T}
    @assert m ≥ 2
    vertices = Vector{SVector{3,T}}(undef, m)
    ϕ = pi * (sqrt(T(5)) - 1)
    for i ∈ 1:m
        z = 1 - 2 * T(i - 1) / (m - 1)
        radius = sqrt(1 - z^2)
        θ = ϕ * (i - 1)
        s, c = sincos(θ)
        vertices[i] = SVector{3,T}(radius * c, radius * s, z)
    end
    return vertices
end
polytope_fibonacci(m::Integer) = polytope_fibonacci(Float64, m)
export polytope_fibonacci

"""
    polytope_half_fibonacci([T = Float64,] m::Integer)

Produces a vector of `m` 3-dimensional vectors distributed in the upper hemisphere of the unit sphere, with a distribution inspired by Fibonacci lattices.

References:
- [Fibonacci lattices](https://observablehq.com/@meetamit/fibonacci-lattices)
- Porto, Designolle, Pokutta, Quintino, [arXiv:2506.03045](https://arxiv.org/abs/2506.03045)
"""
function polytope_half_fibonacci(::Type{T}, m::Integer) where {T}
    @assert m ≥ 2
    vertices = Vector{SVector{3,T}}(undef, m)
    ϕ = pi * (sqrt(T(5)) - 1)
    for i ∈ 1:m
        z = 1 - T(i - 1) / (m - 1)
        radius = sqrt(1 - z^2)
        θ = ϕ * (i - 1)
        s, c = sincos(θ)
        vertices[i] = SVector{3,T}(radius * c, radius * s, z)
    end
    return vertices
end
polytope_half_fibonacci(m::Integer) = polytope_half_fibonacci(Float64, m)
export polytope_half_fibonacci

"""
    polytope_spherical_covering(m::Integer)

Produces `m` 3-dimensional vectors distributed according to the best spherical covering found by [Sloane](http://neilsloane.com/icosahedral.codes/).
The input `m` must be in [`72`, `92`, `122`, `132`, `162`, `192`,`212`,`272`,`432`, `612`, `1032`, `5532`, `8192`].
"""
function polytope_spherical_covering(m::Integer)
    @assert m ∈ [72, 92, 122, 132, 162, 192, 212, 272, 432, 612, 1032, 5532, 8192]
    return deserialize(
        joinpath(@__DIR__, "..", "data", "polytopes", "spherical_covering$(m).dat")
    )::Vector{SVector{3,Float64}}
end
export polytope_spherical_covering

"""
    polytope_symmetric([T = Float64,] p::Integer, q::Integer)

Produces a vector of 3-dimensional unit vectors distributed in the sphere in `p` latitudinal circles, each with `q` uniformly distributed points.
"""
function polytope_symmetric(::Type{T}, p::Integer, q::Integer) where {T}
    vertices = Vector{SVector{3,T}}(undef, 2 + p*q)
    vertices[1] = SVector{3, T}(0, 0, 1)
    vertices[2] = SVector{3, T}(0, 0, -1)
    for j ∈ 1:p
        θ = π * j / (p + 1)
        sinθ, cosθ = sincos(θ)
        for i ∈ 0:(q-1)
            sinϕ, cosϕ = sincos(2π * i / q)
            vertices[3 + (j-1)*q + i] = SVector{3, T}(sinθ * cosϕ, sinθ * sinϕ, cosθ)
        end
    end
    return vertices
end
polytope_symmetric(p::Integer, q::Integer) = polytope_symmetric(Float64, p, q)
export polytope_symmetric
