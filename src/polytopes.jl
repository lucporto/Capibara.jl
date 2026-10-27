"""
    polytope(m::Integer)

Returns a vector of `m` 3-dimensional unit vectors, with a distribution on the sphere obtained with different recipes depending on the value of `m`:
- `m=8, 10, 12, 14, 16`: see [`polytope_hexagonal_bipyramid`], [`polytope_deltahedron`], [`polytope_icosahedron`], [`polytope_tetrakis_hexahedron`], [`polytope_heptagonal_antiprism`], respectively
- `m=18`: see [`polytope_equilateral_triangles`]
- `m=20`: see [`polytope_triangle_hexagon`]
- `m=22`: see [`polytope_regular_pentagons`]
- `m=24`: see [`polytope_four_triangles`]
- `m` ∈ [72, 92, 122, 132, 162, 192, 212, 272, 432, 612, 1032, 5532, 8192]: see [`polytope_spherical_covering`]
- Otherwise, see [`polytope_fibonacci`]

The input `m` must be at least `2`.
"""
function polytope(m::Integer)
    m == 8 && return polytope_hexagonal_bipyramid(Float64)
    m == 10 && return polytope_deltahedron(Float64)
    m == 12 && return polytope_icosahedron(Float64)
    m == 14 && return polytope_tetrakis_hexahedron(Float64)
    m == 16 && return polytope_heptagonal_antiprism(Float64)
    m == 18 && return polytope_equilateral_triangles(Float64)
    m == 20 && return polytope_triangle_hexagon(Float64)
    m == 22 && return polytope_regular_pentagons(Float64)
    m == 24 && return polytope_four_triangles(Float64)
    if m ∈ [72, 92, 122, 132, 162, 192, 212, 272, 432, 612, 1032, 5532, 8192]
        return polytope_spherical_covering(m)
    end
    return polytope_fibonacci(Float64, m)
end
export polytope

"""
    polytope_hexagonal_bipyramid([T = Float64])

Produces a vector of 8 3-dimensional unit vectors forming a hexagonal bypiramid.

Reference: https://en.wikipedia.org/wiki/Hexagonal_bipyramid
"""
function polytope_hexagonal_bipyramid(::Type{T}) where {T}
    x = -1 / T(2)
    y = sqrt(T(3)) / 2
    coords = ((1, 0, 0), (0, 0, 1), (x, y, 0), (x, -y, 0))

    verts = Vector{SVector{3,T}}(undef, 8)
    for i ∈ 1:4
        v = SVector{3,T}(coords[i])
        verts[i] = v
        verts[i+4] = -v
    end
    return verts
end
polytope_hexagonal_bipyramid() = polytope_hexagonal_bipyramid(Float64)
export polytope_hexagonal_bipyramid

"""
    polytope_deltahedron([T = Float64])

Produces a vector of 10 3-dimensional unit vectors forming the 10-vertex deltahedron found in Fowler, Tarnai, Gáspár [Proc. R. Soc. A](https://doi.org/10.1098/rspa.2002.0990).
"""
function polytope_deltahedron(::Type{T}) where {T}
    x1 = 1 / T(4)
    y1 = sqrt(T(15)) / 4
    x2 = 4 / T(5)
    y2 = 3 / T(5)
    coords = ((0, 0, 1), (x1, y1, 0), (x1, -y1, 0), (x2, 0, y2), (-x2, 0 , y2))

    verts = Vector{SVector{3,T}}(undef, 10)
    for i ∈ 1:5
        v = SVector{3,T}(coords[i])
        verts[i] = v
        verts[i+5] = -v
    end
    return verts
end
polytope_deltahedron() = polytope_deltahedron(Float64)
export polytope_deltahedron

"""
    polytope_icosahedron([T = Float64])

Produces a vector of 12 3-dimensional unit vectors forming an icosahedron.

Reference: https://en.wikipedia.org/wiki/Icosahedron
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
    polytope_tetrakis_hexahedron([T = Float64])

Produces a vector of 14 3-dimensional unit vectors forming a tetrakis hexaedron.

Reference: https://en.wikipedia.org/wiki/Tetrakis_hexahedron
"""
function polytope_tetrakis_hexahedron(::Type{T}) where {T}
    c = sqrt(T(3)) / 3
    coords = ((1,0,0), (0,1,0), (0,0,1), (c, c, c), (c, -c, c), (-c, c, c), (-c, -c, c))

    verts = Vector{SVector{3, T}}(undef, 14)
    for i ∈ 1:7
        v = SVector{3, T}(coords[i])
        verts[i] = v
        verts[i+7] = -v
    end
    return verts
end
polytope_tetrakis_hexahedron() = polytope_tetrakis_hexahedron(Float64)
export polytope_tetrakis_hexahedron

"""
    polytope_heptagonal_antiprism([T = Float64])

Produces a vector of 16 3-dimensional unit vectors forming a heptagonal antiprism discused in Fowler, Tarnai, Gáspár [Proc. R. Soc. A](https://doi.org/10.1098/rspa.2002.0990).
"""
function polytope_heptagonal_antiprism(::Type{T}) where {T}
    Tpi = T(π)
    c = cos(Tpi / 7)
    h = c / (1 + c)
    radius = sqrt(1 - h^2)
    verts = Vector{SVector{3, T}}(undef, 16)
    v = SVector{3, T}(0,0,1)
    verts[1] = v
    verts[9] = -v
    for i ∈ 0:6
        si, ci = sincos(2 * Tpi * i/7)
        v = SVector{3, T}(radius * ci, radius * si, h)
        verts[i+2] = v
        verts[i+10] = -v
    end
    return verts
end
polytope_heptagonal_antiprism() = polytope_heptagonal_antiprism(Float64)
export polytope_heptagonal_antiprism

"""
    polytope_equilateral_triangles([T = Float64])

Produces 18 3-dimensional unit vectors constructed from three equilateral triangles each at a fixed latitude, and their antipodals.
The latitude of each triangle and z-axis rotation offsets between them were heuristically found by ChatGPT-6 Astra to produce a polytope with high shrinking factor.
"""
function polytope_equilateral_triangles(::Type{T}) where {T}
    heights = (parse(T, "0.8490371211"), parse(T, "0.4078461210"), parse(T, "0.1559704837"))
    phases = (zero(T), T(π) / 3, zero(T))
    verts = Vector{SVector{3,T}}(undef, 18)
    for j ∈ 1:3
        h = heights[j]
        radius = sqrt(1 - h^2)
        for k ∈ 0:2
            s, c = sincos(2 * T(π) * k / 3 + phases[j])
            v = SVector{3,T}(radius * c, radius * s, h)
            i = 3 * (j - 1) + k + 1
            verts[i] = v
            verts[i+9] = -v
        end
    end
    return verts
end
polytope_equilateral_triangles() = polytope_equilateral_triangles(Float64)
export polytope_equilateral_triangles

"""
    polytope_triangle_hexagon([T = Float64])

Produces 20 3-dimensional unit vectors constructed from an equilateral triangle at the equator, a regular hexagon at a different latitude, one pole and their antipodals.

Reference: Fowler, Tarnai, Gáspár, [Proc. R. Soc. A](https://doi.org/10.1098/rspa.2002.0990).
"""
function polytope_triangle_hexagon(::Type{T}) where {T}
    Tpi = T(π)
    h = parse(T, "0.5879944151")
    radius = sqrt(1 - h^2)
    verts = Vector{SVector{3,T}}(undef, 20)
    v = SVector{3,T}(0, 0, 1)
    verts[1] = v
    verts[11] = -v
    for k ∈ 0:2
        s, c = sincos(Tpi * k / 3)
        v = SVector{3,T}(c, s, 0)
        verts[k+2] = v
        verts[k+12] = -v
    end
    for k ∈ 0:5
        s, c = sincos(Tpi / 6 + Tpi * k / 3)
        v = SVector{3,T}(radius * c, radius * s, h)
        verts[k+5] = v
        verts[k+15] = -v
    end
    return verts
end
polytope_triangle_hexagon() = polytope_triangle_hexagon(Float64)
export polytope_triangle_hexagon

"""
    polytope_regular_pentagons([T = Float64])

Produces 22 3-dimensional unit vectors constructed from two regular pentagons at different latitudes, one pole and their antipodals.

References:
- Tarnai, Gáspár, [Math. Proc. Cambridge Philos. Soc.](https://doi.org/10.1017/S0305004100070134), §5.3, Figure 8, p. 85 (1991).
- Fowler, Tarnai, Gáspár, [Proc. R. Soc. A](https://doi.org/10.1098/rspa.2002.0990), §4(b)(ii), p. 2285 (2002).
"""
function polytope_regular_pentagons(::Type{T}) where {T}
    Tpi = T(π)
    heights = (parse(T, "0.691909081011294"), parse(T, "0.167784440262126"))
    phases = (zero(T), Tpi / 5)
    verts = Vector{SVector{3,T}}(undef, 22)
    v = SVector{3,T}(0, 0, 1)
    verts[1] = v
    verts[12] = -v
    for j ∈ 1:2
        h = heights[j]
        radius = sqrt(1 - h^2)
        for k ∈ 0:4
            s, c = sincos(2 * Tpi * k / 5 + phases[j])
            v = SVector{3,T}(radius * c, radius * s, h)
            i = 5 * (j - 1) + k + 2
            verts[i] = v
            verts[i+11] = -v
        end
    end
    return verts
end
polytope_regular_pentagons() = polytope_regular_pentagons(Float64)
export polytope_regular_pentagons

"""
    polytope_four_triangles([T = Float64])

Produces 24 3-dimensional unit vectors constructed from four equilateral triangles at three different latitudes and their antipodes.
The latitude of each triangle and z-axis rotation offsets between them were heuristically found by ChatGPT-6 Astra to produce a polytope with high shrinking factor.
"""
function polytope_four_triangles(::Type{T}) where {T}
    Tpi = T(π)
    h1 = parse(T, "0.889894876086754")
    h2 = parse(T, "0.560765751070442")
    h3 = parse(T, "0.265575256722778")
    α = parse(T, "0.270707474587779")
    heights = (h1, h2, h3, h3)
    phases = (zero(T), Tpi / 3, α, -α)
    verts = Vector{SVector{3,T}}(undef, 24)
    for j ∈ 1:4
        h = heights[j]
        radius = sqrt(1 - h^2)
        for k ∈ 0:2
            s, c = sincos(2 * Tpi * k / 3 + phases[j])
            v = SVector{3,T}(radius * c, radius * s, h)
            i = 3 * (j - 1) + k + 1
            verts[i] = v
            verts[i+12] = -v
        end
    end
    return verts
end
polytope_four_triangles() = polytope_four_triangles(Float64)
export polytope_four_triangles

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
