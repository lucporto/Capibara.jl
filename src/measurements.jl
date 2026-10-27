"""
    measurements(m::Integer)

Returns a vector of `m` qubit projective measurements, with a distribution in the Bloch sphere obtained with different recipes depending on the value of `m`:
- `m=2` or `m=3`: Pauli measurements
- `m=4, 5, 6, 7, 8`: see [`measurements_hexagonal_bipyramid`], [`measurements_deltahedron`], [`measurements_icosahedron`], [`measurements_tetrakis_hexahedron`], [`measurements_heptagonal_antiprism`], respectively
- `m=9`: see [`measurements_equilateral_triangles`]
- `m=10`: see [`measurements_triangle_hexagon`]
- `m=11`: see [`measurements_regular_pentagons`]
- `m=12`: see [`measurements_four_triangles`]
- `m` ∈ [16, 21, 25, 31, 33, 46, 61, 81, 97, 136, 181, 321, 406, 1216]: see [`measurements_polyhedronisme`]
- Otherwise: see [`measurements_half_fibonacci`]

The input `m` must be at least `2`.
"""
function measurements(m::Integer)
    @assert m > 1
    m == 2 && return [pauli_measurement(3), pauli_measurement(1)]
    m == 3 && return measurements_pauli(ComplexF64)
    m == 4 && return measurements_hexagonal_bipyramid(ComplexF64)
    m == 5 && return measurements_deltahedron(ComplexF64)
    m == 6 && return measurements_icosahedron(ComplexF64)
    m == 7 && return measurements_tetrakis_hexahedron(ComplexF64)
    m == 8 && return measurements_heptagonal_antiprism(ComplexF64)
    m == 9 && return measurements_equilateral_triangles(ComplexF64)
    m == 10 && return measurements_triangle_hexagon(ComplexF64)
    m == 11 && return measurements_regular_pentagons(ComplexF64)
    m == 12 && return measurements_four_triangles(ComplexF64)
    if m ∈ [16, 21, 25, 31, 33, 46, 61, 81, 97, 136, 181, 321, 406, 1216]
        return measurements_polyhedronisme(m)
    end
    return measurements_half_fibonacci(ComplexF64, m)
end
export measurements

"""
    pauli_measurement([T = ComplexF64,] i::Integer) where {T}

Returns the qubit projective measurement whose observable is `pauli(i)`.
"""
function pauli_measurement(::Type{T}, i::Integer) where {T}
    return [I(2) / 2 + pauli(T, i) / 2, I(2) / 2 - pauli(T, i) / 2]
end
pauli_measurement(i::Integer) = pauli_measurement(ComplexF64, i)
export pauli_measurement

"""
    random_projective_measurement([T = ComplexF64])

Produces a random qubit projective measurement {|ψ⟩⟨ψ|, I - |ψ⟩⟨ψ|}, where the state |ψ⟩ is sampled according to the Haar measure.
"""
function random_projective_measurement(::Type{T}) where {T}
    return povm_dichotomic(ketbra(random_state_ket(T, 2)))
end
random_projective_measurement() = random_projective_measurement(ComplexF64)
export random_projective_measurement

"""
    measurements_projective_random([T = ComplexF64,] m::Integer)

Produces a vector of `m` random qubit projective measurements, sampled according to the Haar measure.
"""
function measurements_projective_random(::Type{T}, m::Integer) where {T}
    return [random_projective_measurement(T) for _ ∈ 1:m]
end
measurements_projective_random(m::Integer) = measurements_projective_random(ComplexF64, m)
export measurements_projective_random

"""
    measurements_pauli([T = ComplexF64]) where {T}

Returns the a vector whose elements are the three qubit Pauli measurements.
"""
function measurements_pauli(::Type{T}) where {T}
    return [pauli_measurement(T, i) for i ∈ 1:3]
end
measurements_pauli() = measurements_pauli(ComplexF64)
export measurements_pauli

"""
    measurements_hexagonal_bipyramid([T = ComplexF64])

Produces a vector of 4 measurements whose elements form a hexagonal bipyramid in the Bloch sphere.
"""
function measurements_hexagonal_bipyramid(::Type{T}) where {T}
    pol = polytope_hexagonal_bipyramid(real(T))[1:4]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_hexagonal_bipyramid() = measurements_hexagonal_bipyramid(ComplexF64)
export measurements_hexagonal_bipyramid

"""
    measurements_deltahedron([T = ComplexF64])

Produces a vector of 5 measurements whose elements form a 10-vertex deltahedron found in Fowler, Tarnai, Gáspár [Proc. R. Soc. A](https://doi.org/10.1098/rspa.2002.0990).
"""
function measurements_deltahedron(::Type{T}) where {T}
    pol = polytope_deltahedron(real(T))[1:5]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_deltahedron() = measurements_deltahedron(ComplexF64)
export measurements_deltahedron

"""
    measurements_icosahedron([T = ComplexF64])

Produces a vector of 6 measurements whose elements form an icosahedron in the Bloch sphere.

Reference: https://en.wikipedia.org/wiki/Icosahedron
"""
function measurements_icosahedron(::Type{T}) where {T}
    pol = polytope_icosahedron(real(T))[1:6]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_icosahedron() = measurements_icosahedron(ComplexF64)
export measurements_icosahedron

"""
    measurements_tetrakis_hexahedron([T = Float64])

Produces a vector of 7 measurements whose elements form a tetrakis hexahedron in the Bloch sphere.

Reference: https://en.wikipedia.org/wiki/Tetrakis_hexahedron
"""
function measurements_tetrakis_hexahedron(::Type{T}) where {T}
    pol = polytope_tetrakis_hexahedron(real(T))[1:7]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_tetrakis_hexahedron() = measurements_tetrakis_hexahedron(Float64)
export measurements_tetrakis_hexahedron

"""
    measurements_heptagonal_antiprism([T = Float64])

Produces a vector of 8 measurements whose elements form the heptagonal antiprism discussed in Fowler, Tarnai, Gáspár [Proc. R. Soc. A](https://doi.org/10.1098/rspa.2002.0990).
"""
function measurements_heptagonal_antiprism(::Type{T}) where {T}
    pol = polytope_heptagonal_antiprism(real(T))[1:8]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_heptagonal_antiprism() = measurements_heptagonal_antiprism(Float64)
export measurements_heptagonal_antiprism

"""
    measurements_equilateral_triangles([T = ComplexF64])

Produces a vector of 9 measurements whose elements are distributed among three equilateral triangles placed at different latitudes.
This construction was found by ChatGPT-6 Astra as a distribution with high shrinking factor.
"""
function measurements_equilateral_triangles(::Type{T}) where {T}
    pol = polytope_equilateral_triangles(real(T))[1:9]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_equilateral_triangles() = measurements_equilateral_triangles(ComplexF64)
export measurements_equilateral_triangles

"""
    measurements_triangle_hexagon([T = ComplexF64])

Produces a vector of 10 measurements whose elements are constructed from a an equilateral triangle at the equator, a regular hexagon at a different latitude and one pole.

Reference: Fowler, Tarnai, Gáspár [Proc. R. Soc. A](https://doi.org/10.1098/rspa.2002.0990).
"""
function measurements_triangle_hexagon(::Type{T}) where {T}
    pol = polytope_triangle_hexagon(real(T))[1:10]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_triangle_hexagon() = measurements_triangle_hexagon(ComplexF64)
export measurements_triangle_hexagon

"""
    measurements_regular_pentagons([T = ComplexF64])

Produces a vector of 11 projective qubit measurements constructed from two regular pentagons at different latitudes and one pole.
"""
function measurements_regular_pentagons(::Type{T}) where {T}
    pol = polytope_regular_pentagons(real(T))[1:11]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_regular_pentagons() = measurements_regular_pentagons(ComplexF64)
export measurements_regular_pentagons

"""
    measurements_four_triangles([T = ComplexF64])

Produces a vector of 12 projective qubit measurements constructed from four equilateral triangles at three different latitudes.
This construction was found by ChatGPT-6 Astra as a distribution with high shrinking factor.
"""
function measurements_four_triangles(::Type{T}) where {T}
    pol = polytope_four_triangles(real(T))[1:12]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_four_triangles() = measurements_four_triangles(ComplexF64)
export measurements_four_triangles

"""
    measurements_half_fibonacci([T = ComplexF64,] m::Integer)

Produces a vector of `m` qubit projective measurements, with a distribution in the Bloch sphere inspired by Fibonacci lattices.

References:
- [Fibonacci lattices](https://observablehq.com/@meetamit/fibonacci-lattices)
- Porto, Designolle, Pokutta, Quintino, [arXiv:2506.03045](https://arxiv.org/abs/2506.03045)
"""
function measurements_half_fibonacci(::Type{T}, m::Integer) where {T}
    pol = polytope_half_fibonacci(real(T), m)
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_half_fibonacci(m::Integer) = measurements_half_fibonacci(ComplexF64, m)
export measurements_half_fibonacci

"""
    measurements_polyhedronisme(m::Integer)

Produces a vector of `m` qubit projective measurements, with a distribution in the Bloch sphere obtained with the following recipes:
- `m=6`, `η≈0.794654`: SI
- `m=16`, `η≈0.922602`: Ic
- `m=21`, `η≈0.934172`: SAuI
- `m=25`, `η≈0.945677`: SA2ukC
- `m=31`, `η≈0.947140`: SdbD
- `m=33`, `η≈0.954375`: SASuSAuO
- `m=46`, `η≈0.971647`: Su3I (better than Icc reaching `0.971525`)
- `m=61`, `η≈0.979194`: SASuSkD
- `m=81`, `η≈0.983717`: SASuSuI
- `m=97`, `η≈0.985779`: SA2SuSAukSC
- `m=136`, `η≈0.990681`: Icc10c (better than Iccc reaching `0.990537`)
- `m=181`, `η≈0.992941`: SdStSuSkD
- `m=321`, `η≈0.995889`: SAuSASuSAuI
- `m=406`, `η≈0.996861`: Icc10c17c (better than Icccc reaching `0.996786`)
- `m=1216`, `η≈0.998936`: Iccccc

Structures starting with `S` are obtained with [polyhedronisme](https://github.com/sebastiendesignolle/polyhedronisme) and can be visualized there directly.

Structures starting with `Ic` correspond to the icosahedron augmented with the repeated addition of the renormalized centers of the faces, by default their gravity center, and sometimes more exotic ones indicated by their [ETC](https://faculty.evansville.edu/ck6/encyclopedia/ETC.html) reference, see [Wikipedia](https://en.wikipedia.org/wiki/Triangle_center#Classical_triangle_centers).
"""
function measurements_polyhedronisme(m::Integer)
    @assert m ∈ [6, 16, 21, 25, 31, 33, 46, 61, 81, 97, 136, 181, 321, 406, 1216]
    vec = deserialize(string(@__DIR__, "/../data/measurements/measurements_polyhedronisme$(m).dat"))::Matrix{Float64}
    return [povm_dichotomic(bloch_operator(vec[i, :])) for i ∈ axes(vec, 1)]
end
export measurements_polyhedronisme
