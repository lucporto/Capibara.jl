"""
    measurements(m::Integer)

Returns a vector of `m` qubit projective measurements, with a distribution in the Bloch sphere obtained with different recipes depending on the value of `m`:
- `m=9` or `m=13`: see [`measurements_ruiz`]
- `m` ∈ [6, 16, 21, 25, 31, 33, 46, 61, 81, 97, 136, 181, 321, 406, 1216]: see [`measurements_polyhedronisme`]
- Otherwise: see [`measurements_half_fibonacci`]

The input `m` must be at least `2`.
"""
function measurements(m::Integer)
    if m ∈ [9, 13]
        return measurements_ruiz(ComplexF64, m)
    elseif m ∈ [6, 16, 21, 25, 31, 33, 46, 61, 81, 97, 136, 181, 321, 406, 1216]
        return measurements_polyhedronisme(m)
    end
    return measurements_half_fibonacci(ComplexF64, m)
end
export measurements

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
    measurements_icosahedron([T = ComplexF64])

Produces a vector of 6 measurements whose elements form an icosahedron in the Bloch sphere.
"""
function measurements_icosahedron(::Type{T}) where {T}
    pol = polytope_icosahedron(real(T))[1:6]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_icosahedron() = measurements_icosahedron(ComplexF64)
export measurements_icosahedron

"""
    measurements_ruiz([T = ComplexF64,] m::Integer)

Produces a vector of `m` qubit projective measurements, considered in Ruiz, [Master's thesis: Local entangled states certification](https://hdl.handle.net/20.500.12733/14247).
The input `m` must be `9` or `13`, corresponding to the `18`- or `26`-vertex polytope from [`polytope_ruiz`](@ref).
"""
function measurements_ruiz(::Type{T}, m::Integer) where {T}
    m ∈ (9, 13) || throw(ArgumentError("m must be 9 or 13"))
    pol = polytope_ruiz(real(T), 2m)[1:m]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_ruiz(m::Integer) = measurements_ruiz(ComplexF64, m)
export measurements_ruiz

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
    return povm_dichotomic.(bloch_operator(vec[i, :]) for i ∈ axes(vec, 1))
end
export measurements_polyhedronisme
