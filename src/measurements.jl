"""
    random_projective_measurement([T = ComplexF64])

Produces a random qubit projective measurement {|ψ⟩⟨ψ|, I - |ψ⟩⟨ψ|}, where the state |ψ⟩ is sampled according to the Haar measure.
"""
function random_projective_measurement(::Type{T}) where {T<:Number}
    return povm_dichotomic(ketbra(random_state_ket(T, 2)))
end
random_projective_measurement() = random_projective_measurement(ComplexF64)
export random_projective_measurement

"""
    measurements_projective_random([T = ComplexF64,] m::Integer)

Produces a vector of `m` random qubit projective measurements, sampled according to the Haar measure.
"""
function measurements_projective_random(::Type{T}, m::Integer) where {T<:Number}
    return [random_projective_measurement(T) for _ ∈ 1:m]
end
measurements_projective_random(m::Integer) = measurements_projective_random(ComplexF64, m)
export measurements_projective_random

"""
    measurements_icosahedron([T = ComplexF64])

Produces a vector of 6 measurements whose elements form an icosahedron in the Bloch sphere.
"""
function measurements_icosahedron(::Type{T}) where {T<:Number}
    pol = polytope_icosahedron(real(T))[1:6]
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_icosahedron() = measurements_icosahedron(ComplexF64)
export measurements_icosahedron

"""
    measurements_half_fibonacci([T = ComplexF64,] m::Integer)

Produces a vector of `m` qubit projective measurements, with a distribution in the Bloch sphere inspired by Fibonacci lattices.

References:
- [Fibonacci lattices](https://observablehq.com/@meetamit/fibonacci-lattices)
- Porto, Désignolle, Pokutta, Quintino, [arXiv:2506.03045](https://arxiv.org/abs/2506.03045)
"""
function measurements_half_fibonacci(::Type{T}, m::Integer) where {T<:Number}
    pol = polytope_half_fibonacci(real(T), m)
    return [povm_dichotomic(bloch_operator(v)) for v ∈ pol]
end
measurements_half_fibonacci(m::Integer) = measurements_half_fibonacci(ComplexF64, m)
export measurements_half_fibonacci

#How should we store our measurements/polytopes?
function measurements_sebastien(m::Integer)
    @assert m ∈ [6, 16, 21, 25, 31, 33, 46, 61, 81, 97, 136, 181, 321, 406, 1216]
    vec = deserialize(string(@__DIR__, "/../data/measurements/sebastien_measurements$(m).dat"))
    return povm_dichotomic.(bloch_operator(vec[i, :]) for i ∈ axes(vec, 1))
end
export measurements_sebastien
