function random_projective_measurement(::Type{T}) where {T <: Number}
    return dichotomic_measurement(ketbra(random_state_ket(T, 2)))
end
random_projective_measurement() = random_projective_measurement(ComplexF64)

function random_projective_measurement(::Type{T}, m::Integer) where {T <: Number}
    return [random_projective_measurement(T) for _ ∈ 1:m]
end
random_projective_measurement(m::Integer) = random_projective_measurement(ComplexF64, m)
export random_projective_measurement

#Type flexibility?
function measurements_half_fibonacci(m::Integer)
    return dichotomic_measurement.(bloch_operator.(half_fibonacci(m)))
end
export measurements_half_fibonacci

function measurements_icosahedron()
    return dichotomic_measurement.(bloch_operator.(icosahedron()[1:6]))
end
export measurements_icosahedron

function measurements_sebastien(m::Integer)
    @assert m ∈ [6, 16, 21, 25, 31, 33, 46, 61, 81, 97, 136, 181, 321, 406, 1216]
    vec = deserialize(string(@__DIR__, "/../data/measurements/sebastien_measurements$(m).dat"))
    return dichotomic_measurement.(bloch_operator.(vec))
end
export measurements_sebastien
