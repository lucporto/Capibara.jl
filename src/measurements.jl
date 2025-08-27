function random_projective_measurement(::Type{T}) where {T <: Number}
    return dichotomic_measurement(ketbra(random_state_ket(T, 2)))
end
random_projective_measurement() = random_projective_measurement(ComplexF64)

function random_projective_measurement(::Type{T}, m::Integer) where {T <: Number} 
    [random_projective_measurement(T) for _ ∈ 1:m]
end
random_projective_measurement(m::Integer) = [random_projective_measurement() for _ ∈ 1:m]
export random_projective_measurement

#Type flexibility?
function half_fibonacci_measurements(m::Integer)
    return dichotomic_measurement.(bloch_operator.(half_fibonacci(m)))
end
export half_fibonacci_measurements

function icosahedron_measurements()
    return dichotomic_measurement.(bloch_operator.(icosahedron()[1:6])) 
end
export icosahedron_measurements

function sebastien_measurements(m::Integer)
    @assert m ∈ [406]
    return deserialize(string(@__DIR__, "/../data/measurements/sebastien_measurements$(m).dat"))
end
export sebastien_measurements
