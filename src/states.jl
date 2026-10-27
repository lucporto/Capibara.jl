"""
    state_partially_entangled_ket([T = ComplexF64,] θ::Real)

Returns `cos(θ)|00⟩ + sin(θ)|11⟩`.
"""
function state_partially_entangled_ket(::Type{T}, θ::Real) where {T<:Number}
    R = real(T)
    s, c = sincos(R(θ))
    return T[c, 0, 0, s]
end
state_partially_entangled_ket(θ::Real) = state_partially_entangled_ket(ComplexF64, θ)
export state_partially_entangled_ket

"""
    state_partially_entangled([T = ComplexF64,] θ::Real)

Returns `|ψ⟩⟨ψ|`, where `|ψ⟩ = cos(θ)|00⟩ + sin(θ)|11⟩`.
"""
function state_partially_entangled(::Type{T}, θ::Real) where {T<:Number}
    return ketbra(state_partially_entangled_ket(T, θ))
end
state_partially_entangled(θ::Real) = state_partially_entangled(ComplexF64, θ)
export state_partially_entangled

"""
    state_mafalda([T = ComplexF64], θ::Real, η::Real)

Returns `η * |ψ⟩⟨ψ| + (1 - η) ρₐ ⊗ I / 2`, where `|ψ⟩ = cos(θ)|00⟩ + sin(θ)|11⟩` and `ρₐ = Tr_B (|ψ⟩⟨ψ|)`.
"""
function state_mafalda(::Type{T}, θ::Real, η::Real) where {T<:Number}
    phi = state_partially_entangled(T, θ)
    phi_A = partial_trace(phi, 2, [2,2])
    return Hermitian(η * phi + (1 - η) * kron(phi_A, I(2)/2))
end
state_mafalda(θ::Real, η::Real) = state_mafalda(ComplexF64, θ, η)
export state_mafalda

"""
    state_mm([T = ComplexF64,] θ::Real, η::Real)

Returns `η * |ψ⟩⟨ψ| + (1 - η) I / 4`, where `|ψ⟩ = cos(θ)|00⟩ + sin(θ)|11⟩`.
"""
function state_mm(::Type{T}, θ::Real, η::Real) where {T<:Number}
    return Hermitian(η * state_partially_entangled(T, θ) + (1 - η) * I(4)/4)
end
state_mm(θ::Real, η::Real) = state_mm(ComplexF64, θ, η)
export state_mm

"""
    state_ghnl([T = ComplexF64,] η::Real)

Returns `η * |Φ⁺⟩⟨Φ⁺| + (1 - η) |0⟩⟨0| ⊗ I / 2`, where `|Φ⁺⟩ = (|00⟩ + |11⟩)/√2`.
"""
function state_ghnl(::Type{T}, η::Real) where {T} 
    return Hermitian(η * state_phiplus(T) + (1 - η) * kron(proj(T, 1, 2), I(2)/2))
end
state_ghnl(η::Real) = state_ghnl(ComplexF64, η)
state_ghnl() = state_ghnl(0.5)
export state_ghnl

"""
    states_lhv([T = ComplexF64])

Returns a vector of two-qubit states admiting a local hidden variable model for all dichotomic measurements. 
"""
function states_lhv(::Type{T}) where {T}
    return [state_phiplus(T; v=0.6875), state_ghnl(T, 0.5)]
end
states_lhv() = states_lhv(ComplexF64)
export states_lhv

"""
    state_collinsgisin([T = ComplexF64,] η = 0.85) where {T}

Returns the state `η * |ϕ⟩⟨ϕ| + (1 - η) * |0,1⟩⟨0,1|`, where `|ϕ⟩ = (2|0,0⟩ + |1,1⟩) / √5`
"""
function state_collinsgisin(::Type{T}, η::Real) where {T}
    return Hermitian(η * ketbra([2, 0, 0, 1] / sqrt(T(5))) + (1 - η) * proj(T, 2, 4))
end
state_collinsgisin(η::Real) = state_collinsgisin(ComplexF64, η)
state_collinsgisin(::Type{T}) where {T} = state_collinsgisin(T, 0.85)
state_collinsgisin() = state_collinsgisin(ComplexF64, 0.85)
export state_collinsgisin