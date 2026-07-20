"""
    state_partially_entangled_ket(θ::Real)

Returns `cos(θ)|00⟩ + sin(θ)|11⟩`.
"""
function state_partially_entangled_ket(θ::Real)
    s, c = sincos(θ)
    return [c, 0, 0, s]
end
export state_partially_entangled_ket

"""
    state_partially_entangled(θ::Real)

Returns `|ψ⟩⟨ψ|`, where `|ψ⟩ = cos(θ)|00⟩ + sin(θ)|11⟩`.
"""
function state_partially_entangled(θ::Real)
    return ketbra(state_partially_entangled_ket(θ))
end
export state_partially_entangled

"""
    state_mafalda(θ::Real, η::Real)

Returns `η * |ψ⟩⟨ψ| + (1 - η) ρₐ ⊗ I / 2`, where `|ψ⟩ = cos(θ)|00⟩ + sin(θ)|11⟩` and `ρₐ = Tr_B (|ψ⟩⟨ψ|)`.
"""
function state_mafalda(θ::Real, η::Real)
    phi = state_partially_entangled(θ)
    phi_A = partial_trace(phi, 2, [2,2])
    return Hermitian(η * phi + (1 - η) * kron(phi_A, I(2)/2))
end
export state_mafalda

"""
    state_mm(θ::Real, η::Real)

Returns `η * |ψ⟩⟨ψ| + (1 - η) I / 4`, where `|ψ⟩ = cos(θ)|00⟩ + sin(θ)|11⟩`.
"""
state_mm(θ::Real, η::Real) = η * state_partially_entangled(θ) + (1 - η) * I(4)/4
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
    return [state_phiplus(T, v=0.6875), state_ghnl(T, 0.5)]
end
states_lhv() = states_lhv(ComplexF64)
export states_lhv

function state_collinsgisin(::Type{T}, η::Real) where {T}
    return Hermitian(η * ketbra([2, 0, 0, 1] / sqrt(T(5))) + (1 - η) * proj(T, 2, 4))
end
state_collinsgisin(η::Real) = state_collinsgisin(ComplexF64, η)
state_collinsgisin() = state_collinsgisin(0.85)
export state_collinsgisin