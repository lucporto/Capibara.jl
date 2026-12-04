@testset "States                                    " begin
    @test state_partially_entangled_ket(0) == [1, 0, 0, 0]
    @test state_partially_entangled_ket(π/4) ≈ state_phiplus_ket()
    @test state_partially_entangled(π/4) ≈ ketbra(state_phiplus_ket())
    @test state_mafalda(0, 0.5) ≈ 0.5 * state_partially_entangled(0) + 0.5 * kron(proj(1, 2), I(2)/2)
    @test state_mafalda(π/4, 0.5) ≈ 0.5 * state_partially_entangled(π/4) + I(4)/8
    @test state_mm(π/4, 0.5) ≈ 0.5 * state_partially_entangled(π/4) + I(4)/8
    @test state_ghnl(0.5) ≈ 0.5 * state_phiplus() + 0.5 * kron(proj(1, 2), I(2)/2)
    local_states = states_lhv()
    @test typeof(local_states) == Vector{Hermitian{ComplexF64, Matrix{ComplexF64}}}
    @test length(local_states) == 20
    @test local_states[1] ≈ state_phiplus(; v=0.6910)
    @test local_states[2] ≈ state_ghnl()
    @test local_states[3] ≈ state_mafalda(3π/48, 0.8900)
    @test local_states[11] ≈ state_mafalda(11π/48, 0.6902)
    @test local_states[12] ≈ state_mm(3π/48, 0.9281)
    @test local_states[20] ≈ state_mm(11π/48, 0.6913)
    @test state_collinsgisin() ≈ 0.85 * ketbra(1/sqrt(5) * [2,0,0,1]) + 0.15 * ketbra([0,1,0,0])
end
