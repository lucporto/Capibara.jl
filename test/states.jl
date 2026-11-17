@testset "States                                    " begin
    @test state_partially_entangled_ket(0) == [1, 0, 0, 0]
    @test state_partially_entangled_ket(π/4) ≈ state_phiplus_ket()
    @test state_partially_entangled(π/4) ≈ ketbra(state_phiplus_ket())
    @test state_mafalda(0, 0.5) ≈ 0.5 * state_partially_entangled(0) + 0.5 * kron(proj(1, 2), I(2)/2)
    @test state_mafalda(π/4, 0.5) ≈ 0.5 * state_partially_entangled(π/4) + I(4)/8
    @test state_mm(π/4, 0.5) ≈ 0.5 * state_partially_entangled(π/4) + I(4)/8
    @test state_ghnl(0.5) ≈ 0.5 * state_phiplus() + 0.5 * kron(proj(1, 2), I(2)/2)
    @test typeof(states_lhv()) == Vector{Hermitian{ComplexF64, Matrix{ComplexF64}}}
    @test state_collinsgisin() ≈ 0.85 * ketbra(1/sqrt(5) * [2,0,0,1]) + 0.15 * ketbra([0,1,0,0])
end
