@testset "Steering visibility: SDP" begin
    M = measurements_projective_random(5)
    ρ = state_phiplus()
    σ = steering_assemblage(ρ, M)
    ir = 1 / (1 + incompatibility_robustness(M; noise = "depolarizing"))
    v_lower = visibility_steering_sdp(ρ, M)
    v_upper = visibility_steering_sdp(ρ, M; upper = true)
    @test visibility_steering_sdp(σ) ≈ ir
    @test v_upper ≈ ir
    @test v_lower ≈ ir * shrinking_factor(M)
end

@testset "Steering visibility: seesaw" begin
    M = measurements_projective_random(6)
    ρ = state_phiplus()
    @test visibility_steering_seesaw(ρ, M) ≤ visibility_steering_sdp(ρ, M; upper = true)
end

@testset "Steering visibility: critical radius" begin
    pol_icosahedron = polytope_icosahedron()
    ρ = state_phiplus()
    v_lower, p = visibility_steering_cr(ρ, pol_icosahedron; return_model = true)
    v_upper = visibility_steering_cr(ρ, pol_icosahedron; upper = true)
    @test v_lower < 0.5
    @test v_upper > 0.5
    @test all(x -> x ≥ 0, p)
    @test sum(p) ≈ 1

    random_pol_states = [[random_state(2) for _ ∈ 1:10]; [proj(ComplexF64, i, 2) for i ∈ 1:2]]
    random_pol_bloch_vecs = [bloch_vector(ρ)[2:end] for ρ ∈ random_pol_states]
    @test visibility_steering_cr(ρ, random_pol_states) == visibility_steering_cr(ρ, random_pol_bloch_vecs)
end
