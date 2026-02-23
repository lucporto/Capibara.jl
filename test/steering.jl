@testset "Critical radius" begin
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
