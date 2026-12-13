@testset "Steering visibility: critical radius      " begin
    pol_icosahedron = polytope_icosahedron()
    ρ = state_phiplus()
    v_lower = visibility_steering_radius(ρ, pol_icosahedron)
    v_upper = visibility_steering_radius(ρ, pol_icosahedron; upper = true)
    v_lower_sym = visibility_steering_radius_sym(ρ, 5, 10)
    v_upper_sym = visibility_steering_radius_sym(ρ, 5, 10; upper=true)
    @test v_lower ≤ 0.5
    @test v_lower_sym ≤ 0.5
    @test v_upper > 0.5
    @test v_upper_sym > 0.5

    random_pol_states = [[random_state(2) for _ ∈ 1:10]; [proj(ComplexF64, i, 2) for i ∈ 1:2]]
    random_pol_bloch_vecs = [bloch_vector(ρ)[2:end] for ρ ∈ random_pol_states]
    @test visibility_steering_radius(ρ, random_pol_states) ≈ visibility_steering_radius(ρ, random_pol_bloch_vecs) atol = 1e-12
end

@testset "Steering visibility: SDP                  " begin
    M = measurements_projective_random(5)
    ρ = state_phiplus()
    ir = 1 / (1 + incompatibility_robustness(M; noise = :depolarizing))
    v_lower = visibility_steering_sdp(ρ, M)
    v_upper = visibility_steering_sdp(ρ, M; upper = true)
    @test v_upper ≈ ir atol = 1e-7
    @test v_lower ≈ ir * shrinking_factor(M) atol = 1e-7
end

@testset "Steering visibility: finite               " begin
    ρ = state_phiplus()
    M = measurements_icosahedron()
    v_lower = visibility_steering_finite(state_phiplus(), 2, M)
    v_upper, bestM = visibility_steering_finite(state_phiplus(), 2, M; upper = true, return_measurements=true)
    @test v_lower ≈ shrinking_factor(M) * v_upper atol = 10e-5
    @test v_upper ≈ visibility_steering_sdp(state_phiplus(), bestM; upper = true) atol = 10e-5
end

@testset "Steering visibility: LP                   " begin
    ρ = state_phiplus()
    M = measurements_polyhedronisme(136)
    pol = polytope_icosahedron()
    v_lower = visibility_steering_lp(ρ, M, pol)
    v_upper = visibility_steering_lp(ρ, M, pol; upper = true)
    @test v_upper > 0.5
    @test v_lower ≤ 0.5
end

@testset "Steering visibility: seesaw               " begin
    v_default, M_default = visibility_steering_seesaw(I(4)/4; return_measurements = true)
    @test v_default == 1.0
    @test length(M_default) == 12
    @test M_default == measurements_four_triangles()

    M = measurements_projective_random(6)
    ρ = state_phiplus()
    @test visibility_steering_seesaw(ρ, M) ≤ visibility_steering_sdp(ρ, M; upper = true)
end
