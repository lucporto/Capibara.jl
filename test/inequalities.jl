@testset "Steering inequalities" begin
    ρ = 0.9 * state_phiplus() + 0.1 * random_state(4)
    M = measurements_half_fibonacci(6)
    v_upper, W = visibility_steering_sdp(ρ, M; upper = true, return_witness = true)
    violation = dot(steering_assemblage(ρ, M), W)
    best_violation, best_M = inequality_score_steering(ρ, W; return_measurements = true)
    @test unsteerable_bound(W) ≈ 0 atol = 1e-5
    @test v_upper ≈ 1 - violation
    @test best_violation ≈ dot(steering_assemblage(ρ, best_M), W)
    @test best_violation ≥ violation
end

@testset "Bell inequalities" begin
    phiplus = state_phiplus()
    cg_state = state_collinsgisin()
    random_rho = random_state(4)
    chsh = game_chsh()
    i3322 = tensor_probability(game_inn22(), (2,2,3,3))
    @test max_chsh(phiplus) ≈ 2 * sqrt(2)
    @test visibility_chsh(phiplus) ≈ 1/√2 atol=1e-7
    @test local_bound_mip(chsh) == 3/4
    @test local_bound_mip(i3322) == 1
    @test inequality_score_seesaw(state_phiplus(), chsh) ≈ 1/2 + sqrt(2)/4
    @test inequality_score_seesaw(cg_state, chsh) ≤ 3/4
    @test inequality_score_seesaw(cg_state, i3322) > 1
    @test inequality_score_outer(random_rho, chsh) ≥ inequality_score_seesaw(random_rho, chsh)
    @test inequality_score_outer(random_rho, i3322) ≥ inequality_score_seesaw(random_rho, i3322)
end
