@testset "Steering inequalities                     " begin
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

@testset "Bell inequalities                         " begin
    phiplus = state_phiplus()
    cg_state = state_collinsgisin()
    random_rho = random_state(4)
    chsh = game_chsh()
    chsh_local_bound = bound_local(chsh)
    i3322 = tensor_probability(game_inn22(), (2,2,3,3))
    i3322_local_bound = bound_local(i3322)
    @test max_chsh(phiplus) ≈ 2 * sqrt(2)
    @test visibility_chsh(phiplus) ≈ 1/√2 atol=1e-7
    @test Capibara.local_bound_mip(chsh) == 3/4
    @test Capibara.local_bound_mip(i3322) == 1
    @test inequality_score_seesaw(state_phiplus(), chsh) ≈ 1/2 + sqrt(2)/4
    @test inequality_score_seesaw(cg_state, chsh) ≤ 3/4
    @test inequality_score_seesaw(cg_state, i3322) > 1
    @test inequality_score_outer(random_rho, chsh) ≥ inequality_score_seesaw(random_rho, chsh)
    @test inequality_score_outer(random_rho, i3322) ≥ inequality_score_seesaw(random_rho, i3322)

    η_exact = visibility_chsh(phiplus)
    η_upper, M_A, M_B = visibility_inequality_seesaw(phiplus, chsh; return_measurements = true)
    η_lower = visibility_inequality_outer(phiplus, chsh)
    @test 0 < η_lower ≤ η_exact ≤ η_upper
    @test dot(tensor_probability(η_upper * phiplus + (1 - η_upper) * I(4)/4, M_A, M_B), chsh) > chsh_local_bound
    @test inequality_score_outer(η_lower * phiplus + (1 - η_lower) * I(4)/4, chsh) ≤ chsh_local_bound + 1e-10

    η_upper, M_A, M_B = visibility_inequality_seesaw(cg_state, i3322; return_measurements = true)
    η_lower = visibility_inequality_outer(cg_state, i3322)
    @test 0 < η_lower ≤ η_upper
    @test dot(tensor_probability(η_upper * cg_state + (1 - η_upper) * I(4)/4, M_A, M_B), i3322) > i3322_local_bound
    @test inequality_score_outer(η_lower * cg_state + (1 - η_lower) * I(4)/4, i3322) ≤ i3322_local_bound + 1e-10
end
