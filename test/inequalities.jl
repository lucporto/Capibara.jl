@testset "Inequalities" begin
    ρ = state_phiplus()
    M = measurements_half_fibonacci(6)
    v_upper, W = visibility_steering_sdp(ρ, M; upper = true, return_certificate = true)
    violation = dot(steering_assemblage(ρ, M), W)
    best_violation, best_M = optimize_measurements(ρ, W; return_measurements = true)
    @test unsteerable_bound(W) ≈ 0 atol = 1e-7
    @test v_upper ≈ 1 - violation
    @test best_violation ≈ dot(steering_assemblage(ρ, best_M), W)
    @test best_violation ≥ violation
end
