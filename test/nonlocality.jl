@testset "Nonlocality visibility: LP" begin
    ρ = state_phiplus()
    M_A = measurements_icosahedron()
    M_B = measurements_polyhedronisme(21)
    v_lower = visibility_nonlocality_lp(ρ, M_A, M_B)
    v_upper = visibility_nonlocality_lp(ρ, M_A, M_B; upper = true)
    @test v_upper > 1/sqrt(2)
    @test v_lower < 0.7
end