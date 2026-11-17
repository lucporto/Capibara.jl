@testset "Nonlocality visibility: LP                " begin
    ρ = state_phiplus()
    M_A = measurements_icosahedron()
    M_B = measurements_polyhedronisme(21)
    v_lower = visibility_nonlocality_lp(ρ, M_A, M_B)
    v_upper = visibility_nonlocality_lp(ρ, M_A, M_B; upper = true)
    @test v_upper > 1/sqrt(2)
    @test v_lower < 0.7
    @test v_lower ≈ v_upper * shrinking_factor(measurements_icosahedron()) * shrinking_factor(measurements_polyhedronisme(21)) atol = 1e-5
end

@testset "Nonlocality visibility: Frank-Wolfe       " begin
    ρ = state_phiplus()
    M_A = measurements_icosahedron()
    M_B = measurements_polyhedronisme(16)
    v_lower = visibility_nonlocality_fw(ρ, M_A, M_B)
    v_upper, ineq = visibility_nonlocality_fw(ρ, M_A, M_B; upper = true)
    @test v_lower ≈ visibility_nonlocality_lp(ρ, M_A, M_B) atol = 1e-3
    @test dot(ineq, tensor_probability(state_phiplus(v = v_upper), M_A, M_B)) > (1-1e-7) * bound_local(ineq)
end

@testset "Nonlocality visibility: convex combination" begin
    ρ_real=[0.39433196722500463 0.004063527194669355 -0.018455908278113917 0.31320663947255156
            0.004063527194669355 0.08979326112974952 -0.0006089441954363349 0.01382540917454235
            -0.018455908278113917 -0.0006089441954363349 0.08886298939962693 -0.0050651520542264504
            0.31320663947255156 0.01382540917454235 -0.0050651520542264504 0.42701178224561886]
    ρ_imag=[0.0 0.011814846261924255 -0.0035099174111995275 -0.034383852546323104
            -0.011814846261924255 0.0 -0.010418163316369543 -0.012206421234440292
            0.0035099174111995275 0.010418163316369543 0.0 -0.012240162478548458
            0.034383852546323104 0.012206421234440292 0.012240162478548458 0.0]
    ρ = ρ_real + im*ρ_imag
    @test visibility_nonlocality_posmap(ρ, [state_phiplus(v = 0.6875)]) ≥ 1
end

@testset "Nonlocality visibility: finite            " begin
    phiplus = state_phiplus()
    cg_state = state_collinsgisin()
    M_ico = measurements_icosahedron()
    M_B = measurements_polyhedronisme(21)
    @test visibility_nonlocality_finite(phiplus, 2, 2, M_ico, M_ico) ≈ visibility_nonlocality_finite(phiplus, 3, 3, M_ico, M_ico) atol = 1e-5
    @test visibility_nonlocality_finite(cg_state, 2, M_ico, M_B) > visibility_nonlocality_finite(cg_state, 3, M_ico, M_B)
end
