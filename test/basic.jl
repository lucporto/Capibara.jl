@testset "Entanglement visibility                   " begin
    @test is_separable(state_phiplus()) == false
    @test is_separable(I(4)/4) == true
    @test visibility_entanglement(I(4)/4) ≈ 1.0
    @test visibility_entanglement(state_phiplus()) ≈ 1/3 atol=1e-7
end

@testset "Steering assemblage                       " begin
    M = [random_povm(2, 2) for _ ∈ 1:5]
    @test steering_assemblage(state_phiplus(), M) == [transpose(M[x][a])/2 for a ∈ 1:2, x ∈ 1:5]

    ρ = random_state(4)
    ρ_B = partial_trace(ρ, 1, [2, 2])
    σ = steering_assemblage(ρ, M)
    for x ∈ 1:5
        @test sum(σ[a, x] for a ∈ 1:2) ≈ ρ_B
    end
end

@testset "Shrinking factor                          " begin
    square_vertices = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]]
    @test shrinking_factor(square_vertices) == 1
    cube_vertices = [
        [-1.0, -1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [1.0, -1.0, 1.0],
        [1.0, 1.0, -1.0],
        [1.0, 1.0, 1.0]
    ]
    cube_states = bloch_operator.(cube_vertices)
    cube_measurements = povm_dichotomic.(cube_states[1:6]; warn = false)
    @test shrinking_factor(cube_vertices) == 1
    @test shrinking_factor(cube_states) == 1
    @test shrinking_factor(cube_measurements) == 1
end
