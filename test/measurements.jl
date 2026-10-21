@testset "Measurements" begin
    A = random_projective_measurement()
    M_rand = measurements_projective_random(10)
    @test test_povm(A)
    @test all(x -> test_povm(x), M_rand)
    @test length(M_rand) == 10
    for m ∈ (9, 13)
        M_ruiz = measurements_ruiz(m)
        @test length(M_ruiz) == m
        @test all(x -> test_povm(x), M_ruiz)
    end
    @test all(x -> test_povm(x), measurements_icosahedron())
    @test all(x -> test_povm(x), measurements_half_fibonacci(10))
    @test all(x -> test_povm(x), measurements_polyhedronisme(16))
    @test measurements(9) == measurements_ruiz(9)
    @test measurements(10) == measurements_half_fibonacci(10)
    @test measurements(13) == measurements_ruiz(13)
    @test measurements(16) == measurements_polyhedronisme(16)
end
