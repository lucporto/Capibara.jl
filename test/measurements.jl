@testset "Measurements" begin
    A = random_projective_measurement()
    M = measurements_projective_random(10)
    @test test_povm(A)
    @test all(x -> test_povm(x), M)
    @test length(M) == 10
    @test all(x -> test_povm(x), measurements_icosahedron())
    @test all(x -> test_povm(x), measurements_bidu_small())
    @test all(x -> test_povm(x), measurements_bidu_big())
    @test all(x -> test_povm(x), measurements_half_fibonacci(10))
    @test all(x -> test_povm(x), measurements_polyhedronisme(6))
end
