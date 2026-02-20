@testset "Polytopes" begin
    @test eltype(polytope_icosahedron()) == SVector{3, Float64}
    @test eltype(polytope_fibonacci(15)) == SVector{3, Float64}
    @test eltype(polytope_half_fibonacci(15)) == SVector{3, Float64}
    @test all(x -> norm(x) ≈ 1, polytope_icosahedron())
    @test all(x -> norm(x) ≈ 1, polytope_fibonacci(15))
    @test all(x -> norm(x) ≈ 1, polytope_half_fibonacci(15))
end