@testset "Polytopes" begin
    ico = polytope_icosahedron()
    @test eltype(ico) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, ico)
    @test shrinking_factor(ico) ≈ sqrt((5 + 2 * sqrt(5))/15)

    fib15 = polytope_fibonacci(15)
    @test eltype(fib15) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, fib15)

    half_fib15 = polytope_half_fibonacci(15)
    @test eltype(half_fib15) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, half_fib15)

    pol72 = polytope_spherical_covering(72)
    @test eltype(pol72) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, pol72)
end
