@testset "Polytopes" begin
    ico = polytope_icosahedron()
    @test eltype(ico) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, ico)
    @test shrinking_factor(ico) ≈ sqrt((5 + 2 * sqrt(5))/15)

    for m ∈ (18, 26)
        ruiz = polytope_ruiz(m)
        @test eltype(ruiz) == SVector{3,Float64}
        @test length(ruiz) == m
        @test all(x -> norm(x) ≈ 1, ruiz)
    end

    fib15 = polytope_fibonacci(15)
    @test eltype(fib15) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, fib15)

    half_fib15 = polytope_half_fibonacci(15)
    @test eltype(half_fib15) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, half_fib15)

    pol72 = polytope_spherical_covering(72)
    @test eltype(pol72) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, pol72)

    polsym = polytope_symmetric(10, 10)
    @test eltype(polsym) == SVector{3, Float64}
    @test all(x -> norm(x) ≈ 1, polsym)

    @test polytope(10) == polytope_fibonacci(10)
    @test polytope(26) == polytope_ruiz(26)
    @test polytope(72) == polytope_spherical_covering(72)
end
