@testset "Polytopes                                 " begin
    bipy = polytope_hexagonal_bipyramid(Float64)
    @test eltype(bipy) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, bipy)

    delta = polytope_deltahedron()
    @test eltype(delta) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, delta)

    ico = polytope_icosahedron()
    @test eltype(ico) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, ico)
    @test shrinking_factor(ico) ≈ sqrt((5 + 2 * sqrt(5))/15)

    hexa = polytope_tetrakis_hexahedron()
    @test eltype(hexa) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, hexa)

    hepta = polytope_heptagonal_antiprism()
    @test eltype(hepta) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, hepta)

    eq_triangles = polytope_equilateral_triangles()
    @test eltype(eq_triangles) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, eq_triangles)

    tri_hex = polytope_triangle_hexagon()
    @test eltype(tri_hex) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, tri_hex)

    pentagons = polytope_regular_pentagons()
    @test eltype(pentagons) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, pentagons)

    four_triangles = polytope_four_triangles()
    @test eltype(four_triangles) == SVector{3,Float64}
    @test all(x -> norm(x) ≈ 1, four_triangles)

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

    @test polytope(8) == polytope_hexagonal_bipyramid()
    @test polytope(10) == polytope_deltahedron()
    @test polytope(12) == polytope_icosahedron()
    @test polytope(14) == polytope_tetrakis_hexahedron()
    @test polytope(16) == polytope_heptagonal_antiprism()
    @test polytope(18) == polytope_equilateral_triangles()
    @test polytope(20) == polytope_triangle_hexagon()
    @test polytope(22) == polytope_regular_pentagons()
    @test polytope(24) == polytope_four_triangles()
    @test polytope(26) == polytope_fibonacci(26)
    @test polytope(72) == polytope_spherical_covering(72)
end
