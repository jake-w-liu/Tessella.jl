using Test,Tessella,TOML

@testset "Surface recombination rejects invalid priority coordinates" begin
    input=Mesh(Float64[0 1 1 0;0 0 1 1;0 0 0 0];tris=Int32[1 1;2 3;3 4])
    for invalid in (zeros(2,4),fill(NaN,3,4),fill(Inf,3,4),fill(true,3,4),fill(1+im,3,4))
        @test_throws ArgumentError recombine_triangles(input;recombine_angle=45.,recombine_priority_coords=invalid)
    end
end
