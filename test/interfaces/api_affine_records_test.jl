module APIAffineRecordsTest
using Test, Tessella
include("api_mesh_common.jl")

const STRETCH = [2.,0,0,0, 0,1,0,0, 0,0,1,0]
const REFLECT = [-1.,0,0,0, 0,1,0,0, 0,0,1,0]

@testset "discrete coordinates stay finite and changes are atomic" begin
    for generated in (false, true)
        session(("Mesh.Renumber", 0)) do
            A.model.add_discrete_entity(1, 7)
            G.add_nodes(1, 7, [1, 2], [1.,0,0, 2,0,0])
            G.add_elements_by_type(7, 1, [1], [1, 2])
            generated && G.generate(1)
            A.model.add_discrete_entity(1, 8)
            G.add_nodes(1, 8, [3], [1e308,0,0])
            before = G.get_nodes()
            @test_throws ArgumentError G.affine_transform(STRETCH)
            @test G.get_nodes() == before
            @test_throws ArgumentError G.affine_transform(STRETCH, [(1, 7), (1, 99)])
            @test G.get_nodes() == before
            # The product overflows but the translated result is finite.
            G.affine_transform([2.,0,0,-1e308, 0,1,0,0, 0,0,1,0], [(1, 8)])
            @test place(3) == [1e308, 0, 0]
        end
    end
end

@testset "reversal follows vertex ownership" begin
    for generated in (false, true)
        session(("Mesh.Renumber", 0)) do
            A.model.add_discrete_entity(1, 7)
            A.model.add_discrete_entity(1, 8)
            G.add_nodes(1, 7, [1, 2], [1.,0,0, 2,0,0])
            G.add_nodes(1, 8, [3], [3.,0,0])
            G.add_elements_by_type(7, 1, [1], [2, 3])
            G.add_elements_by_type(8, 1, [2], [1, 2])
            generated && G.generate(1)
            G.affine_transform(REFLECT, [(1, 7)])
            @test place(1) == [-1, 0, 0] && place(3) == [3, 0, 0]
            @test G.get_element(1)[2] == [2, 3]
            @test G.get_element(2)[2] == [2, 1]
        end
    end
end

@testset "affine changes on a tagged mesh" begin
    session(("Mesh.Renumber", 0)) do
        A.model.add_discrete_entity(3, 7)
        G.add_nodes(3, 7, 1:4, vec(lagrange_nodes(4)))
        G.add_elements_by_type(7, 4, [1], 1:4)
        G.generate(3)
        G.affine_transform(REFLECT, [(3, 7)])
        @test G.get_element(1)[2] == [2, 1, 3, 4]
        @test place(2) == [-1, 0, 0]
        moved = G.affine_transform(STRETCH)
        @test place(2) == [-2, 0, 0]
        moved.coords .= 42
        only(moved.blocks).nodes .= 1
        @test place(2) == [-2, 0, 0]
        @test G.get_element(1)[2] == [2, 1, 3, 4]
    end
end
end
