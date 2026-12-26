module ApiHomologyMshGmshTest

using Test, Tessella

const API = Tessella.API
const FIXTURE = joinpath(@__DIR__, "..", "fixtures", "gmsh_square_physical80.msh")

# Homology on a mesh read from MSH (written by Gmsh 4.15.2: a square with
# physical surface 7 and physical curve 80). Gmsh numbers a chain's physical
# group after the largest physical number of any dimension (81 here);
# Tessella started dimension 0 at 1. The basis point is Gmsh's element 17.
@testset "homology chains on an MSH mesh take Gmsh's physical numbers" begin
    try
        API.initialize(); API.option("General.Terminal", 0)
        API.open(FIXTURE)
        API.mesh.add_homology_request("Homology", [7], [80])
        API.mesh.add_homology_request("Homology", [7], Int[])
        API.mesh.compute_homology()
        @test API.model.get_physical_groups() == [(0, 81), (1, 80), (2, 7)]
        @test API.model.get_physical_name(0, 81) == "H_0{7}1"
        entities = API.model.get_entities_for_physical_group(0, 81)
        @test length(entities) == 1
        @test API.mesh.get_elements(0, entities[1])[2] == [[17]]
    finally
        API.finalize()
    end
end

# The cells of a chain repeat Lines of the model, and hand-made entities can share
# cells too. Gmsh writes and reads such meshes; its tutorial t14 ends with it.
@testset "a mesh in which entities share cells is written and read" begin
    dir = mktempdir(); m = API.mesh; counts() = (length(m.get_nodes()[1]), Dict(zip(Int.(m.get_elements()[1]), length.(m.get_elements()[2]))))
    try
        API.initialize(); API.option("General.Terminal", 0); API.option("Mesh.MeshSizeMax", 0.5); occ = API.model.occ
        ring, _ = occ.cut([(3, occ.add_box(0, 0, 0, 1, 1, 0.3))], [(3, occ.add_box(0.3, 0.3, -1, 0.4, 0.4, 2))]); occ.synchronize()
        group = API.model.add_physical_group(3, [ring[1][2]]); m.add_homology_request("Homology", [group], Int[], [1]); m.generate(3)
        @test sort(first.(API.model.get_physical_groups())) == [1, 3]
        API.option("Mesh.SaveAll", 1); before = counts()
        for name in ("a.msh", "a.msh2", "a.msh3", "a.msh1")
            path = joinpath(dir, name); API.write(path); API.clear(); API.open(path); API.option("Mesh.SaveAll", 1); @test counts() == before
        end
        for shared in (2, 1)        # on two Surfaces, and twice on one
            API.clear(); foreach(s -> API.model.add_discrete_entity(2, s), 1:shared)
            m.add_nodes(2, 1, 1:4, Float64[0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0]); m.add_elements_by_type(1, 2, [1, 2], [1, 2, 3, 1, 3, 4])
            m.add_elements_by_type(shared, 2, [3], [1, 2, 3]); path = joinpath(dir, "shared.msh"); API.write(path)
            API.clear(); API.open(path); @test counts() == (4, Dict(2 => 3))
            shared == 1 && (m.refine(); @test counts() == (9, Dict(2 => 12)))       # as in Gmsh
        end
    finally
        API.finalize()
    end
end

# Gmsh writes a $Nodes total above the blocks' sum when Mesh.SaveAll is off
# and entities are left out (its own reader only sizes an array with it):
# such a file reads, with the nodes it holds.
@testset "an MSH4 node total above the nodes written is read" begin
    path = joinpath(mktempdir(), "declared.msh")
    text = read(FIXTURE, String)
    write(path, replace(text, "9 12 1 12" => "9 14 1 12"))
    try
        API.initialize(); API.option("General.Terminal", 0)
        API.open(path)
        @test length(API.mesh.get_nodes()[1]) == 12
        @test sum(length, API.mesh.get_elements()[2]) == 16
    finally
        API.finalize()
    end
end

end
