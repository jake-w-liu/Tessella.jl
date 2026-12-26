module APIMeshAttributesTest
# Groups, names, tags and relations of the entities change after the mesh is made or
# read. The mesh stays, as in Gmsh 4.15.2, and a file has what the model has by then.
using Test, Tessella
include("api_mesh_common.jl")

const X_TO_1 = [1.0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
section(text, name) = occursin("\$$name\n", text) ? split(split(text, "\$$name\n")[2], "\$End$name")[1] : ""
function written(version)
    return mktempdir() do directory
        path = joinpath(directory, "written.msh"); A.option("Mesh.SaveAll", 1); A.option("Mesh.MshFileVersion", version)
        A.write(path); replace(read(path, String), "\r\n" => "\n")
    end
end
content() = (G.get_nodes(), G.get_elements(), G.get_periodic_nodes(1, 2))
relate(; slave=2) = G.set_periodic(1, [slave], [4], X_TO_1)

const GROUPS = [
    "a group" => () -> A.model.add_physical_group(2, [1]; tag=8, name="floor"),
    "two groups of one Curve" => () -> (A.model.add_physical_group(1, [1, 2]; tag=5); A.model.add_physical_group(1, [1]; tag=3, name="again")),
    "a removed group" => () -> (A.model.add_physical_group(2, [1]; tag=8); A.model.add_physical_group(1, [3]; tag=4); A.model.remove_physical_groups([(2, 8)])),
    "all groups removed" => () -> (A.model.add_physical_group(2, [1]; tag=8, name="floor"); A.model.remove_physical_groups()),
    "names" => () -> (A.model.add_physical_group(2, [1]; tag=8, name="floor"); A.model.set_physical_name(2, 8, "roof"); A.model.set_entity_name(2, 1, "face")),
    "a removed name" => () -> (A.model.add_physical_group(2, [1]; tag=8, name="floor"); A.model.remove_physical_name("floor"))]

@testset "groups after the mesh are as good as groups before, order $order" for order in (1, 2)
    session("Mesh.ElementOrder" => order) do
        start() = (A.clear(); square(; n=3); relate())
        for (name, change) in GROUPS
            start(); change(); G.generate(2); expected = written.((2.2, 4.1))
            # Gmsh 4.15.2 reconstructs missing midpoint pairs on open.
            # A file relation then writes all pairs, even with the default
            # Mesh.HighOrderSavePeriodic=0. Compare to the complete relation.
            A.option("Mesh.HighOrderSavePeriodic", 1)
            complete = written.((2.2, 4.1))
            A.option("Mesh.HighOrderSavePeriodic", 0)
            for i in eachindex(expected)
                @test (section(expected[i], "Periodic") == section(complete[i], "Periodic")) == (order == 1)
            end
            for read in (false, true)
                start(); G.generate(2)
                if read
                    path = joinpath(mktempdir(), "read.msh"); write(path, written(4.1)); A.clear(); A.open(path)
                end
                old = content(); held = G.get(); change(); found = written.((2.2, 4.1))
                @test (name, content()) == (name, old) && G.get().coords == held.coords
                # Format 2.2 has the group of every element. A mesh made with groups has other element numbers.
                @test read || (name, found[1]) == (name, expected[1])
                @test sort(split(section(found[1], "Elements"), "\n")) == sort(split(section(expected[1], "Elements"), "\n"))
                @test section.(found, "PhysicalNames") == section.(expected, "PhysicalNames")
                @test section.(found, "Periodic") == section.(read ? complete : expected, "Periodic")
                @test !isempty(section(found[2], "Periodic"))
            end
        end
    end
end

@testset "tags, embedded Points and relations after the mesh" begin
    session() do
        square(; n=3); G.generate(2); old = nodes(); @test section(written(4.1), "Periodic") == ""
        relate(); pairs = G.get_periodic_nodes(1, 2)
        @test nodes() == old && pairs.master_entity == 4 && length(pairs.slave_nodes) == 3 &&
              all(((n, m),) -> isapprox(place(n) - place(m), [1, 0, 0]; atol=1e-9), zip(pairs.slave_nodes, pairs.master_nodes))
        @test occursin("1 2 4\n", section(written(4.1), "Periodic"))
        A.model.geo.synchronize(); G.embed(0, [1], 2, 1); G.remove_embedded([(2, 1)]); @test nodes() == old && size(G.get().coords, 2) == 9
        A.model.set_tag(1, 2, 60); A.model.set_tag(2, 1, 50)
        @test nodes() == old && length(G.get_nodes(1, 60)[1]) == 1 && types(2, 50) == Dict(2 => 8) && occursin("1 60 4\n", section(written(4.1), "Periodic"))
        # The Curves keep their mesh and their relation without the Surface.
        A.model.remove_entities([(2, 50)]); @test types() == Dict(1 => 8, 15 => 4) && occursin("1 60 4\n", section(written(4.1), "Periodic"))
        A.model.remove_entities([(1, 60)]); @test types() == Dict(1 => 6, 15 => 4) && !occursin("1 60 4\n", section(written(4.1), "Periodic"))
        # Curves with other numbers of nodes have no mesh in common: it is made again.
        A.clear(); square(; n=3); G.set_transfinite_curve(4, 5); G.remove_constraints([(2, 1)]); G.generate(2); relate()
        @test accepted("no mesh", [(G.get, ())]) == []
        G.generate(2); @test length(G.get_periodic_nodes(1, 2).slave_nodes) == 5
        # The next mesh keeps the nodes of the Curves, which are not transfinite here.
        A.clear(); square(size=0.3); G.generate(2); relate(); before = G.get_periodic_nodes(1, 2).slave_nodes; G.generate(2)
        @test length(before) == length(G.get_periodic_nodes(1, 2).slave_nodes) == 5 && Tessella.validate(G.get()).ok
        # A Point that is new when it is embedded gets its node with the next mesh.
        A.clear(); square(size=0.5); G.generate(2); A.model.add_point(0.4, 0.45, 0; tag=9, meshSize=0.5); G.embed(0, [9], 2, 1); G.generate(2)
        @test only(G.get_nodes(0, 9)[1]) in G.get_nodes(2, 1, true)[1] || only(G.get_nodes(0, 9)[1]) in reduce(vcat, G.get_elements(2, 1)[3])
    end
end

end
