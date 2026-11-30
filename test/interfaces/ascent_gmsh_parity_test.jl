# What ASCENT's mesh path (GridapGmsh's `GmshDiscreteModel` calls on the MSH 2.2
# files that `gmsh -3 project.geo -format msh2` writes) needs to see exactly as
# Gmsh 4.15.2 shows it. Expected values are the Python `gmsh` 4.15.2 wheel's.
module AscentGmshParityTest

using Test, Tessella
const API = Tessella.API

# `gmsh.model.mesh.setPeriodic(1,[2],[4],x+1)` on a unit square, MSH 2.2 output.
const PERIODIC_MSH2 = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$PhysicalNames
2
1 2 "lr"
2 1 "s"
\$EndPhysicalNames
\$Nodes
5
1 0 0 0
2 1 0 0
3 1 1 0
4 0 1 0
5 0.5 0.5 0
\$EndNodes
\$Elements
6
1 1 2 2 2 2 3
2 1 2 2 4 4 1
3 2 2 1 1 1 2 5
4 2 2 1 1 4 1 5
5 2 2 1 1 2 3 5
6 2 2 1 1 3 4 5
\$EndElements
\$Periodic
1
1 2 4
Affine 1 0 0 1 0 1 0 0 0 0 1 0 0 0 0 1
2
2 1
3 4
\$EndPeriodic
"""

function opened(f, text; options = ())
    path = tempname() * ".msh"
    write(path, text)
    API.initialize()
    try
        for (name, value) in options
            API.option(name, value)
        end
        API.open(path)
        return f()
    finally
        API.finalize()
        rm(path; force = true)
    end
end

@testset "ASCENT: MSH 2.2 periodic section follows Mesh.IgnorePeriodicity" begin
    # Gmsh's default (IgnorePeriodicity = 1) skips the section: getPeriodicNodes
    # returns the entity itself and no pairs.
    opened(PERIODIC_MSH2) do
        @test API.model.get_entities() == [(1, 2), (1, 4), (2, 1)]
        master, slaves, masters, affine = API.mesh.get_periodic_nodes(1, 2)
        @test master == 2 && isempty(slaves) && isempty(masters) && isempty(affine)
    end
    opened(PERIODIC_MSH2; options = ("Mesh.IgnorePeriodicity" => 0,)) do
        master, slaves, masters, affine = API.mesh.get_periodic_nodes(1, 2)
        @test master == 4
        @test collect(zip(slaves, masters)) == [(2, 1), (3, 4)]
        @test affine == [1.0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
    end
end

# A surface and a curve each in two Physical groups: Gmsh's MSH2 writer emits
# every cell once per group, and its reader keeps every copy.
const DUPLICATE_MSH2 = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$PhysicalNames
4
1 21 "a"
1 22 "b"
2 11 "ground"
2 14 "outer"
\$EndPhysicalNames
\$Nodes
5
1 0 0 0
2 1 0 0
3 1 1 0
4 0 1 0
5 0.5 0.5 0
\$EndNodes
\$Elements
10
1 1 2 21 1 1 2
2 1 2 22 1 1 2
3 2 2 11 1 1 2 5
4 2 2 14 1 1 2 5
5 2 2 11 1 4 1 5
6 2 2 14 1 4 1 5
7 2 2 11 1 2 3 5
8 2 2 14 1 2 3 5
9 2 2 11 1 3 4 5
10 2 2 14 1 3 4 5
\$EndElements
"""

@testset "ASCENT: MSH 2.2 cells repeated per Physical group are kept" begin
    opened(DUPLICATE_MSH2) do
        API.mesh.renumber_nodes()
        API.mesh.renumber_elements()
        @test API.model.get_entities() == [(1, 1), (2, 1)]
        types, tags, nodes = API.mesh.get_elements(2, 1)
        @test types == [2]
        @test tags[1] == 3:10
        @test nodes[1] == [1, 2, 5, 1, 2, 5, 4, 1, 5, 4, 1, 5, 2, 3, 5, 2, 3, 5, 3, 4, 5, 3, 4, 5]
        types, tags, nodes = API.mesh.get_elements(1, 1)
        @test types == [1] && tags[1] == [1, 2] && nodes[1] == [1, 2, 1, 2]
        @test [(d, t, API.model.get_entities_for_physical_group(d, t))
               for (d, t) in API.model.get_physical_groups()] ==
              [(1, 21, [1]), (1, 22, [1]), (2, 11, [1]), (2, 14, [1])]
    end
end

end # module
