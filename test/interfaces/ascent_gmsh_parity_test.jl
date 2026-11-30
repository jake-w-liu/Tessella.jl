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

end # module
