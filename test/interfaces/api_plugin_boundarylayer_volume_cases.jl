# Nonconsecutive tags, opposite wall orientation and an incoming side line.
const TET = raw"""
$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
4
11 0 0 0
12 1 0 0
13 0 1 0
14 0 0 1
$EndNodes
$Elements
8
601 1 2 4 41 14 11
602 1 2 4 42 12 14
603 1 2 4 43 13 14
701 2 2 7 31 11 13 12
702 2 2 7 32 11 12 14
703 2 2 7 33 12 13 14
704 2 2 7 34 13 11 14
901 4 2 9 71 11 12 13 14
$EndElements
"""

const HEX = raw"""
$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
8
1 0 0 0
2 1 0 0
3 1 1 0
4 0 1 0
5 0 0 1
6 1 0 1
7 1 1 1
8 0 1 1
$EndNodes
$Elements
7
11 3 2 7 31 1 2 3 4
12 3 2 7 32 5 6 7 8
13 3 2 7 33 1 2 6 5
14 3 2 7 34 2 3 7 6
15 3 2 7 35 3 4 8 7
16 3 2 7 36 4 1 5 8
21 5 2 9 71 1 2 3 4 5 6 7 8
$EndElements
"""

function with_mesh(f, text)
    mktempdir() do dir
        path = joinpath(dir, "wall.msh")
        write(path, text)
        A.initialize()
        try
            A.option("General.Terminal", 0)
            A.option("Mesh.Renumber", 0)
            A.open(path)
            f()
        finally
            A.finalize()
        end
    end
end

function layers(surfaces; volumes="", thickness=0.15, size=0.05, ratio=2.0)
    A.plugin.set_string("BoundaryLayer", "Surfaces", surfaces)
    A.plugin.set_string("BoundaryLayer", "Volumes", volumes)
    A.plugin.set_number("BoundaryLayer", "Thickness", thickness)
    A.plugin.set_number("BoundaryLayer", "Size", size)
    A.plugin.set_number("BoundaryLayer", "Ratio", ratio)
    A.plugin.run("BoundaryLayer")
end

function measures()
    ids = vcat(A.mesh.get_elements(3, 71)[2]...)
    values = A.mesh.get_element_qualities(ids, "volume")
    @test minimum(A.mesh.get_element_qualities(ids, "minDetJac")) > 0
    @test all(>(0), values)
    return Dict(zip(ids, values))
end
