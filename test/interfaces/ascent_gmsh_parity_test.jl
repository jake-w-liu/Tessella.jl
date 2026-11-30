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

# A surface in Physical groups 14 and 12, curve 2 in groups 9 and 3.
const TWO_GROUPS_GEO = """
Point(1)={0,0,0,2}; Point(2)={1,0,0,2}; Point(3)={1,1,0,2}; Point(4)={0,1,0,2};
Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
Physical Surface("outer",14)={1};
Physical Surface("ground",12)={1};
Physical Curve("c9",9)={1,2};
Physical Curve("c3",3)={2,3};
"""

# `gmsh -2 two_groups.geo -format msh2`: one record per cell and group, groups
# in ascending tag order, records numbered consecutively.
const TWO_GROUPS_ELEMENTS = """
\$Elements
12
1 1 2 9 1 1 2
2 1 2 3 2 2 3
3 1 2 9 2 2 3
4 1 2 3 3 3 4
5 2 2 12 1 1 2 5
6 2 2 14 1 1 2 5
7 2 2 12 1 4 1 5
8 2 2 14 1 4 1 5
9 2 2 12 1 2 3 5
10 2 2 14 1 2 3 5
11 2 2 12 1 3 4 5
12 2 2 14 1 3 4 5
\$EndElements
"""

function cli(args...)
    redirect_stdio(stdout = devnull, stderr = devnull) do
        Tessella.CLI.main(String[string(a) for a in args])
    end
end

function section(path, name)
    text = replace(read(path, String), "\r\n" => "\n")
    i = findfirst("\$" * name * "\n", text)
    j = findfirst("\$End" * name * "\n", text)
    return text[first(i):last(j)]
end

@testset "ASCENT: MSH 2.2 output writes a cell once per Physical group" begin
    mktempdir() do dir
        geo = joinpath(dir, "two_groups.geo")
        write(geo, TWO_GROUPS_GEO)
        out = joinpath(dir, "two_groups.msh")
        cli("-2", geo, "-format", "msh2", "-o", out)
        @test section(out, "Elements") == TWO_GROUPS_ELEMENTS
        # and reads back with both groups on each entity
        opened(read(out, String)) do
            @test [(d, t, API.model.get_entities_for_physical_group(d, t))
                   for (d, t) in API.model.get_physical_groups()] ==
                  [(1, 3, [2, 3]), (1, 9, [1, 2]), (2, 12, [1]), (2, 14, [1])]
        end
    end
end

const SQUARE_GEO = """
Point(1)={0,0,0,1}; Point(2)={1,0,0,1}; Point(3)={1,1,0,1}; Point(4)={0,1,0,1};
Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
"""

function node_count_and_types(path)
    lines = split(replace(read(path, String), "\r\n" => "\n"), '\n')
    n = parse(Int, lines[findfirst(==("\$Nodes"), lines) + 1])
    e = findfirst(==("\$Elements"), lines); ee = findfirst(==("\$EndElements"), lines)
    return n, sort!(unique(parse.(Int, getindex.(split.(lines[e+2:ee-1]), 2))))
end

@testset "ASCENT: CLI arguments as Gmsh's command line" begin
    mktempdir() do dir
        plain = joinpath(dir, "plain.geo"); write(plain, SQUARE_GEO)
        scripted = joinpath(dir, "scripted.geo")
        write(scripted, SQUARE_GEO * "Mesh.MeshSizeMax = 0.5;\nMesh.ElementOrder = 1;\n")
        # ASCENT's `_run_gmsh_mesh` appends its own `-o`: the last one wins and
        # the earlier name is never written.
        first_out = joinpath(dir, "first.msh"); last_out = joinpath(dir, "last.msh")
        cli("-2", plain, "-o", first_out, "-format", "msh2", "-o", last_out)
        @test isfile(last_out) && !isfile(first_out)
        # Options set on the command line are the run's initial values; a
        # script assignment overrides them (Gmsh 4.15.2: 5, 44, 13 nodes for
        # the plain square, 12 nodes and linear elements for the scripted one).
        out = joinpath(dir, "o.msh")
        counts = Dict{Tuple{String,String},Tuple{Int,Vector{Int}}}()
        for (name, geo) in (("plain", plain), ("scripted", scripted)),
                (label, args) in (("none", String[]), ("clmax", ["-clmax", "0.2"]),
                                  ("order", ["-order", "2"]))
            cli("-2", geo, args..., "-format", "msh2", "-o", out)
            counts[(name, label)] = node_count_and_types(out)
        end
        @test counts[("plain", "none")] == (5, [1, 2, 15])
        @test counts[("plain", "order")] == (13, [8, 9, 15])
        @test counts[("scripted", "none")] == (12, [1, 2, 15])
        @test counts[("scripted", "clmax")] == (12, [1, 2, 15])
        @test counts[("scripted", "order")] == (12, [1, 2, 15])
        # An unstructured count: Gmsh's exactly on x86-64.
        if Sys.ARCH === :x86_64
            @test counts[("plain", "clmax")] == (44, [1, 2, 15])
        else
            @test 40 <= counts[("plain", "clmax")][1] <= 48
        end
    end
end

end # module
