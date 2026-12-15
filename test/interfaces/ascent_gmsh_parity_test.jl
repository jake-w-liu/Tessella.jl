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

@testset "MSH2 periodic links follow the exported elementary entities" begin
    # Only a surface and its two periodic sides survive physical selection.
    # The points still have nodes and MSH4 entity records, but no elements.
    coords = [0 0 1 1; 0 1 0 1; 0 0 0 0]
    entities = Dict(
        (2,1)=>MixedEntity(2,1,(0,0,0,1,1,0);physical_tags=[3]),
        (1,1)=>MixedEntity(1,1,(0,0,0,0,1,0);physical_tags=[1]),
        (1,2)=>MixedEntity(1,2,(1,0,0,1,1,0);physical_tags=[2]),
        (0,1)=>MixedEntity(0,1,(0,0,0)), (0,3)=>MixedEntity(0,3,(1,0,0)))
    data = MixedEntityData(entities;
        node_entities=[(0,1),(1,1),(0,3),(1,2)],node_parametric=fill(nothing,4),
        external_node_tags=collect(1:4),block_entities=[[1,1],[1,2]],
        external_element_tags=[[1,2],[3,4]])
    # Consecutive triangle and line records use tag 1 in different dimensions.
    mesh = MixedMesh(coords,[ElementBlock(2,[1 1; 3 4; 4 2],[3,3]),
        ElementBlock(1,[1 3; 2 4],[1,2])];entity_data=data,
        periodic_links=[MixedPeriodicLink(0,3,1,[3],[1]),
                        MixedPeriodicLink(1,2,1,[3,4],[1,2])])
    mktempdir() do dir
        path = joinpath(dir,"filtered.msh")
        for version in (2.2,4.1), binary in (false,true)
            write_mixed_msh(path,mesh;version,binary)
            actual = read_mixed_msh(path)
            @test validate(actual).ok
            @test sort([link.dim for link in actual.periodic_links]) ==
                  (version == 2.2 ? [1] : [0,1])
            edge = only(filter(link -> link.dim == 1,actual.periodic_links))
            @test (edge.slave_entity,edge.master_entity) == (2,1)
            @test actual.coords[:,edge.slave_nodes] - actual.coords[:,edge.master_nodes] ==
                  [1 1; 0 0; 0 0]
        end
    end
    @test length(mesh.periodic_links) == 2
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

# ASCENT's own call sequence (ASCENT/test/test_fetd_3d.jl), verbatim, against
# Gmsh's Julia module layout and names; then the calls GridapGmsh's
# GmshDiscreteModel makes on the written file.
@testset "ASCENT: Gmsh's Julia API names (Tessella.gmsh)" begin
    gmsh = Tessella.gmsh
    @test gmsh.isInitialized() == 0
    mktempdir() do directory
        mesh_path = joinpath(directory, "fetd_box.msh")
        gmsh.initialize(["-noenv"])
        @test gmsh.isInitialized() == 1
        try
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.model.add("fetd_box")
            geometry = gmsh.model.geo
            p1 = geometry.addPoint(0, 0, 0, 0.35)
            p2 = geometry.addPoint(1.0, 0, 0, 0.35)
            p3 = geometry.addPoint(1.0, 0.8, 0, 0.35)
            p4 = geometry.addPoint(0, 0.8, 0, 0.35)
            l1 = geometry.addLine(p1, p2)
            l2 = geometry.addLine(p2, p3)
            l3 = geometry.addLine(p3, p4)
            l4 = geometry.addLine(p4, p1)
            loop = geometry.addCurveLoop([l1, l2, l3, l4])
            base = geometry.addPlaneSurface([loop])
            geometry.synchronize()
            extrusion = geometry.extrude([(2, base)], 0, 0, 0.6)
            geometry.synchronize()
            @test collect(extrusion) == [(2, 26), (3, 1), (2, 13), (2, 17), (2, 21), (2, 25)]
            volume = extrusion[2][2]
            gmsh.model.addPhysicalGroup(3, [volume], 1)
            gmsh.model.setPhysicalName(3, 1, "interior")
            surfaces = [tag for (_, tag) in gmsh.model.getEntities(2)]
            gmsh.model.addPhysicalGroup(2, surfaces, 2)
            gmsh.model.setPhysicalName(2, 2, "wall")
            gmsh.option.setNumber("Mesh.MeshSizeMax", 0.35)
            gmsh.model.mesh.generate(3)
            gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
            gmsh.write(mesh_path)
        finally
            gmsh.finalize()
        end
        @test gmsh.isInitialized() == 0
        # GridapGmsh.GmshDiscreteModel(mshfile)
        gmsh.initialize()
        try
            gmsh.option.setNumber("General.Terminal", 1)
            gmsh.option.setNumber("Mesh.SaveAll", 1)
            gmsh.option.setNumber("Mesh.MedImportGroupsOfNodes", 1)
            gmsh.open(mesh_path)
            gmsh.model.mesh.renumberNodes()
            gmsh.model.mesh.renumberElements()
            elemTypes, = gmsh.model.mesh.getElements()
            @test sort(Int.(elemTypes)) == [2, 4]   # MSH2 keeps the Physical cells only
            name, dim, order, numv, parv, nprimary = gmsh.model.mesh.getElementProperties(4)
            @test (name, dim, order, numv, nprimary) == ("Tetrahedron 4", 3, 1, 4, 4)
            nodeTags, coord, = gmsh.model.mesh.getNodes()
            @test nodeTags == 1:length(nodeTags) && length(coord) == 3length(nodeTags)
            types3, tags3, = gmsh.model.mesh.getElements(3)
            if Sys.ARCH === :x86_64      # a planar, constant-size input
                @test (length(nodeTags), length(tags3[1])) == (66, 154)
            else
                @test 55 <= length(nodeTags) <= 77
            end
            @test gmsh.model.getPhysicalGroups() == [(2, 2), (3, 1)]
            @test gmsh.model.getEntitiesForPhysicalGroup(2, 2) == [1, 13, 17, 21, 25, 26]
            @test gmsh.model.getPhysicalName(3, 1) == "interior"
            tagMaster, slaves, = gmsh.model.mesh.getPeriodicNodes(2, 1)
            @test tagMaster == 1 && isempty(slaves)
        finally
            gmsh.finalize()
        end
        # gmsh.model.geo.addCircleArc (ASCENT/test/test_curvilinear_tet.jl)
        gmsh.initialize()
        try
            g = gmsh.model.geo
            pc = g.addPoint(0, 0, 0, 0.5); p1 = g.addPoint(1, 0, 0, 0.5)
            p2 = g.addPoint(0, 1, 0, 0.5)
            arc = g.addCircleArc(p1, pc, p2)
            g.synchronize()
            @test arc == 1
            @test isapprox(collect(gmsh.model.getValue(1, arc, [0.5])),
                           [sqrt(0.5), sqrt(0.5), 0.0]; atol = 1e-12)
            gmsh.model.mesh.generate(1)
            @test length(gmsh.model.mesh.getNodes(1, arc)[1]) == 3
        finally
            gmsh.finalize()
        end
    end
end

# ASCENT/test/test_gmsh_periodic_quotient.jl's paired tetrahedra: setPeriodic
# between discrete Surfaces pairs the nodes they hold (Gmsh's setMeshMaster);
# the pairs' order in Gmsh follows MVertex addresses, so they compare as sets.
@testset "ASCENT: setPeriodic on discrete Surfaces" begin
    gmsh = Tessella.gmsh
    mktempdir() do directory
        path = joinpath(directory, "paired.msh")
        gmsh.initialize(["-noenv"])
        try
            gmsh.model.add("paired_tetrahedra")
            gmsh.model.addDiscreteEntity(2, 1); gmsh.model.addDiscreteEntity(2, 2)
            gmsh.model.addDiscreteEntity(3, 1, [1]); gmsh.model.addDiscreteEntity(3, 2, [2])
            gmsh.model.mesh.addNodes(2, 1, [1, 2, 3], [0.0, 0, 0, 1, 0, 0, 0, 1, 0])
            gmsh.model.mesh.addNodes(3, 1, [4], [0.0, 0, 1])
            gmsh.model.mesh.addNodes(2, 2, [5, 6, 7], [2.0, 0, 0, 3, 0, 0, 2, 1, 0])
            gmsh.model.mesh.addNodes(3, 2, [8], [2.0, 0, 1])
            gmsh.model.mesh.addElementsByType(1, 2, [1], [1, 2, 3])
            gmsh.model.mesh.addElementsByType(2, 2, [2], [5, 6, 7])
            gmsh.model.mesh.addElementsByType(1, 4, [3], [1, 2, 3, 4])
            gmsh.model.mesh.addElementsByType(2, 4, [4], [5, 6, 7, 8])
            gmsh.model.addPhysicalGroup(3, [1, 2], 101)
            gmsh.model.addPhysicalGroup(2, [1], 201)
            gmsh.model.addPhysicalGroup(2, [2], 202)
            affine = [1.0, 0, 0, 2, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
            gmsh.model.mesh.setPeriodic(2, [2], [1], affine)
            master, slaves, masters, stored = gmsh.model.mesh.getPeriodicNodes(2, 2)
            @test master == 1 && stored == affine
            @test Set(zip(Int.(slaves), Int.(masters))) == Set([(5, 1), (6, 2), (7, 3)])
            gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
            gmsh.write(path)
        finally
            gmsh.finalize()
        end
        @test section(path, "Periodic") ==
              "\$Periodic\n1\n2 2 1\n16 1 0 0 2 0 1 0 0 0 0 1 0 0 0 0 1\n3\n5 1\n6 2\n7 3\n\$EndPeriodic\n"
    end
end

# ASCENT's CAD importer names one group per imported volume with
# `Physical Volume(Sprintf("volume_%g", k), k)` (src/antennas/cad_import.jl).
@testset "ASCENT: Physical names given by a StringExpr" begin
    mktempdir() do dir
        geo = joinpath(dir, "names.geo")
        write(geo, """
        Point(1) = {0, 0, 0, 1};
        Point(2) = {1, 0, 0, 1};
        For i In {1:2}
          Physical Point(Sprintf("p_%g", i), 10 + i) = {i};
        EndFor
        Physical Point(StrCat("q", "r")) = {1};
        """)
        API.initialize()
        try
            API.open(geo)
            # Gmsh 4.15.2: [(0, 11, 'p_1', [1]), (0, 12, 'p_2', [2]), (0, 13, 'qr', [1])]
            @test [(d, t, API.model.get_physical_name(d, t),
                    API.model.get_entities_for_physical_group(d, t))
                   for (d, t) in API.model.get_physical_groups()] ==
                  [(0, 11, "p_1", [1]), (0, 12, "p_2", [2]), (0, 13, "qr", [1])]
        finally
            API.finalize()
        end
    end
end

# ASCENT's STL importer: Merge, ClassifySurfaces{40°, 1, 1, Pi}, CreateGeometry,
# a volume from every surface. Gmsh 4.15.2 first cuts the closed shell into
# two charts. Two face diagonals survive the subsequent sharp-edge split.
@testset "ASCENT: STL ClassifySurfaces/CreateGeometry runs" begin
    mktempdir() do dir
        corners = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
        quads = ((1, 2, 4, 3), (5, 7, 8, 6), (1, 5, 6, 2), (3, 4, 8, 7), (1, 3, 7, 5), (2, 6, 8, 4))
        open(joinpath(dir, "cube.stl"), "w") do io
            println(io, "solid cube")
            for q in quads, tri in ((q[1], q[2], q[3]), (q[1], q[3], q[4]))
                println(io, " facet normal 0 0 0\n  outer loop")
                for i in tri
                    println(io, "   vertex ", join(corners[i], " "))
                end
                println(io, "  endloop\n endfacet")
            end
            println(io, "endsolid cube")
        end
        geo = joinpath(dir, "cube_stl.geo")
        write(geo, """
        Merge "cube.stl";
        ClassifySurfaces{40 * Pi / 180, 1, 1, Pi};
        CreateGeometry;
        _inner_surfaces() = Surface "*";
        _inner_loop = newsl;
        Surface Loop(_inner_loop) = {_inner_surfaces()};
        _scatterer = newv;
        Volume(_scatterer) = {_inner_loop};
        Physical Volume("volume_1", 1) = {_scatterer};
        """)
        API.initialize()
        try
            API.open(geo)
            entities = API.model.get_entities()
            @test [count(e -> e[1] == d, entities) for d in 0:3] == [8, 14, 8, 1]
            @test API.model.get_physical_groups() == [(3, 1)]
            @test API.model.get_entities_for_physical_group(3, 1) == [31]
            @test [only(API.mesh.get_elements(2, t)[2]) for t in 2:9] ==
                  [[1, 2], [3, 4], [5], [6], [7], [8], [9, 10], [11, 12]]
            @test [last.(API.model.get_boundary([(2, t)], false, true)) for t in 2:9] ==
                  [[16, 20, 22, -17], [26, 28, 29, -27], [18, 27, -19], [16, 21, -19],
                   [22, 25, -23], [24, 28, -25], [17, 24, -26, -18], [20, 23, 29, -21]]

            API.option("Mesh.MeshSizeMin", 0.6)
            API.option("Mesh.MeshSizeMax", 0.6)
            API.option("Mesh.Optimize", 0)
            API.mesh.generate(3)
            types, tags, _ = API.mesh.get_elements(3, 31)
            @test types == [4]
            volumes = API.mesh.get_element_qualities(only(tags), "volume")
            @test all(>(0), volumes)
            @test sum(volumes) ≈ 1 atol = 1e-12
            areas = API.mesh.get_element_qualities(vcat(API.mesh.get_elements(2)[2]...), "volume")
            @test sum(areas) ≈ 6 atol = 1e-12
        finally
            API.finalize()
        end
    end
end

end # module
