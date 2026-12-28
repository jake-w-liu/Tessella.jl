module ApiResultsOfGmshTest
# Small models whose result differed from Gmsh 4.15.2 at some time. The numbers
# are Gmsh's.
using Test, Tessella
const gmsh = Tessella.gmsh
const model = gmsh.model
const mesh = gmsh.model.mesh

function session(f; options...)
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        foreach(((name, value),) -> gmsh.option.setNumber("Mesh.$name", value), pairs(options))
        return mktempdir(f)
    finally
        gmsh.finalize()
    end
end
rectangle() = (tag = model.occ.addRectangle(0, 0, 0, 1, 1); model.occ.synchronize(); tag)
nodes(entity...) = Int.(mesh.getNodes(entity...)[1])
counts() = (e = mesh.getElements(); (length(nodes()), Dict(Int(t) => length(x) for (t, x) in zip(e[1], e[2]))))
function layer(curves; quads = 0, use = :setAsBoundaryLayer)
    field = mesh.field; f = field.add("BoundaryLayer")
    field.setNumbers(f, "CurvesList", curves)
    for (name, value) in ("Size" => .03, "Ratio" => 1.2, "Thickness" => .15, "Quads" => quads)
        field.setNumber(f, name, value)
    end
    getproperty(field, use)(f)
end

@testset "MSH 2.2 keeps every group of an element with preserved numbers" begin
    session(; MeshSizeMin = 2, MeshSizeMax = 2) do directory
        rectangle()
        foreach(((d, group),) -> model.addPhysicalGroup(d, [1], group), ((2, 5), (2, 7), (1, 3)))
        mesh.generate(2)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.PreserveNumberingMsh2", 1)
        file = joinpath(directory, "groups.msh"); gmsh.write(file)
        lines = readlines(file); first_line = findfirst(==("\$Elements"), lines)
        @test lines[first_line+1] == "9"
        @test [parse.(Int, split(line))[[1, 4]] for line in lines[first_line+2:first_line+10]] ==
            [[1, 3], [2, 5], [2, 7], [3, 5], [3, 7], [4, 5], [4, 7], [5, 5], [5, 7]]
        gmsh.clear(); gmsh.open(file)
        @test counts()[2] == Dict(1 => 1, 2 => 4)
        @test sort(Tuple{Int,Int}.(model.getPhysicalGroups())) == [(1, 3), (2, 5), (2, 7)]
    end
end

@testset "MSH 2.2 with node parameters opens again" begin
    function disk_cells()
        ids, xyz, _ = mesh.getNodes()
        points = Dict(id => Tuple(xyz[3i-2:3i]) for (i, id) in enumerate(ids))
        # File numbering can change. Compare oriented triangles by their
        # three coordinates, including their association with each node.
        _, conn = mesh.getElementsByType(2)
        sort!([Tuple(points[id] for id in tri) for tri in Iterators.partition(conn, 3)])
    end
    for binary in 0:1
        session(; MshFileVersion = 2.2, SaveParametric = 1, Binary = binary) do directory
            model.occ.addDisk(0, 0, 0, 1, 1); model.occ.synchronize(); mesh.generate(2)
            file = joinpath(directory, "disk.msh"); gmsh.write(file)
            before = counts(); points = mesh.getNodes()[2]; triangles = disk_cells()
            n, elements = before
            # The Apple silicon runner produced one more interior node.
            # Both disk triangulations have 23 rim edges.
            @test n == 71 || (Sys.isapple() && Sys.ARCH === :aarch64 && n == 72)
            @test elements == Dict(1 => 23, 2 => 2n - 2 - 23, 15 => 1)
            gmsh.clear(); gmsh.open(file)
            @test counts() == before
            @test disk_cells() == triangles
            @test sort(mesh.getNodes()[2]) == sort(points)
        end
    end
end

@testset "nodes of a group are those of its elements" begin
    session() do _
        rectangle()
        mesh.addNodes(2, 1, 1:4, [0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0.0])
        mesh.addElementsByType(1, 2, [1, 2], [1, 2, 3, 1, 3, 4])
        mesh.addNodes(1, 1, [9], [.5, 0, 0])
        model.addPhysicalGroup(2, [1], 5); model.addPhysicalGroup(1, [1], 6)
        @test sort(Int.(mesh.getNodesForPhysicalGroup(2, 5)[1])) == 1:4
        @test isempty(mesh.getNodesForPhysicalGroup(1, 6)[1])
    end
end

# Gmsh 4.15.2 with General.AbortOnError = 0. The same quadratic map
# interpolates differently on the incomplete cubic prism.
@testset "quality of a curved prism $kind" for (kind, volume, sj, det) in (
        (13, .936858666666669, .80592, .80592),
        (90, .9368586666666702, .80592, .80592),
        (111, .9369920000000025, .7961557142853117, .7973685714286296))
    session() do _
        _, _, _, count, local_nodes, _ = mesh.getElementProperties(kind)
        points = Float64[]
        for (u, v, w) in Iterators.partition(local_nodes, 3)
            append!(points, (u + .1u*w, v - .08u*v, w + .12u*u - .1v*w))
        end
        model.addDiscreteEntity(3, 1); mesh.addNodes(3, 1, 1:count, points)
        mesh.addElementsByType(1, kind, [1], 1:count)
        for (name, value) in ("minIsotropy" => .7197509426833661, "minSICN" => .71428338253747,
                              "minSIGE" => .8703532154339867, "minSJ" => sj, "volume" => volume,
                              "minDetJac" => det, "maxDetJac" => 1.1)
            @test only(mesh.getElementQualities([1], name)) ≈ value rtol = (kind == 13 ? 1e-12 : 1e-9)
        end
    end
end

@testset "boundary layers" begin
    # Parameters are those of the OpenCASCADE plane.
    session(; MeshSizeMax = .3) do _
        surface = rectangle()
        model.occ.rotate([(2, surface)], 0, 0, 0, 1, 1, 0, .5); model.occ.synchronize()
        layer([1]; quads = 1); mesh.generate(2)
        _, points, parameters = mesh.getNodes(2, surface, false, true)
        @test !isempty(points)
        @test model.getValue(2, surface, parameters) ≈ points atol = 1e-12
    end
    for method in ("Laplace2D", "Relocate2D")
        # Smoothing leaves the nodes of the layer where they are.
        session(; MeshSizeMax = .3) do _
            surface = rectangle(); layer([1]; quads = Int(method == "Relocate2D")); mesh.generate(2)
            place() = reshape(mesh.getNodes(2, surface)[2], 3, :)
            before = copy(place()); mesh.optimize(method); after = place()
            low = before[2, :] .< .15
            @test any(low) && before[:, low] == after[:, low]
            @test before[:, .!low] != after[:, .!low]
        end
    end
    # The field gives a mesh size when it is the background field.
    session() do _
        rectangle(); layer([1]; use = :setAsBackgroundMesh); mesh.generate(2)
        @test counts()[1] > 4
    end
end

@testset "a mesh of Points is not partitioned" begin
    session() do _
        foreach(x -> model.geo.addPoint(x, 0, 0), 0:1); model.geo.synchronize(); mesh.generate(0)
        for parts in 1:2
            Tessella.gmsh.logger.start(); mesh.partition(parts)
            @test any(contains("no Curves, Surfaces or Volumes"), Tessella.gmsh.logger.get())
            Tessella.gmsh.logger.stop()
            @test model.getNumberOfPartitions() == 0
            @test Tuple{Int,Int}.(model.getEntities()) == [(0, 1), (0, 2)]
        end
    end
end

@testset "a script removes entities after `Mesh`" begin
    square = "Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={1,1,0,1};Point(4)={0,1,0,1};\n" *
             "Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};\n"
    pairs = "Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={0,0,0,1};Point(4)={1,0,0,1};\nLine(1)={1,2};Line(2)={3,4};\n"
    faces = "SetFactory(\"OpenCASCADE\");Rectangle(1)={0,0,0,1,1};Rectangle(2)={2,0,0,1,1};MeshSize{:}=2;\n"
    face = (5, Dict(1 => 4, 2 => 4, 15 => 4))
    # Counts after the script, and the numbers of the nodes that stay.
    for (text, expected, tags) in (
            (square * "Mesh 1;Delete{Curve{3};}", (4, Dict(1 => 3, 15 => 4)), 1:4),
            (square * "Mesh 1;Delete{Curve{3};}Mesh 1;", (4, Dict(1 => 3, 15 => 4)), 1:4),
            (pairs * "Mesh 1;Coherence;", (2, Dict(1 => 1, 15 => 2)), 1:2),
            (square * "Curve Loop(1)={1:4};Plane Surface(1)={1};Mesh 2;Recursive Delete{Surface{1};}", (0, Dict()), 1:0),
            (faces * "Mesh 2;Recursive Delete{Surface{2};}", face, [1:4; 9]),
            (faces * "Mesh 2;Recursive Delete{Surface{1};}", face, [5:8; 10]),
            (faces * "Mesh 2;Recursive Delete{Surface{2};}Mesh 2;", face, 1:5))
        session() do directory
            script = joinpath(directory, "removed.geo"); write(script, text * "\n")
            gmsh.open(script)
            @test counts() == expected
            @test sort(Int.(mesh.getNodes()[1])) == tags
        end
    end
end

@testset "scripts and the command line" begin
    session() do directory
        script = joinpath(directory, "coherence.geo")
        write(script, """
        SetFactory("OpenCASCADE");
        Rectangle(1)={0,0,0,1,1}; Rectangle(2)={1,0,0,1,1};
        MeshSize{:}=2; Mesh 2; Coherence Mesh;
        """)
        gmsh.open(script)
        @test counts() == (8, Dict(1 => 8, 2 => 8, 15 => 8))
    end
    mktempdir() do directory
        script = joinpath(directory, "views.geo"); view = "View \"one\" { SP(0,0,0){1}; };\n"
        converted(text) = (write(script, text); Tessella.CLI.main(["-convert", script]); read(script * "_new", String))
        one = converted(view); two = converted(view * "Alias View[0];\n")
        @test count("\$View", one) == 1 && count("\$View", two) == 2
        square = joinpath(directory, "square.geo"); output = joinpath(directory, "square.msh")
        write(square, "SetFactory(\"OpenCASCADE\"); Rectangle(1)={0,0,0,1,1};")
        Tessella.CLI.main([square, "-2", "-part", "1", "-o", output])
        @test !occursin("PartitionedEntities", read(output, String))
    end
end
end
