module GeoVolumeOptimizeTest
using Test, Tessella
using Tessella.MeshTypes: nnodes, ntets
const A = Tessella.API
const BOX = raw"""
    SetFactory("OpenCASCADE");
    Box(1) = {0,0,0,1,1,1};
    Mesh.MeshSizeMin = 0.45;
    Mesh.MeshSizeMax = 0.45;
    Mesh 3;
    """

@testset ".geo volume optimization publishes actual and geometry products" begin
    session = A.CURRENT[]
    cache = A.LAST_MESH[]
    mktempdir() do dir
        path = joinpath(dir, "box.geo")
        write(path, BOX * raw"""
            OptimizeMesh "Netgen";
            Save "optimized.msh";
            """)
        execution = execute_geo(path)
        @test isempty(execution.errors)
        mesh = execution.mesh
        @test mesh isa Mesh
        @test validate(Mesh(mesh.coords; tets=mesh.tets)).ok
        if Sys.ARCH === :x86_64
            @test (nnodes(mesh), ntets(mesh)) == (99, 294)
        else
            @test abs(nnodes(mesh)-99) <= 4 && abs(ntets(mesh)-294) <= 12
        end
        authority = execution.model.meshing.mesh_authority
        @test authority.carrier === mesh
        @test authority.mesh.coords[:,authority.carrier_rows] == mesh.coords
        @test length(authority.carrier_cells[3]) == ntets(mesh)
        volume = geo_entity_mesh(execution, 3, 1)
        @test sum(size(b.nodes,2) for b in volume.blocks if b.msh == 4) == ntets(mesh)
        @test ntets(geo_entity_mesh(execution, 3, 1; geometry=true)) == ntets(mesh)
        saved = Tessella.IO.read_msh(joinpath(dir, "optimized.msh")).mesh
        @test (nnodes(saved), ntets(saved)) == (nnodes(mesh), ntets(mesh))

        # Reuse the optimized product with renumbering disabled. The next
        # command must see the new vertex labels, including their owners.
        write(path, BOX * raw"""
            Mesh.Renumber = 0;
            OptimizeMesh "Netgen";
            Mesh.OptimizeThreshold = 0;
            OptimizeMesh "Gmsh";
            OptimizeMesh "Relocate3D";
            """)
        continued = execute_geo(path)
        @test isempty(continued.errors)
        @test ntets(continued.mesh) == ntets(mesh)
        @test nnodes(continued.mesh) == nnodes(mesh)
        @test validate(Mesh(continued.mesh.coords; tets=continued.mesh.tets)).ok
        authority = continued.model.meshing.mesh_authority
        @test authority.carrier === continued.mesh
        @test authority.mesh.coords[:,authority.carrier_rows] == continued.mesh.coords
        @test maximum(authority.mesh.entity_data.external_node_tags) > nnodes(mesh)
        @test all(>(0), authority.carrier_cells[3])
    end
    @test A.CURRENT[] === session && A.LAST_MESH[] === cache
end

# Two unit squares that share Curve 2 (x = 1), with unequal sizes around it.
const SHARED_SQUARES = raw"""
    Point(1) = {0,0,0,0.05}; Point(2) = {1,0,0,0.3}; Point(3) = {1,1,0,0.05};
    Point(4) = {0,1,0,0.3}; Point(5) = {2,0,0,0.3}; Point(6) = {2,1,0,0.3};
    Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
    Line(5) = {2,5}; Line(6) = {5,6}; Line(7) = {6,3};
    Curve Loop(1) = {1,2,3,4}; Plane Surface(1) = {1};
    Curve Loop(2) = {5,6,7,-2}; Plane Surface(2) = {2};
    Mesh 2;
    """

actual(execution) = execution.model.meshing.mesh_authority.mesh
positions(mesh) = Dict(tag => Tuple(mesh.coords[:, row])
    for (row, tag) in enumerate(mesh.entity_data.external_node_tags))
owners(mesh) = Dict(zip(mesh.entity_data.external_node_tags, mesh.entity_data.node_entities))
triangle_quality(a, b, c) = begin
    side(p, q) = sqrt(sum(abs2, p .- q))
    x, y, z = side(b, c), side(a, c), side(a, b)
    s = (x + y + z) / 2; area = sqrt(max(s * (s - x) * (s - y) * (s - z), 0.0))
    area == 0 ? 0.0 : 8area^2 / (s * x * y * z)
end
minimum_quality(mesh) = minimum(triangle_quality((mesh.coords[:, n] for n in cell)...)
    for block in mesh.blocks if block.msh == 2 for cell in eachcol(block.nodes))

@testset ".geo $method smooths in the parameter space of each surface" for method in
        ("Laplace2D", "Relocate2D")
    # The smoother moved nodes of Curve 2 off x = 1 and nodes of a sphere off
    # the sphere, and only `Save` saw the result.
    mktempdir() do dir
        path = joinpath(dir, "smooth.geo")
        write(path, SHARED_SQUARES)
        before = actual(execute_geo(path))
        write(path, SHARED_SQUARES * """
            OptimizeMesh "$method"; Save "smooth.msh";
            """)
        run = execute_geo(path)
        @test isempty(run.errors)
        mesh = actual(run); old = positions(before); new = positions(mesh); owner = owners(mesh)
        moved = [tag for (tag, point) in new if point != old[tag]]
        # Gmsh 4.15.2 moves 41 and 94 of the 141 nodes.
        @test length(moved) == (method == "Laplace2D" ? 41 : 94)
        @test all(tag -> owner[tag][1] == 2, moved)
        @test all(tag -> new[tag][1] == 1.0, [tag for (tag, o) in owner if o == (1, 2)])
        @test minimum_quality(mesh) >= minimum_quality(before)
        # Every holder of the mesh has the same coordinates.
        authority = run.model.meshing.mesh_authority
        @test run.mesh.coords == mesh.coords[:, authority.carrier_rows]
        saved = Tessella.Elements.read_mixed_msh(joinpath(dir, "smooth.msh"))
        @test positions(saved) == new
        A.initialize()
        try
            A.option("General.Terminal", 0)
            A.open(path)
            tags, coordinates, _ = A.mesh.get_nodes()
            @test Dict(tag => Tuple(coordinates[3i-2:3i]) for (i, tag) in enumerate(tags)) == new
        finally
            A.finalize()
        end
        # A later statement starts from the smoothed mesh: the stored
        # parameters give the smoothed points back, and refinement keeps them.
        write(path, SHARED_SQUARES * """
            OptimizeMesh "$method"; RelocateMesh Surface "*"; Save "again.msh"; RefineMesh;
            """)
        refined = actual(execute_geo(path))
        again = positions(Tessella.Elements.read_mixed_msh(joinpath(dir, "again.msh")))
        @test all(tag -> all(isapprox.(again[tag], new[tag]; atol=1e-14)), keys(new))
        points = Set(Tuple(round.(p; digits=12)) for p in values(positions(refined)))
        @test all(p -> Tuple(round.(p; digits=12)) in points, values(again))

        # A sphere and a cylinder: periodic surfaces with a seam and poles.
        source = """
            SetFactory("OpenCASCADE");
            Sphere(1) = {0,0,0,1}; Cylinder(2) = {3,0,0, 0,0,2, 0.5};
            Mesh.MeshSizeMax = 0.3; Mesh 2;
            """
        write(path, source)
        before = actual(execute_geo(path))
        write(path, source * "OptimizeMesh \"$method\"; Mesh 3;\n")
        volume = execute_geo(path)
        @test isempty(volume.errors)
        write(path, source * "OptimizeMesh \"$method\";\n")
        mesh = actual(execute_geo(path)); owner = owners(mesh)
        old = positions(before); new = positions(mesh)
        @test count(tag -> new[tag] != old[tag], keys(new)) > 100
        @test all(tag -> new[tag] == old[tag], [tag for (tag, o) in owner if o[1] < 2])
        @test maximum(abs(sqrt(sum(abs2, new[tag])) - 1) for (tag, o) in owner if o == (2, 1)) < 1e-12
        @test maximum(abs(hypot(new[tag][1] - 3, new[tag][2]) - 0.5)
            for (tag, o) in owner if o == (2, 2)) < 1e-12
        # A vertex next to a seam must not average both sides of the cut.
        @test minimum_quality(mesh) >= minimum_quality(before)
        volume_nodes = positions(actual(volume))
        @test all(tag -> all(isapprox.(volume_nodes[tag], new[tag]; atol=1e-12)), keys(new))
    end
end

@testset "API.mesh.optimize(\"$method\") moves the nodes GEO OptimizeMesh moves" for method in
        ("Laplace2D", "Relocate2D")
    # Periodic surfaces: Relocate2D averaged both sides of the seam and took
    # the sphere's minimum gamma from 0.426 to 0.066 (Gmsh 4.15.2: 0.498).
    mktempdir() do dir
        path = joinpath(dir, "periodic.geo")
        source = """
            SetFactory("OpenCASCADE");
            Sphere(1) = {0,0,0,1}; Cylinder(2) = {3,0,0, 0,0,2, 0.5};
            Mesh.MeshSizeMax = 0.3; Mesh 2;
            """
        write(path, source)
        before = minimum_quality(actual(execute_geo(path)))
        write(path, source * "OptimizeMesh \"$method\";\n")
        expected = positions(actual(execute_geo(path)))
        write(path, source)
        A.initialize()
        try
            A.option("General.Terminal", 0)
            A.open(path)
            A.mesh.optimize(method)
            tags, coordinates, _ = A.mesh.get_nodes()
            @test Dict(tag => Tuple(coordinates[3i-2:3i]) for (i, tag) in enumerate(tags)) == expected
            points = Dict(tag => coordinates[3i-2:3i] for (i, tag) in enumerate(tags))
            _, _, nodes = A.mesh.get_elements(2)
            quality = minimum(triangle_quality((points[n] for n in cell)...)
                for cell in Iterators.partition(nodes[1], 3))
            @test quality >= before && quality > 0.49
        finally
            A.finalize()
        end
    end
end

@testset ".geo 2-D smoothing of a high-order mesh is refused" begin
    mktempdir() do dir
        path = joinpath(dir, "order.geo")
        write(path, SHARED_SQUARES * """
            SetOrder 2; OptimizeMesh "Laplace2D"; after = 1;
            """)
        run = execute_geo(path)
        @test only(run.errors) == "ArgumentError: Surface mesh smoothing only valid for first " *
            "order mesh (use the high-order optimization tools for high-order meshes)"
        @test run.values["after"] == 1
    end
end

@testset ".geo RefineMesh and Mesh honour Mesh.SubdivisionAlgorithm" begin
    square = raw"""
        Point(1) = {0,0,0,0.25}; Point(2) = {1,0,0,0.25}; Point(3) = {1,1,0,0.25};
        Point(4) = {0,1,0,0.25};
        Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
        Curve Loop(1) = {1,2,3,4}; Plane Surface(1) = {1}; Physical Surface(7) = {1};
        """
    box = raw"""
        SetFactory("OpenCASCADE"); Box(1) = {0,0,0,1,1,1};
        Mesh.MeshSizeMin = 0.5; Mesh.MeshSizeMax = 0.5;
        """
    cells(mesh) = Dict(block.msh => size(block.nodes, 2) for block in mesh.blocks if block.msh != 15)
    counts(source) = mktempdir() do dir
        path = joinpath(dir, "subdivide.geo"); write(path, source)
        run = execute_geo(path)
        @test isempty(run.errors)
        mesh = actual(run)
        @test validate(mesh; reject_duplicate_point_cells=false).ok
        (nnodes(mesh), cells(mesh))
    end
    # Node and element counts are Gmsh 4.15.2's for the same scripts. The
    # option was ignored: every pass was the plain fourfold triangle split.
    refine(algorithm) = "Mesh.SubdivisionAlgorithm = $algorithm; RefineMesh;\n"
    generate(algorithm) = "Mesh.SubdivisionAlgorithm = $algorithm;\n"
    plain = (101, Dict(1 => 32, 2 => 168))
    quads = (143, Dict(1 => 32, 3 => 126))
    centers = (72, Dict(1 => 16, 2 => 126))
    @test counts(square * "Mesh 2;\n" * refine(0)) == plain
    @test counts(square * "Mesh 2;\n" * refine(1)) == quads
    @test counts(square * "Mesh 2;\n" * refine(2)) == quads
    @test counts(square * "Mesh 2;\n" * refine(3)) == centers
    @test counts(generate(1) * square * "Mesh 2;\n") == quads
    @test counts(generate(3) * square * "Mesh 2;\n") == centers
    # Hexahedra need a volume mesh; order 2 is raised after the subdivision.
    @test counts(generate(2) * square * "Mesh 2;\n") == (30, Dict(1 => 16, 2 => 42))
    @test counts(generate(1) * "Mesh.ElementOrder = 2;\n" * square * "Mesh 2;\n") ==
        (537, Dict(8 => 32, 10 => 126))
    @test counts(generate(3) * "Mesh.ElementOrder = 2;\n" * square * "Mesh 2;\n") ==
        (269, Dict(8 => 16, 9 => 126))
    @test counts(generate(2) * box * "Mesh 3;\n") == (573, Dict(1 => 48, 3 => 252, 5 => 400))
    @test counts(box * "Mesh 3;\n" * refine(3)) == (145, Dict(1 => 24, 2 => 84, 4 => 400))
    # `mesh_dim` (the command line's -2) generates through the same route.
    mktempdir() do dir
        path = joinpath(dir, "cli.geo"); write(path, generate(1) * square)
        run = execute_geo(path; mesh_dim=2)
        @test (nnodes(actual(run)), cells(actual(run))) == quads
        out = joinpath(dir, "cli.msh")
        Tessella.CLI.main([path, "-2", "-o", out])
        @test cells(Tessella.Elements.read_mixed_msh(out)) == Dict(3 => 126)
    end
end
end
