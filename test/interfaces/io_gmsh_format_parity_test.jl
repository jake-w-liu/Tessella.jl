module IoGmshFormatParityTest

using Test, Tessella

# Each expectation below was checked against Gmsh 4.15.2 reading or writing the
# same bytes (see the commit message for the corpus).
const IO = Tessella.IO

function blocks_of(f)
    return [(b.msh, vec(b.nodes)) for b in f.mesh.blocks]
end

@testset "Gmsh-compatible foreign formats" begin
    mktempdir() do dir
        @testset "BDF: CQUAD9 and CPYRAM cards" begin
            grids = join(["GRID    $(i)       0       $(i % 3).0     $(i % 5).0     $(i % 7).0\n"
                          for i in 1:14])
            path = joinpath(dir, "g.bdf")
            # CQUAD9: six grids on the first line, three on the continuation.
            write(path, grids *
                "CQUAD9  1       4       1       2       3       4       5       6       +\n" *
                "+       7       8       9\n" *
                "CPYRAM  2       4       1       2       3       4       5\n" *
                "ENDDATA\n")
            f = IO.read_bdf(path)
            @test blocks_of(f) == [(10, Int32[1:9;]), (7, Int32[1:5;])]
            # The 14-node second-order pyramid Gmsh writes under CPYRAM.
            write(path, grids *
                "CPYRAM  2       4       1       2       3       4       5       6       +\n" *
                "+       7       8       9       10      11      12      13      14\n" *
                "ENDDATA\n")
            @test blocks_of(IO.read_bdf(path)) == [(14, Int32[1:14;])]
        end

        @testset "BDF: Gmsh's cubic tetrahedron, 18-node prism and 27-node hexahedron" begin
            # Gmsh writes these under CTETRA/CPENTA/CHEXA with every node in
            # Gmsh order and +E1/+F1/+G1 continuations. Read as a tet10,
            # prism15 or hex20 they took the wrong midside nodes.
            grids = join(["GRID    $(rpad(i, 8))0       $(i % 3).0     $(i % 5).0     $(i % 7).0\n"
                          for i in 1:28])
            function card(name, nodes)
                field(x) = rpad(string(x), 8)
                lines = String[]; line = field(name) * field(1) * field(1); free = 6
                for (k, node) in enumerate(nodes)
                    line *= field(node); free -= 1
                    if free == 0 && k < length(nodes)
                        mark = "+" * "EFGH"[length(lines) + 1] * "1"
                        push!(lines, line * field(mark)); line = field(mark); free = 8
                    end
                end
                return join(push!(lines, line), "\n") * "\n"
            end
            path = joinpath(dir, "high.bdf")
            for (name, msh, n) in (("CTETRA", 29, 20), ("CPENTA", 13, 18), ("CHEXA", 12, 27))
                write(path, grids * card(name, 1:n) * "ENDDATA\n")
                @test blocks_of(IO.read_bdf(path)) == [(msh, Int32[1:n;])]
            end
            # Node fields beyond the largest layout are not dropped silently.
            for (name, n) in (("CTETRA", 12), ("CHEXA", 28))
                write(path, grids * card(name, 1:n) * "ENDDATA\n")
                @test_throws ArgumentError IO.read_bdf(path)
            end
        end

        @testset "BDF writer layouts Gmsh can read" begin
            coords = [Float64(i % 3) + 0.1 * i for _ in 1:3, i in 1:6]
            mesh = Tessella.MixedMesh(coords,
                [Tessella.ElementBlock(9, reshape(Int32[1:6;], 6, 1), Int32[0])])
            path = joinpath(dir, "w.bdf")
            IO.write_bdf(path, mesh)
            line = only(filter(l -> startswith(l, "CTRIA6"), readlines(path)))
            # All six grids on the first line and an explicit property id: Gmsh
            # skips empty fields, so a blank PID or the MSC THETA/ZOFFS blanks
            # would shift the node list.
            fields = [strip(line[8k+1:min(end, 8k+8)]) for k in 1:8]
            @test fields == ["1", "0", "1", "2", "3", "4", "5", "6"]
            @test blocks_of(IO.read_bdf(path)) == [(9, Int32[1:6;])]
        end

        @testset "STL soup with a non-manifold edge" begin
            path = joinpath(dir, "fan.stl")
            facet(a, b, c) = "facet normal 0 0 1\nouter loop\n" *
                join(["vertex $(join(v, ' '))\n" for v in (a, b, c)]) * "endloop\nendfacet\n"
            write(path, "solid s\n" *
                facet((0, 0, 0), (1, 0, 0), (0, 1, 0)) *
                facet((0, 0, 0), (1, 0, 0), (0, -1, 0)) *
                facet((0, 0, 0), (1, 0, 0), (0, 0, 1)) * "endsolid s\n")
            mesh = IO.read_stl(path)
            @test size(mesh.coords, 2) == 5 && size(mesh.tris, 2) == 3
        end

        @testset "STL: unused normals and welded-degenerate facets" begin
            # Gmsh 4.15.2 never reads facet normals and skips a facet whose
            # corners weld together, deleting the vertices only it used;
            # nodes keep the number of their first corner in the file.
            path = joinpath(dir, "degenerate.stl")
            facet(n, a, b, c) = "facet normal $n\nouter loop\n" *
                join(["vertex $(join(v, ' '))\n" for v in (a, b, c)]) * "endloop\nendfacet\n"
            write(path, "solid d\n" *
                facet("0 0 0", (5, 5, 0), (0, 0, 0), (0, 0, 0)) *
                facet("0 0 1", (0, 0, 0), (1, 0, 0), (0, 1, 0)) *
                facet("nan nan nan", (1, 0, 0), (1, 1, 0), (0, 1, 0)) * "endsolid d\n")
            mesh = @test_logs (:warn, r"skipped 1 degenerate facet") IO.read_stl(path)
            @test mesh.coords == [0.0 1.0 0.0 1.0; 0.0 0.0 1.0 1.0; 0.0 0.0 0.0 0.0]
            @test mesh.tris == Int32[1 2; 2 4; 3 3]
            gmsh = Tessella.gmsh
            gmsh.initialize()
            try
                gmsh.logger.start(); gmsh.open(path)
                @test any(contains("skipped 1 degenerate facet"), gmsh.logger.get())
                gmsh.logger.stop()
                tags, _, _ = gmsh.model.mesh.getNodes()
                @test Int.(tags) == [2, 5, 6, 8]
                _, _, nodes = gmsh.model.mesh.getElements(2)
                @test Int.(only(nodes)) == [2, 5, 6, 5, 8, 6]
            finally
                gmsh.finalize()
            end
            # Binary facets with NaN and Inf normals.
            binary = joinpath(dir, "normals.stl")
            open(binary, "w") do io
                write(io, rpad("binary", 80), UInt32(2))
                for (n, a, b, c) in (((NaN, NaN, NaN), (0, 0, 0), (1, 0, 0), (0, 1, 0)),
                                     ((Inf, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)))
                    write(io, Float32.([n..., a..., b..., c...]), UInt16(0))
                end
            end
            @test IO.read_stl(binary).tris == Int32[1 2; 2 4; 3 3]
        end

        @testset "STL: welding follows Geometry.Tolerance" begin
            # Gmsh's OpenFile passes Geometry.Tolerance (default 1e-8) to
            # readSTL: the second copy of (1,0,0) is 5e-9 or 5e-7 away
            # (diagonal ~1.414), merging at the default and at 1e-6.
            gmsh = Tessella.gmsh
            for (offset, tolerance, nodes) in ((5e-9, nothing, 4), (5e-7, nothing, 5),
                                               (5e-7, 1e-6, 4))
                path = joinpath(dir, "weld.stl")
                write(path, "solid t\nfacet normal 0 0 1\nouter loop\n" *
                    "vertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\n" *
                    "facet normal 0 0 1\nouter loop\nvertex $(1 + offset) 0 0\n" *
                    "vertex 1 1 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid t\n")
                gmsh.initialize()
                try
                    tolerance === nothing || gmsh.option.setNumber("Geometry.Tolerance", tolerance)
                    gmsh.open(path)
                    @test length(gmsh.model.mesh.getNodes()[1]) == nodes
                finally
                    gmsh.finalize()
                end
                args = tolerance === nothing ? ["-convert", path] :
                       ["-tol", string(tolerance), "-convert", path]
                Tessella.CLI.main(args)
                @test size(Tessella.read_mixed_msh(path * "_new").coords, 2) == nodes
            end
        end

        @testset "Medit: .meshb opens like .mesh" begin
            # Gmsh's readMESH makes a ref an elementary tag only (a ref-0
            # triangle lands on entity 0); the binary encoding of the same
            # records must not add physical groups, which would also drop
            # the ref-0 cells from a later default MSH save.
            coords = [0.0 1.0 0.0 1.0; 0.0 0.0 1.0 1.0; 0.0 0.0 0.0 0.0]
            mesh = Tessella.MixedMesh(coords,
                Any[Tessella.ElementBlock(2, Int32[1 2; 2 4; 3 3], Int32[0, 5])];
                elementary_entities=[Int32[0, 5]])
            gmsh = Tessella.gmsh
            opened = map((".mesh", ".meshb")) do extension
                path = joinpath(dir, "medit" * extension)
                extension == ".mesh" ? IO.write_mesh(path, mesh) : IO.write_meshb(path, mesh)
                gmsh.initialize()
                try
                    gmsh.open(path)
                    (gmsh.model.getEntities(), gmsh.model.getPhysicalGroups(),
                     gmsh.model.mesh.getElements(2)[3])
                finally
                    gmsh.finalize()
                end
            end
            @test opened[1][1] == [(2, 0), (2, 5)] && isempty(opened[1][2])
            @test opened[2] == opened[1]
        end

        @testset "MSH 4.1: partitioned file read by the simplex reader" begin
            # Gmsh 4.15.2: unit square, Physical Curve 3 on its bottom line and
            # Physical Surface 5, MeshSizeMax 2, mesh.partition(2). The blocks
            # live on $PartitionedEntities entities, which carry the groups.
            path = joinpath(dir, "part.msh")
            write(path, """
                \$MeshFormat
                4.1 0 8
                \$EndMeshFormat
                \$PhysicalNames
                2
                1 3 "bottom"
                2 5 "plate"
                \$EndPhysicalNames
                \$Entities
                4 4 1 0
                1 0 0 0 0
                2 1 0 0 0
                3 1 1 0 0
                4 0 1 0 0
                1 0 0 0 1 0 0 1 3 2 1 -2
                2 1 0 0 1 1 0 0 2 2 -3
                3 0 1 0 1 1 0 0 2 3 -4
                4 0 0 0 0 1 0 0 2 4 -1
                1 0 0 0 1 1 0 1 5 4 1 2 3 4
                \$EndEntities
                \$PartitionedEntities
                2
                0
                6 5 2 0
                5 0 1 1 2 0 0 0 0
                6 0 2 1 2 1 0 0 0
                7 0 3 1 2 1 1 0 0
                8 0 4 1 1 0 1 0 0
                9 1 3 2 1 2 0 0 0 0
                10 1 4 2 1 2 0 0 0 0
                5 1 1 1 2 0 0 0 1 0 0 1 3 2 10 -6
                6 1 2 1 2 1 0 0 1 1 0 0 2 6 -9
                7 1 3 1 1 0 1 0 1 1 0 0 2 9 -8
                8 1 4 1 1 0 0 0 0 1 0 0 2 8 -10
                9 2 1 2 1 2 0 0 0 1 1 0 0 2 10 -9
                2 2 1 1 2 0 0 0 1 1 0 1 5 3 5 6 -9
                3 2 1 1 1 0 0 0 1 1 0 1 5 3 7 8 9
                \$EndPartitionedEntities
                \$Nodes
                13 5 1 5
                0 5 0 1
                1
                0 0 0
                0 6 0 1
                2
                1 0 0
                0 7 0 1
                3
                1 1 0
                0 8 0 1
                4
                0 1 0
                0 9 0 0
                0 10 0 0
                1 5 0 0
                1 6 0 0
                1 7 0 0
                1 8 0 0
                1 9 0 1
                5
                0.5 0.5 0
                2 2 0 0
                2 3 0 0
                \$EndNodes
                \$Elements
                3 5 1 5
                1 5 1 1
                1 1 2
                2 2 2 2
                2 1 2 5
                4 2 3 5
                2 3 2 2
                3 4 1 5
                5 3 4 5
                \$EndElements
                """)
            f = IO.read_msh(path)
            @test f.mesh.seg_tag == Int32[3]
            @test f.mesh.tri_tag == fill(Int32(5), 4)
            @test f.physical_names == Dict((1, 3) => "bottom", (2, 5) => "plate")
            # Node owners name partitioned entities, which are declared too.
            @test all(e -> haskey(f.entities, (e[1], Int(e[2]))), f.node_entities)
            @test f.entities[(2, 3)] == (Int32[7, 8, 9], Int32[5])
            # The section is v4.1-only and follows the model entities.
            text = read(path, String)
            write(path, replace(text, r"\$Entities.*\$EndEntities\n"s => ""))
            @test_throws ArgumentError IO.read_msh(path)
            write(path, replace(text, "9 2 1 2 1 2 0 0" => "9 2 1 2 1 3 0 0"))
            @test_throws ArgumentError IO.read_msh(path)
        end

        @testset "VTK: Gmsh's 14-node pyramid" begin
            path = joinpath(dir, "p.vtk")
            points = join(["$(i % 3) $(i % 5) $(i % 7)\n" for i in 1:14])
            write(path, "# vtk DataFile Version 2.0\nt\nASCII\nDATASET UNSTRUCTURED_GRID\n" *
                "POINTS 14 double\n" * points *
                "CELLS 1 15\n14 $(join(0:13, ' '))\nCELL_TYPES 1\n14\n")
            f = IO.read_vtk(path)
            @test blocks_of(f) == [(14, Int32[1:14;])]
            # ...and its 13-node pyramid under the same code (MPyramidN keeps
            # VTK type 14 for both), also in Gmsh order.
            write(path, "# vtk DataFile Version 2.0\nt\nASCII\nDATASET UNSTRUCTURED_GRID\n" *
                "POINTS 13 double\n" * join(["$(i % 3) $(i % 5) $(i % 7)\n" for i in 1:13]) *
                "CELLS 1 14\n13 $(join(0:12, ' '))\nCELL_TYPES 1\n14\n")
            @test blocks_of(IO.read_vtk(path)) == [(19, Int32[1:13;])]
        end
    end
end

# Two unit squares of two triangles each, with groups on the left one only.
const SAVE_SQUARES = """
    Point(1) = {0,0,0}; Point(2) = {1,0,0}; Point(3) = {1,1,0}; Point(4) = {0,1,0};
    Point(5) = {2,0,0}; Point(6) = {2,1,0};
    Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
    Line(5) = {2,5}; Line(6) = {5,6}; Line(7) = {6,3};
    Curve Loop(1) = {1,2,3,4}; Plane Surface(1) = {1};
    Curve Loop(2) = {5,6,7,-2}; Plane Surface(2) = {2};
    Transfinite Curve "*" = 2; Transfinite Surface "*";
    Physical Surface("left", 7) = {1};
    Physical Curve(3) = {1,2};
    Physical Point(9) = {1};
    """

@testset "GEO Save writes the files Gmsh writes" begin
    # The texts are the files of `gmsh save.geo -parse_and_exit` (4.15.2).
    mktempdir() do dir
        geo = joinpath(dir, "save.geo")
        write(geo, SAVE_SQUARES * """
            Mesh 2;
            Save "r.pos";
            Print.PostElementary = 0; Print.PostElement = 1; Print.PostSICN = 1;
            Print.PostSIGE = 1; Print.PostGamma = 1; Print.PostDisto = 1;
            Mesh.ScalingFactor = 2; Save "q.pos"; Mesh.ScalingFactor = 1;
            Print.PostElement = 0; Print.PostSICN = 0; Print.PostSIGE = 0;
            Print.PostGamma = 0; Print.PostDisto = 0; Save "none.pos";
            Save "r.stl"; Save "r.msh"; Save "r.msh2"; Save "after.msh";
            version = Mesh.MshFileVersion;
            Mesh.MshFileVersion = 4.1; Mesh.Binary = 1; Save "b.msh"; Save "b.stl";
            Mesh.Binary = 0; Mesh.SaveAll = 1; Save "all.stl"; Save "all.msh2";
            Mesh.SaveAll = 0; Mesh.Format = 27; Save "format.txt"; Mesh.Format = 10;
            Save "r.geo_unrolled"; Save "r.opt";
            Save "r.iges"; Save "r.bogus";
            """)
        run = Tessella.execute_geo(geo)
        text(name) = read(joinpath(dir, name), String)
        # The statistics view holds one record per saved element.
        @test text("r.pos") == """
            View "Statistics" {
            T2(1.e5,30,66560){"Elementary Entity"};
            SP(0,0,0){1};
            SL(0,0,0,1,0,0){1,1};
            SL(1,0,0,1,1,0){2,2};
            ST(0,0,0,1,0,0,0,1,0){1,1,1};
            ST(0,1,0,1,0,0,1,1,0){1,1,1};
            };
            """
        # Gmsh prints uninitialized memory for the distortion of a point.
        @test text("q.pos") == """
            View "Statistics" {
            T2(1.e5,30,66560){"Element Number","SICN","SIGE","Gamma","Disto"};
            SP(0,0,0){1,1,1.79769e+308,0,1};
            SL(0,0,0,2,0,0){2,2,0,0,1.79769e+308,1.79769e+308,0,0,1,1};
            SL(2,0,0,2,2,0){3,3,0,0,1.79769e+308,1.79769e+308,0,0,1,1};
            ST(0,0,0,2,0,0,0,2,0){4,4,4,0.866025,0.866025,0.866025,0.929231,0.929231,0.929231,0.828427,0.828427,0.828427,1,1,1};
            ST(0,2,0,2,0,0,2,2,0){5,5,5,0.866025,0.866025,0.866025,0.929231,0.929231,0.929231,0.828427,0.828427,0.828427,1,1,1};
            };
            """
        @test filesize(joinpath(dir, "none.pos")) == 0
        # Physical groups select the elements unless Mesh.SaveAll is set.
        @test count("facet normal", text("r.stl")) == 2
        @test count("facet normal", text("all.stl")) == 4
        @test text("format.txt") == text("r.stl")
        @test filesize(joinpath(dir, "b.stl")) == 84 + 2 * 50
        @test startswith(text("r.msh"), "\$MeshFormat\n4.1 0 8\n")
        @test startswith(text("b.msh"), "\$MeshFormat\n4.1 1 8\n")
        @test text("r.msh2") == """
            \$MeshFormat
            2.2 0 8
            \$EndMeshFormat
            \$PhysicalNames
            1
            2 7 "left"
            \$EndPhysicalNames
            \$Nodes
            4
            1 0 0 0
            2 1 0 0
            3 1 1 0
            4 0 1 0
            \$EndNodes
            \$Elements
            5
            1 15 2 9 1 1
            2 1 2 3 1 1 2
            3 1 2 3 2 2 3
            4 2 2 7 1 1 2 4
            5 2 2 7 1 4 2 3
            \$EndElements
            """
        # A versioned extension keeps its version for the next plain `.msh`.
        @test text("after.msh") == text("r.msh2") && run.values["version"] == 2.2
        @test occursin("\$Nodes\n6\n", text("all.msh2")) && occursin("\$Elements\n17\n", text("all.msh2"))
        @test occursin("Physical Surface(\"left\") = {1};", text("r.geo_unrolled"))
        # `.opt` lists the options that differ from their defaults.
        @test "Print.PostElementary = 0;" in readlines(joinpath(dir, "r.opt"))
        @test "Mesh.Binary = 0;" ∉ readlines(joinpath(dir, "r.opt"))
        # Formats without a writer are reported and the script continues.
        @test run.errors == ["Output format '.iges' is not implemented (IGES geometry output)",
            "Unknown output file format"]
        @test !isfile(joinpath(dir, "r.iges"))
    end
end

@testset "GEO Save and API.write share one export" begin
    extensions = (".msh", ".msh2", ".stl", ".vtk", ".unv", ".mesh", ".meshb", ".su2", ".bdf",
        ".inp", ".neu", ".mail", ".ir3", ".diff", ".off", ".obj", ".ply2", ".dat", ".m",
        ".wrl", ".key", ".rad", ".x3d", ".pos", ".geo_unrolled")
    API = Tessella.API
    for (setting, option) in (("", nothing), ("Mesh.SaveAll = 1;", "Mesh.SaveAll"),
                              ("Mesh.Binary = 1;", "Mesh.Binary"))
        mktempdir() do dir
            geo = joinpath(dir, "both.geo"); mkdir(joinpath(dir, "saved")); mkdir(joinpath(dir, "api"))
            write(geo, SAVE_SQUARES * "Mesh 2;\n$setting\n" * join(
                "Save \"saved/x$extension\"; Mesh.MshFileVersion = 4.1;\n" for extension in extensions) *
                "Mesh.SaveAll = 0; Mesh.Binary = 0;")
            API.initialize()
            try
                API.option("General.Terminal", 0)
                API.open(geo)
                option === nothing || API.option(option, 1)
                for extension in extensions
                    out = joinpath(dir, "api", "x" * extension); API.write(out)
                    saved, written = read(joinpath(dir, "saved", "x" * extension), String), read(out, String)
                    # The heading of INP and KEY files is the path of the file.
                    heading = r"^ .*x\.(inp|key)$"m
                    extension in (".inp", ".key") && (saved = replace(saved, heading => "");
                                                      written = replace(written, heading => ""))
                    @test saved == written
                end
            finally
                API.finalize()
            end
        end
    end
end

@testset "API.option takes the export options GEO Save reads" begin
    API = Tessella.API
    API.initialize()
    try
        # Gmsh 4.15.2's defaults; SaveParametric/SaveTopology store `val ? 1 : 0`,
        # the others `(int)val`.
        @test [API.option(name) for name in ("Mesh.SaveParametric", "Mesh.SaveTopology",
            "Mesh.SaveElementTagType", "Mesh.UnvStrictFormat", "Print.PostElementary",
            "Print.PostElement", "Print.PostSICN", "Print.PostSIGE", "Print.PostGamma",
            "Print.PostDisto")] == [0, 0, 1, 1, 1, 0, 0, 0, 0, 0]
        # `BdfFieldFormat` returns to 1 outside 0:2.
        @test API.option("Mesh.BdfFieldFormat") == 1
        @test [API.option("Mesh.BdfFieldFormat", v) for v in (0, 2.9, 3, -1)] == [0, 2, 1, 1]
        @test [API.option("Mesh.SaveParametric", v) for v in (2.7, -1.5, 0.4, 0)] == [1, 1, 1, 0]
        @test [API.option("Mesh.SaveElementTagType", v) for v in (2.7, -1.5, 0.4, 0)] == [2, -1, 0, 0]
    finally
        API.finalize()
    end
    cases = (("par.msh", ("Mesh.SaveParametric" => 1,)),
             ("par.msh2", ("Mesh.SaveParametric" => 1, "Mesh.SaveTopology" => 1)),
             ("tag.mesh", ("Mesh.SaveElementTagType" => 2,)),
             ("free.bdf", ("Mesh.BdfFieldFormat" => 0, "Mesh.SaveElementTagType" => 2)),
             ("large.bdf", ("Mesh.BdfFieldFormat" => 2,)),
             ("loose.unv", ("Mesh.UnvStrictFormat" => 0,)),
             ("q.pos", ("Print.PostElementary" => 0, "Print.PostElement" => 1, "Print.PostSICN" => 1,
                        "Print.PostSIGE" => 1, "Print.PostGamma" => 1, "Print.PostDisto" => 1)))
    # Three nodes per curve: the curve and surface nodes have parameters.
    squares = SAVE_SQUARES * "Transfinite Curve \"*\" = 3;\nMesh 2;\n"
    mktempdir() do dir
        base = joinpath(dir, "base.geo"); write(base, squares)
        for (name, options) in cases
            geo = joinpath(dir, "save.geo")
            write(geo, squares * join("$k = $v; " for (k, v) in options) *
                "Save \"saved_$name\";\n")
            @test isempty(Tessella.execute_geo(geo).errors)
            API.initialize()
            try
                API.option("General.Terminal", 0)
                API.open(base)
                API.write(joinpath(dir, "default_$name"))
                for (k, v) in options
                    API.option(k, v)
                end
                API.write(joinpath(dir, "api_$name"))
            finally
                API.finalize()
            end
            written = read(joinpath(dir, "api_$name"), String)
            @test written == read(joinpath(dir, "saved_$name"), String)
            @test written != read(joinpath(dir, "default_$name"), String)
        end
        text(name) = read(joinpath(dir, "api_$name"), String)
        @test occursin("\$ParametricNodes", text("par.msh2")) && occursin("\$Entities", text("par.msh2"))
        @test occursin("E+00", text("loose.unv")) && !occursin("D+00", text("loose.unv"))
        @test occursin("{\"Element Number\",\"SICN\",\"SIGE\",\"Gamma\",\"Disto\"}", text("q.pos"))
    end
end

@testset "MEDIT: Mesh.SaveElementTagType = 3 writes partition numbers" begin
    # MElement::writeMESH writes `_partition`: the partition of a
    # single-partition entity, 0 elsewhere (checked against Gmsh 4.15.2 on
    # its own partitioned box).
    API = Tessella.API
    function last_column(path, title)
        lines = readlines(path)
        at = findfirst(==(" " * title), lines)
        at === nothing && return Int[]
        return [parse(Int, last(split(line))) for line in lines[at+2:at+1+parse(Int, lines[at+1])]]
    end
    mktempdir() do dir
        expected = Dict{String,Vector{Int}}()
        API.initialize()
        try
            API.option("General.Terminal", 0)
            API.model.occ.add_box(0, 0, 0, 1, 1, 1); API.model.occ.synchronize()
            API.option("Mesh.MeshSizeMax", 0.6); API.mesh.generate(3)
            API.option("Mesh.SaveElementTagType", 3)
            API.write(joinpath(dir, "plain.mesh"))
            API.mesh.partition(3)
            API.write(joinpath(dir, "part.mesh"))
            for (dim, title) in ((1, "Edges"), (2, "Triangles"), (3, "Tetrahedra"))
                tags = Int[]
                for (d, tag) in sort(API.model.get_entities(dim))
                    parts = API.model.get_partitions(d, tag)
                    isempty(parts) && continue
                    _, elements, _ = API.mesh.get_elements(d, tag)
                    append!(tags, fill(length(parts) == 1 ? Int(only(parts)) : 0,
                        sum(length, elements; init=0)))
                end
                expected[title] = tags
            end
        finally
            API.finalize()
        end
        plain, part = joinpath(dir, "plain.mesh"), joinpath(dir, "part.mesh")
        @test !isempty(last_column(plain, "Tetrahedra")) && all(iszero, last_column(plain, "Tetrahedra"))
        @test all(iszero, last_column(plain, "Triangles"))
        for title in ("Edges", "Triangles", "Tetrahedra")
            @test last_column(part, title) == expected[title]
        end
        @test sort(unique(last_column(part, "Tetrahedra"))) == [1, 2, 3]
        @test 0 in last_column(part, "Triangles")
    end
end

@testset "GEO Save of a volume mesh to STL writes its surfaces" begin
    # `write_stl` rejected the tetrahedra; Gmsh writes the surface triangles
    # of the saved entities, so a volume group alone saves no facet.
    mktempdir() do dir
        geo = joinpath(dir, "box.geo")
        write(geo, """
            SetFactory("OpenCASCADE"); Box(1) = {0,0,0,1,1,1};
            Mesh.MeshSizeMax = 1; Mesh 3; Save "box.stl"; Save "none.pos";
            Physical Volume(4) = {1}; Save "volume.stl";
            """)
        run = Tessella.execute_geo(geo)
        @test isempty(run.errors)
        faces = sum(size(b.nodes, 2) for b in run.model.meshing.mesh_authority.mesh.blocks if b.msh == 2)
        @test count("facet normal", read(joinpath(dir, "box.stl"), String)) == faces > 0
        @test read(joinpath(dir, "volume.stl"), String) ==
            "solid Created by Gmsh\nendsolid Created by Gmsh\n"
    end
end

# Opened files of the formats below were compared with Gmsh 4.15.2: entities,
# node tags and coordinates, elements and errors.
function opened(path)
    API = Tessella.API
    API.initialize()
    try
        API.option("General.Terminal", 0)
        API.open(path)
        tags, coordinates, _ = API.mesh.get_nodes()
        types, elements, nodes = API.mesh.get_elements()
        return (entities=API.model.get_entities(), tags=Int.(tags), points=coordinates,
            elements=[(Int(t), Int.(e), Int.(n)) for (t, e, n) in zip(types, elements, nodes)])
    finally
        API.finalize()
    end
end

@testset "Empty mesh files open as an empty model" begin
    mktempdir() do dir
        empties = ("a.stl" => "solid Created by Gmsh\nendsolid Created by Gmsh\n",
            "b.stl" => "Created by Gmsh" * "\0"^69, "c.stl" => "",
            "a.wrl" => "#VRML V1.0 ascii\n#created by Gmsh\nCoordinate3 {\n  point [\n  ]\n}\n",
            "a.neu" => "")
        for (name, text) in empties
            path = joinpath(dir, name); write(path, text)
            result = opened(path)
            @test isempty(result.entities) && isempty(result.tags) && isempty(result.elements)
        end
        @test size(IO.read_stl(joinpath(dir, "a.stl")).coords) == (3, 0)
        @test size(IO.read_stl(joinpath(dir, "b.stl")).coords) == (3, 0)
        # Neither a solid nor a facet, or geometry without coordinates.
        write(joinpath(dir, "bad.stl"), "\n\n")
        @test_throws ArgumentError IO.read_stl(joinpath(dir, "bad.stl"))
        write(joinpath(dir, "cube.wrl"), "#VRML V1.0 ascii\nCube { width 2 }\n")
        @test_throws ArgumentError IO.read_wrl(joinpath(dir, "cube.wrl"))
    end
end

@testset "OFF, OBJ, PLY and PLY2 keep Gmsh's vertices and numbers" begin
    mktempdir() do dir
        # Vertices 1 and 4 belong to no face.
        rows = ["9 9 9", "0 0 0", "1 0 0", "5 5 5", "0 1 0"]
        ply(rows) = "ply\nformat ascii 1.0\nelement vertex 5\n" *
            join("property float $c\n" for c in "xyz") *
            "element face 1\nproperty list uchar int vertex_indices\nend_header\n" *
            join(rows, "\n") * "\n3 1 2 4\n"
        files(rows) = ("s.off" => "OFF\n5 1 0\n" * join(rows, "\n") * "\n3 1 2 4\n",
            "s.obj" => join("v $row\n" for row in rows) * "f 2 3 5\n",
            "s.ply" => ply(rows), "s.ply2" => "5\n1\n" * join(rows, "\n") * "\n3 1 2 4\n")
        for (name, text) in files(rows)
            path = joinpath(dir, name); write(path, text)
            result = opened(path)
            # readOFF and readOBJ classify every vertex on the surface.
            kept = splitext(name)[2] in (".off", ".obj") ? (1:5) : [2, 3, 5]
            @test result.entities == [(2, 1)] && result.tags == kept
            @test result.points == reduce(vcat, [parse.(Float64, split(rows[k])) for k in kept])
            @test result.elements == [(2, [1], [2, 3, 5])]
            # A merge adds the next surface instead of filling Surface 1.
            API = Tessella.API
            API.initialize()
            try
                API.option("General.Terminal", 0)
                API.model.add_discrete_entity(2, 1); API.model.add_discrete_entity(2, 4)
                API.mesh.add_nodes(2, 1, [1, 2, 3], [0.0, 0, 7, 1, 0, 7, 0, 1, 7])
                API.mesh.add_elements_by_type(1, 2, [1], [1, 2, 3])
                API.merge(path)
                @test API.model.get_entities() == [(2, 1), (2, 4), (2, 5)]
                @test Int.(API.mesh.get_nodes(2, 1)[1]) == 1:3
                @test Int.(API.mesh.get_nodes(2, 5)[1]) == 3 .+ kept
                @test only(API.mesh.get_elements(2, 5)[2]) == [2]
            finally
                API.finalize()
            end
        end
        for bad in ("nan 1 0", "0 1e999 0")
            for (name, text) in files([rows[1:4]; bad])
                path = joinpath(dir, name); write(path, text)
                error = try opened(path); "" catch err; sprint(showerror, err) end
                # The message names the format, not the bridge file behind it.
                @test occursin(r"OFF|OBJ|PLY|ply2", error) && !occursin("read_mixed_msh", error)
            end
        end
    end
end

@testset "UNV: strict exponents, point cells and inherited descriptors" begin
    mktempdir() do dir
        path = joinpath(dir, "a.unv")
        nodes = "    -1\n  2411\n" * join("$(lpad(i, 10))         1         1        11\n" *
            "   $(i % 3).0D+00   $(i % 5).0D+00   0.0D+00\n" for i in 1:9) * "    -1\n    -1\n  2412\n"
        record(label, descriptor, n) = join(lpad(x, 10) for x in (label, descriptor, 1, 0, 7, n)) *
            "\n" * join(lpad(i, 10) * (i % 8 == 0 ? "\n" : "") for i in 1:n) * "\n"
        # Gmsh writes its 9-node quadrangle under descriptor 94, a 4-node one.
        write(path, nodes * record(1, 94, 9) * "    -1\n")
        f = @test_logs (:warn, r"lists 9 nodes; only its first 4 are read") IO.read_unv(path)
        @test blocks_of(f) == [(3, Int32[1:4;])]
        write(path, nodes * record(1, 94, 3) * "    -1\n")
        @test_throws ArgumentError IO.read_unv(path)
        # Mesh.UnvStrictFormat (default 1) writes D exponents.
        mesh = Tessella.MixedMesh([0.0 1.0 0.0; 0.0 0.0 1.5; 0.0 0.0 0.0],
            [Tessella.ElementBlock(15, reshape(Int32[1], 1, 1)),
             Tessella.ElementBlock(2, reshape(Int32[1, 2, 3], 3, 1))])
        IO.write_unv(path, mesh); strict = read(path, String)
        IO.write_unv(path, mesh; strict_format=false); loose = read(path, String)
        @test occursin("1.5000000000000000D+00", strict) && !occursin("E+", strict)
        @test occursin("1.5000000000000000E+00", loose) && !occursin("D+", loose)
        @test blocks_of(IO.read_unv(path)) == [(2, Int32[1, 2, 3])]
        geo = joinpath(dir, "strict.geo")
        write(geo, SAVE_SQUARES * "Mesh 2; Save \"d.unv\"; Mesh.UnvStrictFormat = 0; Save \"e.unv\";")
        Tessella.execute_geo(geo)
        d, e = read(joinpath(dir, "d.unv"), String), read(joinpath(dir, "e.unv"), String)
        @test occursin("D+00", d) && !occursin("E+00", d) && occursin("E+00", e) && !occursin("D+00", e)
        @test replace(d, "D+00" => "E+00") == e
    end
end

@testset ".pos expressions and output" begin
    mktempdir() do dir
        path = joinpath(dir, "f.pos")
        write(path, """
            View "f" {
              SP((Sin(1)),Max(1,(Min(2,3))),0){Round(2.5),Round(-2.5),Round(0.5),Round(-0.5)};
              SP(Hypot(3,4),0,Step(-1)+Step(0)){ArcSin(0.5),ArcCos(0.5),ArcTan(1),ArcTan2(1,2)};
              SP(Fmod(7,3),Modulo(-7,3),2^0.5){Atan2(1,-1),Exp(1),Log10(1000),Tan(1)};
            };
            """)
        views = Tessella.Post.read_pos(path)
        Tessella.Post.write_pos(path, views)
        # What Gmsh saves for the same view.
        text = replace(read(path, String), "\r\n" => "\n")
        expected = """
            View "f" {
            TIME{0,1,2,3};
            SP(0.8414709848078965,2,0){3,-2,1,0};
            SP(5,0,1){0.5235987755982989,1.047197551196598,0.7853981633974483,0.4636476090008061};
            SP(1,-1,1.414213562373095){2.356194490192345,2.718281828459045,3,1.557407724654902};
            };
            """
        if Sys.iswindows() && Sys.ARCH === :x86_64
            @test text == expected
        else
            numbers(s) = parse.(Float64, [m.match for m in eachmatch(r"-?[0-9.]+", s)])
            @test isapprox(numbers(text), numbers(expected); rtol=1e-14)
        end
        for bad in ("SP(Sqrt(-1),0,0){1};", "SP(0,0,0){Sin(1};", "SP(0,0,0){Sin()};")
            @test_throws ArgumentError Tessella.Post.read_pos(IOBuffer("View \"a\" {\n$bad\n};\n"))
        end
        # An item that is no view fails the write and leaves the file alone.
        before = read(path)
        @test_throws ArgumentError Tessella.Post.write_pos(path, Any[views[1], 5])
        @test read(path) == before && readdir(dir) == ["f.pos"]
    end
end

# A prism and a hexahedron, linear and quadratic, whose groups have a name with
# a blank, reversed members (`-tag`) and entities in two groups.
const SIGNED_GROUPS = """
    SetFactory("Built-in");
    Point(1) = {0,0,0}; Point(2) = {1,0,0}; Point(3) = {0,1,0};
    Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,1};
    Curve Loop(1) = {1,2,3}; Plane Surface(1) = {1};
    Point(4) = {3,0,0}; Point(5) = {4,0,0}; Point(6) = {4,1,0}; Point(7) = {3,1,0};
    Line(4) = {4,5}; Line(5) = {5,6}; Line(6) = {6,7}; Line(7) = {7,4};
    Curve Loop(2) = {4,5,6,7}; Plane Surface(2) = {2};
    Transfinite Curve "*" = 2; Transfinite Surface "*"; Recombine Surface{2};
    a[] = Extrude {0,0,2} { Surface{1}; Layers{1}; Recombine; };
    b[] = Extrude {0,0,2} { Surface{2}; Layers{1}; Recombine; };
    Physical Surface("in let", 9) = {1}; Physical Surface(4) = {2,-1};
    Physical Volume("sol id", 8) = {-a[1],-b[1]}; Physical Volume(2) = {b[1]};
    Physical Curve(3) = {1,-2}; Physical Point(6) = {1};
    Mesh.SecondOrderIncomplete = 1;
    """

@testset "Foreign writers: signed groups, quadratic cells and field options" begin
    # The fixture holds the files Gmsh 4.15.2 writes for these scripts (without
    # trailing blanks; `-` for the line that names the file or the model).
    fixture = Dict{String,Vector{String}}()
    section = String[]
    for line in eachline(joinpath(@__DIR__, "..", "fixtures", "gmsh_foreign_writers.txt"))
        startswith(line, "==== ") ? (section = fixture[line[6:end]] = String[]) : push!(section, line)
    end
    settings = ("c" => "Mesh.SaveGroupsOfNodes = 1;",
                "d" => "Mesh.SaveGroupsOfNodes = 2;",
                "e" => "Mesh.SaveGroupsOfNodes = 2;",
                "p" => "Mesh.BdfFieldFormat = 0; Mesh.SaveElementTagType = 2;",
                "q" => "Mesh.SaveElementTagType = 2;",
                "r" => "Mesh.BdfFieldFormat = 2; Mesh.SaveElementTagType = 3;",
                "s" => "Mesh.SaveElementTagType = 2;",
                "u" => "Mesh.SaveGroupsOfNodes = -1101; Mesh.SaveGroupsOfElements = -10;",
                "v" => "Mesh.SaveGroupsOfNodes = -2212;")
    defaults = "Mesh.BdfFieldFormat = 1; Mesh.SaveElementTagType = 1; " *
        "Mesh.SaveGroupsOfNodes = 0; Mesh.SaveGroupsOfElements = 1;"
    mktempdir() do dir
        for order in 1:2
            names = [name for name in sort(collect(keys(fixture))) if name[2] == '0' + order]
            script = SIGNED_GROUPS * "Mesh.ElementOrder = $order;\nMesh 3;\n"
            for name in names
                script *= "$defaults $(get(Dict(settings), name[1:1], "")) Save \"$name\";\n"
            end
            script *= "Save \"corners$order.stl\"; Save \"quadratic.wrl\";\n" *
                "Mesh.SaveGroupsOfNodes = 1; Save \"nodes.key\"; Save \"nodes.rad\";\n"
            geo = joinpath(dir, "signed$order.geo"); write(geo, script)
            execution = Tessella.execute_geo(geo)
            @test isempty(execution.errors)
            # Tochnog has no prisms.
            order == 1 && @test any(contains("the format has no Prism 6 cells, 1 left out"), execution.warnings)
            for name in names
                lines = [rstrip(line) for line in eachline(joinpath(dir, name))]
                for (extension, k) in (".inp" => 2, ".vtk" => 2, ".key" => 4, ".rad" => 6)
                    endswith(name, extension) && (lines[k] = "-")
                end
                # Tochnog's own order of the nodes, where Gmsh goes around the faces.
                replace!(line -> replace(line, "-hex8  4 5 7 6 11 12 14 13" => "-hex8  4 5 6 7 11 12 13 14"), lines)
                @testset "$name" begin
                    @test lines == fixture[name]
                end
            end
        end
        # A quadratic mesh gives the facets of its corners (Gmsh leaves out
        # half of each 8-node quadrangle).
        @test read(joinpath(dir, "corners2.stl"), String) == read(joinpath(dir, "corners1.stl"), String)
        # The polygon of a quadratic cell goes along its edges (Gmsh lists the
        # corners first, so that the polygon crosses itself).
        text = read(joinpath(dir, "quadratic.wrl"), String)
        points = [parse.(Float64, split(m[1])) for m in eachmatch(r"^(\S+ \S+ \S+),$"m, text)]
        polygons = [parse.(Int, split(chopsuffix(line, ",-1,"), ',')) .+ 1 for line in split(text, '\n') if endswith(line, ",-1,")]
        @test sort(length.(polygons)) == [3, 3, 6, 8]
        for polygon in filter(cell -> length(cell) > 3, polygons), k in 2:2:length(polygon)
            @test points[polygon[k]] ≈ (points[polygon[k-1]] + points[polygon[mod1(k+1, end)]]) / 2
        end
        # The nodes of the groups in ascending order (Gmsh has them in the order of their addresses).
        key, rad = (read(joinpath(dir, "nodes." * extension), String) for extension in ("key", "rad"))
        @test occursin("*SET_NODE_LIST\n\$# in_let\n3\n", key) && !occursin("SHELL_LIST", key)
        @test occursin("/GRNOD/NODE/3\nin_let\n", rad) && !occursin("SH3N/SH3N", rad)
    end
end

@testset "Foreign writers: PLOT3D grids and CELUM points" begin
    fixture = split(read(joinpath(@__DIR__, "..", "fixtures", "gmsh_foreign_writers.txt"), String), "==== grids.p3d")[2]
    mktempdir() do dir
        # Two transfinite Surfaces, one with given corners and one with three
        # sides, and the hexahedra and prisms over them.
        geo = joinpath(dir, "grids.geo")
        write(geo, """
            Point(1) = {0,0,0}; Point(2) = {3,0,0}; Point(3) = {3,2,0}; Point(4) = {0,1,0}; Point(5) = {1,3,0};
            Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1}; Line(5) = {3,5}; Line(6) = {5,4};
            Curve Loop(1) = {1,2,3,4}; Plane Surface(1) = {1};
            Curve Loop(2) = {-3,5,6}; Plane Surface(2) = {2};
            Transfinite Curve{1,3} = 4; Transfinite Curve{2,4,5,6} = 3;
            Transfinite Surface{1} = {3,4,1,2}; Transfinite Surface{2};
            a[] = Extrude{0,0,2}{ Surface{1,2}; };
            Transfinite Curve{:} = 3; Transfinite Surface{:}; Transfinite Volume{:}; Recombine Surface{:};
            Mesh 3; Save "grids.p3d";
            """)
        @test isempty(Tessella.execute_geo(geo).errors)
        numbers(text) = parse.(Float64, split(text))
        @test isapprox(numbers(read(joinpath(dir, "grids.p3d"), String)), numbers(fixture); atol=1e-12)
        # Surfaces without a structured mesh have no grid. The file that is there stays.
        A = Tessella.API; A.initialize()
        try
            A.option("General.Terminal", 0); path = joinpath(dir, "round.p3d"); write(path, "kept")
            A.model.occ.add_cylinder(0, 0, 0, 0, 0, 2, 1); A.model.occ.synchronize()
            A.option("Mesh.MeshSizeMax", 0.6); A.mesh.generate(2)
            @test_throws "none to save" A.write(path)
            @test read(path, String) == "kept"
            A.write(joinpath(dir, "round.celum"))
        finally
            A.finalize()
        end
        triangles = split.(filter(!isempty, readlines(joinpath(dir, "round.celum_f"))))
        points = [parse.(Float64, split(line)) for line in readlines(joinpath(dir, "round.celum_s")) if !isempty(line)]
        @test parse(Int, only(triangles[1])) == length(triangles) - 1 && points[1] == [length(points) - 1, 1]
        for (_, _, face, corners...) in triangles[2:end], corner in parse.(Int, corners)
            number, x, y, z, normal..., = points[corner+1]
            curvatures = points[corner+1][8:9]; directions = points[corner+1][10:12], points[corner+1][13:15]
            @test number == corner
            if face == "1\""     # the round side
                @test hypot(x, y) ≈ 1 && normal[1:3] ≈ [x, y, 0] && curvatures ≈ [-1, 0]
                @test abs(directions[2][3]) ≈ 1 && abs(directions[1][1] * y - directions[1][2] * x) ≈ 1
            else
                @test normal[1:3] ≈ [0, 0, z - 1] && z in (0, 2) && curvatures == [0, 0]
            end
        end
    end
end

@testset "NEU, IR3, DIFF and MATLAB files of reversed groups" begin
    # The cells in the files of Gmsh 4.15.2: reversed where the (first) group
    # holds the entity reversed, or in MATLAB files a negative group.
    mktempdir() do dir
        geo = joinpath(dir, "signed.geo")
        write(geo, SIGNED_GROUPS * "Mesh 3;\n" * join("Save \"signed.$extension\";\n" for extension in ("neu", "ir3", "diff", "m")))
        @test isempty(Tessella.execute_geo(geo).errors)
        rows(extension) = split.(readlines(joinpath(dir, "signed.$extension")))
        after(lines, word) = lines[findfirst(row -> word in row, lines)+1:end]
        integers(row) = parse.(Int, row)
        @test sort([integers(row[2:end]) for row in rows("ir3")[17:end]]) == [[1,3,1,3,2],
            [1,6,2,1,3,9,8,10], [2,4,4,5,6,7], [2,8,4,5,6,7,11,12,13,14]]
        @test [integers(row[3:end]) for row in rows("diff") if "ElmB8n3D" in row] ==
            [[2,6,7,14,13,4,5,12,11], [8,4,7,14,11,6,5,12,13]]
        cells(name) = integers.(Iterators.takewhile(!=(["];"]), after(rows("m"), "msh.$name")))
        @test cells("LINES") == [[1,2,3], [2,3,-3]] && cells("TRIANGLES") == [[1,2,3,-4], [1,2,3,9]]
        @test cells("QUADS") == [[4,5,6,7,4]] && cells("PRISMS") == [[1,2,3,8,9,10,-8]]
        @test cells("HEXAS") == [[4,5,6,7,11,12,13,14,2], [4,5,6,7,11,12,13,14,-8]]
        # The cells keep their numbers here, Gmsh counts them from 1.
        neu = rows("neu")
        @test integers.(after(neu, "ELEMENTS/CELLS")[1:3]) == [[7,4,8,4,5,7,6,11,12,14], [13], [6,5,6,2,1,3,9,8,10]]
        # Both groups of the hexahedron, and the bottom of each cell in the
        # groups of the Surfaces. Gmsh leaves out groups with a minus.
        @test [(row[2], row[4]) for row in neu if "GROUP:" in row] == [("2", "1"), ("8", "2")]
        @test after(neu, "PhysicalSurface4")[1:2] == [["6","5","4"], ["7","4","5"]]
        @test after(neu, "in_let")[1] == ["6","5","4"]
    end
end

@testset "Foreign writers: concurrent exports of separate models" begin
    # The number formatters hold no shared scratch; more than one thread is
    # needed to see it.
    extensions = ("su2", "vtk", "stl", "unv", "bdf", "mesh", "inp")
    function script(i)
        return """
            Point(1) = {$(-0.7311 - 0.01i),$(1 / 3),0}; Point(2) = {0.9,$(-0.017i),$(1 / 7)};
            Point(3) = {$(1 / 3),0.8,$(1e-5 * i)};
            Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,1};
            Curve Loop(1) = {1,2,3}; Plane Surface(1) = {1};
            Transfinite Curve {1,2,3} = 12; Mesh 2;
            """ * join("Save \"$i.$extension\";\n" for extension in extensions)
    end
    # The INP heading is the path of the file.
    contents(dir, i) = [extension == "inp" ? readlines(joinpath(dir, "$i.inp"))[3:end] :
                        readlines(joinpath(dir, "$i.$extension")) for extension in extensions]
    mktempdir() do serial
        mktempdir() do parallel
            for dir in (serial, parallel), i in 1:4
                write(joinpath(dir, "m$i.geo"), script(i))
            end
            foreach(i -> Tessella.execute_geo(joinpath(serial, "m$i.geo")), 1:4)
            @sync for i in 1:4
                Threads.@spawn Tessella.execute_geo(joinpath(parallel, "m$i.geo"))
            end
            for i in 1:4
                @test contents(parallel, i) == contents(serial, i)
            end
        end
    end
end

@testset "MSH files of version $version, binary $binary" for (version, binary, groups) in (
        (1.0, 0, [(2, 5), (3, 7)]), (3.0, 0, [(2, 5), (3, 7)]), (3.0, 1, [(2, 5), (3, 7)]), (4.0, 0, [(2, 5), (3, 7)]))
    g = Tessella.gmsh; g.initialize(); g.option.setNumber("General.Terminal", 0)
    g.model.occ.addBox(0, 0, 0, 1, 1, 1); g.model.occ.synchronize()
    g.model.addPhysicalGroup(3, [1], 7); g.model.addPhysicalGroup(2, [2, 3], 5)
    g.option.setNumber("Mesh.MeshSizeMax", 0.7); g.model.mesh.generate(3)
    nodes, cells = g.model.mesh.getNodes(), g.model.mesh.getElements(3)
    path = tempname() * ".msh"
    g.option.setNumber("Mesh.MshFileVersion", version); g.option.setNumber("Mesh.Binary", binary)
    g.write(path)
    @test version == 1 ? readline(path) == "\$NOD" : startswith(readlines(path)[2], "$(Int(version)) $binary 8")
    g.clear(); g.open(path); rm(path)
    found = g.model.mesh.getNodes()
    @test sort(collect(eachcol(reshape(found[2], 3, :)))) == sort(collect(eachcol(reshape(nodes[2], 3, :))))
    @test length.(g.model.mesh.getElements(3)[2]) == length.(cells[2])
    @test g.model.getPhysicalGroups() == groups
    g.finalize()
end

# written by Gmsh 4.15.2 with Mesh.MshFileVersion = 4
@testset "a partitioned mesh of MSH 4.0" begin
    path = tempname() * ".msh"
    write(path, """
        \$MeshFormat
        4 0 8
        \$EndMeshFormat
        \$PhysicalNames
        1
        2 7 "plate"
        \$EndPhysicalNames
        \$Entities
        0 0 1 0
        1 0 0 0 0 0 0 1 7 0
        \$EndEntities
        \$PartitionedEntities
        2
        0
        0 1 2 0
        1 2 1 2 1 2 0 0 0 1 1 0 0 0
        2 2 1 1 2 0 0 0 1 1 0 1 7 1 -1
        3 2 1 1 1 0 0 0 1 1 0 1 7 1 1
        \$EndPartitionedEntities
        \$Nodes
        3 4
        1 1 0 2
        1 0 0 0
        3 1 1 0
        2 2 0 1
        2 1 0 0
        3 2 0 1
        4 0 1 0
        \$EndNodes
        \$Elements
        2 2
        2 2 2 1
        1 1 2 3
        3 2 2 1
        2 1 3 4
        \$EndElements
        """)
    g = Tessella.gmsh; g.initialize(); g.option.setNumber("General.Terminal", 0); g.open(path); rm(path)
    @test [(e, Int.(g.model.getPartitions(e...))) for e in g.model.getEntities()] ==
          [((1, 1), [1, 2]), ((2, 1), []), ((2, 2), [2]), ((2, 3), [1])]
    @test g.model.mesh.getElements(2, 3)[3] == [[1, 3, 4]]
    @test g.model.getPhysicalName(2, 7) == "plate" && g.model.getNumberOfPartitions() == 2
    g.finalize()
end

end # module
