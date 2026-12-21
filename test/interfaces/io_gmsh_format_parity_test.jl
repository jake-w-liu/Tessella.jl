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
                @test_logs (:warn, r"skipped 1 degenerate facet") match_mode=:any gmsh.open(path)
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
            Save "r.brep"; Save "r.bogus";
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
        @test run.errors == ["Output format '.brep' is not implemented (BREP geometry output)",
            "Unknown output file format"]
        @test !isfile(joinpath(dir, "r.brep"))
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
                    # The INP heading is the path of the file.
                    extension == ".inp" && (saved = replace(saved, r"^ .*x\.inp$"m => "");
                                            written = replace(written, r"^ .*x\.inp$"m => ""))
                    @test saved == written
                end
            finally
                API.finalize()
            end
        end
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

end # module
