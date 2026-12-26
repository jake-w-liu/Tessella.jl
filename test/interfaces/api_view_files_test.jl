module APIViewFilesTest
# Views written to files and read back, and views as size fields.
using Test, Tessella
include("api_view_common.jl")
const P = Tessella.Post

sections(path) = Tessella.read_mixed_msh(path).data_sections
data(path) = [s.values for s in sections(path)]
written(v, path, append...) = (V.write(v, path, append...); path)
logged(f) = (A.logger.start(); f(); messages = A.logger.get(); A.logger.stop(); messages)

@testset "model data: steps in one file, meshes in several" begin
    session(("General.Verbosity", 99)) do
        corners = [0.0 1 0; 0 0 1; 0 0 0]; n = mesh_model("first", corners, (2, 301, 1:3); offset=100)
        v = model_view((0, "first", "NodeData", n[1:1], [[1.25]]), (0, "first", "NodeData", n[2:2], [[2.5]]), (2, "first", "NodeData", n[3:3], [[3.75]]))
        # The data follow the numbers of the nodes.
        G.renumber_nodes(n, [1, 2, 3])
        @test V.get_model_data(v, 0)[1:3] == (["NodeData"], [1, 2], [1.25, 2.5]) && V.get_model_data(v, 1) == (["NodeData"], [], []) && G.get_max_node_tag() == n[3]
        mktempdir() do directory
            path = joinpath(directory, "single.msh")
            @test !any(contains("dense node numbering"), logged(() -> V.write(v, path)))
            @test size(Tessella.read_mixed_msh(path).coords, 2) == 3 && data(path) == [[1.25, 2.5], [3.75]]
            once = read(path); @test read(written(v, path, true)) == [once; once]

            m = mesh_model("second", corners, (2, 401, 1:3); offset=200); V.add_model_data(v, 3, "second", "NodeData", m[1:1], [[4.5]])
            path = joinpath(directory, "multi.msh"); messages = logged(() -> V.write(v, path))
            exporting = findfirst(==("Info: Exporting multi-mesh view in separate files"), messages); rebuilding = findfirst(contains("Rebuilding mesh node cache"), messages)
            @test exporting !== nothing && rebuilding !== nothing && exporting < rebuilding && !isfile(path)
            @test data(joinpath(directory, "multi_0.msh")) == [[1.25, 2.5], [3.75]] && data(joinpath(directory, "multi_1.msh")) == [[4.5]]

            # A failure leaves the mesh and closes the file.
            bad = model_view((0, "second", "NodeData", [999], [[9.0]])); path = joinpath(directory, "failure.msh")
            @test accepted(ArgumentError, [(V.write, (bad, path))]) == [] && occursin("\$NodeData", read(path, String))
            rm(path); @test !ispath(path)
        end
    end
end

@testset "appended MSH views share one mesh" begin
    session() do
        A.model.add("segments")
        A.model.add_discrete_entity(1, 1)
        G.add_nodes(1, 1, [1, 2], vec(line(0, 1)))
        G.add_elements_by_type(1, 1, [1], [1, 2])
        v = model_view((0, "segments", "NodeData", [1], [[1.25]]); name="first")
        w = model_view((0, "segments", "ElementData", [1], [[2.5]]); name="second")
        mktempdir() do directory
            path = joinpath(directory, "views.msh")
            for version in (2.2, 4.1), binary in (0, 1), save in (0, 1)
                A.option("Mesh.MshFileVersion", version)
                A.option("PostProcessing.Binary", binary)
                A.option("PostProcessing.SaveMesh", 1)
                V.write(v, path)
                A.option("PostProcessing.SaveMesh", save)
                V.write(w, path, true)
                m = read_mixed_msh(path)
                @test only(m.blocks).nodes == reshape([1, 2], 2, 1)
                @test [s.values for s in m.data_sections] == [[1.25], [2.5]]
            end
            before = V.get_tags()
            A.open(path)
            imported = setdiff(V.get_tags(), before)
            @test [V.get_model_data(tag, 0)[3] for tag in imported] == [[1.25], [2.5]]
            # A copy with the same tags but different coordinates cannot
            # borrow the first mesh. A header alone is still malformed.
            G.set_node(2, [2., 0, 0])
            V.write(imported[2], path, true)
            @test_throws "different mesh" read_mixed_msh(path)
            V.write(v, path)
            open(io -> write(io, "\$MeshFormat\n4.1 0 8\n\$EndMeshFormat\n"), path, "a")
            @test_throws "duplicate" read_mixed_msh(path)
        end
    end
end

@testset "MSH 2: a cell of two Physical groups has its data once" begin
    session(("Mesh.MshFileVersion", 2.2)) do
        A.model.add("segments"); A.model.add_discrete_entity(1, 9); foreach(g -> A.model.add_physical_group(1, [9]; tag=g), (5, 7))
        G.add_nodes(1, 9, [10, 20, 30], vec(line(0, 1, 2))); G.add_elements_by_type(9, 1, [101, 201], [10, 20, 20, 30])
        v = model_view((0, "segments", "ElementData", [101, 201], rows([42, 84])))
        mktempdir() do directory
            path = joinpath(directory, "segments.msh")
            for binary in (0, 1)
                A.option("PostProcessing.Binary", binary); mesh = Tessella.read_mixed_msh(written(v, path)); section = only(mesh.data_sections)
                @test section.values == [42, 84] && only(mesh.blocks).nodes[:, section.elements] == [1 2; 2 3] && any(s -> s.name == "InterpolationScheme", mesh.ancillary_sections)
                if binary == 1
                    # The file has each cell once for each group; a reader joins them.
                    raw, _ = Tessella.Elements._read_mixed_msh_with_identities(path)
                    @test only(raw.blocks).tags == [5, 7, 5, 7] && only(raw.data_sections).elements == [1, 3]
                    @test only(mesh.blocks).tags == [5, 5] && mesh.entity_data.entities[(1, 9)].physical_tags == [5, 7] && section.elements == [1, 2]
                end
            end
            foreach(o -> A.option("PostProcessing." * o, 0), ("Binary", "SaveMesh", "SaveInterpolationMatrices")); file = text(written(v, path))
            @test !any(occursin(file), ("\$Nodes", "\$Elements", "\$InterpolationScheme")) && occursin("101 42\n201 84\n\$EndElementData", file)
        end
    end
end

@testset "the order of the cells, digits and partitions are those of Gmsh 4.15.2" begin
    session(("Mesh.Renumber", 0), ("PostProcessing.Binary", 0)) do
        A.model.add("two"); foreach(t -> A.model.add_discrete_entity(2, t), 1:2); G.add_nodes(2, 1, 1:6, Float64[0, 0, 0, 1, 0, 0, 2, 0, 0, 0, 1, 0, 1, 1, 0, 2, 1, 0])
        G.add_elements_by_type(2, 2, [3], [2, 3, 6]); G.add_elements_by_type(2, 3, [7], [1, 2, 5, 4]); G.add_elements_by_type(1, 3, [8], [1, 2, 5, 4]); G.add_elements_by_type(1, 2, [9], [2, 6, 5])
        part(file, name) = rstrip.(split(split(split(file, "\$$name\n")[2], "\n\$End")[1], "\n"))
        mktempdir() do directory
            path = joinpath(directory, "two.msh"); v = model_view((0, "two", "ElementData", [3, 7, 8, 9], rows(1:4)))
            @test [parse.(Float64, split(m[2], ","))[1] => m[1] for m in eachmatch(r"(S[TQ])\(.*\)\{(.*)\}", text(written(v, joinpath(directory, "two.pos"))))] == [4 => "ST", 3 => "SQ", 1 => "ST", 2 => "SQ"]
            for (version, cells, given) in ((2.2, ["4", "1 2 2 0 1 2 6 5", "2 2 2 0 2 2 3 6", "3 3 2 0 1 1 2 5 4", "4 3 2 0 2 1 2 5 4"], ["2 1", "4 2", "3 3", "1 4"]),
                    (4.1, ["4 4 3 9", "2 1 2 1", "9 2 6 5", "2 1 3 1", "8 1 2 5 4", "2 2 2 1", "3 2 3 6", "2 2 3 1", "7 1 2 5 4"], ["3 1", "7 2", "8 3", "9 4"]))
                A.option("Mesh.MshFileVersion", version); file = text(written(v, path)); @test part(file, "Elements") == cells && part(file, "ElementData")[end-3:end] == given
            end
            # The header names the partition of a step only while there is one.
            v = V.add("w"); V.add_model_data(v, 0, "two", "ElementData", [3], [[1 / 3]], 0.0, 1, 4); @test part(text(written(v, path)), "ElementData")[4:end] == ["1", "0", "4", "0", "1", "1", "4", "3 0.3333333333333333"]
            V.add_model_data(v, 0, "two", "ElementData", [7], [[1 / 3]], 0.0, 1, 5); @test part(text(written(v, path)), "ElementData")[6:end] == ["3", "0", "1", "2", "3 0.3333333333333333", "7 0.3333333333333333"]
        end
    end
end

@testset "a quadratic pyramid with its interpolation" begin
    session() do
        places = Tessella.Elements.lagrange_nodes(14); mesh_model("pyramid", places, (14, 301, 1:14)); v = model_view((0, "pyramid", "ElementNodeData", [301], [collect(1.0:14)]))
        mktempdir() do directory
            path = joinpath(directory, "pyramid.msh")
            for binary in (0, 1)
                A.option("PostProcessing.Binary", binary); section = only(sections(written(v, path)))
                @test occursin("\$InterpolationScheme", read(path, String)) && section.row_nodes == [14] && section.values == 1:14
            end
        end
    end
end

@testset "a cell added to a generated Surface" begin
    session() do
        open_source("Point(1)={0,0,0,1};Point(2)={1,0,0,1};Point(3)={0,1,0,1};Line(1)={1,2};Line(2)={2,3};Line(3)={3,1};Curve Loop(1)={1,2,3};Plane Surface(1)={1};Transfinite Curve{1,2,3}=2;Transfinite Surface{1};")
        G.generate(2); corner = G.get_elements(2, 1)[3][1][1]; added = [2.0, 0, 0, 2, 1, 0]
        G.add_nodes(2, 1, [900, 901], added, A.model.get_parametrization(2, 1, added)); G.add_elements_by_type(1, 2, [901], [corner, 900, 901])
        G.set_node(901, [2.0, 1, 2]); G.relocate_nodes(2, 1); @test place(901) ≈ [2, 1, 0] atol = 1e-12
        v = model_view((0, "", "ElementData", [901], [[2.0]])); cells() = G.get_elements_by_type(2, 1)[1]; tags = cells()
        mktempdir(directory -> @test data(written(v, joinpath(directory, "added.msh"))) == [[2]])
        @test accepted(ArgumentError, [(G.reorder_elements, (2, 1, zeros(Int, length(tags))))]) == [] && cells() == tags
        G.reorder_elements(2, 1, length(tags)-1:-1:0); @test cells() == reverse(tags)
        G.set_node(900, [3.0, 0, 0]); G.renumber_nodes([900], [1000]); G.affine_transform([1.0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0]); G.remove_elements(2, 1, [901])
        @test place(1000) == [4, 0, 0] && !(901 in elements())
    end
end

@testset "lists: files and size fields" begin
    session() do
        corners = [0.0, 2, 0, 0, 0, 3, 0, 0, 0]; point = list_view(("SP", [2.0, 3, 4, 7])); triangle = list_view(("ST", [corners; 1; 3; 4]))
        f = G.field.add("PostView"); size_at(p...) = Tessella.field_value(A._session_size_field_locked(A.CURRENT[]; raw=true), p...)
        G.field.set_number(f, "ViewTag", triangle); G.field.set_as_background_mesh(f)
        @test size_at(0.5, 0.75, 0.0) ≈ 2.25 atol = 1e-12
        # A tag is a whole number that fits one. Text is not stored, as in Gmsh.
        rejected(option) = (G.field.set_number(f, option, 1e100); accepted(ArgumentError, [(size_at, (0.5, 0.75, 0.0))]; kept=() -> nothing) == [])
        G.field.set_string(f, "ViewTag", "2.5"); @test G.field.get_number(f, "ViewTag") == triangle
        G.field.set_number(f, "ViewTag", triangle + 0.5); @test G.field.get_number(f, "ViewTag") == triangle
        @test_throws ArgumentError G.field.set_number(f, "ViewTag", NaN)
        @test rejected("ViewTag")
        G.field.set_number(f, "ViewTag", -1); G.field.set_number(f, "ViewIndex", 0); @test size_at(2.0, 3.0, 4.0) == 7
        @test rejected("ViewIndex")
        G.field.set_number(f, "ViewIndex", 1); @test size_at(0.5, 0.75, 0.0) ≈ 2.25 atol = 1e-12
        tetrahedron = list_view(("SS", [0.0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 2, 3, 4]))
        @test Tessella.field_value(A._post_view_field(A.SESSION_VIEWS[Int(tetrahedron)], 2), 0.1, 0.2, 0.3) ≈ 2.4 atol = 1e-12
        # The fields of a cross field have the layout of other lists: all x, all y, all z.
        mesh_model("cross", reshape(corners, 3, 3)', (2, 31, 1:3)); @test all(v -> V.get_list_data(v)[2][1][1:9] == corners, G.compute_cross_field())

        mktempdir() do directory
            path = joinpath(directory, "list.pos"); record() = only(only(P.read_pos(path)).elements)
            V.write(point, path); r = record(); @test r.kind == :point && vec(r.coords) == [2, 3, 4] && vec(r.values) == [7]
            V.write(triangle, path); r = record(); @test r.coords == reshape(corners, 3, 3)' && vec(r.values) == [1, 3, 4]
            V.write(point, path, true); @test length(P.read_pos(path)) == 2
            other = joinpath(directory, "list.med"); @test accepted(ArgumentError, [(V.write, (point, other))]) == [] && !ispath(other)
            @test occursin("\$ElementNodeData", read(written(point, joinpath(directory, "list.msh")), String))
            V.add_list_data(point, "ST", 1, [1.0, 2]); before = read(path)
            @test accepted(ArgumentError, [(V.write, (point, path))]) == [] && read(path) == before

            # One line end for each line, that of the platform, also when appended.
            v = list_view(("SP", [0.0, 0, 0, 1]); name="a"); nl = Sys.iswindows() ? "\r\n" : "\n"; expected = join(["View \"a\" {", "SP(0,0,0){1};", "};", ""], nl)
            @test read(written(v, path), String) == read(written(V.add_alias(v, true), joinpath(directory, "alias.pos")), String) == expected && read(written(v, path, true), String) == expected^2
            for name in ("list.txt", "list.csv")
                file = read(written(v, joinpath(directory, name)), String); @test !occursin("\r\r", file) && endswith(file, nl)
            end
        end
    end
end
end
