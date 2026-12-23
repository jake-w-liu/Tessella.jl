module APIViewDataTest
# Tags, steps, times and stored data of views.
using Test, Tessella
include("api_view_common.jl")
const P = Tessella.Post

meta(v) = Tuple(V.get_number(v, key) for key in ("NbTimeStep", "TimeStep", "Time"))
geometry() = (A.model.list(), A.model.get_current(), A.model.get_entities(), G.get_nodes(), G.get_elements(), V.get_tags())
held(v, step) = (meta(v), geometry(), step === nothing ? V.get_list_data(v) : V.get_model_data(v, step))
# Sets one number after another and returns the settings after which `meta` is not the expected one.
wrong_meta(v, table) = [t for t in table if (V.set_number(v, t[1], t[2]); meta(v) != t[3])]
point_model() = (A.model.add("point"); A.model.add_discrete_entity(0, 17); G.add_nodes(0, 17, [501], [2.0, 3, 4]); G.add_elements_by_type(17, 15, [701], [501]))
node_data(v, step, x, time) = V.add_model_data(v, step, "point", "NodeData", [501], [[x]], time)
saved(v, directory, name) = (path = joinpath(directory, name); V.write(v, path); path)

# Gmsh's counter starts at 1 in a new process and at 0 after finalize or clear.
@testset "tags follow Gmsh's counter" begin
    session(() -> nothing)
    session() do
        @test [V.add("a"), V.add("b"), V.add("c")] == 0:2
        A.clear(); @test [V.add("d"), V.add("e")] == 0:1
    end
    session(() -> @test V.add("f") == 0)
end

@testset "steps and times of lists" begin
    session() do
        mktempdir() do directory
            path = joinpath(directory, "times.pos")
            write(path, "View \"physical\" {TIME{0.25,1.5,4};SP(0,0,0){10,20,30};};\nView \"unordered\" {TIME{4,0.25,1.5};SP(0,0,0){10,20,30};};\n" *
                "View \"duplicate\" {TIME{0.25,1.5,1.5};SP(0,0,0){10,20,30};};\nView \"negative\" {TIME{-4,-1,0.5};SP(0,0,0){10,20,30};};\n")
            A.merge(path); v, unordered, duplicate, negative = V.get_tags(); original = V.get_list_data(v)
            @test meta(v) == (3, 0, 0)
            @test wrong_meta(v, [("TimeStep", 1.7, (3, 1, 1.5)), ("TimeStep", -2, (3, 2, 4)), ("TimeStep", 9, (3, 0, 0.25)), ("TimeStep", -0.5, (3, 0, 0.25)),
                ("Time", 0.875, (3, 0, 0.25)), ("Time", 2.75, (3, 1, 1.5)), ("Time", 4, (3, 2, 4)), ("Time", -1, (3, 2, 4)), ("NbTimeStep", 99, (3, 2, 4))]) == []
            @test V.get_list_data(v) == original
            # The number of steps is that of the shortest record of the last type.
            V.add_list_data(v, "SP", 1, [0.0, 0, 0, 100, 200])
            @test meta(v) == (2, 2, 4) && wrong_meta(v, [("Time", 4, (2, 1, 1.5))]) == []
            V.add_list_data(v, "SP", 1, [0.0, 0, 0, 10, 20, 30, 40, 50])
            @test only(P.read_pos(saved(v, directory, "expanded.pos"))).time == [0.25, 1.5, 4, 3, 4]
            @test wrong_meta(v, [("TimeStep", 4, (5, 4, 4))]) == []
            V.add_list_data(v, "SL", 1, [0.0, 1, 0, 0, 0, 0, 1, 2, 3, 4, 5, 6, 7, 8])
            @test meta(v) == (4, 4, 4)
            V.add_list_data(v, "SP", 0, Float64[]); V.add_list_data(v, "SL", 0, Float64[])
            @test wrong_meta(v, [("TimeStep", -1, (4, 3, 3))]) == []
            @test wrong_meta(unordered, [("Time", 0.875, (3, 1, 0.25))]) == [] && wrong_meta(duplicate, [("Time", 1.5, (3, 1, 1.5))]) == []
            @test wrong_meta(negative, [("TimeStep", 1, (3, 1, -1)), ("Time", -1, (3, 1, -1)), ("Time", 0, (3, 2, 0.5))]) == []
            empty = V.add("empty")
            @test meta(empty) == (0, 0, 0) && wrong_meta(empty, [("TimeStep", -2, (0, -1, 0))]) == []
        end
    end
end

@testset "steps of model data, some missing" begin
    session() do
        point_model(); v = V.add("sparse"); before = geometry(); gap = (["NodeData"], UInt64[], Float64[])
        node_data(v, 3, 30.0, 7.5)
        @test meta(v) == (4, 0, 0) && V.get_model_data(v, 1) == gap && wrong_meta(v, [("TimeStep", 3, (4, 3, 7.5))]) == []
        # The time of a step is the first one given.
        node_data(v, 3, 31.0, 9.25); @test meta(v) == (4, 3, 7.5) && V.get_model_data(v, 3)[3] == [31]
        node_data(v, 0, 10.0, 0.25); @test wrong_meta(v, [("Time", 0, (4, 1, 0)), ("TimeStep", -1, (4, 3, 9.25))]) == []
        # Data of another kind takes the place of all steps.
        V.add_model_data(v, 2, "point", "ElementData", [701], [[42.0]], 4.0)
        @test meta(v) == (3, 3, 9.25) && V.get_model_data(v, 2) == (["ElementData"], [701], [42]) && V.get_model_data(v, 1) == (["ElementData"], [], [])
        @test accepted(ArgumentError, [(V.get_model_data, (v, 3))]) == [] && wrong_meta(v, [("TimeStep", 1, (3, 1, 0))]) == []
        node_data(v, 1_000_000, 99.0, 9.0)
        @test wrong_meta(v, [("Time", 0, (1_000_001, 0, 0)), ("TimeStep", -1, (1_000_001, 1_000_000, 9))]) == []
        kept = held(v, 1_000_000)
        @test accepted(ArgumentError, [(node_data, (v, typemax(Int), 1.0, 1.0))]) == [] && held(v, 1_000_000) == kept && geometry() == before
    end
end

@testset "lists and model data take each other's place" begin
    session() do
        mktempdir() do directory
            point_model(); other = V.add("other"); node_data(other, 0, 99.0, 0.25); v = V.add("transition"); before = geometry()
            V.set_string(v, "Name", "actual name"); V.set_number(v, "Visible", 0)
            given = [0.0, 0, 0, 10, 20]; V.add_list_data(v, "SP", 1, given); given[end] = 999
            @test V.get_list_data(v) == (["SP"], [[0, 0, 0, 10, 20]]) && wrong_meta(v, [("TimeStep", 1, (2, 1, 1))]) == []
            node_data(v, 3, 30.0, 7.5)
            @test meta(v) == (4, 1, 1) && V.get_model_data(v, 3) == (["NodeData"], [501], [30]) && V.get_model_data(v, 1) == (["NodeData"], [], [])
            @test accepted(ArgumentError, [(V.get_list_data, (v,))]) == []
            for binary in (0, 1)
                A.option("PostProcessing.Binary", binary)
                mesh = Tessella.read_mixed_msh(saved(v, directory, "model$binary.msh")); section = only(mesh.data_sections)
                @test mesh.coords == [2.0; 3; 4;;] && mesh.entity_data.node_entities == [(0, 17)] && mesh.entity_data.external_node_tags == [501]
                @test (section.name, section.reals, section.header[1], section.values) == ("NodeData", [7.5], 3, [30])
            end
            V.set_number(v, "TimeStep", 3); V.add_list_data(v, "SP", 1, [0.0, 0, 0, 40, 50])
            @test meta(v) == (2, 3, 7.5) && V.get_list_data(v) == (["SP"], [[0, 0, 0, 40, 50]]) && (V.get_string(v, "Name"), V.get_number(v, "Visible")) == ("actual name", 0)
            @test accepted(ArgumentError, [(V.get_model_data, (v, 3))]) == []
            A.option("PostProcessing.Binary", 0); view = only(P.read_pos(saved(v, directory, "replaced.pos")))
            @test view.name == "actual name" && view.time == [0, 1] && only(view.elements).values == reshape([40.0, 50.0], 1, 1, 2)
            table = [parse.(Float64, split(l, ',')) for l in readlines(saved(v, directory, "replaced.csv"))]
            @test first.(table) == [0, 1] && last.(table) == [40, 50]
            V.get_list_data(v)[2][1][end] = 999
            @test V.get_list_data(v)[2][1][end] == 50 && wrong_meta(v, [("TimeStep", 1, (2, 1, 1))]) == []
            @test geometry() == before && V.get_model_data(other, 0) == (["NodeData"], [501], [99])

            # The times of a file last as long as its list.
            path = joinpath(directory, "physical.pos"); write(path, "View \"physical\" {TIME{0.25,1.5};SP(0,0,0){10,20};};\n")
            A.merge(path); v = last(V.get_tags()); V.set_number(v, "TimeStep", 1)
            V.add_model_data(v, 0, "point", "ElementData", [701], [[42.0]], 4.0)
            @test meta(v) == (1, 1, 1.5) && V.get_model_data(v, 0) == (["ElementData"], [701], [42])
            V.add_list_data(v, "SP", 1, [0.0, 0, 0, 40, 50])
            @test only(P.read_pos(saved(v, directory, "reset.pos"))).time == [0, 1]
            node_data(v, 3, 30.0, 7.5); V.set_number(v, "TimeStep", 3); V.add_list_data(v, "SP", 0, Float64[])
            @test meta(v) == (0, 3, 7.5) && all(isempty, V.get_list_data(v)[2]) && accepted(ArgumentError, [(V.get_model_data, (v, 3))]) == []
        end
    end
end

@testset "what is refused changes nothing" begin
    session() do
        point_model(); v = V.add("atomic"); V.add_list_data(v, "SP", 1, [0.0, 0, 0, 10, 20]); V.set_number(v, "TimeStep", 1)
        @test accepted(ArgumentError, [(V.set_number, (v, "Time", NaN)), (V.set_number, (v, "TimeStep", 2.0^31)),
            (V.add_model_data, (v, 0, "missing", "NodeData", [501], [[1.0]], 0.0))]; kept=() -> held(v, nothing)) == []
        node_data(v, 3, 30.0, 7.5); V.set_number(v, "TimeStep", 3)
        @test accepted(ArgumentError, [(V.add_list_data, (v, "XX", 1, [0.0, 0, 0, 1])), (V.add_list_data, (v, "ST2", 1, zeros(12))),
            (V.add_list_data, (v, "SP", 1, [0.0, 0, 0])), (V.add_list_data, (v, "SP", 1, [0.0, 0, 0, NaN]))]; kept=() -> held(v, 3)) == []
    end
end

@testset "strings, options, colors and homogeneous data" begin
    session() do
        v = V.add("labels"); labels = ["elem A", "elem B", "elem C"]; anchors = [0.0, 0, 0, 0.5, 0.5, 0, 1, 1, 0]
        V.add_list_data_string(v, "ST", labels, anchors); V.add_list_data_string(v, "SQ", ["q1"], zeros(3))
        @test wrong([(V.get_list_data_strings, (v, 3), (["ST"], labels)); (V.get_list_data_strings, (v, 3, -1, true), (["ST"], labels, anchors)); (V.get_list_data_strings, (v, 1), (["SQ"], ["q1"]))]) == []
        for (message, call) in (("only strings", (V.add_list_data_string, (v, "ST", [1, 2], zeros(3)))), ("3 coordinates", (V.add_list_data_string, (v, "ST", ["x"], zeros(2)))),
                ("numEle", (V.add_list_data_string, (v, "ST", ["x", "y"], zeros(6), 1))), ("no string list data", (V.get_list_data_strings, (v, 7))),
                ("unknown view tag", (V.get_list_data_strings, (99999, 1))), ("unknown view tag", (V.set_color, (99999, "C", 0, 0, 0))))
            @test accepted(message, Any[call]) == []
        end
        a, b = V.add("source"), V.add("target")
        V.set_number(a, "Scale", 2.5); V.set_string(a, "Format", "binary"); V.set_color(a, "Color.Ambient", 10, 20, 30, 40); V.set_color(a, "Color.Points", 1, 2, 3); V.copy_options(a, b)
        @test V.get_number(b, "Scale") == 2.5 && (V.get_string(b, "Format"), V.get_string(b, "Name")) == ("binary", "target")
        @test V.get_color(b, "Color.Ambient") == (10, 20, 30, 40) && V.get_color(b, "Color.Points") == (1, 2, 3, 255) && V.get_color(b, "Color.Missing") == (0, 0, 0, 0)
        @test accepted(ArgumentError, [(V.set_color, (a, "C", -1, 0, 0)), (V.set_color, (a, "C", 0, 0, 256))]) == []
        V.set_visibility_per_window(b, 0.0, 2)
        @test V.get_number(b, "VisibilityPerWindow:2") == V.get_number(b, "VisibilityPerWindow:0") == 0
        mesh_model("line", line(0, 1), (1, 1, 1:2)); v = V.add("scalars"); V.add_homogeneous_model_data(v, 0, "line", "ElementData", [1], [1.5])
        @test V.get_homogeneous_model_data(v, 0, "line")[1:3] == (["ElementData"], [1], [1.5])
        @test accepted("Unknown model", [(V.get_homogeneous_model_data, (v, 0, "no such model"))]) == []
    end
end
end
