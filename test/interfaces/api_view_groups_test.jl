module APIViewGroupsTest
# Views that share their data, views put together, and stored interpolations.
using Test, Tessella
include("api_view_common.jl")
const N = Tessella.gmsh.view

const CORNERS = [0.0, 1, 0, 0, 0, 1, 0, 0, 0]
const SQUARE = [0.0, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 7, 8, 9, 10]
st(values...) = [CORNERS; collect(Float64, values)]
triangle(name, values...) = list_view(("ST", st(values...)); name)
# The one view that is not in `old`.
added(old...) = only(setdiff(V.get_tags(), old))
last_error() = A.NATIVE_MSG_LAST_ERROR[]

@testset "an alias shares the data and keeps its own options" begin
    session() do
        v = list_view(("ST", [st(1, 2, 3); st(4, 5, 6)], 2); name="source"); data = V.get_list_data(v); alias = V.add_alias(v)
        @test alias != v && alias in V.get_tags() && V.get_index(alias) >= 0 && V.get_list_data(alias) == data && V.get_number(alias, "NbTimeStep") == 1
        V.add_list_data(alias, "SQ", 1, SQUARE)
        @test V.get_list_data(v) == ([data[1]; "SQ"], [data[2]; [SQUARE]])
        V.add_list_data(v, "SL", 1, [0.0, 1, 0, 0, 0, 0, 11, 12])          # Gmsh's order of types
        @test V.get_list_data(alias) == (["SL", "ST", "SQ"], [[[0, 1, 0, 0, 0, 0, 11, 12]]; data[2]; [SQUARE]])
        V.add_list_data_string(alias, "ST", ["e0", "e1"], [0.0, 0, 0, 1, 1, 0])
        @test V.get_list_data_strings(v, 2, -1, true) == (["ST"], ["e0", "e1"], [0, 0, 0, 1, 1, 0])

        @test V.get_string(alias, "Name") == "source"
        V.set_string(alias, "Name", "renamed"); V.set_number(alias, "Scale", 2.5); V.set_number(v, "InterpolationScheme", 1.0)
        @test V.get_string(v, "Name") == "renamed" && V.get_number(v, "Scale") == 0
        @test V.get_number(V.add_alias(v, true), "InterpolationScheme") == 1 && V.get_number(V.add_alias(v, false), "InterpolationScheme") == 0
        used = V.add("used"); @test V.get_list_data(used) == ([], []) && V.add_alias(v, false, 777) == 777 && V.add_alias(v, false, used) == used
        @test V.get_list_data(used)[1] == ["SL", "ST", "SQ"]
        second = V.add_alias(alias); V.add_list_data(second, "SP", 1, [0.0, 0, 0, 42])
        @test V.get_list_data(v)[1] == ["SP", "SL", "ST", "SQ"]
        for (message, args) in (("unknown view tag", (99999,)), ("tag must be", (v, false, "x")), ("copyOptions must be true or false", (v, "yes")))
            @test accepted(message, Any[(V.add_alias, args)]) == []
        end
        V.remove(v); data = V.get_list_data(alias)
        @test !(v in V.get_tags()) && data[1] == ["SP", "SL", "ST", "SQ"] && V.get_list_data(second) == data
        V.add_list_data(alias, "SP", 2, [0.0, 0, 0, 1, 1, 0, 0, 2])
        @test V.get_list_data(second) == (data[1], [[[0, 0, 0, 1, 1, 0, 0, 2]]; data[2][2:end]])

        n = mesh_model("m", line(0, 1), (1, 77, 1:2)); v = model_view((0, "m", "NodeData", n, rows([5, 6]))); alias = V.add_alias(v)
        @test V.get_model_data(alias, 0)[1:3] == (["NodeData"], n, [5, 6])
        V.add_model_data(alias, 2, "m", "NodeData", n[1:1], [[9.0]])
        @test V.get_number(v, "NbTimeStep") == V.get_number(alias, "NbTimeStep") == 3 && V.get_model_data(v, 2)[3] == [9]
        V.set_number(alias, "TimeStep", 2); @test (V.get_number(alias, "TimeStep"), V.get_number(v, "TimeStep")) == (2, 0)
    end
end

@testset "elements of several views in one" begin
    session() do
        first_one = triangle("first", 1, 2, 3); second = list_view(("ST", st(4, 5, 6)), ("SQ", SQUARE); name="second")
        V.combine("elements", "all"); v = only(V.get_tags())
        @test V.get_string(v, "Name") == "all_Combine" && V.get_list_data(v) == (["ST", "SQ"], [[st(1, 2, 3); st(4, 5, 6)], SQUARE]) && V.get_number(v, "NbTimeStep") == 1
        A.clear(); a, b, other = triangle("group", 1), triangle("group", 2), triangle("other", 3); V.combine("elements", "name"); v = added(other)
        @test V.get_tags() == sort([other, v]) && V.get_string(v, "Name") == "group_Combine" && V.get_list_data(v)[2] == [[st(1); st(2)]]
        A.clear(); a, b, hidden = triangle("a", 4), triangle("b", 5), triangle("hidden", 6); V.set_number(hidden, "Visible", 0); V.combine("elements", "visible"); v = added(hidden)
        @test V.get_tags() == sort([hidden, v]) && V.get_string(v, "Name") == "visible_Combine" && V.get_list_data(v)[2] == [[st(4); st(5)]]
        A.clear(); a, b = triangle("a", 6), triangle("b", 7); V.set_number(a, "Scale", 3.25); V.combine("elements", "all", false, true)
        @test V.get_tags()[1:2] == [a, b] && V.get_number(added(a, b), "Scale") == 3.25
        V.remove(b); tags = V.get_tags(); V.combine("elements", "name"); @test V.get_tags() == tags     # groups of one
        for (message, args) in (("what must be", ("bogus", "all")), ("how must be", ("elements", "bogus")), ("remove must be true or false", ("elements", "all", "yes")))
            @test accepted(message, Any[(V.combine, args)]) == []
        end
    end
end

@testset "steps of several views in one" begin
    session() do
        triangle("a", 1, 2, 3); triangle("b", 4, 5, 6, 7, 8, 9); V.combine("steps", "all"); v = only(V.get_tags())
        @test V.get_list_data(v) == (["ST"], [st(1:9...)]) && V.get_number(v, "NbTimeStep") == 3
        # The first view gives the number of elements; one with another number adds nothing.
        A.clear(); triangle("b", 5, 5, 5); triangle("c", 9, 9, 9); list_view(("ST", [st(0, 0, 0); st(1, 1, 1)], 2)); V.combine("steps", "all"); v = only(V.get_tags())
        @test V.get_list_data(v) == (["ST"], [st(5, 5, 5, 9, 9, 9)]) && V.get_number(v, "NbTimeStep") == 2
        mktempdir() do directory
            times(v) = [(N.option.setNumber(v, "TimeStep", s); N.option.getNumber(v, "Time")) for s in 0:Int(N.option.getNumber(v, "NbTimeStep"))-1]
            # Views of a file put together: times, strings of the elements and lines of the new file.
            for (blocks, expected, lines) in (
                    # Gmsh still lists the time of the second view, which has another number of points and adds no step.
                    (("TIME{1,2}; SP(0,0,0){1,2};", "TIME{3}; SP(0,0,0){5}; SP(1,0,0){6};", "TIME{4}; SP(0,0,0){7};"), [1, 2, 4], ("TIME{1,2,4};", "SP(0,0,0){1,2,7};")),
                    (("TIME{1}; SP(0,0,0){1}; SL(0,0,0,1,0,0){1,2};", "TIME{2}; SP(0,0,0){3};", "TIME{2}; SL(0,0,0,1,0,0){4,5};"), [1, 2], ("SL(0,0,0,1,0,0){1,2,4,5};",)),
                    (("TIME{1}; SP(0,0,0){1}; SL(0,0,0,1,0,0){1,2};", "TIME{2}; SP(0,0,0){3};"), [1], ("SP(0,0,0){1};",)),
                    (("TIME{4}; SP(0,0,0){1};", "TIME{5}; SL(0,0,0,1,0,0){1,2};"), [4], ()),
                    # Equal times are those of views without a time.
                    (("TIME{2.5}; SP(0,0,0){1};", "TIME{2.5}; SP(0,0,0){2};"), [0, 1], ()),
                    (("SP(0,0,0){1}; T2(10,20,0){\"x\"}; T3(1,2,3,0){\"u\"};", "SP(0,0,0){2}; T2(10,20,0){\"y\"}; T3(1,2,3,0){\"v\"};"), [0, 1], ("T2(10,20,0){\"x\",\"y\"};", "T3(1,2,3,0){\"u\",\"v\"};")),
                    (("T2(10,20,0){\"x\"};", "T2(10,20,0){\"y\"};"), [0, 1], ("TIME{0,1};",)))
                A.clear()
                for (i, block) in enumerate(blocks)
                    path = joinpath(directory, "$i.pos"); write(path, "View \"$i\" { $block };\n"); A.merge(path)
                end
                V.combine("steps", "all"); v = only(V.get_tags()); path = joinpath(directory, "out.pos"); V.write(v, path)
                @test times(v) == expected && all(occursin(text(path)), lines)
                blocks[1][1:3] == "SP(" && @test N.getListDataStrings(v, 2)[2] == ["x", "y"]
            end
            # Views made by calls give the times that they show.
            A.clear(); list_view(("SP", [0.0, 0, 0, 1, 2])); list_view(("SP", [0.0, 0, 0, 3, 4])); V.combine("steps", "all"); @test times(only(V.get_tags())) == [0, 1, 0, 1]
        end
    end
end

@testset "views that do not go together stay" begin
    session() do
        kept(what, message) = (tags = V.get_tags(); V.combine(what, "all"); V.get_tags() == tags && occursin(message, last_error()))
        triangle("one step", 1, 2, 3); triangle("two steps", 1:6...); @test kept("elements", "different number of time steps")
        A.clear(); n = mesh_model("m", line(0, 1), (1, 11, 1:2)); element(step, x) = (step, "m", "ElementData", [11], [[x]])
        model_view(element(0, 1.5)); v = triangle("list", 1, 2, 3); @test kept("elements", "hybrid list/mesh-based datasets")
        V.remove(v); model_view(element(3, 2.5)); @test kept("elements", "not implemented for this type of data")
        V.combine("steps", "all"); v = only(V.get_tags())
        @test V.get_number(v, "NbTimeStep") == 2 && [V.get_model_data(v, s)[3] for s in 0:1] == [[1.5], [2.5]] && V.get_string(v, "Name") == "all_Combine"
        # A tag of a node is none of an element; Gmsh would read it as one.
        model_view((0, "m", "NodeData", n, rows([1, 2]))); @test kept("steps", "different types of model data")
        @test accepted(ErrorException, [(N.combine, ("steps", "all")), (N.combine, ("elements", "all"))]) == []
        A.option("General.AbortOnError", 0)
        try
            @test N.combine("elements", "all") === nothing
        finally
            A.option("General.AbortOnError", 2)
        end
    end
end

@testset "interpolation matrices" begin
    session() do
        v = V.add("interpolation"); set(args...) = V.set_interpolation_matrices(args...); stored(v) = A.SESSION_VIEWS[v].interp
        set(v, "Triangle", 3, Float64[i + j for i in 0:2 for j in 0:2], [0.0, 0, 0, 1, 0, 0, 0, 1, 0]); set(v, "Line", 2, ones(4), zeros(6), 2, ones(4), zeros(6))
        @test stored(v)[3] == [[0.0 1 2; 1 2 3; 2 3 4], [0.0 0 0; 1 0 0; 0 1 0]] && length(stored(v)[2]) == 4
        set(v, "Triangle", 2, ones(4), zeros(6)); @test size(stored(v)[3][1]) == (2, 2)
        set(v, "Triangle", -1, Float64[], Float64[]); alias = V.add_alias(v); set(alias, "Prism", 1, ones(1), zeros(3))
        @test sort(collect(keys(stored(v)))) == [2, 7] && isempty(stored(alias))
        for (message, args) in (("unknown view tag", (99999, "Line", 2, ones(4), zeros(6))), ("Unknown element family type", (v, "Circle", 2, ones(4), zeros(6))),
                ("Wrong number of coefficients", (v, "Line", 2, ones(5), zeros(6))), ("Wrong number of exponents", (v, "Line", 2, ones(4), zeros(5))),
                ("Wrong number of coefficients", (v, "Line", 2, ones(4), zeros(6), 2, ones(5), zeros(6))), ("dGeo must be", (v, "Line", 2, ones(4), zeros(6), 1.5, ones(1), zeros(3))))
            @test accepted(message, Any[(set, args)]) == []
        end
    end
end
end
