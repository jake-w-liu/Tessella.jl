# Plugins that pair elements, data types and steps of two views, and plugins that cut model data.
# Expected values are those of Gmsh 4.15.2 unless a comment says otherwise.
module PluginStepsChecks
using Test, Tessella
include("api_plugin_common.jl")

index(tag) = V.get_index(tag)
times(tag) = [(V.set_number(tag, "TimeStep", s); V.get_number(tag, "Time")) for s in 0:Int(V.get_number(tag, "NbTimeStep"))-1]
result(plugin, options...) = values_of(only(run_plugin(plugin, options...)))
# A list view of (type, (coordinates, values), ...) blocks.
several(name, blocks...) = list_view(((type, Float64[x for (c, v) in cells for x in [c; v]], length(cells)) for (type, cells...) in blocks)...; name)
# A model with one entity.
function mesh_of(name, dim, points, type, owners, connectivity)
    A.model.add(name); A.model.add_discrete_entity(dim, 1); G.add_nodes(dim, 1, 1:length(points)÷3, Float64.(points)); G.add_elements_by_type(1, type, owners, connectivity)
end
const TETS = [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1]
const PAIR = "Expression0" => "v0*1000+w0"

@testset "elements of two views that belong together" begin
    session() do
        # List data: in the order of the types SL, ST, SS, not in the order in which the types were added.
        tets = [0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1], [1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1]; tris = [0, 1, 0, 0, 0, 1, 5, 5, 5], [1, 0, 1, 0, 1, 1, 5, 5, 5]
        solid = "SS", (tets[1], 1:4), (tets[2], 12:15); planar = "ST", (tris[1], 1:3), (tris[2], [12, 14, 13]); a = several("scalar", solid, planar); swapped = several("swapped", planar, solid)
        vector = several("vector", ("VT", (tris[1], [1, 0, 0, 2, 0, 0, 3, 0, 0]), (tris[2], [12, 0, 0, 14, 0, 0, 13, 0, 0])), ("VS", (tets[1], [1, 0, 1, 2, 0, 1, 3, 0, 1, 4, 0, 1]), (tets[2], [12, 0, 1, 13, 0, 1, 14, 0, 1, 15, 0, 1])))
        paired = Dict("SS" => [1001, 2002, 3003, 4004, 12012, 13013, 14014, 15015], "ST" => [1001, 2002, 3003, 12012, 14014, 13013]); @test V.get_list_data(swapped) == V.get_list_data(a)
        for other in (vector, swapped)
            @test result("MathEval", "View" => index(a), "OtherView" => index(other), PAIR) == paired
            target = several("target", solid, planar); run_plugin("ModifyComponents", "View" => index(target), "OtherView" => index(other), PAIR); @test values_of(target) == paired
        end
        moved = several("moved", solid, planar); run_plugin("Warp", "View" => index(moved), "OtherView" => index(vector)); blocks = data(moved)
        @test blocks["SS"][[1:4; 17:20]] == [1, 3, 3, 4, 13, 13, 14, 16] && blocks["ST"][[1:3; 13:15]] == [1, 3, 3, 13, 14, 14]
        @test result("Scal2Vec", "ViewX" => index(a), "ViewY" => index(swapped))["VT"] == [1, 1, 0, 2, 2, 0, 3, 3, 0, 12, 12, 0, 14, 14, 0, 13, 13, 0]
        @test result("Scal2Tens", "View0" => index(a), "View1" => index(swapped))["TT"][[1:2; 10:11; 28:29]] == [1, 1, 2, 2, 12, 12]
        @test result("Summation", "View 0" => index(a), "View 1" => index(swapped)) == Dict("SS" => [2, 4, 6, 8, 24, 26, 28, 30], "ST" => [2, 4, 6, 24, 28, 26])

        # Model data: by element of the mesh, whatever part of it the other view covers and whatever its data belongs to.
        mesh_of("cells", 3, TETS, 4, [11, 12], [1, 2, 3, 4, 2, 3, 4, 5]); full = model_view((0, "cells", "ElementData", [11, 12], rows([1, 2]))); part = model_view((0, "cells", "ElementData", [12], rows([10])))
        @test result("Scal2Vec", "ViewX" => index(part), "ViewY" => index(full)) == Dict("VS" => repeat([10, 2, 0], 4))
        @test result("MathEval", "View" => index(part), "OtherView" => index(full), PAIR) == Dict("SS" => fill(10002, 4))
        # Gmsh fails here, where an element has no value.
        @test result("Summation", "View 0" => index(full), "View 1" => index(part)) == Dict("SS" => [1, 1, 1, 1, 12, 12, 12, 12])
        @test accepted("incompatible element structure", [(run_plugin, ("Scal2Vec", "ViewX" => index(full), "ViewY" => index(part)))]; kept=V.get_tags) == []
        mesh_of("sheet", 2, [0, 0, 0, 1, 0, 0, 1, 1, 0.2, 0, 1, 0], 2, [11, 12], [1, 2, 3, 1, 3, 4]); kinds = Dict("NodeData" => (1:4, rows(1:4)), "ElementData" => ([11, 12], rows(1:2)), "ElementNodeData" => ([11, 12], [[1.0, 2, 3], [4.0, 5, 6]]))
        for (target, source, expected) in (("NodeData", "ElementData", [[1001], [2001], [3001], [4002]]), ("NodeData", "ElementNodeData", [[1001], [2002], [3003], [4006]]), ("ElementNodeData", "ElementData", [[1001, 2001, 3001], [4002, 5002, 6002]]),
                ("ElementNodeData", "NodeData", [[1001, 2002, 3003], [4001, 5003, 6004]]), ("ElementData", "NodeData", [[1001002003], [2001003004]]))     # the last one once for each node
            v = model_view((0, "sheet", target, deepcopy(kinds[target])...)); w = model_view((0, "sheet", source, kinds[source]...)); run_plugin("ModifyComponents", "View" => index(v), "OtherView" => index(w), PAIR)
            @test Tessella.gmsh.view.getModelData(v, 0)[3] == expected || (target, source)
        end
        # On another mesh the second view is sampled; a group selects the elements of its entities.
        v = model_view((0, "sheet", "NodeData", kinds["NodeData"]...)); list_view(("ST", [0, 2, 0, 0, 0, 2, 0, 0, 0, 100, 100, 100])); w = V.get_tags()[end]
        @test result("MathEval", "View" => index(v), "OtherView" => index(w), "Expression0" => "w0")["ST"][[1, 2]] == [100, 100]
        A.model.add_discrete_entity(2, 2); G.add_elements_by_type(2, 2, [13], [1, 2, 4]); A.model.add_physical_group(2, [2]; tag=7); v = model_view((0, "sheet", "NodeData", 1:4, rows(1:4)))
        @test result("MathEval", "View" => index(v), "OtherView" => -1, "PhysicalGroup" => 7, "Expression0" => "v0") == Dict("ST" => [1, 2, 4])
    end
end

@testset "steps of two views that belong together" begin
    session() do
        # List data with fewer steps repeats its first.
        mesh_of("chain", 1, [0, 0, 0, 1, 0, 0], 1, [11], 1:2); stepped(steps, f) = (v = V.add("steps"); foreach(s -> V.add_model_data(v, s, "chain", "NodeData", 1:2, rows(f(s)), s + 0.5), steps); v); x = [0, 1, 0, 0, 0, 0]
        one_step = several("one", ("SL", (x, 1:2))); three = several("three", ("SL", (x, 10:10:60)))
        for (a, b) in ((one_step, three), (three, one_step))
            v = only(run_plugin("Summation", "View 0" => index(a), "View 1" => index(b))); @test values_of(v) == Dict("SL" => [11, 22, 30, 40, 50, 60]) && times(v) == 0:2
        end
        for (plugin, options...) in (("Scal2Vec", "ViewX" => index(three), "ViewY" => index(one_step)), ("Scal2Tens", "NumberOfComponents" => 3, "View0" => index(three), "View1" => index(one_step)))
            @test result(plugin, options...) == Dict("VL" => [10, 1, 0, 20, 2, 0, 30, 1, 0, 40, 2, 0, 50, 1, 0, 60, 2, 0])
        end
        # Steps pair by number.
        level(step) = [100step + 1, 100step + 2]; gap = stepped((0, 2), level); every = stepped(0:2, level)
        for (a, b) in ((gap, every), (every, gap))
            v = only(run_plugin("Summation", "View 0" => index(a), "View 1" => index(b))); @test values_of(v) == Dict("SL" => [2, 4, 101, 102, 402, 404]) && times(v) == [0.5, 1.5, 2.5]
        end
        v = only(run_plugin("Scal2Vec", "ViewX" => index(gap), "ViewY" => index(every))); @test values_of(v) == Dict("VL" => [1, 1, 0, 2, 2, 0, 201, 201, 0, 202, 202, 0]) && times(v) == [0.5, 2.5]
        @test result("MathEval", "View" => index(gap), "OtherView" => index(every), "OtherTimeStep" => -1, PAIR) == Dict("SL" => [1001, 2002, 201201, 202202])
        @test accepted("has no time step 1", [(run_plugin, ("Scal2Vec", "ViewX" => index(every), "ViewY" => index(gap)))]; kept=V.get_tags) == []

        # Sampled and integrated values keep their step and its time, also where one before is empty.
        gap = "View" => index(stepped((0, 2), s -> [s + 1, s + 2])); v = only(run_plugin("Integrate", gap)); @test data(v) == Dict("SP" => [0.5, 0, 0, 1.5, 0, 3.5]) && times(v) == [0.5, 0, 2.5]
        @test made("CutGrid", gap, "X0" => 0.5, "X1" => 1, "X2" => 0.5, "Y2" => 0, "NumPointsU" => 3, "NumPointsV" => 1) == Dict("SL" => [0.5, 0.75, 0, 0, 0, 0, 1.5, 1.75, 0, 0, 3.5, 3.75, 0.75, 1, 0, 0, 0, 0, 1.75, 2, 0, 0, 3.75, 4])
        # `v` runs first through the points of a parametric cut.
        @test made("CutParametric", gap, "X" => "u+v/4", "Y" => "0", "Z" => "0", "MaxU" => 0.5, "MaxV" => 1, "NumPointsU" => 2, "NumPointsV" => 3) == Dict("SP" => [c for p in (0, 0.125, 0.25, 0.5, 0.625, 0.75) for c in (p, 0, 0, 1 + p, 0, 3 + p)])
        @test near(made("HarmonicToTime", gap, "RealPart" => 0, "ImaginaryPart" => 2, "NumSteps" => 4), Dict("SL" => [0, 1, 0, 0, 0, 0, 1, 2, -3, -4, -1, -2, 3, 4]))
        @test [collect(keys(made("ExtractElements", gap, "TimeStep" => s))) for s in 0:2] == [["SL"], [], ["SL"]]
        @test accepted(ErrorException, [(run_plugin, ("HarmonicToTime", "ImaginaryPart" => 1)), (run_plugin, ("ExtractElements", "TimeStep" => 3))]; kept=V.get_tags) == []
        run_plugin("ModulusPhase", gap, "ImaginaryPart" => 2); v = V.get_tags()[gap[2]+1]; @test V.get_model_data(v, 0)[3] ≈ [sqrt(10), sqrt(20)] && V.get_model_data(v, 2)[3] ≈ [atan(3), atan(2)]
    end
end

@testset "sections by the values of a second view, of several meshes and steps" begin
    session() do
        cuts(plugin, options...) = [title(t) => data(t) for t in run_plugin(plugin, options...)]; same(found, expected) = first.(found) == first.(expected) && all(near(last(a), last(b)) for (a, b) in zip(found, expected)) || found
        tet = [0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]; f, g, none = 1:4, [0, 10, -5, 1], Dict{String,Vector{Float64}}(); list_view(("SS", [tet; f; 2f]); name="a"); list_view(("SS", [tet; g; g .+ 100])); list_view(("VS", [tet; [x for v in g for x in (v, 1, 2)]])); list_view(("SS", [tet; g; tet; g], 2))
        # The default plane is x = 0.01; the options of the subdivision are accepted.
        @test same(cuts("CutPlane", "View" => 0, "RecurLevel" => 0, "TargetError" => 0, "Visible" => 0), ["a_Levelset" => Dict("ST" => [0.01, 0.01, 0.01, 0, 0.99, 0, 0, 0, 0.99, 1.01, 2.99, 3.98, 2.02, 5.98, 7.96])])
        cut = [1, 0, 0, 0, 0.5, 0, 0, 0, 1 / 3]; section(type, v...) = ["a_Levelset_0" => Dict(type => [cut; v...]), "a_Levelset_1" => none]
        @test same(cuts("Isosurface", "View" => 0, "Value" => 2), section("ST", 2, 2, 2)); @test same(cuts("Isosurface", "OtherView" => 1), section("ST", 10, -2.5, 1 / 3)); @test same(cuts("Isosurface", "OtherTimeStep" => 1), section("ST", 110, 97.5, 100 + 1 / 3))
        @test same(cuts("Isosurface", "OtherView" => 2, "OtherTimeStep" => -1), section("VT", 10, 1, 2, -2.5, 1, 2, 1 / 3, 1, 2))
        @test accepted(ErrorException, [(run_plugin, ("Isosurface", "OtherView" => 3)), (run_plugin, ("Isosurface", "OtherView" => 1, "OtherTimeStep" => 5))]; kept=V.get_tags) == []

        # Each step is cut on its own mesh, in a view of its own that is named after the step.
        foreach(V.remove, V.get_tags()); set("Isosurface", "OtherView" => -1, "OtherTimeStep" => -1); values = rows([0, 1, 2, 3, 6])
        for (name, shift) in (("m1", 0), ("m2", 10)); mesh_of(name, 3, TETS .* (1 + shift / 10) .+ repeat([shift, 0, 0], 5), 4, [11, 12], [1, 2, 3, 4, 2, 3, 4, 5]); end
        model_view((0, "m1", "NodeData", 1:5, values), (1, "m2", "NodeData", 1:5, values); name="two"); model_view((0, "m1", "NodeData", 1:5, values), (2, "m1", "NodeData", 1:5, 2values); name="gap")
        @test same(cuts("CutPlane", "View" => 0, "A" => 1, "B" => 0, "C" => 0, "D" => -10.5), ["two_Levelset_0" => none,
            "two_Levelset_1" => Dict("ST" => [10.5, 10.5, 10.5, 0, 1.5, 0, 0, 0, 1.5, 0.25, 1.75, 2.5], "SQ" => [10.5, 10.5, 10.5, 10.5, 2, 0.5, 0, 1.5, 0.5, 2, 1.5, 0, 3, 3.75, 2.5, 1.75])])
        @test same(cuts("CutSphere", "View" => 0, "R" => 0.5), ["two_Levelset_0" => Dict("ST" => [0.25, 0, 0, 0, 0.25, 0, 0, 0, 0.25, 0.25, 0.5, 0.75]), "two_Levelset_1" => none])
        @test same(cuts("Isosurface", "View" => 0, "Value" => 1.5), ["two_Levelset_0" => Dict("ST" => [0.5, 0.75, 1, 0.5, 0, 0.1, 0, 0.25, 0.1, 1.5, 1.5, 1.5], "SQ" => [0, 0, 0.75, 0.5, 0.75, 0, 0, 0.5, 0, 0.5, 0.25, 0, 1.5, 1.5, 1.5, 1.5]),
            "two_Levelset_1" => Dict("ST" => [11, 11.5, 12, 1, 0, 0.2, 0, 0.5, 0.2, 1.5, 1.5, 1.5], "SQ" => [10, 10, 11.5, 11, 1.5, 0, 0, 1, 0, 1, 0.5, 0, 1.5, 1.5, 1.5, 1.5])])
        @test first.(cuts("Isosurface", "View" => 1, "Value" => 1.5)) == ["gap_Levelset_0", "gap_Levelset_2"]
        @test same(cuts("CutSphere", "View" => 1, "R" => 0.5), ["gap_Levelset" => Dict("ST" => [0.25, 0, 0, 0, 0.25, 0, 0, 0, 0.25, 0.25, 0.5, 0.75, 0.5, 1, 1.5])])
        # Skin and ExtractElements of model data.
        v = "View" => index(model_view((0, "m1", "NodeData", 1:5, values))); skin = made("Skin", v); @test collect(keys(skin)) == ["ST"] && sort([sum(e[10:12]) for e in eachcol(reshape(skin["ST"], 12, :))]) == [3, 4, 5, 9, 10, 11]
        @test made("ExtractElements", v, "MinVal" => 2, "MaxVal" => 10) == Dict("SS" => [1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 2, 3, 6])
    end
end

@testset "gradient, integral and section on a box, after its nodes move" begin
    session(("Mesh.MeshSizeMax", 0.25), ("Mesh.MeshSizeMin", 0.25)) do
        A.model.add("box"); A.model.occ.add_box(0, 0, 0, 1, 1, 1); A.model.occ.synchronize(); G.generate(3); n = nodes(); xs = [place(t)[1] for t in n]; v = "View" => index(model_view((0, "box", "NodeData", n, rows(xs))))
        # The gradient of x on a line or a triangle is the part of (1, 0, 0) along it.
        found = data(only(run_plugin("Gradient", v))); @test sort(collect(keys(found))) == ["VL", "VP", "VS", "VT"] && all(iszero, reshape(found["VP"], 6, :)[4:6, :]) && reshape(found["VS"], 24, :)[13:24, :] ≈ repeat([1, 0, 0], 4, length(found["VS"]) ÷ 24)
        for (type, count) in (("VL", 2), ("VT", 3))
            @test all(eachcol(reshape(found[type], 6count, :))) do e
                p = reshape(e[1:3count], count, 3); flat_x = maximum(p[:, 1]) - minimum(p[:, 1]) < 1e-12; along = count == 2 ? abs(p[2, 1] - p[1, 1]) > 1e-12 : !flat_x
                all(k -> isapprox(e[3count+3k-2:3count+3k], along ? [1, 0, 0] : [0, 0, 0]; atol=1e-10), 1:count)
            end
        end
        section() = made("CutPlane", v, "A" => 1, "B" => 0, "C" => 0, "D" => -0.31); integral() = made("Integrate", v, "Dimension" => 3)["SP"][end]
        @test all(((t, b),) -> (c = NODES[t[2]]; all(e -> all(≈(0.31), e[[1:c; 3c+1:4c]]), eachcol(reshape(b, 4c, :)))), section()) && integral() ≈ 0.5
        # Each run directly follows a change of the mesh.
        G.affine_transform(Float64[2, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0]); @test integral() ≈ 1
        G.affine_transform(Float64[1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 1, 0]); @test integral() ≈ 3
        inner = argmin(t -> abs(place(t)[1] - 0.31), G.get_nodes(3, 1)[1]); p = place(inner); before = section(); G.set_node(inner, p .+ [0.01, 0, 0], Float64[]); @test section() != before
        G.set_node(inner, p, Float64[]); @test section() == before
        # The elements of a view share their arrays.
        cells = length(elements()); used = bytes_of(run_plugin, "CutPlane"); @test cells > 500 && used < 3000cells
    end
end

@testset "a view in a file, whole cells of every type" begin
    session() do
        mktempdir() do directory
            path = joinpath(directory, "a.pos"); write(path, "View \"v\" { SS(0,1,0,0, 0,0,1,0, 0,0,0,1){0,1,1,1}; SS(0,0,0,-1, 0,1,0,0, 0,0,1,0){0,1,1,-1}; };"); A.merge(path)
            cut = made("Isosurface", "Value" => 0.67); @test sort(collect(keys(cut))) == ["SQ", "ST"] && all(≈(0.67), [cut["SQ"][13:16]; cut["ST"][10:12]])
        end
        # Two cells of different type sampled at three points; the middle one lies in neither.
        f(x, y, z) = 1 + x + 2y + 3z; record(xs, ys, zs) = Float64[xs; ys; zs; f.(xs, ys, zs)]
        list_view(("SH", record([0, 1, 1, 0, 0, 1, 1, 0], [0, 0, 1, 1, 0, 0, 1, 1], [0, 0, 0, 0, 1, 1, 1, 1])), ("SS", record([2, 3, 2, 2], [0, 0, 1, 0], [0, 0, 0, 1])))
        @test near(made("CutGrid", "X0" => 0.25, "Y0" => 0.25, "Z0" => 0.25, "X1" => 2.25, "Y1" => 0.25, "Z1" => 0.25, "X2" => 0.25, "Y2" => 0.25, "Z2" => 0.25, "NumPointsU" => 3, "NumPointsV" => 1, "ConnectPoints" => 0),
            Dict("SP" => [0.25, 0.25, 0.25, 2.5, 1.25, 0.25, 0.25, 0, 2.25, 0.25, 0.25, 4.5]))
    end
end
end
