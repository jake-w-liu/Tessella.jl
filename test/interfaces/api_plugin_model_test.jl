# Plugins on data of a mesh: sampling, moved nodes, averages, elements of higher order.
module PluginModelDataChecks
using Test, Tessella
include("api_plugin_common.jl")
const E = Tessella.Elements

at(x, y, z) = ("X" => x, "Y" => y, "Z" => z)
index(tag) = "View" => V.get_index(tag)
# Two triangles; the nodes 11, 21, 31, 41 lie at the corners of a square beside the origin.
sheet(name="sheet", scale=1.0; x=1.0) = mesh_model(name, scale .* [x x+1 x x+1; 0 0 1 1; 0 0 0 0], (2, 77, [1, 2, 3]), (2, 88, [2, 4, 3]))
flat(v...) = collect(Float64, v)
stored(tag, steps=0:0) = [V.get_model_data(tag, s) for s in steps]
data_of(kind, values) = kind == "NodeData" ? ([11, 21, 31, 41], rows(values[1])) : ([77, 88], values[kind == "ElementData" ? 2 : 3])
places() = reduce(vcat, place.([11, 21, 31, 41]))

@testset "Probe in every type of element" begin
    session() do
        for (type, points, p, f) in [
                (1, [0.0 1; 0 0; 0 0], (0.25, 0, 0), p -> 1 + 2p[1]), (3, [0.0 1 1 0; 0 0 1 1; 0 0 0 0], (0.25, 0.5, 0), p -> 1 + 2p[1] + 3p[2] + 4p[1] * p[2]),
                (5, [0.0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1], (0.25, 0.5, 0.25), p -> 1 + 2p[1] + 3p[2] + 4p[3] + 5p[1] * p[2] + 6p[1] * p[3] + 7p[2] * p[3] + 8prod(p)),
                (6, [0.0 1 0 0 1 0; 0 0 1 0 0 1; 0 0 0 1 1 1], (0.2, 0.3, 0.4), p -> 1 + 2p[1] + 3p[2] + 4p[3] + 5p[1] * p[3] + 6p[2] * p[3]),
                (7, [-1.0 1 1 -1 0; -1 -1 1 1 0; 0 0 0 0 1], (0.1, 0.2, 0.25), p -> 1 + 2p[1] + 3p[2] + 4p[3]),
                # A parabola, off the straight line between its ends.
                (8, [0.0 1 0.5; 0 0 0.5; 0 0 0], (0.25, 0.375, 0), p -> 1 + p[1]^2)]
            A.clear(); n = size(points, 2); tags = mesh_model("one", points, (type, 77, 1:n)); values = Float64.(f.(eachcol(points)))
            for (kind, owners, given, expected) in (("NodeData", tags, rows(values), f(p)), ("ElementNodeData", [77], [values], f(p)), ("ElementData", [1], [[42.0]], 0))
                @test near(made("Probe", index(model_view((0, "one", kind, owners, given))), at(p...)...), Dict("SP" => flat(p..., expected)))
            end
        end
    end
end

@testset "steps on two meshes, elements of one dimension" begin
    session() do
        ring(h) = [0 h h 0; 0 0 h h; 0 0 0 0]
        n = mesh_model("small", ring(1.0), (3, 77, 1:4)); mesh_model("large", ring(2.0), (3, 77, 1:4))
        v = model_view((0, "small", "NodeData", n, rows([1, 3, 10, 4])), (1, "large", "NodeData", n, rows([10, 14, 20, 16]))); alias = V.add_alias(v); V.remove(v)
        @test near(made("Probe", index(alias), at(0.25, 0.5, 0)...), Dict("SP" => [0.25, 0.5, 0, 3.5, 14])) && isempty(made("Probe", at(4, 4, 0)...))
        two = model_view((0, "small", "NodeData", n, fill([1.0, 2.0], 4))); @test accepted(ArgumentError, [(run_plugin, ("Probe", index(two), at(0.25, 0.5, 0)...))]; kept=V.get_tags) == []
        n = mesh_model("mixed", [0.0 1 0 0; 0 0 1 0; 0 0 0 1], (2, 66, 1:3), (4, 77, 1:4)); other = model_view((0, "mixed", "ElementData", [66, 77], [[2.0], [10.0]]))
        nodal, unknown = model_view((0, "mixed", "NodeData", n, rows([1, 1, 1, 1]))), model_view((0, "mixed", "ElementData", [1], [[42.0]])); mesh_model("foreign", ring(1.0), (3, 77, 1:4))
        inside = list_view(("ST", [0.2, 0.4, 0.2, 0.2, 0.2, 0.4, 0, 0, 0, 1, 1, 1]))
        @test values_of(only(run_plugin("MathEval", index(inside), "OtherView" => V.get_index(other), "Dimension" => 2, "Expression0" => "w0"))) == Dict("ST" => [2, 2, 2])
        for (view, dim, total) in ((unknown, -1, 0), (other, 2, 1), (nodal, 2, 0.5), (nodal, 3, 1 / 6))
            @test only(values_of(only(run_plugin("Integrate", index(view), "Dimension" => dim))))[2] ≈ [total] atol = 1e-14
        end
    end
end

@testset "sampling far from the origin and in any size" begin
    session() do
        half(type) = (c = Float64.(E.lagrange_nodes(type)); type == 6 || (c[1:2, :] .= (c[1:2, :] .+ 1) ./ 2); type in (5, 6) && (c[3, :] .= (c[3, :] .+ 1) ./ 2); c)
        cells = (("SQ", [0.0 1 1 0; 0 0 1 1; 0 0 0 0]), ("SH", half(5)), ("SI", half(6)), ("SY", half(7)))
        sample(v, p) = made("CutGrid", index(v), "NumPointsU" => 1, "NumPointsV" => 1, "ConnectPoints" => 0, "X0" => p[1], "Y0" => p[2], "Z0" => p[3])["SP"]
        for (type, cell) in cells, (scale, x) in ((1.0, 0.0), (1.0, 1e12), (1e-150, 0.0), (1e150, 0.0))
            c = cell .* scale; c[1:2, :] .+= x; v = list_view((type, [vec(c'); vec([1 2 3] * cell)])); z = type == "SQ" ? 0 : 0.25
            p = [x + 0.25scale, x + 0.25scale, z * scale]; found = sample(v, p); @test found[1:3] == p && isapprox(found[4], 0.75 + 3z; atol=2e-13)
            @test sample(v, [x + 3scale, p[2], p[3]])[4] == 0
        end
        # The cell far away is found for another view as well.
        far = list_view(("SQ", [1e12 .+ [0, 1, 1, 0, 0, 0, 1, 1]; zeros(4); 0; 1; 3; 2])); point = list_view(("SP", [1e12 + 0.25, 1e12 + 0.25, 0, 0]))
        @test near(made("MathEval", index(point), "OtherView" => V.get_index(far), "ForceInterpolation" => 1, "Expression0" => "w0"), Dict("SP" => [1e12 + 0.25, 1e12 + 0.25, 0, 0.75]))
        @test isapprox(sample(list_view(("SQ", [0, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0.2, 0, 0, 1, 3.6, 2])), [0.25, 0.25, 0.0125])[4], 0.7875; atol=2e-13)
        # dx/dt = 1 + x: one step of the Runge-Kutta method multiplies 1 + x by a known number.
        x = 1e9; flow = list_view(("VQ", [x .+ [0, 1, 1, 0, 0, 0, 1, 1]; zeros(4); 1; 0; 0; 2; 0; 0; 2; 0; 0; 1; 0; 0])); growth = sum(0.1^k / factorial(k) for k in 0:4)
        path = made("StreamLines", index(flow), "NumPointsU" => 1, "NumPointsV" => 1, "X0" => x + 0.25, "Y0" => x + 0.25, "Z0" => 0, "DT" => 0.1, "MaxIter" => 3)
        @test path["VP"][4:3:10] ≈ [1.25 * (growth^k - 1) for k in 1:3] atol = 2e-6
    end
end

# ------------------------------------------------------------------ moved nodes
@testset "Transform, SphericalRaise and Warp move the mesh" begin
    session(("Mesh.Renumber", 0)) do
        kinds = ("NodeData", "ElementData", "ElementNodeData"); radial(p, d) = p .* (1 + d / hypot(p...)); corners = [[1.0, 0, 0], [2.0, 0, 0], [1.0, 1, 0], [2.0, 1, 0]]
        for kind in kinds, steps in (1, 2)
            A.clear(); sheet(); tags, given = data_of(kind, ([1, 2, 3, 4], [[1.0], [2.0]], [[1.0, 2, 3], [4.0, 5, 6]]))
            v = model_view(((s, "sheet", kind, tags, given) for s in 0:steps-1)...); kept, cells = stored(v, 0:steps-1), G.get_elements(); A.model.add("foreign")
            run_plugin("Transform", index(v), "Tx" => 0.5, "SwapOrientation" => 1); @test A.model.get_current() == "foreign" && stored(v, 0:steps-1) == kept
            # Data of elements moves a node once for each step and each of its elements, as in Gmsh.
            A.model.set_current("sheet"); visits = kind == "NodeData" ? [1, 1, 1, 1] : steps .* [1, 2, 2, 1]
            @test places() ≈ reduce(vcat, corners .+ [[k / 2, 0, 0] for k in visits])
            @test G.get_elements() == (kind == "NodeData" ? (cells[1:2]..., [UInt64[11, 31, 21, 21, 31, 41]]) : cells)
        end
        for kind in kinds, step in (0, 1)
            A.clear(); set("SphericalRaise", "TimeStep" => step); n = mesh_model("a", [1.0 2 1; 0 0 1; 0 0 0], (2, 77, 1:3))
            v = model_view(((s, "a", kind, kind == "NodeData" ? n : [77], 10.0^s .* (kind == "NodeData" ? rows(1:3) : kind == "ElementData" ? [[1.0]] : [[1.0, 2, 3]])) for s in 0:1)...)
            run_plugin("SphericalRaise", index(v)); shift = kind == "NodeData" ? (1:3) : kind == "ElementData" ? [11, 11, 11] : 11 .* (1:3)
            @test all(k -> isapprox(place(n[k]), radial(corners[k], shift[k]); atol=1e-12), 1:3) || (kind, step, place.(n))
        end
        # Elements of order 2: only corners move. Tags, groups and data stay, also for a mesh from a file.
        points = [1.0 2 1 1.5 1.5 1; 0 0 1 0 0.5 0.5; 0 0 0 0 0 0]
        for (plugin, options, moved) in (("Transform", ("A11" => 2, "Tx" => 0.5, "SwapOrientation" => 0), [[2.5, 0, 0], [4.5, 0, 0], [2.5, 1, 0]]), ("SphericalRaise", (), radial.(corners[1:3], 1:3))), file in (false, true)
            A.clear(); n = mesh_model("quadratic", points, (9, 77, 1:6)); A.model.add_physical_group(2, [1]; tag=23)
            file && mktempdir(d -> (path = joinpath(d, "quadratic.msh"); A.write(path); A.clear(); A.open(path)))
            name = A.model.get_current(); v = model_view((0, name, "NodeData", n, rows(1:6))); kept, cells = stored(v), G.get_elements(); plugin == "Transform" || set(plugin, "TimeStep" => 0)
            run_plugin(plugin, index(v), options...); @test [place(t) for t in n] ≈ [moved; collect.(eachcol(points[:, 4:6]))]
            @test stored(v) == kept && G.get_elements() == cells && A.model.get_entities_for_physical_group(2, 23) == [1]
        end
        # Two meshes move together, for any TimeStep, or neither does.
        two(scale) = (sheet("a", scale); sheet("b", 2.0); model_view((0, "a", "NodeData", 11:10:41, rows(1:4)), (1, "b", "NodeData", 11:10:41, rows(10:10:40))))
        both() = map(m -> (A.model.set_current(m); places()), ("a", "b")); rest() = (reduce(vcat, corners), 2 .* reduce(vcat, corners))
        for (plugin, options, expected) in (("Transform", ("A11" => 1, "Tx" => 0.5), map(p -> p .+ repeat([0.5, 0, 0], 4), rest())), (("SphericalRaise", ("TimeStep" => s,), (reduce(vcat, radial.(corners, 1:4)), reduce(vcat, radial.(2 .* corners, 10:10:40)))) for s in (0, 1))...)
            A.clear(); v = two(1.0); kept = stored(v, 0:1); run_plugin(plugin, index(v), options...); @test all(both() .≈ expected) || (plugin, options, both())
            @test stored(v, 0:1) == kept
        end
        A.clear(); v = two(1e-308); part = model_view((0, "b", "NodeData", [11], [[1.0]])); before = both()
        @test accepted(ArgumentError, [(run_plugin, ("Transform", index(v), "A11" => 1e308))]; kept=both) == []
        # Elements without all of their values stay in place.
        set("Transform", "A11" => 1); set("SphericalRaise", "TimeStep" => 0); foreach(p -> run_plugin(p, index(part)), ("Transform", "SphericalRaise")); @test both() == before
    end
    session(("Mesh.Renumber", 0)) do
        n = sheet(; x=0.0); start = places(); v = model_view((0, "sheet", "NodeData", n, rows(1:4))); move = flat(1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 0)
        field = model_view((0, "sheet", "NodeData", n, collect.(Iterators.partition(move, 3)))); other(t) = "OtherView" => V.get_index(t); cells = G.get_elements()
        run_plugin("Warp", index(v), other(field), "Factor" => 2); @test places() == start .+ 2move && G.get_elements() == cells && stored(v)[1][3] == 1:4
        run_plugin("Warp", other(V.add_alias(field)), "Factor" => 1); @test places() == start .+ 3move
        run_plugin("Warp", "Factor" => 0); run_plugin("Warp", "Factor" => 1, "OtherView" => -1); @test places() == start .+ 3move
        lost, scalar = model_view((0, "sheet", "NodeData", [999], [[1.0, 2, 3]])), model_view((0, "sheet", "NodeData", n, rows(1:4)))
        @test accepted(ArgumentError, [(run_plugin, ("Warp", other(t), "TimeStep" => s)) for (t, s) in ((field, 5), (field, 1.5), (lost, 0), (scalar, 0))]; kept=places) == []
        # Periodic nodes stay linked.
        A.clear(); shift = flat(1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1); square(; n=3); G.set_periodic(1, [2], [4], shift); G.generate(2); link = G.get_periodic_nodes(1, 2)
        n = nodes(); v = model_view((0, "", "NodeData", n, rows(zero(n)))); field = model_view((0, "", "NodeData", n, fill([1.0, 0, 0], length(n)))); run_plugin("Warp", index(v), other(field), "TimeStep" => 0)
        after = G.get_periodic_nodes(1, 2); @test !isempty(link.slave_nodes) && all(k -> getproperty(after, k) == getproperty(link, k), (:slave_nodes, :master_nodes, :affine)) && place(1)[1] == 1
    end
end

# ------------------------------------------------------------------ averages
@testset "Smooth gives each node the mean over its elements" begin
    session(("Mesh.Renumber", 0)) do
        smooth(v) = (run_plugin("Smooth", index(v)); stored(v)[1])
        for (kind, given, count, expected) in [("ElementData", [[1.0], [3.0]], 1, [1, 2, 2, 3]), ("ElementData", [[1.0, 5], [3.0, 9]], 2, [1, 5, 2, 7, 2, 7, 3, 9]),
                ("ElementNodeData", [[1.0, 2, 3], [11.0, 12, 13]], 1, [1, 6.5, 8, 12]), ("ElementNodeData", [[1.0, 2, 3, 4, 5, 6], [11.0, 12, 13, 14, 15, 16]], 2, [1, 2, 7, 8, 10, 11, 13, 14])]
            A.clear(); n = sheet(; x=0.0); v = V.add("v"); V.add_model_data(v, 0, "sheet", kind, [77, 88], given, 0.0, count); @test smooth(v) == (["NodeData"], n, expected)
        end
        # The data becomes data of nodes for every step, each on its own mesh; an alias sees it.
        A.clear(); n = sheet(; x=0.0); m = mesh_model("second", [0.0 2 0; 0 0 2; 0 0 0], (2, 77, 1:3); offset=100); v = V.add("v")
        for (step, model, given, time, part) in ((0, "sheet", [[1.0], [3.0]], 0.25, 2), (5, "sheet", [[11.0], [13.0]], 1.25, 7), (9, "second", [[21.0]], 2.25, 3))
            V.add_model_data(v, step, model, "ElementData", [77, 88][1:length(given)], given, time, 1, part)
        end
        before = state(); run_plugin("Smooth", index(V.add_alias(v)))
        @test stored(v, (0, 5, 9)) == [(["NodeData"], n, [1, 2, 2, 3]), (["NodeData"], n, [11, 12, 12, 13]), (["NodeData"], m, [21, 21, 21])] && state() == before && A.model.get_current() == "second"
        kept = stored(v, (0, 5, 9)); run_plugin("Smooth"); @test stored(v, (0, 5, 9)) == kept && [V.get_model_data_full(v, s)[4] for s in (0, 5, 9)] == [0.25, 1.25, 2.25]
        mktempdir() do directory
            # One file for each mesh.
            V.write(v, joinpath(directory, "v.msh")); headers = [split(m[1], '\n') for file in ("v_0.msh", "v_1.msh") for m in eachmatch(r"\$NodeData\n(.*?)\n\$End"s, text(joinpath(directory, file)))]
            @test [(h[4], h[6], h[9]) for h in headers] == [("0.25", "0", "2"), ("1.25", "5", "7"), ("2.25", "9", "3")]
        end
        v = model_view((0, "sheet", "ElementData", [77, 88, 999], rows([1, 3, 99]))); @test smooth(v)[3] == [1, 2, 2, 3]
        @test V.probe(v, 1 / 3, 1 / 3, 0)[1] ≈ [5 / 3] rtol = 1e-14
        @test V.probe(v, 2 / 3, 2 / 3, 0)[1] ≈ [7 / 3] rtol = 1e-14
        # A row with values for one node only counts for that node; half a component is refused.
        A.clear(); n = mesh_model("short", [0.0 1 0 1; 0 0 1 1; 0 0 0 0], (2, 77, 1:3), (2, 88, [4, 2, 3])); @test smooth(model_view((0, "short", "ElementNodeData", [77, 88], [[10.0, 20, 30], [40.0]])))[3] == [10, 20, 30, 40]
        for kind in ("ElementNodeData", "ElementData")
            v = V.add("half"); V.add_model_data(v, 0, "short", kind, [77], [[1.0, 2, 3]], 0.0, 2); @test accepted(ArgumentError, [(smooth, (v,))]; kept=() -> stored(v)) == []
        end
        # Two nodes at one place stay two nodes. Elements of order 2 give all their nodes a value.
        n = mesh_model("double", [0.0 1 0 0 1 0; 0 0 1 0 0 1; 0 0 0 0 0 0], (2, 77, 1:3), (2, 88, 4:6)); @test smooth(model_view((0, "double", "ElementData", [77, 88], [[1.0], [3.0]])))[3] == [1, 1, 1, 3, 3, 3]
        n = mesh_model("quadratic", [0.0 1 0 0.5 0.5 0; 0 0 1 0 0.5 0.5; 0 0 0 0 0 0], (9, 77, 1:6))
        @test smooth(model_view((0, "quadratic", "ElementData", [77], [[7.0]])))[3] == fill(7, 6) && smooth(model_view((0, "quadratic", "ElementNodeData", [77], [collect(1.0:6)])))[3] == 1:6
        # Sums that cancel or leave the range of Float64.
        mesh_model("fan", [0.0 1 0 -1; 0 0 1 -1; 0 0 0 0], (2, 11, [1, 2, 3]), (2, 12, [1, 3, 4]), (2, 13, [1, 4, 2])); big_one = floatmax()
        for (given, mean) in (([1e308, 1, -1e308], 1 / 3), ([1e15, 1, -1e15], 1 / 3), ([big_one, big_one, -big_one], big_one / 3), ([1e300, -1e300, 1], 1 / 3))
            found = smooth(model_view((0, "fan", "ElementData", 11:13, rows(given))))[3]; @test found[1] ≈ mean && all(isfinite, found)
        end
        v = list_view(("SL", [0, 1, 0, 0, 0, 0, 1e308, 1, 2, 3, 0, -1, 0, 0, 0, 0, 1e308, 2, 4, 5], 2), ("VL", [0, 0, 0, 1, 0, 0, 3, 4, 5, 6, 7, 8])); run_plugin("Smooth", index(v))
        @test values_of(v) == Dict("SL" => [1e308, 1, 3, 3, 1e308, 2, 3, 5], "VL" => 3:8)
        # The invariant of a tensor does not depend on its pressure.
        invariant(t...) = A._plugin_scalar_rep(flat(t...), 0, 9); @test invariant(1e308, 0, 0, 0, 1e308, 0, 0, 0, 1e308) == 0
        @test all(s -> invariant(s, 0, 0, 0, 0, 0, 0, 0, 0) ≈ s && invariant(0, s, 0, s, 0, 0, 0, 0, 0) ≈ sqrt(3) * s, (1e-200, 1e300, floatmax() / 2))
    end
end

# ------------------------------------------------------------------ elements of order 2
@testset "a curved triangle counts by its corners" begin
    session(("Mesh.Renumber", 0)) do
        T = [0, 1, 0, 0, 0, 1, 0, 0, 0]; values = [0.0, 1, 1, 4, 4, 4]; n = mesh_model("curved", [0.0 1 0 0.5 0.5 0; 0 0 1 0 0.5 0.5; 0 0 0 0.2 0.1 0.1], (9, 77, 1:6))
        for (kind, tags, given) in (("NodeData", n, rows(values)), ("ElementNodeData", [77], [values]))
            v = model_view((0, "curved", kind, tags, given)); before = state(), stored(v); curve() = V.probe(v, 0.2, 0.2, 0.16)[1] ≈ [4.24]; @test curve()
            set("MathEval", "Expression1" => "", "Expression2" => ""); @test near(made("MathEval", index(v), "Expression0" => "v0"), Dict("ST" => [T; 0; 1; 1])) && near(made("Gradient", index(v)), Dict("VT" => [T; repeat([1, 1, 0], 3)]))
            # The box around the element includes the curved sides.
            @test all(near.(data.(run_plugin("MinMax", index(v))), [Dict("SP" => [0.5, 0.5, 0.1, x]) for x in (0, 1)])) && near(made("Integrate", index(v)), Dict("SP" => [0.5, 0.5, 0.1, 1 / 3]))
            @test (state(), stored(v)) == before && curve()
            for count in (3, 9)
                many = [[x + 10c for c in 1:count] for x in values]; given = kind == "NodeData" ? many : [reduce(vcat, many)]; v = V.add("steps"); foreach(((s, f),) -> V.add_model_data(v, s, "curved", kind, tags, f .* given, 2.0 + s, count), ((0, 1), (2, 2)))
                set("MathEval", ("Expression$c" => (c < count ? "v$c" : "") for c in 0:8)...); first_three = reduce(vcat, many[1:3])
                @test near(made("MathEval", index(v)), Dict((count == 3 ? "VT" : "TT") => [T; first_three; 2first_three]))
            end
            set("MathEval", ("Expression$c" => "" for c in 0:8)...)
        end
    end
end

# Values of Gmsh 4.15.2, for a mesh made here, read from a file, and grown after that.
@testset "plugins that read the mesh and its groups" begin
    session(("Mesh.Renumber", 0)) do
        for file in (false, true)
            A.clear(); n = mesh_model("source", [0.0 1 0; 0 0 1; 0 0 0], (2, 301, 1:3)); A.model.add_physical_group(2, [1]; tag=23)
            file && mktempdir(d -> (path = joinpath(d, "source.msh"); A.write(path); A.clear(); A.open(path)))
            model = A.model.get_current(); v = model_view((0, model, "NodeData", n, rows([0, 1, 1]))); mesh_model("foreign", [0.0 1; 0 0; 0 0], (1, 5, 1:2))
            # The group belongs to the model of the view, not to the current one.
            @test near(made("MathEval", index(v), "PhysicalGroup" => 23, "Expression0" => "v0"), Dict("ST" => [0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1])) && A.model.get_current() == "foreign"
            A.model.set_current(model)
            for (count, area) in ((1, 0.5), (2, 1))
                count == 2 && (G.add_nodes(2, 1, [51, 61, 71], [2.0, 0, 0, 3, 0, 0, 2, 1, 0]); G.add_elements_by_type(1, 2, [901], [51, 61, 71])); before = state(), stored(v)
                all_nodes = [n; [51, 61, 71][1:3count-3]]; constant = only(run_plugin("NewView", "Value" => 7, "NumComp" => 3))
                @test V.get_model_data(constant, 0) == (["NodeData"], all_nodes, fill(7, 9count)) && V.probe(constant, 2count - 1.75, 0.25, 0)[1] ≈ [7, 7, 7]
                volume = made("MeshVolume", "Dimension" => 2, "PhysicalGroup" => 23)["SP"]; @test volume[4] ≈ area && (count == 2 || volume[1:3] ≈ [0.5, 0.5, 0])
                @test made("GaussPoints", "PhysicalGroup" => 23)["SP"] ≈ [1 / 3, 1 / 3, 0, 301, 7 / 3, 1 / 3, 0, 901][1:4count]
                @test V.get_model_data(only(run_plugin("AnalyseMeshQuality", "CreateView" => 1, "JacobianDeterminant" => 1)), 0) == (["ElementData"], [301, 901][1:count], ones(count))
                @test (state(), stored(v)) == before
            end
        end
    end
end
end
