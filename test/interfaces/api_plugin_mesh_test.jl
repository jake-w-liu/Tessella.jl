# Plugins that read or change a mesh and its entities.
module PluginMeshChecks
using Test, Tessella
include("api_plugin_common.jl")

only_new(f) = (before = A.model.get_entities(); groups = A.model.get_physical_groups(); f(); (setdiff(A.model.get_entities(), before), setdiff(A.model.get_physical_groups(), groups)))
runs(plugin, options...) = () -> run_plugin(plugin, options...)
groups_of(dim, tag) = A.model.get_entities_for_physical_group(dim, tag)
last_error() = A.logger.get_last_error()
# A model with one entity for each (dim, tag, element type, element tags, nodes).
function build(name, points, entities...)
    A.model.add(name); foreach(e -> (e[1], e[2]) in A.model.get_entities() || A.model.add_discrete_entity(e[1], e[2]), entities)
    dim, tag = entities[end]; G.add_nodes(dim, tag, axes(points, 2), vec(Float64.(points)))
    foreach(e -> G.add_elements_by_type(e[2], e[3], collect(e[4]), collect(e[5])), entities); G.reclassify_nodes()
end
const CORNERS = [0 1 1 0; 0 0 1 1; 0 0 0 0]
halves(name="square"; options...) = build(name, CORNERS, (2, 1, 2, 10:11, [1, 2, 3, 1, 3, 4]))
# n nodes on each side of the unit square; the sides are group 1, the inside is group 2.
function grid(n=4)
    square(; n); A.model.add_physical_group(1, 1:4; tag=1); A.model.add_physical_group(2, [1]; tag=2); G.generate(2)
end
cells_of(dim, tag) = [Set(c) for c in eachcol(reshape(reduce(vcat, G.get_elements(dim, tag)[3]), dim + 1, :))]

# ------------------------------------------------------------------- views
@testset "NewView" begin
    session() do
        build("source", [0 1 0 1; 0 0 1 1; 0 0 0 0], (1, 9, 1, [801], [1, 2]), (2, 7, 2, [901], [1, 2, 3]), (2, 8, 2, [301], [2, 4, 3]))
        A.model.add_physical_group(2, [7]; tag=23); A.model.add_physical_group(2, [7, 8]; tag=24); A.model.add_physical_group(1, [9]; tag=23)
        new(options...) = V.get_model_data_full(only(run_plugin("NewView", options...)), 0); set("NewView", "NumComp" => 3, "Value" => 2.5)
        # A group number holds for every dimension, as in Gmsh 4.15.2.
        for (kind, group, expected) in (("ElementData", -1, [301, 801, 901]), ("ElementData", 23, [801, 901]), ("ElementData", 24, [301, 901]), ("NodeData", 23, 1:4), ("NodeData", -1, 1:4))
            @test new("Type" => kind, "PhysicalGroup" => group) == (kind, expected, [fill(2.5, 3) for _ in expected], -1, 3)
        end
        @test_throws ArgumentError V.get_model_data(only(run_plugin("NewView", "Type" => "ElementData", "PhysicalGroup" => 400)), 0)
        for (option, bad, good) in (("NumComp", 0, 1), ("NumComp", 1.5, 1), ("PhysicalGroup", 1.5, -1), ("ViewTag", 1.5, -1), ("Type", "ElementNodeData", "NodeData"))
            @test accepted(ArgumentError, [(run_plugin, ("NewView", option => bad))]; kept=V.get_tags) == []; set("NewView", option => good)
        end
    end
end

@testset "FieldFromAmplitudePhase on the nodes of another mesh" begin
    session(("Mesh.Renumber", 0)) do
        n = mesh_model("coarse", CORNERS, (2, 77, 1:3), (2, 88, [1, 3, 4])); wave, angle = 4.0, pi / 6
        model_view((0, "coarse", "NodeData", n, rows([1, 1, 1, 1])), (1, "coarse", "NodeData", n, rows([2, 2, 2, 2]))); model_view((0, "coarse", "NodeData", n, rows(fill(angle, 4)))); model_view((0, "coarse", "NodeData", n, rows(zeros(4))))
        mktempdir() do directory
            path = joinpath(directory, "fine.msh"); A.write(path)
            v = only(run_plugin("FieldFromAmplitudePhase", "Wavenumber" => wave, "AmplitudeView" => 0, "PhaseView" => 1, "MeshFile" => path)); s, c = sincos(wave * angle)
            @test title(v) == "FieldFromAPhi" && [V.get_model_data(v, k)[2] for k in 0:1] == [n, n] && V.get_model_data(v, 0)[3] ≈ fill(c - 2s, 4) && V.get_model_data(v, 1)[3] ≈ fill(s + 2c, 4)
            @test "fine" in A.model.list() && A.model.get_current() == "coarse"
            @test accepted(ErrorException, [(run_plugin, ("FieldFromAmplitudePhase", "AmplitudeView" => 2))]; kept=V.get_tags) == []
        end
    end
end

@testset "MeshVolume, GaussPoints, ExtractEdges, BoundaryAngles and DiscretizationError" begin
    session(("Mesh.MeshSizeMax", 1)) do
        A.model.occ.add_box(0, 0, 0, 1, 1, 1); A.model.occ.synchronize(); G.generate(3)
        @test near(made("MeshVolume", "Dimension" => 3), Dict("SP" => [0.5, 0.5, 0.5, 1])) && made("MeshVolume", "Dimension" => 2)["SP"][4] ≈ 6
        points = reshape(made("GaussPoints", "Order" => 0, "Dimension" => 2)["SP"], 4, :); @test points[4, :] == reduce(vcat, G.get_elements(2)[2]) && all(p -> isapprox(minimum(min.(p, 1 .- p)), 0; atol=1e-12), eachcol(points[1:3, :]))
        for (index, (type, volume, cell)) in enumerate(((5, 1, [0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1]), (6, 1 / 2, [0 1 0 0 1 0; 0 0 1 0 0 1; 0 0 0 1 1 1]), (7, 1 / 3, [0 1 1 0 0; 0 0 1 1 0; 0 0 0 0 1])))
            build("cell $index", cell, (3, 1, type, [1], axes(cell, 2))); A.model.add_physical_group(3, [1]; tag=index); @test made("MeshVolume", "Dimension" => 3, "PhysicalGroup" => index)["SP"][4] ≈ volume
        end
        # Two squares that meet at a right angle.
        build("fold", [0 1 1 0 1 1; 0 0 1 1 0 1; 0 0 0 0 1 1], (2, 1, 2, 1:2, [1, 2, 3, 1, 3, 4]), (2, 2, 2, 3:4, [2, 5, 6, 2, 6, 3]))
        for (rim, count) in ((0, 1), (1, 7))
            lines = eachcol(reshape(made("ExtractEdges", "IncludeBoundary" => rim)["SL"], 8, :)); @test length(lines) == count && all(l -> l[7:8] == [1, 1], lines)
            @test any(l -> sort([[l[1], l[3], l[5]], [l[2], l[4], l[6]]]) == [[1, 0, 0], [1, 1, 0]], lines) || lines
        end
        A.model.add("empty"); @test accepted("No triangles", [(run_plugin, ("ExtractEdges",))]) == []
        # Half a turn at a node of a side, a quarter at a corner.
        A.model.add("square"); grid(); v = only(run_plugin("BoundaryAngles")); found = Dict(Tuple(p[1:3]) => p[4] for p in eachcol(reshape(data(v)["SP"], 4, :)))
        @test length(found) == 12 && all(((p, a),) -> isapprox(a, p[1] in (0, 1) && p[2] in (0, 1) ? -pi / 2 : -pi; atol=1e-12), found) && V.get_number(v, "Visible") == 0
        for n in (3, 10)
            flat = reshape(made("DiscretizationError", "SuperSamplingNodes" => n)["ST"], 12, :); @test size(flat, 2) == 18(n - 1)^2 && maximum(flat[10:12, :]) < 1e-6
        end
        A.model.add("sphere"); A.model.occ.add_sphere(0, 0, 0, 1); A.model.occ.synchronize(); G.generate(2); flat = reshape(made("DiscretizationError", "SuperSamplingNodes" => 4)["ST"], 12, :)
        @test size(flat, 2) == 9types(2)[2] && maximum(abs(c[9+k] - 1 + hypot(c[k], c[3+k], c[6+k])) for c in eachcol(flat) for k in 1:3) < 1e-6 && maximum(flat[10:12, :]) > 0.02
    end
end

@testset "NearToFarField" begin
    session() do
        T = [0.0, 1, 0, 0, 0, 1, 0, 0, 0]; e, h = repeat([1, 0, 0], 3), repeat([0, 1, 0], 3); list_view(("VT", [T; e; zeros(9)])); list_view(("VT", [T; h; zeros(9)])); list_view(("VT", [T; e]))
        far = reshape(made("NearToFarField", "EView" => 0, "HView" => 1, "NumPointsPhi" => 2, "NumPointsTheta" => 2, "Normalize" => 0, "dB" => 0, "MatlabOutputFile" => "")["SQ"], 16, :)
        a, b, c = 0.0015000038075049414, 8.353587451323124e-9, 0.001484172372560826; @test all(k -> isapprox(far[13:16, k], isodd(k) ? [a, a, b, b] : [b, b, c, c]; atol=1e-15), 1:4) && size(far, 2) == 4
        scaled = reshape(made("NearToFarField", "Normalize" => 1)["SQ"], 16, :); set("NearToFarField", "Normalize" => 0); @test scaled[13:16, :] ≈ far[13:16, :] ./ a rtol = 1e-12
        A.option("General.AbortOnError", 0); run_plugin("NearToFarField", "HView" => 2); @test last_error() == "Incompatible views for E field and H field"; A.option("General.AbortOnError", 2)
        # Step 1 is the imaginary part.
        mesh_model("sheet", [0 1 1 0; 0 0 1 1; 0 0 0.2 0], (2, 11, [1, 2, 3]), (2, 12, [1, 3, 4]))
        for (option, steps) in ("EView" => ([[1, 2, 0.5], [0.3, 1, 0]], [[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]]), "HView" => ([[0.0, 1, 2], [1, 0, 0.7]], [[0.7, 0.1, 0.2], [0.2, 0.9, 0.4]]))
            set("NearToFarField", option => V.get_index(model_view(((s - 1, "sheet", "ElementData", [11, 12], steps[s]) for s in 1:2)...)))
        end
        far = made("NearToFarField", "Wavenumber" => 1.3, "NumPointsPhi" => 4, "NumPointsTheta" => 4)["SQ"]; @test far[13:16] ≈ [0.0128874378, 0.0128874378, 0.00675017186, 0.00668375331] rtol = 1e-8
        @test sum(far) ≈ 67.911184613 rtol = 1e-10
    end
end

# ----------------------------------------------------------------- quality
# Element type, IGE and ICN of one bent element, from Gmsh 4.15.2; the mirrored element has the same.
const QUALITY = ((2, 0.953758263291, 0.906832883544), (3, 0.877225871949, 0.821114369501), (4, 0.870854586662, 0.856118493700), (5, 0.700117120022, 0.757758348136),
    (6, 0.882060579027, 0.751646671379), (7, 0.706389838545, 0.711883999839), (9, 0.906794758424, 0.818043978143), (10, 0.774489135033, 0.733524355301), (11, 0.853553390593, 0.837038554633),
    (12, 0.573517003882, 0.676330590513), (13, 0.861851426223, 0.733629635019), (14, 0.798066968331, 0.739510578615), (16, 0.774489135033, 0.733524355301), (17, 0.573517003882, 0.676330590513),
    (18, 0.861851426223, 0.733629635019), (19, 0.798066968331, 0.739510578615))
@testset "AnalyseMeshQuality" begin
    session() do
        function analyse()
            A.logger.start(); found = [V.get_model_data(v, 0)[3] for v in run_plugin("AnalyseMeshQuality")]; messages = A.logger.get(); A.logger.stop()
            return reduce(vcat, found), join(messages, "\n")
        end
        set("AnalyseMeshQuality", "IGEMeasure" => 1, "ICNMeasure" => 1, "CreateView" => 1, "DimensionOfElements" => 4); inverted = "1 element is completely inverted"
        for (type, ige, icn) in QUALITY, side in (1, -1)
            _, dim, _, count, reference = G.get_element_properties(type); dim == 2 && side < 0 && continue
            u = [reshape(reference, dim, :); zeros(3 - dim, count)]; bent = [side .* (u[1, :] .+ 0.3u[1, :] .* u[2, :])'; (u[2, :] .+ 0.2u[1, :] .* u[3, :] .+ 0.1u[1, :] .^ 2)'; (u[3, :] .+ 0.25u[1, :] .* u[2, :])']
            A.clear(); build("cell", bent, (dim, 1, type, [1], 1:count)); found, messages = analyse()
            @test isapprox(found, [ige, icn]; atol=1e-11) && contains(messages, inverted) == (side < 0) || (type, side, found)
        end
        # A folded square: the smaller triangle is the inverted one.
        A.clear(); build("fold", [0 1 1.1 0; 0 0 1 0.9; 0 0 0 0], (2, 1, 2, 1:2, [1, 2, 3, 1, 4, 3])); found, messages = analyse()
        @test isapprox(found, [0.899529, 0.900186, 0.820877, 0.808835]; atol=1e-6) && contains(messages, inverted) && contains(messages, "minJ      =    -0.99,    0.005,        1 (min, avg, max)")
        A.clear(); build("line", [0 3; 0 0; 0 0], (1, 1, 1, [1], [1, 2])); @test accepted("not defined for line elements", [(run_plugin, ("AnalyseMeshQuality", "DimensionOfElements" => 1))]) == []
    end
end

# -------------------------------------------------------------- visibility
@testset "ShowNeighborElements and Invisible" begin
    session(("Mesh.Renumber", 0)) do
        grid(); tags = elements(); owner = Dict(t => G.get_element(t)[2] for t in tags); inside(p, low) = all(p[1:2] .>= low); shown(low, any_inside) = [t for t in tags if any(n -> inside(place(n), low), owner[t]) != any_inside]
        hidden() = tags[G.get_visibility(tags).==0]; box(low, more...) = run_plugin("Invisible", "XMin" => low, "YMin" => low, "ZMin" => -1, "XMax" => 2, "YMax" => 2, "ZMax" => 1, more...)
        # With Inside the elements with a node in the box are hidden, without it those that have none.
        box(0.6, "DeleteElements" => 0, "Inside" => 1); @test hidden() == setdiff(tags, shown(0.6, true)) != []
        before = Dict(t => G.get_element(t)[2] for t in tags); G.set_visibility(tags, 1); box(0.9, "Inside" => 0, "ReverseElements" => 0); gone = hidden(); @test gone == setdiff(tags, shown(0.9, false)) != []
        box(0.9, "ReverseElements" => 1); turned = [t for t in tags if G.get_element(t)[1] == 2 && t in gone]; @test all(t -> G.get_element(t)[2] == before[t][t in turned ? [1, 3, 2] : (1:end)], filter(t -> G.get_element(t)[1] == 2, tags))
        # A box without a volume keeps the marks; the hidden elements are deleted.
        run_plugin("Invisible", "DeleteElements" => 1, "ReverseElements" => 0, (k => 0 for k in ("XMin", "YMin", "ZMin", "XMax", "YMax", "ZMax", "Inside"))...); @test sort(elements()) == sort(setdiff(tags, gone)) && all(==(1), G.get_visibility(elements()))
        # A strip of triangles: the ones that share an edge with those shown before are added for each layer after the first, as in Gmsh.
        n = 6; build("strip", [(0:n)' .÷ 1; (0:n)' .% 2; zeros(Int, n + 1)'], (2, 1, 2, 1:n-1, [k for i in 1:n-1 for k in i:i+2]))
        for (layers, expected) in ((0, [3]), (1, [3]), (2, 2:4), (3, 1:5))
            run_plugin("ShowNeighborElements", "NumLayers" => layers, "Element1" => 3); @test findall(==(1), G.get_visibility(1:n-1)) == expected || (layers, G.get_visibility(1:n-1))
        end
    end
end

# ----------------------------------------------------------- mesh size field
@testset "MeshSizeFieldView takes the field on the entity of each element" begin
    session() do
        # A node on two Surfaces has the value of the last one; elements with a node without data do not count (Gmsh 4.15.2).
        build("two", [0 1 1 0 2 2; 0 0 1 1 0 1; 0 0 0 0 0 0], (2, 1, 2, 1:2, [1, 2, 3, 1, 3, 4]), (2, 2, 2, 3:4, [2, 5, 6, 2, 6, 3])); field = G.field
        constant, input, restrict = field.add("Constant"), field.add("MathEval"), field.add("Restrict"); field.set_number(constant, "VIn", 0.07); field.set_number(constant, "VOut", 0.9); field.set_numbers(constant, "SurfacesList", [1])
        field.set_string(input, "F", "1+x"); field.set_number(restrict, "InField", input); field.set_numbers(restrict, "SurfacesList", [2])
        for (tag, kind, owners, expected) in ((constant, "NodeData", 1:6, [0.07, 0.9, 0.9, 0.07, 0.9, 0.9]), (constant, "NodeData", 1:3, [0.07, 0.07, 0.07]), (constant, "ElementData", 1:4, [0.07, 0.07, 0.9, 0.9]),
                (restrict, "NodeData", 1:6, [1e22, 2, 2, 1e22, 3, 3]), (restrict, "NodeData", 1:3, fill(1e22, 3)), (restrict, "ElementData", 1:4, [1e22, 1e22, 3, 2]), (input, "NodeData", 1:6, [1, 2, 2, 1, 3, 3]))
            v = model_view((0, "two", kind, owners, [[-1.0, -2, -3] for _ in owners])); run_plugin("MeshSizeFieldView", "MeshSizeField" => tag, "View" => V.get_index(v)); @test V.get_model_data(v, 0)[3] == repeat(expected; inner=3)
        end
        @test accepted("field", [(run_plugin, ("MeshSizeFieldView", "MeshSizeField" => 0))]) == []
    end
end

# --------------------------------------------------------------- new entities
@testset "Skin of a mesh" begin
    session(("Mesh.Renumber", 0)) do
        skin(options...) = only_new(runs("Skin", "FromMesh" => 1, options...))[1]; cube = [0 1 0 1 0 1 0 1; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1]
        # Facets of one element, in the order and direction of Gmsh 4.15.2.
        for (type, n, kinds, facets) in [(2, 1:3, [1], [[1, 2, 3, 1, 2, 3]]), (3, 1:4, [1], [[1, 2, 4, 1, 2, 3, 3, 4]]), (4, 1:4, [2], [[1, 3, 2, 1, 2, 4, 1, 4, 3, 4, 2, 3]]),
                (5, 1:8, [3], [[1, 4, 3, 2, 1, 2, 6, 5, 1, 5, 8, 4, 2, 3, 7, 6, 3, 4, 8, 7, 5, 6, 7, 8]]), (6, 1:6, [2, 3], [[1, 3, 2, 4, 5, 6], [1, 2, 5, 4, 1, 4, 6, 3, 2, 3, 6, 5]]),
                (7, 1:5, [2, 3], [[1, 2, 5, 4, 1, 5, 2, 3, 5, 3, 4, 5], [1, 4, 3, 2]]), (9, [1, 2, 3, 5, 6, 4], [1], [[1, 2, 3, 1, 2, 3]]), (140, 1:4, [2, 3], [[1, 4, 2, 2, 4, 3], [1, 2, 3, 4]])]
            A.clear(); dim = Tessella.Elements.msh_dimension(type); build("cell", cube, (dim, 17, type, [1], n)); before = G.get_elements(dim, 17), G.get_nodes()
            @test skin() == [(dim - 1, 1)] && isempty(V.get_tags()) && (G.get_elements(dim, 17), G.get_nodes()) == before; found = G.get_elements(dim - 1, 1)
            @test found[1] == kinds && found[3] == facets && reduce(vcat, found[2]) == 2:1+sum(length, found[2]) && isempty(G.get_nodes(dim - 1, 1)[1])
        end
        # Two triangles with a common side, in one entity or two, one of them hidden; the option View has no effect.
        for entity in (17, 18)
            A.clear(); build("pair", cube, (2, 17, 2, [1], 1:3), (2, entity, 2, [2], [2, 4, 3])); G.set_visibility([1], 0); @test skin("View" => 123456) == [(1, 1)] && G.get_elements(1, 1) == ([1], [3:6], [[1, 2, 3, 1, 2, 4, 4, 3]])
        end
        @test skin() == [(1, 2)] && G.get_elements(1, 2)[2] == [7:10]
        for visible in (0, 1)
            A.clear(); build("hidden", cube, (2, 17, 2, [1], 1:3)); A.model.set_visibility([(2, 17)], 0); @test skin("Visible" => visible) == [(1, 1)] && G.get_elements(1, 1)[3] == (visible == 0 ? [[1, 2, 3, 1, 2, 3]] : [])
        end
        set("Skin", "Visible" => 1)
        # Nodes at one place are different nodes; two equal triangles have no skin; an empty Volume gives an empty Surface.
        A.clear(); build("double", [cube[:, 1:3] cube[:, 1:3]], (2, 17, 2, 1:2, 1:6)); skin(); @test G.get_elements(1, 1)[3] == [[1, 2, 3, 1, 2, 3, 4, 5, 6, 4, 5, 6]]
        A.clear(); build("equal", cube, (2, 17, 2, 1:2, [1, 2, 3, 1, 3, 2])); @test skin() == [(1, 1)] && isempty(G.get_elements(1, 1)[1])
        A.clear(); build("empty", cube, (2, 17, 2, [1], 1:3)); A.model.add_discrete_entity(3, 23); @test skin() == [(2, 18)] && isempty(G.get_elements(2, 18)[1])
        A.clear(); @test isempty(skin()); build("line", cube, (1, 17, 1, [1], 1:2)); @test isempty(skin())
        # The skin of a mesh from a file is written with it.
        mktempdir() do directory
            path = joinpath(directory, "skin.msh"); A.clear(); build("file", cube, (2, 17, 2, 41:42, [1, 2, 3, 2, 4, 3])); A.write(path); A.clear(); A.open(path); before = G.get_elements(2, 17), G.get_nodes()
            skin(); @test G.get_elements(1, 1) == ([1], [43:46], [[1, 2, 3, 1, 2, 4, 4, 3]]) && (G.get_elements(2, 17), G.get_nodes()) == before; A.write(path); A.open(path); @test G.get_elements(1, 1)[3] == [[1, 2, 3, 1, 2, 4, 4, 3]]
        end
    end
end

@testset "SpanningTree, MeshSubEntities and SimplePartition" begin
    session(("Mesh.Renumber", 0)) do
        grid(); rim = reduce(vcat, [G.get_nodes(1, c, true)[1] for c in 1:4])
        # A tree has one line less than nodes and joins them all.
        function tree(options...)
            ((dim, tag),), (group,) = only_new(runs("SpanningTree", options...)); @test dim == 1 && groups_of(group...) == [tag]; lines = cells_of(1, tag); joined = Set([first(lines[1])])
            for _ in lines, l in lines; isdisjoint(l, joined) || union!(joined, l); end
            return tag, group, length(lines), joined
        end
        first_tree = tree("PhysicalCurves" => "1", "PhysicalSurfaces" => "2"); @test first_tree == (5, (1, 3), 15, Set(nodes())); @test tree()[2:4] == ((1, 4), 15, Set(nodes()))
        @test tree("PhysicalSurfaces" => "", "OutputPhysical" => 9)[2:4] == ((1, 9), length(unique(rim)) - 1, Set(rim)); @test only_new(runs("SpanningTree", "PhysicalCurves" => "77")) == ([], [])
        # Every node and every edge of the triangles gets an entity with one element; those of the geometry are used again.
        sub(dim, group, more...) = only_new(runs("MeshSubEntities", "OuputDimension" => dim, "OuputPhysicalGroup" => group, more...)); points = length(entities(0))
        new, made_groups = sub(0, 12, "InputDimension" => 2, "InputPhysicalGroup" => 2); @test length(new) == 16 - points && made_groups == [(0, 12)] && length(groups_of(0, 12)) == 16
        @test sort(reduce(vcat, [G.get_elements(0, t)[3][1] for t in groups_of(0, 12)])) == sort(nodes())
        sub(1, 13); edges = reduce(vcat, [cells_of(1, t) for t in groups_of(1, 13)]); @test Set(edges) == Set(Set(c[[i, mod1(i + 1, 3)]]) for c in eachcol(reshape(G.get_elements(2, 1)[3][1], 3, :)) for i in 1:3) && length(Set(edges)) == 33
        @test sub(2, 14) == ([], []) && sub(1, 16, "InputDimension" => 1, "InputPhysicalGroup" => 1) == ([], [])
        @test accepted("Unknown plugin or plugin action", [(run_plugin, ("MeshSubEntities", "InputDimension" => 2, "InputPhysicalGroup" => 99))]; kept=A.model.get_entities) == []
        A.option("General.AbortOnError", 0); A.logger.start(); run_plugin("MeshSubEntities"); @test any(contains("Physical group 99 (dimension 2) is empty"), A.logger.get()); A.logger.stop()
        A.clear(); grid(5); all_cells = G.get_elements(2, 1)[2][1]; run_plugin("SimplePartition", "NumSlicesX" => 2); @test isempty(A.model.get_partitions(2, 1))
        parts = [(only(A.model.get_partitions(e...)), G.get_elements(e...)) for e in A.model.get_entities(2) if A.model.get_parent(e...) == (2, 1)]; @test sort(first.(parts)) == [1, 2] && sort(reduce(vcat, [p[2][2][1] for p in parts])) == sort(all_cells)
        @test all(((k, p),) -> all(c -> (sum(n -> place(n)[1], c) / 3 < 0.5) == (k == 1), eachcol(reshape(p[3][1], 3, :))), parts)
    end
end

@testset "Bubbles" begin
    session() do
        mktempdir() do directory
            grid(3); texts = map(((name, factor),) -> (run_plugin("Bubbles", "OutputFile" => joinpath(directory, name), "ShrinkFactor" => factor); text(joinpath(directory, name))), (("a.geo", 0), ("b.geo", 0.5)))
            for t in texts
                @test all(contains(t, part) for part in ("Point(1) = {0, 0, 0, lc};", "Line(4) = {4, 1};", "Curve Loop(1) = {1, 2, 3, 4};", "Plane Surface(1) = {1};", "Delete { Surface {1}; }")) && contains(t, r"^lc = [\d.]+;"m)
                # A closed curve for each of the 7 nodes with more than one triangle, the group of what lies inside them, and the rest of the square.
                curves = [parse.(Int, split(m[1], ",")) for m in eachmatch(r"BSpline\(\d+\) = \{([\d, ]+)\};", t)]; @test length(curves) == 7 && all(c -> c[1] == c[end] && length(c) >= 4, curves)
                @test length(collect(eachmatch(r"Physical Surface\(\d+\) = ", t))) == 2 && contains(t, r"Plane Surface\(\d+\) = \{1, \d+:\d+\};")
            end
            wide(t) = maximum(p -> hypot(p[1] - 0.5, p[2] - 0.5), [parse.(Float64, split(m[1], ",")[1:2]) for m in eachmatch(r"^Point\(\d+\) = \{(.*), lc\};"m, t)][5:end]); @test wide(texts[2]) < wide(texts[1])
            # A group given after the mesh, and the mesh read from a file.
            again(name) = (run_plugin("Bubbles", "OutputFile" => joinpath(directory, name), "ShrinkFactor" => 0); text(joinpath(directory, name)))
            A.model.add_physical_group(0, [1]; tag=9); @test again("c.geo") == texts[1]
            read = joinpath(directory, "read.msh"); A.option("Mesh.SaveAll", 1); A.write(read); A.clear(); A.open(read); t = again("d.geo")
            points = r"^Point\(\d+\) = (.*);"m; @test sort([m[1] for m in eachmatch(points, t)]) == sort([m[1] for m in eachmatch(points, texts[1])]) && count("BSpline", t) == 7
            A.clear(); A.open_geo!(joinpath(directory, "a.geo")); @test length(entities(2)) == 8
        end
    end
end

# ------------------------------------------------------------------- chains
@testset "HomologyComputation and HomologyPostProcessing" begin
    session() do
        ring = [0 1 1 0; 0 0 1 1; 0 0 0 0]; circle() = (A.clear(); build("ring", ring, (1, 1, 1, 101:104, [1, 2, 2, 3, 3, 4, 4, 1])); A.model.add_physical_group(1, [1]; tag=10)); names(groups) = [A.model.get_physical_name(g...) for g in groups]
        circle(); compute(options...) = only_new(runs("HomologyComputation", options...)); new, groups = compute("DomainPhysicalGroups" => "10", "DimensionOfChainsToSave" => "1")
        @test length(new) == 1 && names(groups) == ["H_1{10}1"] && Set(cells_of(1, new[1][2])) == Set(cells_of(1, 1)) && length(cells_of(1, new[1][2])) == 4
        @test only(values_of(only(V.get_tags())))[2] == ones(8) && length(compute()[2]) == 1
        circle(); @test compute("ComputeHomology" => 0, "ComputeCohomology" => 0) == ([], []) && isempty(V.get_tags()) && startswith(names(compute("ComputeCohomology" => 1)[2])[1], "H^1")
        @test accepted(ArgumentError, [(run_plugin, ("HomologyComputation", "DomainPhysicalGroups" => "10,x"))]) == []
        # The boundary of a closed chain is nothing, that of a line its two ends.
        A.clear(); build("chains", [0 1 0 2; 0 0 1 0; 0 0 0 0], (1, 1, 1, 101:103, [1, 2, 2, 3, 3, 1]), (1, 2, 1, [104], [2, 4])); A.model.add_physical_group(1, [1]; tag=10); A.model.add_physical_group(1, [2]; tag=20)
        change(options...) = only_new(runs("HomologyPostProcessing", options...)); new, groups = change("PhysicalGroupsOfOperatedChains" => "10", "TransformationMatrix" => "I")
        @test names(groups) == ["C1 c1"] && Set(cells_of(new[1]...)) == Set(cells_of(1, 1)) && change("ApplyBoundaryOperatorToResults" => 1)[2] == []
        new, groups = change("PhysicalGroupsOfOperatedChains" => "20"); @test names(groups) == ["C0 c1"] && groups[1][1] == 0 && Set(reduce(vcat, [G.get_elements(e...)[3][1] for e in new])) == Set([2, 4])
        @test_throws ArgumentError set("VoroMetal", "Bogus" => 1); A.option("General.AbortOnError", 0); set("VoroMetal", "ComputeBestSeeds" => 1, "ComputeMicrostructure" => 0, "SeedsFile" => "x.txt"); run_plugin("VoroMetal")
        @test last_error() == "Plugin(VoroMetal) requires mesh module and voro++"
    end
end

# --------------------------------------------------------------------- cuts
@testset "Crack" begin
    session(("Mesh.Renumber", 0)) do
        # Four triangles around the node 5, and the diagonal 1, 5, 3 between them.
        broken() = (A.clear(); build("crack", [0 2 2 0 1; 0 0 2 2 1; 0 0 0 0 0], (1, 1, 1, 21:22, [1, 5, 5, 3]), (2, 2, 2, 11:14, [1, 2, 5, 2, 3, 5, 3, 4, 5, 4, 1, 5])); A.model.add_physical_group(1, [1]; tag=10))
        crack(options...) = only_new(runs("Crack", options...)); broken(); set("Crack", "Dimension" => 1, "PhysicalGroup" => 10, "NormalZ" => 1)
        new, groups = crack(); @test length(new) == 1 && groups == [] && new[1][2] in groups_of(1, 10); copy = setdiff(nodes(), 1:5)
        @test length(copy) == 1 && place(copy[1]) == [1, 1, 0] && G.get_elements(new[1]...)[3] == [[1, copy[1], copy[1], 3]] && G.get_elements(2, 2)[3] == [[1, 2, 5, 2, 3, 5, 3, 4, copy[1], 4, 1, copy[1]]] && G.get_elements(1, 1)[3] == [[1, 5, 5, 3]]
        broken(); new, groups = crack("NewPhysicalGroup" => 55, "SwapOrientation" => 1, "DebugView" => 1); copy = setdiff(nodes(), 1:5); @test groups == [(1, 55)] && groups_of(1, 55) == [new[1][2]] && G.get_elements(new[1]...)[3] == [[copy[1], 1, 3, copy[1]]] && !isempty(V.get_tags())
        A.option("General.AbortOnError", 0); before = state()
        for (options, message) in ((("Dimension" => 3,), "Crack dimension should be 1 or 2"), (("Dimension" => 1, "PhysicalGroup" => 99), "Physical group 99 (dimension 1) is empty"))
            run_plugin("Crack", options...); @test last_error() == message && state() == before
        end
        A.option("General.AbortOnError", 2); @test_throws ErrorException run_plugin("Crack"); @test last_error() == "Unknown plugin or plugin action"
    end
end

@testset "CutMesh" begin
    session(("Mesh.Renumber", 0)) do
        level(name, x) = model_view((0, name, "NodeData", eachindex(x), rows(x)); name="level"); cut(options...) = run_plugin("CutMesh", options...); halves(); A.model.add_physical_group(2, [1]; tag=5, name="mat"); level("square", [-0.5, 0.5, 0.5, -0.5]); cut()
        # What lies inside keeps its entity and group; the rest and the line between them get new ones.
        @test A.model.get_current() == "square_cut" && entities(1) == [1] && length(entities(2)) == 2; outside = only(setdiff(entities(2), 1))
        @test types(2, 1) == types(2, outside) == Dict(2 => 3) && types(1) == Dict(1 => 2) && allunique(elements()) && measure(2, 1) ≈ measure(2, outside) ≈ 0.5 && measure(1) ≈ 1
        @test all(n -> place(n)[1] <= 0.5, reduce(vcat, G.get_elements(2, 1)[3])) && sort([place(n) for n in G.get_nodes(1, 1)[1]]) ≈ [[0.5, y, 0] for y in (0, 0.5, 1)]
        groups = A.model.get_physical_groups(); other = only(setdiff(groups, [(2, 5)])); @test other[1] == 2 && A.model.get_physical_name(2, 5) == "mat_in" && A.model.get_physical_name(other...) == "mat_out" && groups_of(2, 5) == [1] && groups_of(other...) == [outside]
        # Split sorts whole elements; both have a node outside.
        A.clear(); halves(); level("square", [-0.5, 0.5, 0.5, -0.5]); cut("Split" => 1); @test types(2, 2) == Dict(2 => 2) && cells_of(1, only(entities(1))) == [Set([1, 4])]
        A.clear(); build("parts", [0 1 0 1; 0 0 1 1; 0 0 0 0], (0, 1, 15, [20], [1]), (0, 2, 15, [21], [2]), (1, 1, 1, [30], [3, 4])); level("parts", [0, 0.5, -0.5, 0.5]); cut("Split" => 0)
        @test types(0, 1) == types(0, only(setdiff(entities(0), 1))) == Dict(15 => 1) && [types(1, c) for c in entities(1)] == [Dict(1 => 1), Dict(1 => 1)] && measure(1, 1) ≈ 0.5
        A.clear(); halves("bad"); @test accepted(ArgumentError, [(cut, ())]) == []
        for given in ((1:2, rows([-0.5, 0.5])), (1:4, [[-0.5, 0, 0] for _ in 1:4]))
            v = model_view((0, "bad", "NodeData", given...)); @test accepted(ArgumentError, [(cut, ("View" => V.get_index(v),))]) == []
        end
    end
end
end
