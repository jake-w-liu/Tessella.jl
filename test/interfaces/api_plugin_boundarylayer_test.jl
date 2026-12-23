# Plugin BoundaryLayer: layers of quadrangles along Curves, of prisms and hexahedra on Surfaces.
module PluginBoundaryLayerChecks
using Test, Tessella
include("api_plugin_common.jl")
const SQUARE = joinpath(@__DIR__, "..", "fixtures", "bl_unit_square_31.msh")

function layers(; curves="", surfaces="", volumes="", points="", thickness=0.05, size=0.01, ratio=1.2)
    set("BoundaryLayer", "Curves" => curves, "Surfaces" => surfaces, "Volumes" => volumes, "Points" => points,
        "Thickness" => thickness, "Size" => size, "Ratio" => ratio)
    A.plugin.run("BoundaryLayer")
end
ring(n) = [(i, mod1(i + 1, n)) for i in 1:n]
# Every facet lies between two elements or belongs to one element of the boundary.
function conforming(dim)
    facets = Dict{Vector{UInt64},Int}(); boundary = Set{Vector{UInt64}}()
    for (type, _, flat) in zip(G.get_elements()...)
        d = Tessella.Elements.msh_dimension(type)
        for cell in eachcol(reshape(flat, Tessella.Elements.msh_num_nodes(type), :))
            d == dim - 1 && push!(boundary, sort(cell))
            d == dim || continue
            for facet in (dim == 2 ? ring(length(cell)) : A._cut_mesh_faces(type, cell))
                key = sort(cell[collect(facet)]); facets[key] = get(facets, key, 0) + 1
            end
        end
    end
    return all(<=(2), values(facets)) && Set(k for (k, c) in facets if c == 1) == boundary
end
sound(dim, total; atol=1e-12) = consistent() && conforming(dim) && isapprox(measure(dim), total; atol)
places() = Dict(n => place(n) for n in nodes())
# A model without geometry: its boundary elements each have an entity of their own.
function plain(name, dim, points, boundary, elements...; owners=eachindex(boundary))
    A.model.add(name); foreach(t -> A.model.add_discrete_entity(dim - 1, t), unique(owners)); A.model.add_discrete_entity(dim, 2)
    G.add_nodes(dim, 2, 1:length(points), Float64[x for p in points for x in p])
    foreach((t, k, e) -> G.add_elements_by_type(t, 1, [10 + k], collect(e)), owners, eachindex(boundary), boundary)
    foreach(e -> G.add_elements_by_type(2, e[1], e[2], e[3]), elements)
end

@testset "a square of 44 triangles" begin
    session(("Mesh.Renumber", 0)) do
        expected = Dict(1 => 22, 2 => 44, 3 => 12, 15 => 4)
        for (options, change, count) in [((; curves="1"), (), 46), ((; curves="1,4"), (3 => 24,), 58), ((; curves="1, 2 none"), (3 => 24,), 58),
                ((; curves="1", thickness=0.03), (1 => 20, 3 => 8), 41), ((; curves="1", thickness=0.005), nothing, 31), ((; points="1"), nothing, 31), ((;), nothing, 31),
                ((; curves="1", surfaces="999"), nothing, 31),
                # The fan of two triangles at a Point is contracted; the one of a single triangle is not.
                ((; curves="1,4", points="1"), (2 => 42, 3 => 24), 57), ((; curves="1,2", points="2"), (2 => 42, 3 => 24), 57), ((; curves="1,4", points="4"), (3 => 24,), 58)]
            A.open(SQUARE); before, old, kept = state(), places(), Set(G.get_elements(2, 1)[2][1]); layers(; surfaces="1", options...)
            @test length(nodes()) == count && sound(2, 1)
            if change === nothing
                @test state() == before
            else
                @test types() == merge(expected, Dict(change)) && all(n -> place(n) == old[n], 1:4)
                triangles = G.get_elements(2, 1)[2][1]
                @test issubset(triangles, kept) && minimum(G.get_element_qualities(triangles, "minSICN")) > 0
            end
        end
        A.open(SQUARE); old = places(); layers(; curves="1", surfaces="1")
        @test [sum(length, G.get_elements(1, c)[2]) for c in 1:4] == [4, 7, 4, 7] && all(n -> place(n) == old[n], [1, 2, 5, 6, 7])
        @test all(n -> 0 < place(n)[2] < 0.04, 38:46) && minimum(G.get_element_qualities(G.get_elements(2, 1)[2][1], "minSICN")) > 0.8
        A.open(SQUARE)
        for bad in ((; thickness=0.0), (; ratio=1e-300), (; thickness=2.0, size=2.0))
            before = state(); @test_throws ArgumentError layers(; curves="1", surfaces="1", bad...); @test state() == before
        end
        @test length(A._bl_layer_offsets(58 * 0.01, 0.01, 1.0, "test")) == 58
        @test accepted(ArgumentError, [(A._bl_layer_offsets, (0.02, 0.01, 0.5, "test")), (A._bl_layer_offsets, (2.0, 1e-5, 1.0, "test"))]) == []
        for (order, kinds, count) in ((2, [15, 8, 9, 10], 159), (3, [15, 26, 21, 36], 340))
            A.open(SQUARE); G.set_order(order); before = state()
            @test_throws ArgumentError layers(; curves="1", surfaces="1", thickness=2.0, size=2.0); @test state() == before
            layers(; curves="1", surfaces="1")
            @test types(2) == Dict(kinds[3] => 44, kinds[4] => 12) && types(1, 1) == Dict(kinds[2] => 4) && Set(keys(types())) == Set(kinds)
            @test length(nodes()) == count && consistent() && isapprox(measure(2), 1; atol=1e-12) && Tessella.validate(G.get(); certify_jacobians=true).ok
        end
    end
end

@testset "sides, scales, planes and other Surfaces" begin
    session(("Mesh.Renumber", 0)) do
        for (scale, angle, skew) in ((1e-16, 0.31, 0.0), (1e-10, 0.31, 0.0), (1.0, 0.0, 0.5), (1e12, 0.8, -0.25))
            s, c = sincos(angle); A.clear()
            plain("parallelogram", 2, [(scale * (c * x - s * y), scale * (s * x + c * y), 0) for (x, y) in ((0, 0), (1, 0), (1 + skew, 1), (skew, 1))], ring(4), (3, [21], 1:4))
            old = places(); layers(; curves="1", surfaces="2", thickness=0.05scale, size=0.01scale)
            @test length(nodes()) == 10 && conforming(2)
            for n in 1:2, (k, width) in enumerate((0.01, 0.022, 0.0364))
                x, y = (place(4 + 3(n - 1) + k) .- old[n]) ./ scale
                @test c * y - s * x ≈ width && isapprox(c * x + s * y, width * skew; atol=1e-14)
            end
            # The lines of a side run from its start to its end.
            for side in (2, 4)
                a, b = eachrow(reshape(reduce(vcat, G.get_elements(1, side)[3]), 2, :))
                @test allunique(a) && allunique(b) && length(a) == 4 && setdiff(a, b) == [side] && setdiff(b, a) == [mod1(side + 1, 4)]
            end
        end
        A.clear(); plain("upright", 2, [(1e8 + x, 1e8, z) for (x, z) in ((0, 0), (1, 0), (1, 1), (0, 1))], ring(4), (2, [21, 22], [1, 2, 3, 1, 3, 4]))
        layers(; curves="1", surfaces="2"); @test types() == Dict(1 => 10, 2 => 2, 3 => 3) && length(nodes()) == 10 && conforming(2) && measure(2) ≈ 1
        A.clear(); plain("disk", 2, [(0, 0, 0); [(cospi(i / 4), sinpi(i / 4), 0) for i in 0:7]], [a .+ 1 for a in ring(8)], (2, 201:208, [k for (a, b) in ring(8) for k in (1, a + 1, b + 1)]); owners=ones(Int, 8))
        layers(; curves="1", surfaces="2", thickness=0.1, size=0.02); @test types() == Dict(1 => 8, 2 => 8, 3 => 24) && length(nodes()) == 33 && sound(2, 2sqrt(2))
        # The Surface on the other side of the Curve stays as it is.
        A.clear(); plain("shared", 2, [(0, 0, 0), (1, 0, 0), (0, 1, 0), (2, 0, 0), (1, 1, 0)], [(2, 3)], (2, [2], [2, 4, 5])); A.model.add_discrete_entity(2, 1); G.add_elements_by_type(1, 2, [1], [1, 2, 3])
        before = G.get_elements(2, 2); layers(; curves="1", surfaces="1"); @test G.get_elements(2, 2) == before && types(2, 1) == Dict(2 => 1, 3 => 3)
        # A concave quadrangle is no cell of a layer.
        @test !A._bl_cell_positive([0.0 1 0.2 0; 0 0 0.2 1; 0 0 0 0], 1:4, (0.0, 0.0, 1.0))
        A.clear(); A.model.occ.add_rectangle(0, 0, 0, 1, 1); A.model.occ.synchronize(); A.option("Mesh.MeshSizeMin", 0.25); A.option("Mesh.MeshSizeMax", 0.25); G.generate(2)
        before = types(); layers(; curves="1", surfaces="1"); @test types() == merge(before, Dict(1 => before[1] + 6, 3 => 12)) && sound(2, 1)
    end
end

# ------------------------------------------------------------------ Surfaces
# Opens a mesh file of version 2.2: nodes (tag, x, y, z), elements (tag, type, physical group, entity, nodes...).
function open_mesh(points, elements)
    mktempdir() do directory
        path = joinpath(directory, "wall.msh")
        write(path, "\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n", "$(length(points))\n", (join(p, " ") * "\n" for p in points)..., "\$EndNodes\n\$Elements\n$(length(elements))\n",
            (join((e[1], e[2], 2, e[3:end]...), " ") * "\n" for e in elements)..., "\$EndElements\n")
        A.open(path)
    end
end
# Tags with gaps, a wall that looks inwards and a side line that ends at the wall.
corner(h=1) = [(11, 0, 0, 0), (12, h, 0, 0), (13, 0, h, 0), (14, 0, 0, h)]
const TETRAHEDRON = [(601, 1, 4, 41, 14, 11), (602, 1, 4, 42, 12, 14), (603, 1, 4, 43, 13, 14), (701, 2, 7, 31, 11, 13, 12), (702, 2, 7, 32, 11, 12, 14),
    (703, 2, 7, 33, 12, 13, 14), (704, 2, 7, 34, 13, 11, 14), (901, 4, 9, 71, 11, 12, 13, 14)]
const CUBE = [(k, x, y, z) for (k, (x, y, z)) in enumerate(((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)))]
const HEXAHEDRON = [(11, 3, 7, 31, 1, 2, 3, 4), (12, 3, 7, 32, 5, 6, 7, 8), (13, 3, 7, 33, 1, 2, 6, 5), (14, 3, 7, 34, 2, 3, 7, 6), (15, 3, 7, 35, 3, 4, 8, 7),
    (16, 3, 7, 36, 4, 1, 5, 8), (21, 5, 9, 71, 1, 2, 3, 4, 5, 6, 7, 8)]
const PYRAMID = [(11, 3, 7, 31, 1, 2, 3, 4), (12, 2, 7, 32, 1, 2, 5), (13, 2, 7, 33, 2, 3, 5), (14, 2, 7, 34, 3, 4, 5), (15, 2, 7, 35, 4, 1, 5), (21, 7, 9, 71, 1, 2, 3, 4, 5)]
walls(surfaces; thickness=0.15, size=0.05, ratio=2.0, options...) = layers(; surfaces, thickness, size, ratio, options...)
volume(tag) = only(G.get_element_qualities([tag], "volume"))

@testset "one cell with layers on its faces" begin
    session(("Mesh.Renumber", 0)) do
        # Nodes, types and number of elements, and the volume of the first element, which shrinks.
        for (points, elements, faces, count, kinds, core, total) in [
                (corner(), TETRAHEDRON, "31", 10, Dict(4 => 1, 6 => 2), 0.85^3 / 6, 1 / 6), (corner(), TETRAHEDRON, "31,32,33,34", 12, Dict(4 => 1, 6 => 8), nothing, 1 / 6),
                (CUBE, HEXAHEDRON, "31", 16, Dict(5 => 3), 0.85, 1), (CUBE, HEXAHEDRON, "31,33", 20, Dict(5 => 5), 0.85^2, 1), (CUBE, HEXAHEDRON, "31,32,33,34,35,36", 24, Dict(5 => 13), 0.7^3, 1),
                ([CUBE[1:4]; (5, 0.5, 0.5, 1)], PYRAMID, "31", 13, Dict(7 => 1, 5 => 2), nothing, 1 / 3)]
            open_mesh(points, elements); before = state(); walls(faces; volumes="999"); @test state() == before
            walls(faces; volumes="71"); @test length(nodes()) == count && types(3) == kinds && sound(3, total; atol=1e-13)
            @test core === nothing || isapprox(volume(elements[end][1]), core; atol=1e-13)
            @test A.model.get_entities_for_physical_group(3, 9) == [71]
        end
        open_mesh(corner(), TETRAHEDRON); walls("31")
        @test only(G.get_elements(2, 31)[3]) == [11, 13, 12] && [sum(length, G.get_elements(2, t)[2]) for t in 31:34] == [1, 3, 3, 3] && [sum(length, G.get_elements(1, t)[2]) for t in 41:43] == [3, 3, 3]
        @test sort([place(n)[3] for n in G.get_nodes(1, 41)[1] if n > 14]) ≈ [0.05, 0.15]
        open_mesh(CUBE, HEXAHEDRON); before = state(); @test_throws ArgumentError walls("31,32"; thickness=0.6, size=0.6); @test state() == before
        for scale in (1e-7, 1e5)
            open_mesh(corner(scale), TETRAHEDRON); walls("31"; thickness=0.15scale, size=0.05scale); walls("31"; thickness=0.01scale, size=0.01scale)
            @test conforming(3) && isapprox(measure(3) / scale^3, 1 / 6; rtol=1e-12)
        end
        # A wall between two Volumes needs the one that gets the layers.
        open_mesh([corner(); (15, 0, 0, -1)], [TETRAHEDRON; (705, 2, 8, 35, 11, 13, 15); (706, 2, 8, 36, 13, 12, 15); (707, 2, 8, 37, 12, 11, 15); (902, 4, 10, 72, 11, 13, 12, 15)])
        below = G.get_elements(3, 72); @test_throws ArgumentError walls("31")
        walls("31"; volumes="71"); @test G.get_elements(3, 72) == below && isapprox(measure(3, 71), 1 / 6; atol=1e-13) && only(G.get_elements(2, 31)[3]) == [11, 13, 12]
        A.option("Mesh.SecondOrderLinear", 1)
        for (points, elements, kinds, total) in ((corner(), TETRAHEDRON, [8, 9, 10, 11, 13], 1 / 6), (CUBE, HEXAHEDRON, [10, 12], 1))
            open_mesh(points, elements); G.set_order(2); walls("31")
            @test sort(collect(keys(types()))) == kinds && sum(Base.values(types(3))) == 3 && consistent() && isapprox(measure(3), total; atol=1e-12)
            @test A.model.get_entities_for_physical_group(3, 9) == [71]
        end
    end
end

@testset "a box of tetrahedra" begin
    session(("Mesh.Renumber", 0), ("Mesh.MeshSizeMax", 0.6), ("Mesh.Optimize", 0)) do
        A.model.occ.add_box(0, 0, 0, 1, 1, 1); A.model.occ.synchronize(); G.generate(3)
        old, wall = only(G.get_elements(3, 1)[2]), only(G.get_elements(2, 5)[2]); walls("5"; thickness=0.03, size=0.01, ratio=1.0)
        kinds, tags, _ = G.get_elements(3, 1); @test kinds == [4, 6] && tags[1] == old && length(tags[2]) == 3length(wall) && sound(3, 1)
        @test minimum(G.get_element_qualities(reduce(vcat, tags), "minDetJac")) > 0
    end
end
end
