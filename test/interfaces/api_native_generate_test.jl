module APINativeGenerateTest
# mesh.generate with nodes, elements and options that were there before, compared with
# Gmsh 4.15.2.
using Test, Tessella
include("api_mesh_common.jl")

lines_of(curve) = collect.(Iterators.partition(only(G.get_elements(1, curve)[3]), 2))
records() = Dict(e => (G.get_nodes(e...), G.get_elements(e...)) for e in A.model.get_entities())
# The same nodes and elements; the elements may have other tags.
same(a, b) = (a[1], a[2][[1, 3]]) == (b[1], b[2][[1, 3]])

# A tetrahedron with tags in no order.
function tetrahedron_model()
    foreach(p -> A.model.add_point(p[2:4]...; tag=p[1]), ((10, 0, 0, 0), (2, 1, 0, 0), (7, 0, 1, 0), (5, 0, 0, 1)))
    foreach(c -> A.model.add_line(c[2], c[3]; tag=c[1]), ((8, 10, 2), (3, 2, 7), (11, 7, 10), (6, 10, 5), (12, 2, 5), (4, 7, 5)))
    for (s, curves) in ((21, [8, 3, 11]), (22, [8, 12, -6]), (23, [3, 4, -12]), (24, [11, 6, -4]))
        A.model.add_curve_loop(curves; tag=s); A.model.add_plane_surface([s]; tag=s)
    end
    A.model.add_surface_loop([21, -22, 23, -24]; tag=30); A.model.add_volume([30]; tag=40)
end

# The faces of the cells that only one cell has are the elements of the Surfaces.
const FACES = Dict(4 => ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)), 5 => ((1, 2, 3, 4), (5, 6, 7, 8), (1, 2, 6, 5), (2, 3, 7, 6), (3, 4, 8, 7), (4, 1, 5, 8)), 2 => ((1, 2), (2, 3), (3, 1)))
function closed(type)
    count = Dict{Vector{UInt64},Int}(); width = Tessella.msh_num_nodes(type); lower = type == 4 ? 2 : type == 5 ? 3 : 1
    for c in Iterators.partition(G.get_elements_by_type(type)[2], width), f in FACES[type]
        k = sort(collect(c[collect(f)])); count[k] = get(count, k, 0) + 1
    end
    outer = Set(sort(collect(c)) for c in Iterators.partition(G.get_elements_by_type(lower)[2], Tessella.msh_num_nodes(lower)))
    return all(in((1, 2)), values(count)) && Set(k for (k, n) in count if n == 1) == outer
end

@testset "a tetrahedron, node by node" begin
    session() do
        tetrahedron_model(); G.generate(3)
        @test G.get_elements() == ([1, 2, 4, 15], [5:13, 14:23, 24:27, 1:4], [[1, 5, 5, 3, 3, 6, 6, 2, 4, 2, 4, 1, 3, 4, 1, 7, 7, 2],
            [5, 4, 1, 5, 3, 4, 7, 4, 1, 7, 2, 4, 5, 7, 1, 7, 6, 2, 6, 5, 3, 6, 7, 5, 2, 6, 4, 4, 6, 3], [4, 6, 2, 7, 3, 6, 4, 5, 4, 5, 7, 1, 6, 4, 5, 7], 1:4])
        @test nodes() == 1:7 && [G.get_node(n)[3:4] for n in 1:7] == [(0, 2), (0, 5), (0, 7), (0, 10), (1, 3), (1, 4), (1, 12)]
        @test G.get_nodes()[2] ≈ [1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0.5, 0.5, 0, 0, 0.5, 0.5, 0.5, 0, 0.5] atol=1e-10
        @test all(n -> isapprox(G.get_node(n)[2], [0.5]; atol=1e-10), 5:7)
        # The tags of all nodes and elements that the mesh generators made count.
        @test (G.get_max_node_tag(), G.get_max_element_tag()) == (15, 82)
        @test A.model.get_boundary([(3, 40)], false, true, false) == [(2, 21), (2, -22), (2, 23), (2, -24)]
        @test closed(4) && measure(3) ≈ 1/6
    end
end

@testset "a given node of a Point is used, a second one is kept" begin
    for only_empty in (0, 1), given in ([], [101], [101, 102])
        session(("Mesh.Renumber", 0), ("Mesh.MeshOnlyEmpty", only_empty)) do
            place_nodes(p) = (G.add_nodes(0, p, given, [0.125, 0, 0, 0.2, 0, 0][1:3length(given)]); G.add_elements_by_type(p, 15, 300 .+ given, given); G.generate(1))
            tetrahedron_model(); isempty(given) || place_nodes(10); G.generate(3)
            volume = isempty(given) ? 1/6 : 7/48; kept = records()
            G.set_size([(0, 10), (0, 2), (0, 7), (0, 5)], 0.35)
            @test records() == kept
            for _ in 1:3
                @test types(3, 40) == Dict(4 => 4)
                @test measure(3) ≈ volume atol=1e-12
                @test closed(4) && G.get_nodes(0, 10) == kept[(0, 10)][1] && G.get_elements(0, 10) == kept[(0, 10)][2]
                used = G.get_elements_by_type(4)[2]
                @test isempty(given) || given[1] in used && isdisjoint(given[2:end], used)
                G.generate(3)
            end
            isempty(given) && return
            # On a square with a structured mesh or not; its corner moves to x = 1/8.
            for structured in (true, false)
                A.clear(); square(n=3, size=0.4); structured || G.remove_constraints([(2, 1)]); place_nodes(1)
                kept = records(); G.set_size([(0, 1)], 0.125)
                @test records() == kept
                G.generate(2); extra = length(given) - 1
                structured && @test types(2, 1) == Dict(2 => 8) && isapprox(G.get_nodes(2, 1)[2], [0.4669211784807215, 0.500000000000488, 0]; atol=3e-11)
                for tags in ((109, 428), (110 - only_empty, 452 - 8only_empty))
                    @test !structured || (G.get_max_node_tag(), G.get_max_element_tag()) == tags .+ extra
                    # Twice the area is the sum over the border.
                    area = sum(c -> (p = place.(c); (p[1][1] * p[2][2] - p[2][1] * p[1][2]) / 2), Iterators.flatten(lines_of.(1:4)))
                    @test measure(2) ≈ area atol=1e-12
                    @test closed(2) && G.get_elements(0, 1) == kept[(0, 1)][2] && all(e -> same(records()[e], kept[e]), [(0, 1); [(1, c) for c in 1:4]]) && all(n -> G.get_node(n)[3:4] == (0, 1), given)
                    G.generate(2)
                end
            end
        end
    end
end

@testset "generated again" begin
    for only_empty in (0, 1), dim in (2, 3)
        session(("Mesh.Renumber", 0), ("Mesh.MeshOnlyEmpty", only_empty)) do
            if dim == 2
                square(n=3, size=0.4)
            else
                A.model.add_box(0, 0, 0, 1, 1, 1; tag=1); foreach(c -> G.set_transfinite_curve(c, 3), entities(1))
                foreach(s -> (G.set_transfinite_surface(s); G.set_recombine(2, s)), entities(2)); G.set_transfinite_volume(1)
            end
            G.generate(dim); first = records(); G.set_size([(0, 1)], 0.125)
            @test records() == first
            for expected in (dim == 2 ? ((10, 44), (11, 68)) : ((28, 128), (29, 192)), dim == 2 ? ((9, 36), (9, 52)) : ((27, 120), (27, 176)))[only_empty+1]
                G.generate(dim); again = records()
                @test (G.get_max_node_tag(), G.get_max_element_tag()) == expected
                @test all(e -> e[1] == dim || same(again[e], first[e]), keys(first))
                @test closed(dim == 2 ? 2 : 5)
                @test measure(dim) ≈ 1 atol=3e-14
                @test Tessella.validate(G.get()).ok
            end
        end
    end
end

@testset "entities with nodes of their own stay" begin
    session(("Mesh.Renumber", 0)) do
        A.model.add_point(0, 0, 0; tag=1); A.model.add_point(1, 0, 0; tag=2); A.model.add_line(1, 2; tag=1); G.set_transfinite_curve(1, 3)
        G.add_nodes(0, 1, [101], [0.125, 0, 0]); G.add_elements_by_type(1, 15, [401], [101])
        A.model.add_discrete_entity(0, 99); G.add_nodes(0, 99, [999], [3, 3, 0]); G.add_elements_by_type(99, 15, [899], [999])
        A.model.add_discrete_entity(1, 98); G.add_nodes(1, 98, [1001, 1002], [2, 0, 0, 3, 0, 0], [0.0, 1]); G.add_elements_by_type(98, 1, [898], [1001, 1002])
        G.generate(1); before = records(); G.set_size([(0, 1)], 0.2)
        @test records() == before
        for dim in (1, 2, 1, 2)
            G.generate(dim)
            @test all(e -> records()[e] == before[e], ((0, 1), (0, 99), (1, 98))) && G.get_node(101) == ([0.125, 0, 0], [], 0, 1)
        end
    end
end

@testset "nodes inside a Volume" begin
    session(("Mesh.Renumber", 0)) do
        # Size 0.2 gives one node inside.
        tetrahedron_model(); G.set_size([(0, p) for p in (2, 5, 7, 10)], 0.2); G.generate(3)
        inside = G.get_nodes(3, 40)[1]
        @test length(nodes()) == 95 && types(3, 40) == Dict(4 => 219) && length(inside) == 1
        @test G.get_node(inside[1])[2:4] == ([], 3, 40) && closed(4) && measure(3) ≈ 1/6
        # A structured Volume uses the nodes of its Surfaces.
        A.clear(); A.model.add_box(0, 0, 0, 1, 1, 1; tag=1); foreach(c -> G.set_transfinite_curve(c, 3), entities(1))
        foreach(G.set_transfinite_surface, entities(2)); G.set_transfinite_volume(1); G.generate(2); old = nodes(); G.generate(3)
        @test old ⊆ nodes() && length(nodes()) == 27 && types(3, 1) == Dict(4 => 48)
    end
end

# The Surfaces 1 (z = 0) and 11 (z = 1 + x), with a node of a Point, of a Curve and of
# neither moved off the plane.
@testset "new nodes of order 2 and 3 are on the plane" begin
    for (order, n, moved) in ((2, 9, [0.25, 0.25, 0]), (3, 25, [0.14583333333333, 0.15625, 0]))
        session(("Mesh.Renumber", 0)) do
            for (k, z) in ((0, zero), (10, x -> 1 + x))
                foreach((i, x, y) -> A.model.add_point(x, y, z(x); tag=k + i), 1:4, (0, 1, 1, 0), (0, 0, 1, 1))
                foreach(i -> (A.model.add_line(k + i, k + mod1(i + 1, 4); tag=k + i); G.set_transfinite_curve(k + i, 3)), 1:4)
                A.model.add_curve_loop(k+1:k+4; tag=k + 1); A.model.add_plane_surface([k + 1]; tag=k + 1); G.set_transfinite_surface(k + 1)
            end
            G.set_recombine(2, 11); G.generate(2)
            G.set_node(G.get_nodes(0, 1)[1][1], [0.0625, 0.03125, 0.25], Float64[]); G.set_node(G.get_nodes(1, 12)[1][1], [1, 0.5, 2.5], [0.5]); G.set_order(order)
            for (s, z) in ((1, zero), (11, x -> 1 + x))
                p = collect.(Iterators.partition(G.get_nodes(2, s)[2], 3))
                @test length(p) == n && all(q -> abs(q[3] - z(q[1])) < 1e-12, p)
                # An edge keeps the place of the Point, the inside of a triangle that of the node.
                s == 1 && @test any(q -> isapprox(q, moved; atol=1e-11), p)
            end
        end
    end
end

# ------------------------------------------------------------- quadrangles only
const COARSE = "Mesh.Algorithm=3;Mesh.MeshSizeMin=10;Mesh.MeshSizeMax=10;Mesh.Smoothing=0;Mesh.Renumber=0;Mesh.RecombineNodeRepositioning=0;Mesh.RecombineOptimizeTopology=0;"
const SQUARE = "Point(1)={0,0,0,10};Point(2)={1,0,0,10};Point(3)={1,1,0,10};Point(4)={0,1,0,10};Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1:4};Plane Surface(1)={1};"

@testset "two Curves between the same Points" begin
    # The full-quad algorithms halve each Curve on its own.
    embedded = SQUARE * """Point(5)={0.3,0.5,0,10};Point(6)={0.7,0.5,0,10};Point(7)={0.5,0.8,0,10};Point(8)={0.5,0.2,0,10};
        Spline(10)={5,7,6};Spline(11)={6,8,5};Curve{10,11} In Surface{1};"""
    border = "Point(1)={0,0,0,10};Point(2)={2,0,0,10};Point(3)={1,0.7,0,10};Point(4)={1,-0.7,0,10};Spline(1)={1,3,2};Spline(2)={2,4,1};Curve Loop(1)={1,2};Plane Surface(1)={1};"
    session() do
        for (text, algorithm, counts) in ((embedded, 2, [2, 2, 2, 2, 4, 4]), (embedded, 3, [2, 2, 2, 2, 4, 4]), (border, 2, nothing))
            A.clear(); open_source("$text Transfinite Curve{:}=3;Recombine Surface{1};$COARSE Mesh.RecombinationAlgorithm=$algorithm;"); G.generate(2)
            type, _, n = G.get_elements(2, 1); edges = Set(minmax(q[k], q[mod1(k + 1, 4)]) for q in Iterators.partition(n[1], 4) for k in 1:4)
            @test type == [3] && all(c -> all(l -> minmax(l...) in edges, lines_of(c)), entities(1))
            @test counts === nothing || length.(lines_of.(entities(1))) == counts
        end
    end
end

@testset "straight quadrangles of order 2 are asked for by an option" begin
    session() do
        source = "Mesh.SecondOrderLinear=1;Point(1)={0,0,0,10};Point(2)={1,0,0,10};Point(3)={0,1,0,10};Line(1)={1,2};Line(2)={2,3};Line(3)={3,1};" *
            "Curve Loop(1)={1,2,3};Plane Surface(1)={1};Transfinite Curve{:}=3;Recombine Surface{1};$COARSE Mesh.RecombinationAlgorithm=3;"
        open_source(source); G.generate(2)
        # The model keeps the option with a copy and with another tag.
        linear(m=A.CURRENT[]) = m.meshing.second_order_linear
        @test types(2, 1) == Dict(3 => 3) && linear() && linear(M._model_mesh_transaction_copy(A.CURRENT[]))
        A.model.set_tag(0, 1, 11)
        @test linear() && A.option("Mesh.SecondOrderLinear") == 1
        A.finalize(); A.initialize()
        @test A.option("Mesh.SecondOrderLinear") == 0 && !linear()
    end
end

# --------------------------------------------------------------------- others
@testset "the name of a homology chain is in the mesh" begin
    session() do
        A.model.add_discrete_entity(1, 1); G.add_nodes(1, 1, 11:14, [0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0])
        G.add_elements_by_type(1, 1, 101:104, [11, 12, 12, 13, 13, 14, 14, 11]); A.model.add_physical_group(1, [1]; tag=10)
        G.reclassify_nodes(); G.add_homology_request("Homology", [10], [], [1])
        @test G.compute_homology() == [(1, 11)]
        @test A.model.get_physical_name(1, 11) == "H_1{10}1" == A.LAST_MESH[].physical_names[(1, 11)]
    end
end

# The number of a lattice cell on the Hilbert curve, by the Gray code of Hamilton's
# "Compact Hilbert Indices".
const HILBERT = M.ModelNativeInitialTet.HilbertIntervals
function hilbert_index(point, entry, axis, bits)
    index = 0
    for level in bits-1:-1:0
        cell = sum(((point[a] >> level) & 1) << (a - 1) for a in 1:3); shift = mod(axis + 1, 3)
        r = (((cell ⊻ entry) >> shift) | ((cell ⊻ entry) << (3 - shift))) & 7; r = r ⊻ (r >> 1) ⊻ (r >> 2)
        index = index << 3 | r
        word = r == 0 ? 0 : 2 * ((r - 1) ÷ 2); word ⊻= word >> 1; entry ⊻= (word << shift | word >> (3 - shift)) & 7
        axis = mod(axis + (r == 0 ? 0 : mod(trailing_ones(isodd(r) ? r : r - 1), 3)) + 1, 3)
    end
    return index
end

@testset "points in the order of a Hilbert curve" begin
    box = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0)); sorted!(order, p, frame) = HILBERT.sort_cell!(order, p, 1, length(order), HILBERT.Frame(frame...), box..., 0)
    for entry in 0:7, axis in 0:2, (bits, rows) in ((1, [8, 3, 5, 1, 7, 2, 6, 4]), (2, [mod(17i + 11, 64) + 1 for i in 0:63]))
        side = 2^bits; lattice = vec([(x, y, z) for x in 0:side-1, y in 0:side-1, z in 0:side-1])[rows]
        points = [(c .+ 0.5) ./ side for c in lattice]; order = Int32.(1:length(points)); sorted!(order, points, (entry, axis))
        @test order == sortperm([hilbert_index(c, entry, axis, bits) for c in lattice])
    end
    order = Int32[2, 1]; sorted!(order, [(0.0, -0.0, 0.0), (0.0, 0.0, 0.0)], (0, 0))
    @test order == [2, 1]
    cloud(n) = [(mod(13i, 1009) / 1009, mod(29i, 1013) / 1013, mod(43i, 1019) / 1019) for i in 1:n]
    @test bytes_of(HILBERT.sort_cell!, Int32.(1:128), cloud(128), 1, 128, HILBERT.Frame(0, 0), box..., 0) == 0
    for n in (1000, 4000)
        @test sort(M.ModelNativeInitialTet.hilbert(cloud(n), n)) == 1:n
        @test bytes_of(M.ModelNativeInitialTet.hilbert, cloud(n), n) <= 8n + 65536
    end
end

end
