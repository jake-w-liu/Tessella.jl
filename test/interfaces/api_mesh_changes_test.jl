# Changes of the current mesh: places, tags, order and orientation of nodes and
# elements, their removal, transforms, and what moves with them. Expected values
# are Gmsh 4.15.2's.
module MeshChangeTests
using Test, LinearAlgebra, Tessella
include("api_mesh_common.jl")

const N = UInt64
const SHIFT = [1.0 0 0 0; 0 1 0 0; 0 0 1 3; 0 0 0 1]
connection(type, tag=-1) = G.get_elements_by_type(type, tag)[2]

@testset "places, tags and order" begin
    session() do
        install(tetrahedron())
        G.set_node(2, [4.0, 5, 6])
        @test nodes() == 1:4 && G.get_nodes()[2][1:6] == [0, 0, 0, 4, 5, 6]
        @test accepted(ErrorException("Unknown node 5"), Any[(G.set_node, (5, [0, 0, 0.0]))]) == []
        G.renumber_nodes()
        @test nodes() == 1:4
        G.renumber_nodes([1, 3], [3, 1])
        @test G.get_nodes()[2] == [0, 1, 0, 4, 5, 6, 0, 0, 0, 0, 0, 1] && connection(1) == [3, 2]
        before = state()
        G.renumber_elements(); G.renumber_elements([1], [1])
        @test state() == before
        @test accepted(ArgumentError, Any[[(G.set_node, a) for a in ((1, [0, 0, 0.0], [0.5]), (1, [0, 0, NaN]), (1, [0.0, 0]))];
            [(G.renumber_nodes, a) for a in (([1], [99]), ([1, 2], [3, 3]), ([1, 2], [2]))];
            [(G.renumber_elements, a) for a in (([1], [2]), ([1, 2], [2, 1]))]]) == []
    end
    session() do
        square(n=3); G.generate(2)
        G.set_node(9, [0.4, 0.4, 0.0])
        @test G.get_node(9)[[1, 3, 4]] == ([0.4, 0.4, 0.0], 2, 1)
        old = [G.get_node(n) for n in 1:9]
        G.renumber_nodes(collect(1:9), collect(9:-1:1))
        @test [G.get_node(n) for n in 9:-1:1] == old && G.get_element(1) == (15, [9], 0, 1)
        # New tags leave the elements in place; a new order leaves the tags with them.
        stored, first = connection(2), G.get_element(13)[2]
        G.renumber_elements([13, 14], [14, 13])
        @test connection(2) == stored && G.get_element(14)[2] == first
        reordered() = (tags = G.get_elements_by_type(2, 1)[1]; G.reorder_elements(2, 1, collect(7:-1:0)); (tags, G.get_elements_by_type(2, 1)[1]))
        a, b = reordered()
        @test b == reverse(a) && reshape(connection(2), 3, :) == reshape(stored, 3, :)[:, end:-1:1]
        reordered()
        @test connection(2) == stored
        @test accepted(ArgumentError, Any[[(G.reorder_elements, a) for a in ((2, 1, [0, 1]), (2, 1, [1, 2, 3]), (2, 99, 0:7), (1, 1, [0]))];
            (G.get_ghost_elements, (2, 99)); (G.relocate_nodes, (2, 99)); (G.rebuild_node_cache, (1.5,))]) == []
        # Nothing to do on a mesh without partitions, nodes to weld or errors.
        @test G.get_ghost_elements(2, 1) == ([], []) && G.get_last_entity_error() == [] && G.get_last_node_error() == []
        before = state()
        for f in (G.unpartition, G.rebuild_node_cache, G.rebuild_element_cache, G.reclassify_nodes)
            f()
        end
        @test state() == before
        G.relocate_nodes(-1, 3)             # -1: every entity, whatever the tag
        @test place(1) ≈ [0.5, 0.5, 0] atol = 2e-11     # node 9 of the start, back at its parameters
        G.relocate_nodes(); G.relocate_nodes(2, 1)
        @test nodes() == 9:-1:1
    end
end

@testset "numbering a new mesh again changes nothing, physical: $physical" for physical in (false, true)
    session() do
        square(n=3)
        physical && A.model.add_physical_group(2, [1]; tag=7)
        G.generate(2)
        before = state()
        @test before[3:4] == (9 + physical, 20)     # Gmsh takes a node tag to save part of a mesh
        G.renumber_nodes(); G.renumber_elements()
        @test state() == before
    end
end

@testset "orientation, duplicates and removal of elements" begin
    session() do
        install(tetrahedron())
        turned = ([2, 1], [1, 3, 2], [2, 1, 3, 4])
        all_cells() = (connection(1), connection(2), connection(4))
        start = all_cells()
        G.reverse_elements([1])
        @test all_cells() == (turned[1], start[2:3]...)
        G.reverse_elements([1, 2, 3])
        @test all_cells() == (start[1], turned[2:3]...)
        G.reverse()
        @test all_cells() == (turned[1], start[2:3]...)
        # A selection of entities needs entities.
        @test accepted(ArgumentError, Any[[(G.reverse_elements, (a,)) for a in ([4], [true], 2)]; (G.reverse, ([(2, 1)],)); (G.remove_elements, (2, 1));
            (G.get_duplicate_nodes, ([(2, 1)],)); (G.remove_duplicate_elements, ())]) == []
        @test G.get_duplicate_nodes() == []
        install(Tessella.Mesh([0.0 1 0 0; 0 0 1 0; 0 0 0 0]; segs=cells(2, 1, 2), tris=cells(3, 1, 2, 3), tets=cells(4, 1, 2, 3, 4)))
        @test G.get_duplicate_nodes() == [1, 4]
        for _ in 1:2
            G.remove_duplicate_nodes()      # the first of them stays
            @test nodes() == 1:3 && connection(4) == [1, 2, 3, 1] && G.get_duplicate_nodes() == []
        end
        # Nodes are one within 2e-8 of the size of the model, here √2, as in Gmsh.
        for (gap, kept) in ((2.7e-8, 1:3), (2.9e-8, 1:4))
            install(Tessella.Mesh([0.0 1 0 gap; 0 0 1 0; 0 0 0 0]; tets=cells(4, 1, 2, 3, 4))); G.remove_duplicate_nodes()
            @test nodes() == kept
        end
        G.clear(); A.model.add_discrete_entity(1, 1); A.model.add_discrete_entity(2, 1)
        G.add_nodes(2, 1, 1:3, [0, 0, 0, 1, 0, 0, 0, 1, 0])
        G.add_elements_by_type(1, 1, [7, 8, 9], [1, 2, 1, 2, 2, 1])
        G.add_elements_by_type(1, 2, 10:13, [1, 2, 3, 1, 2, 3, 2, 3, 1, 1, 3, 2])
        for _ in 1:2
            G.remove_duplicate_elements()   # also those listed from another corner; the others get new tags
            @test G.get_elements_by_type(1) == ([1], [1, 2]) && G.get_elements_by_type(2) == ([2], [1, 2, 3])
        end
    end
    session() do
        square(n=3); G.generate(2)
        before = state()
        G.reverse([(2, 1)])
        @test connection(2)[1:6] == [1, 8, 5, 8, 9, 5] && connection(1)[1:4] == [1, 5, 5, 2]
        G.reverse([(1, 1), (0, 1)])
        @test connection(2)[1:6] == [1, 8, 5, 8, 9, 5] && connection(1)[1:4] == [5, 1, 2, 5]
        G.reverse([(2, 1), (1, 1)])
        @test state() == before
        @test [G.get_duplicate_nodes(e...) for e in ((), ([(1, 1)],), ([(2, 1)],))] == [[], [], []]
        G.remove_elements(2, 1, [13])
        @test G.get_elements_by_type(2, 1)[1] == 14:20 && nodes() == 1:9
        unknown = Any[(G.remove_elements, (2, 99)), (G.reverse, ([(2, 99)],)), (G.get_duplicate_nodes, ([(2, 99)],))]
        @test accepted(ArgumentError, Any[[(G.remove_elements, a) for a in ((2, 1, [0]), (2, 1, 7), (1, 1, [14]), (0, 1, [14]), (0, 99))]; unknown]) == []
        G.remove_elements(2, 1)             # the nodes stay
        @test isempty(connection(2)) && nodes() == 1:9
        G.remove_elements(0, 1); G.generate(2)
        @test G.get_element(1) == (15, [2], 0, 2) && isempty(types(0, 1)) && G.get_max_element_tag() == 36
        G.clear()
        @test (G.remove_elements(2, 1), G.reverse([(2, 1)]), G.get_duplicate_nodes([(2, 1)])) == (nothing, nothing, [])
        @test accepted(ArgumentError, unknown) == []
    end
end

# Clears `selection` and returns the entities that lost their mesh.
volume_of_corners() = sum(M._extrude_cell_signed_volume(reshape(G.get_nodes()[2], 3, :), Int32.(indexin(c, nodes())[:, :]), 1, 4)
    for c in Iterators.partition(G.get_elements_by_type(4)[2], 4))
function cleared(selection)
    before = records()
    G.clear(selection)
    after = records()
    changed = sort!([e for e in keys(before) if before[e] != after[e]])
    @test keys(after) == keys(before) && all(after[e] == (NO_NODES, NO_ELEMENTS) for e in changed) && consistent()
    return changed
end

@testset "an entity is cleared when nothing above it has elements" begin
    curves = [(1, t) for t in 1:4]
    # In the order of the list; what is left are `count` of 9 nodes.
    for (selection, changed, count) in (([(1, 1), (0, 1)], [], 9), ([(0, 1)], [], 9), ([(1, 1)], [], 9), ([(2, 1)], [(2, 1)], 8),
            ([(2, 1), (1, 1), (0, 1)], [(1, 1), (2, 1)], 7), ([(2, 1), (1, 1)], [(1, 1), (2, 1)], 7), ([(0, 1), (1, 1), (2, 1)], [(2, 1)], 8),
            ([(1, 1), (0, 1), (2, 1)], [(2, 1)], 8), ([(2, 1); curves; (0, 1)], [(0, 1); curves; (2, 1)], 3),
            ([(2, 1), (1, 1), (0, 1), (1, 4), (0, 1)], [(0, 1), (1, 1), (1, 4), (2, 1)], 5))
        session() do
            square(n=3); G.generate(2)
            @test accepted(ArgumentError, Any[(G.clear, ([(2, 1), (1, 1), (1, 99)],))]) == []
            @test cleared(selection) == changed && length(nodes()) == count
        end
    end
    for (selection, changed) in (([(0, 1)], []), ([(1, 1), (0, 1)], [(0, 1), (1, 1)]), ([(0, 1), (1, 1)], [(1, 1)]))
        session() do                                    # discrete entities
            foreach(t -> A.model.add_discrete_entity(0, t), 1:2)
            A.model.add_discrete_entity(1, 1, [1, 2])
            G.add_nodes(0, 1, [101], [0.0, 0, 0]); G.add_nodes(0, 2, [102], [1.0, 0, 0]); G.add_nodes(1, 1, [202], [0.5, 0, 0], [0.5])
            G.add_elements_by_type(1, 15, [401], [101]); G.add_elements_by_type(2, 15, [402], [102])
            G.add_elements_by_type(1, 1, [501, 502], [101, 202, 202, 102])
            @test cleared(selection) == changed
        end
    end
    for (selection, changed) in (([(2, 1), (1, 1), (0, 1)], []), ([(3, 1), (2, 1), (1, 1)], [(2, 1), (3, 1)]),
            ([(2, 1), (3, 1)], [(3, 1)]), ([(3, 1), (2, 1)], [(2, 1), (3, 1)]))
        session(("Mesh.Renumber", 0)) do                # a cube of 6 tetrahedra
            open_source(sweep(1, 1; recombine=false) * "Physical Surface(7)={1};")
            G.generate(3)
            @test types(3) == Dict(4 => 6)
            @test volume_of_corners() ≈ 1 atol = 2eps() rtol = 0
            before = G.get_nodes()
            @test cleared(selection) == changed && G.get_nodes() == before
        end
    end
end

@testset "affine transforms" begin
    form = (2.0, 0, 0, 1, 0, 3, 0, -2, 0, 0, 4, 0.5)
    last_row = (0.0, 0, 0, 1)
    A.finalize()
    @test accepted(ArgumentError, Any[(G.affine_transform, (form,))]; kept=Returns(0)) == []
    session() do
        @test accepted(ArgumentError, Any[(G.affine_transform, (form,)), (G.affine_transform, (form, [(3, 1)]))]) == []
        start = tetrahedron()
        fields(m) = [getfield(m, k) for k in (:segs, :tris, :tets, :seg_tag, :tri_tag, :tet_tag)]
        for args in ((form,), ((form..., last_row...), Int32[]), (permutedims(reshape([form..., last_row...], 4, 4)),))
            install(start)
            moved = G.affine_transform(args...)
            @test moved.coords == [2, 3, 4] .* start.coords .+ [1, -2, 0.5] && fields(moved) == fields(start)
            foreach(v -> fill!(v, 1), [fields(moved); [moved.coords]])      # the result is the caller's
            @test G.get().coords == [2, 3, 4] .* start.coords .+ [1, -2, 0.5] && fields(G.get()) == fields(start)
        end
        @test accepted(ArgumentError, Any[(G.affine_transform, a) for a in ((form[1:11],), ((form..., 0.0),), (ones(3, 3),), ((0.0, 0, 0, 0, form[5:12]...),), ((Inf, form[2:12]...),),
            ((true, form[2:12]...),), ((floatmax(), 0.0, 0, floatmax(), form[5:12]...),), ((form..., 0.0, 0, 0, 2),), ("identity",), (form, [(3, 99)]), (form, 1))]) == []
    end
    # The nodes of an entity move alone, its boundary stays.
    session() do
        square(n=3); G.generate(2)
        z() = G.get_nodes()[2][3:3:end]
        G.affine_transform(SHIFT, [(1, 1)])
        @test z() == [0, 0, 0, 0, 3, 0, 0, 0, 0]
        G.affine_transform(2I - SHIFT, [(1, 1), (1, 2)])
        @test z() == [0, 0, 0, 0, 0, -3, 0, 0, 0]
        @test accepted(ArgumentError, Any[(G.affine_transform, (SHIFT, a)) for a in ([(1, 99)], [(4, 1)], [(1, true)], [1.5])]) == []
    end
end

@testset "a box: mirrored, refined, cleared and filled again" begin
    session(("Mesh.MeshSizeMax", 0.5)) do
        A.model.add_box(0, 0, 0, 1, 1, 1; tag=1)
        cad = A.model.get_entities()
        first = G.generate(3)
        # Cells of a mirrored mesh are turned to keep their volume positive.
        mirrored = G.affine_transform((-1.0, 0, 0, 2, 0, 1, 0, 3, 0, 0, 1, 4))
        @test mirrored.coords == [-1, 1, 1] .* first.coords .+ [2, 3, 4]
        @test mirrored.tets == first.tets[[2, 1, 3, 4], :] && mirrored.tris == first.tris[[1, 3, 2], :]
        @test measure(3) ≈ 1 atol = 1e-12
        # The CAD does not move; the box of the model holds the nodes too, as in Gmsh.
        @test A.model.get_bounding_box(3, 1) == (0, 0, 0, 1, 1, 1) && A.model.get_bounding_box(-1, -1) == (0, 0, 0, 2, 4, 5)
        G.clear()
        @test accepted(ArgumentError, Any[(G.refine, ()), (G.get, ())]) == [] && A.model.get_entities() == cad
        again = G.generate(3)
        @test again.coords == first.coords && again.tets == first.tets

        base, count = types(), length(nodes())
        edges = Set(minmax(e...) for e in Iterators.partition(G.get_element_edge_nodes(4), 2))
        refined = G.refine()                # a node on each edge, 2, 4 or 8 parts of each cell
        fine = types()
        @test length(nodes()) == count + length(edges) && all(fine[t] == n * base[t] for (t, n) in ((1, 2), (2, 4), (4, 8)))
        @test measure(3) ≈ 1 atol = 1e-12
        fill!(refined.coords, 17)
        @test maximum(G.get().coords) == 1
        @test accepted(ArgumentError, Any[(() -> G.refine(max_nodes=length(nodes())), ()), (() -> G.refine(max_cells=8fine[4]), ()), (() -> G.refine(max_nodes=true), ()),
            (G.clear, ([(3, 99)],)), (G.clear, (1,))]) == []
        faces() = [(G.get_nodes(d, t), G.get_elements(d, t)[1:2]) for (d, t) in cad if d < 3]
        kept = faces()
        @test cleared([(2, 1), (1, 1), (0, 1)]) == [] && cleared([(3, 1)]) == [(3, 1)]
        G.generate(3)                       # from the refined faces
        @test faces() == kept && types()[4] > fine[4] ÷ 2
        @test measure(3) ≈ 1 atol = 1e-12
        # As in Gmsh, nodes move even when that turns tetrahedra over.
        before = [G.get_nodes(2, t) for t in 1:6]
        G.affine_transform([1.0 0 0 0; 0 1 0 0; 0 0 1 50; 0 0 0 1], [(2, 1)])
        after = [G.get_nodes(2, t) for t in 1:6]
        @test after[2:6] == before[2:6] && !isempty(before[1][1]) && after[1][2][3:3:end] == before[1][2][3:3:end] .+ 50
    end
end

@testset "periodic Curves follow the mesh" begin
    session() do
        square(size=0.5)
        G.set_periodic(1, [2], [4], (1.0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1))
        G.generate(2)
        pairs() = (p = G.get_periodic_nodes(1, 2); [(place(s), place(m)) for (s, m) in zip(p.slave_nodes, p.master_nodes)])
        before = state(), pairs()
        G.affine_transform((1.0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0))
        @test (state(), pairs()) == before && length(pairs()) == 3
        G.refine()
        # Gmsh cuts both Curves on its own: (slave y, master y) differ in the last digits.
        y = [(0.0, 0.0), (0.25000000000007233, 0.2500000000010296), (0.5, 0.500000000002059), (0.75, 0.7500000000008381), (1.0, 1.0)]
        found = sort!(pairs())
        @test all(s[[1, 3]] == m[[1, 3]] + [1, 0] for (s, m) in found) && length(found) == 5
        @test [s[2] for (s, _) in found] ≈ first.(y) atol = (Sys.ARCH === :x86_64 ? 1e-15 : 1e-12)
        @test [m[2] for (_, m) in found] ≈ last.(y) atol = (Sys.ARCH === :x86_64 ? 1e-15 : 1e-12)
        relation, apart = G.get_periodic_nodes(1, 2), [s - m for (s, m) in pairs()]
        G.affine_transform((0.0, -1, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0))
        @test G.get_periodic_nodes(1, 2) == relation && [s - m for (s, m) in pairs()] == [[-y, x, z] for (x, y, z) in apart]
        G.clear()                           # keeps the relation, without nodes
        @test pairs() == []
        G.generate(2)
        @test length(pairs()) == 3
    end
end

@testset "parameters stay with the node when its entity changes" begin
    # Gmsh's vertices keep the type they were made with: parameters of the
    # Surface, of the Curve, or none.
    session() do
        square(); A.model.add_plane_surface([1]; tag=2)
        G.add_nodes(2, 1, 101:107, [0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0.4, 0.4, 0, 0.6, 0.7, 0, 2, 2, 0], collect(0.1:0.1:1.4))
        G.add_elements_by_type(1, 2, [111, 112], [101, 102, 105, 102, 103, 105])
        G.add_elements_by_type(1, 1, [121], [101, 102]); G.add_elements_by_type(1, 15, [131], [101])
        G.reclassify_nodes()
        G.set_node(102, [4.0, 5, 6], [0.65]); G.set_node(101, [4.0, 5, 6], [0.75, 0.85])
        @test [G.get_node(n) for n in (102, 101)] == [([4, 5, 6], [0.65, 0.4], 1, 1), ([4, 5, 6], [0.75, 0.85], 0, 1)]
        G.relocate_nodes(1, 1); G.relocate_nodes(0, 1)
        @test [G.get_node(n) for n in (102, 101)] == [([0.65, 0, 0], [0.65, 0.4], 1, 1), ([0, 0, 0], [0.75, 0.85], 0, 1)]
    end
    session() do
        square()
        G.add_nodes(2, 1, [11], [0.2, 0, 0], [0.25, 0.5]); G.add_nodes(1, 1, [12], [0.6, 0, 0], [0.75]); G.add_nodes(1, 1, [13], [0.8, 0, 0])
        G.add_elements_by_type(1, 1, [21, 22], [11, 12, 12, 13])
        G.reclassify_nodes()
        @test G.get_nodes(1, 1) == ([11, 12, 13], [0.2, 0, 0, 0.6, 0, 0, 0.8, 0, 0], [0.25, 0.75])
        @test [G.get_node(n)[2:4] for n in 11:13] == [([0.25, 0.5], 1, 1), ([0.75], 1, 1), ([], 1, 1)]
        G.relocate_nodes(1, 1)
        @test [G.get_node(n)[1:2] for n in 11:13] == [([0.25, 0, 0], [0.25, 0.5]), ([0.75, 0, 0], [0.75]), ([0.8, 0, 0], [])]
    end
    # set_node writes as many parameters as the node has.
    for original in (Float64[], [0.25], [0.25, 0.75]), supplied in (Float64[], [0.6], [0.6, 0.8], [0.6, 0.8, 0.9])
        session() do
            dim = max(1, length(original))
            A.model.add_discrete_entity(dim, 1)
            G.add_nodes(dim, 1, [111], [1.0, 2, 3], original)
            G.set_node(111, [4.0, 5, 6], supplied)
            n = min(length(original), length(supplied))
            @test G.get_node(111) == ([4, 5, 6], [supplied[1:n]; original[n+1:end]], dim, 1)
        end
    end
end

# ------------------------------------------------------------- orientation
function cube()
    foreach(p -> A.model.add_point(p...), ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)))
    foreach(e -> A.model.add_line(e...), ((1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 5), (1, 5), (2, 6), (3, 7), (4, 8)))
    for (t, loop) in enumerate(([1, 2, 3, 4], [5, 6, 7, 8], [1, 10, -5, -9], [2, 11, -6, -10], [3, 12, -7, -11], [4, 9, -8, -12]))
        A.model.add_curve_loop(loop; tag=t); A.model.add_plane_surface([t]; tag=t)
    end
    A.model.add_surface_loop([-1, 2, 3, 4, 5, 6]; tag=1); A.model.add_volume([1]; tag=1)
end
# '+': all triangles of the Surface point away from `c`, '-': none does, '0': no mesh.
sides(c=[0.5, 0.5, 0.5]) = join(map(1:6) do s
    kinds, _, n = G.get_elements(2, s)
    isempty(kinds) && return '0'
    out = [det(reduce(hcat, place.(t[1:3])) .- c) > 0 for t in Iterators.partition(only(n), only(kinds) == 2 ? 3 : 6)]
    all(out) ? '+' : any(out) ? '?' : '-'
end)

@testset "turned Surfaces stay turned in later generations" begin
    calls = Dict('2' => (G.generate, 2), '3' => (G.generate, 3), 'o' => (G.set_outward_orientation, 1), 'q' => (G.set_order, 2),
        'r' => (G.set_reverse, 2, 2, true), 'v' => (G.reverse, [(2, 3)]))
    # Surface 1 of the cube has an inward normal.
    for (sequence, expected) in ("3o3" => ["-+++++", "++++++", "++++++"], "2o3" => ["-+++++", "++++++", "++++++"],
            "3o23" => ["-+++++", "++++++", "++++++", "++++++"], "o3" => ["000000", "-+++++"], "3qo3" => ["-+++++", "-+++++", "++++++", "++++++"],
            "3or3" => ["-+++++", "++++++", "++++++", "+-++++"], "3ro3" => ["-+++++", "-+++++", "++++++", "++++++"],
            "3ov3" => ["-+++++", "++++++", "++-+++", "++++++"])
        session(("Mesh.MeshSizeMax", 0.5)) do
            cube()
            @test [((f, a...) = calls[c]; f(a...); sides()) for c in sequence] == expected
        end
    end
    # The faces of an OCC box point outward from the start.
    session() do
        A.model.occ.add_box(2, -3, 5, 2, 3, 4; tag=1); A.model.occ.synchronize()
        X = ([2, -2.25, 8], [4, -2.25, 8], [3.5, -3, 6], [3.5, 0, 6], [2.5, -0.75, 5], [2.5, -0.75, 9])
        U = ([3, -0.75], [3, -0.75], [1, 1.5], [1, 1.5], [0.5, 2.25], [0.5, 2.25])
        for (s, x, u, normal) in zip(1:6, X, U, ([-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0], [0, 0, -1], [0, 0, 1]))
            @test A.model.get_normal(s, u) == normal
            @test A.model.get_parametrization(2, s, x) ≈ u atol = 2e-11
            @test A.model.get_value(2, s, u) ≈ x atol = 2e-11
        end
        G.set_outward_orientation(1)
        G.generate(2)
        @test sides([3, -1.5, 7]) == "++++++"
    end
end

@testset "turning an order-two mesh keeps its edited nodes" begin
    session() do
        cube()
        foreach(c -> G.set_transfinite_curve(c, 2), 1:12); foreach(G.set_transfinite_surface, 1:6)
        G.generate(2); G.set_order(2); G.renumber_nodes()
        n = G.get_elements(2, 1)[3][1][5]
        old = G.get_node(n)
        G.set_node(n, [old[1][1:2]; 0.07], old[2])
        tags = elements()
        before, points = G.get_element.(tags), G.get_node.(nodes())
        for _ in 1:2                                    # the second time nothing is left to turn
            G.set_outward_orientation(1)
            @test G.get_node.(nodes()) == points && place(n)[3] == 0.07
            @test G.get_element.(tags) == [c[1] == 9 && c[4] == 1 ? (c[1], c[2][[1, 3, 2, 6, 5, 4]], c[3:4]...) : c for c in before]
        end
    end
end

@testset "a box too small for its coordinates" begin
    session() do
        A.model.add_point(0, 0, 0; tag=21)
        @test accepted(ArgumentError, Any[(() -> A.model.add_box(1e16, 0, 0, 1, 1, 1; tag=1), ())]; kept=() -> (A.model.get_entities(), repr(A.CURRENT[]))) == []
        for (t, x, width) in ((1, 1e16, 4.0), (2, 1e15, 1.0))
            A.model.occ.add_box(x, 0, 0, width, 1, 1; tag=t)
            A.model.occ.synchronize()
            @test length(A.model.get_entities()) == 27t + 1
            for c in 12t-3:12t
                @test A.model.get_parametrization_bounds(1, c) == ([0], [width]) && all(isfinite, A.model.get_value(1, c, [width / 2]))
            end
        end
    end
end

# Gmsh moves the data of model views along too, but leaves them on other nodes once
# the new mesh has a tag beyond the rows of the view: 40 of 44 rows after `refine`.
@testset "data of model views stay with their nodes and elements" begin
    for (name, operation, stay) in (("optimize", () -> G.optimize(), true), ("Relocate3D", () -> G.optimize("Relocate3D"), true),
            ("Laplace2D", () -> G.optimize("Laplace2D"), true), ("renumber", () -> (G.renumber_nodes(); G.renumber_elements()), true),
            ("refine", () -> G.refine(), false), ("order", () -> G.set_order(2), false), ("curves", () -> G.generate(1), false))
        session() do
            A.model.add("r")
            A.model.occ.add_rectangle(0, 0, 0, 1, 1); A.model.occ.synchronize()
            G.set_size(A.model.get_entities(0), 0.2); G.generate(2)
            G.renumber_nodes(nodes(), nodes() .* 3)
            centre(e) = sum(place, G.get_element(e)[2][1:3]) ./ 3
            data = ((nodes(), place), (G.get_elements(2)[2][1], centre))
            views = map(zip(data, ("NodeData", "ElementData"))) do ((tags, at), kind)
                v = A.view.add(kind)
                A.view.add_model_data(v, 0, "r", kind, tags, at.(tags))
                v
            end
            operation()
            # Laplace2D moves some nodes, by much less than the distance of two.
            tol = name == "Laplace2D" ? 0.05 : 1e-9
            for (v, (tags, at), count) in zip(views, data, (name == "curves" ? 4 : length(data[1][1]), stay ? length(data[2][1]) : 0))
                _, rows, values = A.view.get_model_data_full(v, 0)
                @test length(rows) == count && all(maximum(abs, at(r) - x) < tol for (r, x) in zip(rows, values))
            end
        end
    end
end
function box(size)
    A.model.occ.add_box(0, 0, 0, 1, 1, 1); A.model.occ.synchronize()
    G.set_size(A.model.get_entities(0), size); G.generate(3)
end

@testset "edges and faces keep their numbers while their nodes exist" begin
    for (name, operation, type) in (("set_node", () -> G.set_node(9, [0, 0, 0.41]), 4), ("affine", () -> G.affine_transform(SHIFT), 4),
            ("reverse", () -> G.reverse(), 4), ("remove", () -> G.remove_elements(3, 1, G.get_elements_by_type(4)[1][6:6]), 4),
            ("optimize", () -> G.optimize(), 4), ("partition", () -> G.partition(2), 4), ("order", () -> G.set_order(2), 11))
        session() do
            box(0.6); G.create_edges(); G.create_faces()
            edges, faces = G.get_element_edge_nodes(4, -1, true), G.get_element_face_nodes(4, 3, -1, true)
            numbers = (G.get_edges(edges)[1], G.get_faces(3, faces)[1])
            operation()
            # `set_order` gives the nodes new tags.
            type == 4 || ((edges, faces) = (G.get_element_edge_nodes(type, -1, true), G.get_element_face_nodes(type, 3, -1, true)))
            @test (G.get_edges(edges)[1], G.get_faces(3, faces)[1]) == numbers
            G.create_edges(); G.create_faces()
            @test (G.get_edges(edges)[1], G.get_faces(3, faces)[1]) == numbers
        end
    end
end

# `set_node` only notes the move. The queries see it at once, all else applies it first.
@testset "queries between moves of nodes" begin
    session() do
        box(0.3)
        inner, tets = G.get_nodes(3, 1)[1], G.get_elements_by_type(4)[1]
        ask() = (G.get_jacobians(4, [0.25, 0.25, 0.25]), G.get_element_qualities(tets), [G.get_jacobian(e, [0.1, 0.2, 0.3]) for e in tets[1:9:end]],
            G.get_keys(4, "Lagrange"), [G.get_node(n) for n in inner], G.get_element_by_coordinates(0.4, 0.5, 0.6))
        for _ in 1:3
            before = ask()
            foreach(n -> G.set_node(n, G.get_node(n)[1] .+ [0.01, -0.005, 0.007]), inner)
            moved = ask()
            @test moved != before && G.get_nodes(3, 1)[2] == reduce(vcat, first.(moved[5])) && ask() == moved
        end
        # One node or element costs the same in a large mesh as in a small one.
        @test maximum(((G.set_node, inner[1], [0.5, 0.5, 0.5]), (G.get_node, inner[1]), (G.get_jacobian, tets[1], [0.25, 0.25, 0.25]),
            (G.get_keys_for_element, tets[1], "H1Legendre2"), (G.get_local_coordinates_in_element, tets[1], 0.1, 0.1, 0.1),
            (G.get_basis_functions_orientation_for_element, tets[1], "H1Legendre2"), (G.get_max_node_tag,), (G.get_max_element_tag,))) do call
            bytes_of(call...)
        end < 20_000
    end
end

@testset "a mesh entered item by item equals one entered at once" begin
    n = 5; id(i, j, k) = 1 + i + n * j + n^2 * k
    tags, places = [id(i, j, k) for k in 0:n-1 for j in 0:n-1 for i in 0:n-1], [Float64[i, j, k] for k in 0:n-1 for j in 0:n-1 for i in 0:n-1]
    hexes = [[id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)]
        for k in 0:n-2 for j in 0:n-2 for i in 0:n-2]
    for order in (identity, reverse)
        meshes = map((true, false)) do at_once
            session() do
                A.model.add_discrete_entity(3, 1)
                t, x, e = order(tags), order(places), order(eachindex(hexes))
                if at_once
                    G.add_nodes(3, 1, t, reduce(vcat, x)); G.add_elements_by_type(1, 5, e, reduce(vcat, hexes[e]))
                else
                    foreach((a, b) -> G.add_nodes(3, 1, [a], b), t, x); foreach(a -> G.add_elements_by_type(1, 5, [a], hexes[a]), e)
                end
                known = state()
                @test accepted(Exception, Any[(G.add_elements_by_type, (1, 5, [1], hexes[1])), (G.add_elements_by_type, (1, 5, [900], [hexes[1][1:7]; 999])),
                    (G.add_nodes, (3, 2, [900], [0.0, 0, 0])), (G.add_nodes, (3, 1, [900], [0.0, NaN, 0]))]) == [] && state() == known
                at_once || @test max(bytes_of(G.add_nodes, 3, 1, Int[], [0.5, 0.5, 0.5]), bytes_of(G.add_elements_by_type, 1, 5, Int[], hexes[1])) < 20_000
                known
            end
        end
        @test meshes[1] == meshes[2]
    end
end
end
