module APIMixedChangesTest
# Orders, refinement and edits of meshes with quadrangles, hexahedra, prisms and
# pyramids. Counts are Gmsh 4.15.2's.
using Test, Tessella, LinearAlgebra
using Tessella.Elements: MixedMesh, ElementBlock, lagrange_nodes, msh_dimension, msh_num_nodes, msh_family, msh_type
include("api_mesh_common.jl")

# A discrete entity 7 with the given elements: (type, node numbers) each.
function discrete(places, blocks...)
    A.clear(); A.option("Mesh.Renumber", 0)
    dim = maximum(msh_dimension(b[1]) for b in blocks); A.model.add_discrete_entity(dim, 7)
    G.add_nodes(dim, 7, 1:size(places, 2), vec(places))
    foreach(b -> G.add_elements_by_type(7, b[1], UInt64[], collect(b[2])), blocks)
    G.generate(dim)
end
volume_of(type, places) = (t = msh_type(msh_family(type), 1); n = msh_num_nodes(t); M._extrude_cell_signed_volume(places, cells(n, 1:n...), 1, t))
corners(tag) = (e = G.get_element(tag); reduce(hcat, place.(e[2])))
volumes() = [volume_of(Int(G.get_element(t)[1]), corners(t)) for t in elements() if G.get_element(t)[3] == 3]
refine_to(n, total) = G.refine(max_nodes=n, max_cells=total)
sound() = Tessella.validate(G.get()).ok && consistent()

# ------------------------------------------------------------------ refine
# Nodes and elements after one refinement, and the volume, which stays.
const FAMILIES = ((1, 3, Dict(1 => 2), 0), (2, 6, Dict(2 => 4), 0), (3, 9, Dict(3 => 4), 0), (4, 10, Dict(4 => 8), 1/6),
                  (5, 27, Dict(5 => 8), 8), (6, 18, Dict(6 => 8), 1), (7, 14, Dict(4 => 8, 7 => 4), 4/3), (15, 1, Dict(15 => 1), 0))

# The corners after reverse(), for the orders 1, 2 and 3.
const REVERSED = Dict(1 => ([2, 1], [2, 1], [2, 1]), 2 => ([1, 3, 2], [1, 3, 2], [1, 3, 2]), 3 => ([1, 4, 3, 2], [1, 4, 3, 2], [1, 4, 3, 2]), 4 => ([2, 1, 3, 4], [2, 1, 3, 4], [1, 3, 2, 4]),
    5 => ([3, 2, 1, 4, 7, 6, 5, 8], [3, 2, 1, 4, 7, 6, 5, 8], [1, 4, 3, 2, 5, 8, 7, 6]), 6 => ([2, 1, 3, 5, 4, 6], [2, 1, 3, 5, 4, 6], [1, 3, 2, 4, 6, 5]), 7 => ([3, 2, 1, 4, 5], [1, 4, 3, 2, 5], [1, 4, 3, 2, 5]))

@testset "one element of every family is raised, lowered, turned and refined" begin
    session() do
        map = [2 0.25 0.5; 0.5 3 0.25; 0.25 0.5 4]
        for (type, n, counts, volume) in FAMILIES
            dim = msh_dimension(type); reference = lagrange_nodes(type); m = size(reference, 2)
            @testset "type $type" begin
                discrete(map * reference .+ [10, -5, 3], (type, 1:m)); linear = corners(1)
                quadratic = type == 15 ? 15 : msh_type(msh_family(type), 2)
                G.set_order(2); tag = only(elements())
                @test types() == Dict(quadratic => 1) && corners(tag) ≈ map * lagrange_nodes(quadratic) .+ [10, -5, 3]
                if type != 15
                    raised = G.get_elements(); G.reverse()
                    @test G.get_elements() != raised && (dim < 3 || only(volumes()) < 0)
                    G.reverse()
                    @test G.get_elements() == raised
                end
                G.set_order(1)
                @test types() == Dict(type => 1) && corners(only(elements())) == linear && length(nodes()) == m && sound()

                # Turned in every order: the corners of Gmsh, the other nodes at their places between them.
                for order in 1:(type == 15 ? 0 : 3)
                    discrete(map * reference .+ [10, -5, 3], (type, 1:m)); order > 1 && G.set_order(order)
                    kept = G.get_element(only(elements()))[2]; G.reverse(); full, turned = G.get_element(only(elements()))
                    @test turned[1:m] == kept[REVERSED[type][order]]
                    shape = [lagrange_nodes(Int(full)); ones(1, length(turned))]; at = corners(only(elements()))
                    @test at * pinv(shape) * shape ≈ at atol = 1e-11
                end

                # The limits count nodes and elements after the refinement.
                discrete(reference, (type, 1:m)); total = sum(values(counts))
                @test type == 15 || accepted(ArgumentError, [(refine_to, (n - 1, total)), (refine_to, (n, total - 1))]) == []
                mesh = refine_to(n, total)
                @test types() == counts && length(nodes()) == n && sound() && sum(volumes(); init=0.0) ≈ volume
                @test all(t -> G.get_element(t)[3:4] == (dim, 7), elements()) && all(t -> G.get_node(t)[3:4] == (dim, 7), nodes())
                before = state(); mesh.coords .= 19
                @test state() == before
                # A solid that is turned inside out is refined into upright ones.
                if dim == 3
                    discrete(reference, (type, 1:m)); G.reverse()
                    @test only(volumes()) ≈ -volume
                    G.refine()
                    @test all(>(0), volumes()) && sum(volumes()) ≈ volume
                end
            end
        end
        # Two refinements from order 2.
        for (type, n, counts, volume) in ((5, 125, Dict(5 => 64), 8), (6, 75, Dict(6 => 64), 1), (7, 55, Dict(4 => 96, 7 => 16), 4/3))
            reference = lagrange_nodes(type)
            discrete(reference, (type, axes(reference, 2))); G.set_order(2); G.refine(); G.refine()
            @test types() == counts && length(nodes()) == n && sum(volumes()) ≈ volume && sound()
        end
        # Refinement starts from the corners: middle nodes that were moved are placed anew.
        for (type, linear, n) in ((10, 3, 4), (11, 4, 8))
            expected = lagrange_nodes(type); places = copy(expected); places[3, 5:end] .+= 0.02 .* (5:size(places, 2))
            discrete(places, (type, axes(places, 2))); G.refine()
            @test types() == Dict(linear => n) && all(t -> any(isapprox(place(t), e; atol=1e-12) for e in eachcol(expected)), nodes())
        end
    end
end

@testset "elements of two families keep a common side" begin
    session() do
        cube = [0.0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1]
        for (places, blocks, n, counts, volume) in (
                ([cube [2, 0, 0] [2, 0, 1]], ((5, 1:8), (6, [2, 9, 3, 6, 10, 7])), 36, Dict(5 => 8, 6 => 8), 1.5),
                ([lagrange_nodes(7) [0, -2, 0]], ((7, 1:5), (4, [1, 2, 5, 6])), 18, Dict(4 => 16, 7 => 4), 5/3))
            discrete(places, blocks...); G.refine()
            @test types() == counts && length(nodes()) == n && sum(volumes()) ≈ volume && sound()
            # Every side is in one element, or in two.
            found = Dict{Vector{UInt64},Int}()
            for t in elements()
                type, all = G.get_element(t)
                for side in Tessella.Elements._VOLUME_CELL_FACES[Int(type)]
                    found[sort(all[collect(side)])] = get(found, sort(all[collect(side)]), 0) + 1
                end
            end
            @test all(in((1, 2)), values(found))
        end
    end
end

@testset "a refinement that is refused leaves the mesh" begin
    session() do
        discrete(lagrange_nodes(5), (5, 1:8)); G.create_edges()
        refine(keywords) = G.refine(; keywords...)
        @test accepted(ArgumentError, [(refine, (k,)) for k in ((; max_nodes=true), (; max_nodes=1.5), (; max_cells=-1), (; max_cells=big(typemax(Int32)) + 1))];
                       kept=() -> (state(), G.get_all_edges())) == []
        # A corner of a prism drawn past its opposite side folds some of the new cells.
        folded = lagrange_nodes(6); folded[:, 5] = [2, 1, -0.25]; discrete(folded, (6, 1:6))
        @test accepted("folded or degenerate", [(G.refine, ())]) == []
        discrete(zeros(3, 2), (1, 1:2))
        @test accepted(r"coordinate resolution", [(G.refine, ())]) == []
    end
end

@testset "a mesh without entities" begin
    session() do
        install(Tessella.Mesh([0.0 1 0 0; 0 0 1 0; 0 0 0 1]; tets=cells(4, 1, 2, 3, 4)))
        G.set_order(2)
        @test G.get_elements() == G.get_elements(3) && types() == Dict(11 => 1) && length(nodes()) == 10
        # A node that no element uses is left out.
        install(MixedMesh([lagrange_nodes(10) [0, 0, 3]], [ElementBlock(10, cells(9, 1:9...))]))
        @test accepted(ArgumentError, [(G.set_order, (1,))]) == []
        G.refine(max_nodes=9, max_cells=4)
        @test types() == Dict(3 => 4) && length(nodes()) == 9 && count(iszero, eachcol(reshape(G.get_nodes()[2], 3, :))) == 1
        # Without entities the parts are only kept as numbers.
        places = lagrange_nodes(5)
        install(MixedMesh([places places], [ElementBlock(5, cells(8, 1:16...))])); A.option("Mesh.PartitionCreateTopology", 0)
        G.partition(2); @test A.model.get_number_of_partitions() == 2
        G.unpartition(); @test A.model.get_number_of_partitions() == 0
        G.partition(0, [1, 2], [2, 1])
        @test accepted(ArgumentError, [(G.partition, (2, [1], [1]))]; kept=() -> (state(), A.model.get_number_of_partitions())) == []
        G.remove_duplicate_nodes()
        @test length(nodes()) == 8 && A.model.get_number_of_partitions() == 0
        # Elements that touch nothing are shared out in order, in memory that grows with them.
        apart(n) = MixedMesh([(1:2n)'; zeros(2, 2n)], [ElementBlock(1, reshape(Int32.(1:2n), 2, n))])
        @test A._partition_elements(apart(4000), 3) == [fill(1, 1334); fill(2, 1334); fill(3, 1332)]
        small, large = apart(2000), apart(4000); A._partition_elements(small, 1)
        memory(mesh) = minimum(@allocated(A._partition_elements(mesh, 1)) for _ in 1:3)
        @test memory(large) <= 2memory(small) + 262144
    end
end

@testset "two hexahedra at one place" begin
    session() do
        places = lagrange_nodes(5)
        for volumes in (1:1, 1:2)
            A.clear(); A.option("Mesh.Renumber", 0); foreach(v -> A.model.add_discrete_entity(3, v), volumes)
            for k in 1:2
                v = min(k, last(volumes)); G.add_nodes(3, v, 8k-7:8k, vec(places)); G.add_elements_by_type(v, 5, [k], 8k-7:8k)
            end
            G.generate(3)
            G.remove_duplicate_nodes([(3, 1)]); @test length(nodes()) == (length(volumes) == 1 ? 8 : 16)
            @test accepted(ArgumentError, [(G.remove_duplicate_nodes, ([(3, 99)],))]) == []
            G.remove_duplicate_nodes()
            @test length(nodes()) == 8 && G.get_element(1)[2] == G.get_element(2)[2]
            G.remove_duplicate_elements()
            # Those of two Volumes are not duplicates.
            @test elements() == volumes && all(t -> G.get_element(t)[3:4] == (3, t), volumes)
        end
    end
end

@testset "a reflection whose determinant is beyond Float64" begin
    session() do
        # det [-3 2 1; 4 1 2; 1 3 5] = -22; its products overflow, the new places do not.
        map = zeros(4, 4); map[4, 4] = 1; map[1:3, 1:3] = 1e150 .* [-3 2 1; 4 1 2; 1 3 5]
        A.model.add_discrete_entity(3, 1); G.add_nodes(3, 1, 11:14, 1e-150 .* [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1])
        G.add_elements_by_type(1, 4, [101], 11:14)
        before = place.(11:14)
        for generated in (false, true)
            generated && (foreach((n, p) -> G.set_node(n, p, Float64[]), 11:14, before); G.reverse(); G.generate(3))
            G.affine_transform(map)
            @test all(isfinite, G.get_nodes()[2]) && only(volumes()) ≈ 22/6
        end
    end
end

# ------------------------------------------------------------------ models
@testset "two squares at one place share no node" begin
    session() do
        for quadrangles in (false, true)
            A.clear()
            open_source(join("""
                Point($(k+1))={0,0,0};Point($(k+2))={1,0,0};Point($(k+3))={1,1,0};Point($(k+4))={0,1,0};
                Line($(k+1))={$(k+1),$(k+2)};Line($(k+2))={$(k+2),$(k+3)};Line($(k+3))={$(k+3),$(k+4)};Line($(k+4))={$(k+4),$(k+1)};
                Curve Loop($(k+1))={$(k+1):$(k+4)};Plane Surface($(k+1))={$(k+1)};""" for k in (0, 4)) * """
                Transfinite Curve{:}=3;Transfinite Surface{:};$(quadrangles ? "Recombine Surface{:};" : "")""")
            G.generate(2)
            for (order, n, width) in ((1, 9, quadrangles ? 4 : 3), (2, 25, quadrangles ? 9 : 6))
                G.set_order(order)
                own = [G.get_nodes(2, s, true)[1] for s in (1, 5)]
                @test length.(own) == [n, n] && isdisjoint(own...) && length(nodes()) == 2n && sound()
                @test [length.(G.get_elements(2, s)[3]) for s in (1, 5)] == [[width * (quadrangles ? 4 : 8)] for _ in 1:2]
            end
        end
    end
end

@testset "a quarter of a ring: new nodes go to its arcs" begin
    source = """
        Point(1)={1,0,0};Point(2)={2,0,0};Point(3)={0,2,0};Point(4)={0,1,0};Point(5)={0,0,0};
        Line(1)={1,2};Circle(2)={2,5,3};Line(3)={3,4};Circle(4)={4,5,1};
        Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};Transfinite Curve{:}=2;Transfinite Surface{1};Recombine Surface{1};"""
    session() do
        for order in (1, 2)
            A.clear(); open_source(source); G.generate(2)
            @test length(nodes()) == 5   # with the centre of the arcs
            if order == 2
                G.set_order(2)
                @test types() == Dict(8 => 4, 10 => 1, 15 => 5) && length(nodes()) == 10
                @test only(place.(G.get_nodes(1, 2)[1])) ≈ [sqrt(2), sqrt(2), 0] && only(place.(G.get_nodes(1, 4)[1])) ≈ [sqrt(0.5), sqrt(0.5), 0]
            end
            G.refine()
            @test types() == Dict(3 => 4, 1 => 8, 15 => 5) && length(nodes()) == 10 && sound()
            # Gmsh's places on the arcs; the other platforms differ from them by 5e-10.
            @test only(place.(G.get_nodes(1, 2)[1])) ≈ [1.4142135587089986, 1.4142135660371915, 0] atol=5e-10
            @test only(place.(G.get_nodes(1, 4)[1])) ≈ [0.70710678301859575, 0.70710677935449928, 0] atol=5e-10
        end
        # A Circle that bounds nothing is refined too, and does not stop the square.
        A.clear(); open_source("""
            Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,1,0};Point(4)={0,1,0};Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
            Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};Transfinite Curve{1:4}=2;Transfinite Surface{1};Recombine Surface{1};
            Point(5)={3,0,0,1};Point(6)={2,0,0,1};Point(7)={2,1,0,1};Circle(5)={5,6,7};""")
        G.generate(2); G.refine()
        @test types() == Dict(3 => 4, 1 => 12, 15 => 7) && length(nodes()) == 15 && sound()
        # A refined box takes another mesh of its Volume, on the quadrangles of
        # refine too. Nodes and cells are Gmsh 4.15.2's.
        for (subdivision, count, cells) in ((0, 52, Dict(1 => 24, 2 => 96, 4 => 142, 15 => 8)),
                (1, 148, Dict(1 => 24, 3 => 72, 4 => 417, 7 => 72, 15 => 8)),
                (2, 8587, Dict(1 => 48, 3 => 288, 5 => 8004, 15 => 8)))
            A.clear(); A.model.occ.add_box(0, 0, 0, 1, 1, 1); A.model.occ.synchronize()
            for (name, value) in ("Mesh.MeshSizeMin" => 1, "Mesh.MeshSizeMax" => 1, "Mesh.SubdivisionAlgorithm" => 0)
                A.option(name, value)
            end
            G.generate(3); A.option("Mesh.SubdivisionAlgorithm", subdivision); G.refine(); G.generate(3)
            @test length(nodes()) == count && types() == cells
        end
        A.option("Mesh.SubdivisionAlgorithm", 0); A.option("Mesh.MeshSizeMin", 0); A.option("Mesh.MeshSizeMax", 1e22)
        # An extruded square; the limit counts the elements of all dimensions.
        A.clear(); open_source("""
            Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,1,0};Point(4)={0,1,0};Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
            Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};Transfinite Curve{1:4}=2;Transfinite Surface{1};Recombine Surface{1};
            Extrude{0,0,1}{Surface{1};Layers{2};Recombine;}""")
        G.generate(3)
        @test accepted(ArgumentError, [(refine_to, (45, 95))]) == []
        refine_to(45, 96)
        @test types() == Dict(5 => 16, 3 => 40, 1 => 32, 15 => 8) && length(nodes()) == 45 && sum(volumes()) ≈ 1 && sound()
        # Only the elements of the given entity go.
        others = setdiff(elements(), G.get_elements(2, 1)[2][1]); G.remove_elements(2, 1); @test sort(elements()) == sort(others) && types(2) == Dict(3 => 36)
    end
end

@testset "a box of hexahedra in order 2 and back" begin
    session() do
        open_source("""SetFactory("OpenCASCADE");Box(1)={0,0,0,1,1,1};
            Transfinite Curve{:}=3;Transfinite Surface{:};Recombine Surface{:};Transfinite Volume{1};""")
        G.generate(3); before = G.get_nodes()[2]
        inner() = [length(G.get_nodes(d, 1)[1]) for d in 1:3]
        @test types(3) == Dict(5 => 8) && length(nodes()) == 27 && inner() == [1, 1, 1] && sound()
        G.set_order(2)
        @test types(3) == Dict(12 => 8) && length(nodes()) == 125 && inner() == [3, 9, 27]
        G.set_order(1)
        @test G.get_nodes()[2] == before
        # Only the Volume loses its elements and its node.
        G.clear([(3, 1)])
        @test sort(collect(keys(types()))) == [1, 3, 15] && length(nodes()) == 26
    end
end

@testset "a square of quadrangles is edited" begin
    session() do
        recombined() = (square(n=3); G.set_recombine(2, 1); G.generate(2))
        mesh = recombined(); types_, tags, all = G.get_elements(2, 1)
        @test types_ == [3] && length(tags[1]) == 4 && length(G.get_nodes(2, 1)[1]) == 1 && length(G.get_nodes(2, 1, true)[1]) == 9 && sound()
        t = tags[1][1]; quadrangle = all[1][1:4]
        @test G.get_element(t) == (3, quadrangle, 2, 1)
        # Nothing to optimize; recombine only smooths. Cross fields need triangles.
        before = state(); G.optimize(); G.optimize("", false, 0); mesh.coords .= 17
        @test state() == before
        G.recombine()
        @test state()[2:4] == before[2:4] && nodes() == before[1][1]
        @test G.get_nodes()[2] ≈ before[1][2] atol=1e-11
        @test accepted(ArgumentError, [(G.compute_cross_field, ())]) == []
        G.reorder_elements(3, 1, [3, 2, 1, 0])
        @test G.get_elements(2, 1)[2:3] == ([reverse(tags[1])], [vec(reverse(reshape(all[1], 4, :); dims=2))])
        G.reverse_elements([t]); @test G.get_element(t)[2] == quadrangle[[1, 4, 3, 2]]
        G.reverse_elements([t]); reordered = state(); G.reverse([(2, 1)]); G.reverse([(2, 1)])
        @test state() == reordered && sound()
        places = place.(1:9); G.affine_transform([1, 0, 0, 2, 0, 1, 0, 3, 0, 0, 1, 4])
        @test place.(1:9) == [p + [2, 3, 4] for p in places] && G.get_element(t)[3:4] == (2, 1)
        G.set_node(1, [7, 8, 9]); @test place(1) == [7, 8, 9]
        G.set_node(1, [2, 3, 4]); G.renumber_nodes([1, 9], [9, 1])       # the others get the numbers after 9
        @test place(9) == [2, 3, 4]
        G.renumber_elements([tags[1][1], tags[1][4]], [tags[1][4], tags[1][1]]); @test G.get_element(tags[1][4])[2] == replace(quadrangle, 1 => 9, 9 => 1, 5 => 13, 8 => 16)
        G.remove_elements(2, 1, [t]); @test types(2) == Dict(3 => 3) && length(nodes()) == 9
        G.clear([(2, 1)]); @test isempty(types(2)) && types(1) == Dict(1 => 8)
        name = A.model.get_current(); A.model.add("other")
        @test_throws ArgumentError G.get()
        A.model.set_current(name); @test types(1) == Dict(1 => 8)
        # Triangles in place of quadrangles have new tags.
        G.generate(2); old = G.get_elements(2, 1)[2][1]; G.split_quadrangles()
        @test types(2) == Dict(2 => 8) && isdisjoint(elements(), old)
        @test_throws ErrorException G.get_element(old[1])
        @test length(G.compute_cross_field()) == 3
    end
end

@testset "a square of quadrangles in order 2" begin
    session() do
        square(n=3); G.set_recombine(2, 1); G.generate(2); before = G.get_nodes()[2]
        G.set_order(2)
        @test types() == Dict(10 => 4, 8 => 8, 15 => 4) && length(nodes()) == 25 && sound()
        @test length(G.get_nodes(2, 1)[1]) == 9 && length(G.get_nodes(1, 1)[1]) == 3
        raised = state(); G.reverse([(2, 1)]); G.reverse([(2, 1)])
        @test state() == raised
        # The returned mesh has the same nodes at the same places as the queries.
        mesh = G.get(); block = mesh.blocks[findfirst(b -> b.msh == 10, mesh.blocks)]
        @test reduce(vcat, place.(G.get_elements(2, 1)[3][1])) ≈ vec(mesh.coords[:, vec(block.nodes)]) atol=1e-9
        G.set_order(1); @test types(2) == Dict(3 => 4) && G.get_nodes()[2] == before
        A.option("Mesh.ElementOrder", 2); G.generate(2); @test types(2) == Dict(10 => 4)
        # Refined from the order one mesh: 16 quadrangles, 16 lines and 4 points.
        G.set_order(1); G.refine()
        @test types() == Dict(3 => 16, 1 => 16, 15 => 4) && length(nodes()) == 25 && sound()
        @test length(G.get_nodes(2, 1)[1]) == 9 && [length(G.get_nodes(1, c)[1]) for c in 1:4] == [3, 3, 3, 3]
    end
end

# ---------------------------------------------------- owners of new nodes
# Two solids that share one Point, generated or given element by element.
function two_solids(type, given)
    if !given
        open_source(type == 5 ? """SetFactory("OpenCASCADE");Box(1)={0,0,0,1,1,1};Box(2)={1,1,1,1,1,1};
            Transfinite Curve{:}=2;Transfinite Surface{:};Recombine Surface{:};Transfinite Volume{:};""" :
            join("""
            Point($(k+1))={$x,0,$x};Point($(k+2))={$(x+1),0,$x};Point($(k+3))={$x,1,$x};
            Line($(k+1))={$(k+1),$(k+2)};Line($(k+2))={$(k+2),$(k+3)};Line($(k+3))={$(k+3),$(k+1)};
            Curve Loop($(k+1))={$(k+1):$(k+3)};Plane Surface($(k+1))={$(k+1)};Transfinite Curve{$(k+1):$(k+3)}=2;
            Transfinite Surface{$(k+1)};Extrude{0,0,1}{Surface{$(k+1)};Layers{1};Recombine;}""" for (k, x) in ((0, 0), (100, 1))))
        return G.generate(3)
    end
    A.option("Mesh.Renumber", 0); reference = lagrange_nodes(type); n = size(reference, 2)
    edges = A._api_support_edges(msh_family(type)); uid = 0
    for v in 0:1
        k = 100v; places = type == 6 ? reference .* [1, 1, 0.5] .+ [v, 0, v + 0.5] : reference ./ 2 .+ (v + 0.5)
        # Node tags run against the order in which the nodes are given.
        tags = [1000 + 17 * (2n - (v * n + i)) for i in 1:n]
        for i in 1:n
            A.model.add_discrete_entity(0, k + i); G.add_nodes(0, k + i, [tags[i]], places[:, i])
            # The common node gets one point element, not two.
            v == 1 && i == 1 || G.add_elements_by_type(k + i, 15, [uid += 1], [tags[i]])
        end
        for (i, (a, b)) in enumerate(edges)
            A.model.add_discrete_entity(1, k + i, [k + a + 1, k + b + 1]); G.add_elements_by_type(k + i, 1, [uid += 1], tags[[a + 1, b + 1]])
        end
        for (i, face) in enumerate(Tessella.Elements._VOLUME_CELL_FACES[type])
            boundary = [k + findfirst(e -> minmax(e...) == minmax(face[j] - 1, face[mod1(j + 1, length(face))] - 1), edges) for j in eachindex(face)]
            A.model.add_discrete_entity(2, k + i, boundary); G.add_elements_by_type(k + i, length(face) == 3 ? 2 : 3, [uid += 1], tags[collect(face)])
        end
        A.model.add_discrete_entity(3, k + 1, k .+ (1:length(Tessella.Elements._VOLUME_CELL_FACES[type])))
        G.add_elements_by_type(k + 1, type, [uid += 1], tags)
    end
    G.generate(0)
end

# The nodes of a Curve divide the segment between its ends. Gmsh places them at its
# curve parameters, less than 1e-9 from there.
function evenly(curve, m)
    line = sort!(place.(unique(reduce(vcat, G.get_elements(1, curve)[3]))); by=p -> round.(p; digits=6))
    return length(line) == m + 1 && all(j -> isapprox(line[j+1], ((m - j) * line[1] + j * line[end]) / m; atol=1e-9), 0:m)
end

@testset "new nodes belong to the Curve, Surface or Volume they lie on" begin
    session() do
        for type in (5, 6), given in (false, true)
            A.clear(); two_solids(type, given)
            G.remove_duplicate_nodes(); @test length(nodes()) == (type == 5 ? 15 : 11)
            G.set_order(2)
            for m in (4, 8)
                G.refine(); @test types(3) == Dict(type => 2 * (m ÷ 2)^3)
                G.set_order(2); @test types(3) == Dict((type == 5 ? 12 : 13) => 2 * (m ÷ 2)^3)
                own(d, e) = length(G.get_nodes(d, e)[1])
                @test all(c -> own(1, c) == m - 1 && evenly(c, m), entities(1))
                @test all(s -> own(2, s) == (length(A.model.get_boundary([(2, s)])) == 4 ? (m - 1)^2 : (m - 1) * (m - 2) ÷ 2), entities(2))
                # Two boxes have a Point each in the common corner, with an element on one node.
                @test type == 5 && !given ? consistent() : sound()
            end
        end
        # Two tetrahedra or triangles of different entities with a common side.
        for (dim, places, corners, counts) in ((3, [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1], ([1, 2, 3, 4], [1, 3, 2, 5]), (14, 16)),
                                           (2, [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1, 0], ([1, 2, 3], [2, 1, 4]), (9, 8)))
            A.clear(); foreach(e -> A.model.add_discrete_entity(dim, e), 1:2)
            G.add_nodes(dim, 1, 1:dim+1, places[1:3dim+3]); G.add_nodes(dim, 2, [dim + 2], places[3dim+4:end])
            foreach(e -> G.add_elements_by_type(e, dim == 3 ? 4 : 2, [e], corners[e]), 1:2)
            G.generate(0); G.refine()
            @test (length(nodes()), length(elements())) == counts && all(n -> G.get_node(n)[3] == dim, nodes())
        end
    end
end

end
