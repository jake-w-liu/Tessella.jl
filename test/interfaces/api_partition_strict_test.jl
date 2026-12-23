module APIPartitionStrictTest
# partition(...; strict_brep=true): one interface cell for each cut face, bound to the
# declared Points, Curves and Surfaces. Every model is checked with the same rules.
using Test, Tessella, LinearAlgebra
include("api_partition_common.jl")

# ------------------------------------------------------------------ models
point(tag, n=tag) = entity(0, tag, [], (15, [n]))
line(tag, a, b) = entity(1, tag, [a, b], (1, [a, b]))

rim() = (TWO, [entity(1, 41, [], (1, [1, 2]), (1, [2, 3]), (1, [3, 1])), entity(2, 30, [41], SKIN[1:3]...),
               entity(2, 31, [-41], SKIN[4:6]...), entity(3, 11, [30, 31], PAIR...)])
const EDGES = [(1, 2), (2, 3), (3, 1), (1, 4), (2, 4), (3, 4), (1, 5), (2, 5), (3, 5)]
const LOOPS = [[41, 45, -44], [42, 46, -45], [43, 44, -46], [-43, 49, -47], [-42, 48, -49], [-41, 47, -48]]
declared() = (TWO, [point.(1:5); [line(40 + k, e...) for (k, e) in enumerate(EDGES)];
                    [entity(2, 30 + k, LOOPS[k], SKIN[k]) for k in 1:6]; entity(3, 11, 31:36, PAIR...)])

# Three tetrahedra around the edge 1, 2, open on one side, and four all around it.
const FAN = at((0, 0, 0), (0, 0, 1), (1, 0, 0), (0, 1, 0), (-1, -1, 0.2), (-0.5, -1, 0.2))
const THREE = [(4, [1, 2, 3, 4]), (4, [1, 3, 2, 5]), (4, [1, 2, 4, 6])]
const OUTSIDE = [(2, c) for c in ([1, 4, 3], [4, 2, 3], [1, 5, 2], [1, 3, 5], [5, 3, 2], [1, 6, 4], [1, 2, 6], [6, 2, 4])]
junction() = (FAN, [entity(2, 30, [], OUTSIDE...), entity(3, 11, [30], THREE...)])
declared_junction() = (FAN, [point(7, 1), point(8, 2), point(9, 4), entity(1, 40, [7, 8], (1, [1, 2])),
    entity(1, 41, [8, 9], (1, [2, 4])), entity(1, 42, [9, 7], (1, [4, 1])), entity(2, 30, [-40, -41, -42], OUTSIDE[1:5]...),
    entity(2, 31, 40:42, OUTSIDE[6:8]...), entity(3, 11, [30, 31], THREE...)])
full_fan() = (at((0, 0, 0), (0, 0, 1), (1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0)),
    [entity(2, 30, [], [(2, c) for c in ([1, 4, 3], [4, 2, 3], [1, 5, 4], [5, 2, 4], [1, 6, 5], [6, 2, 5], [1, 3, 6], [3, 2, 6])]...),
     entity(3, 11, [30], [(4, [1, 2, a, b]) for (a, b) in ((3, 4), (4, 5), (5, 6), (6, 3))]...)])

# Two Volumes with the Surface 30 between them, bounded by Curves with `edged`.
function shared(; edged=false, both=true)
    own = [entity(2, 30 + k, [], (2, c)) for (k, c) in enumerate(([1, 3, 2], [1, 4, 3], [4, 2, 3], [1, 2, 5], [1, 5, 4], [5, 2, 4]))]
    edges = edged ? [point.([1, 2, 4]); line(40, 1, 2); line(41, 2, 4); line(42, 4, 1)] : Entity[]
    return at((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0.5, -0.5, 0.2)),
        [edges; entity(2, 30, edged ? (40:42) : [], (2, [1, 2, 4])); own; entity(3, 11, 30:33, (4, [1, 2, 3, 4]));
         entity(3, 12, both ? [-30, 34, 35, 36] : (34:36), (4, [1, 2, 4, 5]))]
end

# A hexahedron under a pyramid, the side 32 with its Curves; a tetrahedron and a prism.
hexahedron_pyramid(; hexahedron=1:8, region=31:39, more=()) = (
    at((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1), (0.5, 0.5, 1.5)),
    [point.([1, 2, 5, 6]); line(41, 1, 2); line(42, 2, 6); line(43, 6, 5); line(44, 5, 1);
     entity(2, 31, [], (3, [1, 4, 3, 2]), more...); entity(2, 32, 41:44, (3, [1, 2, 6, 5])); entity(2, 33, [], (3, [1, 5, 8, 4]));
     entity(2, 34, [], (3, [2, 3, 7, 6])); entity(2, 35, [], (3, [3, 4, 8, 7])); entity(2, 36, [], (2, [5, 6, 9]));
     entity(2, 37, [], (2, [6, 7, 9])); entity(2, 38, [], (2, [8, 5, 9])); entity(2, 39, [], (2, [7, 8, 9]));
     entity(3, 11, region, (5, hexahedron), (7, 5:9))])
tetrahedron_prism(; prism=[5, 6, 7, 2, 4, 3]) = (
    at((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (1, 0, 1), (1, 1, 0)),
    [entity(2, 31, [], (2, [1, 3, 2])), entity(2, 32, [], (2, [1, 2, 4])), entity(2, 33, [], (2, [1, 4, 3])),
     entity(2, 34, [], (2, [5, 7, 6])), entity(2, 35, [], (3, [5, 6, 4, 2])), entity(2, 36, [], (3, [5, 2, 3, 7])),
     entity(2, 37, [], (3, [6, 7, 3, 4])), entity(3, 11, 31:37, (4, 1:4), (6, prism))])

# Two cells with a common side; Surfaces 41 and 42 hold the other sides of each. The
# Curve 46 goes around the common side (:cut), or around the side 1, 2, 3 of the first
# cell (:base), which is then the Surface 45, turned inwards.
const CUBES = at((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1),
                 (2, 0, 0), (2, 1, 0), (2, 0, 1), (2, 1, 1))
const PYRAMIDS = at((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0.5, 0.5, 1), (0.5, 0.5, -1))
const SIMPLICES = at((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1), (1, 1, 1), (1/3, 1/3, -1), (0, -1, 0), (0, -1, 1))
function pair(places, a, b; curve=:none)
    common = intersect(a[2], b[2])
    outer(c) = Cell[(length(s) == 3 ? 2 : 3, s) for s in sides(c...) if !issubset(s, common)]
    curve === :none && return places, [entity(2, 41, [], outer(a)...), entity(2, 42, [], outer(b)...), entity(3, 11, [41, 42], a, b)]
    chain(n) = entity(1, 46, [], [(1, [n[k], n[mod1(k + 1, 3)]]) for k in 1:3]...)
    curve === :cut && return places, [chain([2, 3, 4]), entity(2, 41, [-46], outer(a)...), entity(2, 42, [46], outer(b)...), entity(3, 11, [41, 42], a, b)]
    return places, [chain([1, 3, 2]), entity(2, 41, [], [c for c in outer(a) if !issubset(c[2], 1:3)]...), entity(2, 42, [], outer(b)...),
                    entity(2, 45, [-46], (2, [1, 2, 3])), entity(3, 11, [41, -45, 42], a, b)]
end
tetrahedra(curve; second=[2, 3, 4, 7]) = pair(SIMPLICES, (4, [1, 2, 3, 4]), (4, second); curve)
hexahedra() = pair(CUBES, (5, collect(1:8)), (5, [2, 9, 10, 3, 6, 11, 12, 7]))
prisms() = pair(SIMPLICES, (6, collect(1:6)), (6, [2, 1, 9, 5, 4, 10]))
pyramids() = pair(PYRAMIDS, (7, collect(1:5)), (7, [4, 3, 2, 1, 6]))
prism_tetrahedron() = pair(SIMPLICES, (6, collect(1:6)), (4, [1, 3, 2, 8]))

# Two squares side by side, two triangles in each, with or without their Points and Curves.
function squares(; edged=true)
    ends = [(1, 2), (2, 4), (4, 3), (3, 1), (2, 5), (5, 6), (6, 4)]
    return at((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (2, 0, 0), (2, 1, 0)),
        [edged ? [point.(1:6); [line(10 + k, e...) for (k, e) in enumerate(ends)]] : Entity[];
         entity(2, 21, edged ? (11:14) : [], (2, [1, 2, 4]), (2, [1, 4, 3])); entity(2, 22, edged ? [15, 16, 17, -12] : [], (2, [2, 5, 6]), (2, [2, 6, 4]))]
end

# ------------------------------------------------------------------- rules
members() = Dict(g => sort(Int.(A.model.get_entities_for_physical_group(g...))) for g in A.model.get_physical_groups())
part_entities() = filter(e -> kind(e) == "Partition", A.model.get_entities())

# The nodes of a cell are the image of the reference cell under one affine map.
function straight(type, nodes)
    n = length(corners(type, nodes))
    reference = [E.lagrange_nodes(type); ones(1, length(nodes))]
    places = reduce(hcat, place.(nodes))
    return isapprox(places[:, 1:n] * pinv(reference[:, 1:n]) * reference, places; atol=1e-12)
end

# First and last node of the cells of a Curve; none when they close.
function chain_ends(tag)
    cells = [n[1:2] for (_, n) in values(owned(1, tag))]
    return [setdiff(first.(cells), last.(cells)); setdiff(last.(cells), first.(cells))]
end

# What the partition of the mesh `before` breaks: rule => entity.
function faults(before, groups, part; topology)
    found = Any[]
    rule(name, ok, e=nothing) = ok || push!(found, name => e)
    top_dim = top(); after = part_entities(); cells = Dict(e => owned(e...) for e in after)
    above = Dict(uid => n for (e, (_, _, _, _, c, _)) in before if e[1] == top_dim for (uid, (_, n)) in c)
    parts_of(nodes) = [part[uid] for (uid, all) in above if issubset(nodes, all)]
    used = Dict(e => Set(n for (_, nodes) in values(c) for n in nodes) for (e, c) in cells)
    lowest = Dict{Int,Int}()
    for (e, all) in used, n in all
        lowest[n] = min(e[1], get(lowest, n, 3))
    end
    with_cells(d) = [t for (dim, t) in after if dim == d && !isempty(cells[(dim, t)])]
    for e in after
        dim, tag = e; parent = A.model.get_parent(e...)
        own = Int.(A.model.get_partitions(e...)); around = sort(unique(reduce(vcat, [parts_of(n) for (_, n) in values(cells[e])]; init=Int[])))
        rule("parts are those of the top cells around", topology ? own == around : !isempty(own) && issubset(own, around), e)
        rule("a node is on the lowest entity that uses it", all(n -> n in used[e] && lowest[n] == dim, Int.(G.get_nodes(dim, tag)[1])), e)
        rule("nodes of a cell in their order", all(c -> c[1] == 15 || straight(c...), values(cells[e])), e)
        if !topology
            rule("no boundary without topology", isempty(bounds(e...)), e)
        elseif dim == 1
            ends = [p for n in chain_ends(tag) for p in with_cells(0) if n in used[(0, p)]]
            rule("a Curve goes from Point to Point", bounds(e...) == ends, e)
        elseif dim >= 2
            edge = border(e...)
            facing(test) = Set((s == 1 ? 1 : -1) * t for s in 1:2, t in with_cells(dim - 1)
                               if test(c -> senses(corners(c...))[s] in edge, values(cells[(dim - 1, t)])))
            rule("bounded by what lies on its border, with its sign", facing(all) ⊆ bounds(e...) ⊆ facing(any), e)
            rule("closed", dim < top_dim || isempty(before[parent][4]) || closed(e...), e)
        end
    end
    rule("every node has one entity", sort(reduce(vcat, [Int.(G.get_nodes(e...)[1]) for e in after])) == sort(collect(keys(lowest))))
    for (e, (_, _, _, _, original, _)) in before
        children = [c for c in after if A.model.get_parent(c...) == e && c[1] == e[1]]
        rule("cells stay with their entity", merge(Dict{Int,Tuple{Int,Vector{Int}}}(), (cells[c] for c in children)...) == original &&
             sum(c -> length(cells[c]), children; init=0) == length(original), e)
    end
    grouped = members()
    for (g, m) in groups
        rule("parts join the Physical groups of their entity", grouped[g] ==
             sort([m; [t for (d, t) in after if A.model.get_parent(d, t) in tuple.(g[1], m) && d == g[1]]]), g)
    end
    for e in A.model.get_entities(top_dim)
        kind(e) == "Ghost" || continue
        p = only(A.model.get_partitions(e...)); inside = Set(n for (uid, all) in above if part[uid] == p for n in all)
        rule("ghosts touch the part", Set(ghosts(e)) == Set((uid, q) for (uid, q) in part if q != p && !isdisjoint(above[uid], inside)), e)
    end
    rule("a valid mesh", Tessella.validate(G.get()).ok)
    return found
end

function reopen(path; binary=1)
    A.option("Mesh.Binary", binary); A.option("Mesh.SaveAll", 1)
    A.write(path); A.model.add("reopened"); A.open(path)
end
# The model with its cells raised to `order`, read from a file so that the mesh holds them.
function build_order(shape, order, path; groups=())
    build(shape; groups)
    order == 1 && return
    G.set_order(order); reopen(path)
end

# Interfaces, seams and Points that the partition adds to the parts of the entities.
new_entities() = [count(e -> e[1] == d && A.model.get_parent(e...)[1] != d, part_entities()) for d in 2:-1:0]

@testset "every rule holds for every shape of the cut" begin
    session() do
        mktempdir() do dir
            path = joinpath(dir, "parts.msh")
            for (name, shape, order, parts, added) in [
                    ("one closed Surface", skin(), 1, [1, 2], [1, 1, 0]),
                    ("six open Surfaces", open_skin(), 1, [1, 2], [1, 3, 0]),
                    ("a closed Curve around the cut", rim(), 1, [1, 2], [1, 0, 0]),
                    ("all Points and Curves", declared(), 1, [1, 2], [1, 0, 0]),
                    ("Volumes without Surfaces", regions(), 1, [1, 2], [1, 0, 0]),
                    ("three parts at an edge", junction(), 1, [1, 2, 3], [2, 3, 2]),
                    ("a Curve on that edge", declared_junction(), 1, [1, 2, 3], [2, 1, 0]),
                    ("four parts around an edge", full_fan(), 1, [1, 2, 3, 4], [4, 5, 2]),
                    ("three parts at an edge, order 2", junction(), 2, [1, 2, 3], [2, 3, 2]),
                    ("a Surface on the cut", shared(), 1, [1, 2], [0, 0, 0]),
                    ("a Surface with Curves on the cut", shared(edged=true), 1, [1, 2], [0, 0, 0]),
                    ("hexahedron and pyramid", hexahedron_pyramid(), 1, [1, 2], [1, 3, 0]),
                    ("tetrahedron and prism", tetrahedron_prism(), 1, [1, 2], [1, 3, 0]),
                    ("tetrahedra, order 2", tetrahedra(:base), 2, [1, 2], [1, 1, 2]),
                    ("tetrahedra, order 3", tetrahedra(:cut), 3, [1, 2], [1, 0, 0]),
                    ("tetrahedra, order 4", tetrahedra(:cut), 4, [1, 2], [1, 0, 0]),
                    ("tetrahedra, order 5", tetrahedra(:cut), 5, [1, 2], [1, 0, 0]),
                    ("hexahedra, order 2", hexahedra(), 2, [1, 2], [1, 1, 0]),
                    ("hexahedra, order 3", hexahedra(), 3, [1, 2], [1, 1, 0]),
                    ("hexahedra, order 4", hexahedra(), 4, [1, 2], [1, 1, 0]),
                    ("prisms, order 3", prisms(), 3, [1, 2], [1, 1, 0]),
                    ("prisms, order 4", prisms(), 4, [1, 2], [1, 1, 0]),
                    ("pyramids, order 3", pyramids(), 3, [1, 2], [1, 1, 0]),
                    ("pyramids, order 4", pyramids(), 4, [1, 2], [1, 1, 0]),
                    ("prism and tetrahedron, order 2", prism_tetrahedron(), 2, [1, 2], [1, 1, 0]),
                    ("two squares", squares(), 1, [1, 2, 1, 2], [0, 2, 0]),
                    ("two squares without Curves", squares(edged=false), 1, [1, 2, 1, 2], [0, 3, 4])]
                A.clear(); A.option("Mesh.PartitionCreateGhostCells", 1)
                build_order(shape, order, path; groups=[(e[1], 100e[1] + e[2], [e[2]]) for e in shape[2]])
                before = described(); groups = members(); points = G.get_nodes()
                part = Dict(zip(sort!(collect(keys(owned(top())))), parts))
                @testset "$name" begin
                    for topology in (false, true)
                        A.option("Mesh.PartitionCreateTopology", Int(topology))
                        partition(parts; strict=true)
                        @test A.model.get_number_of_partitions() == maximum(parts)
                        @test faults(before, groups, part; topology) == []
                        @test new_entities() == (topology ? added : [0, 0, 0])
                        topology || G.unpartition()
                    end
                    parted = described(); model = A.model.get_current()
                    for binary in (order == 1 ? (0, 1) : (1,))
                        reopen(path; binary)
                        @test described() == parted
                        A.model.remove(); A.model.set_current(model)
                    end
                    G.unpartition()
                    @test described() == before && members() == groups
                    @test Set(nodes()) == Set(points[1]) && A.model.get_number_of_partitions() == 0
                end
            end
        end
    end
end

# The rules above do not say which way the cells of an interface go: like those of the
# lowest part they bound.
@testset "tags and cells of one cut in full" begin
    # The Surfaces of a generated Volume are bound by the side on which they lie.
    session(("Mesh.PartitionCreateTopology", 1)) do
        open_source("""Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,1,0};Point(4)={0,1,0};Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1,2,3,4};
            Plane Surface(1)={1};Transfinite Curve{1:4}=2;Transfinite Surface{1};Recombine Surface{1};Extrude{0,0,1}{Surface{1};Layers{2};Recombine;}""")
        G.generate(3); partition([1, 2]; strict=true); parts = [v for v in entities(3) if kind((3, v)) == "Partition"]
        @test [Int.(A.model.get_partitions(3, v)) for v in parts] == [[1], [2]] && all(v -> closed(3, v) && length(bounds(3, v)) == 6, parts)
    end
    session(("Mesh.PartitionCreateGhostCells", 1)) do
        build(skin()); partition([1, 2]; strict=true)
        @test Set(bounds(3, 12)) == Set([31, 33]) && Set(bounds(3, 13)) == Set([32, -33])
        @test bounds(2, 31) == [1] && bounds(2, 32) == [-1] && bounds(2, 33) == [-1]
        @test ghosts((3, 14)) == [(508, 2)] && ghosts((3, 15)) == [(507, 1)]
        build(squares()); partition([1, 2, 1, 2]; strict=true)
        lines = [only(values(owned(1, t)))[2] for t in entities(1) if kind((1, t)) == "Partition" && A.model.get_parent(1, t)[1] == 2]
        @test sort(lines) == [[14, 11], [16, 12]]
        # The Curve starts at its first Point.
        starts = [Int(only(only(G.get_elements(0, p)[3]))) for t in entities(1) if kind((1, t)) == "Partition" && A.model.get_parent(1, t)[1] == 2 for p in bounds(1, t)[1:1]]
        @test sort(starts) == [14, 16]
    end
end

@testset "a model read from a file is partitioned like the one written" begin
    session() do
        mktempdir() do dir
            build(declared()); before = described()
            reopen(joinpath(dir, "declared.msh"); binary=0)
            @test described() == before
            @test bounds(1, 41) == [1, 2] && bounds(2, 31) == [41, 45, -44]
            partition([1, 2]; strict=true)
            @test faults(before, Dict(), Dict(521 => 1, 522 => 2); topology=true) == []
        end
    end
end

# ------------------------------------------------------------------ errors
# The shape with some entities replaced or added.
function with((places, model)::Shape, changes...)
    new = Dict{Tuple{Int,Int},Entity}((e[1], e[2]) => e for e in [model; collect(Entity, changes)])
    return places, [new[k] for k in sort!(collect(keys(new)))]
end
# A cell of type `type` on the first nodes, added to the Surface or Volume `tag`.
function add_cell(tag, type)
    n = E.msh_num_nodes(type); last = Int(G.get_max_node_tag())
    fresh = collect(last+1:last+n)
    G.add_nodes(3, 11, fresh, [x for t in fresh for x in (0.0, 0.0, 10.0 + t)])
    G.add_elements_by_type(tag, type, [900], fresh); G.generate(3)
end
# The first line of Curve 46 gets a middle node of its own.
function move_middle()
    uid, (type, n) = minimum(collect(owned(1, 46)))
    G.remove_elements(1, 46, [uid]); G.add_nodes(1, 46, [5000], [9.0, 9, 9])
    G.add_elements_by_type(46, type, [uid], [n[1], n[2], 5000]); G.generate(3)
end

strict(count, tags, owners) = G.partition(count, tags, owners; strict_brep=true)

@testset "a model that does not fit is refused and stays as it was" begin
    session() do
        spare = line(50, 4, 5)
        mktempdir() do dir
            for (message, shape, parts, order, change) in [
                    ("do not cover its complete border", with(declared(), entity(2, 31, [41, 45], SKIN[1])), [1, 2], 1, nothing),
                    ("must lie on the actual Surface border", with(declared(), spare, entity(2, 31, [41, 45, -44, 50], SKIN[1])), [1, 2], 1, nothing),
                    ("unbound lower Curves", with(declared(), spare), [1, 2], 1, nothing),
                    ("repeats a Curve cell support", with(declared(), line(50, 1, 2)), [1, 2], 1, nothing),
                    ("does not lie on the actual Curve end", with(declared(), entity(1, 41, [3, 2], (1, [1, 2]))), [1, 2], 1, nothing),
                    ("has no actual Point15 cell", declared(), [1, 2], 1, () -> G.remove_elements(0, 5)),
                    ("exactly one actual Point15 cell", with(declared(), entity(0, 5, [], (15, [5]), (15, [5]))), [1, 2], 1, nothing),
                    ("signed start and end Point boundaries", with(declared(), entity(1, 41, [1], (1, [1, 2]))), [1, 2], 1, nothing),
                    ("nonbranching directed chain", with(rim(), entity(1, 41, [], (1, [1, 2]), (1, [1, 3]), (1, [2, 3]))), [1, 2], 1, nothing),
                    ("cannot have Point boundaries", with(rim(), point(1), entity(1, 41, [1], (1, [1, 2]), (1, [2, 3]), (1, [3, 1]))), [1, 2], 1, nothing),
                    ("positive oriented volume cells", hexahedron_pyramid(hexahedron=[1, 4, 3, 2, 5, 8, 7, 6]), [1, 2], 1, nothing),
                    ("positive oriented volume cells", tetrahedron_prism(prism=[5, 7, 6, 2, 3, 4]), [1, 2], 1, nothing),
                    ("positive oriented volume cells", tetrahedra(:base; second=[2, 4, 3, 7]), [1, 2], 2, nothing),
                    ("repeats a Surface cell support", hexahedron_pyramid(more=((3, [1, 2, 3, 4]),)), [1, 2], 1, nothing),
                    ("omits Region facets", hexahedron_pyramid(region=31:38), [1, 2], 1, nothing),
                    ("omits Region facets", shared(both=false), [1, 2], 1, nothing),
                    ("complete declared Surface boundary", with(regions(), entity(2, 30, [], (2, [1, 3, 2]))), [1, 2], 1, nothing),
                    ("every partition must own a volume cell", junction(), [1, 2, 4], 1, nothing),
                    ("does not uniquely cover its Region facets", with(declared_junction(), entity(2, 32, [], (2, [1, 2, 4])), entity(3, 11, 30:32, THREE...)), [1, 2, 3], 1, nothing),
                    ("every declared partition to own at least one Tet4", regions(), [1, 3], 1, nothing),
                    ("edge node disagrees", tetrahedra(:base), [1, 2], 2, move_middle),
                    ("complete cell families only", tetrahedra(:none), [1, 2], 2, () -> add_cell(41, 16)),
                    ("complete cell families only", tetrahedra(:none), [1, 2], 3, () -> add_cell(41, 39)),
                    ("complete cell families only", tetrahedra(:none), [1, 2], 3, () -> add_cell(41, 22)),
                    ("complete cell families only", tetrahedra(:none), [1, 2], 3, () -> add_cell(11, 32)),
                    ("nonmanifold edge", (TWO, [entity(2, 31, [], (2, [1, 2, 3]), (2, [1, 2, 4]), (2, [1, 2, 5]))]), [1, 2, 1], 1, nothing),
                    ("winding disagrees", (CUBES, [entity(2, 31, [], (2, [1, 2, 3])), entity(2, 32, [], (2, [1, 2, 4]))]), [1, 2], 1, nothing),
                    ("cell families only", (TWO, [point(1), point(2), line(11, 1, 2)]), [1], 1, nothing)]
                A.clear(); build_order(shape, order, joinpath(dir, "shape.msh"))
                change === nothing || change()
                @test accepted(message, [(strict, (maximum(parts), split_elements(parts)...))]; kept=() -> (described(), state())) == []
            end
            # A Curve in a part that none of its Surfaces has.
            A.clear(); build(squares()); tags, owners = split_elements([1, 2, 1, 2]); owners[7] = 2
            before = described()
            @test_throws "must match an actual Surface edge carrier" strict(2, tags, owners)
            @test described() == before
        end
    end
end

# Both ends of a prism with parameters on its Surfaces, Surface 32 a copy of 31.
@testset "periodic Surfaces and parameters stay with their nodes" begin
    session(("Mesh.SaveParametric", 1), ("Mesh.SaveAll", 1)) do
        mktempdir() do dir
            A.model.add("prism"); A.option("Mesh.Renumber", 0)
            foreach(t -> A.model.add_discrete_entity(2, t), 31:35); A.model.add_discrete_entity(3, 11, 31:35)
            for (tag, first, z) in ((31, 11, 0.0), (32, 14, 1.0))
                G.add_nodes(2, tag, first:first+2, [0, 0, z, 1, 0, z, 0, 1, z], [0.0, 0, 1, 0, 0, 1])
            end
            for (tag, n) in ((31, [11, 13, 12]), (32, [14, 15, 16]), (33, [11, 12, 15, 11, 15, 14]),
                             (34, [13, 11, 16, 11, 14, 16]), (35, [12, 13, 16, 12, 16, 15]))
                G.add_elements_by_type(tag, 2, UInt64[], n)
            end
            G.add_elements_by_type(11, 4, UInt64[], [11, 12, 13, 16, 11, 12, 16, 15, 11, 14, 15, 16]); G.generate(3)
            path = joinpath(dir, "prism.msh"); A.write(path)
            open(io -> print(io, "\$Periodic\n1\n2 32 31\n16 1 0 0 0 0 1 0 0 0 0 1 1 0 0 0 1\n3\n14 11\n15 12\n16 13\n\$EndPeriodic\n"), path, "a")
            A.model.add("periodic"); A.open(path)
            seen() = (G.get_periodic_nodes(2, 32), Dict(n => G.get_node(n)[1:2] for n in 11:16))
            before = seen()
            @test before[1].slave_nodes == 14:16 && before[1].master_nodes == 11:13 && before[2][15][2] == [1.0, 0.0]
            # Gmsh's own parts: nodes on an interface Curve have the first parameter there.
            partition([1, 2, 1])
            @test isequal(seen(), before) && filter(!isempty, [G.get_nodes(1, t)[3] for t in entities(1)]) == [[0, 1], [0, 1]]
            G.unpartition()
            @test isequal(seen(), before)
            partition([1, 2, 1]; strict=true)
            @test isequal(seen(), before)
            @test [A.model.get_parent(G.get_node(n)[3:4]...) for n in 11:16] == [(2, n < 14 ? 31 : 32) for n in 11:16]
            A.write(path); G.unpartition()
            @test isequal(seen(), before)
            A.model.add("again"); A.open(path)
            @test isequal(seen(), before) && A.model.get_number_of_partitions() == 2
        end
    end
end

end
