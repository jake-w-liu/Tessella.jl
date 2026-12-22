# What happens to nodes, elements and their tags when a mesh is added to by
# hand, generated again, changed or cleared. The model is a strip of five
# quadrangles swept with QuadTriNoNewVerts: its order-two mesh has several
# volume types and nodes owned by Points, Curves, Surfaces and the Volume.
module MeshRecordTests
using Test, Tessella
using Tessella.Elements: msh_dimension, msh_spec
const A = Tessella.API
const G = A.mesh

strip(; layers="1", height=1, x=0, first=1, name="sweep") = (p = first - 1; """
    Point($(p+1))={$x,0,0,1};Point($(p+2))={$(x+1),0,0,1};Point($(p+3))={$(x+1),1,0,1};Point($(p+4))={$x,1,0,1};
    Line($(p+1))={$(p+1),$(p+2)};Line($(p+2))={$(p+2),$(p+3)};Line($(p+3))={$(p+3),$(p+4)};Line($(p+4))={$(p+4),$(p+1)};
    Curve Loop($(p+1))={$(p+1),$(p+2),$(p+3),$(p+4)};Plane Surface($(p+1))={$(p+1)};
    Transfinite Curve{$(p+1),$(p+3)}=6;Transfinite Curve{$(p+2),$(p+4)}=2;Transfinite Surface{$(p+1)};Recombine Surface{$(p+1)};
    $name[]=Extrude{0,0,$height}{Surface{$(p+1)};Layers{$layers};Recombine;QuadTriNoNewVerts;};
    """)
const APART = "Point(40000)={10,10,10,1};\n"       # a Point of no Curve

function session(action, source=nothing; options...)
    A.initialize()
    try
        A.option("Mesh.Renumber", 0)
        lists = source === nothing ? nothing : mktempdir() do directory
            path = joinpath(directory, "records.geo")
            write(path, source)
            A.open_geo!(path; mesh_dim=0).lists
        end
        return lists === nothing ? action() : action(Int.(lists["sweep"]))
    finally
        A.finalize()
    end
end
entities(dim) = last.(A.model.get_entities(dim))
nodes() = G.get_nodes()[1]
elements() = reduce(vcat, G.get_elements()[2]; init=UInt64[])
place(n) = Tuple(G.get_node(n)[1])
types(dim, tag=-1) = Dict(Int(t) => length(e) for (t, e) in zip(G.get_elements(dim, tag)[1:2]...))
record(dim, tag) = (G.get_nodes(dim, tag), G.get_elements(dim, tag))
# The mesh without its tags: nodes with place, owner and parameters; cells.
shape(tag=nothing) = (
    Set((place(n), G.get_node(n)[2:4]...) for n in (tag === nothing ? nodes() : G.get_nodes(3, tag, true)[1])),
    Set((Int(t), Tuple(sort!(place.(c)))) for (t, _, ns) in zip((tag === nothing ? G.get_elements() : G.get_elements(3, tag))...)
        for c in eachcol(reshape(ns, msh_spec(t).nnodes, :))))
consistent() = allunique(nodes()) && allunique(elements()) && all(n -> n in Set(nodes()), reduce(vcat, G.get_elements()[3]; init=UInt64[]))
# Everything a refused call must leave alone.
state() = (repr(A.CURRENT[]), G.get_nodes(), G.get_elements(), G.get_max_node_tag(), G.get_max_element_tag(), copy(A.OPTIONS), copy(A.ELEMENT_VISIBILITY[]))
caches() = (A.CURRENT[], A.LAST_MESH[], A.LAST_MESH_CLASS[], A.LAST_MESH_HIGH_ORDER[], A.LAST_MESH_EDGES[], A.LAST_MESH_FACES[], A.LAST_MESH_LOCATOR[], A.LAST_MIXED_MESH_LOCATOR[])
function refuses(action, message)
    before, kept = state(), caches()
    @test_throws message action()
    @test state() == before && all(caches() .=== kept)
end

# ---------------------------------------------------------------- hand-made
@testset "elements added after generate take part in changes of the whole mesh" begin
    # A square of 9 nodes and a triangle beside it. Counts and tags are Gmsh
    # 4.15.2's.
    function square()
        A.model.occ.add_rectangle(0, 0, 0, 1, 1); A.model.occ.synchronize()
        foreach(c -> G.set_transfinite_curve(c, 3), 1:4)
        G.set_transfinite_surface(1); G.generate(2)
        A.model.add_discrete_entity(2, 9)
        G.add_nodes(2, 9, [1001, 1002, 1003], [2, 0, 0, 3, 0, 0, 2, 1, 0])
        G.add_elements(2, 9, [2], [[4001]], [[1001, 1002, 1003]])
    end
    session() do
        square(); G.create_edges(); G.create_faces()
        edges, ends = G.get_all_edges()
        @test (length(edges), length(G.get_all_faces(3)[1])) == (19, 9)
        # The edges keep their numbers when more elements follow.
        G.add_nodes(2, 9, [1004], [3, 1, 0]); G.add_elements(2, 9, [2], [[4002]], [[1002, 1004, 1003]])
        refuses(() -> G.create_edges([(2, 77)]), r"77")
        G.create_edges()
        @test G.get_edges(ends)[1] == edges && sort(G.get_all_edges()[1]) == 1:21
    end
    session() do
        square(); G.refine()
        @test (length(nodes()), types(2), types(2, 9)) == (31, Dict(2 => 36), Dict(2 => 4))
    end
    session() do
        square()
        @test sort(G.compute_renumbering("RCMK")[1]) == [1:9; 1001:1003]
        G.renumber_nodes()
        @test nodes() == 1:12 && G.get_elements(2, 9)[2:3] == ([[4001]], [[10, 11, 12]])
    end
end


@testset "nodes given to Points are found from every entity" begin
    session(strip()) do sweep
        given = Dict(t => UInt64(50000 + 3t) for t in entities(0))
        for (t, n) in given
            G.add_nodes(0, t, [n], A.model.get_value(0, t, Float64[]))
        end
        for (dim, count) in ((1, 2), (2, 4), (3, 8))
            all_tags = UInt64[]
            for t in entities(dim)
                tags, xyz, uv = G.get_nodes(dim, t, true, true)
                box = A.model.get_bounding_box(dim, t)
                inside = [n for (_, n) in sort!(collect(given)) if all(box[k] <= place(n)[k] <= box[k+3] for k in 1:3)]
                @test length(tags) == count && isempty(G.get_nodes(dim, t)[1])
                @test dim == 1 ? Set(tags) == Set(inside) : tags == inside      # by Point tag, as in Gmsh
                @test xyz == collect(Iterators.flatten(place.(tags)))
                @test dim == 3 ? isempty(uv) : maximum(abs, A.model.get_value(dim, t, uv) - xyz) <= 2e-11
                append!(all_tags, tags)
            end
            @test G.get_nodes(dim, -1, true)[1] == all_tags
        end
        every = G.get_nodes(-1, -1, true, true)
        @test length(every[1]) == 64 && Set(every[1]) == Set(values(given)) && isempty(every[3])
    end
    # The Point of a closed Curve is both its ends.
    session("Point(1)={.4,.3,.5};Point(2)={.5,.4,.5};Point(3)={.6,.3,.5};Point(4)={.5,.2,.5};Spline(10)={1,2,3,4,1};sweep[]={0};\n") do _
        G.add_nodes(0, 1, [50001], [.4, .3, .5])
        @test A.model.get_boundary([(1, 10)], false, false, false) == [(0, 1), (0, 1)]
        @test G.get_nodes(1, 10, true, true) == (UInt64[50001, 50001], repeat([.4, .3, .5], 2), [0., 0.])
        @test G.get_nodes(-1, -1, true) == (fill(UInt64(50001), 3), repeat([.4, .3, .5], 3), Float64[])
    end
end

@testset "a mesh without entities answers for all of them, CAD present: $cad" for cad in (false, true)
    session() do
        cad && A.model.add_point(10., 10., 10.; tag=40000)
        xyz = Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]
        lock(() -> A._replace_mesh_cache_locked!(Tessella.Mesh(xyz; tets=reshape(Int32[1, 2, 3, 4], 4, 1))), A.STATE_LOCK)
        for query in ((), (-1, -2, true, false), (-1, 40000, true, true))
            @test G.get_nodes(query...) == (UInt64[1, 2, 3, 4], vec(xyz), Float64[])
        end
    end
end

# --------------------------------------------------------- generating again
@testset "records of Points outside the CAD boundary stay" begin
    session(strip() * APART) do sweep
        A.model.add_discrete_entity(0, 41000)
        for (t, n, e, p) in ((40000, 50001, 60001, [10., 10., 10.]), (41000, 50003, 60003, [12., 13., 14.]))
            G.add_nodes(0, t, [n], p)
            G.add_elements_by_type(t, 15, [e], [n])
        end
        G.generate(1)
        kept = record.(0, (40000, 41000))
        for step in (() -> G.generate(3), () -> G.set_order(2), () -> G.set_order(1), () -> G.generate(3))
            step()
            @test record.(0, (40000, 41000)) == kept && consistent() && !isempty(types(3, sweep[2]))
        end
    end
    # Tags already in use, low or high, are not given out again.
    for (n, e) in ((1, 60001), (50001, 1), (80, 60001))
        session(strip() * APART) do sweep
            G.add_nodes(0, 40000, [n], [10., 10., 10.])
            G.add_elements_by_type(40000, 15, [e], [n])
            G.generate(3)
            @test G.get_node(n) == ([10., 10., 10.], Float64[], 0, 40000)
            @test G.get_element(e) == (15, UInt64[n], 0, 40000)
            @test consistent() && !(UInt64(n) in G.get_nodes(3, sweep[2], true)[1])
        end
    end
end

@testset "a Volume loses its cells to generate(2), a discrete one does not" for renumber in (0, 1)
    session(strip()) do sweep
        A.option("Mesh.Renumber", renumber)
        G.add_nodes(3, sweep[2], 50001:50004, [.2, .2, .2, .4, .2, .2, .2, .4, .2, .2, .2, .4])
        G.add_elements_by_type(sweep[2], 4, [60001], 50001:50004)
        A.model.add_discrete_entity(3, 42000)
        xyz = [10., 0., 0., 11., 0., 0., 10., 1., 0., 10., 0., 1.]
        G.add_nodes(3, 42000, 70001:70004, xyz)
        G.add_elements_by_type(42000, 4, [80001], 70001:70004)
        G.generate(2)
        @test isempty(G.get_nodes(3, sweep[2])[1]) && isempty(types(3, sweep[2]))
        n, e = renumber == 0 ? (70001:70004, 80001) : (25:28, length(elements()))
        @test record(3, 42000) == ((UInt64.(n), xyz, Float64[]), (Int32[4], [UInt64[e]], [UInt64.(n)]))
        @test consistent() && (renumber == 0 || sort(elements()) == 1:length(elements()))
    end
end

@testset "a node dropped by its Curve stays with the triangles using it: dimension $dim" for (dim, renumber) in ((3, 0), (1, 0), (2, 1))
    session(strip()) do sweep
        A.option("Mesh.Renumber", renumber)
        p = A.model.get_value(1, 1, [.5])
        G.add_nodes(1, 1, [100001], p, [.5])
        for t in (renumber == 1 ? (41001, 41000) : (41001,))
            A.model.add_discrete_entity(2, t, [1])
            own = 10t .+ (1, 2)
            G.add_nodes(2, t, collect(own), [t + 12., 13., 14., t + 13., 13., 14.])
            G.add_elements_by_type(t, 2, [3t], [100001, own...])
        end
        G.generate(0)
        G.generate(dim)
        n = G.get_elements(2, 41001)[3][1][1]
        @test !(n in G.get_nodes(1, 1)[1])
        @test G.get_node(n) == (p, Float64[], 2, renumber == 0 ? 41001 : 41000) && allunique(nodes())
        renumber == 0 ? (@test G.get_element(3 * 41001) == (2, UInt64[100001, 410011, 410012], 2, 41001)) :
            (@test G.get_elements(2, 41000)[3][1][1] == n)
    end
end

@testset "a Point keeps its node and element through every step, renumbering: $renumber" for renumber in (0, 1)
    session() do                                                   # Gmsh 4.15.2
        A.option("Mesh.Renumber", renumber)
        A.model.add_box(0, 0, 0, 1, 1, 1; tag=1)
        p = A.model.get_value(0, 1, Float64[])
        G.add_nodes(0, 1, [111], p)
        G.add_elements_by_type(1, 15, [777], [111])
        foreach(c -> G.set_transfinite_curve(c, 2), entities(1))
        foreach(s -> (G.set_transfinite_surface(s); G.set_recombine(2, s)), entities(2))
        G.set_transfinite_volume(1)
        n, e = renumber == 0 ? UInt64.((111, 777)) : UInt64.((1, 1))
        for (step, arg, volume, count) in ((G.generate, 3, 5, 8), (G.set_order, 2, 12, 27), (G.set_order, 1, 5, 8),
                (G.generate, 3, 5, 8), (G.generate, 2, 0, 8), (G.generate, 3, 5, 8), (G.generate, 1, 0, 20))
            arg == 1 && step === G.generate && foreach(c -> G.set_transfinite_curve(c, 3), entities(1))
            step(arg)
            @test record(0, 1) == (([n], p, Float64[]), (Int32[15], [[e]], [[n]])) && G.get_node(n) == (p, Float64[], 0, 1)
            @test length(nodes()) == count && consistent()
            @test types(3, 1) == (volume == 0 ? Dict() : Dict(volume => 1))
        end
    end
end

@testset "set_order(2) drops a node without elements" begin
    session() do                                                   # Gmsh 4.15.2
        A.model.add_box(0, 0, 0, 1, 1, 1; tag=1)
        A.model.add_discrete_entity(0, 41000)
        G.generate(3)
        n = Int(G.get_max_node_tag()) + 1
        G.add_nodes(0, 41000, [n], [10., 10., 10.])
        @test !(UInt64(n) in G.get_nodes(3, 1, true)[1]) && allunique(nodes())
        G.set_order(2)
        @test G.get_nodes(0, 41000)[1] == UInt64[9] && !(UInt64(n) in nodes()) && collect(keys(types(3, 1))) == [11]
        G.set_order(1)
        @test G.get_nodes(0, 41000)[1] == UInt64[9]
    end
end

@testset "each dimension is generated on its own" begin
    session(strip(layers="{1,1},{0.25,1}", height=-0.75)) do sweep
        for dim in 0:3
            G.generate(dim)
            present = msh_dimension.(G.get_elements()[1])
            @test dim == 0 ? isempty(nodes()) && isempty(present) : maximum(present) == dim   # generate(0) is empty in Gmsh too
            @test consistent() && all(G.get_node(n)[3:4] == (d, t) for d in 0:dim for t in entities(d) for n in G.get_nodes(d, t)[1])
        end
        @test types(2, 1) == Dict(3 => 5)
    end
end

@testset "MeshOnlyEmpty keeps Curve nodes, order $order" for order in (1, 2)
    session(strip(layers="{1,1},{0.25,1}")) do sweep
        G.generate(3)
        order == 2 && G.set_order(2)
        lower() = [Set(zip(eachcol(reshape(xyz, 3, :)), dim == 0 ? eachcol(reshape(xyz, 3, :)) : uv))
            for dim in (0, 1) for t in entities(dim) for (_, xyz, uv) in (G.get_nodes(dim, t, false, true),)]
        before, last = lower(), (G.get_max_node_tag(), G.get_max_element_tag())
        A.option("Mesh.ElementOrder", order)
        A.option("Mesh.MeshOnlyEmpty", 1)
        G.generate(1)
        @test lower() == before && consistent()
        @test all((G.get_max_node_tag(), G.get_max_element_tag()) .>= last)
    end
end

# --------------------------------------------------------- changing the mesh
@testset "tags, order and visibility change, the mesh does not" begin
    session(strip(layers="{1,1},{0.25,1}")) do sweep
        volume = sweep[2]
        G.generate(3)
        G.set_order(2)
        before = shape()
        for labels in (reverse(nodes()), UInt64[20000 + 5i for i in eachindex(nodes())])
            G.renumber_nodes(nodes(), labels)
            @test Set(nodes()) == Set(labels) && shape() == before
        end
        tags = elements()
        cells = G.get_element.(tags)
        G.renumber_elements(tags, reverse(tags))
        @test G.get_element.(reverse(tags)) == cells && shape() == before
        refuses(() -> G.renumber_elements(tags[1:2], fill(tags[1], 2)), r"duplicate element tag")
        own = reduce(vcat, G.get_elements(3, volume)[2])
        for shown in (0, 1)
            G.set_visibility(own, shown)
            @test all(==(shown), G.get_visibility(own))
        end
        cells = G.get_elements(3, volume)
        G.reverse([(3, volume)])
        @test G.get_elements(3, volume) != cells
        G.reverse([(3, volume)])
        @test G.get_elements(3, volume) == cells
        for (t, n) in types(3, volume)
            G.reorder_elements(t, volume, collect(n-1:-1:0))
        end
        @test G.get_elements(3, volume) != cells && shape() == before
        # Clearing the Volume leaves its boundary and the tags in use.
        refuses(() -> G.clear([(3, volume), (3, 90001)]), ArgumentError)
        lower() = [record(d, t) for d in 0:2 for t in entities(d)]
        kept, last = lower(), (G.get_max_node_tag(), G.get_max_element_tag())
        G.clear([(3, volume)])
        @test isempty(types(3, volume)) && lower() == kept && (G.get_max_node_tag(), G.get_max_element_tag()) == last
    end
end

@testset "Volumes in one place stay apart" begin
    session(strip() * strip(x=3, first=101, name="other")) do sweep
        for t in entities(0)
            p = A.model.get_value(0, t, Float64[])
            p[1] >= 3 && A.model.set_coordinates(t, p[1] - 3, p[2], p[3])
        end
        a, b = entities(3)
        G.generate(3)
        G.set_order(2)
        na, nb = (Set(G.get_nodes(3, v, true)[1]) for v in (a, b))
        @test isempty(intersect(na, nb)) && Set(nodes()) == union(na, nb) && Set(place.(na)) == Set(place.(nb))
        before = shape(b)
        G.clear([(3, a)])
        @test isempty(types(3, a)) && shape(b) == before
    end
end

@testset "names and owners in MSH files, order $order" for order in (1, 2)
    session(strip(layers="{1,1},{0.25,1}") * """
            l()=Curve{:};Physical Curve("lines",501)=l();Physical Surface("caps",502)={1,sweep[0]};
            Physical Surface("walls",504)={sweep[2],sweep[3],sweep[4],sweep[5]};Physical Volume("body",503)={sweep[1]};
            """) do sweep
        names = Dict((1, 501) => "lines", (2, 502) => "caps", (2, 504) => "walls", (3, 503) => "body")
        @test Dict(g => A.model.get_physical_name(g...) for g in A.model.get_physical_groups()) == names
        @test Set(A.model.get_entities_for_physical_group(2, 502)) == Set(sweep[1]) ∪ Set(1)
        G.generate(3)
        order == 2 && G.set_order(2)
        cells() = [(d, t, [(e, place.(n)) for (e, _, n) in zip(G.get_elements(d, t)...)]) for d in 1:3 for t in entities(d)]
        closed() = [Set(place.(G.get_nodes(d, t, true)[1])) for d in 1:3 for t in entities(d)]
        before = cells(), closed()
        A.option("Mesh.Renumber", 1)
        mktempdir() do directory
            for version in (2.2, 4.1), binary in (0, 1)
                path = joinpath(directory, "$version$binary.msh")
                A.option("Mesh.MshFileVersion", version)
                A.option("Mesh.Binary", binary)
                A.write(path)
                A.model.add("read")
                A.merge(path)
                @test Dict(g => A.model.get_physical_name(g...) for g in A.model.get_physical_groups()) == names
                @test cells() == before[1]
                version == 4.1 && @test closed() == before[2]      # MSH 2 has no entity boundaries
                A.model.remove()
                A.model.set_current(first(A.model.list()))
            end
        end
    end
end

@testset "a sweep that is too large changes nothing" begin
    session(strip(layers="900000")) do sweep
        G.generate(0)
        refuses(() -> G.generate(3), r"QuadTriNoNewVerts.*(resource|node|bound|large)")
    end
    session(strip()) do sweep
        foreach(c -> G.set_transfinite_curve(c, typemax(Int32)), (1, 3))
        refuses(() -> G.generate(3), r"(QuadTriNoNewVerts|transfinite).*(resource|node|bound|large)")
    end
end
end
