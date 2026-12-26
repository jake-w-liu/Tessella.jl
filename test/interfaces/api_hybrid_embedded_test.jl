# Points, curves and sheets embedded in one Region of six Quad4 faces. Every
# case below gets the same checks on the Tet4/Pyramid5 volume mesh.
module HybridEmbeddedTests
using Test, LinearAlgebra, Tessella
const A = Tessella.API
const E = Tessella.Elements
const M = Tessella.Model

function cube(; inward=true)
    corners = ((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
    for (tag, p) in enumerate(corners)
        A.model.add_point(p...; tag, meshSize=1.0)
    end
    edges = ((1,2),(2,3),(3,4),(4,1),(5,6),(6,7),(7,8),(8,5),(1,5),(2,6),(3,7),(4,8))
    for (tag, ends) in enumerate(edges)
        A.model.add_line(ends...; tag)
        A.mesh.set_transfinite_curve(tag, 2)
    end
    loops = ((1,2,3,4),(5,6,7,8),(1,10,-5,-9),(2,11,-6,-10),(3,12,-7,-11),(4,9,-8,-12))
    for (tag, loop) in enumerate(loops)
        A.model.add_curve_loop(inward && tag > 1 ? [-l for l in reverse(loop)] : collect(loop); tag)
        A.model.add_plane_surface([tag]; tag)
        A.mesh.set_transfinite_surface(tag)
        A.mesh.set_recombine(2, tag)
    end
    A.model.add_surface_loop(collect(1:6); tag=1)
    A.model.add_volume([1]; tag=1)
end

points!(first, ps; size=1.0) =
    foreach(((k, p),) -> A.model.add_point(p...; tag=first + k - 1, meshSize=size), enumerate(ps))

function ring!(first, ps; nodes=2, size=1.0)
    points!(first, ps; size)
    tags = collect(first:first+length(ps)-1)
    for (k, tag) in enumerate(tags)
        A.model.add_line(tag, tags[mod1(k + 1, end)]; tag)
        A.mesh.set_transfinite_curve(tag, nodes)
    end
    return tags
end

function sheet!(first, ps; nodes=2, polygon=false)
    A.model.add_curve_loop(ring!(first, ps; nodes); tag=first)
    A.model.add_plane_surface([first]; tag=first)
    polygon ? A.mesh.set_algorithm(2, first, 3) : A.mesh.set_transfinite_surface(first)
    A.mesh.embed(2, [first], 3, 1)
end

function curve!(first, ends)
    points!(first, ends)
    A.model.add_line(first, first + 1; tag=first)
    A.mesh.set_transfinite_curve(first, 3)
    A.mesh.embed(1, [first], 3, 1)
end

point!(tag, p) = (points!(tag, (p,)); A.mesh.embed(0, [tag], 3, 1))

function holed!()
    ring!(101, ((.2,.2,.5),(.8,.2,.5),(.8,.8,.5),(.2,.8,.5)); size=.5)
    ring!(105, ((.35,.35,.5),(.65,.35,.5),(.65,.65,.5),(.35,.65,.5)); size=.5)
    A.model.add_curve_loop([101,102,103,104]; tag=101)
    A.model.add_curve_loop([-108,-107,-106,-105]; tag=102)
    A.model.add_plane_surface([101,102]; tag=101)
    A.mesh.embed(2, [101], 3, 1)
end

const POINT = (.25,.3,.4)
const CURVE = ((.25,.3,.4),(.75,.6,.55))
const TRI = ((.35,.35,.45),(.65,.35,.45),(.5,.65,.45))
const QUAD = ((.3,.3,.45),(.7,.3,.45),(.7,.7,.45),(.3,.7,.45))
const PENTAGON = ((.25,.25,.45),(.625,.25,.45),(.75,.5,.45),(.625,.75,.45),(.25,.75,.45))
const HEXAGON = ((.25,.375,.45),(.375,.25,.45),(.625,.25,.45),(.75,.375,.45),(.625,.75,.45),(.375,.75,.45))
square(z) = ((.25,.25,z),(.75,.25,z),(.75,.75,z),(.25,.75,z))

function inventory!(; curve2=((.3,.68,.4),(.72,.7,.58)), point=(.7,.45,.65))
    curve!(101, ((.24,.3,.4),(.64,.3,.45)))
    curve!(201, curve2)
    point!(105, point)
    point!(106, (.35,.5,.65))
end

function session(body; factor=-0.1)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        A.option("Mesh.OptimizePyramids", factor)
        body()
    finally
        A.finalize()
    end
end

snapshot() = (A.model.get_entities(), A.mesh.get_nodes(), A.mesh.get_elements(),
              A.mesh.get_max_node_tag(), A.mesh.get_max_element_tag())

columns(kind, uids, nodes) = eachcol(reshape(nodes, E.msh_num_nodes(kind), length(uids)))
records(dim, tag) = Dict(uid => (Int(kind), Tuple(cell))
    for (kind, uids, nodes) in zip(A.mesh.get_elements(dim, tag)...)
    for (uid, cell) in zip(uids, columns(kind, uids, nodes)))
function positions(owner...)
    ids, xyz, _ = A.mesh.get_nodes(owner...)
    return Dict(uid => xyz[3k-2:3k] for (k, uid) in enumerate(ids))
end
supports(cells) = sort!([(kind, sort(collect(nodes))) for (kind, nodes) in values(cells)])
key(nodes) = Tuple(sort!(collect(nodes)))
sides(face) = (minmax(face[1], face[2]), minmax(face[2], face[3]), minmax(face[3], face[1]))

# The tetrahedra around an interior edge close into one cycle.
function closed_link(tets, edge)
    links = Set(key(setdiff(cell, edge)) for cell in tets if edge ⊆ cell)
    graph = Dict{UInt64,Vector{UInt64}}()
    for (a, b) in links
        push!(get!(graph, a, UInt64[]), b); push!(get!(graph, b, UInt64[]), a)
    end
    all(n -> length(n) == 2, values(graph)) && length(links) >= 3 || return false
    reached = Set{UInt64}(); pending = [first(keys(graph))]
    while !isempty(pending)
        uid = pop!(pending); uid in reached && continue
        push!(reached, uid); append!(pending, graph[uid])
    end
    return length(reached) == length(graph)
end

const FACES = Dict(4 => ((1,2,3),(1,2,4),(1,3,4),(2,3,4)),
                   7 => ((1,2,3,4),(1,2,5),(2,3,5),(3,4,5),(4,1,5)))

# Positive cells that fill the unit cube, bounded by exactly the six quads.
function check_volume(xyz)
    volume = records(3, 1)
    cells = Dict(k => [collect(n) for (kind, n) in values(volume) if kind == k] for k in (4, 7))
    @test Set(first.(values(volume))) == Set((4, 7)) && length(cells[7]) == 6
    det4(a, b, c, d) = det(hcat(xyz[b]-xyz[a], xyz[c]-xyz[a], xyz[d]-xyz[a])) / 6
    sizes = vcat([det4(c...) for c in cells[4]],
                 [det4(c[[1,2,3,5]]...) + det4(c[[1,3,4,5]]...) for c in cells[7]])
    @test all(>(0), sizes)
    @test sum(sizes) ≈ 1 atol=2e-10
    incidence = Dict{Tuple,Int}()
    for (kind, list) in cells, cell in list, slots in FACES[kind]
        face = key(cell[collect(slots)])
        incidence[face] = get(incidence, face, 0) + 1
    end
    quads = Set(key(only(last(A.mesh.get_elements(2, s)))) for s in 1:6)
    @test all(in((1, 2)), values(incidence))
    @test Set(f for (f, n) in incidence if n == 1) == quads
    @test Tessella.validate(A.mesh.get()).ok
    return cells, incidence
end

function check_roundtrip(xyz, lower)
    mktempdir() do directory
        path = joinpath(directory, "embedded.msh")
        ids = collect(keys(xyz)); view = A.view.add("x")
        A.view.add_model_data(view, 0, A.model.get_current(), "NodeData", ids, [[xyz[uid][1]] for uid in ids])
        A.view.write(view, path)
        mesh = E.read_mixed_msh(path); data = mesh.entity_data
        @test Tessella.validate(mesh).ok
        row = Dict(uid => k for (k, uid) in enumerate(data.external_node_tags))
        @test keys(row) == keys(xyz)
        @test all(maximum(abs.(mesh.coords[:, row[uid]] .- p)) <= 8eps() for (uid, p) in xyz)
        for (owner, cells) in lower
            @test all(data.node_entities[row[uid]] == owner for uid in keys(positions(owner...)))
            @test cells == Dict(uid => (Int(block.msh), Tuple(data.external_node_tags[block.nodes[:, k]]))
                for (b, block) in enumerate(mesh.blocks) if E.msh_dimension(block.msh) == owner[1]
                for (k, uid) in enumerate(data.external_element_tags[b]) if data.block_entities[b][k] == owner[2])
        end
    end
end

# `same`: what volume meshing keeps of the embedded cells: their element tags
# (:tags), the set of tags (:pool), or the connected nodes only (:nodes).
cases = (
    (name="Point", build=()->point!(101, POINT), tris=0, edges=0, same=:tags),
    (name="Curve", build=()->curve!(101, CURVE), tris=0, edges=2, same=:tags),
    (name="triangle", build=()->sheet!(101, TRI), tris=1, edges=3, same=:tags),
    (name="quadrilateral", build=()->sheet!(101, QUAD), tris=2, edges=5, same=:tags),
    (name="pentagon", build=()->sheet!(101, PENTAGON; polygon=true), tris=3, edges=7, same=:nodes),
    (name="hexagon", build=()->sheet!(101, HEXAGON; polygon=true), tris=4, edges=9, same=:nodes),
    (name="subdivided sheet", build=()->sheet!(101, square(.45); nodes=3), tris=8, edges=16, same=:pool),
    (name="holed sheet", build=holed!, tris=8, edges=16, same=:pool),
    (name="two sheets", build=()->(sheet!(101, square(.35); nodes=3);
        sheet!(111, ((.35,.35,.7),(.65,.35,.7),(.5,.65,.7)))), tris=9, edges=19, same=:pool),
    (name="two Points and two Curves", build=inventory!, tris=0, edges=4, same=:tags),
    (name="Points, Curves and a sheet", build=()->(inventory!();
        sheet!(301, ((.15,.15,.2),(.45,.15,.2),(.3,.45,.2)))), tris=1, edges=7, same=:pool))

@testset "embedded $(case.name)" for case in cases
    session() do
        case.same === :nodes && A.option("Mesh.Renumber", 0)
        cube(); case.build()
        A.mesh.generate(2)
        owners = [(d, t) for (d, t) in A.model.get_entities() if t > 100]
        before = Dict(o => records(o...) for o in owners)
        nodes = Dict(o => positions(o...) for o in owners)
        A.option("Mesh.MeshOnlyEmpty", 1)
        A.mesh.generate(3)
        lower = Dict(o => records(o...) for o in owners)
        @test Dict(o => positions(o...) for o in owners) == nodes
        @test all(supports(lower[o]) == supports(before[o]) for o in owners)
        case.same === :tags && @test lower == before
        case.same === :pool && @test all(keys(lower[o]) == keys(before[o]) for o in owners)

        xyz = positions()
        cells, incidence = check_volume(xyz)
        tris = [n for o in owners if o[1] == 2 for (_, n) in values(lower[o])]
        edges = Set(minmax(n...) for o in owners if o[1] == 1 for (_, n) in values(lower[o]))
        foreach(t -> union!(edges, sides(t)), tris)
        @test (length(tris), length(edges)) == (case.tris, case.edges)
        inside = Set(uid for o in owners for uid in keys(nodes[o]))
        @test inside ⊆ Set(Iterators.flatten(cells[4]))
        @test isdisjoint(inside, Iterators.flatten(cells[7]))
        @test all(e -> closed_link(cells[4], e), edges)
        for tri in tris                                # one tetrahedron on each side
            a, b, c = (xyz[uid] for uid in tri)
            apex = [only(setdiff(cell, tri)) for cell in cells[4] if tri ⊆ cell]
            @test length(apex) == incidence[key(tri)] == 2
            @test prod(dot(cross(b-a, c-a), xyz[uid]-a) for uid in apex) < 0
        end
        check_roundtrip(xyz, lower)
    end
end

@testset "the hole of a sheet stays open" begin
    session() do
        cube(); holed!(); A.mesh.generate(2)
        use = Dict{Tuple,Int}()
        for (_, tri) in values(records(2, 101)), side in sides(tri)
            use[side] = get(use, side, 0) + 1
        end
        rims = Set(minmax(n...) for t in 101:108 for (_, n) in values(records(1, t)))
        @test length(rims) == 8 && Set(e for (e, n) in use if n == 1) == rims
    end
end

@testset "Pyramid apices" begin
    # A negative factor places each apex at -factor*sqrt(2) along the normal.
    session() do
        cube(); point!(101, POINT); A.mesh.generate(2)
        clock = A.mesh.get_max_node_tag()
        A.option("Mesh.MeshOnlyEmpty", 1); A.mesh.generate(3)
        h = .1sqrt(2.0); xyz = positions()
        expected = ([.5,.5,h],[.5,.5,1-h],[.5,h,.5],[1-h,.5,.5],[.5,1-h,.5],[h,.5,.5])
        @test all(isapprox(xyz[clock+k], expected[k]; atol=8eps(), rtol=0) for k in 1:6)
    end
    # Other factors use the relocation kernel, which ignores their size.
    results = map((0.0, 2.0, 0.7)) do factor
        session(; factor) do
            cube(); A.mesh.generate(2)
            clock = A.mesh.get_max_node_tag()
            A.option("Mesh.MeshOnlyEmpty", 1); A.mesh.generate(3)
            xyz = positions(); check_volume(xyz)
            @test keys(positions(3, 1)) == Set(clock .+ UInt64.(1:6))
            @test all(uid -> all(x -> 0 < x < 1, xyz[uid]), clock .+ UInt64.(1:6))
            snapshot()
        end
    end
    @test allequal(results)
    session(; factor=0.0) do                           # outward Face loops
        cube(; inward=false); point!(101, POINT); A.mesh.generate(3)
        check_volume(positions())
    end
end

drop_first(dim, tag) = A.mesh.remove_elements(dim, tag, [first(A.mesh.get_elements(dim, tag)[2][1])])
raise(ps, k, p) = Base.setindex(ps, p, k)
@testset "rejected without publication: $name" for (name, build, change) in (
    ("Point outside", ()->point!(101, (2.,.3,.4)), nothing),
    ("Point on a Face", ()->point!(101, (.5,.5,0.)), nothing),
    ("Point without a node", ()->point!(101, POINT), ()->A.mesh.remove_elements(0, 101)),
    ("Curve outside", ()->curve!(101, raise(CURVE, 2, (1.25,.6,.55))), nothing),
    ("Curve on a Face", ()->curve!(101, ((.25,.3,0.),(.75,.6,0.))), nothing),
    ("Curve with a gap", ()->curve!(101, CURVE), ()->drop_first(1, 101)),
    ("triangle outside", ()->sheet!(101, raise(TRI, 2, (1.25,.35,.45))), nothing),
    ("triangle on a Face", ()->sheet!(101, map(p->(p[1], p[2], 0.), TRI)), nothing),
    ("triangle without cells", ()->sheet!(101, TRI), ()->A.mesh.remove_elements(2, 101)),
    ("quadrilateral outside", ()->sheet!(101, ((.3,.3,.45),(1.25,.3,.45),(1.25,.7,.45),(.3,.7,.45))), nothing),
    ("quadrilateral on a Face", ()->sheet!(101, map(p->(p[1], p[2], 0.), QUAD)), nothing),
    ("quadrilateral with a gap", ()->sheet!(101, QUAD), ()->drop_first(2, 101)),
    ("quadrilateral without a side", ()->sheet!(101, QUAD), ()->A.mesh.remove_elements(1, 101)),
    ("inventory with a Point outside", ()->inventory!(; point=(1.2,.45,.65)), nothing),
    ("inventory with a Curve on a Face", ()->inventory!(; curve2=((.3,.68,0.),(.72,.7,0.))), nothing),
    ("inventory without a Point node", inventory!, ()->A.mesh.remove_elements(0, 105)),
    ("inventory with a Curve gap", inventory!, ()->drop_first(1, 201)),
    ("apices beyond the cube", ()->nothing, ()->A.option("Mesh.OptimizePyramids", -1.0)))
    session() do
        cube(); build(); A.mesh.generate(2)
        A.option("Mesh.MeshOnlyEmpty", 1)
        change === nothing || change()
        before = snapshot()
        @test_throws ArgumentError A.mesh.generate(3)
        @test snapshot() == before
    end
end

@testset "outward Face loops put normal apices outside" begin
    session() do
        cube(; inward=false); A.mesh.generate(2)
        A.option("Mesh.MeshOnlyEmpty", 1)
        before = snapshot()
        @test_throws ArgumentError A.mesh.generate(3)
        @test snapshot() == before
    end
end

receipt() = get(A.CURRENT[].meshing.mesh_authority.surface_constructor_inputs, (2, Int32(101)), nothing)
@testset "reversed sheet triangles" begin
    # A reversed Tri keeps its tag and place, as in Gmsh's reverseElements.
    # One reversed Tri makes the sheet incoherent.
    session() do
        A.option("Mesh.Renumber", 0)
        cube(); sheet!(101, PENTAGON; polygon=true); A.mesh.generate(2)
        constructor = receipt()
        A.mesh.reverse_elements([first(A.mesh.get_elements(2, 101)[2][1])])
        A.option("Mesh.MeshOnlyEmpty", 1)
        @test constructor !== nothing && receipt() === constructor
        before = snapshot()
        @test_throws "embedded Surface has incoherent or nonmanifold actual triangle edges" A.mesh.generate(3)
        @test snapshot() == before
    end
    # All reversed: coherent. Gmsh 4.15.2 gives 49 Tet4 and 6 Pyramid5.
    session() do
        A.option("Mesh.Renumber", 0)
        cube(); sheet!(101, PENTAGON; polygon=true); A.mesh.generate(2)
        constructor = receipt()
        A.mesh.reverse_elements(collect(A.mesh.get_elements(2, 101)[2][1]))
        A.option("Mesh.MeshOnlyEmpty", 1)
        @test constructor !== nothing && receipt() === constructor
        A.mesh.generate(3)
        cells, _ = check_volume(positions())
        Sys.iswindows() && Sys.ARCH === :x86_64 && @test length(cells[4]) == 49
    end
end

@testset "sheet planarity" begin
    # A rotated square whose Float64 corners are not exactly coplanar.
    o = (.35,.35,.35); u = .25 .* (.8,.6,0.); v = .25 .* (-.36,.48,.8)
    rotated = (o, o .+ u, o .+ (u .+ v), o .+ v)
    @test Tessella.Predicates.orient3(rotated...) != 0
    session(; factor=0.0) do
        cube(); sheet!(101, rotated); A.mesh.generate(2)
        model = A.CURRENT[]; authority = model.meshing.mesh_authority; caller = "sheet planarity"
        input = M._model_native_hybrid_volume_input(model, 1, authority, caller)
        witness = input.embedded_surface
        @test Set(r.coordinate for r in witness.records) == Set(rotated)
        @test Set(r.node_owner for r in witness.records) == Set((0, Int32(t)) for t in 101:104)
        @test length(witness.lower_cells) == 8 && length(witness.triangles) == 2
        @test M._model_native_hybrid_surface_source_certificate(witness, authority,
            input.node_uids, input.coordinates, caller) === nothing
        constraints = M._model_native_hybrid_surface_constraints(input, input.node_uids, caller)
        @test length(constraints.facets) == 2 && length(constraints.edges) == 5
        @test M._model_native_hybrid_surface_containment_certificate(input, caller) === nothing
    end
    session(; factor=0.0) do
        cube(); sheet!(101, QUAD); A.mesh.generate(2)
        A.model.set_coordinates(104, .3, .7, .46)
        A.option("Mesh.MeshOnlyEmpty", 1)
        before = snapshot()
        @test_throws "not a certified planar sheet" A.mesh.generate(3)
        @test snapshot() == before
    end
end

# Sheets in an OpenCASCADE box with one face of quadrangles: a disk, whose boundary is one
# closed curve, a spline patch, and the side of a cylinder, whose seam bounds nothing.
# Gmsh 4.15.2 gives the box with the disk 939 tetrahedra and 44 pyramids as well.
@testset "a volume with quadrangles around a $name" for (name, build) in (
        ("disk", occ -> occ.add_disk(.5, .5, .55, .2, .2)),
        ("spline patch", occ -> begin
            p = [occ.add_point(x...) for x in ((.3,.3,.5), (.7,.3,.6), (.7,.7,.5), (.3,.7,.6))]
            occ.add_surface_filling(occ.add_wire([occ.add_line(p[k], p[mod1(k + 1, 4)]) for k in 1:4]))
        end),
        ("cylinder", occ -> begin
            pipe = occ.add_cylinder(.5, .5, .3, 0, 0, .4, .2); occ.synchronize()
            side = only(t for (_, t) in A.model.get_entities(2) if A.model.get_type(2, t) == "Cylinder")
            occ.remove([(3, pipe)]); occ.remove([(2, t) for (_, t) in occ.get_entities(2) if t > 6 && t != side])
            side
        end))
    session(; factor=0) do
        occ = A.model.occ; box = occ.add_box(0, 0, 0, 1, 1, 1); sheet = build(occ); occ.synchronize()
        A.mesh.set_recombine(2, 5); A.mesh.embed(2, [sheet], 3, box)
        A.option("Mesh.MeshSizeMax", .2); A.option("Mesh.MeshSizeMin", .2); A.mesh.generate(3)
        types, tags, nodes = A.mesh.get_elements(3, box)
        @test types == [4, 7] && sum(t -> sum(A.mesh.get_element_qualities(t, "volume")), tags) ≈ 1
        name == "disk" && Sys.iswindows() && @test length.(tags) == [939, 44]
        faces = Dict{Vector{Int},Int}()
        for tet in eachcol(reshape(Int.(nodes[1]), 4, :)), k in 1:4
            face = sort(tet[1:4 .!= k]); faces[face] = get(faces, face, 0) + 1
        end
        triangles = reshape(Int.(only(A.mesh.get_elements(2, sheet)[3])), 3, :)
        @test all(t -> get(faces, sort(t), 0) == 2, eachcol(triangles))
    end
end

end
