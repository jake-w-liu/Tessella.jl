# The mesh that the phases of a generation share, `mesh_authority`. Each fast way to
# extend, cut, label or copy it is compared with the general way, which checks or
# rebuilds everything; they must agree in all that they return.
module MeshAuthorityTests
using Test, Tessella
include("api_mesh_common.jl")
const E = Tessella.Elements
const T = Tessella

# Equal in all fields, whatever the type of the containers' elements holds.
function same(a, b)
    typeof(a) == typeof(b) || return false
    a isa AbstractDict && return keys(a) == keys(b) && all(same(a[k], b[k]) for k in keys(a))
    a isa Union{AbstractArray,Tuple} && return size_of(a) == size_of(b) && all(same(x, y) for (x, y) in zip(a, b))
    (isstructtype(typeof(a)) && !(a isa Union{Number,AbstractString,Symbol})) || return isequal(a, b)
    return all(same(getfield(a, k), getfield(b, k)) for k in fieldnames(typeof(a)))
end
size_of(x) = x isa Tuple ? length(x) : size(x)

# n by n unit faces.
function plane_grid(n)
    geo = A.model.geo
    point(i, j) = i * (n + 1) + j + 1
    along(i, j) = i * n + j + 1
    across(i, j) = (n + 1) * n + i * (n + 1) + j + 1
    for i in 0:n, j in 0:n
        geo.add_point(Float64(i), Float64(j), 0.0; tag=point(i, j))
    end
    for i in 0:n, j in 0:n-1
        geo.add_line(point(i, j), point(i, j + 1); tag=along(i, j))
        geo.add_line(point(j, i), point(j + 1, i); tag=across(j, i))
    end
    for (face, (j, i)) in enumerate(Iterators.product(0:n-1, 0:n-1))
        geo.add_curve_loop([along(i, j), across(i, j + 1), -along(i + 1, j), -across(i, j)]; tag=face)
        geo.add_plane_surface([face]; tag=face)
    end
    geo.synchronize()
end
authority() = A.CURRENT[].meshing.mesh_authority
# A mesh built by the public constructors from the parts of another one.
rebuilt(mesh, blocks, owners, labels, elementary, data=mesh.entity_data) = T.MixedMesh(mesh.coords, blocks;
    physical_names=mesh.physical_names, elementary_entities=elementary, entity_data=E._native_mixed_entity_data(data.entities;
        node_entities=data.node_entities, node_parametric=data.node_parametric, external_node_tags=data.external_node_tags,
        block_entities=owners, external_element_tags=labels))

@testset "each Surface is appended to one log" begin
    # The mesh was once rebuilt for every Surface: 400 faces took 9.8 s.
    results = map((false, true)) do verify          # true: each append is compared with a rebuild
        session(("Mesh.MeshSizeMax", 0.5)) do
            plane_grid(3)
            before = (M._MODEL_MESH_LOG_SEEDS[], M._MODEL_MESH_LOG_APPENDS[])
            M._MODEL_MESH_LOG_VERIFY[] = verify
            try
                G.generate(2)
            finally
                M._MODEL_MESH_LOG_VERIFY[] = false
            end
            @test (M._MODEL_MESH_LOG_SEEDS[], M._MODEL_MESH_LOG_APPENDS[]) .- before == (1, 9)
            state()
        end
    end
    @test results[1] == results[2]
end

# All testsets down to the next line of dashes read one mesh of four faces.
A.initialize(); A.option("General.Terminal", 0)
plane_grid(2)
A.model.add_physical_group(2, [2, 3]; tag=5)
A.option("Mesh.MeshSizeMax", 0.4)

@testset "generate(1) keeps a detached copy with unsigned Curve ends" begin
    G.generate(1)
    mesh, copy = authority().mesh, authority().carrier
    data, own = mesh.entity_data, copy.entity_data
    @test copy isa T.MixedMesh && T.validate(copy).ok
    @test copy.coords !== mesh.coords && own.external_node_tags !== data.external_node_tags && !any(copy.blocks .=== mesh.blocks)
    @test own.external_node_tags == data.external_node_tags && [b.nodes for b in copy.blocks] == [b.nodes for b in mesh.blocks]
    signed(d) = any(any(<(0), e.boundaries) for e in values(d.entities) if e.dim == 1)
    @test signed(data) && !signed(own)
    @test same(rebuilt(copy, copy.blocks, own.block_entities, own.external_element_tags, copy.elementary_entities), copy)
end

@testset "entity records need no second derivation" begin
    for dim in 1:2
        G.generate(dim)
        model, class = A.CURRENT[], A.LAST_MESH_CLASS[]
        before = deepcopy(model.meshing.attached)
        @test any(r -> !isempty(r.element_tags), values(before))
        A._dim01_reconcile_records!(model, collect(class.public_tags.authority), A.LAST_MESH[], Dict(t => t for t in class.public_tags.node_tags);
            runtime_parameters=class.node_parametric)
        @test same(model.meshing.attached, before)
    end
end

G.clear(); G.generate(2)       # in one step: the copy of the whole mesh is then a plain Mesh
const AUTHORITY = authority()
const MESH = AUTHORITY.mesh
const DATA = MESH.entity_data

@testset "appending a node to the log" begin
    log_of() = M._model_mesh_log(M._model_mesh_authority(MESH, AUTHORITY.done; private_rank=AUTHORITY.private_rank))
    add_node!(log, x, tag, uv=x[1:2]) = M._model_mesh_log_node!(log, x, (2, Int32(1)), collect(uv), tag, maximum(AUTHORITY.private_rank) + 1)
    # A row that the constructors refuse ends the log.
    for (x, tag) in (((NaN, 0.0, 0.0), typemax(UInt64)), ((0.25, 0.25, 0.0), DATA.external_node_tags[1]))
        log = log_of()
        @test !add_node!(log, x, tag) && !log.valid && M._model_mesh_log_authority!(log, AUTHORITY.done) === nothing
    end
    log = log_of()
    before = M._model_mesh_log_authority!(log, AUTHORITY.done)
    @test add_node!(log, (0.25, 0.25, 0.0), typemax(UInt64), [0.25, 0.25, 9.0])
    grown, n = M._model_mesh_log_authority!(log, AUTHORITY.done), size(MESH.coords, 2)
    @test grown.mesh.coords == [MESH.coords [0.25, 0.25, 0]] && grown.mesh.entity_data.node_parametric[end] == [0.25, 0.25]
    @test n + 1 in grown.products[(2, Int32(1))].rows
    @test before.mesh.coords == MESH.coords && length(before.private_rank) == n         # taken earlier: unchanged
end

@testset "the mesh of one entity, read in place, shared or copied" begin
    for (dim, tag) in ((0, 5), (1, 1), (1, 7), (2, 1), (2, 4))
        cut, view = M._model_mesh_product(AUTHORITY, dim, tag), M._model_mesh_product_rows(AUTHORITY, dim, tag)
        own = cut.entity_data
        @test view.mesh.coords[:, view.rows] == cut.coords && view.element_tags == own.external_element_tags
        @test all(isequal(getfield(DATA, k)[view.rows], getfield(own, k)) for k in (:external_node_tags, :node_entities, :node_parametric))
        @test [(b.msh, b.nodes, b.tags) for b in view.blocks] == [(b.msh, b.nodes, b.tags) for b in cut.blocks]
        for (producer_order, first_order) in ((false, false), (true, false), (true, true))
            copied = M._model_mesh_product(AUTHORITY, dim, tag; producer_order, first_order)
            shared = M._model_mesh_product(AUTHORITY, dim, tag; producer_order, first_order, shared=true)
            @test same(copied, shared) && shared.coords !== MESH.coords
            @test shared.entity_data.external_element_tags === AUTHORITY.products[(dim, Int32(tag))].element_tags
            @test shared.physical_names === MESH.physical_names && copied.physical_names !== MESH.physical_names
            @test all(r -> any(r === s for s in values(DATA.entities)), values(shared.entity_data.entities))
        end
    end
    @test M._model_mesh_product_rows(AUTHORITY, 1, 10_000) === M._model_mesh_product(AUTHORITY, 1, 10_000; shared=true) === nothing
    rows(a) = M._model_mesh_product_rows(a, 1, 1)
    cut(a, shared) = M._model_mesh_product(a, 1, 1; shared)
    rows(AUTHORITY); cut(AUTHORITY, true); cut(AUTHORITY, false)
    @test (@allocated rows(AUTHORITY)) <= 256
    @test 2 * (@allocated cut(AUTHORITY, true)) < (@allocated cut(AUTHORITY, false))
end

@testset "the input of a Surface against its product" begin
    actual = M._model_mesh_product(AUTHORITY, 2, 1; producer_order=true, first_order=true)
    input = AUTHORITY.surface_constructor_inputs[(2, Int32(1))]
    data, block = input.entity_data, only(input.blocks)
    labels = only(data.external_element_tags)
    variant(order, tags) = rebuilt(input, [T.ElementBlock(block.msh, block.nodes[:, order], block.tags[order])],
        [data.block_entities[1][order]], [tags], [input.elementary_entities[1][order]])
    bound(x) = M._model_surface_constructor_binding(actual, x, "test")
    @test M._model_surface_nodes_aligned(actual, input) && M._model_surface_cells_aligned(actual, input) && bound(input) === nothing
    n = length(labels)
    backwards = variant(n:-1:1, reverse(labels))        # another order takes the general check
    @test n >= 4 && !M._model_surface_cells_aligned(actual, backwards) && bound(backwards) === nothing
    exchanged = variant(1:n, labels[[2; 1; 3:n]])
    @test !M._model_surface_cells_aligned(actual, exchanged)
    @test accepted(ArgumentError, Any[(bound, (exchanged,)), (variant, (1:n, labels[[1; 1; 3:n]]))]; kept=Returns(0)) == []

    # An input may take over the cut made for it, but not what that shares.
    production = (node_tags=data.external_node_tags, node_owners=data.node_entities, node_parameters=data.node_parametric,
        element_tags=labels, constructor_mesh=input)
    shared = M._model_mesh_product(AUTHORITY, 2, 1; producer_order=true, shared=true)
    adopted = M._model_surface_constructor_input(production, shared, "test"; adopt=true)
    @test same(M._model_surface_constructor_input(production, M._model_mesh_product(AUTHORITY, 2, 1; producer_order=true), "test"), adopted)
    @test adopted.coords === shared.coords && adopted.entity_data.external_node_tags === shared.entity_data.external_node_tags
    @test adopted.entity_data.node_parametric !== shared.entity_data.node_parametric && adopted.physical_names !== MESH.physical_names
    @test bound(adopted) === nothing
end

@testset "the returned mesh has one block for each type" begin
    copied = A._copy_mesh(MESH)
    @test same(copied, MESH) && copied.coords !== MESH.coords && copied.entity_data.external_node_tags !== DATA.external_node_tags
    k = findfirst(b -> b.msh == 2, MESH.blocks)
    others, block = setdiff(eachindex(MESH.blocks), k), MESH.blocks[k]
    n = size(block.nodes, 2)
    halves = (1:n÷2, n÷2+1:n)
    part(b, r) = T.ElementBlock(2, b.nodes[:, r], b.tags[r])
    split(x, cut=(v, r) -> v[r]) = [[cut(x[k], halves[1])]; x[others]; [cut(x[k], halves[2])]]
    grouped(x) = [[x[k]]; x[others]]
    build(f, blocks) = rebuilt(MESH, blocks, f(DATA.block_entities), f(DATA.external_element_tags), f(MESH.elementary_entities))
    @test same(A._canonical_mixed_copy(build(split, split(MESH.blocks, part))), build(grouped, grouped(MESH.blocks)))
end

@testset "labels of refined cells" begin
    # Each parent is looked up by its position; the reference looks it up in a
    # catalog of the whole mesh. A parent that is not in the mesh gives no labels.
    carrier = AUTHORITY.carrier
    @test AUTHORITY.mesh.coords[:, AUTHORITY.carrier_rows] == carrier.coords
    children = Dict{UInt64,Vector{UInt64}}()
    for (tags, (msh, _)) in zip(AUTHORITY.carrier_cells, M._model_mesh_carrier_blocks(carrier)), t in tags
        t === nothing || (children[t] = 1000t .+ (1:(msh == 1 ? 2 : 4)))
    end
    plan = (refine_cell_tags=children,)
    function reference(previous)
        catalog, _ = M._model_mesh_primary_catalog(previous.mesh)
        blocks = M._model_mesh_carrier_blocks(previous.carrier)
        found = [get(catalog, t, (0, nothing))[2] == previous.carrier_rows[cells[:, i]] for (tags, (_, cells)) in zip(previous.carrier_cells, blocks) for (i, t) in enumerate(tags)]
        return all(found) ? [reduce(vcat, (children[t] for t in tags); init=UInt64[]) for tags in previous.carrier_cells] : []
    end
    with(; carrier=carrier, carrier_cells=AUTHORITY.carrier_cells) = M._ModelMeshAuthority((k === :carrier ? carrier : k === :carrier_cells ? carrier_cells :
        getfield(AUTHORITY, k) for k in fieldnames(M._ModelMeshAuthority))...)
    expected = reference(AUTHORITY)
    @test sum(length, expected) > 0 && M._model_mesh_refined_cell_tags(plan, AUTHORITY) == expected
    turned, unknown = copy(carrier.tris), copy.(AUTHORITY.carrier_cells)
    turned[1:2, 1] = turned[2:-1:1, 1]
    unknown[findfirst(!isempty, unknown)][1] = typemax(UInt64)
    for other in (with(carrier=T.Mesh(carrier.coords; segs=carrier.segs, tris=turned, seg_tag=carrier.seg_tag, tri_tag=carrier.tri_tag)), with(carrier_cells=unknown))
        @test reference(other) == M._model_mesh_refined_cell_tags(plan, other) == []
    end
end

# The mesh that `_dim01_finish!` makes of the cells, given one by one or as blocks,
# triangles first so that neither comes in the order of publication.
assembly() = A._Dim01Assembly(A._Dim01Node[], A._Dim01Cell[], Dict{UInt64,Int32}(), A.NODE_TAG_MAX[], A.ELEMENT_TAG_MAX[],
    Int(typemax(Int32)), Int(typemax(Int32)), "test")
function finished(blockwise, renumber, p2_pass; both=nothing)
    staged, all = M._model_mesh_transaction_copy(A.CURRENT[]), assembly()
    foreach(r -> A._dim01_add_node!(all, DATA.external_node_tags[r], Tuple(MESH.coords[:, r]), DATA.node_entities[r], DATA.node_parametric[r]), axes(MESH.coords, 2))
    columns = blockwise ? A._Dim01CellColumns() : nothing
    for k in sortperm([b.msh for b in MESH.blocks]; rev=true)
        b, owners, labels = MESH.blocks[k], DATA.block_entities[k], DATA.external_element_tags[k]
        blockwise ? A._dim01_add_cell_block!(columns, all, b.msh, b.nodes, owners, labels, b.tags) :
            foreach(c -> A._dim01_add_cell!(all, b.msh, (Int(E.msh_dimension(b.msh)), owners[c]), b.nodes[:, c], labels[c]; physical=b.tags[c]), axes(b.nodes, 2))
    end
    return A._dim01_finish!(all, staged, M.model_entities(staged), Set{Tuple{Int,Int32}}(), falses(length(all.nodes)), renumber, p2_pass;
        cells=both === nothing ? columns : both), all
end

@testset "cells in blocks finish like single cells" begin
    order(msh, owner) = (c = A._Dim01CellColumns(); append!(c.msh, msh); append!(c.owner, owner); c)
    @test A._dim01_cell_publication_order(order([], [])) === nothing
    sorted = ([15, 1, 2, 9, 3, 3], [(0, 1), (1, 1), (2, 1), (2, 1), (2, 1), (2, 2)])
    @test A._dim01_cell_publication_order(order(sorted...)) === nothing
    @test A._dim01_cell_publication_order(order([sorted[1]; 2], [sorted[2]; (2, 1)])) == [1, 2, 3, 4, 7, 5, 6]
    long = order(fill(2, 4096), fill((2, Int32(1)), 4096))
    @test A._dim01_cell_publication_order(long) === nothing && (@allocated A._dim01_cell_publication_order(long)) <= 256
    for renumber in (true, false), p2_pass in (false, true)
        (single, objects), (blocks, none) = finished(false, renumber, p2_pass), finished(true, renumber, p2_pass)
        @test isempty(none.cells) && all(same(getfield(single, k), getfield(blocks, k)) for k in
            (:mesh, :node_tag_map, :element_tag_map, :visibility_tag_map, :max_node_tag, :max_element_tag))
        @test same(single.model.meshing.attached, blocks.model.meshing.attached)
        @test issorted(objects.cells; by=A._dim01_cell_order)
        @test sort([c.tag for c in objects.cells]) == sort(reduce(vcat, single.mesh.entity_data.external_element_tags))
    end
    # A block is checked like its cells, and one finish takes one kind.
    add(msh, nodes...) = A._dim01_add_cell_block!(A._Dim01CellColumns(), assembly(), msh, cells(length(nodes), nodes...), Int32[1], UInt64[1], Int32[0])
    @test length(add(15, 1)) == 1
    @test accepted(ArgumentError, Any[(add, (2, 1, 2)), (() -> finished(false, true, false; both=add(15, 1)), ())]) == []
end

# ------------------------------------------------------------------------------
A.finalize()

@testset "a failed generation leaves the mesh" begin
    session() do
        open_source(replace(sweep(2, 2; layers="2", laterals="RecombLaterals"), "Recombine;" => ""))
        G.generate(2)
        kept, saved, before = authority(), deepcopy(authority()), state()
        @test_throws ArgumentError G.generate(3)
        @test authority() === kept && M._model_mesh_same(saved, kept) && state() == before
    end
end

@testset "a size callback is shared, not copied, with its data" begin
    model, bytes = M.GeoModel(), zeros(UInt8, 1_000_000)
    callback = (dim, tag, x, y, z, lc) -> (bytes[1] += UInt8(1); lc)
    M.set_size_callback!(model, callback)
    copy = M._model_mesh_transaction_copy(model)
    @test copy !== model && copy.meshing !== model.meshing && copy.points !== model.points && copy.meshing.size_callback === callback
    copy.meshing.size_callback(0, 1, 0.0, 0.0, 0.0, 1.0)
    @test bytes[1] == 1
    @test (@allocated M._model_mesh_transaction_copy(model)) < length(bytes) ÷ 2
end

@testset "a trusted refinement skips the checks only" begin
    refine(m; options...) = T.Refine._refine_uniform_traced(m; options...)
    X = [0.0 1 0 0 1; 0 0 1 0 1; 0 0 0 1 1]
    mesh = T.Mesh(X; segs=cells(2, 1, 2), tris=cells(3, 1, 2, 3, 2, 5, 3), tets=cells(4, 1, 2, 3, 4, 2, 5, 3, 4), seg_tag=Int32[7], tri_tag=Int32[8, 9], tet_tag=Int32[10, 11])
    checked, trusted = refine(mesh; require_positive_tets=false), refine(mesh; require_positive_tets=false, trusted=true)
    @test same(trusted.mesh, checked.mesh) && size(trusted.mesh.tets, 2) == 16
    @test (trusted.primary_map, trusted.midpoint_ids) == (checked.primary_map, checked.midpoint_ids)
    inverted = T.Mesh(X; tets=cells(4, 1, 3, 2, 4))
    @test_throws ArgumentError refine(inverted)
    @test size(refine(inverted; trusted=true).mesh.tets, 2) == 8
end

@testset "entity records of the stored types are checked like others" begin
    outcome(v; options...) = try E._mixed_int32_vector(v, "test"; options...) catch e; e isa ArgumentError ? e.msg : rethrow() end
    long = Int32.(1:40)
    for v in (Int32[], Int32[3, 1, 2], Int32[1, 0, 2], Int32[2, -1], Int32[4, 4], Int32[typemin(Int32)], long, [long; Int32(7)]),
            flags in ((), (:positive,), (:nonzero,), (:absolute_fits,), (:unique_values,), (:positive, :unique_values), (:nonzero, :absolute_fits))
        options = [k => true for k in flags]
        typed = outcome(v; options...)
        @test typed == outcome(Int.(v); options...) && typed !== v
    end
    bounds = (0.0, 1.0, 2.0, 3.0, 4.0, 5.0)
    entity(b=bounds; dim=2, options...) = E.MixedEntity(dim, 7, b; options...)
    typed = entity(physical_tags=Int32[3, 1], boundaries=Int32[1, -2], embedded_curves=Int32[9, 5])
    @test same(typed, entity(collect(bounds); physical_tags=[3, 1], boundaries=[1, -2], embedded_curves=[9, 5])) && typed.embedded_curves == [5, 9]
    @test same(entity((1.0, 2.0, 3.0); dim=0), entity((1.0, 2.0, 3.0, 1.0, 2.0, 3.0); dim=0))
    for call in (() -> entity((0.0, 1.0, 2.0, 3.0, Inf, 5.0)), () -> entity((4.0, 1.0, 2.0, 3.0, 4.0, 5.0)), () -> entity(boundaries=Int32[5], embedded_curves=Int32[5]),
            () -> entity(embedded_curves=Int32[5, 5]), () -> entity(dim=1, boundaries=Int32[1, 0]))
        @test_throws ArgumentError call()
    end
end

@testset "cells, faces and edges of a lattice of hexahedra" begin
    # Read from the lattice instead of a table of all cells, faces and edges.
    counts = (2, 3, 2)
    points = [(i, j, k) for i in 0:2 for j in 0:3 for k in 0:2]
    rows = Int32[mod(7p, 36) + 1 for p in 1:36]                 # the rows in another order
    place = Int32.(invperm(rows))
    at(p...) = rows[findfirst(==(p), points)]
    X = zeros(3, 36)
    foreach(p -> X[:, at(p...)] .= p, points)
    lattice = [(i, j, k) for i in 0:1 for j in 0:2 for k in 0:1][end:-1:1]
    hexes = reduce(hcat, [Int32[at(i, j, k), at(i+1, j, k), at(i+1, j+1, k), at(i, j+1, k), at(i, j, k+1), at(i+1, j, k+1), at(i+1, j+1, k+1), at(i, j+1, k+1)] for (i, j, k) in lattice])
    mesh = T.MixedMesh(X, [T.ElementBlock(5, hexes)])
    @test T.validate(mesh).ok
    columns(c) = A._higher_transfinite_hex_columns!(zeros(Int, counts...), c, rows, place, 4, 3)
    @test [columns(hexes)[(c .+ 1)...] for c in lattice] == 1:12
    scrambled, foreign = copy(hexes), copy(hexes)
    scrambled[:, 1] = hexes[[5:8; 1:4], 1]; foreign[1, 1] = hexes[2, 1]
    @test columns(scrambled) == columns(hexes) && count(iszero, columns(foreign)) == 1
    @test A._higher_lattice_boundary_faces(rows, counts) == first(M._volume_cell_boundary_faces(mesh))
    edges = M._volume_edge_set(mesh)
    @test all(A._higher_lattice_edge(place, counts, a, b) == (minmax(Int32(a), Int32(b)) in edges) for a in 1:36 for b in 1:36 if a != b)
    @test !A._higher_lattice_edge(place, counts, 0, 1) && !A._higher_lattice_edge(place, counts, 1, 37)
    session() do
        A.model.add_box(0, 0, 0, 1, 1, 1; tag=1)
        foreach(c -> G.set_transfinite_curve(c, 4), 1:12)
        foreach(s -> (G.set_transfinite_surface(s); G.set_recombine(2, s)), 1:6)
        G.set_transfinite_volume(1); G.generate(3)
        @test (types(2), types(3), length(nodes())) == (Dict(3 => 54), Dict(5 => 27), 64)
        @test measure(3) ≈ 1 atol = 1e-12
    end
end

@testset "cells still in the mesh, by label or by object" begin
    cell(tag) = A._Dim01Cell(A._Dim01CellStore(), 4, (3, Int32(1)), Int32[1, 2, 3, 4], UInt64(tag), nothing, Int32(0))
    alive, stale = [cell(t) for t in (3, 1, 2, 5)], A._Dim01Cell[cell(2)]
    repeated = [cell(1), cell(1), cell(2)]
    labels(all, block) = A._higher_live_cell_tags(A._higher_live_cells(all), all, block, "test")
    @test A._higher_live_cells(alive) isa Vector{Int32}
    @test all(A._higher_live_cells(c) isa IdDict for c in (repeated, [cell(0)], [cell(10_000_000)]))
    @test labels(alive, A._Dim01Cell[alive[2], A._DIM01_NO_CELL, alive[4]]) == [1, nothing, 5] && labels(repeated, repeated[2:2]) == [1]
    @test accepted(ArgumentError, Any[(labels, (alive, stale)), (labels, (repeated, stale))]; kept=Returns(0)) == []
end

@testset "nodes are welded at negative coordinates as at positive ones" begin
    weld(x, y) = A._higher_bound_rows_check((mesh=(coords=[x; 0.0; 0.0;;],),), (coords=[y; 0.0; 0.0;;],), Int32[1], 1, "weld")
    for x in (1000.0, -1000.0)
        @test weld(x, prevfloat(x)) === weld(x, nextfloat(x)) === nothing
        @test_throws ArgumentError weld(x, x + sign(x) * 1e-9)
    end
end
end
