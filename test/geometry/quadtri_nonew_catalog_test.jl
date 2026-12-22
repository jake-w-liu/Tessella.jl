# The bounded NoNew catalogs, called directly. Regions that share walls reach
# them through the planner with whatever cell order the Source mesh has, so
# each must accept any order and any starting corner, and refuse a Source that
# is not the shape it was asked for.
module NoNewCatalogTests
using Test, Tessella
using Tessella.Elements: MixedMesh, ElementBlock
using Tessella.MeshTypes: Mesh, nnodes
using Tessella.Model: mesh_model_surface
for name in ("two_tri", "long_strip", "rect_grid", "b4_rec_strip")
    include("quadtri_nonew_$(name)_certificates.jl")
end
const M = Tessella.Model
const TwoTri = QuadTriNoNewTwoTriCertificates
const Long = QuadTriNoNewLongStripCertificates
const Grid = QuadTriNoNewRectGridCertificates
const B4 = QuadTriNoNewB4RecStripCertificates

function opened(C, f)
    geometry = C.execute(f.source; dim=0)
    top, body, walls... = Int.(geometry.lists["sweep"])
    model = geometry.model
    return (; model, top, body, walls=Tuple(walls), params=M._extrude_gate(model, 3, body), spec=model.meshing.extrude_specs[(3, body)])
end
quads(mesh) = only(Long.blocks(mesh)).nodes
# The cells in `order`, each starting at another corner.
turned(mesh, order, turn) = MixedMesh(mesh.coords,
    [ElementBlock(3, reduce(hcat, (circshift(quads(mesh)[:, c], turn + k - 1) for (k, c) in enumerate(order))))])
orders(n) = (collect(1:n), collect(n:-1:1), circshift(collect(1:n), 1))

@testset "strip of $n quads in any cell order, recombined sides: $laterals" for n in (3, 4), laterals in (false, true)
    step(name) = getfield(M, Symbol(:_extrude_nonew_, n == 3 ? :three : :four, :_quad_strip_, name))
    f = Long.fixture("order"; quads=n, laterals, layers=:three, height=-1.)
    s = opened(Long, f)
    original = mesh_model_surface(s.model, f.surface)
    levels, refs = M._extrude_nonew_levels(s.params, "order"; source_nodes=2n + 2,
        extra_nodes=laterals ? n : 0, cells_per_interval=(laterals ? 7 : 6) * n)
    for order in orders(n), turn in 0:3
        source = turned(original, order, turn)
        catalog = step(:catalog)(s.model, f.surface, source, s.spec, levels, refs, laterals, "order")
        @test catalog.source_cells == Tuple(Tuple.(eachcol(quads(source))))
        columns = M._extrude_volume_columns(s.model, s.body, f.surface, source, s.params, s.spec, levels, "order")
        step(:product_certify)(columns, catalog, s.spec, "order")
        plan = step(:finish)(s.model, s.body, s.params, f.surface, source, catalog, columns, s.top, s.walls, "order")
        cert = Long.certify(plan.sweep.volume, f, source)
        @test validate(plan.sweep.volume).ok && cert.total == 1
    end
end

# One case per grid planner: interior nodes, and one cell across.
@testset "$name in any cell and node order" for (name, C, f, mode) in (
        ("3x3 grid", Grid, Grid.fixture("order"; grid=(3, 3), laterals=true, layers=:graded, height=-1.), :grid),
        ("2x3 grid", Grid, Grid.fixture("order"; grid=(2, 3), laterals=false, layers=:graded, height=-1.), :grid),
        ("strip of 5", B4, B4.fixture("order"; coherent=true, strip_length=5, layers=:graded), :strip),
        ("strip of 7", B4, B4.fixture("order"; coherent=true, strip_length=7, layers=:one, long_pair=(2, 4)), :strip))
    s = opened(C, f)
    planned = M._extrude_nonew_catalog_plan(deepcopy(s.model), s.body, "order")
    original = planned.source_mesh
    kind = mode === :strip ? (mode=:b4_strip,) : (;)
    plan, finish = mode === :strip ? (M._extrude_nonew_b4_strip_plan, M._extrude_nonew_b4_strip_finish) :
        (M._extrude_nonew_rect_grid_plan, M._extrude_nonew_rect_grid_finish)
    boundary = Set(keys(C.certify(planned.sweep.volume, f, original).boundary))
    read(source) = M._extrude_nonew_rect_grid_source(s.model, f.surface, source, s.spec, "order"; kind...)
    function rebuilt(source, columns)
        data = read(source)
        @test data.source_cells == [Tuple(Int32.(c)) for c in eachcol(quads(source))]
        @test data.source_coordinates == Tuple.(eachcol(source.coords))
        catalog = plan(data, planned.catalog.levels, planned.catalog.layer_refs, f.laterals, "order")
        M._extrude_nonew_rect_grid_product_certify(columns, catalog, s.spec, "order")
        result = finish(s.model, s.body, s.params, f.surface, source, catalog, columns, s.top, s.walls, "order")
        return C.certify(result.sweep.volume, f, source)
    end
    for order in orders(size(quads(original), 2)), turn in 0:3
        @test Set(keys(rebuilt(turned(original, order, turn), planned.sweep.cols).boundary)) == boundary
    end
    if mode === :strip
        n = nnodes(original)
        for order in (orders(n)[2:3]..., [1:2:n; 2:2:n], [n÷2:-1:1; n:-1:n÷2+1])
            source = MixedMesh(original.coords[:, order], [ElementBlock(3, Int32.(invperm(order)[quads(original)]))])
            cert = rebuilt(source, planned.sweep.cols[:, order])
            @test cert.total == cert.source.area && length(cert.centers) == f.strip_length
        end
    end

    before = (repr(s.model), copy(original.coords), copy(quads(original)))
    nodes = quads(original)
    damaged(edit!) = (copied = deepcopy(original); edit!(copied); copied)
    bad = [damaged(x -> x.coords[:, 2] = x.coords[:, 1]), damaged(x -> quads(x)[:, 2] = nodes[:, 1]),
        damaged(x -> quads(x)[:, 1] = reverse(nodes[:, 1])), MixedMesh(original.coords, [ElementBlock(3, nodes[:, 1:end-1])])]
    if name == "3x3 grid"       # right connectivity, but an inner node outside the square
        inner = minimum(C.source_complex(original, f).interior)
        push!(bad, damaged(x -> x.coords[f.axes[1], inner] = maximum(x.coords[f.axes[1], :]) + 1))
    end
    for source in bad
        @test_throws ArgumentError read(source)
        @test (repr(s.model), original.coords, quads(original)) == before
    end
end

@testset "two triangles must have four nodes and agreeing windings" begin
    f = TwoTri.fixture("guard"; laterals=true)
    s = opened(TwoTri, f)
    source = mesh_model_surface(s.model, 1)
    levels, refs = M._extrude_nonew_levels(s.model.meshing.extrude[(3, 1)], "guard")
    repeated = copy(source.tris); repeated[1, 1] = repeated[2, 1]
    reversed = copy(source.tris); reversed[1:2, 1] = reversed[[2, 1], 1]
    mixed = MixedMesh(source.coords, [ElementBlock(2, source.tris[:, 1:1]), ElementBlock(3, Int32[1; 2; 3; 4;;])])
    for (bad, message) in ((Mesh(source.coords; tris=repeated), r"repeated or foreign triangle nodes"),
            (Mesh(source.coords; tris=reversed), r"triangle winding must agree"),
            (mixed, r"exactly four nodes and two linear triangles"))
        @test_throws message M._extrude_nonew_two_tri_catalog(s.model, 1, bad, s.spec, levels, refs, true, "guard")
    end
end

@testset "face orientation codes and shared faces" begin
    labels = Int32[11, 37, 59, 101]
    for width in (3, 4)
        code(face) = M._extrude_nonew_face_orientation(M._extrude_nonew_face_cycle(face), width)
        codes = Dict{Tuple,UInt8}()
        for order in Iterators.product(ntuple(_ -> 1:width, width)...)
            allunique(order) || continue
            face = Tuple(labels[collect(order)])
            @test M._extrude_nonew_face_cycle(face)[1:width] == TwoTri.cycle(face)
            @test get!(codes, TwoTri.cycle(face), code(face)) == code(face)
            @test code(reverse(face)) == xor(code(face), 0x01)
        end
        @test length(codes) == length(unique(values(codes))) == (width == 3 ? 2 : 6)
    end
    # Two tetrahedra on opposite sides of a face share it; on the same side
    # both are positive but the face has the same orientation twice.
    counts = Dict{NTuple{4,Int32},M._ExtrudeNoNewFaceIncidence}()
    M._extrude_nonew_count_faces!(counts, Int32[1 1; 2 3; 3 2; 4 5], 4, "faces")
    @test sort([c.count for c in values(counts)]) == [1, 1, 1, 1, 1, 1, 2]
    @test_throws r"internal volume face .* equal or inconsistent orientation" M._extrude_nonew_count_faces!(
        empty!(counts), Int32[1 1; 2 2; 3 3; 4 5], 4, "faces")
end

@testset "the generated template tables have not changed" begin
    @test TwoTri.packed_digest(M._extrude_nonew_templates()) == "3d1c348a08a8645945a6864875ebec7d72c58ca419067279339d8aa0ee079ccc"
    @test TwoTri.packed_digest(M._extrude_nonew_prism_templates()) == "79082312c91d6de90190e7888769ff6f9a1ddf0335d5782e76b2650545d97556"
end
end
