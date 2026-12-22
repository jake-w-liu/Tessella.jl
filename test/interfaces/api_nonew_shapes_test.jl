# QuadTriNoNewVerts sweeps of every source shape through the public API: exact
# volume, owners of the order-two nodes, order changes and refinement. Tag
# permutations, clearing, files and metadata do not depend on the shape; they
# are tested in api_nonew_b4_free_strip_boundary_test.jl.
module NoNewShapeTests
using Test, Tessella
for name in ("two_tri", "quad_strip", "long_strip", "quad_patch", "rect_grid", "b4_rec_strip", "b4_free_strip")
    include("../geometry/quadtri_nonew_$(name)_certificates.jl")
end
include("api_nonew_gmsh_carriers.jl")
const A = Tessella.API
const TwoTri = QuadTriNoNewTwoTriCertificates
const Strip = QuadTriNoNewQuadStripCertificates
const Long = QuadTriNoNewLongStripCertificates
const Patch = QuadTriNoNewQuadPatchCertificates
const Grid = QuadTriNoNewRectGridCertificates
const B4Rec = QuadTriNoNewB4RecStripCertificates
const B4Free = QuadTriNoNewB4FreeStripCertificates

function with_model(action, source)
    A.initialize()
    try
        mktempdir() do directory
            path = joinpath(directory, "sweep.geo"); write(path, source)
            sweep = Int.(A.open_geo!(path; mesh_dim=0).lists["sweep"])
            action(sweep[2], sweep)
        end
    finally
        A.finalize()
    end
end

corners(n) = Tuple(sort!(Int.(collect(n))))
place(node) = A.mesh.get_node(node)[1]
cellcount(dim, tag=-1) = Dict(Int(t) => length(ids) for (t, ids) in zip(A.mesh.get_elements(dim, tag)[1:2]...))

# Each order-two node with the corner nodes of its edge, quadrangle or cell.
function supports(volume)
    result = Dict{UInt64,Tuple}()
    shared = true       # neighbouring cells agree on each node's corners
    add(node, primary) = (shared &= get!(result, node, corners(primary)) == corners(primary))
    for (msh, _, nodes) in zip(A.mesh.get_elements(3, volume)...)
        foreach(e -> add(e[3], e[1:2]), eachcol(reshape(A.mesh.get_element_edge_nodes(msh, volume, false), 3, :)))
        msh in (12, 13, 14) && foreach(q -> add(q[9], q[1:4]),
            eachcol(reshape(A.mesh.get_element_face_nodes(msh, 4, volume, false), 9, :)))
        msh == 12 && foreach(c -> add(c[27], c[1:8]), eachcol(reshape(nodes, 27, :)))
    end
    @test shared
    return result
end

# `owner(corner nodes)` names the entity that must own each order-two node.
function check_quadratic(volume, owner)
    nodes = supports(volume)
    near(p, q) = maximum(abs.(p .- q); init=0.0) <= 2e-11
    @test [n => A.mesh.get_node(n)[3:4] for (n, primary) in nodes if A.mesh.get_node(n)[3:4] != owner(primary)] == []
    @test all(near(place(n), sum(place, primary) ./ length(primary)) for (n, primary) in nodes)
    @test all(nodes) do (n, _)
        p, uv, dim, tag = A.mesh.get_node(n)
        dim == 3 ? isempty(uv) : length(uv) == dim && near(A.model.get_value(dim, tag, uv), p)
    end
    for (dim, tag) in A.model.get_entities(), boundary in (false, true)
        dim in (1, 2) || continue
        tags, xyz, uv = A.mesh.get_nodes(dim, tag, boundary, true)
        @test allunique(tags) && length(uv) == dim * length(tags)
        @test near(A.model.get_value(dim, tag, uv), xyz)
    end
    for msh in A.mesh.get_element_types(3, volume)
        q, _ = A.mesh.get_integration_points(msh, "Gauss3")
        @test all(>(0), A.mesh.get_jacobians(msh, q, volume)[2])
    end
    return Set((Tuple(place(n)), A.mesh.get_node(n)[3:4]) for n in keys(nodes))
end

function carrier_owner(volume)
    edges, quads = gmsh_carriers(A, volume)
    return primary -> length(primary) == 2 ? get(edges, primary, (3, volume)) :
        length(primary) == 4 ? get(quads, primary, (3, volume)) : (3, volume)
end

# After refinement the lowest entity whose box holds all corners owns the node.
function box_owner(volume)
    boxes = [(dim, tag, A.model.get_bounding_box(dim, tag)) for dim in (1, 2) for (_, tag) in A.model.get_entities(dim)]
    inside(p, b) = all(b[k] <= p[k] <= b[k+3] for k in 1:3)
    return function (primary)
        points = place.(primary)
        k = findfirst(b -> all(p -> inside(p, b[3]), points), boxes)
        return k === nothing ? (3, volume) : boxes[k][1:2]
    end
end

const SHAPES = (
    (name="two triangles", cert=TwoTri, options=(;), rounded=(;)),
    (name="2 quads", cert=Strip, options=(;), rounded=(progression=4.,)),
    (name="3 quads", cert=Long, options=(quads=3,), rounded=(progression=4.,)),
    (name="4 quads", cert=Long, options=(quads=4,), rounded=(progression=4.,)),
    (name="5 quads", cert=B4Rec, options=(strip_length=5, coherent=true), rounded=(coefficient=4.,)),
    (name="5 quads, free sides", cert=B4Free, options=(strip_length=5,), rounded=(coefficient=4.,)),
    (name="2x2 grid", cert=Patch, options=(;), rounded=(;)),
    (name="2x3 grid", cert=Grid, options=(grid=(2, 3),), rounded=(progression=4.,)))
sides(shape) = shape.cert === B4Rec ? (true,) : shape.cert === B4Free ? (false,) : (false, true)

@testset "$(shape.name), recombined sides: $laterals" for shape in SHAPES, laterals in sides(shape)
    # Graded layers downwards, then a rounded source with sparse tags in YZ.
    tilted = (plane=:YZ, shape=:rounded, height=-1., winding=-1, pins=:opposite)
    sparse = shape.cert === TwoTri ? (;) : (curve_reverse=5, tags=:sparse)
    for options in ((height=1.,), (; tilted..., sparse..., shape.rounded...))
        shape.cert === TwoTri && haskey(options, :shape) && (options = merge(options, (shape=:skew,)))
        f = shape.cert.fixture("shape"; layers=:graded, laterals, shape.options..., options...)
        with_model(f.source) do volume, sweep
            A.mesh.generate(3)
            source = Tessella.Model.mesh_model_surface(A.CURRENT[], hasproperty(f, :surface) ? f.surface : 1)
            cert = shape.cert.certify(shape.cert.public_volume(A, volume), f, source)
            @test cert.ncell == sum(values(cellcount(3, volume)))
            linear = (length(A.mesh.get_nodes()[1]), cellcount(3, volume))
            A.mesh.set_order(2)
            first_pass = check_quadratic(volume, carrier_owner(volume))
            payload = (A.mesh.get_nodes(), A.mesh.get_elements())
            A.mesh.set_order(2)
            @test (A.mesh.get_nodes(), A.mesh.get_elements()) == payload
            A.mesh.set_order(1)
            @test (length(A.mesh.get_nodes()[1]), cellcount(3, volume)) == linear
            A.mesh.set_order(2)
            @test check_quadratic(volume, carrier_owner(volume)) == first_pass
        end
    end
    f = shape.cert.fixture("refine"; layers=:one, laterals, shape.options...)
    for order in (1, 2)
        with_model(f.source) do volume, sweep
            A.mesh.generate(3)
            parent = cellcount(3, volume); n(t) = get(parent, t, 0)
            order == 2 && A.mesh.set_order(2)
            A.mesh.refine()                    # order one again, as in Gmsh
            children = Dict(4 => 8(n(4) + n(7)), 5 => 8n(5), 6 => 8n(6), 7 => 4n(7))
            @test cellcount(3, volume) == filter(p -> p[2] > 0, children)
            A.mesh.set_order(2)
            check_quadratic(volume, box_owner(volume))
        end
    end
end

@testset "order-two nodes without a Float64 place are refused" begin
    f = Strip.fixture("precision"; layers=:one, offset=(0., 0., 2.0^50 + 2.))
    with_model(replace(f.source, "Layers{1}" => "Layers{4}")) do volume, sweep
        A.mesh.generate(3)
        before = (A.mesh.get_nodes(), A.mesh.get_elements(), A.LAST_MESH_HIGH_ORDER[])
        @test_throws ArgumentError A.mesh.set_order(2)
        @test (A.mesh.get_nodes(), A.mesh.get_elements(), A.LAST_MESH_HIGH_ORDER[]) == before
    end
end

@testset "without coherence" begin
    f = Long.fixture("incoherent"; quads=3, layers=:one)
    incoherent = replace(f.source, "Geometry.AutoCoherence=1" => "Geometry.AutoCoherence=0")
    @test incoherent != f.source
    with_model(incoherent) do volume, sweep
        @test_throws ArgumentError A.mesh.generate(3)
        @test isempty(A.mesh.get_elements()[1])
    end
    f = B4Rec.fixture("incoherent"; strip_length=5, layers=:one, coherent=false)
    with_model(f.source) do volume, sweep
        A.mesh.generate(3)
        @test length(A.mesh.get_nodes()[1]) == 68 && cellcount(3, volume) == Dict(4 => 20, 7 => 5)
        shell = B4Rec.Quad.certify_complex(B4Rec.public_volume(A, volume))
        @test shell.ncell == 25 && shell.total ≈ 1 && shell.minimum_volume > 0
    end
end

# Counts of Gmsh 4.15.2: all nodes, then surface and volume cells by type.
@testset "inputs outside the strip catalog mesh as in Gmsh" begin
    for (m, oblique, unequal) in (
            (5, (29, Dict(2=>10, 3=>17, 4=>10, 7=>25)), (62, Dict(2=>80, 3=>20, 4=>101, 7=>20))),
            (7, (39, Dict(2=>14, 3=>23, 4=>14, 7=>35)), (100, Dict(2=>126, 3=>35, 4=>173, 7=>35))))
        f = B4Rec.fixture("atomic"; strip_length=m, layers=:one, coherent=true)
        a, b = (f.curve_tags[k] for k in f.long_pair)
        for (from, to, expected) in (
                ("Extrude{0.0,0.0,1.0}", "Extrude{0.125,0.0,1.0}", oblique),
                ("Transfinite Curve{$a,$b}=$(m+1);", "Transfinite Curve{$a}=$(m+1);Transfinite Curve{$b}=$(m+2);", unequal))
            source = replace(f.source, from => to)
            @test source != f.source
            to == "Extrude{0.125,0.0,1.0}" || (source = replace(source, " RecombLaterals" => ""))
            with_model(source) do volume, sweep
                A.mesh.generate(3)
                @test validate(A.mesh.get()).ok
                @test (length(A.mesh.get_nodes()[1]), merge(+, cellcount(2), cellcount(3))) == expected
            end
        end
    end
    f = B4Rec.fixture("collapsed"; strip_length=5, layers=:three, height=.25, coherent=true, offset=(0., 0., 2.0^50 + 2.))
    for (source, message) in ((f.source, r"QuadTriNoNewVerts|QuadToTriHexPri"),
            (replace(B4Rec.fixture("half"; strip_length=5, layers=:one, coherent=true).source,
                     "Layers{1}" => "Layers{{1},{0.5}}"), r"QuadTriNoNewVerts"))
        with_model(source) do volume, sweep
            @test_throws message A.mesh.generate(3)
            @test isempty(A.mesh.get_elements()[1])
        end
    end
end

@testset "transfinite changes after meshing keep the grid, as in Gmsh" begin
    # generate(3), setOrder(2), a new Transfinite Curve, generate(3) returns
    # the order-one mesh: 16 nodes and 18 tetrahedra or 6 prisms.
    for laterals in (false, true)
        with_model(TwoTri.fixture("later"; layers=:three, laterals).source) do volume, sweep
            A.mesh.generate(3); A.mesh.set_order(2)
            foreach(c -> A.mesh.set_transfinite_curve(c, 3), 1:4)
            A.mesh.generate(3)
            @test length(A.mesh.get_nodes()[1]) == 16
            @test cellcount(3) == (laterals ? Dict(6 => 6) : Dict(4 => 18))
        end
    end
    with_model(Grid.fixture("cap"; grid=(2, 3), layers=:three).source) do volume, sweep
        A.mesh.generate(3); A.mesh.set_order(2)
        cells = sum(length, A.mesh.get_elements()[2])
        A.mesh.set_transfinite_surface(sweep[1])
        A.mesh.generate(3)
        @test sum(length, A.mesh.get_elements()[2]) == cells
        @test A.mesh.get_element_types(3, volume) ⊆ (4, 5, 6, 7)
    end
end

@testset "refining an order-two sweep of one triangle" begin
    # Gmsh 4.15.2: 3 tetrahedra become 24 linear ones, each lateral owns one
    # node and sees nine, and Curve 1 gets its node at 0.49999999999867184.
    with_model("""
            Mesh.TransfiniteTri=1;
            Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={0,1,0};
            Line(1)={1,2};Line(2)={2,3};Line(3)={3,1};
            Curve Loop(1)={1,2,3};Plane Surface(1)={1};
            Transfinite Curve{1,2,3}=2;Transfinite Surface{1};
            sweep[]=Extrude{0,0,1}{Surface{1};Layers{1};Recombine;QuadTriNoNewVerts;};
            """) do volume, sweep
        A.mesh.generate(3); A.mesh.set_order(2); A.mesh.refine()
        @test cellcount(3, volume) == Dict(4 => 24)
        for surface in sweep[3:end]
            @test length(A.mesh.get_nodes(2, surface)[1]) == 1
            @test length(A.mesh.get_nodes(2, surface, true)[1]) == 9
        end
        _, xyz, _ = A.mesh.get_nodes(1, 1)
        @test xyz ≈ [0.49999999999867184, 0., 0.] atol=(Sys.ARCH === :x86_64 ? 0.0 : 1e-12)
    end
end
end
