# QuadTriNoNewVerts sweeps of every multi-cell source shape, from GEO text.
# Each volume is certified exactly: positive cells, closed shell, volume, and
# source, cap and walls that match its boundary. Triangle and single
# quadrangle sources have their own files; the public API is tested in
# interfaces/api_nonew_shapes_test.jl.
module GeoNoNewShapeTests
using Test, Tessella
using Tessella.Elements: MixedMesh, msh_dimension
using Tessella.MeshTypes: Mesh, nnodes
using Tessella.Model: mesh_model_surface, mesh_model_volume, model_to_mixed
for name in ("two_tri", "quad_strip", "long_strip", "quad_patch", "rect_grid", "b4_rec_strip")
    include("quadtri_nonew_$(name)_certificates.jl")
end
const TwoTri = QuadTriNoNewTwoTriCertificates
const Strip = QuadTriNoNewQuadStripCertificates
const Long = QuadTriNoNewLongStripCertificates
const Patch = QuadTriNoNewQuadPatchCertificates
const Grid = QuadTriNoNewRectGridCertificates
const B4 = QuadTriNoNewB4RecStripCertificates
const Quad = Patch.Quad
const Q = Rational{BigInt}

const SHAPES = (
    (name="two triangles", cert=TwoTri, options=(;), graded=(;)),
    (name="2 quads", cert=Strip, options=(;), graded=(progression=4.,)),
    (name="3 quads", cert=Long, options=(quads=3,), graded=(progression=4.,)),
    (name="4 quads", cert=Long, options=(quads=4,), graded=(progression=4., long_pair=(2, 4))),
    (name="7 quads", cert=B4, options=(strip_length=7, coherent=true), graded=(coefficient=4., long_pair=(2, 4))),
    (name="2x2 grid", cert=Patch, options=(;), graded=(;)),
    (name="2x3 grid", cert=Grid, options=(grid=(2, 3),), graded=(progression=4.,)),
    (name="4x3 grid", cert=Grid, options=(grid=(4, 3),), graded=(;)))
# Every plane, direction, winding and layer rule, without their full product.
const FRAMES = (
    (plane=:XY, height=1., layers=:one),
    (plane=:YZ, height=-1.5, layers=:three, winding=-1),
    (plane=:ZX, height=.75, layers=:graded, shape=:skew, pins=(3, 4, 1, 2)),
    (plane=:YZ, height=-.75, layers=:nonbinary, winding=-1, pins=:opposite))
frame(shape, k) = k < 4 ? FRAMES[k] : merge(FRAMES[4], shape.cert === TwoTri ?
    (shape=:trapezoid,) : (shape=:rounded, curve_reverse=5, tags=:sparse), shape.graded)
surface(f) = hasproperty(f, :surface) ? f.surface : 1
signature(mesh) = Quad.typed_signature(mesh)
function cellcount(mesh)
    result = Dict{Int,Int}()
    for block in Patch.blocks(mesh)
        msh_dimension(block.msh) in (2, 3) || continue
        result[Int(block.msh)] = get(result, Int(block.msh), 0) + size(block.nodes, 2)
    end
    return result
end

@testset "$(shape.name), recombined sides: $laterals, frame $k" for shape in SHAPES,
        laterals in (shape.cert === B4 ? (true,) : (false, true)), k in eachindex(FRAMES)
    C = shape.cert
    f = C.fixture("frame"; laterals, shape.options..., frame(shape, k)...)
    source_tag = surface(f)
    text = f.source * """
        Physical Surface("source",901)={$source_tag};Physical Surface("top",902)={sweep[0]};
        Physical Volume("body",903)={sweep[1]};
        """
    geometry = C.execute(text; dim=0)
    model = geometry.model
    top, body, walls... = Int.(geometry.lists["sweep"])
    source, volume = mesh_model_surface(model, source_tag), mesh_model_volume(model, body)
    cert = C.certify(volume, f, source)
    @test validate(volume).ok
    @test cert.total == cert.source.area * abs(Q(last(cert.heights)) - Q(first(cert.heights)))
    shell = [(2, s, mesh_model_surface(model, s)) for s in (source_tag, top, walls...)]
    @test Quad.surface_faces(shell, volume) == Set(keys(cert.boundary))
    @test signature(mesh_model_volume(model, body)) == signature(volume)
    projected = model_to_mixed(model, volume, 3, body)
    @test validate(projected).ok && signature(projected) == signature(volume)
    @test projected.physical_names == Dict((2, 901) => "source", (2, 902) => "top", (3, 903) => "body")
    @test all(all(==(903), b.tags) for b in projected.blocks if msh_dimension(b.msh) == 3)

    # `Mesh 3` in the GEO text
    executed = C.execute(text; dim=3)
    exact = C in (TwoTri, Patch) ? (geometry=true,) : (;)
    cap = C in (TwoTri, Patch) ? (;) : (native_top=false,)
    emitted = geo_entity_mesh(executed, 3, body; exact...)
    again = C.certify(emitted, f, geo_entity_mesh(executed, 2, source_tag; exact...); cap...)
    parts = isempty(exact) ? executed.actual_mesh_parts : executed.mesh_parts
    @test again.ncell == cert.ncell
    @test Quad.surface_faces(parts, emitted) == Set(keys(again.boundary))

    if k == 1       # the certificate itself must notice damage
        coordinates = copy(volume.coords); coordinates[3, 1] += .125
        @test_throws Exception C.certify(MixedMesh(coordinates, Patch.blocks(volume)), f, source)
    end
end

# Nodes, then surface and volume cells by type, as Gmsh 4.15.2 returns them in
# 20 runs. Where its cells follow vertex addresses, every result it gave.
@testset "inputs outside the catalogs mesh as in Gmsh" begin
    edit(f, changes...) = (text = replace(f.source, changes...); @test(text != f.source); text)
    cap(f) = f.source * "Transfinite Surface{sweep[0]};\n"
    up = "Extrude{0.0,0.0,1.0}"
    tri = TwoTri.fixture("guard"; laterals=true)
    cases = Any[
        (edit(tri, "Transfinite Curve{1,2,3,4}=2" => "Transfinite Curve{1,2,3,4}=3"), (36, Dict(2=>16, 3=>24, 6=>24))),
        (edit(tri, up => "Extrude{0.25,0,1}"), (16, Dict(2=>4, 3=>12, 6=>6))),
        (edit(tri, up => "Extrude{{0,0,1},{-1,0,0},Pi/6}"), (17, Dict(2=>4, 3=>12, 6=>6))),
        (cap(tri), (16, Dict(2=>4, 3=>12, 6=>6))),
        (tri.source * "next[]=Extrude{0,0,1}{Surface{sweep[0]};Layers{1};Recombine;QuadTriNoNewVerts;};\n",
            (20, Dict(2=>14, 3=>12, 4=>6, 6=>6)))]
    patch(laterals) = Patch.fixture("guard"; laterals, layers=:three)
    for (change, free, recombined) in (
            ("Transfinite Curve{1,2,3,4}=3" => "Transfinite Curve{1,3}=2; Transfinite Curve{2}=6; Transfinite Curve{4}=7",
                (124, Dict(2=>132, 3=>20, 4=>236, 5=>2, 6=>7, 7=>77)), (124, Dict(2=>54, 3=>59, 4=>75, 5=>40, 6=>14, 7=>33))),
            ("Recombine Surface{1};" => "", (36, Dict(2=>64, 4=>72)), (36, Dict(2=>16, 3=>24, 6=>24))),
            (up => "Extrude{0.25,0.0,1.0}", (36, Dict(2=>56, 3=>4, 4=>64, 7=>4)), (36, Dict(2=>8, 3=>28, 5=>8, 7=>12))),
            (up => "Extrude{{0,1,0},{-1,0,0},Pi/6}", (38, Dict(2=>56, 3=>4, 4=>64, 7=>4)), (38, Dict(2=>8, 3=>28, 4=>16, 7=>28))))
        push!(cases, (edit(patch(false), change), free), (edit(patch(true), change), recombined))
    end
    for (laterals, expected) in ((false, (24, Dict(2=>32, 3=>6, 4=>24, 7=>6))), (true, (24, Dict(2=>12, 3=>16, 4=>4, 7=>16))))
        push!(cases, (edit(Grid.fixture("guard"; grid=(2, 3), laterals, layers=:one), up => "Extrude{0.25,0.0,1.0}"), expected))
    end
    # n quads: 4n+4 nodes, 6n+4 triangles, and one of these (tets, prisms, pyramids)
    strips = ((Strip, (;), 2, ((8, 0, 2), (4, 0, 4), (3, 1, 3)), ((8, 0, 2), (3, 1, 3))),
        (Long, (quads=3,), 3, ((12, 0, 3), (8, 0, 5)), ((12, 0, 3), (8, 0, 5), (7, 1, 4))),
        (Long, (quads=4,), 4, ((16, 0, 4), (12, 0, 6), (11, 1, 5), (8, 0, 8)), ((16, 0, 4), (12, 0, 6), (11, 1, 5))))
    for (C, options, n, tilted, capped) in strips
        f = C.fixture("guard"; layers=:one, options...)
        a, b = (f.curve_tags[k] for k in f.long_pair)
        cells(volume) = (4n + 4, filter(p -> p[2] > 0, Dict(2 => 6n + 4, 3 => n, 4 => volume[1], 6 => volume[2], 7 => volume[3])))
        push!(cases, (edit(f, up => "Extrude{0.1,0.0,1.0}"), cells.(tilted)), (cap(f), cells.(capped)),
            (edit(f, "Transfinite Curve{$a,$b}=$(n + 1);" => "Transfinite Curve{$a}=6;Transfinite Curve{$b}=7;"),
                (62, Dict(2=>80, 3=>20, 4=>101, 7=>20))))
    end
    for (text, expected) in cases
        mesh = Patch.execute(text).mesh
        @test validate(mesh).ok
        @test (nnodes(mesh), cellcount(mesh)) in (expected[1] isa Integer ? (expected,) : expected)
    end
end

function refuses(text, message)
    geometry = Patch.execute(text; dim=0)
    model = geometry.model
    before = (repr(model), deepcopy(model.curve_params))
    @test_throws message mesh_model_volume(model, Int(geometry.lists["sweep"][2]))
    context = Tessella.IO._GeoNumericContext()
    kept = Mesh(zeros(3, 1)); push!(context.mesh_parts, (0, 9001, kept))
    @test_throws message Tessella.GeoExec._geo_mesh_model(model, 3, context)
    @test (repr(model), model.curve_params) == before && only(context.mesh_parts)[3] === kept
end

@testset "sweeps Gmsh stops on are refused and change nothing" begin
    for shape in SHAPES[1:7]
        f = shape.cert.fixture("partial"; layers=:one, laterals=true, shape.options...)
        refuses(replace(f.source, "Layers{1}" => "Layers{{1},{0.5}}"), r"height|normalized|QuadTriNoNewVerts")
    end
    for laterals in (false, true)
        refuses(Patch.fixture("cap"; laterals, layers=:three).source * "Transfinite Surface{sweep[0]};\n",
            r"In QuadToTriHexPri\(\), Extruded hexahedron needs subdivision")
        f = Patch.fixture("collapsed"; laterals, layers=:four, offset=(0., 0., 2.0^50))
        refuses(replace(f.source, "Layers{4}" => "Layers{8}"), r"QuadTriNoNewVerts|QuadToTriHexPri")
        refuses(Grid.fixture("collapsed"; grid=(2, 3), laterals, layers=:four, offset=(0., 0., 2.0^50), height=.25).source,
            r"strictly ordered|collapse|QuadToTriHexPri")
    end
    f = Grid.fixture("incoherent"; grid=(2, 3), layers=:one)
    @test_throws r"FindDiagonalEdgeIndices\(\) encountered unexpected surface configuration" Grid.execute(
        replace(f.source, "Geometry.AutoCoherence=1;" => "Geometry.AutoCoherence=0;"))
end

@testset "layers and cells down to one unit in the last place" begin
    # Layer planes one ulp apart have no representable point between them.
    for (C, options) in ((TwoTri, (;)), (Patch, (;)), (Strip, (;)), (Long, (quads=3,))), laterals in (false, true)
        C in (Strip, Long) && laterals && continue     # needs centroids
        f = C.fixture("ulp"; layers=:one, laterals, offset=(0., 0., 2.0^50 + 2.), options...)
        f = merge(f, (source=replace(f.source, "Layers{1}" => "Layers{4}"), levels=collect(0.:.25:1.)))
        geometry = C.execute(f.source; dim=0)
        volume = mesh_model_volume(geometry.model, Int(geometry.lists["sweep"][2]))
        cert = C.certify(volume, f, mesh_model_surface(geometry.model, surface(f)))
        @test cert.total == 1 && abs.(diff(cert.heights)) == fill(.25, 4)
    end
    for exponent in (-40, -48), laterals in (false, true)
        f = Patch.fixture("tiny"; scale=2.0^exponent, height=2.0^exponent, laterals, layers=:graded)
        geometry = Patch.execute(f.source; dim=0)
        volume = mesh_model_volume(geometry.model, Int(geometry.lists["sweep"][2]))
        @test Patch.certify(volume, f, mesh_model_surface(geometry.model, f.surface)).total == Q(2.0^exponent)^3
    end
    # Gmsh emits these cells although some round flat (20 runs, all alike).
    f = Strip.fixture("wide"; laterals=true, layers=:one)
    geometry = Strip.execute(f.source; dim=0)
    map!(p -> (p[1] + 2.0^51, p[2], p[3]), values(geometry.model.points))
    volume = mesh_model_volume(geometry.model, Int(geometry.lists["sweep"][2]))
    @test nnodes(volume) == 14 && cellcount(volume) == Dict(4 => 4, 7 => 10)
end

@testset "Mesh.FlexibleTransfinite may coarsen the source to one cell" begin
    for (factor, count) in ((2, 4), (3, 6)), laterals in (false, true)
        f = TwoTri.fixture("flexible"; laterals, layers=:one)
        executed = TwoTri.execute("Mesh.FlexibleTransfinite=1;Mesh.MeshSizeFactor=$factor;\n" *
            replace(f.source, "Transfinite Curve{1,2,3,4}=2" => "Transfinite Curve{1,2,3,4}=$count"))
        source = only(part for (dim, tag, part) in executed.mesh_parts if (dim, tag) == (2, 1))
        @test TwoTri.certify(geo_entity_mesh(executed, 3, 1; geometry=true), f, source).ncell == (laterals ? 2 : 6)
    end
end
end
