module Mesh3DFillTest
# Tetrahedra inside given surfaces: one body, several bodies with common faces,
# recovery of the surface with and without new points, and interior sizes.
include("mesh3d_common.jl")
using Tessella.RecoverCDT: recover_constrained_cdt
using Tessella.Mesh3D: _keep_surface_fill, _rb_dedup_surface, _rb_build_regions, _rb_side_float, _rb_edge_pierces,
    _rb_centroid_in_triangle_closed, _rb_onseg, _rb_point_tree, _rb_centroid_orient2

const CUBE = box_surface(0, 1, 0, 1, 0, 1)
const TUNNEL = box_tunnel_surface(0, 6, 0, 6, 0, 6, 2, 4, 2, 4)
const SHELL = box_shell_surface(0, 6, 0, 6, 0, 6, 1, 5, 1, 5, 1, 5)
# Not star-shaped and with reflex edges: only the exact recovery fills it.
const TWISTED = prism(U_SHAPE; twist=deg2rad(40))
const ONE_TET = Mesh(Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]; tris=Int32[1 1 2 1; 3 2 3 4; 2 4 4 3])

@testset "the surfaces of these tests" begin
    @test enclosed(prism(L_SHAPE)) ≈ 3
    @test enclosed(TWISTED) ≈ 4.418609603270241
    @test enclosed(schoenhardt()) ≈ sqrt(3) / 2
    @test (enclosed(TUNNEL), enclosed(SHELL)) == (192, 152)
    @test all(s -> isempty(first(boundary_edges(s.tris))), (TWISTED, TUNNEL, SHELL, prism(STAR), schoenhardt(), ONE_TET))
end

"The tags on both sides of the inner faces between two regions, with their number."
function interfaces(m)
    sides = Dict{Set{Int32},Vector{Int32}}()
    for t in 1:ntets(m), k in 1:4
        push!(get!(() -> Int32[], sides, Set(m.tets[i, t] for i in 1:4 if i != k)), m.tet_tag[t])
    end
    pairs = [minmax(tags...) for tags in values(sides) if length(tags) == 2 && !allequal(tags)]
    return Dict(p => count(==(p), pairs) for p in unique(pairs))
end

@testset "tetrahedralize" begin
    for surface in (CUBE, prism(L_SHAPE), TUNNEL, cylinder_surface((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 0.05, 1.0; nθ=12, nz=4))
        fills(tetrahedralize(surface), surface; rtol=1e-6)
    end
    m = tetrahedralize(CUBE)
    more = fills(tetrahedralize(CUBE; interior_points=[(0.23, 0.31, 0.41)]), CUBE; rtol=1e-6)
    @test nnodes(more) == nnodes(m) + 1
    @test mesh_crc(tetrahedralize(CUBE; interior_points=[(0.0, 0.0, 0.0)])) == mesh_crc(m)      # already a corner
    for options in ((interior_points=[(2.0, 2.0, 2.0)],), (interior_points=1,), (interior_points=[(0.2, 0.2)],),
            (interior_points=[(true, 0.2, 0.2)],), (interior_points=[(Inf, 0.2, 0.2)],),
            (interior_points=[(0.2, 0.2, 0.2)], max_interior_points=0), (max_interior_points=true,),
            (interior_points=Iterators.repeated((0.2, 0.2, 0.2)), max_interior_points=1),
            (max_interior_points=-1,), (max_interior_points=big(typemax(Int)) + 1,))
        @test_throws ArgumentError tetrahedralize(CUBE; options...)
    end
    loose = Mesh(hcat(CUBE.coords, [0.5, 0.5, 0.5]); tris=CUBE.tris)
    @test_throws ArgumentError tetrahedralize(loose)
    @test_throws ArgumentError tetrahedralize(loose; check=false)
end

@testset "surfaces that cross" begin
    block = box_surface(0, 3, 0, 3, 0, 3)
    for (name, other) in ("a corner inside" => box_surface(1, 4, 1, 4, 1, 4),
            "a needle that starts before the block" => box_surface(-1, 5, 1.0, 1.1, 1.0, 1.1),
            "a needle that starts after it" => box_surface(1.0, 1.1, 1.0, 1.1, -1, 5),
            "a smaller face on a face" => box_surface(1, 2, 1, 2, 3, 4),
            "two bars that lie across each other" => box_surface(-1, 4, 1, 2, 3, 4))
        @test_throws r"improperly intersect" tetrahedralize(merged(block, other))
    end
end

@testset "edges and faces brought into a mesh at size $size" for size in (2.0^-30, 1.0, 2.0^30)
    m = mesh_box(0, size, 0, size, 0, size; hmax=0.6size)
    a, b, c = size .* (0.21, 0.13, 0.32), size .* (0.83, 0.42, 0.57), size .* (0.37, 0.88, 0.71)
    @test !mesh_covers_segment3(m, a, b)
    @test !mesh_covers_triangle3(m, a, b, c)
    box = Mesh(CUBE.coords .* size; tris=CUBE.tris)
    with_edge = check(recover_constrained_cdt(box; segments=[(a, b)]), size^3)
    @test mesh_covers_segment3(with_edge, a, b)
    @test !mesh_covers_segment3(with_edge, a, c)
    with_face = check(recover_constrained_cdt(box; facets=[(a, b, c)]), size^3)
    @test mesh_covers_triangle3(with_face, a, b, c)
    @test all(ends -> mesh_covers_segment3(with_face, ends...), ((a, b), (b, c), (c, a)))
end

@testset "size $size: the same as at size 1" for size in (2.0^-100, 2.0^-30, 2.0^30, 2.0^300)
    sized(s) = Mesh(s.coords .* size; tris=s.tris)
    other = box_surface(0.5, 1.5, 0.5, 1.5, 0.5, 1.5)
    for (f, surfaces) in ((tetrahedralize, (TWISTED,)), (tetrahedralize, (prism(COMB),)), (recover_boundary_cdt, (TWISTED,)),
            ((a, b) -> mesh_boolean(a, b, :union), (CUBE, other)))
        one, scaled = f(surfaces...), f(sized.(surfaces)...)
        @test (scaled.tets, scaled.tris) == (one.tets, one.tris)
        @test scaled.coords ≈ one.coords .* size
    end
    crossed = sized(merged(CUBE, other))
    @test_throws ArgumentError tetrahedralize(crossed)
end

@testset "a surface in a box of size $size" for size in (2.0^-30, 1.0, 2.0^17, 2.0^30)
    # The final check of embedded surfaces had a tolerance in model units.
    gmsh = Tessella.gmsh
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Terminal", 0)
        geo = gmsh.model.geo
        polygon(points) = geo.addPlaneSurface([geo.addCurveLoop([geo.addLine(points[i], points[mod1(i + 1, end)]) for i in eachindex(points)])])
        point((x, y, z)) = geo.addPoint(x * size, y * size, z * size, 0.6size)
        geo.extrude([(2, polygon(point.([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)])))], 0, 0, size)
        sheet = polygon(point.([(0.3, 0.3, 0.3), (0.7, 0.6, 0.5), (0.4, 0.7, 0.6)]))
        geo.synchronize()
        gmsh.model.mesh.embed(2, [sheet], 3, 1)
        gmsh.model.mesh.generate(3)
        @test length(gmsh.model.mesh.getElementsByType(4)[1]) == 115       # Gmsh 4.15.2
        @test sum(gmsh.model.mesh.getElementQualities(gmsh.model.mesh.getElementsByType(4)[1], "volume")) ≈ size^3
    finally
        gmsh.finalize()
    end
end

@testset "a component missed by every Delaunay centroid" begin
    # The lower tetrahedron cuts the circumsphere of the upper one.
    # No cell of the joint Delaunay mesh has its centroid in the upper
    # body, even though all of these coordinates and centroids are exact.
    upper = Mesh(Float64[0 2 0 0.5; 0 0 2 0.5; 0 0 0 0.125]; tris=ONE_TET.tris)
    lower = Mesh(Float64[0 1 0 0; 0 0 1 0; -1.25 -1.25 -1.25 -1]; tris=ONE_TET.tris)
    pair = merged(upper, lower)
    m = tetrahedralize_conforming([pair])
    @test volume(m, 1) ≈ 1/12 + 1/24
    @test first(Mesh3D._certify_surface_fill(pair, m))

    # All vertices are used when the space around both bodies is filled.
    # Crossing the upper body's base would give its volume to the enclosure.
    outer = Mesh(32 .* ONE_TET.coords .- 8; tris=ONE_TET.tris)
    m = tetrahedralize_conforming([pair, outer])
    @test volume(m, 1) ≈ 1/8
    @test volume(m, 2) ≈ 32^3/6 - 1/8
    @test first(Mesh3D._certify_surface_fill(pair, Mesh(m.coords; tets=m.tets[:,m.tet_tag .== 1])))
end

@testset "several bodies" begin
    # Contact at a vertex is allowed in a partition.
    touching = [ONE_TET, Mesh(-ONE_TET.coords; tris=ONE_TET.tris)]
    m = tetrahedralize_conforming(touching)
    @test validate(m; touching=true).ok
    @test [volume(m, r) for r in 1:2] ≈ [1/6, 1/6]

    # The small component's centroid rounds outside it. Keeping the other
    # component alone still gives this region a positive cell count.
    offset = 2.0^52 + 128
    vertices = Float64[1 0 0 1; 0 1 0 1; 0 0 1 1]
    small = Mesh(offset .+ vertices; tris=ONE_TET.tris)
    large = Mesh(offset .+ 8 .* vertices .+ [64,0,0]; tris=ONE_TET.tris)
    m = tetrahedralize_conforming([merged(small, large)])
    @test ntets(m) == 2
    @test volume(m, 1) ≈ 171

    # A pin through a tunnel and the gap between them, each meshed on its own.
    pin = box_surface(2.4, 3.6, 2.4, 3.6, 0, 4)
    case = box_tunnel_surface(1, 5, 1, 5, 1, 3, 2, 4, 2, 4)
    gap = box_tunnel_surface(2, 4, 2, 4, 1, 3, 2.4, 3.6, 2.4, 3.6)
    m = tetrahedralize_multi([pin, case, gap])
    @test validate(m).ok
    @test [volume(m, tag) for tag in 1:3] ≈ enclosed.([pin, case, gap]) rtol=1e-6

    # One mesh of all: the first surface around a tetrahedron gives its region.
    boxes = [box_surface(x, x + 1.0, y, y + 1.0, z, z + 1.0) for x in 0:1 for y in 0:1 for z in 0:1]
    m = check(tetrahedralize_conforming(boxes), 8)
    @test [volume(m, tag) for tag in 1:8] ≈ ones(8)
    @test length(interfaces(m)) == 12
    inner = box_surface(1, 2, 1, 2, 1, 2)
    m = check(tetrahedralize_conforming([inner, box_shell_surface(0, 3, 0, 3, 0, 3, 1, 2, 1, 2, 1, 2)]), 27)
    @test volume(m, 1) ≈ 1
    @test interfaces(m) == Dict((1, 2) => 12)
    # A pin that ends in the wall of the case around a cavity.
    pin = cylinder_surface((3.0, 3.0, 2.0), (0.0, 0.0, 1.0), 0.7, 3.5; nθ=8, nz=3)
    m = check(tetrahedralize_conforming([pin, box_surface(1, 5, 1, 5, 1, 5), box_surface(0, 6, 0, 6, 0, 6)]), 216)
    @test volume(m, 1) ≈ enclosed(pin)
    @test volume(m, 3) ≈ 216 - 64 - enclosed(pin) / 7
    between = interfaces(m)
    @test keys(between) == Set([(1, 2), (1, 3), (2, 3)])
    @test between[(1, 2)] + between[(1, 3)] >= ntris(pin)
end

@testset "the coax junction of enclosure_coax_junction.geo" begin
    # Gmsh 4.13 and 4.15 leave its volumes empty. The pin is 200 times as long as it is thick.
    solids = Dict{String,Vector{Float64}}()
    for line in eachline(joinpath(@__DIR__, "..", "fixtures", "enclosure_coax_junction.geo"))
        m = match(r"(\w+)\s*=\s*newv;\s*(?:Box|Cylinder)\(\w+\)\s*=\s*\{([^}]+)\}", line)
        m === nothing || (solids[m[1]] = parse.(Float64, split(m[2], ",")))
    end
    limits(name) = ((x, y, z, a, b, c) = solids[name]; (x, x + a, y, y + b, z, z + c))
    x, y, z, a, b, c, radius = solids["sm_coax_pin"]
    pin = cylinder_surface((x, y, z), (a, b, c), radius, hypot(a, b, c); nθ=8, nz=2)
    air = limits("sm_air_inside")
    m = tetrahedralize_conforming([pin, box_surface(limits("sm_slot")...), box_surface(air...),
        box_shell_surface(limits("sm_case_outer")..., air...)])
    @test validate(m).ok
    @test is_closed_manifold(m)
    @test volume(m, 1) ≈ enclosed(pin) rtol=1e-9
    @test all(>(0), volume(m, tag) for tag in 2:4)
end

@testset "the surface is kept triangle for triangle" begin
    ring = [(r * cospi(k / 8), r * sinpi(k / 8), z) for k in 0:15 for (r, z) in ((2.0, -0.5), (3.0, -0.5), (3.0, 0.5), (2.0, 0.5))]
    id(k, j) = 4 * mod(k, 16) + mod1(j, 4)
    torus = Mesh(stack(ring); tris=stack(Int32.(t) for k in 0:15 for j in 1:4 for t in
        ((id(k, j), id(k + 1, j + 1), id(k, j + 1)), (id(k, j), id(k + 1, j), id(k + 1, j + 1)))))
    for surface in (CUBE, TUNNEL, SHELL, prism(L_SHAPE), prism([(cospi(k / 4), sinpi(k / 4)) for k in 0:7]; height=3),
            prism(U_SHAPE), prism(COMB), prism(STAR), torus)
        # Here the Delaunay cells of the vertices are a mesh.
        @test nnodes(fills(tetrahedralize(surface), surface)) == nnodes(surface)
        m = fills(first(_keep_surface_fill(surface.coords, surface.tris)), surface)
        @test Set(Set.(first(boundary_faces(m.tets)))) == Set(Set.(eachcol(surface.tris)))
    end
    # A twisted prism has no mesh without another vertex.
    for surface in (schoenhardt(), TWISTED)
        m = fills(tetrahedralize(surface), surface)
        @test nnodes(m) > nnodes(surface)
        @test Set(Set.(first(boundary_faces(m.tets)))) == Set(Set.(eachcol(surface.tris)))
    end
    # Rotated prisms with holes: the walls are not exactly flat, and stay as they are.
    for (name, inside) in (("brep_plane190_transform_hole", 0.75), ("brep_plane190_transform_exact_hole", 0.75),
            ("brep_plane190_transform_box", 1.0))
        path = joinpath(@__DIR__, "..", "fixtures", name * ".igs")
        surface = import_iges(path; fill=false)
        m = fills(import_iges(path), surface)
        @test volume(m) ≈ inside && nnodes(m) == nnodes(surface)
    end
    @test_throws ArgumentError tetrahedralize(Mesh(Float64[0 1 0; 0 0 1; 0 0 0]; tris=reshape(Int32[1, 2, 3], 3, 1)))
end

@testset "recover_boundary_cdt" begin
    for surface in (CUBE, TUNNEL, SHELL, prism(U_SHAPE), TWISTED)
        fills(recover_boundary_cdt(surface), surface)
    end
    check(recover_partition_cdt(Any[CUBE]), 1)
    for options in ((maxiter=true,), (maxiter=1.0,), (max_facets=11,), (max_tets=5,), (max_work_tets=1,),
            (max_recovery_tests=true,), (max_recovery_tests=1,))
        @test_throws ArgumentError recover_boundary_cdt(CUBE; options...)
    end
    @test_throws ArgumentError recover_boundary_cdt(1)
    for options in ((maxiter=0,), (maxiter=true,), (maxpts=4,))
        @test_throws ArgumentError recover_partition_cdt([CUBE]; options...)
    end
    @test_throws ArgumentError recover_partition_cdt((CUBE,))
end

@testset "a model volume whose boundary gets new points" begin
    # The exact points on the edges are rounded, so the test in Float64 rejects
    # the mesh; the model must go by the exact certificate.
    m = recover_boundary_cdt(TWISTED)
    @test !first(Mesh3D._certify_surface_fill(TWISTED, m))
    fills(Tessella.Model._model_native_initial_volume_fill(TWISTED, 1, "test";
        node_order=Int32.(1:nnodes(TWISTED)), initial_surface=TWISTED), TWISTED)
    given = (outer_faces=[(2, UInt64(t), Tuple(TWISTED.tris[:, t])) for t in 1:ntris(TWISTED)],
        embedded_faces=Tuple{Int,UInt64,NTuple{3,Int32}}[], edges=Tuple{Int,UInt64,Tuple{Int32,Int32}}[])
    certify(constraints) = Tessella.Model._model_certify_native_volume_constraints(m, constraints, 1, "test")
    @test_throws ArgumentError certify(given)
    split, receipt = Tessella.Model._model_native_volume_boundary_writeback!(nothing, 1, m, given,
        (surface=TWISTED, native_node_tags=nothing), nothing, nothing, "test"; persist=false)
    @test certify(split) === nothing
    @test length(split.outer_faces) == length(first(boundary_faces(m.tets))) > ntris(TWISTED)
    @test !isempty(receipt.nodes)
    @test all(((row, owner),) -> row > nnodes(TWISTED) && owner[1] in (1, 2), receipt.nodes)
end

@testset "embedded entities by the exact recovery" begin
    # The TetGen step adds no points here. The exact recovery adds some: every entity
    # must still be a chain of edges or a set of faces, and the write-back certify them.
    M = Tessella.Model
    line = [(0.2, 0.3, 0.4), (0.7, 0.6, 0.5)]
    sheet = [(0.2, 0.2, 0.7), (0.8, 0.2, 0.7), (0.5, 0.8, 0.9)]
    input = Mesh(hcat(CUBE.coords, collect.(line)..., collect.(sheet)...); tris=CUBE.tris)
    embedded = M._VolumeEmbedded(Int32.(9:13), [Int32.((9, 10))], [Int32.((11, 12, 13))])
    options = M._model_default_mesh1d_options(M.GeoModel(), "test")
    exact = Mesh3D._recover_constrained_exact(CUBE, [line; sheet], [Tuple(line)], [Tuple(sheet)])
    for (native, (m, cover)) in (true => M._model_embedded_volume_fill(CUBE, input, embedded, collect(1:13), options, "test"),
            false => (exact.mesh, M._VolumeCover((exact.segments, exact.facets))))
        check(m, 1.0)
        @test m.coords[:, 1:13] == input.coords
        native && @test nnodes(m) == 13 && length.(cover.segments) == length.(cover.facets) == [1]
        @test M._model_fill_has_embedded(m, embedded.points, cover)
        @test mesh_covers_segment3(m, line...) && mesh_covers_triangle3(m, sheet...)
        constraints = (outer_faces=[(1, UInt64(i), Tuple(f)) for (i, f) in enumerate(eachcol(CUBE.tris))],
            embedded_faces=[(2, UInt64(20), Int32.((11, 12, 13)))], edges=[(3, UInt64(21), Int32.((9, 10)))])
        split, _ = M._model_native_volume_boundary_writeback!(nothing, 1, m, constraints,
            (surface=input, native_node_tags=nothing), nothing, nothing, "test"; persist=false, cover)
        @test M._model_certify_native_volume_constraints(m, split, 1, "test") === nothing
        @test length(split.embedded_faces) == length(only(cover.facets))
        @test length(split.edges) == length(only(cover.segments))
    end
end

"A sphere of radius 3 with 20⋅4^k triangles."
function sphere(k)
    g = (1 + sqrt(5)) / 2
    points = [(-1.0, g, 0.0), (1.0, g, 0.0), (-1.0, -g, 0.0), (1.0, -g, 0.0), (0.0, -1.0, g), (0.0, 1.0, g),
        (0.0, -1.0, -g), (0.0, 1.0, -g), (g, 0.0, -1.0), (g, 0.0, 1.0), (-g, 0.0, -1.0), (-g, 0.0, 1.0)]
    faces = [(1, 12, 6), (1, 6, 2), (1, 2, 8), (1, 8, 11), (1, 11, 12), (2, 6, 10), (6, 12, 5), (12, 11, 3), (11, 8, 7),
        (8, 2, 9), (4, 10, 5), (4, 5, 3), (4, 3, 7), (4, 7, 9), (4, 9, 10), (5, 10, 6), (3, 5, 12), (7, 3, 11), (9, 7, 8), (10, 9, 2)]
    for _ in 1:k
        middle = Dict{Tuple{Int,Int},Int}()
        half(a, b) = get!(middle, minmax(a, b)) do
            push!(points, (points[a] .+ points[b]) ./ 2)
            length(points)
        end
        faces = [t for (a, b, c) in faces for (x, y, z) in ((half(a, b), half(b, c), half(c, a)),)
            for t in ((a, x, z), (x, b, y), (z, y, c), (x, y, z))]
    end
    return Mesh(stack(3 .* collect(p) ./ hypot(p...) for p in points); tris=Int32.(stack(collect.(faces))))
end

@testset "sizes inside a surface" begin
    "The longest edge between two inner points."
    function inner(m)
        outside = Set(v for f in first(boundary_faces(m.tets)) for v in f)
        return maximum((hypot((m.coords[:, a] - m.coords[:, b])...) for t in eachcol(m.tets) for a in t for b in t
            if !(a in outside || b in outside)); init=0.0)
    end
    for (surface, method, coarse, hmax) in ((sphere(2), mesh_sized_conforming, tetrahedralize, 1.5),
            (sphere(1), mesh_sized_cdt, recover_boundary_cdt, 2.5))
        m = fills(method(surface; hmax), surface)
        @test inner(m) <= hmax + 1e-9
        @test ntets(m) > ntets(coarse(surface))
    end
    cylinder = cylinder_surface((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 2.0, 4.0; nθ=16, nz=4)
    fills(mesh_sized_conforming(cylinder; hmax=1.5), cylinder)
    # Inner points keep their distance from the faces, not from the corners.
    added(m, surface) = setdiff(Tuple.(eachcol(m.coords)), Tuple.(eachcol(surface.coords)))
    box = box_surface(0, 1.7, 0, 1.3, 0, 1.1)
    points = added(fills(mesh_sized_conforming(box; hmax=0.7, inset=0.35), box), box)
    @test length(points) == 4       # of the 24 inside
    @test all(p -> minimum(min.(p, (1.7, 1.3, 1.1) .- p)) >= 0.35, points)
    for inset in (0.0, 0.5)
        @test added(fills(mesh_sized_conforming(CUBE; hmax=0.9, inset), CUBE), CUBE) == [(0.5, 0.5, 0.5)]
    end
    @test_throws ArgumentError mesh_sized_conforming(CUBE; hmax=0.0)
    @test_throws ArgumentError mesh_sized_conforming(CUBE; hmax=1.0, inset=-1.0)
    for options in ((hmax=true,), (hmax="1",), (hmax=0.0,), (hmax=0.5, max_nodes=8))
        @test_throws ArgumentError mesh_sized_cdt(CUBE; options...)
    end
end

@testset "mesh_sized: no edge above hmax" begin
    # Schönhardt's polyhedron must not become its convex hull.
    for (surface, hmax) in ((box_surface(0, 2, 0, 2, 0, 2), 0.6), (prism(L_SHAPE), 0.6), (schoenhardt(), 0.5), (ONE_TET, 0.5),
            (cylinder_surface((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 1.0, 2.0; nθ=16, nz=2), 0.6))
        fills(mesh_sized(surface; hmax), surface; edge=hmax, rtol=1e-6)
    end
    @test_throws ArgumentError mesh_sized(CUBE; hmax=0.0)
end

@testset "inside or outside: the ray grid decides as the plain search" begin
    # A vertical ray through the box centre meets the shared diagonal of
    # the two top triangles. Through the cavity it meets two such pairs.
    @test Mesh3D._inside_grid((0.5, 0.5, 0.5), Mesh3D._raygrid(CUBE))
    @test !Mesh3D._inside_grid((3.0, 3.0, 3.0), Mesh3D._raygrid(SHELL))
    tiny = Mesh3D._raygrid(box_surface(0, 1e-20, 0, 1e-20, 0, 1e-20))
    @test !Mesh3D._inside_grid((1.0, 1.0, 1.0), tiny)
    next = uniform(20260812)
    for surface in (box_surface(0, 3, 0, 2, 0, 1), cylinder_surface((0.3, -0.2, 0.1), (0.2, 0.3, 1.0), 0.8, 5.0; nθ=40, nz=6), TUNNEL)
        grid = Mesh3D._raygrid(surface)
        low, high = extrema(surface.coords; dims=2) |> e -> (first.(e), last.(e))
        points = [Tuple(low + (1.3 .* [next(), next(), next()] .- 0.15) .* (high - low)) for _ in 1:3000]
        append!(points, Tuple.(eachcol(surface.coords)))
        append!(points, [reduce(.+, corners(surface, t)) ./ 3 for t in eachcol(surface.tris)])
        @test all(p -> Mesh3D._inside_surface(p, surface) == Mesh3D._inside_grid(p, grid), points)
    end
end

# The same decisions in rational numbers.
rational(p) = Rational{BigInt}.(p)
turn((a, b, c), drop) = ((i, j) = ((2, 3), (1, 3), (1, 2))[drop];
    sign((b[i] - a[i]) * (c[j] - a[j]) - (b[j] - a[j]) * (c[i] - a[i])))
function side(plane, p)
    a, b, c = rational.((plane.a, plane.b, plane.c))
    return Int(sign(sum((p .- a) .* cross(b .- a, c .- a))))
end
cross(u, v) = (u[2] * v[3] - u[3] * v[2], u[3] * v[1] - u[1] * v[3], u[1] * v[2] - u[2] * v[1])
turns(triangle, y, drop) = [turn((triangle[k], triangle[mod1(k + 1, 3)], y), drop) for k in 1:3]
in_triangle(triangle, y, drop) = !issubset((-1, 1), turns(triangle, y, drop))
function pierces(region, corners, p, q)
    sp, sq = side(region.plane, p), side(region.plane, q)
    sp * sq == -1 || return false
    a, b, c = rational.((region.plane.a, region.plane.b, region.plane.c))
    n = cross(b .- a, c .- a)
    y = p .+ (sum((a .- p) .* n) // sum((q .- p) .* n)) .* (q .- p)
    return any(region.tris) do t
        s = turns(rational.(getindex.(Ref(corners), t)), y, region.plane.drop)
        allequal(s) && s[1] != 0 && return true
        k = findfirst(iszero, s)
        k !== nothing && count(iszero, s) == 1 && s[mod1(k + 1, 3)] == s[mod1(k + 2, 3)] &&
            minmax(t[k], t[mod1(k + 1, 3)]) in region.int_edges
    end
end

@testset "the exact decisions of the recovery at scale $scale" for scale in (1.0, 1e-150, 1e150)
    R = Rational{BigInt}
    next = uniform(0x9e3779b97f4a7c15)
    for snapped in (false, true)        # snapped: many points on planes and lines
        place(p) = snapped ? round.(4 .* p) ./ 4 .* scale : p .* scale
        shift = (next(), next(), next())
        surface = Mesh(stack(collect(place(Tuple(p) .+ shift)) for p in eachcol(box_surface(0, 2, 0, 1, 0, 1).coords));
            tris=box_surface(0, 2, 0, 1, 0, 1).tris)
        X, Y, Z, facets = _rb_dedup_surface(surface)
        regions = _rb_build_regions(X, Y, Z, facets)
        corner = collect(zip(X, Y, Z))
        points = [corner; [corner[i] .+ s .* (corner[mod1(i + 1, end)] .- corner[i]) for i in eachindex(corner) for s in (0.75, 0.5, 0.25)];
            [place((3next(), 2next(), 2next()) .- 0.5 .+ shift) for _ in 1:30]]
        x, y, z = (getindex.(points, k) for k in 1:3)
        pick(list) = list[1+floor(Int, next() * length(list))]
        rows = Int32.(eachindex(points))
        for region in regions
            @test all(p -> _rb_side_float(region.plane, p) == side(region.plane, rational(p)), points)
            @test all(1:100) do _
                p, q = pick(rows), pick(rows)
                p == q || any(t -> _rb_edge_pierces(region, t, x, y, z, p, q), region.tris) ==
                    pierces(region, points, rational(points[p]), rational(points[q]))
            end
            plane = filter(p -> _rb_side_float(region.plane, p) == 0, points)
            faces = [[Tuple(corner[v] for v in t) for t in region.tris]; [(pick(plane), pick(plane), pick(plane)) for _ in 1:40]]
            @test all(faces) do (a, b, c)
                all(region.tris) do t
                    _rb_centroid_in_triangle_closed(region.plane, t, X, Y, Z, a, b, c) ==
                        in_triangle(rational.(getindex.(Ref(corner), t)), (R.(a) .+ R.(b) .+ R.(c)) .// 3, region.plane.drop)
                end
            end
        end
        # The points on a segment, in order.
        several = 0; tree = _rb_point_tree(x, y, z)
        @test all([[(rows[i], rows[mod1(i + 1, length(corner))]) for i in eachindex(corner)]; [(pick(rows), pick(rows)) for _ in 1:40]]) do (u, v)
            u == v && return true
            d = R.(points[v]) .- R.(points[u])
            on = Tuple{R,Int32}[]
            for w in rows
                e = R.(points[w]) .- R.(points[u])
                s = sum(e .* d) // sum(d .* d)
                w != u && w != v && e == s .* d && 0 < s < 1 && push!(on, (s, w))
            end
            several += length(on) > 1
            _rb_onseg(tree, x, y, z, u, v) == last.(sort!(on; by=first))
        end
        @test several > 0
    end
end

@testset "the side of a centroid, and no allocation" begin
    next = uniform(0x2545f4914f6cdd1d)
    R = Rational{BigInt}
    @test all(1:1000) do trial
        x, y = (next(), next()), (next(), next())
        # Points on the line but for the rounding or for a very small step.
        near() = x .+ next() .* (y .- x) .+ (0.0, (next() - 0.5) * (isodd(trial) ? 1e-8 : 1e-17))
        a, b, c = near(), near(), near()
        s = R.(a) .+ R.(b) .+ R.(c) .- 3 .* R.(x)
        d = R.(y) .- R.(x)
        _rb_centroid_orient2(x, y, a, b, c) == sign(d[1] * s[2] - d[2] * s[1])
    end
    for (step, side) in ((0.0, 0), (2.0^-40, 1), (-2.0^-40, -1))
        @test _rb_centroid_orient2((0.0, 0.0), (1.0, 1.0), (0.25, 0.25), (0.5, 0.5), (2.0, 2.0 + step)) == side
    end
    X, Y, Z, facets = _rb_dedup_surface(box_surface(0, 2, 0, 1, 0, 1))
    region = first(_rb_build_regions(X, Y, Z, facets))
    x, y, z = [X; 0.5; 0.7], [Y; 0.5; 0.2], [Z; -0.5; 0.4]
    p, q = Int32(length(x) - 1), Int32(length(x))
    bytes(f, args...) = (f(args...); @allocated f(args...))
    @test bytes(_rb_side_float, region.plane, (0.3, 0.4, 0.6)) == 0
    @test bytes(_rb_edge_pierces, region, region.tris[1], x, y, z, p, q) == 0
end

end
