module Mesh3DStructuredTest
# Meshes that are right by construction, refinement to a size, and Boolean
# operations on surfaces. Volumes come from the formulas of the solids.
include("mesh3d_common.jl")

@testset "mesh_box" begin
    for hmax in (3.0, 1.0, 0.6)
        @test boundary_euler(check(mesh_box(0, 4, 0, 4, 0, 4; hmax), 64; boundary=96, edge=hmax)) == 2
    end
    box = (-1.0, 2.0, 0.0, 5.0, 1.0, 3.0)
    m = check(mesh_box(box...; hmax=0.8), 30; boundary=62, edge=0.8)
    @test vcat(collect.(bounding_box(m))...) ≈ [-1, 0, 1, 2, 5, 3]
    @test minimum(first(tet_dihedral_extrema(corners(m, t)...)) for t in eachcol(m.tets)) > 0.6      # 45° in a cube
    @test maximum(tet_radius_edge(corners(m, t)...) for t in eachcol(m.tets)) < 1
    @test mesh_crc(mesh_box(box...; hmax=0.8)) == mesh_crc(m)
    # Opposite sides have the same triangles, as periodic boundaries need.
    for axis in 1:3
        low, high = box[2axis-1], box[2axis]
        side(value) = Set(Set(round.(p .- ntuple(k -> k == axis ? value : 0.0, 3); digits=9) for p in corners(m, f))
            for f in first(boundary_faces(m.tets)) if all(p -> isapprox(p[axis], value; atol=1e-12), corners(m, f)))
        @test side(low) == side(high)
        @test !isempty(side(low))
    end
    for (limits, hmax) in (((0, 0, 0, 1, 0, 1), 0.5), ((0, 1, 0, 1, 0, 1), 0.0), ((0, 1, 0, 1, 0, 1), -1.0), ((0, 1, 0, 1, 0, 1), Inf),
            ((0, 1, 0, 1, 0, 1), true), ((true, 1, 0, 1, 0, 1), 1))
        @test_throws ArgumentError mesh_box(limits...; hmax)
    end
end

@testset "mesh_box_regions: $name" for (name, regions, hmax, volumes, euler) in (
        ("a box in a box", [BoxRegion(0, 6, 0, 6, 0, 6, 1), BoxRegion(1, 5, 1, 5, 1, 5, 2)], 1.5, [152, 64], 2),
        ("a hole", [BoxRegion(0, 6, 0, 6, 0, 6, 1), BoxRegion(2, 4, 2, 4, 2, 4, 0)], 1.5, [208], 4),
        ("two boxes side by side", [BoxRegion(0, 2, 0, 2, 0, 2, 1), BoxRegion(2, 4, 0, 2, 0, 2, 1)], 1.0, [16], 2),
        ("a thin slot", [BoxRegion(0, 20, 0, 10, 0, 10, 1), BoxRegion(9.9, 10.1, 0, 10, 0, 10, 2)], 1.0, [1980, 20], 2),
        ("a winding trace", [BoxRegion(-0.5, 4.5, -0.5, 4.5, -0.5, 1, 2), BoxRegion(0, 4, 0, 0.5, 0, 0.5, 1),
            BoxRegion(3.5, 4, 0, 4, 0, 0.5, 1), BoxRegion(0.5, 3.5, 3.5, 4, 0, 0.5, 1), BoxRegion(0.5, 1, 0.5, 4, 0, 0.5, 1)],
            1.0, [0.25 * (4 + 3.5 + 3 + 3), 37.5 - 0.25 * 13.5], 2))
    m = check(mesh_box_regions(regions; hmax), sum(volumes); edge=hmax)
    @test [volume(m, tag) for tag in eachindex(volumes)] ≈ volumes
    @test Set(m.tet_tag) == Set(eachindex(volumes))
    @test boundary_euler(m) == euler
end

@testset "Translated box grids keep their face planes, region tags and edge bounds" begin
    x = 2.0^52
    for build in ((limits, h) -> mesh_box(limits...; hmax=h),
                  (limits, h) -> mesh_box_regions([BoxRegion(limits..., 1)]; hmax=h))
        # The two nominal 1.5 steps round to a 2 and a 1. The first
        # cell's diagonal then exceeds hmax unless it is subdivided.
        m = build((x, x + 3, x, x + 3, x, x + 3), 2.75)
        check(m, 27; edge=2.75)
        # Reconstructing the last plane as lo + (hi - lo) loses hi.
        wide = build((-1e15, 0.01, 0, 1, 0, 1), 2e15)
        @test extrema(wide.coords[1, :]) == (-1e15, 0.01)
        @test_throws ArgumentError build((x, x + 1, 0, 1, 0, 1), 1.0)
    end
    # The first midpoint rounds onto the second material. The other pair
    # has one interface written with both signs of zero.
    for (a, b, c, d) in ((x + 1, x + 2, x + 2, x + 3), (-1., -0., 0., 1.))
        left = BoxRegion(a, b, 0, 1, 0, 1, 1)
        right = BoxRegion(c, d, 0, 1, 0, 1, 2)
        m = mesh_box_regions([left, right]; hmax=2.)
        @test [volume(m, tag) for tag in 1:2] ≈ [1., 1.]
    end
end

@testset "mesh_cylinder" begin
    # The volume is that of the prism inside. Near the axis of a small cylinder
    # tetrahedra were once dropped for their size.
    for (axis, radius, height, hmax) in (((0, 0, 1), 2.0, 4.0, 2.0), ((0, 0, 1), 2.0, 4.0, 0.6), ((1, 1, 1), 1.5, 3.0, 1.0),
            ((0, 0, 1), 5e-7, 9e-8, 5.2e-8))
        n = max(3, ceil(Int, 2π * radius / (hmax / sqrt(3))))
        m = check(mesh_cylinder(radius .* (1.0, 2.0, 3.0), Float64.(axis), radius, height; hmax),
            n / 2 * radius^2 * sin(2π / n) * height; edge=hmax)
        @test boundary_euler(m) == 2
    end
    zero, up = (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)
    # A rounded subnormal axis norm doubled this prism's volume.
    reference = mesh_cylinder(zero, (1., 1., 0.), 1., 1.; hmax=5.)
    for d in (nextfloat(0.), floatmax(Float64))
        m = mesh_cylinder(zero, (d, d, 0.), 1., 1.; hmax=5.)
        @test m.coords == reference.coords
        @test volume(m) ≈ 3sqrt(3) / 4
    end
    # Rounding two slice vertices onto the same radius used to drop
    # three tetrahedra while leaving a topologically valid partial mesh.
    @test ntets(mesh_cylinder(zero, up, 0.75, 0.5; hmax=1.68)) == 15
    @test_throws ArgumentError mesh_cylinder((0., 2.0^52 + 16, 0.), up, 0.75, 0.5; hmax=1.68)
    # No tet collapses when the height rounds to 1, or when the two
    # off-axis y offsets round to ±1. Both changes distort the prism.
    offset = 2.0^52 + 16
    for base in ((0., 0., offset), (0., offset, 0.))
        @test_throws "volume distorted" mesh_cylinder(base, up, 0.75, 0.51; hmax=5.)
    end
    check(mesh_cylinder((1e8, 1e8, 1e8), up, 0.75, 0.51; hmax=5.),
        3sqrt(3) / 4 * 0.75^2 * 0.51; edge=5., rtol=1e-7)
    for (base, axis, radius, height, hmax) in ((zero, up, 0.0, 1.0, 0.5), (zero, up, 1.0, 1.0, 0.0), (zero, (Inf, 0.0, 0.0), 1.0, 1.0, 1.0),
            (zero, zero, 1.0, 1.0, 0.5), ((true, 0, 0), (0, 0, 1), 1, 1, 1), ((0, 0, 0), (0, 0, 1), true, 1, 1))
        @test_throws ArgumentError mesh_cylinder(base, axis, radius, height; hmax)
    end
    @test_throws ArgumentError cylinder_surface(zero, zero, 1.0, 1.0)
end

@testset "mesh_sized_extrude" begin
    loop(first, last) = [(i, i == last ? first : i + 1) for i in first:last]
    x, y = first.(L_SHAPE), last.(L_SHAPE)
    for hmax in (0.6, 0.25)
        check(mesh_sized_extrude(x, y, loop(1, 6), 0.0, 1.0; hmax), 3; boundary=14, edge=hmax)
    end
    check(mesh_sized_extrude([0.0, 4, 4, 0, 1.5, 2.5, 2.5, 1.5], [0.0, 0, 4, 4, 1.5, 1.5, 2.5, 2.5], [loop(1, 4); loop(5, 8)],
        0.0, 2.0; hmax=0.6), 30; boundary=70, edge=0.6)
    for (top, hmax) in ((1.0, -1.0), (1.0, Inf), (0.0, 0.5))
        @test_throws ArgumentError mesh_sized_extrude(x, y, loop(1, 6), 0.0, top; hmax)
    end
end

@testset "refine_to_size" begin
    box = mesh_box(0, 3, 0, 3, 0, 3; hmax=3.0)
    check(refine_to_size(box, 0.6), 27; boundary=54, edge=0.6)
    regions = mesh_box_regions([BoxRegion(0, 2, 0, 1, 0, 1, 1), BoxRegion(2, 5, 0, 1, 0, 1, 2)]; hmax=1.0)
    m = check(refine_to_size(regions, 0.5), 5; edge=0.5)
    @test [volume(m, tag) for tag in 1:2] ≈ [2, 3]
    # Every part of a cell keeps its tag.
    source = Mesh(Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]; segs=Int32[1; 2;;], tris=Int32[1; 2; 3;;], tets=Int32[1; 2; 3; 4;;],
        seg_tag=Int32[7], tri_tag=Int32[8], tet_tag=Int32[9])
    m = check(refine_to_size(source, 0.75), 1 / 6; edge=0.75)
    @test (m.seg_tag, m.tri_tag) == ([7, 7], [8, 8, 8, 8])
    @test all(==(9), m.tet_tag)
    for size in (Inf, -1.0, true)
        @test_throws ArgumentError refine_to_size(source, size)
    end
    for options in ((max_nodes=true,), (max_tets=1.0,), (max_nodes=4,), (max_tets=1,), (max_work_tets=1,), (max_segments=1,),
            (max_triangles=1,))
        @test_throws ArgumentError refine_to_size(source, 0.75; options...)
    end
end

@testset "mesh_boolean" begin
    # A ray from the first box's centre used to hit two faces along their
    # shared edge, silently dropping that entire component from the union.
    h = π / 10
    first_box = box_surface(0, 1, 0, h, 0, 1)
    second_box = box_surface(2, 4, 0, h, 0, 1)
    @test enclosed(mesh_boolean(first_box, second_box, :union)) ≈ 3h

    # The general path retains the input winding. A large translation used
    # to turn the unit cube inside out and subtract it from the tetrahedron.
    o = 1_000_000_013.0
    cube = box_surface(o, o+1, o, o+1, o, o+1)
    tetrahedron(x) = Mesh(Float64[0 1 0 0; 0 0 1 0; 0 0 0 1] .+ x;
                          tris=Int32[1 1 2 1; 3 2 3 4; 2 4 4 3])
    signed_volume(m, x=0.0) = sum(tet_signed_volume((x,x,x), corners(m, f)...) for f in eachcol(m.tris))
    @test signed_volume(mesh_boolean(cube, tetrahedron(o+2), :union), o) ≈ 1 + 1/6

    # Each shell can arrive with either winding. The cavity subtracts
    # volume while a solid inside it contributes positive volume again.
    box(a, b) = box_surface(a, b, a, b, a, b)
    flipped(m) = Mesh(m.coords; tris=reverse(m.tris; dims=1))
    separate = merged(box(0, 2), flipped(box(3, 4)))
    nested = merged(box(0, 4), merged(box(1, 3), flipped(box(1.5, 2.5))))
    @test signed_volume(mesh_boolean(separate, tetrahedron(6), :union)) ≈ 8 + 1 + 1/6
    @test signed_volume(mesh_boolean(nested, tetrahedron(6), :union)) ≈ 64 - 8 + 1 + 1/6

    # Summing each face's x coordinates before dividing by three rounded
    # every sample to x+1, on the wall of the disjoint box.
    x = 6_755_399_441_055_746.0
    thin = Mesh(Float64[x-1 x x x; 0 1 0 0; 0 0 1 0];
                tris=Int32[2 3 4 2; 1 1 1 3; 3 4 2 4])
    neighbour = box_surface(x+1, x+5, -1, 2, -1, 2)
    @test ntris(mesh_boolean(thin, neighbour, :union)) == 16
    @test ntris(mesh_boolean(thin, neighbour, :difference)) == 4
    @test_throws "intersection of the two solids is empty" mesh_boolean(thin, neighbour, :intersection)

    # In coordinates relative to the offset, 2x + 3y + 4z = 1 separates
    # the solids. An interior sample of the first can round into the second.
    offset = 2.0^52 + 128
    faces = Int32[1 1 2 1; 3 2 3 4; 2 4 4 3]
    small = Mesh(offset .+ Float64[1 0 0 1; 0 1 0 1; 0 0 1 1]; tris=faces)
    large = Mesh(offset .+ Float64[0 -3 2 -2; -1 1 3 -2; 1 1 -3 -2]; tris=faces)
    joined = mesh_boolean(small, large, :union)
    @test ntris(joined) == 8
    @test signed_volume(joined, offset) ≈ 13
    @test_throws "intersection of the two solids is empty" mesh_boolean(small, large, :intersection)

    A = box_surface(0, 4, 0, 4, 0, 4)
    bore = cylinder_surface((2.0, 2.0, -1.0), (0.0, 0.0, 1.0), 1.0, 6.0; nθ=16)
    # A thin bore through the wall of a case.
    case = box_surface(0, 22, 0, 14, 0, 30)
    pin = cylinder_surface((17.0, -1.0, 15.0), (0.0, 1.0, 0.0), 0.21, 16.0; nθ=12)
    for (a, b, operation, expected) in (
            (A, box_surface(2, 6, 0, 4, 0, 4), :union, 96), (A, box_surface(2, 6, 0, 4, 0, 4), :intersection, 32),
            (A, box_surface(2, 6, 0, 4, 0, 4), :difference, 32), (A, box_surface(2, 6, 2, 6, 0, 4), :union, 112),
            (A, box_surface(2, 6, 2, 6, 0, 4), :difference, 48), (A, box_surface(2, 6, 2, 6, 2, 6), :union, 120),
            (A, box_surface(2, 6, 2, 6, 2, 6), :intersection, 8), (A, box_surface(2, 6, 2, 6, 2, 6), :difference, 56),
            (A, bore, :difference, 64 - 8 * sinpi(1 / 8) * 4), (case, pin, :difference, 22 * 14 * 30 - 6 * 0.21^2 * sinpi(1 / 6) * 14))
        surface = mesh_boolean(a, b, operation)
        @test isempty(first(boundary_edges(surface.tris)))
        @test enclosed(surface) ≈ expected rtol=1e-9
        @test validate(tetrahedralize(surface)).ok
    end
    @test_throws ArgumentError mesh_boolean(A, bore, :foo)
    @test_throws ArgumentError mesh_boolean(Mesh(A.coords; tris=A.tris[:, 1:end-1]), bore, :union)
end

@testset "refused regions" begin
    unit = BoxRegion(0, 1, 0, 1, 0, 1, 1)
    for (regions, hmax) in ((BoxRegion[], 1.0), ([unit], 0.0), ([unit], true),
            ([BoxRegion(0, 1, 0, 1, 0, 1, 0)], 1.0))
        @test_throws ArgumentError mesh_box_regions(regions; hmax)
    end
    for values in ((0, NaN, 0, 1, 0, 1, 1), (0, 0, 0, 1, 0, 1, 1), (true, 1, 0, 1, 0, 1, 1), (0, 1, 0, 1, 0, 1, true))
        @test_throws ArgumentError BoxRegion(values...)
    end
end

end
