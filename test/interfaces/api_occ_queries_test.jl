# `model.occ` queries on the bound shapes: bounding boxes, entities in a box,
# curve and surface loops, mesh sizes, closest entities and distances. They
# answer before `synchronize` and change nothing. Loop orders and closest
# points are Gmsh 4.15.2's.
const A = Tessella.API
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
points(pts) = [occ.add_point(p...) for p in pts]
lines(p) = [occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p)]
square(x, y, a) = lines(points(((x, y, 0), (x + a, y, 0), (x + a, y + a, 0), (x, y + a, 0))))
box(d, t) = collect(occ.get_bounding_box(d, t))
# everything a query must leave alone
state() = (m = A._with_model(identity); k = m.occ_kernel;
    deepcopy((k.bindings, collect(keys(k.shapes)), k.maxima, m.points, m.curves, m.surfaces, m.volumes)))

@testset "get_bounding_box" begin
    fresh()
    occ.add_box(0, 0, 0, 2, 1, 3)
    @test [box(e...) for e in ((3, 1), (-2, 1), (2, 1), (-1, 1), (0, 1))] ≈
        [[0, 0, 0, 2, 1, 3], [0, 0, 0, 2, 1, 3], [0, 0, 0, 0, 1, 3], [0, 0, 0, 0, 1, 3], [0, 0, 3, 0, 0, 3]]
    @test box(1, occ.add_circle(0, 0, 0, 2)) ≈ [-2, -2, 0, 2, 2, 0]
    @test box(1, occ.add_ellipse(0, 0, 0, 3, 1)) ≈ [-3, -1, 0, 3, 1, 0]
    # a sphere's face is wider than its only wire, a meridian
    s = occ.add_sphere(1, 2, 3, 2)
    @test box(3, s) ≈ box(2, 7) ≈ [-1, 0, 1, 3, 4, 5]
    @test box(3, occ.add_torus(0, 0, 0, 4, 1)) ≈ [-5, -5, -1, 5, 5, 1] atol = 1e-9
    @test_throws "Unknown OpenCASCADE entity of dimension 3 with tag 99" box(3, 99)
    @test_throws "dimension" box(4, 1)
end

@testset "bounds of a $family include its interior, translated: $moved" for family in (:add_bezier, :add_bspline), moved in (false, true)
    fresh()
    c = getproperty(occ, family)(points(((0, 0, 0), (0.5, 2, 1), (1, 0, 0))))
    moved && occ.translate([(1, c)], 3, -2, 4)
    occ.synchronize()
    b = box(1, c)
    @test b == collect(A.model.get_bounding_box(1, c))
    lo, hi = only.(A.model.get_parametrization_bounds(1, c))
    p = reshape(A.model.get_value(1, c, collect(range(lo, hi; length=33))), 3, :)
    @test all(b[1:3] .<= p .<= b[4:6])
    @test b[5] > b[2] && b[6] > b[3]
end

@testset "get_entities_in_bounding_box" begin
    fresh()
    occ.add_box(0, 0, 0, 1, 1, 1)
    line = occ.add_line(points(((10, 0, 0), (11, 0, 0)))...)
    query = occ.get_entities_in_bounding_box
    unit = (-0.5, -0.5, -0.5, 1.5, 1.5, 1.5)
    # only entities whose whole box is inside
    @test sort(query(unit...)) == sort(vcat([(0, t) for t in 1:8], [(1, t) for t in 1:12], [(2, t) for t in 1:6], (3, 1)))
    @test query(unit...; dim=3) == [(3, 1)]
    @test query(unit...; dim=0) == [(0, t) for t in 1:8]
    @test query(10, 0, 0, 11, 0, 0; dim=1) == [(1, line)]         # touching counts
    @test isempty(query(5, 0, 0, 4, 0, 0))
    @test_throws "dimension" query(0, 0, 0, 1, 1, 1; dim=9)
    # The order is that of OpenCASCADE's tag map: of 101 buckets 4, 105 and
    # 206 share one, and a bucket lists its newest key first.
    fresh()
    for t in (1, 2, 3, 105, 4, 5, 206, 7)
        occ.add_point(10 + t, 0, 0; tag=t)
    end
    expected = [(0, t) for t in (1, 2, 3, 206, 4, 105, 5, 7)]
    everything = (-1e9, -1, -1, 1e9, 1, 1)
    @test occ.get_entities(0) == query(everything...; dim=0) == query(everything...) == expected
    occ.synchronize()      # the model itself keeps sorted sets
    @test A.model.get_entities_in_bounding_box(everything..., 0) == sort(expected)
end

# Gmsh walks each wire as its face holds it, from its first stored curve. A
# plane surface holds a hole REVERSED; a hole whose curves did not chain is
# rebuilt and held forward; a Boolean's or an extrusion's own hole follows its
# storage. Boolean results list only the holes here: the numbering of their
# outer curves is not this query's matter.
@testset "get_curve_loops" begin
    for (outer, holes, loops, curves) in (
            ([1, 2, 3, 4], [[5, 6, 7, 8]], [1, 2], [[1, 2, 3, 4], [5, 8, 7, 6]]),
            ([1, 2, 3, 4], [[-5, -6, -7, -8]], [1, 2], [[1, 2, 3, 4], [8, 5, 6, 7]]),
            ([1, 2, 3, 4], [[7, 8, 5, 6]], [1, 2], [[1, 2, 3, 4], [7, 6, 5, 8]]),
            ([1, 2, 3, 4], [[6, 5, 8, 7]], [1, 3], [[1, 2, 3, 4], [7, 6, 5, 8]]),
            ([-1, -2, -3, -4], [[5, 6, 7, 8]], [1, 2], [[4, 3, 2, 1], [5, 8, 7, 6]]),
            ([4, 3, 2, 1], [[5, 6, 7, 8]], [3, 2], [[4, 1, 2, 3], [5, 8, 7, 6]]),
            ([1, 2, 3, 4], [[-5, -6, -7, -8], [10, 9, 12, 11]], [1, 2, 4],
             [[1, 2, 3, 4], [8, 5, 6, 7], [11, 10, 9, 12]]),
            ([1, 2, 3, 4], [[13], [-14]], [1, 2, 3], [[1, 2, 3, 4], [13], [14]]))
        fresh()
        square(0, 0, 6); square(1, 1, 1.5); square(3.5, 3.5, 1.5)
        occ.add_circle(2, 2, 0, 0.5); occ.add_circle(4, 4, 0, 0.7)
        s = occ.add_plane_surface([occ.add_curve_loop(l) for l in [[outer]; holes]])
        @test occ.get_curve_loops(s) == occ.get_curve_loops(s) == (loops, curves)
    end
    for (build, s, holes) in (
            (() -> occ.cut([(2, occ.add_rectangle(0, 0, 0, 4, 3))], [(2, occ.add_disk(2, 1.5, 0, 0.6, 0.6))]), 1, [[5]]),
            (() -> occ.fragment([(2, occ.add_rectangle(0, 0, 0, 4, 3))], [(2, occ.add_rectangle(1, 1, 0, 1.5, 1))]), 3, [[5, 8, 7, 6]]),
            (() -> occ.extrude([(2, occ.add_plane_surface([occ.add_curve_loop(square(0, 0, 6)),
                occ.add_curve_loop(square(1, 1, 1.5))]))], 0, 0, 2), 10, [[19, 24, 23, 21]]),
            (() -> occ.cut([(3, occ.add_box(0, 0, 0, 4, 4, 2))], [(3, occ.add_cylinder(2, 2, -1, 0, 0, 4, 0.8))]), 3, [[10]]))
        fresh()
        build()
        @test last(occ.get_curve_loops(s))[2:end] == holes
    end
    # a face that its solid uses reversed is walked backwards from its first edge
    for (build, loops) in (
            (() -> occ.add_box(0, 0, 0, 1, 2, 3), [[1, 2, 3, 4], [5, 8, 7, 6], [9, 5, 10, 1], [11, 3, 12, 7], [4, 11, 8, 9], [2, 10, 6, 12]]),
            (() -> occ.add_cylinder(0, 0, 0, 0, 0, 2, 1; angle=1.0), [[1, 4, 3, 2], [1, 6, 5], [3, 8, 7], [8, 4, 5, 9], [6, 2, 7, 9]]),
            (() -> occ.extrude([(2, occ.add_rectangle(0, 0, 0, 1, 2))], 0, 0, 2),
                [[1, 2, 3, 4], [5, 1, 6, 7], [6, 2, 8, 9], [8, 3, 10, 11], [10, 4, 5, 12], [7, 9, 11, 12]]))
        fresh()
        build()
        @test [only(last(occ.get_curve_loops(s))) for s in eachindex(loops)] == loops
    end
    @test_throws "Unknown OpenCASCADE surface with tag 99" occ.get_curve_loops(99)
end

@testset "get_surface_loops" begin
    fresh()
    occ.add_box(0, 0, 0, 4, 4, 4)
    @test occ.get_surface_loops(1) == ([1], [[1, 2, 3, 4, 5, 6]])
    f = occ.add_plane_surface([occ.add_wire(square(0, 0, -2))])
    s = occ.add_surface_loop([f]; sewing=false)
    @test occ.get_surface_loops(occ.add_volume([s])) == ([s], [[f]])
    @test_throws "Unknown OpenCASCADE volume with tag 42" occ.get_surface_loops(42)
end

@testset "mesh.set_size" begin
    fresh()
    points(((0, 0, 0), (1, 0, 0)))
    size(t) = (occ.synchronize(); A._with_model(identity).point_size[t])
    occ.mesh.set_size([(0, 1)], 0.25)
    @test size(1) ≈ 0.25 rtol = 1e-12
    occ.mesh.set_size([(3, 999), (0, 4242)], 7)        # silently ignored, as in Gmsh
    @test size(1) ≈ 0.25 rtol = 1e-12
    occ.mesh.set_size([(0, 1)], 0.5)
    @test (size(1), size(2)) == (0.5, 0)
    @test_throws "finite" occ.mesh.set_size([(0, 1)], NaN)
end

@testset "get_closest_entities" begin
    fresh()
    occ.add_box(0, 0, 0, 2, 3, 4); occ.add_sphere(10, 0, 0, 1.5)
    solids = [(3, 1), (3, 2)]
    onsphere = [10 - 9 / sqrt(41), 1.5 / sqrt(41), 3 / sqrt(41)]
    wire = occ.add_wire(lines(points(((5, 0, 0), (5, 3, 0), (5, 3, 3), (5, 0, 3)))))
    face = occ.add_plane_surface([wire])
    torus = occ.add_torus(0, 0, 20, 3, 1)
    torus_face = maximum(last, occ.get_entities(2))
    curve = occ.add_bezier(points(((0, 0, 40), (1, 2, 40), (2, 0, 40))))
    corner = occ.add_point(2, 0, 0)
    p = (4, 1, 2)
    for (q, entities, n, tags, distances, coordinates) in (
            (p, solids, 1, [(3, 1)], [2], [2, 1, 2]),
            (p, solids, 2, solids, [2, sqrt(41) - 1.5], [2, 1, 2, onsphere...]),
            # inside or on a solid: distance zero, at the point itself
            ((1, 1, 1), solids, 2, solids, [0, sqrt(83) - 1.5], nothing),
            ((1, 1, 1), [(3, 1)], 1, [(3, 1)], [0], [1, 1, 1]),
            ((2, 1, 2), [(3, 1)], 1, [(3, 1)], [0], [2, 1, 2]),
            # duplicates collapse, n < 1 still gives one, a large n gives all
            (p, [(3, 1), (3, 1), (3, 2)], 2, solids, nothing, nothing),
            (p, solids, 0, [(3, 1)], nothing, nothing),
            (p, solids, -3, [(3, 1)], nothing, nothing),
            (p, solids, 9, solids, nothing, nothing),
            (p, Tuple{Int,Int}[], 1, Tuple{Int,Int}[], Float64[], Float64[]),
            ((3, 0, 1), [(1, 10), (0, corner), (1, 2), (1, 1)], 4, [(0, corner), (1, 1), (1, 10), (1, 2)],
                sqrt.([2, 9, 10, 18]), nothing),
            # wires and shells answer through their members
            ((4, 0.5, 0.5), [(-1, wire)], 1, [(-1, wire)], [sqrt(1.25)], nothing),
            ((4, 0.5, 0.5), [(2, face)], 1, [(2, face)], [1], [5, 0.5, 0.5]),
            (p, [(-2, 1)], 1, [(-2, 1)], [2], [2, 1, 2]),
            ((4, 0, 23), [(2, torus_face)], 1, [(2, torus_face)], [sqrt(10) - 1], [3 + 1 / sqrt(10), 0, 20 + 3 / sqrt(10)]),
            ((1, 0, 40), [(1, curve)], 1, [(1, curve)], [sqrt(0.75)], nothing))
        t, d, x = occ.get_closest_entities(q..., entities, n)
        @test t == tags
        distances === nothing || @test d ≈ distances rtol = 1e-12
        coordinates === nothing || @test x ≈ coordinates rtol = 1e-12
    end
    before = state()
    occ.get_closest_entities(1, 1, 1, vcat((occ.get_entities(d) for d in 0:3)...), 99)
    for (message, args) in (
            ("Unknown OpenCASCADE entity of dimension 3 with tag 99", (0, 0, 0, [(3, 99)])),
            ("Unknown OpenCASCADE entity of dimension 1 with tag 99", (0, 0, 0, [(1, 99)])),
            ("OCC dimension must be in -2:3", (0, 0, 0, [(4, 1)])),
            ("coordinates must be finite", (NaN, 0, 0, [(3, 1)])),
            ("coordinates must be finite", (0, 0, Inf, [(3, 1)])),
            ("n must be an integer", (0, 0, 0, [(3, 1)], 1.5)),
            ("tag must be an integer", (0, 0, 0, [(3, 1.5)])))
        @test_throws message occ.get_closest_entities(args...)
    end
    @test state() == before
end

@testset "get_distance" begin
    fresh()
    occ.add_box(0, 0, 0, 2, 3, 4); occ.add_sphere(10, 0, 0, 1.5)
    p, inside, beside = points(((6, 0, 0), (1, 1, 1), (3, 0, 1)))
    a = occ.add_line(points(((0, 0, 10), (2, 0, 10)))...)
    b = occ.add_line(points(((1, -1, 10), (1, 1, 12)))...)
    c = occ.add_circle(0, 0, 15, 1)
    radius = occ.add_line(points(((0, 0, 20), (1, 0, 20)))...)
    wire = occ.add_wire(lines(points(((0, 0, 30), (2, 0, 30), (2, 2, 30), (0, 2, 30)))))
    for (first, second, expected) in (
            ((0, p), (3, 1), [4, 6, 0, 0, 2, 0, 0]),
            ((3, 1), (0, p), [4, 2, 0, 0, 6, 0, 0]),
            ((0, p), (3, 2), [2.5, 6, 0, 0, 8.5, 0, 0]),
            ((3, 1), (3, 2), [6.5, 2, 0, 0, 8.5, 0, 0]),
            ((0, inside), (3, 1), [0, 1, 1, 1, 1, 1, 1]),
            ((0, beside), (3, 1), [1, 3, 0, 1, 2, 0, 1]),        # in the plane of a face
            ((1, a), (1, b), [sqrt(0.5), 1, 0, 10, 1, -0.5, 10.5]),
            ((1, c), (1, radius), [5]),
            ((-1, wire), (0, p), [sqrt(916), 2, 0, 30, 6, 0, 0]),
            ((3, 1), (3, 1), [0]),
            ((-1, 1), (1, 1), [0]), ((-2, 1), (2, 1), [0]))       # an edge or face of its own
        d = collect(occ.get_distance(first..., second...))
        @test d[eachindex(expected)] ≈ expected atol = 1e-12
    end
    before = state()
    for (message, args) in (("Unknown OpenCASCADE entity of dimension 3 with tag 99", (3, 99, 3, 1)),
                            ("Unknown OpenCASCADE entity of dimension 2 with tag 99", (3, 1, 2, 99)),
                            ("OCC dimension must be in -2:3", (4, 1, 3, 1)),
                            ("tag must be an integer", (3, 1.5, 3, 1)))
        @test_throws message occ.get_distance(args...)
    end
    occ.get_distance(3, 1, 3, 2)
    @test state() == before
end

# The search for a foot on an edge stopped 8.4e-10 short of the edge's end.
@testset "the closest point is the end of an edge" begin
    fresh()
    occ.add_box(0.5, 0.5, 0.5, 1, 1, 1)
    far, beside = points(((3, 3, 3), (3, 1, 1.5)))
    @test occ.get_distance(3, 1, 0, far)[1:4] == (sqrt(6.75), 1.5, 1.5, 1.5)
    # Curve 6 runs along y on xmax and zmax, Surface 2 is the xmax face
    @test all(occ.get_distance(d, t, 0, far)[1] == sqrt(6.75) for (d, t) in ((1, 6), (2, 2)))
    @test occ.get_distance(1, 6, 0, beside)[1:4] == (1.5, 1.5, 1.0, 1.5)
end

# A cut stores its hole in hole direction, which wound it like the outer wire:
# a point above the hole projected into it (0.5 instead of 0.6403).
@testset "distance to a face over its hole, stored $how" for how in (:cut, :ccw, :cw)
    fresh()
    s = if how === :cut
        occ.cut([(2, occ.add_rectangle(0, 0, 0, 4, 3))], [(2, occ.add_rectangle(1, 1, 0, 1.5, 1))])[1][1][2]
    else
        outer, hole = lines.(points.((((0, 0, 0), (4, 0, 0), (4, 3, 0), (0, 3, 0)),
                                      ((1, 1, 0), (2.5, 1, 0), (2.5, 2, 0), (1, 2, 0)))))
        occ.add_plane_surface([occ.add_curve_loop(outer), occ.add_curve_loop(how === :ccw ? hole : -reverse(hole))])
    end
    over, off = points(((1.75, 1.4, 0.5), (3.5, 2.5, 0.5)))
    d = collect(occ.get_distance(0, over, 2, s))
    @test d[[1, 5, 6, 7]] ≈ [sqrt(0.41), 1.75, 1, 0] atol = 1e-12
    _, d, x = occ.get_closest_entities(1.75, 1.4, 0.5, [(2, s)])
    @test [d; x] ≈ [sqrt(0.41), 1.75, 1, 0] atol = 1e-12
    @test occ.get_distance(0, off, 2, s)[1] ≈ 0.5 atol = 1e-12      # over the face itself
end
