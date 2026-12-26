# `model.occ.add_plane_surface`, `add_rectangle`, `add_disk`, `add_surface_filling`
# and `add_trimmed_surface`. Coordinates, bounds and projections are Gmsh
# 4.15.2's, areas are closed forms.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
point(p...) = occ.add_point(p...)
points(P) = [point(p...) for p in P]
closed(p) = [occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p)]
wire(P...) = occ.add_wire(closed(points(P)))
box_corners(x, y, a, z=0) = ((x, y, z), (x + a, y, z), (x + a, y + a, z), (x, y + a, z))
value(d, t, uv...) = A.model.get_value(d, t, Float64[uv...])
bounds(s) = A.model.get_parametrization_bounds(2, s)
curves(s) = last.(A.model.get_boundary([(2, s)], false, false))
mass(d, t) = occ.get_mass(d, t)

@testset "a plane face with a hole" begin
    fresh()
    outer, hole = closed(points(box_corners(0, 0, 4))), closed(points(box_corners(1, 1, 2)))
    w = [occ.add_wire(outer), occ.add_wire(hole)]
    s = occ.add_plane_surface(w)
    @test s == 1 && occ.get_entities(2) == [(2, 1)]
    whole = occ.add_plane_surface(-w[1])           # a wire's sign is ignored
    occ.synchronize()
    @test A.model.get_type(2, s) == "Plane"
    @test curves(s)[1:4] == outer && sort(curves(s)[5:8]) == hole
    # the parameters are the plane's own, about its origin
    @test bounds(s) == ([-2, -2], [2, 2])
    @test [value(2, s, 0, 0), value(2, s, 2, 1)] ≈ [[2, 2, 0], [4, 3, 0]] atol = 1e-12
    @test A.model.get_normal(s, [0.0, 0.0]) == [0, 0, 1]
    @test (mass(2, s), mass(2, whole)) == (12, 16)
    @test [A.model.is_inside(2, s, [x, 2.0, 0.0]) for x in (0.5, 2, 5)] == [1, 0, 0]
    occ.remove([(2, whole)]); occ.synchronize(); A.mesh.generate(2)
    p = reshape(A.mesh.get_nodes(2, s, true)[2], 3, :)
    @test size(p, 2) > 10 && all(maximum(abs.(q[1:2] .- 2)) >= 1 - 1e-9 for q in eachcol(p))
end

# BRepLib_FindSurface puts the origin of the plane at the chord-weighted mean of
# points on each edge, in the wire's stored order: both ends of a line, 4
# parameters of a conic, `degree` per knot span of a spline.
@testset "origin of the plane of $name" for (name, build, origin, tol, bound, area) in (
        ("a quarter disk", () -> begin
                c, a, b = points(((0, 0, 0), (1, 0, 0), (0, 1, 0)))
                occ.add_wire([occ.add_circle_arc(a, c, b), occ.add_line(b, c), occ.add_line(c, a)])
            end, [0.4125981418727756, 0.41259814187277555, 0], 1e-15,
            [-0.4125981418727756, -0.41259814187277566, 0.5874018581272245, 0.5874018581272245], π / 4),
        ("a half disk", () -> begin
                a, m, b = points(((1, 0, 0), (0, 1, 0), (-1, 0, 0)))
                occ.add_wire([occ.add_circle_arc(a, m, b; center=false), occ.add_line(b, a)])
            end, [0, 0.34641016151377546, 0], 1e-15, nothing, π / 2),
        ("a circle", () -> occ.add_wire([occ.add_circle(0.3, 0.2, 0, 1.5)]),
            [0.3, 0.19999999999999996, 0], 1e-15, nothing, 2.25π),
        ("an elliptic sector", () -> begin
                c = point(0, 0, 0); e = occ.add_ellipse(0, 0, 0, 2, 1; angle1=0, angle2=π / 2)
                occ.synchronize()
                a, b = last.(A.model.get_boundary([(1, e)], false, false))
                occ.add_wire([e, occ.add_line(b, c), occ.add_line(c, a)])
            end, [0.8677174913591706, 0.39709309422876893, 0], 1e-15, nothing, π / 2),
        ("a Bezier curve and its chord", () -> begin
                p = points(((0, 5, 0), (0.5, 6, 0), (1, 5, 0)))
                occ.add_wire([occ.add_bezier(p), occ.add_line(p[3], p[1])])
            end, [0.5, 5.146446609406726, 0], 1e-14, nothing, 1 / 3),
        ("a B-spline and its chord", () -> begin
                p = points(((0, 0, 0), (0.3, 0.8, 0), (1, 1, 0), (1.6, 0.6, 0), (2, 0, 0)))
                occ.add_wire([occ.add_bspline(p; degree=2), occ.add_line(p[5], p[1])])
            end, [0.9762099567786504, 0.32670926642006015, 0], 1e-14, nothing, nothing),
        ("a triangle", () -> (closed(points(((0, 0, 0), (1, 0, 0), (0, 1, 0)))); occ.add_curve_loop([-2, -1, -3])),
            [0.35355339059327373, 0.35355339059327373, 0], 0,
            [-0.6464466094067263, -0.35355339059327373, 0.35355339059327395, 0.6464466094067265], 0.5),
        (("a pentagon, listed $order", () -> (closed(points(((-0.2, 0.1, 0.3), (0.7, -0.3, 0.3), (1.3, 0.45, 0.3),
                (0.4, 1.1, 0.3), (-0.35, 0.8, 0.3)))); occ.add_curve_loop(order)), [x, y, 0.3], 0, nothing, nothing)
            for (order, x, y) in (([1, 2, 3, 4, 5], 0.4310070310383568, 0.42004564280631523),
                                  ([3, 2, 1, 5, 4], 0.4310070310383568, 0.4200456428063152),
                                  ([5, 4, 3, 2, 1], 0.4310070310383569, 0.42004564280631523),
                                  ([-3, 4, 5, 1, 2], 0.43100703103835686, 0.4200456428063152)))...)
    fresh()
    s = occ.add_plane_surface([build()]); occ.synchronize()
    @test value(2, s, 0, 0) ≈ origin rtol = 0 atol = tol
    bound === nothing || @test vcat(bounds(s)...) ≈ bound atol = 1e-15
    area === nothing || @test mass(2, s) ≈ area atol = 1e-10
end

@testset "rejected faces change nothing" begin
    fresh()
    p = points(box_corners(0, 0, 1)); e = closed(p)
    square = occ.add_wire(e)
    @test occ.add_plane_surface([square]) == 1
    warped = occ.add_wire([e[1:3]; occ.add_line(p[4], point(0, 0, 1))])
    open = occ.add_wire(e[1:2])
    # a Bezier curve on its own chord encloses nothing
    q = points(((0, 5, 0), (0.5, 5, 0), (1, 5, 0)))
    flat = occ.add_wire([occ.add_bezier(q), occ.add_line(q[3], q[1])])
    state() = (occ.get_entities(), [occ.get_max_tag(d) for d in -2:3])
    before = state()
    for (message, call) in (
            ("at least one curve loop", () -> occ.add_plane_surface(Int[])),
            ("unknown OCC Wire[99]", () -> occ.add_plane_surface([99])),
            ("already exists", () -> occ.add_plane_surface([square]; tag=1)),
            ("Could not create surface", () -> occ.add_plane_surface([warped])),
            ("Could not create surface", () -> occ.add_plane_surface([open])),
            ("Could not create surface", () -> occ.add_plane_surface([flat])),
            ("zero width or height", () -> occ.add_rectangle(0, 0, 0, 0, 1)),
            ("zero width or height", () -> occ.add_rectangle(0, 0, 0, 1, 0)),
            ("must be finite", () -> occ.add_rectangle(0, 0, 0, NaN, 1)),
            ("must be finite", () -> occ.add_rectangle(0, 0, 0, 1, 1; roundedRadius=NaN)),
            # Gmsh 4.15.2 refuses 0.5 on a side of 1 as well.
            ("no straight sides", () -> occ.add_rectangle(0, 0, 0, 1, 2; roundedRadius=0.5)),
            ("no straight sides", () -> occ.add_rectangle(0, 0, 0, -2, 1; roundedRadius=0.6)),
            ("no straight sides", () -> occ.add_rectangle(0, 0, 0, 1, 2; roundedRadius=1e-8)),
            ("already exists", () -> occ.add_rectangle(0, 0, 0, 1, 1; tag=1)),
            ("unknown", () -> occ.add_surface_filling(99999)),
            ("Could not create surface", () -> occ.add_surface_filling(open)),
            ("already exists", () -> occ.add_surface_filling(square; tag=1)),
            ("unknown", () -> occ.add_trimmed_surface(99999)),
            ("unknown", () -> occ.add_trimmed_surface(square, 99999)))
        @test_throws message call()
        @test state() == before
    end
end

@testset "rectangles" begin
    # Corners run from (x, y) by dx, then by dy: one negative side turns the
    # normal to -z. Gmsh: 71 nodes and 112 triangles that follow the normal.
    for (dx, dy, nz, probe) in ((1, 2, 1, [0.6, 0.45, 0.3]), (-1, 2, -1, [0.4, 0.45, 0.3]),
             (1, -2, -1, [1.4, -1.55, 0.3]), (-1, -2, 1, [-0.4, -1.55, 0.3]))
        fresh()
        x, y = 0.5, 0.25
        s = occ.add_rectangle(x, y, 0.3, dx, dy); occ.synchronize()
        @test curves(s) == 1:4
        @test [value(0, k) for k in 1:4] ≈
            [[x, y, 0.3], [x + dx, y, 0.3], [x + dx, y + dy, 0.3], [x, y + dy, 0.3]] atol = 1e-15
        @test A.model.get_normal(s, [0.0, 0.0]) ≈ [0, 0, nz] atol = 1e-15
        @test vcat(bounds(s)...) ≈ [-0.5, -1, 0.5, 1] atol = 1e-15
        @test value(2, s, -0.4, -0.8) ≈ probe atol = 1e-14
        A.option("Mesh.MeshSizeMax", 0.5); A.mesh.generate(2)
        nodes, xyz, _ = A.mesh.get_nodes()
        triangles = only(A.mesh.get_elements(2, s)[3])
        @test (length(nodes), length(triangles)) == (71, 3 * 112)
        p = Dict(n => xyz[3i-2:3i] for (i, n) in enumerate(nodes))
        @test all(sign(cross(p[b] - p[a], p[c] - p[a])[3]) == nz for (a, b, c) in Iterators.partition(triangles, 3))
    end
    fresh()
    s = occ.add_rectangle(-0.3, 0.2, 0.1, 3, 1.5; roundedRadius=0.4); occ.synchronize()
    @test curves(s) == 1:8 && length(occ.get_entities(0)) == 8
    @test [A.model.get_type(1, c) for c in 1:8] == repeat(["Line", "Circle"], 4)
    @test value(2, s, 0, 0) ≈ [1.2, 0.9500000000000001, 0.10000000000000002] atol = 1e-15
    @test vcat(bounds(s)...) ≈ [-1.5, -0.75, 1.5, 0.75] atol = 1e-9
    @test mass(2, s) ≈ 4.5 - (4 - π) * 0.16 rtol = 1e-12
end

@testset "disks" begin
    fresh()
    s = occ.add_disk(1, 2, 0, 4, 2)
    turned = occ.add_disk(0, 0, 5, 3, 1.5; zAxis=[1, 0, 0], xAxis=[0, 1, 0])
    ring = occ.add_plane_surface([occ.add_wire([occ.add_circle(20, 0, 0, r)]) for r in (2, 1)])
    square = occ.add_plane_surface([wire(box_corners(-20, -10, 5)...), occ.add_wire([occ.add_ellipse(-17.5, -7.5, 0, 2, 1)])])
    occ.synchronize()
    @test A.model.get_type(1, only(curves(s))) == "Ellipse"
    @test [A.model.get_normal(t, [0.0, 0.0]) for t in (s, turned, ring)] == [[0, 0, 1], [1, 0, 0], [0, 0, 1]]
    # the plane starts at a mean of points of the ellipse (Gmsh 4.15.2)
    @test vcat(bounds(s)...) ≈ [-4.348612181134002, -2, 3.651387818865998, 2] rtol = 1e-14
    @test vcat(bounds(ring)...) ≈ [-2, -2, 2, 2] atol = 1e-12
    @test value(2, turned, 3, 0) ≈ [0, 0.2614591358505019, 8] rtol = 1e-12
    @test value(2, turned, 0, 1.5) ≈ [0, -1.2385408641494982, 5] rtol = 1e-12
    @test [mass(2, t) for t in (s, turned, ring, square)] ≈ [8π, 4.5π, 3π, 25 - 2π] rtol = 1e-9
    inside(t, x, y) = A.model.is_inside(2, t, [x, y, 0.0]) == 1
    @test [inside(s, x, y) for (x, y) in ((1, 2), (4.9, 2), (5.01, 2), (1, 4.5))] == [true, true, false, false]
    @test [inside(square, x, -7.5) for x in (-19.9, -17, -20.1)] == [true, false, false]
    # each edge's parameters on its face give the edge's points
    for f in (s, turned, ring, square), c in curves(f), x in range(0, 1; length=5)
        lo, hi = only.(A.model.get_parametrization_bounds(1, c))
        t = lo + x * (hi - lo)
        @test A.model.get_value(2, f, A.model.reparametrize_on_surface(1, c, [t], f)) ≈ value(1, c, t) atol = 1e-10
    end
    A.mesh.generate(2)
    p = reshape(A.mesh.get_nodes(2, s, true)[2], 3, :)
    @test size(p, 2) > 4 && all(((x - 1) / 4)^2 + ((y - 2) / 2)^2 <= 1 + 1e-6 for (x, y, _) in eachcol(p))
end

@testset "an affine map of an elliptic face" begin
    fresh()
    s = occ.add_disk(0, 0, 0, 4, 2); occ.synchronize()
    model = A._with_model(identity); c = only(curves(s))
    M.transform_entities!(model, M._affine_dilation((0.0, 0.0, 0.0), (2.0, 3.0, 1.0), "test"), [(2, s)]; caller="test")
    @test [value(1, c, 0), value(1, c, π / 2)] ≈ [[8, 0, 0], [0, 6, 0]] atol = 1e-12
    linear = (1.0, 0.5, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
    shear = M._AffineTransform(linear, (0.0, 0.0, 0.0), NTuple{16,Float64}[], (; linear, loc=(0.0, 0.0, 0.0)))
    @test_throws "not representable" M.transform_entities!(model, shear, [(2, s)]; caller="test")
    @test value(1, c, 0) ≈ [8, 0, 0] rtol = 1e-12
end

# Smooth surfaces through a wire of any number of curves, and through points.
# Areas, middles and node counts are Gmsh 4.15.2's.
@testset "surface filling by a plate" begin
    quad() = (p = points(((0, 0, 0), (1, 0, 0), (1, 1, 0.3), (0, 1, 0), (0.5, -0.3, 0.2)));
        [occ.add_spline(p[[1, 5, 2]]), occ.add_line(p[2], p[3]), occ.add_line(p[3], p[4]), occ.add_line(p[4], p[1])])
    tri() = (p = points(((0, 0, 0), (1, 0, 0), (0, 1, 0), (0.6, 0.7, 0.4), (-0.2, 0.5, 0.1)));
        [occ.add_line(p[1], p[2]), occ.add_spline(p[[2, 4, 3]]), occ.add_spline(p[[3, 5, 1]])])
    penta() = (p = points([(cospi(2i / 5), sinpi(2i / 5), 0.2 * (-1)^i + 0.05i) for i in 0:4]);
        [occ.add_line(p[i], p[mod1(i + 1, 5)]) for i in 1:5])
    for (sides, inner, degree, area, nodes) in ((quad, (), 2, 1.2537368, 88), (tri, (), 2, 0.95222, 75),
            (penta, (), 3, 2.4706374, 0), (quad, ((0.5, 0.4, 0.35),), 3, 1.3952641, 0),
            (quad, ((0.5, 0.4, 0.35), (0.3, 0.7, -0.1)), 2, 1.4329875, 0))
        fresh()
        through = points(inner)
        s = occ.add_surface_filling(occ.add_curve_loop(sides()); points=through, degree)
        occ.synchronize()
        @test A.model.get_type(2, s) == "BSpline surface"
        @test mass(2, s) ≈ area rtol = 1.2e-4
        # it holds its border and the points, and follows the direction of the loop
        @test all(p -> A.model.get_closest_point(2, s, collect(Float64, p))[1] ≈ collect(p), inner) ||
            maximum(p -> norm(A.model.get_closest_point(2, s, collect(Float64, p))[1] .- p), inner) < 1e-4
        @test A.model.get_normal(s, [0., 0.])[3] > 0.5
        nodes == 0 && continue
        A.option("Mesh.MeshSizeMax", 0.15)
        A.mesh.generate(2)
        @test length(A.mesh.get_nodes()[1]) == nodes
    end
    fresh()
    w = occ.add_curve_loop(quad())
    @test_throws "degree" occ.add_surface_filling(w; degree=1)
    @test_throws "unknown OCC Point[99]" occ.add_surface_filling(w; points=[99])
    @test mass(2, occ.add_surface_filling(w; points=[2])) ≈ 1.2525182 rtol = 1e-4    # a corner of the wire
    p = points(((0, 0, 0), (1, 1, 0.3), (0, 1, 0), (1, 0, 0)))
    @test_throws "meets itself" occ.add_surface_filling(occ.add_wire([occ.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4]))
end

@testset "surface filling" begin
    fresh()
    flat = occ.add_surface_filling(wire(box_corners(-1, -1, 2)...))
    tilted = occ.add_surface_filling(wire((1, 1, 0), (-1, 1, 2), (-1, -1, 2), (1, -1, 0)))
    # two half circles and two lines bound the wall of a half cylinder
    a, b, c, d, low, high = points(((1, 0, 0), (-1, 0, 0), (1, 0, 1), (-1, 0, 1), (0, 0, 0), (0, 0, 1)))
    w = occ.add_wire([occ.add_circle_arc(a, low, b), occ.add_line(b, d), occ.add_circle_arc(c, high, d), occ.add_line(c, a)])
    wall, spline = occ.add_surface_filling(w), occ.add_bspline_filling(w; tag=990)
    @test spline == 990
    @test [mass(2, s) for s in (flat, tilted)] ≈ [4, 4sqrt(2)] atol = 1e-12
    @test mass(2, spline) ≈ π atol = 1e-8
    @test mass(2, wall) ≈ 4.95275 rtol = 5e-3                  # over the plane of the lines, as in Gmsh
    @test collect(occ.get_bounding_box(2, flat)) ≈ [-1, -1, 0, 1, 1, 0] atol = 1e-9
    @test collect(occ.get_bounding_box(2, wall))[[1, 3, 4, 6]] ≈ [-1, 0, 1, 1] atol = 1e-6
end

@testset "B-spline filling preserves the side opposite an unclamped edge" begin
    fresh()
    a, b, c, d = points(box_corners(0, 0, 1))
    bottom = occ.add_bspline([a, point(0.5, 0, 0), b, b];
        degree=2, knots=[0., 1., 2.], multiplicities=[3, 2, 2])
    w = occ.add_wire([bottom, occ.add_line(b, c), occ.add_line(c, d), occ.add_line(d, a)])
    s = occ.add_bspline_filling(w)
    occ.synchronize()
    @test bounds(s) == ([0., 0.], [1., 1.])
    @test value(2, s, 1, 1) ≈ [1., 1., 0.] atol = 1e-14
    @test value(2, s, 0.5, 1) ≈ [0.5, 1., 0.] atol = 1e-14
    @test mass(2, s) ≈ 1.0 atol = 1e-12
end

# The three styles of OpenCASCADE's patches. Values, areas and node counts are Gmsh 4.15.2's.
@testset "B-spline and Bezier fillings" begin
    corners = ((0, 0, 0), (1, 0, 0.3), (1.2, 1, 0), (0, 1, 0.5))
    inner = (((0.3, -0.2, 0.4), (0.7, 0.1, -0.3)), ((1.3, 0.4, 0.5),), ((0.6, 1.3, 0.2),), ((-0.2, 0.5, 0.6),))
    value2(s, u, v) = A.model.get_value(2, s, [u, v])
    for (style, middle, area) in (("", (0.55, 0.5265625, 0.271875), 1.543942), ("Curved", (0.55, 0.5265625, 0.271875), 1.543942),
            ("Stretch", (0.55, 0.53125, 0.325), 1.569934), ("Coons", (0.55, 0.53125, 0.325), 1.587948)), first in 1:2
        fresh()
        p = points(corners)
        # A first curve against the wire turns the face over and keeps its own direction.
        sides = [[p[i]; points(inner[i]); p[mod1(i+1, 4)]] for i in 1:4]
        first == 2 && reverse!(sides[1])
        s = occ.add_bezier_filling(occ.add_curve_loop([occ.add_bezier(c) for c in sides]); type=style)
        occ.synchronize()
        @test A.model.get_type(2, s) == "Bezier surface"
        @test value2(s, 0.5, 0.5) ≈ collect(middle) atol = 1e-14
        @test mass(2, s) ≈ area rtol = 3e-6
        @test (A.model.get_normal(s, [0.5, 0.5])[3] > 0) == (first == 1)
    end
    # Opposite sides of other degrees and knots, and a side that is an arc.
    fresh()
    p = points(corners)
    m = points(((0.2, -0.2, 0.4), (0.5, 0.1, -0.1), (0.8, 0.1, -0.3), (1.3, 0.4, 0.5), (0.6, 1.3, 0.2)))
    w = occ.add_wire([occ.add_spline([p[1]; m[1:3]; p[2]]), occ.add_bspline([p[2], m[4], p[3]]),
        occ.add_spline([p[3], m[5], p[4]]), occ.add_line(p[4], p[1])])
    s = occ.add_bspline_filling(w)
    occ.synchronize()
    @test A.model.get_type(2, s) == "BSpline surface"
    @test A.model.get_parametrization_bounds(2, s)[2] ≈ [2.14650935, sqrt(1.25)] atol = 1e-6
    @test mass(2, s) ≈ 1.9551745 rtol = 2e-5
    # Three curves close in a point, where a curve without length joins them.
    for (style, area) in (("", 0.918692689), ("Stretch", 0.920155705))
        fresh()
        p = points(((0, 0, 0), (1, 0, 0.3), (0.2, 1, 0.1)))
        m = points(((0.3, -0.3, 0.4), (0.9, 0.6, 0.5), (-0.1, 0.5, -0.3)))
        s = occ.add_bezier_filling(occ.add_wire([occ.add_bezier([p[i], m[i], p[mod1(i+1, 3)]]) for i in 1:3]); type=style)
        occ.synchronize()
        @test A.model.get_boundary([(2, s)], false) == [(1, 4), (1, 1), (1, 2), (1, 3)]
        @test mass(2, s) ≈ area rtol = 1e-7
        A.option("Mesh.MeshSizeMax", 0.3)
        A.mesh.generate(2)
        @test length(A.mesh.get_nodes(2, s)[1]) == (style == "" ? 32 : 30)
    end
    fresh()
    p = points(corners)
    lines = occ.add_wire([occ.add_line(p[i], p[mod1(i+1, 4)]) for i in 1:4])
    two = occ.add_wire([occ.add_line(p[1], p[2])])
    @test_throws "must be Bezier curves" occ.add_bezier_filling(lines)
    @test_throws "at least four control points" occ.add_bspline_filling(lines; type="Coons")
    @test_throws "between 2 and 4" occ.add_bspline_filling(two)
    @test_throws "unknown OCC Wire" occ.add_bezier_filling(99)
    @test occ.add_bspline_filling(lines; tag=7) == 7
    @test_throws "already exists" occ.add_bspline_filling(lines; tag=7)
end

@testset "faces trimmed from a plane or a cylinder" begin
    fresh()
    w = wire((2, 0, 0), (2, 3, 0), (0, 3, 0), (0, 0, 0))
    plane = occ.add_trimmed_surface(w)               # no support: the wire's own plane
    @test [mass(2, plane), mass(2, occ.add_trimmed_surface(w, plane))] ≈ [6, 6] atol = 1e-9
    occ.add_cylinder(0, 0, 0, 0, 0, 4, 1)
    wall = only(t for (_, t) in occ.get_entities(2) if mass(2, t) > 20)
    a, b, c, d, low, high = points(((1, 0, 2), (-1, 0, 2), (1, 0, 3), (-1, 0, 3), (0, 0, 2), (0, 0, 3)))
    strip = occ.add_trimmed_surface(occ.add_wire([occ.add_circle_arc(a, low, b), occ.add_line(b, d),
        occ.add_circle_arc(c, high, d), occ.add_line(c, a)]), wall)
    @test mass(2, strip) ≈ π atol = 1e-6
    @test collect(occ.get_center_of_mass(2, strip)) ≈ [0, -2 / π, 2.5] atol = 1e-6
    @test collect(occ.get_bounding_box(2, strip)) ≈ [-1, -1, 2, 1, 0, 3] atol = 1e-4
    # Chords leave the cylinder; their projections have a mean height equal
    # to that of their ends, so the area is ∑ Δθ·z̄.
    triangle = occ.add_trimmed_surface(wire((1, 0, 1), (0, 1, 2), (sqrt(0.5), sqrt(0.5), 0.5)), wall)
    @test mass(2, triangle) ≈ π / 4 atol = 1e-6
end

# The lifted edge was fitted to 1e-10 whatever its size: 1e-4 of a body of 1e-6.
@testset "the edge of a trimmed torus of any size" begin
    lengths = map((1.0, 2.0^-20, 2.0^10)) do s
        fresh()
        occ.add_torus(0, 0, 0, 2s, s / 2); occ.synchronize()
        w = occ.add_wire([occ.add_ellipse(2, 0.3, 0, 0.7, 0.4)])
        f = occ.add_trimmed_surface(w, 1; wire_3d=false); occ.synchronize()
        occ.get_mass(1, only(curves(f))) / s
    end
    @test all(isapprox(lengths[1]; rtol=1e-10), lengths)
end

# Gmsh takes the box of the face's pcurves for its parametrization bounds and
# projects onto that box, padded by 1e-8 of its width. The flat cubic patch
# has x = 3u, y = 3v, so each box is the wire's own box over 3.
@testset "faces trimmed from a B-spline patch" begin
    grid() = points([(i, j, 0) for j in 0:3 for i in 0:3])
    trimmed(corners) = occ.add_bspline_surface(grid(), 4; wire_tags=[wire(corners...)], wire_3d=true)
    tilted = let (s, c) = sincosd(30)
        [(1.6 + c * x - s * y, 1.4 + s * x + c * y, 0) for (x, y) in ((-0.5, -0.5), (-0.5, 0.5), (0.5, 0.5), (0.5, -0.5))]
    end
    for (corners, bound, queries) in (
            (((1, 1, 0), (1, 2, 0), (2, 2, 0), (2, 1, 0)), [1 / 3, 1 / 3, 2 / 3, 2 / 3], (
                ((1.8, 1.5, 0.7), (1.8, 1.5), (0.6, 0.5)),
                ((4.0, 1.5, 1.5), (2.00000001, 1.5), (0.66666667, 0.5)),
                ((1.8444150891285809, 2.331491579260158, -0.4), (1.844415089128581, 2.00000001), (0.614805029709527, 0.66666667)),
                ((0.5, 0.5, 1.0), (0.99999999, 0.99999999), (0.33333333, 0.33333333)),
                ((3.0, 3.0, -0.5), (2.00000001, 2.00000001), (0.66666667, 0.66666667)))),
            (((0.3, 1.7, 0), (0.3, 2.9, 0), (1.1, 2.9, 0), (1.1, 1.7, 0)), [0.1, 17 / 30, 11 / 30, 29 / 30], (
                ((1.06, 2.3, 0.7), (1.06, 2.3), (0.35333333333333333, 0.7666666666666666)),
                ((-2.0716385975338607, 1.1519497029047308, 1.5), (0.2999999919999996, 1.6999999879999996),
                    (0.09999999733333322, 0.5666666626666665)))),
            (tilted, [0.3056624327025936, 0.23899576603592682, 0.7610042339640732, 0.6943375672974064], (
                ((2.02, 1.4, 0.7), (2.02, 1.4), (0.6733333333333333, 0.4666666666666666)),
                ((5.1, 1.4, 1.5), (2.2830127155524735, 1.4), (0.7610042385174912, 0.4666666666666666)),
                ((0.016080810142133917, 2.9839191898578665, 0.2), (0.9169872844475273, 2.083012715552473),
                    (0.30566242814917577, 0.6943375718508243)),
                ((2.49095454429505, 0.5090454557049499, -0.4), (2.2830127155524735, 0.7169872844475267),
                    (0.7610042385174912, 0.2389957614825089)))))
        fresh()
        s = trimmed(corners); occ.synchronize()
        @test vcat(bounds(s)...) ≈ bound atol = 1e-12
        for (query, (x, y), uv) in queries
            foot, parameters = A.model.get_closest_point(2, s, collect(query))
            @test foot ≈ [x, y, 0] atol = 1e-9
            @test collect(parameters) ≈ collect(uv) atol = 1e-9
            @test A.model.get_parametrization(2, s, collect(query)) ≈ collect(uv) atol = 1e-9
        end
    end
    # the last one meshes within its box
    A.mesh.set_size(A.model.get_entities(0), 0.1); A.mesh.generate(2)
    uv = reshape(A.mesh.get_nodes(2, 1, true, true)[3], 2, :)
    lo, hi = bounds(1)
    @test size(uv, 2) > 100 && all(lo .- 1e-8 .<= uv .<= hi .+ 1e-8)
    # without a wire the face keeps the knot domain
    fresh()
    s = occ.add_bspline_surface(grid(), 4); occ.synchronize()
    @test bounds(s) == ([0, 0], [1, 1])
    @test first(A.model.get_closest_point(2, s, [0.5, 0.5, 1.0])) ≈ [0.5, 0.5, 0] atol = 1e-12
    # Booleans work on the stored box; areas are Gmsh's
    for (operation, areas) in ((occ.cut, [0.4]), (occ.intersect, [0.6]), (occ.fragment, [0.5, 0.5, 10]))
        fresh()
        s = trimmed(((1, 1, 0), (1, 2, 0), (2, 2, 0), (2, 1, 0)))
        tool = if operation === occ.fragment
            r = occ.add_rectangle(1.5, -1, -1, 2, 5)
            occ.rotate([(2, r)], 1.5, 0, 0, 0, 1, 0, π / 2); occ.translate([(2, r)], 1, 0, 0); (2, r)
        else
            (3, occ.add_box(1.4, 0.5, -1, 2, 2, 2))
        end
        operation([(2, s)], [tool]); occ.synchronize()
        @test sort!([mass(2, t) for (_, t) in A.model.get_entities(2)]) ≈ areas atol = 1e-9
        operation === occ.cut && continue
        A.option("Mesh.MeshSizeMax", 0.25); A.mesh.generate(2)
        @test all(!isempty(A.mesh.get_elements(2, t)[2]) for (_, t) in A.model.get_entities(2))
    end
end

# Lifted onto the support, a trim edge's pcurve stays within 1e-7 of the edge's
# size from the edge, or from its projection where the edge leaves the
# surface. A 17-sample fit was 5.7e-3 off on a tilted circle of a sphere.
@testset "pcurves of $name" for (name, support, trim, area) in (
        ("an ellipse on a cylinder", :cylinder, :ellipse, 0.35π + 0.5),
        ("an ellipse on a B-spline patch", :patch, :ellipse, 0.35π + 0.5),
        ("a spline beside a cylinder", :cylinder, :spline, nothing),
        ("a spline beside a B-spline patch", :patch, :spline, nothing),
        ("a tilted circle on a sphere", :sphere, :circle, 0.4π))
    fresh()
    ends(c) = (occ.synchronize(); last.(A.model.get_boundary([(1, c)], false, false)))
    base = if support === :patch
        w = sqrt(0.5)
        occ.add_bspline_surface(points([(x, y, z) for z in (0, 2) for (x, y) in ((1, 0), (1, 1), (0, 1))]), 3;
            degree_u=2, degree_v=1, weights=[1, w, 1, 1, w, 1], knots_u=[0.0, 1.0], multiplicities_u=[3, 3],
            knots_v=[0.0, 1.0], multiplicities_v=[2, 2])
    else
        support === :sphere ? occ.add_sphere(0, 0, 0, 1) : occ.add_cylinder(0, 0, 0, 0, 0, 2, 1)
        1
    end
    # `source` is the curve that leaves the surface
    source = nothing
    w = if trim === :circle
        n = [0, sin(π / 3), cos(π / 3)]
        occ.add_wire([occ.add_circle(0.8n..., 0.6; zAxis=n, xAxis=[1, 0, 0])])
    elseif trim === :ellipse         # where the plane z = 1 + x/2 meets the cylinder
        e = occ.add_ellipse(0, 0, 1, sqrt(1.25), 1; angle1=0, angle2=π / 2, zAxis=[-0.5, 0, 1], xAxis=[1, 0, 0.5])
        c = occ.add_circle(0, 0, 0.3, 1; angle1=0, angle2=π / 2)
        (e0, e1), (c0, c1) = ends(e), ends(c)
        occ.add_wire([e, occ.add_line(e1, c1), c, occ.add_line(c0, e0)])
    else
        θ = [0.1 + 1.3k / 6 for k in 0:6]
        p = points([(cos(t), sin(t), 1.2 + 0.3sin(3t)) for t in θ])
        source = occ.add_spline(p); c = occ.add_circle(0, 0, 0.3, 1; angle1=θ[1], angle2=θ[end])
        c0, c1 = ends(c)
        occ.add_wire([source, occ.add_line(p[end], c1), c, occ.add_line(c0, p[1])])
    end
    s = occ.add_trimmed_surface(w, base; wire_3d=true); occ.synchronize()
    area === nothing || @test mass(2, s) ≈ area rtol = 1e-7
    model = A._with_model(identity)
    for c in curves(s)
        lo, hi = only.(A.model.get_parametrization_bounds(1, c))
        b = collect(A.model.get_bounding_box(1, c))
        # the lifted spline keeps the parameters of the one it came from
        lifted = source !== nothing && A.model.get_parametrization_bounds(1, source) == ([lo], [hi])
        @test maximum(range(lo, hi; length=201)) do t
            target = lifted ? collect(M._occ_surface_closest(model.surface_geometry[base], Tuple(value(1, source, t)), 1.0)[3]) : value(1, c, t)
            norm(value(2, s, M._occ_pcurve_d0(model.surface_geometry[s].pcurves[c].fwd, t)...) - target)
        end <= 1e-7 * norm(b[4:6] - b[1:3])
    end
    if trim !== :ellipse
        A.option("Mesh.MeshSizeMax", 0.2); A.mesh.generate(2)
        @test length(A.mesh.get_nodes(2, s, true)[1]) > 20
    end
end
