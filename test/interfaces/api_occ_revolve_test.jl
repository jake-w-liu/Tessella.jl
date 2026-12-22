# `model.occ.revolve`: tags, output lists, types, measures and orientation of
# solids and faces of revolution, against Gmsh 4.15.2 (`BRepPrimAPI_MakeRevol`).
# Profiles lie in the xz plane and turn about the z axis unless said otherwise.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
point(r, h) = occ.add_point(r, 0, h)
points(P) = [point(p...) for p in P]
line(p, q) = occ.add_line(point(p...), point(q...))
arc(a, c, b) = occ.add_circle_arc(point(a...), point(c...), point(b...))
spline(P...) = occ.add_spline(points(P))
face(c...) = occ.add_plane_surface([occ.add_curve_loop([c...])])
function polygon(P...)
    p = points(P)
    return face((occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p))...)
end
rectangle(r0, r1, h0, h1) = polygon((r0, h0), (r1, h0), (r1, h1), (r0, h1))
disk(r) = occ.add_disk(r, 0, 0, 1, 1; zAxis=[0, 1, 0])
turn(d, t, angle=2π; o...) = (out = occ.revolve([(d, t)], 0, 0, 0, 0, 0, 1, angle; o...); occ.synchronize(); out)
counts() = [length(A.model.get_entities(d)) for d in 0:3]
types(d) = [A.model.get_type(d, t) for (_, t) in A.model.get_entities(d)]
value(d, t, uv...) = A.model.get_value(d, t, Float64[uv...])
mass(d, t) = occ.get_mass(d, t)
center(d, t) = collect(occ.get_center_of_mass(d, t))
bounds(d, t) = A.model.get_parametrization_bounds(d, t)
boundary(d, t) = A.model.get_boundary([(d, t)], false, true)

@testset "points and output order" begin
    fresh()
    p = point(3, 1)
    @test turn(0, p) == [(0, p), (1, 1)]           # closed: the point is its own top
    @test boundary(1, 1) == [(0, p), (0, p)]
    @test mass(1, 1) ≈ 6π rtol = 1e-12
    @test center(1, 1) ≈ [0, 0, 1] rtol = 1e-12
    @test turn(0, p, π / 2) == [(0, 2), (1, 2)]
    @test value(0, 2) ≈ [0, 3, 1] atol = 1e-14
    @test boundary(1, 2) == [(0, p), (0, 2)]
    # turning back about the opposite axis is the same turn
    for (k, angle) in ((1, 2π), (2, π / 2))
        out = occ.revolve([(0, p)], 0, 0, 0, 0, 0, -1, -angle); occ.synchronize()
        @test all(value(1, out[2][2], t) ≈ value(1, k, t) for t in (0, 0.3angle, angle))
    end
    # any axis: a parallel one, and the x axis
    for (a, b, axis, area) in (((2, 2, 0), (2, 2, 4), (1, 2, 0, 0, 0, 1), 8π), ((0, 3, 0), (2, 3, 0), (0, 0, 0, 1, 0, 0), 12π))
        out = occ.revolve([(1, occ.add_line(occ.add_point(a...), occ.add_point(b...)))], axis..., 2π)
        @test mass(out[2]...) ≈ area rtol = 1e-12
    end
    # by dimension, then in input order: top, body, laterals
    fresh()
    f, q, l = rectangle(1, 2, 0, 1), point(3, 0), line((4, 0), (4, 1))
    out = occ.revolve([(2, f), (0, q), (1, l)], 0, 0, 0, 0, 0, 1, 2π)
    @test first.(out) == [0, 1, 1, 2, 1, 1, 2, 3, 2, 2, 2, 2]
    @test out[[1, 3, 7]] == [(0, q), (1, l), (2, f)]
end

# Each dimension is its own compound: the arc of a point and the lateral arc
# of a line through it are two curves.
@testset "a point and the line through it, by $angle" for (angle, expected, n, ends) in (
        (π / 2, [(0, 3), (1, 2), (1, 5), (2, 1), (1, 3), (1, 4)], [5, 5, 1, 0], [(1, 3), (1, 4), (2, 5), (4, 5)]),
        (2π, [(0, 1), (1, 2), (1, 1), (2, 1), (1, 3), (1, 4)], [2, 4, 1, 0], [(1, 1), (1, 1), (2, 2)]))
    fresh()
    p, q = points(((1, 0), (2, 0)))
    @test occ.revolve([(0, p), (1, occ.add_line(p, q))], 0, 0, 0, 0, 0, 1, angle) == expected
    occ.synchronize()
    @test counts() == n
    @test [mass(1, t) for t in 2:4] ≈ [1, 1, 2] .* angle rtol = 1e-12
    @test mass(2, 1) ≈ 1.5angle rtol = 1e-12
    @test [Tuple(last.(boundary(1, t))) for t in 2:length(ends)+1] == ends
end

# An end on the axis sweeps a degenerate edge ("Unknown"), listed among the
# laterals in vertex order; a plane face has none.
@testset "the line $p-$q by $angle" for (p, q, angle, expected, curves, area) in (
        ((2, 0), (2, 3), 2π, [(1, 1), (2, 1), (1, 2), (1, 3)], "Line Circle Circle", 12π),
        ((2, 0), (2, 3), π / 2, [(1, 4), (2, 1), (1, 2), (1, 3)], "Line Circle Circle Line", 3π),
        ((1, 0), (3, 2), 2π, [(1, 1), (2, 1), (1, 2), (1, 3)], "Line Circle Circle", 4π * sqrt(8)),
        ((3, 2), (1, 0), 2π, [(1, 1), (2, 1), (1, 2), (1, 3)], "Line Circle Circle", 4π * sqrt(8)),
        ((1, 0), (4, 0), 2π, [(1, 1), (2, 1), (1, 2), (1, 3)], "Line Circle Circle", 15π),
        ((1, 0), (4, 0), π / 2, [(1, 4), (2, 1), (1, 2), (1, 3)], "Line Circle Circle Line", 15π / 4),
        ((0, 1), (1, 0), 2π, [(1, 1), (2, 1), (1, 2), (1, 3)], "Line Unknown Circle", sqrt(2) * π),
        ((0, 1), (1, 0), π / 3, [(1, 4), (2, 1), (1, 2), (1, 3)], "Line Unknown Circle Line", sqrt(2) * π / 6),
        ((1, 0), (0, 1), 2π, [(1, 1), (2, 1), (1, 2), (1, 3)], "Line Circle Unknown", sqrt(2) * π),
        ((1, 0), (0, 1), π / 3, [(1, 4), (2, 1), (1, 2), (1, 3)], "Line Circle Unknown Line", sqrt(2) * π / 6),
        ((0, 2), (1, 1), 2π, [(1, 1), (2, 1), (1, 2), (1, 3)], "Line Unknown Circle", sqrt(2) * π),
        ((0, 0), (1, 0), 2π, [(1, 1), (2, 1), (1, 2)], "Line Circle", π),
        ((0, 0), (1, 0), π / 3, [(1, 3), (2, 1), (1, 2)], "Line Circle Line", π / 6),
        ((1, 0), (0, 0), 2π, [(1, 1), (2, 1), (1, 2)], "Line Circle", π),
        ((1, 0), (0, 0), π / 3, [(1, 3), (2, 1), (1, 2)], "Line Circle Line", π / 6))
    fresh()
    @test turn(1, line(p, q), angle) == expected
    @test types(1) == split(curves)
    @test types(2) == [p[2] == q[2] ? "Plane" : p[1] == q[1] ? "Cylinder" : "Cone"]
    @test mass(2, 1) ≈ area rtol = 1e-12
    # the profile's parameters on the face give its points
    for t in (0, 0.3hypot((p .- q)...))
        @test A.model.get_value(2, 1, A.model.reparametrize_on_surface(1, 1, Float64[t], 1)) ≈ value(1, 1, t) atol = 1e-12
    end
end

@testset "a cone and a disk sharing the apex" begin
    fresh()
    apex, a, b = points(((0, 1), (1, 0), (2, 1)))
    @test occ.revolve([(1, occ.add_line(apex, a)), (1, occ.add_line(apex, b))], 0, 0, 0, 0, 0, 1, 2π) ==
        [(1, 1), (2, 1), (1, 3), (1, 4), (1, 2), (2, 2), (1, 3), (1, 5)]
    occ.synchronize()
    @test types(1) == ["Line", "Line", "Unknown", "Circle", "Circle"]
end

# Two arcs between (0,0) and (0,1) bulging to the same side or to both.
function crescent(c2)
    b, t, c, d = points(((0, 0), (0, 1), (-0.3, 0.5), (c2, 0.5)))
    return face(occ.add_circle_arc(b, c, t), occ.add_circle_arc(t, d, b))
end
function half_disk(r)
    c, b, m, t = points(((0, 0), (0, -1), (r, 0), (0, 1)))
    return face(occ.add_circle_arc(b, c, m), occ.add_circle_arc(m, c, t), occ.add_line(t, b))
end
function quarter_disk(x=0; clockwise=false)
    c, b, t = points(((x, 0), (x + 1, 0), (x, 1)))
    return clockwise ? face(occ.add_line(b, c), occ.add_line(c, t), occ.add_circle_arc(t, c, b)) :
           face(occ.add_circle_arc(b, c, t), occ.add_line(t, c), occ.add_line(c, b))
end

@testset "solid of $name" for (name, build, volume, h, full_types) in (
        ("a rectangle on the axis", () -> rectangle(0, 2, 0, 5), 20π, 2.5, "Plane Plane Cylinder Plane"),
        ("a rectangle off the axis", () -> rectangle(1, 2, 0, 1), 3π, 0.5, "Plane Plane Cylinder Plane Cylinder"),
        ("a triangle on the axis", () -> polygon((0, 0), (3, 0), (0, 4)), 12π, 1, "Plane Plane Cone"),
        ("a triangle left of the axis", () -> polygon((0, 0), (-1, 0.5), (0, 1)), π / 3, 0.5, "Plane Cone Cone"),
        ("a square on its corner", () -> polygon((0, 0.5), (0.5, 0), (1, 0.5), (0.5, 1)), π / 2, 0.5, "Plane Cone Cone Cone Cone"),
        ("a crescent", () -> crescent(-0.6), 0.0890690072650066, 0.5, nothing),
        ("a half disk", () -> half_disk(1), 4π / 3, 0, "Plane Sphere Sphere"),
        ("a half disk left of the axis", () -> half_disk(-1), 4π / 3, 0, "Plane Sphere Sphere"),
        ("a quarter disk", quarter_disk, 2π / 3, 3 / 8, "Plane Sphere Plane"),
        # the end copy of an arc kept the source's own record
        ("a quarter disk off the axis", () -> quarter_disk(2), 4 * 2.99099987587064, nothing, "Plane Torus Cylinder Plane"),
        ("an elliptic disk", () -> occ.add_disk(1, 0, 0, 0.5, 0.3; zAxis=[0, 1, 0], xAxis=[1, 0, 0]), 0.3π^2, 0,
            "Plane Surface of Revolution"),
        ("a disk", () -> disk(5), 10π^2, 0, "Plane Surface of Revolution"),
        ("a circle's face", () -> face(occ.add_circle(5, 0, 0, 1; zAxis=[0, 1, 0])), 10π^2, 0, "Plane Torus"))
    for angle in (2π, π / 2)
        fresh()
        s = build(); out = turn(2, s, angle)
        full = angle == 2π
        @test out[2] == (3, 1) && allunique(out) && (out[1] == (2, s)) == full
        @test counts()[3:4] == [length(out) - full, 1]
        @test mass(3, 1) ≈ volume * angle / 2π rtol = 1e-10
        c = center(3, 1)
        h === nothing || @test c[3] ≈ h atol = 1e-9
        full && @test c[1:2] ≈ [0, 0] atol = 1e-9
        full && full_types !== nothing && @test join(types(2), ' ') == full_types
        if !full
            @test c[1] ≈ c[2] rtol = 1e-9
            @test types(2)[[1, end]] == ["Plane", "Plane"]
            cap = out[1][2]
            @test mass(2, cap) ≈ mass(2, s) atol = 1e-9
            @test center(2, cap)[1] ≈ 0 atol = 1e-9
        end
    end
end

@testset "volumes, centroids and boxes of sectors" begin
    for (r0, r1, H, box) in ((0, 2, 5, [0, 0, 0, 2, 2, 5]), (1, 2, 1, [0, 0, 0, 2, 2, 1]))
        fresh()
        turn(2, rectangle(r0, r1, 0, H), π / 2)
        # ∫r²dr·∫cosθdθ over the area moment
        x = (r1^3 - r0^3) / 3 / ((r1^2 - r0^2) / 2 * π / 2)
        @test center(3, 1) ≈ [x, x, H / 2] atol = 1e-12
        @test collect(occ.get_bounding_box(3, 1)) ≈ box atol = 1e-9
        fresh()
        turn(2, rectangle(r0, r1, 0, H))
        @test collect(occ.get_bounding_box(3, 1)) ≈ [-2, -2, 0, 2, 2, H]
    end
    # The volume guard held a cube of the profile's size against 1e-7.
    for s in (1e-3, 1e-6)
        for (build, angle, volume, x) in ((() -> rectangle(s, 2s, 0, s), 2π, 3π, 0),
                (() -> rectangle(s, 2s, 0, s), π / 2, 3π / 4, 0.9902974236829045),
                (() -> polygon((0, 0), (s, s / 2), (0, s)), 2π, π / 3, 0))
            fresh()
            turn(2, build(), angle)
            @test mass(3, 1) ≈ volume * s^3 rtol = 1e-12
            @test center(3, 1) ≈ [x, x, 0.5] .* s atol = 1e-12s
        end
    end
    # A needle's centroid is w/3 from the axis: refused within Precision::Confusion.
    fresh()
    turn(2, polygon((0, 0), (1e-6, 0.5), (0, 1)))
    @test mass(3, 1) ≈ π / 3 * 1e-12 rtol = 1e-12
end

# prevfloat(2π) built a partial turn with doubled faces, nextfloat was refused.
@testset "a full turn within Precision::Angular: $angle" for angle in (prevfloat(2π), 2π - 1e-13, nextfloat(2π), 25 * (2π / 25))
    fresh()
    turn(2, rectangle(1, 2, 0, 1), angle; numElements=[4], recombine=2)      # recombine is an int
    @test counts() == [4, 8, 5, 1]
    @test mass(3, 1) ≈ 3π rtol = 1e-12
end

@testset "an input listed twice is swept once" begin
    fresh()
    f = rectangle(1, 2, 0, 1)
    out = occ.revolve([(2, f), (2, f)], 0, 0, 0, 0, 0, 1, π / 2); occ.synchronize()
    @test out[1:6] == out[7:12] && counts() == [8, 12, 6, 1]
    @test mass(3, 1) ≈ 3π / 4 rtol = 1e-13
end

# A closed profile through a full turn has two seams: one curve with two
# traces on the parameter rectangle. Gmsh lists its parallel twice.
@testset "seams of a revolved $name" for (name, build, area, n) in (
        ("circle", () -> occ.add_circle(2, 0, 0, 0.5; zAxis=[0, 1, 0]), 4π^2, 1),
        ("closed spline", () -> (p = points(((2.5, 0), (2, 0.5), (1.5, 0), (2, -0.5))); occ.add_spline([p; p[1]])), nothing, 4))
    fresh()
    @test turn(1, build()) == [(1, 1), (2, 1), (1, 2), (1, 2)]
    @test counts() == [n, 2, 1, 0]
    area === nothing || @test mass(2, 1) ≈ area rtol = 1e-8
    lo, hi = bounds(2, 1)
    for (axis, edge) in ((1, 1), (2, 2))
        uv = [A.model.reparametrize_on_surface(1, edge, [0.1], 1, side) for side in (1, 0)]
        @test getindex.(uv, axis) ≈ (axis == 1 ? [hi[1], lo[1]] : [lo[2], hi[2]]) atol = 1e-12
        @test all(isapprox(A.model.get_value(2, 1, x), value(1, edge, 0.1); atol=1e-10) for x in uv)
    end
end

@testset "splines" begin
    fresh()
    @test turn(1, spline((1, 0), (1.5, 0.5), (1.2, 1))) == [(1, 1), (2, 1), (1, 2), (1, 3)]
    @test counts() == [3, 3, 1, 0] && types(1) == ["BSpline", "Circle", "Circle"]
    @test boundary(2, 1) == [(1, 2), (1, 1), (1, -3), (1, -1)]
    @test [mass(1, 2), mass(1, 3)] ≈ [2π, 2.4π] rtol = 1e-12
    # u = 0 is the profile itself, and the normal points off the axis
    @test value(2, 1, 0, 0.5) ≈ value(1, 1, 0.5) atol = 1e-12
    n = A.model.get_normal(1, [0.0, 0.5])
    @test n[1] > 0.8 && abs(n[2]) < 1e-12
    @test mass(2, 1) ≈ 11.2982537820 atol = 2e-9
    A.option("Mesh.MeshSizeMax", 0.2); A.mesh.generate(2)
    @test 350 < length(A.mesh.get_nodes()[1]) < 440           # Gmsh: 393
    # an end on the axis: the collapsed parallel takes its tag before the copy
    fresh()
    @test turn(1, spline((1, 0), (0.9, 0.6), (0, 1)), π / 2) == [(1, 4), (2, 1), (1, 2), (1, 3)]
    @test counts() == [4, 4, 1, 0] && types(1) == ["BSpline", "Circle", "Unknown", "BSpline"]
    @test boundary(2, 1) == [(1, 2), (1, 4), (1, -3), (1, -1)]
    @test [last.(boundary(1, t)) for t in 1:4] == [[1, 3], [1, 4], [3, 3], [4, 3]]
    @test value(0, 4) ≈ [0, 1, 0] atol = 1e-15
    @test mass(2, 1) ≈ 1.741868289430764 rtol = 1e-10
end

# OpenCASCADE turns the face of a circle into a sphere (centre within
# Precision::Confusion of the axis) or a torus (centre farther than the radius).
@testset "an arc about ($x, $h)" for (x, h, y, expected, area) in (
        (0, 0, 0, "Sphere", 2π), (0, 5, 0, "Sphere", nothing), (5e-8, 0, 0, "Sphere", nothing),
        (2e-7, 0, 0, "Surface of Revolution", nothing), (2, 0, 0, "Torus", 4 * 6.5055985273395756),
        (1 + 1e-9, 0, 0, "Torus", nothing), (1, 0, 0, "Surface of Revolution", nothing),
        (0.5, 0, 0, "Surface of Revolution", nothing), (2, 0, 1, "Surface of Revolution", nothing))
    # an end 5e-8 off the axis refuses a partial turn, see below
    for angle in (x == 5e-8 ? (2π,) : (2π, π / 2))
        fresh()
        p(a, b) = occ.add_point(x + a, y, h + b)
        out = turn(1, occ.add_circle_arc(p(1, 0), p(0, 0), p(0, 1)), angle)
        @test types(2) == [expected]
        area === nothing || @test mass(2, 1) ≈ area * angle / 2π rtol = 1e-10
        if angle < 2π && y == 0             # the copy lies in the plane x = 0
            @test all(abs(value(1, out[1][2], t)[1]) < 1e-12 for t in range(only.(bounds(1, out[1][2]))...; length=3))
        end
    end
end
@testset "an elliptic arc" begin
    fresh()
    a, c, b = points(((3, 0), (2, 0), (2, 0.5)))
    turn(1, occ.add_ellipse_arc(a, c, a, b))
    @test (types(1), types(2)) == (["Ellipse", "Circle", "Circle"], ["Surface of Revolution"])
end

# OpenCASCADE takes a vertex within Precision::Confusion of the axis for one
# on it. The copy of a partial turn missed that vertex by up to 2e-7, and the
# model was then refused. Areas are Gmsh's; it types the near arcs Sphere.
@testset "a $kind ending $r off the axis" for (kind, r, partial, full) in (
        (:line, 0.0, 0.7404804896930611, 4.442882938158366), (:line, 1e-9, 0.7404804900633015, 4.442882940379808),
        (:line, 1e-7, 0.7404805267170826, 4.442883160302498), (:line, 2e-7, 0.7404805637410987, 4.4428833824465945),
        (:spline, 0.0, 0.9375613272856858, 5.625367963714117), (:spline, 1e-7, 0.9375613287760524, 5.625367972656315),
        (:spline, 2e-7, 0.9375613302664089, 5.625367981598454), (:arc, 0.0, 1.0471975511965976, 6.283185307179588),
        (:arc, 1e-9, nothing, 6.283185307179588), (:arc, 1e-7, nothing, 6.283185307179588),
        (:arc, 2e-7, 1.0471978801834108, 6.2831872811004645))
    for (angle, area) in ((π / 3, partial), (2π, full))
        fresh()
        e = kind === :line ? line((r, 1), (1, 0)) : kind === :spline ? spline((1, 0), (0.6, 0.7), (r, 1)) :
            arc((1 + r, 0), (r, 0), (r, 1))
        if area === nothing        # the arc's exact copy cannot end at the vertex
            before = occ.get_entities()
            @test_throws "within Precision::Confusion of the revolution axis" turn(1, e, angle)
            @test occ.get_entities() == before
            continue
        end
        out = turn(1, e, angle); closed = angle == 2π
        @test out == [(1, closed ? 1 : 4), (2, 1), (1, 2), (1, 3)]
        @test mass(2, 1) ≈ area rtol = kind === :line ? 1e-12 : 1e-6
        on_axis = r <= 1e-7
        kind === :line && @test types(1)[2] == (on_axis ? "Unknown" : "Circle")
        kind === :line && @test counts()[1] == (closed ? 2 : 4 - on_axis)
    end
end

@testset "rejected revolutions change nothing" begin
    fresh()
    kernel = A._with_model(m -> m.occ_kernel)
    on, off = points(((0, 1), (1, 0)))
    axis_line, crossing = line((0, 0), (0, 1)), occ.add_line(off, occ.add_point(0, 1, 0))
    flat_circle, flat = occ.add_circle(2, 0, 0, 0.5), occ.add_rectangle(1, 0, 0, 1, 1)
    square(x, a) = occ.add_curve_loop((p = points(((x, x - 1), (x + a, x - 1), (x + a, x + a - 1), (x, x + a - 1)));
                                       [occ.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4]))
    holed = occ.add_plane_surface([square(1, 1), square(1.2, 0.6)])
    box = occ.add_box(0, 0, 0, 1, 1, 1)
    b, m = points(((2, 0), (0, 0)))
    ellipse = occ.add_ellipse_arc(b, m, b, point(-1.2, 0.48))
    z, crosses, between = (0, 0, 1), "crosses the revolution axis", "meets the revolution axis between its ends"
    for (message, input, axis, angle, options) in (
            (ArgumentError, (0, on), z, 2π, (;)), (ArgumentError, (0, off), (0, 0, 0), 2π, (;)),
            (ArgumentError, (0, off), z, 0, (;)), (ArgumentError, (0, off), z, 3π, (;)),
            (ArgumentError, (0, off), (0, 0, NaN), 2π, (;)), (ArgumentError, (0, 999), z, 2π, (;)),
            (ArgumentError, (4, 1), z, 2π, (;)), (ArgumentError, (0, off), z, 2π, (; heights=[0.5])),
            (ArgumentError, (1, axis_line), z, 2π, (;)), (ArgumentError, (1, crossing), z, 2π, (;)),
            (ArgumentError, (1, flat_circle), z, 2π, (;)), (ArgumentError, (2, flat), z, 2π, (;)),
            (ArgumentError, (2, holed), z, 2π, (;)), (ArgumentError, (3, box), z, 2π, (;)),
            (ArgumentError, (2, disk(0.5)), z, 2π, (;)),                    # spindle
            (ArgumentError, (2, occ.add_disk(5, 0, 0, 1, 1)), z, 2π, (;)),
            (ArgumentError, (1, spline((1, 0), (-1, 0.5), (1, 1))), z, π, (;)),
            (between, (1, arc((1, 0), (0, 0), (-0.6, 0.8))), z, 2π, (;)), (between, (1, ellipse), z, 2π, (;)),
            # on-axis vertices hide the crossing; lens and crescent have no others
            (crosses, (2, polygon((0, 0), (1, 0), (0, 1), (-0.5, 0.5))), z, 2π, (;)),
            (crosses, (2, polygon((0, 0), (1, 0), (0, 1), (-0.5, 0.5))), z, π / 2, (;)),
            (crosses, (2, crescent(0.3)), z, 2π, (;)), (crosses, (2, crescent(0.3)), z, π / 2, (;)),
            ("zero swept volume", (2, polygon((0, 0), (1.5e-7, 0.5), (0, 1))), z, 2π, (;)))
        before = deepcopy(kernel)
        # nor is a valid point swept along with it
        for inputs in ([input], [(0, b), input])
            @test_throws message occ.revolve(inputs, 0, 0, 0, axis..., angle; options...)
            @test kernel == before
        end
    end
    # The solid's tag would pass Int32. The explorer order recorded for the
    # line's face stayed behind and broke the next line.
    fresh()
    l, f = line((2, 0), (2, 1)), rectangle(1, 2, 0, 1)
    occ.add_box(10, 10, 10, 1, 1, 1; tag=typemax(Int32))
    kernel = A._with_model(m -> m.occ_kernel); before = deepcopy(kernel)
    @test_throws "exceeds Int32" occ.revolve([(1, l), (2, f)], 0, 0, 0, 0, 0, 1, 2π)
    @test kernel == before
    e = line((11, 0), (12, 0))
    @test only(occ.copy([(1, e)]))[1] == 1
end

# The face an edge sweeps faces dθ × dE of the edge as stored; the faces of a
# solid are used outward. Expected are the normal at the parameters' middle and
# the sign in the solid. A cylinder or cone keeps its normal off the axis, so
# where OpenCASCADE's points inward only the sign differs (`nothing`).
@testset "normals of $name by $angle" for (name, d, build, angle, normals, meshed) in let s = sqrt(0.5)
    ring, on_axis = ((1, 0), (2, 0), (2, 1), (1, 1)), ((0, 0), (2, 0), (2, 5), (0, 5))
    (("an annulus", 1, () -> line((1, 0), (4, 0)), 2π, [(1, (0, 0, -1), nothing)], [1]),
     ("an annulus", 1, () -> line((1, 0), (4, 0)), π / 2, [(1, (0, 0, -1), nothing)], [1]),
     ("an annulus, inwards", 1, () -> line((4, 0), (1, 0)), 2π, [(1, (0, 0, 1), nothing)], []),
     ("a disk", 1, () -> line((0, 0), (1, 0)), 2π, [(1, (0, 0, -1), nothing)], [1]),
     ("a cylinder", 1, () -> line((2, 0), (2, 3)), 2π, [(1, (-1, 0, 0), nothing)], []),
     ("a cylinder, downwards", 1, () -> line((2, 3), (2, 0)), 2π, [(1, (1, 0, 0), nothing)], []),
     ("a cylinder, downwards", 1, () -> line((2, 3), (2, 0)), π / 2, [(1, (-s, -s, 0), nothing)], [1]),
     ("a cone, downwards", 1, () -> line((3, 2), (1, 0)), 2π, [(1, (s, 0, s), nothing)], []),
     ("a cone from its apex", 1, () -> line((0, 1), (1, 0)), π / 2, [(1, (-0.5, -0.5, -s), nothing)], []),
     ("a rectangle on the axis", 2, () -> polygon(on_axis...), 2π,
        [(2, (0, 0, -1), 1), (3, (-1, 0, 0), 1), (4, (0, 0, 1), 1)], [2, 4]),
     ("a rectangle on the axis", 2, () -> polygon(on_axis...), π / 2,
        [(2, (0, 0, -1), 1), (3, (s, s, 0), 1), (4, (0, 0, 1), 1), (5, (-1, 0, 0), -1)], [5]),
     ("a clockwise rectangle on the axis", 2, () -> polygon(on_axis[[1, 4, 3, 2]]...), 2π,
        [(2, (0, 0, 1), -1), (3, (-1, 0, 0), nothing), (4, (0, 0, -1), -1)], [2, 4]),
     ("a ring", 2, () -> polygon(ring...), 2π,
        [(2, (0, 0, -1), 1), (3, (-1, 0, 0), 1), (4, (0, 0, 1), 1), (5, (1, 0, 0), nothing)], []),
     ("a clockwise ring", 2, () -> polygon(ring[[1, 4, 3, 2]]...), π / 2,
        [(2, (-s, -s, 0), -1), (3, (0, 0, 1), -1), (4, (s, s, 0), nothing), (5, (0, 0, -1), -1), (6, (-1, 0, 0), 1)], [2, 6]),
     ("a quarter disk", 2, quarter_disk, π / 2, [(2, (0.5, 0.5, s), 1), (3, (0, 0, -1), 1), (4, (-1, 0, 0), -1)], []),
     ("a clockwise quarter disk", 2, () -> quarter_disk(; clockwise=true), 2π, [(2, (0, 0, -1), -1), (3, (-s, 0, s), -1)], [2]),
     ("a clockwise quarter disk off the axis", 2, () -> quarter_disk(2; clockwise=true), π / 2,
        [(2, (0, 0, -1), -1), (3, (-s, -s, 0), -1), (4, (0.5, 0.5, s), -1), (5, (-1, 0, 0), 1)], [4]))
end
    fresh()
    turn(d, build(), angle)
    signs = d == 2 ? Dict(abs(t) => sign(t) for (_, t) in boundary(3, 1)) : nothing
    isempty(meshed) || (A.option("Mesh.MeshSizeMax", 1); A.mesh.generate(2))
    for (f, normal, sgn) in normals
        @test A.model.get_normal(f, sum(bounds(2, f)) / 2) ≈ collect(normal) atol = 1e-12
        sgn === nothing || @test signs[f] == sgn
        f in meshed || continue
        p(n) = A.mesh.get_node(Int(n))[1]      # the triangles follow the normal
        total = sum(cross(p(b) - p(a), p(c) - p(a))
                    for (a, b, c) in Iterators.partition(only(A.mesh.get_elements(2, f)[3]), 3))
        @test dot(total, normal) > 0.9 * norm(total)
    end
end

angles_of(v) = (x = reshape(A.mesh.get_nodes(3, v, true)[2], 3, :); unique(sort(round.(mod.(atan.(x[2, :], x[1, :]), 2π); digits=9))))

@testset "Layers of a partial turn" begin
    fresh()
    out = turn(2, rectangle(1, 2, 0, 1), 1.5π; numElements=[2, 2], heights=[0.4, 1.0], recombine=true)
    # the closing column lands on the copy: one division is enough
    w = turn(2, rectangle(5, 6, 0, 1), π / 2; numElements=[1], recombine=true)[2][2]
    A.option("Mesh.MeshSizeMax", 1); A.mesh.generate(3)
    @test [A.mesh.get_elements(3, v)[1] for v in (1, w)] == [[6], [6]]
    @test angles_of(1) ≈ [0, 0.3π, 0.6π, 1.05π, 1.5π] atol = 1e-9
    @test angles_of(w) ≈ [0, π / 2] atol = 1e-9
end

# A point on the axis stays where it is: the cells beside it lose an edge or a
# face. Cells by type and nodes of Gmsh, and the volume or area of the turned
# profile with flat layers. The profiles lie in the xy plane and turn about y.
@testset "layers of a $name on the axis, recombined $recombine" for (name, corners, lc, angle, layers, recombine, cells, nodes, size) in (
        ("square with a side", [(0, 0), (1, 0), (1, 1), (0, 1)], 0.25, π / 2, 6, false, Dict(4 => 708), 187, 3sin(π / 12)),
        ("square with a side", [(0, 0), (1, 0), (1, 1), (0, 1)], 0.25, π / 2, 6, true, Dict(4 => 24, 6 => 204, 7 => 36), 187, 3sin(π / 12)),
        ("triangle with a side", [(0, 0), (1, 0), (0, 1)], 0.3, π / 2, 5, false, Dict(4 => 285), 89, 5sin(π / 10) / 6),
        ("triangle with a side", [(0, 0), (1, 0), (0, 1)], 0.3, π / 2, 5, true, Dict(4 => 20, 6 => 75, 7 => 20), 89, 5sin(π / 10) / 6),
        ("triangle with a corner", [(0, 0), (1, -0.5), (1, 0.5)], 0.3, π / 3, 3, true, Dict(6 => 45, 7 => 3), 57, sin(π / 9)),
        ("radius with an end", [(0, 0), (1, 0)], 0.2, π / 2, 4, false, Dict(2 => 36), 26, 2sin(π / 8)),
        ("radius with an end", [(0, 0), (1, 0)], 0.2, π / 2, 4, true, Dict(2 => 4, 3 => 16), 26, 2sin(π / 8)),
        ("slanted line with an end", [(0, 0), (1, 1)], 0.2, π / 2, 4, false, Dict(2 => 60), 41, 2hypot(sin(π / 8), sin(π / 8), 1 - cos(π / 8))))
    fresh()
    p = [occ.add_point(x, y, 0; meshSize=lc) for (x, y) in corners]
    d = length(p) == 2 ? 1 : 2
    profile = d == 1 ? occ.add_line(p...) : face((occ.add_line(p[k], p[mod1(k + 1, end)]) for k in eachindex(p))...)
    occ.revolve([(d, profile)], 0, 0, 0, 0, 1, 0, angle; numElements=[layers], recombine); occ.synchronize()
    A.mesh.generate(d + 1)
    kinds, tags, _ = A.mesh.get_elements(d + 1)
    @test Dict(k => length(t) for (k, t) in zip(kinds, tags)) == cells
    @test length(A.mesh.get_nodes()[1]) == nodes
    volumes = A.mesh.get_element_qualities(reduce(vcat, tags), "volume")
    @test all(>(0), volumes)
    @test sum(volumes) ≈ size rtol = 1e-9
end

# "Extruded meshes by revolution only for angle < 2*Pi": a full turn drops its
# Layers. It was swept anyway and left 12 unwelded seam nodes. Gmsh's counts.
@testset "Layers of a full turn" begin
    fresh()
    occ.add_rectangle(1, 0, 0, 1, 0.5); occ.rotate([(2, 1)], 0, 0, 0, 1, 0, 0, π / 2)
    turn(2, 1; numElements=[12], recombine=true)
    @test !isempty(turn(0, point(9, 0); numElements=[1]))        # one layer could not close
    occ.remove([(1, occ.get_max_tag(1))], true); occ.synchronize()
    for (c, n) in ((1, 5), (2, 4), (3, 5), (4, 4))
        A.mesh.set_transfinite_curve(c, n)
    end
    A.mesh.set_transfinite_surface(1); A.mesh.set_recombine(2, 1); A.mesh.generate(3)
    tags, xyz, _ = A.mesh.get_nodes()
    @test length(tags) == 169 && allunique(eachcol(reshape(xyz, 3, :)))
    @test Dict(t => length(e) for d in 0:3 for (t, e) in zip(A.mesh.get_elements(d)[1:2]...)) ==
        Dict(15 => 4, 1 => 84, 2 => 314, 3 => 12, 4 => 410)
end

@testset "a revolved cylinder meshes in 3D" begin
    fresh()
    turn(2, rectangle(0, 1.5, 0, 2))
    A.option("Mesh.MeshSizeMax", 1); A.mesh.generate(3)
    @test A.mesh.get_elements(3, 1)[1] == [4]
    x = reshape(A.mesh.get_nodes(3, 1, true)[2], 3, :)
    @test all(hypot(a, b) <= 1.5 + 1e-6 && -1e-6 <= h <= 2 + 1e-6 for (a, b, h) in eachcol(x))
end
