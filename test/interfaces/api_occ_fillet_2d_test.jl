# `model.occ.fillet_2d` and `chamfer_2d` against Gmsh 4.15.2 (`ChFi2d`). The
# trimmed curves keep their tags and take fresh points, the new curve gets
# two of its own, and points nothing uses any more are released.
const A = Tessella.API
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
P(x, y) = occ.add_point(x, y, 0)
point(t) = A.model.get_value(0, t, Float64[])[1:2]
tags(d) = last.(A.model.get_entities(d))
curves() = (occ.synchronize(); [(c, Int.(A.model.get_adjacencies(1, c)[2])) for c in tags(1)])
lengths() = [occ.get_mass(1, c) for c in tags(1)]
line(a, b) = occ.add_line(P(a...), P(b...))
function lines(a, b, c)
    p = [P(a...), P(b...), P(c...)]
    return occ.add_line(p[1], p[2]), occ.add_line(p[2], p[3])
end
function line_arc(a, b, o, c)
    p = [P(a...), P(b...), P(o...), P(c...)]
    return occ.add_line(p[1], p[2]), occ.add_circle_arc(p[2], p[3], p[4])
end
# the curve `new` starts and ends on `a` and `b`, along their tangents
function tangent(new, a, b)
    return all(zip((a, b), A.model.get_parametrization_bounds(1, new))) do (c, t)
        x = A.model.get_value(1, new, t)
        s = argmin(s -> norm(A.model.get_value(1, c, s) - x), A.model.get_parametrization_bounds(1, c))
        norm(A.model.get_value(1, c, s) - x) < 1e-9 &&
            norm(cross(A.model.get_derivative(1, new, t), A.model.get_derivative(1, c, s))) < 1e-9
    end
end

# `at` are the ends of the first curve, the second and the new one; the curves
# have the first free points in that order. `reverse` flips the plane's normal
# only and builds the same corner fillet (Gmsh lengthens some arcs into a cusp).
@testset "fillet of $name" for (name, build, r, size, at) in (
        ("two lines", () -> lines((0, 0), (1, 0), (1, 1)), 0.2, [0.8, 0.8, 0.1π], [(0, 0), (0.8, 0), (1, 0.2), (1, 1), (0.8, 0), (1, 0.2)]),
        ("a right turn", () -> lines((0, 0), (1, 0), (1, -1)), 0.2, [0.8, 0.8, 0.1π], [(0, 0), (0.8, 0), (1, -0.2), (1, -1), (0.8, 0), (1, -0.2)]),
        ("an acute corner", () -> lines((0, 0), (1, 0), (0.2, 0.6)), 0.2, [0.4, 0.4, 0.499618], nothing),
        ("an obtuse corner", () -> lines((0, 0), (1, 0), (2, 1)), 0.2, [0.917157, 1.331371, 0.05π], nothing),
        ("a line and an arc up", () -> line_arc((0, 0), (1, 0), (2, 0), (2, 1)), 0.2, [0.816784, 1.403348, 0.28067],
            [(0, 0), (0.816784, 0), (1.013987, 0.166667), (2, 1), (0.816784, 0), (1.013987, 0.166667)]),
        ("a line and an arc down", () -> line_arc((0, 0), (1, 0), (2, 0), (2, -1)), 0.2, [0.816784, 1.403348, 0.28067],
            [(0, 0), (0.816784, 0), (1.013987, -0.166667), (2, -1), (0.816784, 0), (1.013987, -0.166667)]),
        ("a line and a wide arc", () -> line_arc((0, 0), (1, 0), (3, 0), (3, -2)), 0.2, [0.80911, 2.959523, 0.295952], nothing),
        # centre (√0.6, 0.2), inside the arc
        ("a line inside a circle", () -> line_arc((0, 0), (1, 0), (0, 0), (0, 1)), 0.2, nothing,
            [(0, 0), (sqrt(0.6), 0), (sqrt(0.6) / 0.8, 0.25), (0, 1), (sqrt(0.6), 0), (sqrt(0.6) / 0.8, 0.25)]),
        ("two arcs", () -> (p = [P(0, 0), P(1, 0), P(1, 1), P(2, 1), P(2, 2)];
                            (occ.add_circle_arc(p[1], p[2], p[3]), occ.add_circle_arc(p[3], p[4], p[5]))),
            0.2, [1.415535, 1.415535, 0.252055], nothing),
        # Stored the other way each keeps its far piece and its direction
        # (Gmsh keeps the corner's piece of the second)
        ("a second line reversed", () -> (p = [P(0, 0), P(1, 0), P(1, 1)]; (occ.add_line(p[1], p[2]), occ.add_line(p[3], p[2]))),
            0.2, [0.8, 0.8, 0.1π], [(0, 0), (0.8, 0), (1, 1), (1, 0.2), (0.8, 0), (1, 0.2)]),
        ("a first line reversed", () -> (p = [P(0, 0), P(1, 0), P(1, 1)]; (occ.add_line(p[2], p[1]), occ.add_line(p[2], p[3]))),
            0.2, [0.8, 0.8, 0.1π], [(0.8, 0), (0, 0), (1, 0.2), (1, 1), (0.8, 0), (1, 0.2)]),
        ("an arc reversed", () -> (p = [P(0, 0), P(1, 0), P(2, 0), P(2, 1)]; (occ.add_line(p[1], p[2]), occ.add_circle_arc(p[4], p[3], p[2]))),
            0.2, [0.816784, 1.403348, 0.28067], [(0, 0), (0.816784, 0), (2, 1), (1.013987, 0.166667), (0.816784, 0), (1.013987, 0.166667)]))
    for reverse in (false, true)
        fresh()
        a, b = build()
        @test occ.fillet_2d(a, b, r; reverse) == 3
        c = curves()
        first_tag = c[1][2][1]                     # after the arcs' centres
        @test c == [(k, [first_tag + 2k - 2, first_tag + 2k - 1]) for k in 1:3]
        size === nothing || @test all(isapprox.(lengths(), size; atol=5e-7))
        at === nothing || @test point.(reduce(vcat, last.(c))) ≈ [collect(Float64, q) for q in at] atol = 1e-6
        @test A.model.get_type(1, 3) == "Circle"
        @test tangent(3, 1, 2)
    end
end

@testset "chamfer of $name" for (name, build, size, at) in (
        ("two lines", () -> lines((0, 0), (1, 0), (1, 1)), [0.8, 0.7, hypot(0.2, 0.3)], [(0, 0), (0.8, 0), (1, 0.3), (1, 1)]),
        ("a second line reversed", () -> (p = [P(0, 0), P(1, 0), P(1, 1)]; (occ.add_line(p[1], p[2]), occ.add_line(p[3], p[2]))),
            [0.8, 0.7, hypot(0.2, 0.3)], [(0, 0), (0.8, 0), (1, 1), (1, 0.3)]),
        # along an arc the distance is an angle
        ("a line and an arc", () -> line_arc((0, 0), (1, 0), (2, 0), (2, 1)), [0.8, 1.270796, 0.383657],
            [(0, 0), (0.8, 0), (1.044663, 0.29552), (2, 1)]),
        ("a line and a wide arc", () -> line_arc((0, 0), (1, 0), (3, 0), (3, 2)), [0.8, 2.541593, 0.658057],
            [(0, 0), (0.8, 0), (1.089327, 0.59104), (3, 2)]),
        # an arc that ends at the corner keeps its own piece (Gmsh: 4.912389)
        ("an arc and a line", () -> (p = [P(0, 1), P(1, 1), P(1, 0), P(2, 0)]; (occ.add_circle_arc(p[1], p[2], p[3]), occ.add_line(p[3], p[4]))),
            [1.370796, 0.7, 0.499068], [(0, 1), (0.801331, 0.019933), (1.3, 0), (2, 0)]))
    fresh()
    a, b = build()
    @test occ.chamfer_2d(a, b, 0.2, 0.3) == 3
    c = curves()
    @test all(isapprox.(lengths(), size; atol=5e-7))
    @test point.([c[1][2]; c[2][2]]) ≈ [collect(Float64, q) for q in at] atol = 1e-6
    @test A.model.get_type(1, 3) == "Line"
end

@testset "a corner chosen by its point, and a circle's seam" begin
    fresh()                # two arcs that meet at both ends
    x = 0.86875; y = sqrt(1 - x^2)
    top, bottom = P(x, y), P(x, -y)
    a, b = (occ.add_circle_arc(top, P(m, 0), bottom; center=false) for m in (1, 1.3))
    f = occ.fillet_2d(a, b, 0.1; pointTag=top); occ.synchronize()
    q = [point(t) for t in A.model.get_adjacencies(1, f)[2]]
    @test all(p -> norm(p - [x, y]) < norm(p - [x, -y]), q)
    @test tangent(f, a, b)
    fresh()
    c = occ.add_circle(0.5, 0, 0, 0.5); occ.synchronize()
    seam = only(tags(0))
    @test occ.fillet_2d(c, occ.add_line(seam, P(0, 0)), 0.1) == 3
    occ.synchronize()
    lo, hi = only.(A.model.get_parametrization_bounds(1, c))
    @test hi - lo < 2π - 0.05
    q = point(A.model.get_adjacencies(1, 3)[2][1])
    @test tangent(3, c, 2) && norm(q - [1, 0]) < 0.5
end

@testset "neighbours, tags and faces" begin
    # the neighbour keeps the old corner's point, the trimmed curve gets a new one
    fresh()
    p = [P(-1, 0), P(0, 0), P(1, 0), P(1, 1)]
    l = [occ.add_line(p[i], p[i+1]) for i in 1:3]
    @test occ.fillet_2d(l[2], l[3], 0.2) == 4
    @test curves() == [(1, [1, 2]), (2, [3, 4]), (3, [5, 6]), (4, [7, 8])]
    @test point.(tags(0)) ≈ [[-1, 0], [0, 0], [0, 0], [0.8, 0], [1, 0.2], [1, 1], [0.8, 0], [1, 0.2]] atol = 1e-12
    occ.add_wire([l[1], l[2], 4, l[3]])       # MakeWire copies curves whose points only coincide
    @test curves()[5:7] == [(5, [2, 4]), (6, [4, 8]), (7, [8, 6])]
    fresh()
    a, b = lines((0, 0), (1, 0), (1, 1)); P(5, 5)
    @test occ.fillet_2d(a, b, 0.2; tag=42) == 42
    @test curves() == [(1, [5, 6]), (2, [7, 8]), (42, [9, 10])] && tags(0) == 4:10
    @test line((9, 0), (9, 1)) == 43
    fresh()
    p = [P(0, 0), P(1, 0), P(1, 1), P(0, 1)]
    l = [occ.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4]
    f = occ.fillet_2d(l[1], l[2], 0.2)
    s = occ.add_plane_surface([occ.add_curve_loop([l[1], f, l[2], l[3], l[4]])])
    @test occ.get_mass(2, s) ≈ 1 - 0.04 * (1 - π / 4) rtol = 1e-12
end

@testset "rejected corners change nothing" begin
    fresh()
    p = P(1, 0)
    a, b, apart = occ.add_line(P(0, 0), p), occ.add_line(p, P(1, 1)), line((0, 5), (1, 5))
    spline = occ.add_bspline([p, P(1.5, 0.5), P(2, 1)])
    occ.add_rectangle(7, 0, 0, 1, 1)
    kernel = A._with_model(m -> m.occ_kernel); before = deepcopy(kernel)
    for (message, call) in (
            ("radius must be positive", () -> occ.fillet_2d(a, b, 0.0)), ("radius must be positive", () -> occ.fillet_2d(a, b, -1.0)),
            ("radius must be positive", () -> occ.fillet_2d(a, b, NaN)), ("Could not compute fillet", () -> occ.fillet_2d(a, b, 5.0)),
            ("Are edges connected?", () -> occ.fillet_2d(a, apart, 0.2)), ("Unknown OpenCASCADE curve", () -> occ.fillet_2d(a, 999, 0.2)),
            ("already exists", () -> occ.fillet_2d(a, b, 0.2; tag=a)), ("only line and circle", () -> occ.fillet_2d(spline, b, 0.2)),
            ("Unknown OpenCASCADE point", () -> occ.fillet_2d(a, b, 0.2; pointTag=999)),
            # Gmsh would leave the face on the untrimmed curves
            ("bounds a surface", () -> occ.fillet_2d(5, 6, 0.2)), ("bounds a surface", () -> occ.chamfer_2d(5, 6, 0.1, 0.1)),
            ("exceeds the first edge", () -> occ.chamfer_2d(a, b, 2.0, 0.5)),
            ("distances must be positive", () -> occ.chamfer_2d(a, b, 0.0, 0.5)), ("distances must be positive", () -> occ.chamfer_2d(a, b, 0.2, NaN)))
        @test_throws message call()
        @test kernel == before
    end
end
