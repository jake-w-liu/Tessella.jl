# `model.occ.add_circle`, `add_circle_arc`, `add_ellipse`, `add_ellipse_arc` and
# `add_spline`. Parameter ranges, frames and mesh counts are Gmsh 4.15.2's.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
point(p...) = occ.add_point(p...)
value(c, t) = A.model.get_value(1, c, [Float64(t)])
derivative(c, t) = A.model.get_derivative(1, c, [Float64(t)])
bounds(c) = only.(A.model.get_parametrization_bounds(1, c))
ends(c) = abs.(last.(A.model.get_boundary([(1, c)], false, false)))
xyz(t) = A.model.get_value(0, t, Float64[])
mass(d, t) = occ.get_mass(d, t)

@testset "circle arcs" begin
    fresh()
    s, c, e, below = point(1, 0, 0), point(0, 0, 0), point(0, 1, 0), point(0, -1, 0)
    @test occ.add_circle_arc(s, c, e) == 1
    @test occ.add_circle_arc(s, below, e; center=false) == 2        # through the middle point
    @test occ.add_circle_arc(s, c, e; tag=7) == 7
    for (message, call) in (
            ("already exists", () -> occ.add_circle_arc(s, c, e; tag=7)),
            ("unknown OCC Point[99]", () -> occ.add_circle_arc(99, c, e)),
            ("center must be true or false", () -> occ.add_circle_arc(s, c, e; center="yes")),
            ("Could not create circle arc", () -> occ.add_circle_arc(s, c, point(0, 2, 0))),
            ("Could not build circle through three points",
             () -> occ.add_circle_arc(s, point(2, 0, 0), point(3, 0, 0); center=false)),
            ("U1 == U2", () -> occ.add_circle_arc(s, c, s)))
        @test_throws message call()
        @test occ.get_entities(1) == [(1, 1), (1, 2), (1, 7)]
    end
    occ.synchronize()
    for (arc, span, middle) in ((1, π / 2, [sqrt(0.5), sqrt(0.5), 0]), (2, 3π / 2, [-sqrt(0.5), -sqrt(0.5), 0]))
        @test A.model.get_type(1, arc) == "Circle"
        @test ends(arc) == [s, e]
        lo, hi = bounds(arc)
        @test hi - lo ≈ span atol = 1e-12
        @test [value(arc, lo) value(arc, (lo + hi) / 2) value(arc, hi)] ≈ [[1, 0, 0] middle [0, 1, 0]] atol = 1e-12
    end
end

# The angles trim like Geom_TrimmedCurve: a pair is taken modulo 2π and runs
# forward from the first angle. (OpenCASCADE's own ellipse lengths drift by
# up to 1.3e-3; `quarter` is the exact one.)
@testset "trimmed circle and ellipse, angles ($a1, $a2)" for (a1, a2, lo, hi, vertices, quarters) in (
        (0.0, 2π, 0.0, 2π, 0, 4), (π / 2, 0.0, π / 2, 2π, 2, 3), (0.0, -π / 2, 0.0, 3π / 2, 2, 3),
        (-π / 2, π / 2, 3π / 2, 5π / 2, 2, 2), (0.0, 3π, 0.0, π, 2, 2), (7.0, 8.0, 7.0 - 2π, 8.0 - 2π, 2, nothing),
        (1.0, 1.0 + 2π, 1.0, 1.0 + 2π, 0, 4), (2π, 0.0, 0.0, 2π, 0, 4), (-2π, 0.0, 0.0, 2π, 0, 4), (-π, π, π, 3π, 0, 4))
    quarter = 2.422112055136919
    fresh()
    circle = occ.add_circle(0, 0, 0, 1; angle1=a1, angle2=a2)
    ellipse = occ.add_ellipse(5, 0, 0, 2, 1; angle1=a1, angle2=a2)
    occ.synchronize()
    for c in (circle, ellipse)
        @test collect(bounds(c)) ≈ [lo, hi] atol = 1e-14
        @test length(A.model.get_boundary([(1, c)])) == vertices
        @test [xyz(t) for t in ends(c)] ≈ [value(c, lo), value(c, hi)] atol = 1e-14
    end
    @test length(A.model.get_entities(0)) == (vertices == 0 ? 2 : 4)     # a closed curve has one
    @test value(circle, lo) ≈ [cos(lo), sin(lo), 0] atol = 1e-15
    @test mass(1, circle) ≈ hi - lo rtol = 1e-14
    quarters === nothing || @test mass(1, ellipse) ≈ quarters * quarter rtol = 1e-12
end

# A B-spline whose last point is its first is periodic and has one vertex of its
# own. Points of Gmsh 4.15.2, whose lengths are up to 2e-4 off the exact ones here.
@testset "closed B-spline of $n points, $o" for (n, o, hi, start, inside, length_) in (
        (5, (;), 5, [0.9, 0.15, 0], [0.7698666666666667, 1.2443333333333333, 0.17705], 4.112265285195904),
        (3, (; degree=4), 3, [0.9, 0.15, 0], [0.5491, 0.31335, 0], 2.054647125924889),
        (5, (; weights=[1, 2, 1, 1, 3, 1]), 5, [0.94, 0.09, 0], [0.6614628333085059, 1.1939222404290184, 0.15824519588857439], 4.030804017423897),
        (5, (; degree=3, knots=[0, 1, 3, 4], multiplicities=[2, 1, 2, 2]), 4, [0.5, 0, 0], [0.9141861111111111, 1.046225, 0.12946666666666667], 3.9642605087531497))
    fresh()
    p = [occ.add_point(x...) for x in ((0, 0, 0), (1, 0, 0), (1.4, 0.9, 0), (0.5, 1.5, 0.3), (-0.3, 0.8, 0))[1:n]]
    c = occ.add_bspline([p; p[1]]; o...)
    occ.synchronize()
    @test collect(bounds(c)) == [0, hi]
    @test value(c, 0) ≈ value(c, hi) ≈ start && value(c, 1.7) ≈ inside
    @test mass(1, c) ≈ length_ rtol = 1e-11
    @test length(A.model.get_entities(0)) == n + 1 && isempty(A.model.get_boundary([(1, c)]))
    @test_throws "multiplicity" occ.add_bspline([p; p[1]]; knots=[0, 1, 3, 4], multiplicities=[2, 1, 1, 1])
end
@testset "a face within a closed B-spline is cut" begin
    fresh()
    p = [occ.add_point(x...) for x in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0))]
    face = occ.add_plane_surface([occ.add_wire([occ.add_bspline([p; p[1]])])])
    whole = mass(2, face)
    out, _ = occ.cut([(2, face)], [(2, occ.add_rectangle(0.5, -1, 0, 3, 3))])
    @test only(mass(e...) for e in out) ≈ whole / 2 rtol = 1e-8
end

@testset "ellipse: values, curvature, box, projection" begin
    fresh()
    e = occ.add_ellipse(1, 2, 3, 4, 2)
    arc = occ.add_ellipse(0, 0, 0, 4, 2; angle1=0, angle2=π / 2)
    occ.synchronize()
    @test A.model.get_type(1, e) == "Ellipse"
    @test [value(e, t) for t in (0, π / 2, π)] ≈ [[5, 2, 3], [1, 4, 3], [-3, 2, 3]] atol = 1e-12
    @test [derivative(e, t) for t in (0, π / 2)] ≈ [[0, 2, 0], [-4, 0, 0]] atol = 1e-12
    @test A.model.get_curvature(1, e, [0.0, π / 2]) ≈ [1, 1 / 8] atol = 1e-9
    @test collect(A.model.get_bounding_box(1, e)) ≈ [-3, 0, 3, 5, 4, 3] atol = 1e-12
    @test collect(A.model.get_bounding_box(1, arc)) ≈ [0, 0, 0, 4, 2, 0] atol = 1e-9
    foot(c, q...) = A.model.get_value(1, c, A.model.get_parametrization(1, c, Float64[q...]))
    @test foot(e, 6, 2, 3) ≈ [5, 2, 3] atol = 1e-9
    @test foot(e, 1, 5, 3) ≈ [1, 4, 3] atol = 1e-9
    p = foot(e, 4.9, 3.9, 3) .- [1, 2, 3]            # from inside
    @test (p[1] / 4)^2 + (p[2] / 2)^2 ≈ 1 atol = 1e-9
    @test foot(arc, -4, 0.5, 0) ≈ [0, 2, 0] atol = 1e-9        # beyond the trim: its end
end

@testset "zAxis and xAxis" begin
    fresh()
    for (options, first, second) in (
            ((; zAxis=[0, 0, -1]), nothing, nothing),
            ((; zAxis=[0, 1, 0], xAxis=[1, 0, 0]), [1, 0, 0], [0, 0, -1]),
            ((; zAxis=[1, 0, 0], xAxis=[0, 1, 0]), [0, 1, 0], [0, 0, 1]),
            ((; xAxis=[0, 1, 0]), [1, 0, 0], [0, 1, 0])),        # ignored without zAxis
        (add, a, b) in ((() -> occ.add_circle(0, 0, 0, 1; options...), 1, 1),
                        (() -> occ.add_ellipse(0, 0, 0, 4, 2; options...), 4, 2))
        c = add(); occ.synchronize()
        @test bounds(c) == (0, 2π)
        p, q = value(c, 0), value(c, π / 2)
        n = get(options, :zAxis, [0, 0, 1])
        @test cross(p, q) ≈ a * b * n atol = 1e-12           # counter-clockwise about zAxis
        @test (norm(p), norm(q)) == (a, b)
        first === nothing || @test [p, q] ≈ [a * first, b * second] atol = 1e-12
    end
end

@testset "rejected circles, ellipses and disks" begin
    fresh()
    o = (0, 0, 0)
    for (message, call) in (
            ("radius should be positive", () -> occ.add_circle(o..., 0)),
            ("U1 == U2", () -> occ.add_circle(o..., 1; angle1=1, angle2=1)),
            ("gp_Dir", () -> occ.add_circle(o..., 1; zAxis=[0, 0, 0])),
            ("parallel", () -> occ.add_circle(o..., 1; zAxis=[0, 0, 1], xAxis=[0, 0, 1])),
            ("3-element vector", () -> occ.add_circle(o..., 1; zAxis=[0, 1])),
            ("3-element vector", () -> occ.add_circle(o..., 1; zAxis="z")),
            ("must be finite", () -> occ.add_circle(o..., 1; angle1=NaN)),
            ("U1 == U2", () -> occ.add_ellipse(o..., 4, 2; angle1=0.5, angle2=0.5)),
            ("null modulus", () -> occ.add_ellipse(o..., 4, 2; zAxis=[0, 0, 0])),
            ("parallel", () -> occ.add_ellipse(o..., 4, 2; zAxis=[0, 0, 1], xAxis=[0, 0, 2])),
            ("3-element", () -> occ.add_ellipse(o..., 4, 2; zAxis=[0, 0])),
            ("positive", () -> occ.add_disk(o..., 0, 2)),
            ("smaller", () -> occ.add_disk(o..., 4, 5)))
        @test_throws message call()
        @test isempty(occ.get_entities())
    end
    for (d, add) in ((1, occ.add_circle), (1, occ.add_ellipse), (2, occ.add_disk))
        sizes = add === occ.add_circle ? (3,) : (3, 1)
        t = add === occ.add_circle ? 9 : 10
        @test add(o..., sizes...; tag=t) == t
        @test_throws "already exists" add(o..., sizes...; tag=t)
    end
end

@testset "ellipse arcs" begin
    fresh()
    s, c, major, e = point(4, 0, 0), point(0, 0, 0), point(4, 0, 0), point(0, 2, 0)
    far, up, down = point(-4, 0, 0), point(3, 1, 0), point(3, -1, 0)
    @test occ.add_ellipse_arc(s, c, major, e) == 1
    for (message, call) in (
            ("already exists", () -> occ.add_ellipse_arc(s, c, major, e; tag=1)),
            ("unknown OCC Point", () -> occ.add_ellipse_arc(999, c, major, e)),
            ("unknown OCC Point", () -> occ.add_ellipse_arc(s, c, major, 999)),
            ("on the major axis", () -> occ.add_ellipse_arc(far, c, major, s)),
            ("symmetric", () -> occ.add_ellipse_arc(up, c, major, down)),
            ("null modulus", () -> occ.add_ellipse_arc(s, c, c, e)))
        @test_throws message call()
        @test occ.get_entities() == [[(0, t) for t in 1:7]; (1, 1)]
    end
    @test occ.add_ellipse_arc(e, c, major, s) == 2            # the same quarter backwards
    occ.synchronize()
    half = [sqrt(8), sqrt(2), 0]
    for (arc, vertices, first, last) in ((1, [s, e], [4, 0, 0], [0, 2, 0]), (2, [e, s], [0, 2, 0], [4, 0, 0]))
        lo, hi = bounds(arc)
        @test ends(arc) == vertices
        @test hi - lo ≈ π / 2 atol = 1e-12
        @test [value(arc, lo), value(arc, (lo + hi) / 2), value(arc, hi)] ≈ [first, half, last] atol = 1e-12
    end
    # a "major" direction that solves to the smaller radius swaps the axes
    p, q = [0.433, 0.5, 0], [-0.25, 0.9682458366, 0]
    swapped = occ.add_ellipse_arc(point(p...), c, point(1, 0, 0), point(q...)); occ.synchronize()
    lo, hi = bounds(swapped)
    @test [value(swapped, lo), value(swapped, hi)] ≈ [p, q] atol = 1e-9
    b² = (p[2]^2 * q[1]^2 - q[2]^2 * p[1]^2) / (q[1]^2 - p[1]^2)
    a² = p[1]^2 / (1 - p[2]^2 / b²)
    @test a² < b²
    @test all(x[1]^2 / a² + x[2]^2 / b² ≈ 1 for x in (value(swapped, t) for t in range(lo, hi; length=9)))
end

@testset "removing duplicates merges equal ellipse arcs only" begin
    first = (; angle1=0, angle2=π / 2)
    for (second, curves) in ((first, 1), ((; angle1=π / 2, angle2=2π), 2),
                             ((; first..., zAxis=[0, 0, 1], xAxis=[sqrt(0.75), 0.5, 0]), 2))
        fresh()
        occ.add_ellipse(0, 0, 0, 2, 1; first...); occ.add_ellipse(0, 0, 0, 2, 1; second...)
        occ.remove_all_duplicates()
        occ.synchronize()
        @test length(A.model.get_entities(1)) == curves
    end
end

@testset "splines" begin
    fresh()
    P = [[0, 0, 0], [1, 1, 0], [2, 0.5, 0], [3, 0, 0]]
    p = [point(x...) for x in P]
    chords(Q) = cumsum([0; [norm(Q[i+1] - Q[i]) for i in 1:length(Q)-1]])
    degree(c) = (g = A._with_model(identity).curve_geometry[c].curve.curve; (g.degree, length(g.controls)))
    occ.add_spline(p[[1, 4]]); occ.add_spline(p[1:3]); occ.add_spline(p)
    occ.synchronize()
    @test degree(1) == (1, 2)
    @test value(1, 1.5) ≈ [1.5, 0, 0] rtol = 1e-12
    @test ends(1) == p[[1, 4]]
    @test mass(1, 1) ≈ 3 rtol = 1e-12
    # Three points give a parabola. More give the C2 cubic whose end tangents
    # are those of the polynomial through the end points: with its simple
    # knots at the chord lengths there is only one.
    for (c, shape, Q) in ((2, (2, 3), P[1:3]), (3, (3, 6), P))
        t = chords(Q); n = length(Q) - 1
        polynomial = [x^k for x in t, k in 0:n] \ reduce(vcat, permutedims.(Q))
        @test degree(c) == shape
        @test collect(bounds(c)) ≈ t[[1, end]] rtol = 1e-12
        @test [value(c, x) for x in t] ≈ Q atol = 1e-12
        @test derivative(c, 0) ≈ polynomial[2, :] atol = 1e-10
        @test derivative(c, t[end]) ≈ sum(k * t[end]^(k - 1) * polynomial[k+1, :] for k in 1:n) atol = 1e-10
    end
    # closed: periodic for a cubic, a double segment for [a, b, a]
    Q = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 0]]
    q = [point(x...) for x in Q[1:4]]
    c = occ.add_spline(q[[1, 2, 3, 4, 1]]); double = occ.add_spline(q[[1, 2, 1]])
    occ.add_wire([c]); occ.synchronize()
    @test ends(c) == [q[1], q[1]]
    @test [value(c, x) for x in chords(Q)] ≈ Q atol = 1e-12
    @test derivative(c, 0) ≈ derivative(c, 4) atol = 1e-10
    @test degree(double) == (1, 3) && value(double, 0) == value(double, 2)
    A.mesh.generate(1)
    @test !isempty(A.mesh.get_nodes(1, c)[1])
end

@testset "splines: box and rejected input" begin
    fresh()
    p = [point(x, 0, 0) for x in (0, 1, 2, 1 + 5e-9)]
    c = occ.add_spline(p[1:3])
    for (message, tags, options) in (
            ("OCC.add_spline: OCC spline requires at least two points", p[1:1], (;)),
            ("OCC.add_spline: unknown OCC Point[99]", [p[1], 99], (;)),
            ("OCC.add_spline: OCC Curve[1] already exists", p[1:2], (; tag=c)),
            ("OCC.add_spline: OCC spline points must be at least 1.0e-8 apart", p[[1, 2, 4]], (;)),
            ("OCC.add_spline: could not interpolate spline", p[[1, 1]], (;)))
        @test_throws message occ.add_spline(tags; options...)
        @test occ.get_entities(1) == [(1, 1)] && occ.get_max_tag(1) == 1
    end
    occ.translate([(1, c)], 0, 0, 5)
    @test collect(occ.get_bounding_box(1, c)) ≈ [0, 0, 5, 2, 0, 5] .+ 1e-7 .* [-1, -1, -1, 1, 1, 1] atol = 1e-12
    occ.synchronize()
    @test A.model.get_type(1, c) == "BSpline"
    # the box of a spline carries OpenCASCADE's gap of 1e-7
    @test A.model.get_bounding_box(1, c) == (-1e-7, -1e-7, 4.9999999, 2.0000001, 1e-7, 5.0000001)
end

# The evaluator copied the knots of the whole spline for each point.
@testset "a point costs the same on a long spline" begin
    function bytes(n)
        knots = [zeros(3); range(0, 1, n - 2); ones(3)]
        curve = Tessella.NURBS.NURBSCurve(3, knots, [(Float64(k), sin(k), 0.0) for k in 1:n])
        geometry = M._ModelOCCNURBSCurve(:bspline, curve)
        M._model_occ_curve_d2(geometry, 0.4)
        return @allocated M._model_occ_curve_d2(geometry, 0.4)
    end
    @test bytes(2000) <= 2bytes(10)
end

# The box of the poles is larger than Gmsh's, and the default size and the
# tolerance of the 1-D mesh follow from it. Boxes and nodes of Gmsh.
@testset "box and nodes of a spline through $n points" for (n, nodes, box) in (
        (4, 16, (0.9999999, -0.7568025953079281, -0.8489119511161476, 4.0000001, 0.9823033907514322, 1.2400406475184766)),
        (30, 129, (0.9999999, -1.1184307452821058, -1.110718871129734, 30.0000001, 1.1013654004299671, 1.1106013533827885)))
    fresh()
    c = occ.add_spline([point(k, sin(k), cos(2k)) for k in 1:n]); occ.synchronize()
    @test all(isapprox.(A.model.get_bounding_box(1, c), box; atol=1e-12))
    A.option("Mesh.MeshSizeMax", 0.5); A.mesh.generate(1)
    @test length(A.mesh.get_nodes()[1]) == nodes
end

@testset "meshed circles" begin
    fresh()
    arc = occ.add_circle_arc(point(1, 0, 0), point(0, 0, 0), point(0, 1, 0))
    circle = occ.add_circle(5, 0, 0, 2)
    occ.synchronize(); A.mesh.generate(1)
    @test [length(only(A.mesh.get_elements(1, c)[2])) for c in (arc, circle)] == [2, 16]
    @test A.mesh.get_nodes(1, arc)[2] ≈ [sqrt(0.5), sqrt(0.5), 0] atol = 1e-10
    p = reshape(A.mesh.get_nodes(1, circle)[2], 3, :)
    @test all(hypot.(p[1, :] .- 5, p[2, :]) .≈ 2)
    @test length(A.mesh.get_nodes()[1]) == 3 + 16 + 1          # the arc's centre is a vertex too
    # a disk whose circle runs from -π to π has its vertex at (-1, 0, 0)
    fresh()
    s = occ.add_plane_surface([occ.add_curve_loop([occ.add_circle(0, 0, 0, 1; angle1=-π, angle2=π)])])
    occ.synchronize()
    @test A.model.get_entities(0) == [(0, 1)]
    @test xyz(1) ≈ [-1, 0, 0] atol = 1e-15
    @test mass(2, s) ≈ π rtol = 1e-14
    A.option("Mesh.MeshSizeMax", 0.2); A.mesh.generate(2)
    @test (length(A.mesh.get_nodes()[1]), length(A.mesh.get_elements_by_type(2)[1])) == (123, 212)
end

# Mesh.SmoothRatio bounds how fast the size grows along a curve of any kind.
# The numbers of interior nodes are Gmsh 4.15.2's for the ratios 1.05, 1.2, 1.8.
@testset "SmoothRatio on a $(nameof(kernel)) $kind" for (kernel, kind, counts) in (
        (A.model.geo, "circle", [15, 14, 9]), (occ, "circle", [15, 14, 9]),
        (A.model.geo, "spline", [50, 35, 20]), (occ, "bspline", [41, 34, 18]))
    @test counts == map((1.05, 1.2, 1.8)) do ratio
        fresh()
        at(x, y, h) = kernel === occ ? occ.add_point(x, y, 0; meshSize=h) : kernel.add_point(x, y, 0, h)
        kind == "circle" ? kernel.add_circle_arc(at(1, 0, 0.02), at(0, 0, 1), at(0, 1, 1)) :
            getproperty(kernel, Symbol("add_", kind))([at(0, 0, 0.02), at(1, 1, 1), at(3, 0, 1), at(5, 1, 1)])
        kernel.synchronize(); A.option("Mesh.SmoothRatio", ratio); A.mesh.generate(1)
        return length(A.mesh.get_nodes(1, only(A.model.get_entities(1))[2])[1])
    end |> collect
end

# The parameter of a closed circle that starts at `a` runs from the periodic
# image of `a`, over 2π minus an ulp for -6.986. Prism seams, top circles and
# torus meridians have to follow that start.
@testset "swept disk whose circle starts at $a" for a in (0.4, -6.986, -π)
    fresh()
    disk(x) = (2, occ.add_plane_surface([occ.add_curve_loop([occ.add_circle(x, 0, 0, 1; angle1=a, angle2=a + 2π)])]))
    arm = 9.25 / 3 * 2 / π                # centroid of the quarter torus, per axis
    solid(out) = only(t for (d, t) in out if d == 3)
    turn(x, axis, angle) = solid(occ.revolve([disk(x)], x, 3, 0, axis, 0, 0, angle))
    up, quarter = solid(occ.extrude([disk(0)], 0, 0, 1)), turn(10, 1, π / 2)
    down, back, ring = solid(occ.extrude([disk(20)], 0, 0, -1)), turn(30, -1, π / 2), turn(40, 1, 2π)
    for (v, volume, centroid) in ((up, π, [0, 0, 0.5]), (down, π, [20, 0, -0.5]), (quarter, 3π^2 / 2, [10, 3 - arm, -arm]),
                                  (back, 3π^2 / 2, [30, 3 - arm, arm]), (ring, 6π^2, [40, 3, 0]))
        @test mass(3, v) ≈ volume rtol = 1e-13
        @test collect(occ.get_center_of_mass(3, v)) ≈ centroid atol = v == up ? 1e-13 : 1e-12
    end
    occ.remove([(3, down), (3, back), (3, ring)], true); occ.synchronize()
    A.option("Mesh.MeshSizeMax", 0.3); A.mesh.generate(3)
    tags, coordinates, _ = A.mesh.get_nodes()
    p = Dict(t => coordinates[3i-2:3i] for (i, t) in enumerate(tags))
    for (v, volume) in ((up, π), (quarter, 3π^2 / 2))
        tets = reshape(only(A.mesh.get_elements(3, v)[3]), 4, :)
        volumes = [det([p[t[2]] - p[t[1]] p[t[3]] - p[t[1]] p[t[4]] - p[t[1]]]) / 6 for t in eachcol(tets)]
        @test all(>(0), volumes)
        @test sum(volumes) ≈ volume rtol = 0.02
    end
end
