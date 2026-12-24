# Fragments with curves and points as operands: crossings, contacts,
# embedded entities, and the numbering of the pieces. Values are Gmsh
# 4.15.2's; `out` is compared without the repeated entries that Gmsh lists
# once per visit. Where Gmsh's numbers are rounded, the exact ones are used.
const A = Tessella.API
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
tags(d) = [t for (_, t) in A.model.get_entities(d)]
bnd(d, t) = [s for (_, s) in A.model.get_boundary([(d, t)], false, true)]
bnds(d, range=tags(d)) = [bnd(d, t) for t in range]
value(t) = A.model.get_value(0, t, Float64[])
embedded(d, t) = A.mesh.get_embedded(d, t)
mass(d, t) = occ.get_mass(d, t)
masses(range, d=1) = [mass(d, t) for t in range]
P(t...) = [(0, x) for x in t]
C(t...) = [(1, x) for x in t]
S(t...) = [(2, x) for x in t]
V(t...) = [(3, x) for x in t]
point(x...; o...) = occ.add_point(x..., zeros(3 - length(x))...; o...)
line(a, b; tag=-1) = occ.add_line(point(a...), point(b...); tag)
function fragment(objects, tools=[])
    out, images = occ.fragment(objects, tools); occ.synchronize()
    return unique(out), images
end
# The numbers of nodes and of elements of some dimensions are Gmsh's on x86.
function mesh_counts(dims, expected, slack)
    A.mesh.generate(maximum(dims))
    n = [length(A.mesh.get_nodes()[1]); [sum(length, A.mesh.get_elements(d)[2]) for d in dims]]
    return Sys.ARCH === :x86_64 ? n == expected : all(abs.(n - expected) .<= slack)
end

# A 3 × 3 B-spline patch, and the lengths of its sides x = 0, y = 0, x = 3, y = 3
patch(z=(i, j) -> 0.3 * sin(i) * cos(j)) = occ.add_bspline_surface([point(i, j, z(i, j)) for j in 0:3 for i in 0:3], 4)
const SIDES = [3, 3.029193265, 3.001197183, 3.028616796]

@testset "a line inside a box" begin
    path = joinpath(mktempdir(), "line.geo")
    write(path, """
        SetFactory("OpenCASCADE");
        Box(1) = {0, 0, 0, 1, 1, 1};
        Point(100) = {0.5, 0.5, 0.2, 0.1}; Point(101) = {0.5, 0.5, 0.8, 0.1};
        Line(100) = {100, 101};
        out() = BooleanFragments{ Volume{1}; Delete; }{ Curve{100}; Point{100, 101}; Delete; };
        Physical Volume("air", 1) = {1};
        Physical Curve("feed_line", 2) = {100};
        """)
    fresh(); A.open(path)
    @test tags.(0:3) == [100:109, 100:112, 1:6, 1:1]
    @test value(102) == [0, 0, 1] && value(103) == [0, 0, 0]
    @test bnds(1, (100, 101, 112)) == [[100, 101], [103, 102], [104, 108]]
    @test bnds(2, (1, 6)) == [[-101, 104, 103, -102], [-102, 110, 106, -112]] && bnd(3, 1) == [-1, 2, -3, 4, -5, 6]
    @test embedded(3, 1) == [P(100, 101); C(100)] && A.model.get_entities_for_physical_group(1, 2) == [100]
    @test mesh_counts(1:3, [304, 78, 540, 892], [15, 0, 30, 60])
end

@testset "a line in a face, and lines across faces" begin
    fresh(); occ.add_box(0, 0, 0, 1, 1, 1); point(0.2, 0.5; tag=100); point(0.8, 0.5; tag=101); occ.add_line(100, 101; tag=100)
    @test fragment(V(1), [C(100); P(100, 101)]) == ([V(1); S(1:6...); C(100); P(9, 10)], [V(1), C(100), [], []])
    @test tags(0) == 1:10 && bnds(1, (100, 101)) == [[9, 10], [2, 1]] && bnd(2, 5) == [-104, 109, 108, -111]
    @test embedded(2, 5) == C(100) && isempty(embedded(3, 1))
    # through two boxes: the piercing point is embedded in the wall
    fresh(); occ.add_box(0, 0, 0, 1, 1, 1); occ.add_box(1, 0, 0, 1, 1, 1)
    point(0.5, 0.5, 0.5; tag=100); point(1.5, 0.5, 0.5; tag=101); occ.add_line(100, 101; tag=100)
    @test fragment(V(1, 2), [C(100); P(100, 101)])[2] == [V(1), V(2), C(21, 22), [], []]
    @test tags(0) == 1:15 && tags(1)[end-1:end] == [21, 22] && bnds(1, 21:22) == [[13, 14], [14, 15]] && value(14) == [1, 0.5, 0.5]
    @test C(21) ⊆ embedded(3, 1) && C(22) ⊆ embedded(3, 2) && embedded(2, 2) == P(14)
    @test masses(1:2, 3) ≈ [1, 1] rtol = 1e-12
    # a rectangle cut by three lines
    fresh(); occ.add_rectangle(0, 0, 0, 4, 1)
    for k in 1:3
        occ.add_line(point(k, 0; tag=8 + 2k), point(k, 1; tag=9 + 2k); tag=9 + k)
    end
    @test fragment(S(1), C(10, 11, 12)) == ([S(1:4...); C(10, 11, 12)], [S(1:4...), C(10), C(11), C(12)])
    @test tags(0) == 1:10
    @test tags(1) == 10:22
    @test masses(1:4, 2) ≈ ones(4) rtol = 1e-12
    @test bnds(2) == [[13, 15, 10, 14], [-10, 17, 11, 16], [-11, 19, 12, 18], [-12, 22, 21, 20]]
    @test bnds(1) == [[4, 3], [6, 5], [8, 7], [1, 2], [3, 1], [2, 4], [5, 3], [4, 6], [7, 5], [6, 8], [9, 7], [10, 9], [8, 10]]
    # a radial line across a ring, and a chord of a disk
    fresh(); occ.add_disk(0, 0, 0, 2, 2); occ.add_disk(0, 0, 0, 1, 1); occ.cut(S(1), S(2))
    occ.add_line(point(2, 0; tag=100), point(1, 0; tag=101); tag=100)
    @test fragment(S(1), [C(100); P(100, 101)]) == ([S(1); C(100, 101, 102); P(100, 101)], [S(1), C(100), P(100), P(101)])
    @test tags.(0:1) == [100:101, 100:102] && bnds(1, 101:102) == [[100, 100], [101, 101]] && bnd(2, 1) == [101, -102]
    @test embedded(2, 1) == C(100)
    fresh(); occ.add_disk(0, 0, 0, 1, 1); line((-2, 0.5), (2, 0.5); tag=100)
    @test fragment(S(1), C(100))[2] == [S(1, 2), C(5, 2, 6)] && bnd(2, 1) == [1, 3, -2]
end

@testset "a second fragment splits an embedded line" begin
    fresh(); occ.add_box(0, 0, 0, 1, 1, 1); c = line((0.5, 0.5, 0.2), (0.5, 0.5, 0.8)); fragment(V(1), C(c))
    a, b = bnd(1, c)
    @test embedded(3, 1) == [P(a, b); C(c)]
    p = point(0.5, 0.5, 0.5)
    out, images = fragment(V(1), P(p))
    @test images == [V(1), P(p)] && filter(e -> e[1] == 1, out) == C(26, 27)
    @test filter(e -> e[1] == 1, embedded(3, 1)) == C(26, 27) && bnds(1, 26:27) == [[a, p], [p, b]]
    @test mass(3, 1) ≈ 1 rtol = 1e-12
end

@testset "lines and points" begin
    fresh(); occ.add_line(point(0, 0), point(1, 1)); occ.add_line(point(0, 1), point(1, 0))
    @test fragment(C(1), C(2)) == (C(1:4...), [C(1, 2), C(3, 4)])
    @test bnds(1) == [[1, 2], [2, 3], [4, 2], [2, 5]]
    @test value(2) ≈ [0.5, 0.5, 0] atol = 1e-15
    fresh(); a, b = line((0, 0), (1, 0)), line((0.001, -0.5), (0.001, 0.5))        # close to an end
    @test fragment(C(a), C(b)) == (C(1:4...), [C(1, 2), C(3, 4)])
    @test value(only(intersect(bnds(1)...))) ≈ [0.001, 0, 0] atol = 1e-15
    for (x, out, points) in ((0.0, C(1, 2), 1:3), (0.5, C(3, 4, 2), 100:103))      # a common end, a T
        fresh(); a = occ.add_line(point(0, 0; tag=10), point(1, 0; tag=11)); b = occ.add_line(point(x, 0; tag=100), point(x, 1; tag=101))
        result, images = fragment(C(a), C(b))
        @test result == out == vcat(images...) && tags(0) == points && length(intersect(bnds(1)...)) == 1
    end
    # coincident points share an image; one named as operand keeps its tag
    fresh(); point(0, 0; tag=3); point(0, 0; tag=2)
    @test fragment(P(3), P(2)) == (P(3), [P(3), P(3)]) && tags(0) == [3]
    fresh(); a = occ.add_line(point(0, 0; tag=10), point(1, 0; tag=11)); b = occ.add_line(point(0, 0; tag=100), point(0, 1; tag=101))
    @test fragment(C(a), [C(b); P(100)]) == ([C(a, b); P(100, 101, 102)], [C(a), C(b), P(100)])
    @test bnds(1) == [[100, 101], [100, 102]] && tags(0) == 100:102
end

# Curves that run along one another share the common part, and a closed chain
# cuts a face.
@testset "overlapping lines, arcs and chains" begin
    fresh(); occ.add_box(0, 0, 0, 1, 1, 1); occ.add_box(0.5, 0, 0, 1, 1, 1)
    a, b = line((0.15, 0.5, 0.5), (0.75, 0.5, 0.5)), line((0.25, 0.5, 0.5), (0.6, 0.5, 0.5))
    @test fragment(V(1, 2), C(a, b)) == ([V(1, 2, 3); C(29:32...)], [V(1, 2), V(2, 3), C(29:32...), C(31, 32)])
    # the wall at x = 0.5 cuts the common part last
    @test masses(29:32) ≈ [0.1, 0.15, 0.25, 0.1] && bnds(1, 29:32) == [[17, 18], [19, 20], [18, 21], [21, 19]]
    fresh(); a, b = line((0, 0, 5), (1, 0, 5)), line((0.002, 0, 5), (0.004, 0, 5))
    @test fragment(C(a), C(b)) == (C(3, 2, 4), [C(3, 2, 4), C(2)]) && bnds(1) == [[2, 3], [1, 2], [3, 4]]
    fresh(); a, b = occ.add_circle(0, 0, 9, 1; angle1=0.0, angle2=1.5), occ.add_circle(0, 0, 9, 1; angle1=1.0, angle2=2.5)
    @test fragment(C(a), C(b)) == (C(1:3...), [C(1, 2), C(2, 3)]) && masses(1:3) ≈ [1, 0.5, 1]
    fresh(); f = occ.add_rectangle(0, 0, 0, 1, 1)
    p = [point(x, y) for (x, y) in ((0.2, 0.2), (0.8, 0.2), (0.8, 0.8), (0.2, 0.8))]
    edges = C([occ.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4]...)
    @test fragment(S(f), edges) == ([S(1, 2); C(5:8...)], [S(1, 2), C(5), C(6), C(7), C(8)])
    @test bnds(2) == [[9, 11, 12, 10, -5, -8, -7, -6], [8, 5, 6, 7]] && masses(1:2, 2) ≈ [0.64, 0.36]
    # a flat B-spline patch
    fresh(); f = patch((i, j) -> 0.0); l = line((1, -1), (1, 4))
    @test fragment(S(f), C(l)) == ([S(1, 2); C(8, 9)], [S(1, 2), C(8, 3, 9)])
    @test bnds(2) == [[-1, 4, 3, -2], [-3, 7, 6, -5]] && masses(1:2, 2) ≈ [3, 6]
end

# Piercing points were found on analytic faces only.
@testset "B-spline faces" begin
    fresh(); patch(); line((1.5, 1.5, -1), (1.5, 1.5, 2); tag=100)
    @test fragment(S(1), C(100)) == ([S(1); C(1:6...)], [S(1), C(1, 2)])
    @test tags.(0:1) == [1:23, 1:6] && bnds(1, 1:2) == [[17, 18], [18, 19]] && sort(abs.(bnd(2, 1))) == 3:6
    @test sort(masses(3:6)) ≈ sort(SIDES) rtol = 1e-9
    @test embedded(2, 1) == P(18)
    @test sum(masses(1:2)) ≈ 3 rtol = 1e-14
    @test value(18) ≈ [1.5, 1.5, 0.0096695833514841567] atol = 1e-12
    # the corners were renumbered with their parameters
    @test A.model.reparametrize_on_surface(0, 18, Float64[], 1) ≈ [0.5, 0.5] atol = 1e-12
    A.option("Mesh.MeshSizeMax", 0.3)
    @test mesh_counts([2], [176, 254], [10, 20])
    @test only(A.mesh.get_nodes(0, 18)[1]) in A.mesh.get_elements(2, 1)[3][1]
    # apart from the face
    fresh(); patch(); l = line((10, 10, -1), (10, 10, 2))
    @test fragment(S(1), C(l)) == ([S(1); C(l)], [S(1), C(l)])
    # a point on the face, 1e-3 off it, and on a side
    for (uv, dz, out) in (((0.4, 0.6), 0, [S(1); C(1:4...); P(100)]), ((0.4, 0.6), 1e-3, [S(1); P(100)]), ((0.3, 0.0), 0, [S(1); C(1:5...); P(100)]))
        fresh(); patch(); occ.synchronize()
        point((A.model.get_value(2, 1, collect(uv)) + [0, 0, dz])...; tag=100)
        @test fragment(S(1), P(100)) == (out, [S(1), P(100)])
        @test embedded(2, 1) == (length(out) == 6 ? P(100) : [])
        if length(out) == 6
            @test tags(0) == [1:16; 100:104]
            @test sort(masses(1:4)) ≈ sort(SIDES) rtol = 1e-9
            A.option("Mesh.MeshSizeMax", 0.3)
            @test mesh_counts([2], [168, 260], [10, 20])
        elseif length(out) == 2
            @test tags(0) == [1:20; 100]
        else
            @test length(bnd(2, 1)) == 5
            @test sort(masses(filter(c -> 100 in bnd(1, c), 1:5))) ≈ [0.9155339041, 2.113659361] rtol = 1e-9
        end
    end
    # the sides keep their order and direction
    fresh(); patch(); occ.synchronize(); point(A.model.get_value(2, 1, [0.45, 0.55])...; tag=100); fragment(S(1), P(100))
    @test bnd(2, 1) == [-1, 2, 3, -4] && bnds(1, (1, 4)) == [[101, 102], [102, 104]]
    @test masses(1:4) ≈ SIDES rtol = 1e-9
end

@testset "a line through a converted $shape" for (shape, y, z, faces) in (("cylinder", 0.3, 1.0, 3), ("sphere", 0.2, 0.1, 1))
    fresh()
    shape == "cylinder" ? occ.add_cylinder(0, 0, 0, 0, 0, 2, 1) : occ.add_sphere(0, 0, 0, 1)
    occ.convert_to_nurbs(V(1)); line((-2, y, z), (2, y, z); tag=100)
    @test fragment(V(1), C(100)) == ([V(1); S(1:faces...); C(4, 5, 6)], [V(1), C(4, 5, 6)])
    @test embedded(2, 1) == P(4, 5) && embedded(3, 1) == [P(4, 5); C(5)]
    @test bnds(1, 4:6) == [[bnd(1, 4)[1], 4], [4, 5], [5, bnd(1, 6)[2]]]
    x = sqrt(1 - y^2 - (shape == "sphere") * z^2)
    tol = shape == "sphere" ? 1e-9 : 1e-12
    @test [value(4), value(5)] ≈ [[-x, y, z], [x, y, z]] atol = tol
    @test mass(1, 5) ≈ 2x rtol = tol
end

@testset "a natural face ends at its surface's domain" begin
    natural() = (fresh(); occ.import_shapes(joinpath(@__DIR__, "..", "fixtures", "brep_native_natural_plane.brep")))
    for (x, inside) in (((0.3, 0.4), true), ((1.0, 0.5), true), ((5.0, 0.4), false), ((0.5, 1.5), false))
        natural(); point(x...; tag=100)
        @test fragment(S(1), P(100)) == ([S(1); P(100)], [S(1), P(100)]) && embedded(2, 1) == (inside ? P(100) : [])
    end
    natural(); line((0.3, 0.4, -1), (0.3, 0.4, 1); tag=100)
    @test fragment(S(1), C(100)) == ([S(1); C(1, 2)], [S(1), C(1, 2)])
    @test bnds(1) == [[1, 2], [2, 3]] && embedded(2, 1) == P(2)
    @test value(2) ≈ [0.3, 0.4, 0] atol = 1e-14
    natural(); line((3.3, 0.4, -1), (3.3, 0.4, 1); tag=100)
    @test fragment(S(1), C(100)) == ([S(1); C(100)], [S(1), C(100)]) && isempty(embedded(2, 1))
end

# The fragments of two curves: images, and the points they share. The search
# sampled one curve 64 times and missed crossings in the first or last
# interval, on curves of uneven speed, or twice between two samples.
function cross(a, b)
    _, images = fragment(C(a), C(b))
    ends(image) = union((bnd(1, c) for (_, c) in image)...)
    return length.(images), sort([value(p) for p in intersect(ends.(images)...)])
end
x_axis(y, x) = line((-x, y), (x, y))
arc() = occ.add_circle_arc(point(1, 0), point(0, 0), point(0, 1))
@testset "crossings of two curves" begin
    e = 0.005                                          # rad from an arc's ends
    for (curves, n, points, tol) in ((() -> (arc(), line((cos(e), -0.5), (cos(e), 0.5))), [2, 2], [[cos(e), sqrt((1 - cos(e)) * (1 + cos(e))), 0]], 1e-13),
            (() -> (arc(), x_axis(cos(e), 0.5)), [2, 2], [[sin(e), cos(e), 0]], 1e-14),
            (() -> (line((0, 0), (1, 0)), occ.add_circle(1.497, 0, 0, 0.5; angle1=2.0, angle2=4.0)), [2, 2], [[0.997, 0, 0]], 1e-14),
            (() -> (occ.add_ellipse(0, 0, 0, 2, 1; angle1=0.0, angle2=1π), x_axis(0.01, 2.2)), [3, 3], [[s * 2sqrt(1 - 1e-4), 0.01, 0] for s in (-1, 1)], 1e-13),
            # a small circle between two samples of a long line
            (() -> (x_axis(0.003, 5), occ.add_circle(0.37, 0, 0, 0.01)), [3, 3], [[0.37 + s * sqrt(1e-4 - 9e-6), 0.003, 0] for s in (-1, 1)], 1e-14),
            # Newton in 200-bit arithmetic; Gmsh is up to 4e-8 off
            (() -> (occ.add_bspline([point(x...) for x in ((0, 0), (1, 1), (2, -0.5), (3, 0.5))]), occ.add_bspline([point(x...) for x in ((0.2, 1), (1, -1), (2.2, 1.2), (2.8, -0.6))])),
                [4, 4], [[0.59942107479887707, 0.33988404734664979, 0], [1.8730619091230576, 0.16634951556223901, 0], [2.2208899469299905, 0.13915413491608139, 0]], 1e-13),
            # tangent, and 1e-6 apart
            (() -> (occ.add_circle(0, 0, 0, 1), x_axis(1, 2)), [2, 2], [[0, 1, 0]], 1e-7), (() -> (occ.add_circle(0, 0, 0, 1), x_axis(1 + 1e-6, 2)), [1, 1], [], 0))
        fresh()
        images, shared = cross(curves()...)
        @test images == n && length(shared) == length(points)
        @test all(isapprox.(shared, points; atol=tol))
    end
    # uneven speed; lengths by Gauss-Legendre quadrature on 3000 panels
    fresh()
    s = occ.add_bspline([point(x...) for x in ((0, 0), (0.01, 0.01), (0.02, 0), (3, 0.5), (3.01, 0.51), (3.02, 0.5))])
    images, shared = cross(s, line((1.5, -1), (1.5, 2)))
    @test images == [2, 2]
    @test shared ≈ [[1.5, 0.24895010786692884, 0]] atol = 1e-12
    @test masses(1:2) ≈ [1.52126349601186, 1.54245109524419] rtol = 1e-12
    # just inside the extreme of a rotated ellipse, outside its sampled box
    fresh(); a = deg2rad(10); xm = hypot(2cos(a), sin(a)) - 0.001
    c = occ.add_ellipse(0, 0, 0, 2, 1); occ.rotate(C(c), 0, 0, 0, 0, 0, 1, a)
    images, shared = cross(c, line((xm, -0.3), (xm, 0.6)))
    @test images == [3, 3] && length(shared) == 2
    # tangent at the circle's own vertex, which splits only the line
    fresh(); occ.add_circle(0, 0, 0, 1; tag=10); line((1, -1), (1, 1); tag=20)
    @test fragment(C(10), C(20)) == (C(10, 11, 12), [C(10), C(11, 12)])
    @test masses(10:12) ≈ [2π, 1, 1] rtol = 1e-14
    @test bnds(1, 11:12) == [[2, 1], [1, 3]]
end

# The pieces of a closed curve follow its parameter from its own vertex.
on(t, r=1, x=0, y=0) = (x + r * cos(t), y + r * sin(t))
@testset "pieces of circles and ellipses" begin
    fresh(); occ.add_circle(0, 0, 0, 1; tag=10); point(on(4.0)...; tag=100)
    @test fragment(C(10), P(100))[2] == [C(1, 2), P(100)]
    @test masses(1:2) ≈ [4, 2π - 4] rtol = 1e-12
    @test bnds(1) == [[101, 100], [100, 101]]
    fresh(); occ.add_circle(0, 0, 0, 1; tag=10); point(on(4.0)...; tag=100); point(on(1.0)...; tag=101)
    @test fragment(C(10), P(100, 101))[2] == [C(1, 2, 3), P(100), P(101)]
    @test masses(1:3) ≈ [1, 3, 2π - 4] rtol = 1e-12
    fresh(); occ.add_circle(0, 0, 0, 1; tag=10); line((-2, 0.5), (2, 0.5); tag=20)
    @test fragment(C(10), C(20))[2] == [C(1, 2, 3), C(4, 5, 6)]
    @test masses(1:3) ≈ [π / 6, 2π / 3, 7π / 6] rtol = 1e-12
    @test bnds(1) == [[1, 2], [2, 3], [3, 1], [4, 3], [3, 2], [2, 5]]
    fresh(); occ.add_ellipse(0, 0, 0, 2, 1; tag=10); point(2cos(2.5), sin(2.5); tag=100)
    @test fragment(C(10), P(100))[2] == [C(1, 2), P(100)]
    @test mass(1, 1) ≈ 4.0958979355 rtol = 1e-9
    @test sum(masses(1:2)) ≈ 9.688448220547675 rtol = 1e-12
    fresh(); occ.add_circle(0, 0, 0, 1; tag=10); point(on(2.0)...; tag=100)       # the circle as tool
    @test fragment(P(100), C(10))[2] == [P(100), C(1, 2)]
    @test mass(1, 1) ≈ 2 rtol = 1e-12
    fresh(); occ.add_circle(0, 0, 0, 1; tag=10); occ.add_line(point(on(1.0)...; tag=100), point(0, 0; tag=101); tag=20)
    # a line that ends on the circle
    @test fragment(C(10), C(20)) == (C(21, 22, 20), [C(21, 22), C(20)]) && bnd(1, 21) == [102, 100]
    @test mass(1, 21) ≈ 1 rtol = 1e-12
    fresh(); occ.add_circle(0, 0, 0, 1; tag=10); occ.add_circle(1.2, 0.4, 0, 0.9; tag=11); fragment(C(10), C(11))
    @test masses(1:6) ≈ [1.106508093, 4.713670231, 0.4630069838, 2.304334312, 1.62534915, 1.725183314] rtol = 1e-8
    fresh(); occ.add_circle(0, 0, 0, 1; tag=10); occ.add_circle(3, 0, 0, 1; tag=11); line((-2, 0.3), (5, 0.3); tag=20)
    fragment(C(10, 11), C(20))
    @test masses(1:6) ≈ repeat([asin(0.3), π - 2asin(0.3), π + asin(0.3)], 2) rtol = 1e-8
end

# A sheet that gains only points on its boundary keeps its wire's order.
@testset "sheets with split boundary edges" begin
    fresh(); occ.add_disk(0, 0, 0, 1, 1); point(on(4.0)...; tag=100); point(on(1.0)...; tag=101)
    @test fragment(S(1), P(100, 101))[2] == [S(1), P(100), P(101)] && bnd(2, 1) == [1, 2, 3]
    @test masses(1:3) ≈ [1, 3, 2π - 4] rtol = 1e-12
    fresh(); occ.add_disk(0, 0, 0, 2, 2); occ.add_disk(0, 0, 0, 1, 1); occ.cut(S(1), S(2)); point(on(1.0)...; tag=100)
    @test fragment(S(1), P(100))[2] == [S(1), P(100)] && bnd(2, 1) == [1, -2, -3]  # the hole
    @test masses(2:3) ≈ [1, 2π - 1] rtol = 1e-12
    fresh(); occ.add_rectangle(0, 0, 0, 3, 2); point(3, 1.2; tag=100); point(1, 0; tag=101); fragment(S(1), P(100, 101))
    @test bnd(2, 1) == 1:6 && bnds(1, (1, 3)) == [[102, 101], [103, 100]]
    @test masses(1:6) ≈ [1, 2, 1.2, 0.8, 3, 2] rtol = 1e-12
end
