# `model.occ.add_wire`, `add_curve_loop` and `add_curve_loops`, and how a plane
# surface takes the wires over. Every order, tag and orientation was printed
# by Gmsh 4.15.2 (OpenCASCADE 7.8.1) on the same input.
#
# `BRepBuilderAPI_MakeWire::Add` attaches each curve at either free end of the
# wire (the first keeps its direction), copies a curve whose end merely
# coincides with a wire vertex, drops a curve that touches nothing yet, and a
# negative first tag binds the reversed wire. `ShapeFix_Face` rebuilds a wire
# whose stored order does not chain and binds it under the next wire tag.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
point(p...) = occ.add_point(p...)
closed(p) = [occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p)]
polygon(P, z=0) = closed([point(x, y, z) for (x, y) in P])
const UNIT = ((0, 0), (1, 0), (1, 1), (0, 1))
square(a=1, x=0, y=0, z=0) = polygon([(x + a * p, y + a * q) for (p, q) in UNIT], z)
# corners that coincide but are not shared
loose_square(z=0) = [occ.add_line(point(UNIT[i]..., z), point(UNIT[mod1(i + 1, 4)]..., z)) for i in 1:4]
kernel() = A._with_model(m -> m.occ_kernel)
traversal(w) = (k = kernel(); [(reversed ? -1 : 1) * k.shape_tags[id][2]
    for (id, reversed) in k.shapes[k.bindings[(-1, w)]].geometry.uses])
mass(d, t) = occ.get_mass(d, t)

# what a face makes of its wires
function face(wires)
    s = occ.add_plane_surface(wires); occ.synchronize()
    loops, curves = occ.get_curve_loops(s)
    lo, hi = A.model.get_parametrization_bounds(2, s)
    model = A._with_model(identity)
    return (; s, loops, curves, boundary=last.(A.model.get_boundary([(2, s)], false, true)),
            stored=[model.loops[l] for l in model.surfaces[s]], normal=A.model.get_normal(s, (lo + hi) / 2))
end

@testset "order of a loop's curves" begin
    triangle() = polygon(((0, 0), (1, 0), (0, 1)))
    mixed() = (p = [point(0, 0, 0), point(1, 0, 0), point(1, 1, 0)];
        [occ.add_line(p[a], p[b]) for (a, b) in ((1, 2), (3, 2), (3, 1))])
    function quarter()
        c, a, b = point(0, 0, 0), point(1, 0, 0), point(0, 1, 0)
        [occ.add_circle_arc(a, c, b), occ.add_line(b, c), occ.add_line(c, a)]
    end
    function thirds()
        c = point(0, 0, 0); p = [point(cospi(2k / 3), sinpi(2k / 3), 0) for k in 0:2]
        [occ.add_circle_arc(p[k], c, p[mod1(k + 1, 3)]) for k in 1:3]
    end
    circle() = [occ.add_circle(0, 0, 0, 1)]
    function halves()
        a, b, top, bottom = point(1, 0, 0), point(-1, 0, 0), point(0, 1, 0), point(0, -1, 0)
        [occ.add_circle_arc(a, top, b; center=false), occ.add_circle_arc(b, bottom, a; center=false)]
    end
    # order given, tag of the face's wire, its signed boundary, area
    for (build, order, wire, boundary, area) in (
            (square, [1, 2, 3, 4], 1, [1, 2, 3, 4], 1),
            (square, [4, 3, 2, 1], 2, [4, 1, 2, 3], 1),
            (square, [-4, -3, -2, -1], 2, [-1, -4, -3, -2], 1),
            (square, [-1, -2, -3, -4], 1, [-4, -3, -2, -1], 1),
            (square, [-1, 2, 3, 4], 1, [-4, -3, -2, -1], 1),
            (square, [1, 2, 4, 3], 2, [1, 2, 3, 4], 1),
            (square, [2, 1, 4, 3], 2, [2, 3, 4, 1], 1),
            (square, [-2, 1, 4, 3], 2, [-3, -2, -1, -4], 1),
            (square, [1, -2, 3, -4], 1, [1, 2, 3, 4], 1),
            (triangle, [3, 1, 2], 1, [3, 1, 2], 0.5),
            (triangle, [2, 1, 3], 2, [2, 3, 1], 0.5),
            (triangle, [-2, -1, -3], 2, [-3, -2, -1], 0.5),
            (mixed, [1, 2, 3], 1, [1, -2, 3], 0.5),
            (quarter, [2, 1, 3], 2, [2, 3, 1], π / 4),
            (quarter, [-3, -1, -2], 1, [-2, -1, -3], π / 4),
            (quarter, [3, 2, 1], 2, [3, 1, 2], π / 4),
            (thirds, [3, 2, 1], 2, [3, 1, 2], π),
            (thirds, [-1, 3, 2], 2, [-2, -1, -3], π),
            (circle, [-1], 1, [-1], π),
            (halves, [2, 1], 1, [2, 1], π),
            (halves, [-1, 2], 1, [-2, -1], π),
            # copies of the attached curves take the tags 5, 6 and 7
            (loose_square, [1, 2, 3, 4], 1, [1, 5, 6, 7], 1),
            (loose_square, [4, 3, 2, 1], 2, [4, 7, 6, 5], 1),
            (loose_square, [-1, -2, -3, -4], 1, [-5, -6, -7, -1], 1),
            (loose_square, [2, 1, 4, 3], 2, [2, 7, 6, 5], 1))
        fresh()
        n = length(build())
        @test occ.add_curve_loop(order) == 1
        r = face([1])
        @test (r.loops, r.curves, r.boundary, r.stored) == ([wire], [abs.(boundary)], boundary, [boundary])
        @test r.normal ≈ [0, 0, order[1] > 0 ? 1 : -1] atol = 1e-12
        @test mass(2, r.s) ≈ area atol = 1e-9
        @test last.(A.model.get_entities(1)) == 1:(build === loose_square ? 7 : n)
    end
    A.option("Mesh.MeshSizeMax", 0.25); A.mesh.generate(2)       # the copied curves mesh
    @test !isempty(A.mesh.get_elements_by_type(2)[1])
end

# The face holds a hole reversed, so ShapeFix chains an unordered hole from
# its last stored curve. (`get_boundary` is Gmsh's for the outer loop only: it
# reverses a hole a second time, a separate defect.)
@testset "order of a hole's curves" begin
    for (outer, inner, loops, stored) in (
            ([1, 2, 3, 4], [5, 6, 7, 8], [1, 2], [[1, 2, 3, 4], [-8, -7, -6, -5]]),
            ([1, 2, 3, 4], [6, 5, 8, 7], [1, 3], [[1, 2, 3, 4], [-7, -6, -5, -8]]),
            ([4, 3, 2, 1], [5, 6, 7, 8], [3, 2], [[4, 1, 2, 3], [-8, -7, -6, -5]]),
            ([4, 3, 2, 1], [6, 5, 8, 7], [3, 4], [[4, 1, 2, 3], [-7, -6, -5, -8]]),
            ([-1, -2, -3, -4], [-5, -6, -7, -8], [1, 2], [[-4, -3, -2, -1], [5, 6, 7, 8]]))
        fresh()
        square(4); square(2, 1, 1)
        @test [occ.add_curve_loop(outer), occ.add_curve_loop(inner)] == [1, 2]
        r = face([1, 2])
        @test (r.loops, r.stored) == (loops, stored)
        @test r.boundary[1:4] == stored[1] && first(r.curves) == abs.(stored[1])
        @test r.normal ≈ [0, 0, sign(outer[1])] atol = 1e-12
        @test mass(2, r.s) ≈ 12 atol = 1e-12
    end
    A.option("Mesh.MeshSizeMax", 0.25); A.mesh.generate(2)
    p = reshape(A.mesh.get_nodes(2, 1, true)[2], 3, :)
    @test size(p, 2) > 100 && all(maximum(abs.(q[1:2] .- 2)) >= 1 - 1e-9 for q in eachcol(p))
end

@testset "tags of wires" begin
    # the rebuilt wire takes its tag when the face is made
    fresh()
    square(); square(1, 0, 0, 1)
    @test occ.add_curve_loop([4, 3, 2, 1]) == 1
    s = occ.add_plane_surface([1])
    @test occ.add_curve_loop([5, 6, 7, 8]) == 3
    t = occ.add_plane_surface([3])
    @test occ.add_wire([8, 7, 6, 5]) == 4 == occ.get_max_tag(-1)
    @test (first(occ.get_curve_loops(s)), first(occ.get_curve_loops(t))) == ([2], [3])
    @test occ.add_wire([1, 2, 3, 4]; tag=9) == 9
    @test occ.add_wire([1, 2, 3, 4]) == 10
    @test_throws "already exists" occ.add_wire([1, 2, 3, 4]; tag=9)
    @test all(d >= 0 for (d, _) in occ.get_entities())          # wires are not entities
end

@testset "open and branching wires" begin
    # the traversal starts at the end that the first curve leaves
    for (order, expected) in (([4, 3, 2, 1], [1, 2, 3, 4]), ([-1, 2, 3, 4], [-4, -3, -2, -1]),
                              ([-2, 1, 3, 4], [-4, -3, -2, -1]), ([3, 2, 4, 1], [1, 2, 3, 4]),
                              ([1, 2, 4, 3], [1, 2, 3]), ([3, 1, 2, 4], [2, 3, 4]), ([2, 4, 1, 3], [1, 2, 3]))
        fresh()
        p = [point(x, y, 0) for (x, y) in ((0, 0), (1, 0), (2, 0.5), (3, 0), (4, 1))]
        [occ.add_line(p[k], p[k+1]) for k in 1:4]
        @test traversal(occ.add_wire(order)) == expected
        @test_throws "Curve loop is not closed" occ.add_curve_loop(order)
    end
    # a spur at a corner is walked as one path, but bounds no face
    fresh()
    square(); occ.add_line(2, point(2, 0, 0))
    @test_throws "Curve loop is not closed" occ.add_curve_loop([1, 2, 3, 4, 5])
    @test traversal(occ.add_wire([1, 2, 3, 4, 5])) == [2, 3, 4, 1, 5]
    @test traversal(occ.add_wire([2, 5, 1, 3, 4])) == [-5, 2, 3, 4, 1]
    @test_throws "Could not create surface" occ.add_plane_surface([1])
    fresh()
    occ.add_circle(0, 0, 0, 1); occ.add_line(1, point(2, 0, 0))
    @test traversal(occ.add_wire([1, 2])) == [1, 2]
    @test traversal(occ.add_wire([-2, 1])) == [-2, -1]
    @test_throws "non-manifold" occ.add_wire([2, 1])
    @test_throws "Curve loop is not closed" occ.add_curve_loop([1, 2])
    # A far curve in the middle is dropped. MakeWire never flags that wire as
    # closed and OpenCASCADE orients it from its least-squares plane;
    # Tessella refuses the face instead of guessing.
    fresh()
    square(); occ.add_line(point(5, 5, 0), point(6, 5, 0))
    @test_throws "Curve loop is not closed" occ.add_curve_loop([1, 2, 5, 3, 4])
    @test traversal(occ.add_wire([1, 2, 5, 3, 4])) == [1, 2, 3, 4]
    @test_throws "not closed by BRepBuilderAPI_MakeWire" occ.add_plane_surface([1])
    @test occ.get_max_tag(2) == 0
end

@testset "rejected wires" begin
    fresh()
    e = square(); far = occ.add_line(point(5, 5, 0), point(6, 5, 0))
    for (message, call) in (
            ("Could not create wire", () -> occ.add_wire(Int[])),
            ("Could not create wire", () -> occ.add_wire([1, 3])),
            ("Could not create wire", () -> occ.add_wire([e; far])),
            ("Could not create wire", () -> occ.add_wire([far; e])),
            ("Could not create wire", () -> occ.add_curve_loop([e; far])),
            ("unknown OCC Curve[99]", () -> occ.add_wire([99])),
            ("checkClosed must be true or false", () -> occ.add_wire(e; checkClosed="yes")),
            ("Curve loop is not closed", () -> occ.add_wire([1, 2]; checkClosed=true)),
            ("Curve loop is not closed", () -> occ.add_curve_loop([1, 2])),
            ("Curve loop is not closed", () -> occ.add_curve_loop([1, 3, 2, 4])),
            ("Curve loop is not closed", () -> occ.add_curve_loop([3, 1, 2, 4])),
            ("Curve loop is not closed", () -> occ.add_curve_loop([1, 1, 2, 3, 4])),
            ("appears twice", () -> occ.add_wire([1, 1, 2, 3, 4])),
            ("appears twice", () -> occ.add_wire([1, 2, 3, 4, 1])),
            ("tag must be an integer", () -> occ.add_wire(e; tag="w")),
            ("tag must be an integer", () -> occ.add_wire([1, 1.5])))
        @test_throws message call()
        @test occ.get_max_tag(-1) == 0 && occ.get_max_tag(1) == 5
    end
end

@testset "add_curve_loops finds closed loops" begin
    fresh()
    dangling(z) = occ.add_line(point(2, 0, z), point(3, 0, z))
    chain(z) = (p = [point(x, 0, z) for x in 0:2]; [occ.add_line(p[1], p[2]), occ.add_line(p[2], p[3])])
    # two squares that share one corner, their curves interleaved
    function eight()
        p = point(4, 0, 0)
        a, b = (closed([p; [point(x, y, 0) for (x, y) in Q]]) for Q in
                (((5, 0), (5, 1), (4, 1)), ((3, 0), (3, -1), (4, -1))))
        vec(permutedims([a b]))
    end
    tail = dangling(2); path = chain(6)
    for (curves, areas, leftover) in (
            (square(), [1], []), ([square(1, 0, 0, 2); tail], [1], [tail]),
            ([polygon(((0, 0), (1, 0), (0, 1)), 4); polygon(((2, 0), (3, 0), (2, 1)), 4)], [0.5, 0.5], []),
            (path, Float64[], path), ([occ.add_circle(0, 0, 8, 1)], [π], []), (eight(), [1, 1], []),
            (loose_square(10), [1], []), (Int[], Float64[], []))
        loops, rest = occ.add_curve_loops(curves)
        @test Float64[mass(2, occ.add_plane_surface([l])) for l in loops] ≈ areas rtol = 1e-12
        @test sort(rest) == leftover
    end
    @test_throws "unknown OCC Curve" occ.add_curve_loops([99999])
end

# MakeWire's vertex lookup scans the wire; large wires use a grid instead.
@testset "vertex lookup in long wires" begin
    # every `split`-th corner of the n-gon is not shared but `gap` apart
    function ring(n; split, offset=0.0, gap=0.0)
        P = [(offset + cospi(2k / n), offset + sinpi(2k / n)) for k in 0:n-1]
        start = [point(p..., 0) for p in P]
        stop = [k % split == 0 ? point(P[k][1] + gap, P[k][2], 0) : start[k] for k in 1:n]
        return [occ.add_line(start[k], stop[mod1(k + 1, n)]) for k in 1:n]
    end
    for (n, split, offset, gap, order) in ((9, 2, 4e-7, 5e-8, [2, 1, 4, 3, 6, 5, 8, 7, 9]),
                                           (12, 4, 1e3, 9e-8, [1, 12, 2, 11, 3, 10, 4, 9, 5, 8, 6, 7]),
                                           (12, 5, 2e6, 0.0, [6, 5, 4, 3, 2, 1, 7, 8, 9, 10, 11, 12]))
        fresh()
        tags = ring(n; split, offset, gap); k = kernel()
        ids = [k.bindings[(1, t)] for t in tags[order]]
        grid, scan = (M._model_occ_make_wire(k, ids; grid_min) for grid_min in (0, typemax(Int)))
        @test grid == scan && grid[2]
    end
    fresh()
    n = 3000
    s = occ.add_plane_surface([occ.add_curve_loop(reverse(ring(n; split=7)))])
    @test length(occ.get_entities(1)) == n + n ÷ 7
    @test length(only(last(occ.get_curve_loops(s)))) == n
    @test mass(2, s) ≈ n / 2 * sinpi(2 / n) rtol = 1e-12
end
