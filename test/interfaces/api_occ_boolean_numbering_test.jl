# The numbering and orientation of the entities a Boolean makes. Gmsh binds
# them in the order OpenCASCADE's builders store them:
# - an operand's pieces follow its faces, the piece at the first vertex of a
#   split face first; each image lists its own pieces that way;
# - a face with a section edge is rebuilt by the face builder: its wire
#   splitter collects the edges level by level from the first stored vertex and
#   stores each loop backwards from the edge that closes it;
# - the shell splitter walks a rebuilt solid's faces breadth first in that edge
#   order;
# - what stays whole keeps its tags, and new tags follow.
# Every value is Gmsh 4.15.2's (`getBoundary(combined=false, oriented=true)`,
# `getValue`); none depends on rounding.
const A = Tessella.API
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
counts() = [length(A.model.get_entities(d)) for d in 0:3]
tags(d) = [t for (_, t) in A.model.get_entities(d)]
bnd(d, t) = [s for (_, s) in A.model.get_boundary([(d, t)], false, true)]
bnds(d, range=tags(d)) = [bnd(d, t) for t in range]
point(t) = A.model.get_value(0, t, Float64[])
points(range) = [point(t) for t in range]
function fragment(objects, tools=[]; op=:fragment)
    result = getproperty(occ, op)(objects, tools); occ.synchronize()
    return result
end
V(t...) = [(3, x) for x in t]
S(t...) = [(2, x) for x in t]

@testset "two boxes" begin
    corners(op) = (fresh(); occ.add_box(0, 0, 0, 1, 1, 1); occ.add_box(0.5, 0.5, 0.5, 1, 1, 1); fragment(V(1), V(2); op))
    corners(:cut)
    @test bnds(3) == [[-1, -2, 3, 4, -5, 6, 7, 8, 9]]
    @test bnds(2) == [[-1, 4, 3, -2], [-5, 1, 7, -6], [-8, -2, 7, 11, 10, 9], [-12, -15, 3, 8, 14, 13], [-4, 5, 16, -15],
        [-11, -6, 16, 12, 18, 17], [-19, 20, -14, -9], [-21, 19, -10, -17], [-20, 21, -18, -13]]
    corners(:fuse)
    @test bnds(3) == [[-1, -2, 3, 4, -5, 6, -7, -8, -9, 10, 11, 12]]
    @test bnds(2, 7:12) == [[-19, 9, 14, 22, 21, -20], [-23, 17, 10, 19, 25, -24], [-22, 13, 18, 23, 27, -26],
        [-20, 25, 29, -28], [-26, 21, 28, -30], [-24, 27, 30, -29]]
    # with coincident y and z faces
    fresh(); occ.add_box(0, 0, 0, 1, 1, 1); occ.add_box(0.5, 0, 0, 1, 1, 1); fragment(V(1), V(2))
    @test bnds(3) == [[-1, -2, 3, 4, -5, 6], [-7, -8, 9, 10, -6, 11], [-12, -13, 14, 15, -9, 16]]
    @test bnds(2) == [[-1, 4, 3, -2], [-5, 1, 7, -6], [-8, -2, 7, 9], [-10, 3, 8, -11], [-10, -4, 5, 12], [-6, 12, 11, -9],
        [-13, 6, 15, -14], [-16, -12, 13, 17], [-14, 17, 19, -18], [-20, -9, 15, 18], [-16, 11, 20, -19], [-21, 14, 23, -22],
        [-24, -17, 21, 25], [-22, 25, 27, -26], [-28, -18, 23, 26], [-24, 19, 28, -27]]
    # A piece keeps its face's plane frame (origin, X, Y), in which it is meshed.
    for (s, frame) in ((1, [[0, 0, 0], [0, 0, 1], [0, -1, 0]]), (3, [[0, 0, 1], [1, 0, 0], [0, 1, 0]]), (6, [[0.5, 0, 0], [0, 0, 1], [0, -1, 0]]),
            (12, [[0.5, 0, 0], [0, 0, 1], [1, 0, 0]]), (16, [[0.5, 1, 0], [0, 0, 1], [1, 0, 0]]))
        o, u, v = (A.model.get_value(2, s, uv) for uv in ([0.0, 0], [1.0, 0], [0.0, 1]))
        @test [o, u - o, v - o] ≈ frame atol = 1e-12
    end
    # the inner wall points out of the first solid that uses it
    @test A.model.get_normal(6, [0.5, 0.5]) ≈ [1, 0, 0] && A.model.get_normal(1, [0.5, 0.5]) ≈ [-1, 0, 0]
end

@testset "walls across a box" begin
    fresh(); occ.add_box(0, 0, 0, 1, 1, 1); occ.add_rectangle(0, 0, 0.3, 1, 1); occ.add_rectangle(0, 0, 0.7, 1, 1)
    fragment(V(1), S(7, 8))
    # the walls stay the same faces, with their own edges and points
    @test tags.(0:3) == [9:24, 13:40, 7:22, 1:3]
    @test bnds(3) == [[-9, -10, 7, 11, -12, 13], [-14, -15, 8, 16, -7, 17], [-18, -19, 20, 21, -8, 22]]
    @test bnds(2, (7, 8, 9, 10, 14, 18)) == [13:16, 17:20, [-21, 23, 22, 16], [-24, -25, 21, 13], [-29, -16, 30, 20], [-33, -20, 35, -34]]
end

@testset "a box with a spherical cavity" begin
    fresh(); occ.add_box(0, 0, 0, 2, 2, 2); occ.add_sphere(1, 1, 1, 0.5); fragment(V(1), V(2); op=:cut)
    # the sphere keeps its tags; its face is used reversed
    @test tags(0) == 9:18 && bnd(3, 1) == [-8, -9, 10, 11, -12, 13, -7]
    @test points(9:12) == [[1, 1, 1.5], [1, 1, 0.5], [0, 0, 2], [0, 0, 0]]
    @test bnds(2) == [[-13, -14, 15, 14], [-16, 19, 18, -17], [-20, 16, 22, -21], [-17, 22, 24, -23], [-25, 18, 23, -26],
        [-19, 20, 27, -25], [-21, 27, 26, -24]]
end

@testset "a box and spheres" begin
    # the octant starts at the meridian that closes the walk at the pole; the
    # equator is numbered before the pole's degenerate curve
    fresh(); occ.add_box(0, 0, 0, 2, 2, 2); occ.add_sphere(0, 0, 0, 1.5); fragment(V(1), V(2); op=:intersect)
    @test points(1:4) ≈ [[0, 0, 0], [0, 0, 1.5], [0, 1.5, 0], [1.5, 0, 0]] atol = 1e-12
    @test bnds(1) == [[1, 2], [3, 2], [1, 3], [1, 4], [4, 2], [4, 3], [2, 2]]
    @test bnds(2) == [[-1, 3, 2], [-4, 1, -5], [2, -7, -5, 6], [-3, 4, 6]] && bnds(3) == [[-1, -2, 3, -4]]
    # t18: spheres at the corners of a box
    fresh(); occ.add_box(2, 0, 0, 1, 1, 1)
    balls = [(3, occ.add_sphere(1.7 + x, y, z, 0.35)) for (x, y, z) in
        ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, 1), (1, 0, 1), (1, 1, 1))]
    fragment(V(1), balls)
    @test bnds(3) == [[-1, -2, 3, -4], [-5, -6, -7, 8, -9, 10, -11, -12, -3, -13, 14, -15, -16, -17], [-18, -19, 20, 7],
        [-21, 22, 23, 9], [-24, 11, 25, -26], [-27, -28, 29, 13], [-30, 15, 31, 32], [33, 34, 35, 16], [36, -37, 38, 17],
        [39, 2, 4, 1], [40, 27, -29, 28], [41, 24, 26, -25], [42, 19, 18, -20], [43, -36, 37, -38], [44, -22, 21, -23],
        [45, 30, -32, -31], [46, -35, -33, -34]]
end

# The faces of a box cut by a rectangle in the plane `normal` = 0.5 spanning
# u × v over the next two axes, named x0…z1, and m for the rectangle.
function face_order(normal, u, v)
    fresh(); occ.add_box(0, 0, 0, 1, 1, 1)
    corners = [circshift([0.5, a, b], normal - 1) for (a, b) in ((u[1], v[1]), (u[2], v[1]), (u[2], v[2]), (u[1], v[2]))]
    p = [occ.add_point(x...) for x in corners]
    sheet = occ.add_plane_surface([occ.add_curve_loop([occ.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4])])
    fragment(V(1), S(sheet))
    name(f) = (b = A.model.get_bounding_box(2, f); a = findfirst(k -> b[k+3] - b[k] < 1e-5, 1:3); "xyz"[a] * ("0", "m", "1")[round(Int, b[a] + b[a+3])+1])
    return join((join(name.(abs.(faces)), " ") for faces in bnds(3)), " | ")
end
@testset "face order of a box cut by a sheet" begin
    inside, low, high, full = (0.3, 0.7), (-0.2, 0.6), (0.4, 1.2), (-0.2, 1.2)
    for (normal, u, v, order) in ((3, inside, inside, "x0 y0 z1 y1 z0 x1"), (3, low, inside, "x0 y0 z1 z0 y1 x1"),
            (3, low, low, "x0 y0 z0 y1 z1 x1"), (3, low, high, "x0 y0 z1 z0 y1 x1"), (3, high, low, "x0 y0 z1 y1 z0 x1"),
            (3, full, low, "x0 y0 z0 y0 y1 z1 x1"), (3, full, high, "x0 y0 z1 z0 y1 y1 x1"),
            (3, full, full, "x0 y0 zm y1 z0 x1 | x0 y0 z1 y1 zm x1"), (2, low, low, "x0 y0 z1 z0 y1 x1"),
            (2, full, low, "x0 z1 x0 z0 y0 x1 y1"), (1, full, full, "x0 y0 z1 y1 z0 xm | y0 z0 x1 z1 xm y1"))
        @test face_order(normal, u, v) == order
    end
end

@testset "sheets across the wall of two boxes" begin
    boxes() = (fresh(); occ.add_box(0, 0, 0, 1, 1, 1); occ.add_box(1, 0, 0, 1, 1, 1))
    boxes(); occ.add_rectangle(0.3, 0.2, 0.5, 1.4, 0.6; tag=20); fragment(V(1, 2), S(20))
    @test bnds(2, 1:13) == [[1, 4, -3, 2], [3, 7, 6, 5], [-8, 11, 10, -9], [-12, 8, 14, -13], [-9, 14, 16, -15], [-17, 10, 15, -18],
        [-11, 12, 19, -17], [-13, 19, 18, -16], [-20, 13, 22, -21], [-19, 20, 24, -23], [-16, 22, 26, -25], [-23, 18, 25, -27], [-21, 24, 27, -26]]
    @test bnds(3) == [[-3, -4, 5, 6, -7, 8], [-8, -9, -10, 11, 12, 13]]
    @test points((7, 8, 17, 18)) == [[0, 0, 1], [0, 0, 0], [2, 1, 0], [2, 1, 1]]
    # across the boxes' common edge
    boxes(); occ.add_rectangle(0.8, -0.2, 0.5, 0.3, 0.3; tag=20); fragment(V(1, 2), S(20))
    @test bnds(2, 1:5) == [[1, 5, 4, -3, -2], [6, 2, -8, 7], [3, 10, 9, 8], [-11, 14, 13, -12], [-15, 11, 17, -18, -16]]
    @test points((9, 10, 13, 14)) == [[0, 0, 1], [0, 0, 0], [1, 0, 0], [1, 0, 1]]
end

# baffles.geo: sheets inside, across a side, across both boxes and outside.
# Each piece inside a volume is embedded in it, and each cut line inside a
# face is embedded in that face.
@testset "baffles.geo" begin
    fresh(); occ.add_box(0, 0, 0, 1, 1, 1); occ.add_box(1, 0, 0, 1, 1, 1)
    for (t, corner) in ((17, (0.4, 0.7, 0.2)), (18, (-0.2, 0.3, 0.5)), (19, (0.8, -0.2, 0.5)), (20, (0.3, 0.3, 0.5)))
        occ.add_rectangle(corner..., 0.3, 0.3; tag=t)
    end
    @test fragment(V(1, 2), S(17:20...)) == ([V(1, 2); S(17, 21:25..., 20, 26:31..., 17, 20, 32:36...)],
        [V(1), V(2), S(17), S(21, 22), S(23, 24, 25), S(20)])
    @test counts() == [34, 46, 18, 2]
    @test bnds(3) == [[-26, -27, 28, -29, 30, 31], [-31, -32, -33, 34, 35, 36]]
    @test bnds(2, 22:36) == [[43, 47, 46, 45], [48, 52, 51, -50, -49], [53, 49, -55, 54], [50, 57, 56, 55], [-58, 60, 61, -59],
        [-62, 58, 64, -65, -63], [-59, 64, 67, -66], [-60, 62, 69, -68], [-68, 61, 66, -70], [-63, 69, 70, -67, -65],
        [-71, 63, 65, 73, -72], [-69, 71, 75, -74], [-74, 70, 77, -76], [-67, 73, 78, -77], [-72, 75, 76, -78]]
    @test points((47, 48, 57, 58)) == [[0, 0, 1], [0, 0, 0], [2, 1, 0], [2, 1, 1]]
    @test A.mesh.get_embedded(3, 1) == S(17, 22, 24, 20) && A.mesh.get_embedded(3, 2) == S(25)
    @test sum(length(A.mesh.get_embedded(2, f)) for f in 26:36) == 5
    @test A.mesh.get_embedded(2, 32) == [(1, 50)]
    # the embedded edge has an exact pcurve on the wall, not projected points
    @test A.model.reparametrize_on_surface(1, 50, [0.058333333333333334, 0.0916666666666667], 32) ==
        [0.5, 0.03333333333333342, 0.5, 0.06666666666666679]
end

# A rebuilt sheet keeps its edge order, with the common edge in the place of
# its own.
@testset "abutting rectangles" begin
    function sheets(corners, objects, tools)
        fresh()
        for c in corners
            occ.add_rectangle(c..., 0, 1, 1)
        end
        out, images = fragment(S(objects...), S(tools...))
        @test images == [S(t) for t in (objects..., tools...)] && out == S(objects..., tools...)
    end
    sheets(((0, 0), (1, 0)), (1,), (2,))
    @test bnds(2) == [1:4, [5, 6, 7, -2]] && bnds(1) == [[1, 2], [2, 3], [3, 4], [4, 1], [2, 5], [5, 6], [6, 3]]
    @test points(1:6) == [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0], [2, 1, 0]]
    sheets(((0, 0), (1, 0)), (2,), (1,))
    @test bnds(2) == [[5, -4, 6, 7], 1:4] && bnds(1, 5:7) == [[5, 1], [4, 6], [6, 5]]
    @test points(5:6) == [[0, 0, 0], [0, 1, 0]]
    sheets(((0, 0), (1, 0.5)), (1,), (2,))             # half an edge in common
    @test counts() == [8, 9, 2, 0] && bnds(2) == [1:5, [6, 7, 8, 9, -3]]
    @test bnds(1, (3, 9)) == [[3, 4], [8, 4]] && point(3) == [1, 0.5, 0]
    sheets(((0, 0), (1, 0), (0, 1)), (1, 2), (3,))
    @test counts() == [8, 10, 3, 0] && bnds(2) == [1:4, [5, 6, 7, -2], [-3, 8, 9, 10]]
    @test bnds(1, (8, 10)) == [[3, 7], [8, 4]]
end

# A sheet's pieces come as its own edges meet them, then as the other operands'
# edges do, last operand first, the piece inside that operand first.
@testset "overlapping sheets" begin
    fresh(); fragment(S(occ.add_rectangle(0, 0, 0, 1, 1)), S(occ.add_disk(1, 0.5, 0, 0.3, 0.3)))
    @test points(1:3) ≈ [[0, 1, 0], [0, 0, 0], [1, 1, 0]] atol = 1e-12
    @test bnds(2, (1, 3)) == [[1, 6, 5, -4, 3, 2], [8, 9, -7]]
    # extrude.geo and simple3.geo: a square, a smaller one inside, and a disk
    for (order, images, centers) in (((1, 2, 3), [1:4, [4, 3], [5, 2, 3]], [(0.45, 0.43), (0.6, 0.62), (0.37, 0.42), (0.33, 0.28), (1.04, 0.6)]),
            ((1, 3, 2), [1:4, [5, 2, 4], [3, 4]], [(0.45, 0.43), (0.6, 0.62), (0.33, 0.28), (0.37, 0.42), (1.04, 0.6)]),
            ((2, 1, 3), [1:2, [3, 4, 2, 1], [5, 4, 2]], [(0.33, 0.28), (0.37, 0.42), (0.45, 0.43), (0.6, 0.62), (1.04, 0.6)]))
        fresh()
        occ.add_rectangle(0, 0, 0, 1, 1); occ.add_rectangle(0.2, 0.2, 0, 0.3, 0.3); occ.add_disk(0.6, 0.6, 0, 0.5, 0.3)
        @test fragment(S(order[1]), S(order[2:3]...))[2] == [S(i...) for i in images]
        @test [occ.get_center_of_mass(2, t)[k] for t in 1:5, k in 1:2] ≈ [c[k] for c in centers, k in 1:2] atol = 6e-3
        order == (1, 2, 3) || continue
        @test bnds(2) == [[1, 10, 9, -8, -7, -6, -5, -4, 3, 2], [8, 14, 4, -13, -12, -11], [15, 11, 12, 13], [7, -15, 5, 6], [16, 17, -14]]
        @test bnds(1) == [[1, 2], [3, 1], [4, 3], [4, 5], [5, 6], [6, 7], [7, 8], [8, 9], [10, 9], [2, 10], [8, 11], [11, 12],
            [12, 5], [9, 4], [5, 8], [9, 13], [13, 4]]
        @test points(1:13) ≈ [[0, 1, 0], [0, 0, 0], [1, 1, 0], [1, 0.78, 0], [0.2, 0.42, 0], [0.2, 0.2, 0], [0.5, 0.2, 0], [0.5, 0.30606, 0],
            [1, 0.42, 0], [1, 0, 0], [0.5, 0.5, 0], [0.2, 0.5, 0], [1.1, 0.6, 0]] atol = 1e-4
    end
end
