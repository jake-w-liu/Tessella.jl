# `model.occ.offset_curve`, `add_thick_solid` and `defeature` against Gmsh
# 4.15.2 (`BRepOffsetAPI_MakeOffset`, `MakeThickSolid`, `BRepAlgoAPI_Defeature`).
const A = Tessella.API
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
points(P) = [occ.add_point(p...) for p in P]
closed(p) = [occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p)]
polygon(P...) = occ.add_curve_loop(closed(points([(x, y, 0) for (x, y) in P])))
mass(d, t) = occ.get_mass(d, t)
counts() = (occ.synchronize(); [length(A.model.get_entities(d)) for d in 0:3])
function unchanged(message, call)
    kernel = A._with_model(m -> m.occ_kernel); before = deepcopy(kernel)
    @test_throws message call()
    @test kernel == before
end

const SQUARE = ((0, 0), (1, 0), (1, 1), (0, 1))
function filleted_square()               # a loop keeps the curves it was built from
    l = closed(points([(x, y, 0) for (x, y) in SQUARE]))
    w = occ.add_curve_loop(l)
    occ.fillet_2d(l[1], l[2], 0.2)
    return w
end
function half_disk()
    a, c, b = points(((0, -1, 0), (0, 0, 0), (0, 1, 0)))
    return occ.add_curve_loop([occ.add_line(a, b), occ.add_circle_arc(b, c, a)])
end
circle(r) = occ.add_curve_loop([occ.add_circle(0, 0, 0, r)])
# A positive offset grows a loop, wound either way, with arcs about its corners.
@testset "$name offset by $offset" for (name, build, offset, kinds, len, box, centers) in (
        ("square", () -> polygon(SQUARE...), -0.1, "LLLL", 3.2, (0.1, 0.1, 0.9, 0.9), []),
        ("square", () -> polygon(SQUARE...), 0.1, "LCLCLCLC", 4 + 0.2π, (-0.1, -0.1, 1.1, 1.1), [(1, 0), (1, 1), (0, 1), (0, 0)]),
        ("clockwise square", () -> polygon(reverse(SQUARE)...), 0.1, "LCLCLCLC", 4 + 0.2π, (-0.1, -0.1, 1.1, 1.1), nothing),
        ("filleted square", filleted_square, -0.1, "LLLL", 3.2, (0.1, 0.1, 0.9, 0.9), []),
        ("filleted square", filleted_square, 0.1, "LCLCLCLC", 4 + 0.2π, (-0.1, -0.1, 1.1, 1.1), nothing),
        ("circle", () -> circle(2), -0.5, "C", 3π, (-1.5, -1.5, 1.5, 1.5), [(0, 0)]),
        ("circle", () -> circle(2), 0.5, "C", 5π, (-2.5, -2.5, 2.5, 2.5), [(0, 0)]),
        ("half disk", half_disk, 0.1, "LCCC", 2 + 1.1π + 0.1π, (-0.1, -1.1, 1.1, 1.1), [(0, 1), (0, 0), (0, -1)]),
        # the inner corner at (1/2, 1/2) is rounded inwards
        ("L", () -> polygon((0, 0), (1, 0), (1, 1), (0.5, 1), (0.5, 0.5), (0, 0.5)), -0.1, nothing, 3 + 0.05π,
            (0.1, 0.1, 0.9, 0.9), [(0.5, 0.5)]))
    fresh()
    out = occ.offset_curve(build(), offset); occ.synchronize()
    @test all(first.(out) .== 1)
    c = last.(out)
    types = [A.model.get_type(1, t) for t in c]
    kinds === nothing || @test join(first.(types)) == kinds
    @test sum(mass(1, t) for t in c) ≈ len rtol = 1e-12
    ends = [last.(A.model.get_boundary([(1, t)], false, true)) for t in c]
    @test all(ends[i][2] == ends[mod1(i + 1, end)][1] for i in eachindex(ends))
    boxes = reduce(hcat, [collect(occ.get_bounding_box(1, t)) for t in c])
    @test [minimum(boxes[1:2, :]; dims=2); maximum(boxes[4:5, :]; dims=2)] ≈ collect(box) atol = 1e-12
    centers === nothing && continue
    found = map(c[types.=="Circle"]) do t       # x + ρ n
        s = sum(A.model.get_parametrization_bounds(1, t)) / 2
        r = 1 / only(A.model.get_curvature(1, t, s))
        A.model.get_value(1, t, s) + r^2 * A.model.get_second_derivative(1, t, s) / norm(A.model.get_derivative(1, t, s))^2
    end
    @test length(found) == length(centers)
    @test all(isapprox(p, [q..., 0]; atol=1e-6) for (p, q) in zip(found, centers))
end

@testset "rejected offsets change nothing" begin
    fresh()
    l = closed(points(((5, 0, 0), (6, 0, 0), (6, 1, 0))))
    # Gmsh returns the closed contour around an open wire
    open = occ.add_wire(l[1:2])
    a, m, b = points(((-2, 0, 0), (0, 0, 0), (0, 1, 0)))
    oval = occ.add_wire([occ.add_ellipse_arc(a, m, a, b)])
    p = points(((0, 0, 0), (1, 0, 0), (1, 0, 1), (1, 1, 1)))
    bent = occ.add_wire([occ.add_line(p[i], p[i+1]) for i in 1:3])
    for (message, w, offset) in (("Unknown OpenCASCADE curve loop", 999, 0.1), ("open wire", open, 0.1), ("open wire", open, -0.1),
            ("only line and circle", oval, 0.1), ("not planar", bent, 0.1), ("offset swallows", circle(0.05), -0.1))
        unchanged(message, () -> occ.offset_curve(w, offset))
    end
end

# No face excluded offsets the solid itself (it was made a hollow box). The
# rim of an open shell faces like the excluded face; for a box face used
# reversed it was turned inwards.
@testset "thick solids of boxes" begin
    for (size, faces, d, volume, moved) in (((2, 2, 2), Int[], -0.2, 1.6^3, false), ((2, 2, 2), [6], -0.2, 8 - 1.6^2 * 1.8, false),
            ((2, 3, 4), [1], -0.25, 8.6875, false), ((2, 3, 4), [1], -0.25, 8.6875, true), ((2, 3, 4), [6], -0.25, 9.9375, true))
        fresh()
        o = moved ? (1000, -500, 200) : (0, 0, 0)
        occ.add_box(o..., size...)
        moved && occ.rotate([(3, 1)], o..., 1, 1, 0, 0.7)
        @test occ.add_thick_solid(1, faces, d) == 2
        @test mass(3, 2) ≈ volume rtol = 1e-11
        @test counts() == [16, 24, 12, 2]
        @test length(occ.get_surface_loops(2)[1]) == 1
        isempty(faces) && @test collect(occ.get_bounding_box(3, 2)) ≈ [0.2, 0.2, 0.2, 1.8, 1.8, 1.8] atol = 1e-6
    end
end

@testset "thick solids: a prism, tags and errors" begin
    # a right triangle shrinks about its incentre by 1 - d/r
    fresh()
    s = occ.add_plane_surface([polygon((0, 0), (3, 0), (0, 2))])
    v = occ.extrude([(2, s)], 0, 0, 1)[2][2]
    r = (5 - sqrt(13)) / 2
    @test mass(3, occ.add_thick_solid(v, Int[], -0.2)) ≈ 3 * (1 - 0.2 / r)^2 * 0.6 rtol = 1e-12
    fresh()
    occ.add_box(5, 0, 0, 1, 1, 1)
    @test occ.add_thick_solid(1, Int[], -0.1; tag=0) == 2       # unset, like _multiBind
    @test occ.add_thick_solid(1, Int[], -0.1; tag=7) == 7
    @test occ.add_box(0, 0, 0, 1, 1, 1; tag=0) == 0
    rod = occ.add_cylinder(0, 0, 0, 0, 0, 2, 1)
    # Gmsh rounds outward offsets with cylinders and spheres
    for (message, volume, faces, d, options) in (
            ("already exists", 1, Int[], -0.1, (; tag=0)), ("already exists", 1, [6], -0.1, (; tag=1)),
            ("outward", 1, [6], 0.2, (;)), ("outward", 1, Int[], 0.2, (;)), ("planar", rod, Int[], -0.1, (;)),
            ("unknown", 99, Int[], -0.1, (;)), (ArgumentError, 1, Int[], 0.0, (;)), ("not a face", 1, [99], -0.1, (;)))
        unchanged(message, () -> occ.add_thick_solid(volume, faces, d; options...))
    end
end

# The volume is released before the healed solid is bound above the remaining
# maxima, listed for shells, wires, points, curves, faces and volumes.
@testset "defeature" begin
    for (extra, maxima, n, v) in ((false, [1, 6, 8, 12, 6, 1], [8, 12, 6, 1], 1), (true, [3, 24, 32, 48, 23, 3], [16, 24, 12, 2], 3))
        fresh()
        occ.fuse([(3, occ.add_box(0, 0, 0, 1, 1, 1))], [(3, occ.add_box(0.3, 0.3, 1, 0.4, 0.4, 0.4))])
        extra && occ.add_box(5, 0, 0, 1, 1, 1)
        @test mass(3, 1) ≈ 1.064 rtol = 1e-12
        boss = [f for (_, f) in occ.get_entities(2) if occ.get_center_of_mass(2, f)[3] > 1.0001]
        @test occ._defeature_volumes([1], boss) == [(3, v)]
        @test counts() == n && [occ.get_max_tag(d) for d in -2:3] == maxima
        @test mass(3, v) ≈ 1 rtol = 1e-12
    end
    fresh()
    occ.add_box(0, 0, 0, 1, 1, 1)
    for (message, volumes, faces) in (("unknown", [(3, 99)], [1]), ("not a face", [(3, 1)], [99]), ("no faces", [(3, 1)], Int[]),
            (ArgumentError, [(3, 1)], [6]))         # the other planes close no solid
        unchanged(message, () -> occ.defeature(volumes, faces))
    end
end
