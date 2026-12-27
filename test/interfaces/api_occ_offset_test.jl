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
            ("not a face", rod, [1], -0.1, (;)), ("finite", rod, Int[], NaN, (;)),
            ("unknown", 99, Int[], -0.1, (;)), (ArgumentError, 1, Int[], 0.0, (;)), ("not a face", 1, [99], -0.1, (;)))
        unchanged(message, () -> occ.add_thick_solid(volume, faces, d; options...))
    end
end

# For an outward offset each closed end adds the disk swept up to
# the quarter-circle join. Its volume is the integral of
# π (1 + sqrt(d² - z²))² from z = 0 to d.
@testset "cylindrical offset d=$d, openings=$openings" for d in (-0.2, 0.2), openings in (Int[], [2], [2, 3])
    fresh()
    v = occ.add_cylinder(0, 0, 0, 0, 0, 2, 1)
    cap = d < 0 ? π * (1 + d)^2 * d : π * (d + π * d^2 / 2 + 2d^3 / 3)
    offset = 2π * (1 + d)^2 + (2 - length(openings)) * cap
    want = isempty(openings) ? offset : abs(offset - 2π)
    @test occ.add_thick_solid(v, openings, d; tag=47) == 47
    @test mass(3, 47) ≈ want rtol = 1e-12
    @test mass(3, v) ≈ 2π rtol = 1e-12
    joins = d > 0 ? 2 - length(openings) : 0
    @test counts() == [4 + joins, 6 + 2joins, 6 + joins, 2]
    openings == [2] || continue
    occ.remove([(3, v)], true)
    occ.synchronize()
    A.option("Mesh.MeshSizeMax", 0.2)
    A.mesh.generate(3)
    volumes = A.mesh.get_element_qualities(only(A.mesh.get_elements(3)[2]), "volume")
    @test minimum(volumes) > 0
    @test sum(volumes) ≈ want rtol = 0.02
end

@testset "offset of a solid of revolution, d=$d" for d in (-0.1, 0.1)
    fresh()
    sphere = occ.add_sphere(0, 0, 0, 1)
    @test mass(3, occ.add_thick_solid(sphere, Int[], d)) ≈ 4π / 3 * (1 + d)^3 rtol = 1e-12
    fresh()
    torus = occ.add_torus(0, 0, 0, 2, 0.5)
    @test mass(3, occ.add_thick_solid(torus, Int[], d)) ≈ 4π^2 * (0.5 + d)^2 rtol = 1e-12
    unchanged("collapses", () -> occ.add_thick_solid(torus, Int[], -0.5))
    unchanged("collapses", () -> occ.add_thick_solid(torus, Int[], 1.5))
    fresh()
    # A sloping wall shifts by d along its normal.
    cone = occ.add_cone(0, 0, 0, 0, 0, 2, 1, 0.5)
    r = d * hypot(1, 0.25)
    frustum(a,b) = 2π / 3 * (a^2 + a*b + b^2)
    @test mass(3, occ.add_thick_solid(cone, [2, 3], d)) ≈
        abs(frustum(1+r, 0.5+r) - frustum(1, 0.5)) rtol = 1e-12
    fresh()
    # The inner wall of a tube moves in the opposite direction.
    tube = last(only(occ.cut([(3, occ.add_cylinder(0, 0, 0, 0, 0, 2, 1))],
                             [(3, occ.add_cylinder(0, 0, -1, 0, 0, 4, 0.5))])[1]))
    @test mass(3, occ.add_thick_solid(tube, Int[], d)) ≈
        (d < 0 ? 2.544690049 : 7.216627537) atol = 1e-9  # Gmsh, absolute volumes
end

@testset "a turned cylinder and two rounded openings" begin
    fresh()
    a = occ.add_cylinder(10, -3, 25, 1, 1, sqrt(2), 1)
    @test mass(3, occ.add_thick_solid(a, Int[], -0.2)) ≈ π * 0.8^2 * 1.6 rtol = 1e-12
    fresh()
    a = last(only(occ.fillet([occ.add_cylinder(0, 0, 0, 0, 0, 2, 1)], [1, 3], [0.25])))
    occ.synchronize()
    ends = [f for (_, f) in occ.get_entities(2) if A.model.get_type(2, f) == "Plane"]
    b = occ.add_thick_solid(a, ends, 0.1)
    @test mass(3, b) ≈ 1.369061318 atol = 1e-9  # Gmsh
    @test collect(occ.get_center_of_mass(3, b)) ≈ [0, 0, 1] atol = 1e-12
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

# Features with curved faces, and gaps that the faces around them grow over: volumes, and
# points, curves and surfaces as many as in Gmsh 4.15.2 (with Geometry.OCCAutoFix=0, without
# which it finds no faces of a blend).
box(o...; size=(1, 1, 1)) = occ.add_box(o..., size...)
rod(o...; along=(0, 0, 3), r=0.2) = occ.add_cylinder(o..., along..., r)
cut(v, w...) = last(only(occ.cut([(3, v)], [(3, t) for t in w])[1]))
fuse(v, w...) = last(only(occ.fuse([(3, v)], [(3, t) for t in w])[1]))
faces(v, ok) = (occ.synchronize(); [t for (_, t) in A.model.get_boundary([(3, v)], false, false)
    if ok(A.model.get_type(2, t), occ.get_center_of_mass(2, t), mass(2, t))])
edges(ok) = (occ.synchronize(); [t for (_, t) in occ.get_entities(1) if ok(A.model.get_type(1, t), occ.get_center_of_mass(1, t))])
blend(v, r, ok) = last(only(occ.fillet([v], edges(ok), [r])))
curved(kind, c, area) = kind != "Plane"
defeatures = (
    ("a hole", () -> cut(box(0, 0, 0), rod(0.5, 0.5, -1)), curved, 1, [8, 12, 6]),
    ("a slot with round ends", () -> cut(box(0, 0, 0), fuse(box(0.3, 0.4, -1; size=(0.4, 0.2, 3)),
        rod(0.3, 0.5, -1; r=0.1), rod(0.7, 0.5, -1; r=0.1))),
        (k, c, a) -> 0.15 < c[1] < 0.85 && 0.35 < c[2] < 0.65 && 0.4 < c[3] < 0.6, 1, [8, 12, 6]),
    ("a counterbore", () -> cut(box(0, 0, 0), rod(0.5, 0.5, -1; r=0.15), rod(0.5, 0.5, 0.6; r=0.3)),
        (k, c, a) -> k == "Cylinder" && c[3] > 0.6 || abs(c[3] - 0.6) < 1e-9, 1 - 0.15^2 * π, [10, 15, 7]),
    ("the foot of a boss", () -> blend(fuse(box(0, 0, 0), rod(0.5, 0.5, 1; along=(0, 0, 0.4))), 0.05,
        (k, c) -> k == "Circle" && c[3] < 1.1), (k, c, a) -> k == "Torus", 1 + 0.4 * 0.2^2 * π, [10, 15, 8]),
    ("one fillet", () -> blend(box(0, 0, 0), 0.1, (k, c) -> c == (0.5, 0, 1)), curved, 1, [8, 12, 6]),
    ("three fillets", () -> blend(box(0, 0, 0), 0.1, (k, c) -> sum(c) ≈ 0.5), curved, 1, [8, 12, 6]),
    ("twelve fillets", () -> blend(box(0, 0, 0), 0.1, (k, c) -> true), curved, 1, [8, 12, 6]),
    ("a hole through an edge", () -> cut(box(0, 0, 0), rod(0.5, -0.5, 1.5; along=(0, 2, -2))), curved, 1, [8, 12, 6]),
    ("a rod with a hole across its seam", () -> cut(rod(0, 0, 0; along=(0, 0, 2), r=0.5), rod(-2, 0, 1; along=(4, 0, 0))),
        (k, c, a) -> k == "Cylinder" && a < 1.3, π / 2, [2, 3, 3]),
    ("a ball with a flat", () -> cut(occ.add_sphere(0, 0, 0, 1), box(-2, -2, 0.7; size=(4, 4, 4))), (k, c, a) -> k == "Plane", 4π / 3, [2, 3, 1]),
    ("a groove around a rod", () -> cut(rod(0, 0, 0; along=(0, 0, 2), r=0.5), cut(rod(0, 0, 0.8; along=(0, 0, 0.3), r=1), rod(0, 0, 0.5; r=0.4))),
        (k, c, a) -> 0.7 < c[3] < 1.2, π / 2, [2, 3, 3]),
    # the wall loses the corner that the filled blend covers
    ("a fillet that ends at a wall", () -> (v = fuse(box(0, 0, 0), box(1, -1, -1; size=(1, 3, 3)));
        blend(v, 0.1, (k, c) -> c == (0.5, 0, 1))), curved, 10, [16, 24, 11]))
@testset "defeature $name" for (name, build, picked, volume, n) in defeatures
    fresh(); v = build()
    out = last(only(occ._defeature_volumes([v], faces(v, picked))))
    @test mass(3, out) ≈ volume rtol = 1e-7
    @test counts() == [n; 1]
end
