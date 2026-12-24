# Booleans of solids with curved faces. Counts, tags and orders are Gmsh
# 4.15.2's; measures are closed forms unless noted. Two cylinders have a file
# of their own (api_occ_boolean_cylinders_test.jl).
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
counts() = [length(A.model.get_entities(d)) for d in 0:3]
mass(d, t) = occ.get_mass(d, t)
masses(out) = Float64[mass(e...) for e in out if e[1] == 3]
center(d, t) = collect(occ.get_center_of_mass(d, t))
box(d, t) = collect(A.model.get_bounding_box(d, t))
V(t...) = [(3, x) for x in t]
faces(kind) = [t for (_, t) in A.model.get_entities(2) if A.model.get_type(2, t) == kind]
make(shape) = getproperty(occ, Symbol(:add_, shape[1]))(shape[2:end]...)
function boolean(op, objects, tools=[])
    result = getproperty(occ, op)(objects, tools); occ.synchronize()
    return result
end
# `op` on two new shapes
pair(op, a, b) = (fresh(); boolean(op, [(3, make(a))], [(3, make(b))]))
# The faces of a solid use each edge twice, but for the point at a pole.
function closed(solid)
    open = A.model.get_boundary(A.model.get_boundary([solid], false, true, false), true, true, false)
    return all(e -> mass(1, abs(e[2])) < 1e-12, open)
end

const CUBE = (:box, -1, -1, -1, 2, 2, 2)
const HALF_RING = π^2 * 0.5 * 0.2^2
# one case per past defect; `area` is that of all faces, `face` of one type
const CASES = (
    # the disk in x = 1 has no vertex at its extremes
    (name="sphere cap", op=:intersect, a=CUBE, b=(:sphere, 1, 0.05, 0.1, 0.45), out=V(1), masses=[2π * 0.45^3 / 3], box=[0.55, -0.4, -0.35, 1, 0.5, 0.55]),
    # the kept wall starts above the cylinder's own base
    (name="clipped cylinder", op=:intersect, a=CUBE, b=(:cylinder, 0.03, 0.02, -1.6, 0, 0, 3.2, 0.245), out=V(1), masses=[2π * 0.245^2],
     face=("Cylinder", 4π * 0.245), center=[0.03, 0.02, 0]),
    # a box face through both poles: two meridians with the same ends
    (name="hemisphere", op=:intersect, a=(:sphere, 0, 0, 0, 1), b=(:box, 0, -2, -2, 4, 4, 4), out=V(1), counts=[2, 7, 3, 1], masses=[2π / 3], area=3π),
    # the half of a great circle that is not the seam
    (name="sphere on a corner", op=:cut, a=(:box, 0, 0, 0, 2, 1, 1), b=(:sphere, 2, 1, 1, 0.5), out=V(1), masses=[2 - π / 48], faces=7),
    # equator, seam and a meridian into the pole
    (name="octant", op=:intersect, a=(:box, 0, 0, 0, 2, 2, 2), b=(:sphere, 0, 0, 0, 1.5), out=V(1), images=[V(1), V(1)], counts=[4, 7, 4, 1],
     masses=[π * 1.5^3 / 6], face=("Sphere", π * 1.5^2 / 2), box=[0, 0, 0, 1.5, 1.5, 1.5], center=fill(0.5625, 3)),
    # rays left the 7/8 of a sphere by a period
    (name="corner in a sphere", op=:fragment, a=(:box, 0, 0, 0, 1, 1, 1), b=(:sphere, 1, 1, 1, 0.5), out=V(1, 2, 3), masses=[1 - π / 48, π / 48, 7π / 48]),
    # sections beyond the tube's own seam
    (name="torus across both seams", op=:fragment, a=CUBE, b=(:torus, 1, 0, 0, 0.5, 0.2), out=V(1, 2, 3), counts=[11, 18, 11, 3],
     masses=[8 - HALF_RING, HALF_RING, HALF_RING]),
    # the tool's end lies in the apex of the cone beyond the frustum
    (name="drilled frustum", op=:cut, a=(:cone, 0, 0, 0, 0, 0, 1, 0.6, 0.2), b=(:cylinder, 0, 0, -0.5, 0, 0, 2, 0.3), out=V(1), counts=[3, 5, 3, 1],
     masses=[0.75π * (0.6^2 + 0.6 * 0.3 + 0.3^2) / 3 - 0.75π * 0.3^2]),
    # a cone on its tip touches the box in a point
    (name="cone on its tip", op=:fragment, a=(:cone, 0, 0, 1, 0, 0, 1, 0, 0.5), b=(:box, -1, -1, 0, 2, 2, 1), out=V(1, 2), counts=[10, 15, 8, 2], masses=[π / 12, 4]),
    # A ball or cylinder that touches its box in points and lines
    (name="inscribed ball", op=:cut, a=CUBE, b=(:sphere, 0, 0, 0, 1), out=V(1), masses=[8 - 4π / 3]),
    (name="inscribed ball", op=:fragment, a=CUBE, b=(:sphere, 0, 0, 0, 1), out=V(3, 2), masses=[8 - 4π / 3, 4π / 3]),
    (name="ball in a tube", op=:cut, a=(:cylinder, 0, 0, -2, 0, 0, 4, 1), b=(:sphere, 0, 0, 0, 1), out=V(1, 2), counts=[5, 9, 6, 2], masses=[4π / 3, 4π / 3]),
    (name="ball in a tube", op=:fragment, a=(:cylinder, 0, 0, -2, 0, 0, 4, 1), b=(:sphere, 0, 0, 0, 1), out=V(3, 4, 2), counts=[5, 9, 6, 3], masses=fill(4π / 3, 3)),
    (name="inscribed cylinder", op=:cut, a=(:box, 0, 0, 0, 2, 2, 1), b=(:cylinder, 1, 1, -0.5, 0, 0, 2, 1), out=V(1:4...), counts=[16, 32, 20, 4], masses=fill(1 - π / 4, 4)),
    (name="inscribed cylinder", op=:fuse, a=(:box, 0, 0, 0, 2, 2, 1), b=(:cylinder, 1, 1, -0.5, 0, 0, 2, 1), out=V(1), counts=[18, 32, 16, 1], masses=[4 + π]),
    (name="inscribed cylinder", op=:intersect, a=(:box, 0, 0, 0, 2, 2, 1), b=(:cylinder, 1, 1, -0.5, 0, 0, 2, 1), out=V(1), counts=[8, 12, 6, 1], masses=[π]),
    (name="inscribed cylinder", op=:fragment, a=(:box, 0, 0, 0, 2, 2, 1), b=(:cylinder, 1, 1, -0.5, 0, 0, 2, 1), out=V(1:7...), counts=[18, 36, 26, 7],
     masses=[1 - π / 4, 1 - π / 4, π, 1 - π / 4, 1 - π / 4, π / 2, π / 2]))
@testset "$(c.op): $(c.name)" for c in CASES
    out, images = pair(c.op, c.a, c.b)
    @test out == c.out && issetequal(A.model.get_entities(3), out)
    @test masses(out) ≈ c.masses rtol = 1e-9
    @test all(closed, out)
    haskey(c, :images) && @test images == c.images
    haskey(c, :counts) && @test counts() == c.counts
    haskey(c, :faces) && @test counts()[3] == c.faces
    haskey(c, :area) && @test sum(mass(e...) for e in A.model.get_entities(2)) ≈ c.area rtol = 1e-12
    haskey(c, :face) && @test mass(2, only(faces(c.face[1]))) ≈ c.face[2] rtol = 1e-12
    haskey(c, :center) && @test center(3, 1) ≈ c.center atol = 1e-12
    if haskey(c, :box)
        @test box(3, 1) ≈ c.box atol = 1e-9
        @test collect(occ.get_bounding_box(3, 1)) ≈ c.box atol = 1e-9
    end
    if c.name == "octant"          # the pole's edge is a quarter of the turn
        lo, hi = A.model.get_parametrization_bounds(1, 7)
        @test hi - lo ≈ [π / 2]
        @test center(2, only(faces("Sphere"))) ≈ fill(0.75, 3) rtol = 1e-12
    end
end

# A box and a cylinder across the box's corner, whole (its seam inside the
# box) and a quarter of it.
@testset "a box and a cylinder of angle $angle: $op" for (angle, common) in ((2π, 1.3907963267948966), (π / 2, 0.9799219123544154)),
        (op, swap, n, total) in ((:intersect, false, 1, common), (:intersect, true, 1, common), (:cut, true, nothing, angle - common),
                                 (:fuse, false, 1, 12 + angle - common), (:fragment, false, 3, 12 + angle - common))
    fresh()
    b, k = [(3, occ.add_box(0.3, -0.3, -0.3, 2, 2, 3))], [(3, occ.add_cylinder(0, 0, 0, 0, 0, 2, 1; angle))]
    out, _ = swap ? boolean(op, k, b) : boolean(op, b, k)
    n === nothing || @test length(out) == n
    @test all(closed, out)
    @test sum(masses(out)) ≈ total rtol = 1e-12
end

# A solid with a hole's rim as operand: its plane faces carry reversed pcurves.
@testset "a drilled box again" begin
    hole = 0.16π
    drilled() = (@test masses(pair(:cut, (:box, 0, 0, 0, 1, 1, 1), (:cylinder, 0.5, 0.5, 0, 0, 0, 1, 0.4))[1]) ≈ [1 - hole] rtol = 1e-12)
    drilled()
    out, images = boolean(:cut, V(1), [(3, occ.add_box(-0.5, -0.5, -0.5, 1, 2, 2))])
    @test images == [out, []]
    @test masses(out) ≈ [0.5 - hole / 2] rtol = 1e-12
    @test box(only(out)...) ≈ [0.5, 0, 0, 1, 1, 1] atol = 1e-9
    drilled()
    out, images = boolean(:fragment, V(1), [(3, occ.add_box(0.5, 0, 0, 1, 1, 1))])
    @test length.(images) == [2, 3] && issetequal(union(images...), out) && length(out) == 4
    order = sortperm(out; by=e -> box(e...))
    @test [box(e...) for e in out[order]] ≈ [[0, 0, 0, 0.5, 1, 1], [0.5, 0, 0, 1, 1, 1], [0.5, 0.1, 0, 0.9, 0.9, 1], [1, 0, 0, 1.5, 1, 1]] atol = 1e-9
    @test masses(out[order]) ≈ [0.5 - hole / 2, 0.5 - hole / 2, hole / 2, 0.5] rtol = 1e-12
end

# A ball resting on a box face or touching it from inside: no section curve.
# The contact point is an internal vertex of the face, which makes the box a
# new shape (faces 8 to 13).
const BALL = 4π * 0.3^3 / 3
@testset "$op: a ball touching a box face at z = $z" for (z, op, out, images, m, n, box_faces) in (
        (1.3, :fuse, V(3, 2), [[], V(2)], [8, BALL], [10, 15, 7, 2], 8:13), (1.3, :fragment, V(1, 2), [V(1), V(2)], [8, BALL], [10, 15, 7, 2], 8:13),
        (1.3, :cut, V(1), [V(1), []], [8], nothing, 1:6), (1.3, :intersect, [], [[], []], Float64[], [0, 0, 0, 0], nothing),
        (0.7, :fuse, V(1), nothing, [8], nothing, nothing), (0.7, :fragment, V(3, 2), [V(3, 2), V(2)], [8 - BALL, BALL], nothing, nothing),
        (0.7, :cut, V(1), nothing, [8 - BALL], [10, 15, 7, 1], nothing), (0.7, :intersect, V(2), nothing, [BALL], [2, 3, 1, 1], nothing))
    result = pair(op, CUBE, (:sphere, 0, 0, z, 0.3))
    @test result[1] == out
    @test masses(out) ≈ m rtol = 1e-12
    images === nothing || @test result[2] == images
    n === nothing || @test counts() == n
    box_faces === nothing || @test sort(abs.(last.(A.model.get_boundary(out[1:1], false, true)))) == box_faces
    if (z, op) == (0.7, :cut)
        points = reduce(vcat, A.mesh.get_embedded(2, f) for (_, f) in A.model.get_entities(2))
        @test only(points)[1] == 0
        @test A.model.get_value(only(points)..., Float64[]) ≈ [0, 0, 1] rtol = 1e-12
    end
end

# Two bodies in general position, one pair per past defect. The pieces of each
# body fill it. Gmsh has the same counts, but returns the last two tori uncut,
# although they share a volume of 0.13.
volume(s, x, y, z, a...) = s == :sphere ? 4π / 3 * a[1]^3 : s == :torus ? 2π^2 * a[1] * a[2]^2 :
    π * hypot(a[1:3]...) * (s == :cylinder ? a[4]^2 : (a[4]^2 + a[4] * a[5] + a[5]^2) / 3)
@testset "$name" for (name, a, b, n) in (
        ("a section beyond both seams of a torus", (:torus, 0.2, 0.42, -0.1, 0.72, 0.22), (:torus, -0.24, 0.15, -0.24, 0.92, 0.2), [12, 24, 12, 3]),
        ("one vertex at a tube's seam", (:torus, 0.48, -0.25, -0.41, 0.73, 0.25), (:sphere, -0.01, -0.34, 0.14, 0.74), [5, 9, 5, 3]),
        ("a rim pierces a curved wall", (:cone, -0.87, 1, -0.51, 1.33, -1.19, 1.25, 0.69, 0.49), (:cylinder, 0.68, -1.15, -1.39, -0.47, 2.02, 2.34, 0.79), [9, 15, 11, 3]),
        ("a section near a pole", (:sphere, -0.1, 0.2, 0.03, 0.54), (:sphere, 0.03, 0.28, 0.12, 0.61), [5, 8, 4, 3]),
        ("a cap across a torus's seam", (:cylinder, 1.03, -0.31, -0.39, -2.11, 1.04, -0.17, 0.7), (:torus, 0.35, -0.41, -0.45, 0.67, 0.4), [10, 19, 11, 3]),
        ("a section smaller than a grid cell", (:cylinder, 0, 0, -1, 0, 0, 2.1, 1), (:sphere, 0.80001 * cos(0.33), 0.80001 * sin(0.33), 0.137, 0.2), [5, 7, 6, 3]),
        ("a seam cut twice by rounding", (:sphere, 0.2838230369643223, -0.45480940761106536, -0.12086629227448342, 0.7710030688039149), (:sphere, 0.044190083181478435, 0.07720273576472347, 0.05920665406285319, 0.48388721292689507), [5, 8, 4, 3]),
        ("a torus touches a cap from outside", (:cone, -2.09, -0.45, -0.5, 3.49, 0, 0, 0.38, 0.71), (:torus, 0.39, 0.36, -0.42, 0.69, 0.32), [5, 9, 8, 3]),
        ("a small region in a torus's corner", (:torus, -0.14, 0.48, -0.31, 0.89, 0.24), (:torus, -0.38, 0.15, -0.08, 0.93, 0.21), [10, 20, 10, 3]))
    out, images = pair(:fragment, a, b)
    @test counts() == n && all(closed, out)
    @test [sum(masses(i)) for i in images] ≈ [volume(a...), volume(b...)] rtol = 3e-7
end

# A single face divides a solid like the body it bounds. The closed sections of
# a sheet were read over 2π instead of their own length, and dropped. A circle
# swept along its normal starts its sections where a cylinder does.
face_of(shape) = (s = make(shape); occ.synchronize(); f = only(faces(shape[1] == :torus ? "Torus" : "Sphere")); occ.remove([(3, s)]); f)
pipe(c, axis, r) = only(t for (d, t) in occ.extrude([(1, occ.add_circle(c..., r; zAxis=collect(axis) ./ hypot(axis...)))], axis...) if d == 2)
@testset "a sheet in a solid: $name" for (name, sheet, solid, n) in (
        ("sphere in a torus", () -> face_of((:sphere, -0.35, 0.36, 0.2, 0.57)), (:torus, -0.13, 0.37, 0.4, 0.71, 0.21), [4, 6, 4, 2]),
        ("torus in a cone", () -> face_of((:torus, 0.296, 0.135, 0.37, 0.624, 0.348)), (:cone, 0.309, 1.742, -0.179, 0, -3.152, 0, 0.631, 0.532), [9, 17, 12, 2]),
        ("pipe in a cylinder", () -> pipe((0.72, -1.45, -0.42), (-2.11, 2.02, 0.78), 0.59), (:cylinder, 0.4, 0.2, -1.19, -1.64, -1.16, 3.13, 0.73), [6, 10, 7, 2]),
        ("pipe in a cone", () -> pipe((0.31, 1.1, 1.06), (-1.233, -2.26, -1.277), 0.673), (:cone, -0.359, -0.146, 1.793, 0, 0, -2.622, 0.704, 0.647), [9, 15, 8, 2]))
    fresh()
    f = sheet(); s = make(solid)
    area, total = mass(2, f), mass(3, s)
    out, images = boolean(:fragment, [(2, f)], [(3, s)])
    @test counts() == n && total ≈ volume(solid...)
    @test sum(masses(out)) ≈ total rtol = 1e-6
    @test sum(mass(e...) for e in images[1]) ≈ area rtol = 1e-6
end

# The box's face runs along the inner edge of the L and on through it. The whole
# section counted as that edge: the flat L stayed in one piece, and the thick
# one gave an open shell.
@testset "an L cut along its inner edge" for (box, parts) in (((1, -1, -1, 3, 4, 2), [2, 1]), ((-1, -1, -1, 2, 4, 2), [1, 2]))
    function ell()
        p = [occ.add_point(x, y, 0) for (x, y) in ((0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2))]
        return occ.add_plane_surface([occ.add_curve_loop([occ.add_line(p[i], p[mod1(i + 1, 6)]) for i in 1:6])])
    end
    thick(f) = only(e for e in occ.extrude([(2, f)], 0, 0, 0.5) if e[1] == 3)
    fresh(); f = ell()
    _, images = boolean(:fragment, [(2, f)], [(3, occ.add_box(box...))])
    @test counts() == [15, 20, 8, 1] && sort([mass(e...) for e in images[1]]) ≈ [1, 2]
    fresh(); l = thick(ell())
    out, _ = boolean(:fragment, [l], [(3, occ.add_box(box...))])
    @test counts() == [22, 35, 18, 3] && all(closed, out)
    for (op, v) in ((:difference, parts[1] / 2), (:intersection, parts[2] / 2), (:union, prod(box[4:6]) + parts[1] / 2))
        fresh(); l = thick(ell()); b = occ.add_box(box...); occ.synchronize()
        @test mass(3, A._with_model(m -> M.boolean_volumes!(m, op, l[2], b))) ≈ v
    end
end

ellipse(e) = occ.add_plane_surface([occ.add_curve_loop([occ.add_ellipse(e...)])])
swept(out) = only(t for (d, t) in out if d == 3)
prism(e, h) = swept(occ.extrude([(2, ellipse(e))], 0, 0, h))
ring() = swept(occ.revolve([(2, ellipse((0.98, 0, 0, 0.51, 0.37)))], 0, 0, 0, 0, 1, 0, 4.23))
# Solids swept from an ellipse. A section with an extruded or revolved wall was
# followed beyond the wall's edge, and a wall closed only round its profile
# lost the sections that crossed its seam.
@testset "a swept ellipse: $name" for (name, a, b, n) in (
        ("two prisms", () -> prism((-0.17, 0.15, -0.03, 0.35, 0.31), 1.97), () -> prism((0.17, 0.19, -0.29, 0.47, 0.31), 1.38), [9, 16, 11, 3]),
        ("a ring at a box's face", ring, () -> occ.add_box(0.9, -0.2, -0.5, 0.6, 0.9, 1.3), [16, 27, 15, 3]),
        ("a ring through a box", ring, () -> occ.add_box(-0.2, 0.1, -2, 1.5, 0.5, 2.4), [16, 27, 15, 3]))
    fresh()
    operands = [(3, a())], [(3, b())]
    volumes = [mass(only(x)...) for x in operands]
    out, images = boolean(:fragment, operands...)
    @test counts() == n && all(closed, out)
    @test [sum(masses(i)) for i in images] ≈ volumes rtol = 1e-7
end

# The section circle passes d from both poles; its start was welded to the seam
# crossing. It starts on the seam, as Gmsh's does.
@testset "a section $d from the poles" for d in (5e-4, 1e-4, 1e-5)
    out, _ = pair(:fragment, (:box, 0, 0, 0, 1, 1, 1), (:sphere, 1 - d, 0.5, 0.5, 0.25))
    h = 0.25 - d; outside = π * h^2 * (0.75 - h) / 3; inside = 4π * 0.25^3 / 3 - outside
    @test out == V(1, 2, 3) && counts() == [12, 19, 10, 3] && all(closed, out)
    @test masses(out) ≈ [1 - inside, inside, outside] rtol = 2e-8
end

# A plane parallel to its axis meets a cone in a hyperbola and a torus in a
# spiric curve; traced sections left the plane faces without a mesh.
@testset "sections of a cone and a torus" begin
    out, _ = pair(:fragment, CUBE, (:cone, 0.8, 0.55, -0.25, 0, 0, 1.2, 0.6, 0.24))
    m = sort(masses(out))
    @test m ≈ [0.174129917, 0.531597457, 7.468402543] rtol = 2e-9
    @test m[1] + m[2] ≈ π * 1.2 * (0.36 + 0.144 + 0.0576) / 3 rtol = 1e-11
    @test counts() == [16, 27, 15, 3]
    out, _ = pair(:cut, CUBE, (:torus, 0.8, 0.55, 0.35, 0.39, 0.21))
    @test masses(out) ≈ [7.789031646176062] rtol = 1e-9
    @test counts() == [14, 21, 7, 1]
    A.option("Mesh.MeshSizeMax", 0.5); A.mesh.generate(2)
    @test all(f -> !isempty(A.mesh.get_elements(2, f[2])[2][1]), A.model.get_entities(2))
end

# compsolid2.geo: the vertex of a closed rim is exactly the end of its curve,
# or the 1-D mesh has two nodes there.
@testset "a sphere across two boxes" begin
    fresh()
    occ.add_box(0, 0, 0, 2, 2, 2); occ.add_sphere(2.2, 1, 1, 0.5); occ.add_box(2, 0, 0, 2, 2, 2)
    boolean(:fragment, V(1, 2, 3))
    rims = filter(c -> allequal(A.model.get_adjacencies(1, c[2])[2]), A.model.get_entities(1))
    @test !isempty(rims)
    for (_, c) in rims
        t = A.model.get_parametrization_bounds(1, c)[1]
        @test A.model.get_value(1, c, t) == A.model.get_value(0, A.model.get_adjacencies(1, c)[2][1], Float64[])
    end
    A.option("Mesh.MeshSizeMax", 0.8); A.mesh.generate(3)
    @test sum(A.mesh.get_element_qualities(reduce(vcat, A.mesh.get_elements(3)[2]), "volume")) ≈ 16 rtol = 1e-9
end

# t18 selects pieces with `Volume In BoundingBox`.
@testset "bounds of the pieces of a box and a sphere" begin
    path = joinpath(mktempdir(), "pieces.geo")
    write(path, """
        SetFactory("OpenCASCADE");
        Box(10) = {2,0,0, 1,1,1};
        Sphere(11) = {1.7,0,0.5, 0.35};
        v() = BooleanFragments { Volume{10}; Delete; }{ Volume{11}; Delete; };
        Geometry.OCCBoundsUseStl = 1;
        eps = 1e-3;
        vin() = Volume In BoundingBox {2-eps,-eps,-eps, 3+eps,1+eps,1+eps};
        Physical Volume(1) = {vin()};
        """)
    fresh(); A.open(path)
    @test counts() == [12, 20, 10, 3] && sort(A.model.get_entities_for_physical_group(3, 1)) == [1, 2]
    r = sqrt(0.35^2 - 0.3^2)
    @test [box(3, t) for t in 1:3] ≈ [[2, 0, 0, 3, 1, 1], [2, 0, 0.5 - r, 2.05, r, 0.5 + r], [1.35, -0.35, 0.15, 2.05, 0.35, 0.85]] atol = 1e-12
end

# slicer.geo: a loft with untrimmed B-spline sides, the quadratic sweep of
# squares 2, 3 and 2 wide. A piece kept the record of the whole patch.
@testset "a loft cut by a plane" begin
    fresh()
    wires = map(((0, 1), (1, 1.5), (2, 1))) do (z, s)
        p = [occ.add_point(s * x, s * y, z) for (x, y) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
        occ.add_wire([occ.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4])
    end
    loft = occ.add_thru_sections(collect(wires))
    @test mass(3, loft[1][2]) ≈ 14.4 rtol = 1e-12
    boolean(:fragment, V(1), [(2, occ.add_rectangle(-3, -3, 0.7, 6, 6))])
    @test masses(A.model.get_entities(3)) ≈ [4.553514, 9.846486] rtol = 1e-9
    @test counts()[[1, 3, 4]] == [20, 12, 2]
    @test count(f -> isapprox(mass(f...), 8.4681; rtol=1e-9), A.model.get_entities(2)) == 1
end

# simple5.geo: a plane's ellipse on a cylinder is cut at the seam only.
@testset "a cylinder cut by tilted disks" begin
    fresh()
    for i in 1:5
        occ.add_disk(0, 0, 0, 1, 1; tag=i)
        occ.rotate([(2, i)], 0, 0, 0, 1, 0, 0, π / 6); occ.translate([(2, i)], 0, 0, i / 5)
    end
    boolean(:fragment, [(3, occ.add_cylinder(0, 0, -0.5, 0, 0, 2, 0.5))], [(2, i) for i in 1:5])
    @test counts() == [12, 18, 18, 6]
end

# The ball joint of a coax pin: a rod along z ends in a ball, another leaves
# along y from its centre. In one operation three operands' faces meet inside
# all three. The volume is exact by inclusion and exclusion.
@testset "a ball joint" for joined in (true, false)
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 0.01848, 0.00152); occ.add_sphere(0, 0, 0.01848, 0.002); occ.add_cylinder(0, 0, 0.01848, 0, 0.00836, 0, 0.00152)
    joint = 2.039933578732133e-7
    pin = joined ? boolean(:fuse, V(1), V(2, 3))[1] : boolean(:fuse, boolean(:fuse, V(1), V(2))[1], V(3))[1]
    @test length(pin) == 1 && counts()[3] == 5 && closed(pin[1])
    @test masses(pin) ≈ [joint] rtol = 1e-7
    joined || continue
    # extended by a thicker rod
    out, _ = boolean(:fuse, pin, [(3, occ.add_cylinder(0, 0.00836, 0.01848, 0, 0.013, 0, 0.00225))])
    @test length(out) == 1 && closed(out[1])
    @test masses(out) ≈ [joint + π * 0.00225^2 * 0.013] rtol = 1e-7
end

# The pin of a coax bend, a quarter torus, inside the cylinders of its fill.
# Its traced sections refine slowly where the contour turns. Volumes are Gmsh's.
@testset "a coax bend in its fill" begin
    fresh()
    R, r, z = 0.004, 0.00152, 0.01848                   # bend, pin, axis of the horizontal leg
    along_z(z0, h, r) = (3, occ.add_cylinder(0, 0, z0, 0, 0, h, r))
    along_y(y0, h, r) = (3, occ.add_cylinder(0, y0, z, 0, h, 0, r))
    function bend()
        t = (3, occ.add_torus(0, R, z - R, R, r; angle=π / 2))
        occ.rotate([t], 0, R, z - R, 0, 1, 0, π / 2); occ.rotate([t], 0, R, z - R, 1, 0, 0, π)
        return t
    end
    out, _ = boolean(:fragment, [bend()], [along_y(-R, 0.01236, 0.00351)])
    @test sort(masses(out)) ≈ [4.1858e-9, 4.1419615e-8, 4.36970907e-7] rtol = 5e-6
    fresh()
    out, _ = boolean(:fragment, [bend()], [along_z(0, 0.02348, 0.00351)])
    @test sort(masses(out)) ≈ [4.185792e-9, 4.1419659e-8, 8.67367532e-7] rtol = 5e-6
    fresh()
    fuse(a, b...) = only(occ.fuse([a], [b...])[1])
    cut(a, b) = only(occ.cut([a], [b])[1])
    turned(rod) = (occ.rotate([rod], 0, 0.02136, z, 0, 1, 0, π / 2); rod)
    pin = fuse(along_z(0, z - R, r), bend(), along_y(R, 0.00436, r))
    pin = fuse(pin, turned(along_y(0.00836, 0.013, 0.00225)))
    fill = fuse(along_z(0, 0.02348, 0.00351), along_y(-R, 0.01236, 0.00351), turned(along_y(0.00836, 0.013, 0.00511)))
    shield = (3, occ.add_box(-0.0065, -0.006, 0, 0.013, 0.02736, 0.024))
    rings = [cut(along_z(z0, h, a), along_z(z0, h, b)) for (z0, h, a, b) in
        ((0.0046, 0.00276, 0.00511, r), (0.00736, 0.00236, 0.00511, 0.00351), (0.00736, 0.00236, 0.00351, r), (0.00972, 0.00276, 0.00511, r))]
    out, _ = boolean(:fragment, [shield, pin, fill, rings..., cut(along_y(0.006, 0.00236, 0.00511), along_y(0.006, 0.00236, r))])
    gmsh = sort([1.02256076e-7, 7.4213504e-8, 3.89108578e-7, 5.869698674e-6, 8.59680493e-7, 1.4465344e-7, 1.02256076e-7, 8.6792064e-8,
        1.19587615e-7, 7.4213504e-8, 5.07495327e-7, 8.6792064e-8, 1.19587615e-7])
    @test length(out) == 13
    # Gmsh splits a 3e-11 m³ interface of the fill and the shield elsewhere.
    @test all(isapprox.(sort(masses(out)), gmsh; rtol=1e-4))
end

# addDisk bounds its disk by an ellipse of equal radii, which did not meet the
# circles of a cylinder: a bar through such a rod was refused, and half a disk at
# the edge of a plate left 54 points too many. The rims keep Gmsh's type.
@testset "a $name in a plate, $(bar ? "with a bar" : "alone")" for (name, x, bar, n, volume) in (
        ("disk", 0.5, false, [10, 15, 9, 2], 1), ("disk", 0.5, true, [36, 63, 36, 7], 1.04),
        ("half disk", 0, false, [14, 25, 15, 3], 1 + 0.02π),
        ("half disk", 0, true, [40, 73, 42, 8], 1.04 + 0.02π - 0.2 * (0.1 * sqrt(0.03) + 0.04 * asin(0.5))))
    fresh()
    faces, _ = occ.fragment([(2, occ.add_rectangle(0, 0, 0, 1, 1))], [(2, occ.add_disk(x, 0.5, 0, 0.2, 0.2))])
    solids = [e for e in occ.extrude(faces, 0, 0, 1) if e[1] == 3]
    out, _ = bar ? boolean(:fragment, solids, [(3, occ.add_box(-0.5, 0.4, 0.4, 2, 0.2, 0.2))]) :
        boolean(:fragment, solids[1:1], solids[2:end])
    @test counts() == n && all(closed, out)
    @test sum(masses(out)) ≈ volume rtol = 1e-9
    @test count(e -> A.model.get_type(e...) == "Ellipse", A.model.get_entities(1)) >= 2
end

# One torus face and planes were always measured as a sector of a torus.
@testset "a toroidal cavity" begin
    out, _ = pair(:cut, CUBE, (:torus, 0.26, 0, 0, 0.26, 0.14))
    @test masses(out) ≈ [8 - 2π^2 * 0.26 * 0.14^2] rtol = 1e-12
    @test counts()[3:4] == [7, 1]
end
