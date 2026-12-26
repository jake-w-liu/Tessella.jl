# `model.occ.extrude`: tags, output lists, types, measures and orientation of
# prisms, against Gmsh 4.15.2 (`BRepPrimAPI_MakePrism`). Per input the output
# lists the top, the swept shape and its laterals, inputs of low dimension first.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
point(p...) = occ.add_point(p...)
line(p, q) = occ.add_line(point(p...), point(q...))
function loop(P...)
    p = [point(q...) for q in P]
    return occ.add_curve_loop([occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p)])
end
square(x, y, a) = loop((x, y, 0), (x + a, y, 0), (x + a, y + a, 0), (x, y + a, 0))
counts() = [length(A.model.get_entities(d)) for d in 0:3]
types(d) = [A.model.get_type(d, t) for (_, t) in A.model.get_entities(d)]
position(t) = A.model.get_value(0, t, Float64[])
center(d, t) = collect(occ.get_center_of_mass(d, t))
middle(d, t) = sum(A.model.get_parametrization_bounds(d, t)) / 2
# the sum of a face's triangles as vectors, 2·area·normal for a plane face
function mesh_vector(face)
    p(n) = A.mesh.get_node(Int(n))[1]
    return sum(cross(p(b) - p(a), p(c) - p(a))
               for (a, b, c) in Iterators.partition(only(A.mesh.get_elements(2, face)[3]), 3))
end

@testset "points and lines" begin
    fresh()
    @test occ.extrude([(0, point(0, 0, 0))], 1, 2, 3) == [(0, 2), (1, 1)]
    occ.synchronize()
    @test position(2) ≈ [1, 2, 3] rtol = 1e-12
    @test occ.get_mass(1, 1) ≈ sqrt(14) rtol = 1e-12
    # Each dimension is its own compound: the edge swept by the point and the
    # line's lateral edge at that point are two curves.
    fresh()
    p = point(0, 0, 0)
    @test occ.extrude([(0, p), (1, occ.add_line(p, point(1, 0, 0)))], 0, 2, 0) ==
        [(0, 3), (1, 2), (1, 5), (2, 1), (1, 3), (1, 4)]
    # The face of a line faces d × dE; its wire is [a's lateral, top, b's
    # lateral reversed, the line reversed].
    for (a, b, dz, ny) in (((0, 0, 0), (2, 0, 0), 4, 1), ((2, 0, 0), (0, 0, 0), 4, -1), ((0, 0, 0), (2, 0, 0), -4, -1))
        fresh()
        @test occ.extrude([(1, line(a, b))], 0, 0, dz) == [(1, 4), (2, 1), (1, 2), (1, 3)]
        occ.synchronize()
        @test A.model.get_normal(1, middle(2, 1)) ≈ [0, ny, 0] atol = 1e-15
        @test last.(A.model.get_boundary([(2, 1)], false, true)) == [2, 4, -3, -1]
        @test occ.get_mass(2, 1) ≈ 8 rtol = 1e-12
        @test center(2, 1) ≈ [1, 0, dz / 2] rtol = 1e-12
        @test center(1, 4) ≈ [1, 0, dz] rtol = 1e-12
        @test center(1, 2) ≈ [a[1], 0, dz / 2] rtol = 1e-12
        A.mesh.generate(2)
        @test mesh_vector(1) ≈ [0, 16ny, 0] atol = 1e-9
    end
end

const ROUNDED = 6 - (4 - π) * 0.25
rounded() = occ.add_rectangle(0, 0, 0, 3, 2; roundedRadius=0.5)
face(w...) = occ.add_plane_surface([w...])
circle(r) = occ.add_curve_loop([occ.add_circle(0, 0, 0, r)])
# occ.cut leaves a hole's wire wound against the outer one, add_plane_surface
# along it. Taking both alike turned hole walls into the material.
holed(tool) = only(occ.cut([(2, occ.add_rectangle(0, 0, 0, 4, 4))], [(2, tool)])[1])[2]
const SMOOTH = ["Plane"; repeat(["Plane", "Cylinder"], 4); "Plane"]

@testset "prism of $name" for (name, build, d, volume, centroid, surfaces) in (
        ("a rectangle", () -> occ.add_rectangle(0, 0, 0, 3, 2), (0, 0, 5), 30, (1.5, 1, 2.5), 6),
        ("a square, downwards", () -> face(square(0, 0, 4)), (0, 0, -3), 48, (2, 2, -1.5), 6),
        ("a face with a hole", () -> face(square(0, 0, 4), square(1.5, 1.5, 1)), (0, 0, 3), 45, (2, 2, 1.5), 10),
        ("a cut face", () -> holed(occ.add_rectangle(1, 1, 0, 2, 2)), (0, 0, 1), 12, (2, 2, 0.5), 10),
        ("a cut face, downwards", () -> holed(occ.add_rectangle(1, 1, 0, 2, 2)), (0, 0, -1), 12, (2, 2, -0.5), 10),
        ("a face cut by a disk", () -> holed(occ.add_disk(2, 2, 0, 1, 1)), (0, 0, 1), 16 - π, (2, 2, 0.5), 7),
        ("a face cut off centre", () -> holed(occ.add_rectangle(0.5, 1, 0, 1, 2)), (0, 0, 1), 14, (30 / 14, 2, 0.5), 10),
        ("a plate with a round hole", () -> face(loop((-2, -2, 0), (2, -2, 0), (2, 2, 0), (-2, 2, 0)), circle(1)),
            (0, 0, -1), 16 - π, (0, 0, -0.5), 7),
        # the cap of a conic-bounded face pointed into the solid
        ("a rounded rectangle", rounded, (0, 0, 1), ROUNDED, (1.5, 1, 0.5), SMOOTH),
        ("a rounded rectangle, downwards", rounded, (0, 0, -1), ROUNDED, (1.5, 1, -0.5), SMOOTH),
        ("a rounded rectangle, askew", rounded, (1, 0, 1), ROUNDED, (2, 1, 0.5), replace(SMOOTH, "Cylinder" => "Unknown")),
        # addDisk bounds a disk by an ellipse
        ("a disk", () -> occ.add_disk(0, 0, 0, 2, 2), (0, 0, 5), 20π, (0, 0, 2.5), ["Plane", "Unknown", "Plane"]),
        ("a disk, askew", () -> occ.add_disk(0, 0, 0, 2, 2), (1, 0, 1), 4π, (0.5, 0, 0.5), ["Plane", "Unknown", "Plane"]),
        ("an elliptic disk", () -> occ.add_disk(0, 0, 0, 2, 1), (0, 0, 1), 2π, (0, 0, 0.5), ["Plane", "Unknown", "Plane"]),
        ("a circle's face", () -> face(circle(2)), (0, 0, 1), 4π, (0, 0, 0.5), ["Plane", "Cylinder", "Plane"]))
    fresh()
    s = build(); area = occ.get_mass(2, s)
    out = occ.extrude([(2, s)], d...); occ.synchronize()
    n = surfaces isa Int ? surfaces : length(surfaces)
    @test first.(out) == [2; 3; fill(2, n - 2)] && out[2] == (3, 1)
    @test counts()[3:4] == [n, 1]
    surfaces isa Int || @test types(2) == surfaces
    n == 3 && @test types(1) == (types(2)[2] == "Cylinder" ? ["Circle", "Line", "Circle"] : ["Ellipse", "Line", "Ellipse"])
    @test occ.get_mass(3, 1) ≈ volume rtol = 1e-13
    @test center(3, 1) ≈ collect(centroid) atol = 1e-12
    cap = out[1][2]
    @test A.model.get_normal(cap, middle(2, cap)) ≈ [0, 0, sign(d[3])] atol = 1e-15
    @test occ.get_mass(2, cap) ≈ area rtol = 1e-12
    @test center(2, cap)[3] ≈ d[3] rtol = 1e-12
    if name == "a rectangle"
        @test collect(occ.get_bounding_box(3, 1)) ≈ [0, 0, 0, 3, 2, 5]
    elseif name == "a rounded rectangle, downwards"
        result, _ = occ.cut([(3, 1)], [(3, occ.add_box(1, 0.5, -0.5, 1, 1, 1))])
        @test occ.get_mass(3, only(result)[2]) ≈ ROUNDED - 0.5 rtol = 1e-10
    end
end

@testset "several faces are one compound" begin
    # an edge two inputs share sweeps one face
    fresh()
    p = [point(x, y, 0) for (x, y) in ((0, 0), (1, 0), (1, 1), (0, 1), (2, 0), (2, 1))]
    l = [occ.add_line(p[a], p[b]) for (a, b) in ((1, 2), (2, 3), (3, 4), (4, 1), (2, 5), (5, 6), (6, 3))]
    faces = [face(occ.add_curve_loop(l[1:4])), face(occ.add_curve_loop([l[5], l[6], l[7], -l[2]])), occ.add_disk(4, 0.5, 0, 0.5, 0.3)]
    @test occ.extrude([(2, s) for s in faces], 0, 0, 0.3) == [(2, 8), (3, 1), (2, 4), (2, 5), (2, 6), (2, 7),
        (2, 12), (3, 2), (2, 9), (2, 10), (2, 11), (2, 5), (2, 14), (3, 3), (2, 13)]
    occ.synchronize()
    @test counts() == [14, 23, 14, 3]
    @test [occ.get_mass(3, v) for v in 1:3] ≈ [0.3, 0.3, 0.045π] rtol = 1e-12
    @test findall(!=("Plane"), types(2)) == [13]
    # an input listed twice is swept once and listed again
    fresh()
    s = occ.add_rectangle(0, 0, 0, 3, 2)
    @test occ.extrude([(2, s), (2, s)], 0, 0, 1) == repeat([(2, 6), (3, 1), (2, 2), (2, 3), (2, 4), (2, 5)], 2)
    occ.synchronize()
    @test counts() == [8, 12, 6, 1]
    @test occ.get_mass(3, 1) ≈ 6 rtol = 1e-12
    fresh()
    e = line((0, 0, 0), (2, 0, 0))
    @test occ.extrude([(1, e), (1, e)], 0, 0, 1) == repeat([(1, 4), (2, 1), (1, 2), (1, 3)], 2)
    occ.synchronize()
    @test counts() == [4, 4, 1, 0]
end

# Every curve sweeps a surface. Per curve: the cells and nodes of three layers,
# the sum of the surface's own nodes and the box of the curve, from Gmsh.
wave() = [point(x...) for x in ((0, 0, 0), (1, 1, 0), (2, 0, 0.5), (3, 1, 0))]
@testset "swept $name" for (name, build, cells, nodes, sums, box) in (
        ("arc", () -> occ.add_circle(0, 0, 0, 1; angle2=π / 2), 54, 40, (12.03005, 10.43005, 8), (0, 0, 0, 1, 1, 0)),
        ("circle", () -> occ.add_circle(0, 0, 0, 1), 126, 84, (2, 0, 20), (-1, -1, 0, 1, 1, 0)),
        ("ellipse", () -> occ.add_ellipse(0, 0, 0, 2, 1; angle2=1π), 78, 56, (2.4, 18.22171, 12), (-2, 0, 0, 2, 1, 0)),
        ("spline", () -> occ.add_spline(wave()), 78, 58, (39.28725, 11.83536, 16.37561),
            (0, -0.220487, -0.224403, 3, 1.188433, 0.651934)),
        ("B-spline", () -> occ.add_bspline(wave()), 60, 46, (28.96652, 9.04635, 11.36254), (0, 0, 0, 3, 1, 0.413447)),
        ("Bezier curve", () -> occ.add_bezier(wave()), 60, 46, (28.96652, 9.04635, 11.36254), (0, 0, 0, 3, 1, 0.413447)),
        ("closed spline", () -> (p = [point(x...) for x in ((0, 0, 0), (1, 1, 0), (2, 0, 0))]; occ.add_spline([p; p[1]])),
            96, 66, (33.63633, 4.80427, 15), (-0.311067, -0.847516, 0, 2.305313, 1.275285, 0)))
    closed = name in ("circle", "closed spline")
    # MeshAdapt (1) and BAMG (7) read the traces of the sides on the surface
    areas = map(((Int[], 6), (Int[], 1), (Int[], 7), ([3], 6))) do (layers, algorithm)
        fresh(); A.option("Mesh.MeshSizeMax", 0.4); A.option("Mesh.Algorithm", algorithm)
        c = build()
        @test occ.extrude([(1, c)], 0.2, 0, 1; numElements=layers) ==
            (closed ? [(1, 3), (2, 1), (1, 2), (1, 2)] : [(1, 4), (2, 1), (1, 2), (1, 3)])
        occ.synchronize()
        @test last.(A.model.get_boundary([(2, 1)], false, true)) == (closed ? [2, 3, -2, -1] : [2, 4, -3, -1])
        @test A.model.get_type(2, 1) == "Unknown"
        @test all(isapprox.(A.model.get_bounding_box(1, c), box; atol=2e-6))
        A.mesh.generate(2)
        triangles = only(A.mesh.get_elements(2)[2])
        if !isempty(layers)
            @test (length(triangles), length(A.mesh.get_nodes()[1])) == (cells, nodes)
            own = reshape(A.mesh.get_nodes(2, 1)[2], 3, :)
            @test all(isapprox.(vec(sum(own; dims=2)), sums; atol=1e-5))
        end
        sum(A.mesh.get_element_qualities(triangles, "volume"))
    end
    @test all(isapprox(areas[end]; rtol=0.02), areas)
end

# Gmsh 4.15.2: the same tags, embedded parts and numbers of nodes
@testset "$name with a curve and a point inside the face" for (name, sweep, volume, nodes) in (
        ("extrude", (f, layers) -> occ.extrude(f, 0, 0, 1; numElements=layers), 1.0, 62),
        ("revolve", (f, layers) -> occ.revolve(f, 2, 0, 0, 0, 1, 0, 1.0; numElements=layers), 1.5, 50)), layers in (Int[], [3])
    fresh()
    occ.add_rectangle(0, 0, 0, 1, 1)
    occ.fragment([(2, 1)], [(1, line((0.2, 0.2, 0), (0.6, 0.5, 0))), (0, point(0.8, 0.8, 0))])
    @test sweep([(2, 1)], layers) == [(2, 7), (3, 1), (2, 2), (2, 3), (2, 4), (2, 5), (2, 6)]
    occ.synchronize()
    @test counts() == [14, 16, 7, 1] && occ.get_mass(3, 1) ≈ volume
    @test A.mesh.get_embedded(3, 1) == [(2, 6)] && A.mesh.get_embedded(2, 7) == [(0, 18), (1, 20)]
    A.option("Mesh.MeshSizeMax", 0.4); A.mesh.generate(3)
    isempty(layers) || @test length(A.mesh.get_nodes(3, 1)[1]) == nodes
    # the wall inside the solid is made of faces of the tetrahedra
    faces(cells, slots) = Set(Set(cell[collect(s)]) for cell in Iterators.partition(cells, maximum(maximum, slots)) for s in slots)
    wall = faces(only(A.mesh.get_elements(2, 6)[3]), ((1, 2, 3),))
    @test wall ⊆ faces(only(A.mesh.get_elements(3, 1)[3]), ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)))
end

# Gmsh 4.15.2 leaves holes in these wedges: relative volume errors up to 1e-3
@testset "layers of tetrahedra around an axis, $layers of size $size" for (layers, size) in ((1, 0.4), (3, 0.4), (5, 0.2))
    fresh()
    occ.add_rectangle(1, 0, 0, 1, 1); occ.revolve([(2, 1)], 2, 0, 0, 0, 1, 0, 1.0; numElements=[layers]); occ.synchronize()
    A.option("Mesh.MeshSizeMax", size); A.mesh.generate(3)
    tags = only(A.mesh.get_elements(3, 1)[2])
    @test sum(A.mesh.get_element_qualities(tags, "volume")) ≈ layers * sin(1 / layers) / 2
end

@testset "rejected extrusions change nothing" begin
    fresh()
    f = occ.add_rectangle(0, 0, 0, 2, 1); v = occ.add_box(10, 0, 0, 1, 1, 1)
    c = occ.add_circle(0, 10, 0, 1); disk = occ.add_disk(0, 20, 0, 1, 1)
    kernel = A._with_model(m -> m.occ_kernel); before = deepcopy(kernel)
    for (message, input, d, options) in (
            ("Unknown OpenCASCADE entity of dimension 2 with tag 999", (2, 999), (0, 0, 1), (;)),
            ("extrusion of OCC volumes is not yet supported", (3, v), (0, 0, 1), (;)),
            ("Wrong input dimension in extrusion", (-1, 1), (0, 0, 1), (;)),
            ("OCC dimension must be in -2:3", (4, f), (0, 0, 1), (;)),
            ("extrusion direction must have positive length", (0, 1), (0, 0, 0), (;)),
            ("extrusion direction is parallel to the curve", (1, 1), (1, 0, 0), (;)),
            ("coplanar with the surface", (2, f), (1, 1, 0), (;)),
            ("coplanar with the surface", (2, disk), (1, 0, 0), (;)),
            ("the curve folds over itself along the extrusion direction", (1, c), (1, 1, 0), (;)),
            ("heights requires numElements", (2, f), (0, 0, 1), (; heights=[0.5, 1])),
            ("numElements entries must be positive integers", (2, f), (0, 0, 1), (; numElements=[0])),
            ("one cumulative entry per numElements layer", (2, f), (0, 0, 1), (; numElements=[2, 2], heights=[0.5])),
            ("strictly increasing", (2, f), (0, 0, 1), (; numElements=[2, 2], heights=[0.7, 0.5])),
            ("normalized to 1", (2, f), (0, 0, 1), (; numElements=[2], heights=[0.5])))
        # a valid input before the bad one is not swept either
        for inputs in ([input], [(0, 2), input])
            @test_throws message occ.extrude(inputs, d...; options...)
            @test kernel == before
        end
    end
end

@testset "meshes and Layers" begin
    fresh()
    occ.extrude([(2, occ.add_rectangle(0, 0, 0, 3, 2))], 0, 0, 4); occ.synchronize()
    A.option("Mesh.MeshSizeMax", 1.5); A.mesh.generate(3)
    @test A.mesh.get_elements(3, 1)[1] == [4]
    # The layers [2, 3] at heights 0.4 and 1 cut a height of 4 at 0, .8, 1.6, 2.4, ….
    fresh()
    layered = (; numElements=[2, 3], heights=[0.4, 1.0])
    rect = occ.extrude([(2, occ.add_rectangle(10, 0, 0, 3, 2))], 0, 0, 4; layered...)
    disk = occ.extrude([(2, occ.add_disk(20, 0, 0, 2, 2))], 0, 0, 4; layered...)
    prisms = [occ.extrude([(2, s)], 0, 0, 4; layered..., recombine=true)
              for s in (occ.add_rectangle(30, 0, 0, 3, 2), occ.add_disk(40, 0, 0, 2, 2))]
    strip = occ.extrude([(1, line((50, 0, 0), (52, 0, 0)))], 0, 0, 4; numElements=[3], recombine=true)
    occ.synchronize()
    A.option("Mesh.MeshSizeMax", 1.5); A.mesh.generate(3)
    @test A.mesh.get_elements(2, strip[2][2])[1] == [3]
    for (out, kind) in ((rect, 4), (disk, 4), (prisms[1], 6), (prisms[2], 6))
        v = out[2][2]
        @test A.mesh.get_elements(3, v)[1] == [kind]
        x = reshape(A.mesh.get_nodes(3, v, true)[2], 3, :)
        lo, hi = Iterators.partition(collect(A.model.get_bounding_box(3, v)), 3)
        @test all(lo .- 1e-6 .<= x .<= hi .+ 1e-6)
        @test unique(sort(round.(x[3, :]; digits=9))) ≈ [0, 0.8, 1.6, 2.4, 3.2, 4] atol = 1e-9
    end
end

# A sweep numbers its laterals in OpenCASCADE's explorer order, and copies,
# fillets and chamfers of the result explore it in turn. Centres (points:
# coordinates), Gmsh's to 1e-3, of the highest tags; `counts` are the totals.
@testset "numbering after $name" for (name, make, out, count, centres) in (
        ("a box face extruded", () -> (occ.add_box(0, 0, 0, 1, 1, 1); occ.extrude([(2, 1)], -1, 0, 0)),
            [(2, 11), (3, 2), (2, 7), (2, 8), (2, 9), (2, 10)], [12, 20, 11, 2],
            ("-1,0,1 -1,0,0 -1,1,1 -1,1,0",
             "-0.5,0,1 -0.5,0,0 -1,0,0.5 -0.5,1,1 -1,0.5,1 -0.5,1,0 -1,1,0.5 -1,0.5,0",
             "-0.5,0,0.5 -0.5,0.5,1 -0.5,1,0.5 -0.5,0.5,0 -1,0.5,0.5", "-0.5,0.5,0.5")),
        ("a box face revolved", () -> (occ.add_box(0, 0, 0, 1, 1, 1); occ.revolve([(2, 1)], 0, 0, 0, 0, 0, 1, π / 2)),
            [(2, 10), (3, 2), (2, 7), (2, 8), (2, 9)], [10, 17, 10, 2],
            ("-1,0,1 -1,0,0",
             "-0.637,0.637,1 -0.5,0,1 -0.637,0.637,0 -1,0,0.5 -0.5,0,0",
             "-0.424,0.424,1 -0.637,0.637,0.5 -0.424,0.424,0 -0.5,0,0.5", "-0.424,0.424,0.5")),
        ("a prism copied", () -> (occ.extrude([(2, occ.add_rectangle(0, 0, 0, 3, 2))], 0, 0, 1); occ.copy([(3, 1)])),
            [(3, 2)], [16, 24, 12, 2],
            ("0,0,0 3,0,0 3,2,0 0,2,0 0,0,1 3,0,1 3,2,1 0,2,1 0,0,0 0,0,1 3,0,0 3,0,1 3,2,0 3,2,1 0,2,0 0,2,1",
             "1.5,0,0 3,1,0 1.5,2,0 0,1,0 0,0,0.5 3,0,0.5 1.5,0,1 3,2,0.5 3,1,1 0,2,0.5 1.5,2,1 0,1,1 " *
             "0,0,0.5 3,0,0.5 1.5,0,0 1.5,0,1 3,2,0.5 3,1,0 3,1,1 0,2,0.5 1.5,2,0 1.5,2,1 0,1,0 0,1,1",
             "1.5,1,0 1.5,0,0.5 3,1,0.5 1.5,2,0.5 0,1,0.5 1.5,1,1 1.5,0,0.5 3,1,0.5 1.5,2,0.5 0,1,0.5 1.5,1,0 1.5,1,1",
             "1.5,1,0.5 1.5,1,0.5")),
        ("a prism filleted", () -> (occ.extrude([(2, occ.add_rectangle(0, 0, 0, 1, 1))], 0, 0, 1); occ.fillet([1], [2], [0.2])),
            [(3, 1)], [10, 15, 7, 1],
            ("1,0,0.2 1,0,1 0.8,0,0 0,0,1 0,0,0 1,1,0.2 1,1,1 0.8,1,0 0,1,1 0,1,0",
             "1,0,0.6 0.927,0,0.073 0.5,0,1 0.4,0,0 0,0,0.5 1,0.5,0.2 1,0.5,1 1,1,0.6 0.8,0.5,0 0.927,1,0.073 " *
             "0.5,1,1 0,0.5,1 0,0.5,0 0.4,1,0 0,1,0.5",
             "0.496,0,0.504 1,0.5,0.6 0.927,0.5,0.073 0.5,0.5,1 0.4,0.5,0 0,0.5,0.5 0.496,1,0.504", "0.496,0.5,0.504")),
        ("a prism chamfered", () -> (occ.extrude([(2, occ.add_rectangle(0, 0, 0, 3, 2))], 0, 0, 1); occ.chamfer([1], [2], [3], [0.2])),
            [(3, 1)], [10, 15, 7, 1],
            ("3,0,0.2 3,0,1 2.8,0,0 0,0,1 0,0,0 3,2,0.2 3,2,1 2.8,2,0 0,2,1 0,2,0",
             "3,0,0.6 2.9,0,0.1 1.5,0,1 1.4,0,0 0,0,0.5 3,1,0.2 3,1,1 3,2,0.6 2.8,1,0 2.9,2,0.1 1.5,2,1 0,1,1 " *
             "0,1,0 1.4,2,0 0,2,0.5",
             "1.49,0,0.503 3,1,0.6 2.9,1,0.1 1.5,1,1 1.4,1,0 0,1,0.5 1.49,2,0.503", "1.49,1,0.503")),
        ("a cylinder copied", () -> (occ.extrude([(2, occ.add_disk(0, 0, 0, 1, 1))], 0, 0, 1); occ.copy([(3, 1)])),
            [(3, 2)], [4, 6, 6, 2],
            ("1,0,0 1,0,1 1,0,0 1,0,1", "0,0,0 1,0,0.5 0,0,1 1,0,0.5 0,0,0 0,0,1",
             "0,0,0 0,0,0.5 0,0,1 0,0,0.5 0,0,0 0,0,1", "0,0,0.5 0,0,0.5")),
        ("a swept line copied", () -> (occ.extrude([(1, line((0, 0, 0), (2, 0, 0)))], 0, 0, 1); occ.copy([(2, 1)])),
            [(2, 2)], [8, 8, 2, 0],
            ("0,0,0 2,0,0 0,0,1 2,0,1 0,0,0 0,0,1 2,0,0 2,0,1", "1,0,0 0,0,0.5 2,0,0.5 1,0,1 0,0,0.5 2,0,0.5 1,0,0 1,0,1",
             "1,0,0.5 1,0,0.5", "")),
        # BRepBuilderAPI_Copy keeps the structure
        ("a box copied and mirrored", () -> (occ.add_box(0.1, 2, 0, 1, 1, 1); c = occ.copy([(3, 1)]); occ.mirror(c, 1, 0, 0, 0); c),
            [(3, 2)], [16, 24, 12, 2], ("-0.1,2,1 -0.1,2,0 -0.1,3,1 -0.1,3,0 -1.1,2,1 -1.1,2,0 -1.1,3,1 -1.1,3,0", "", "", "")))
    fresh()
    @test make() == out
    occ.synchronize()
    @test [last.(A.model.get_entities(d)) for d in 0:3] == [1:n for n in count]
    for (d, text) in zip(0:3, centres)
        expected = [Base.parse.(Float64, split(c, ',')) for c in split(text)]
        tags = count[d+1]-length(expected)+1:count[d+1]
        @test all(isapprox(d == 0 ? position(t) : center(d, t), c; atol=2e-3) for (t, c) in zip(tags, expected))
    end
end

@testset "an OCC copy beside a built-in extrusion" begin
    # the OCC import overwrote the curve loop of the extruded surface
    fresh()
    path = tempname() * ".geo"
    write(path, """
        Point(1) = {0.1,0,0}; Point(2) = {1.1,0,0}; Point(3) = {1.1,1,0}; Point(4) = {0.1,1,0};
        Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
        Line Loop(1) = {1,2,3,4}; Plane Surface(1) = {1};
        e() = Extrude {0,0,1} { Surface{1}; };
        SetFactory("OpenCASCADE");
        Box(100) = {0.1, 2, 0, 1, 1, 1};
        Symmetry {1, 0, 0, 0} { Duplicata { Volume{100}; } }
        """)
    A.open(path); rm(path)
    @test counts() == [24, 36, 18, 3]
    @test position.(23:30) ≈ [[x, y, z] for x in (-0.1, -1.1) for y in (2, 3) for z in (1, 0)] rtol = 1e-12
end
