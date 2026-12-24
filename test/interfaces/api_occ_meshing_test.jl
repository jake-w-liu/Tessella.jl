# Meshes of OpenCASCADE shapes: Gmsh's node positions on straight edges and
# plane faces, planes with rounding noise, curved faces at fine and coarse
# sizes, the model size that grades curves, and volumes. Reference numbers are
# Gmsh 4.15.2's (Python wheel, `Mesh.MeshSizeMin = Mesh.MeshSizeMax = h`).
using Test, Tessella, LinearAlgebra
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
function mesh(build, h, dim=2; options...)
    fresh(); build(); occ.synchronize()
    A.option("Mesh.MeshSizeMin", h); A.option("Mesh.MeshSizeMax", h)
    for (name, value) in options
        A.option("Mesh.$name", value)
    end
    A.mesh.generate(dim)
end
# the number of elements of a type (2 triangle, 4 tetrahedron, 7 pyramid)
number(d, type, t=-1) = ((types, tags, _) = A.mesh.get_elements(d, t); sum(Int[length(x) for (k, x) in zip(types, tags) if k == type]))
numbers() = (length(A.mesh.get_nodes()[1]), number(2, 2), number(3, 4))
unit_scaled(s) = occ.add_box(0, 0, 0, s, s, s)
unit_box() = unit_scaled(1)

# Straight edges are divided and plane faces filled by the port of Gmsh's own
# algorithms: the arrays are Gmsh's to the last bit; a sample is kept.
@testset "a rectangle and a box, bit by bit" begin
    mesh(() -> occ.add_rectangle(0, 0, 0, 1, 1), 0.1)
    @test numbers() == (144, 246, 0)
    @test A.mesh.get_nodes(1, 1)[2][1:3:end] == [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
    @test A.mesh.get_nodes(1, 4)[2][2:3:end] == [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.30000000000000004, 0.19999999999999996, 0.09999999999999998]
    tags, xyz, _ = A.mesh.get_nodes(2, 1)
    @test tags[1:3] == [41, 42, 43]
    @test xyz[1:9] == [0.45033512242488166, 0.08552481249556187, 0, 0.09500008811816107, 0.5360897063089831, 0, 0.9154700538379252, 0.5499999999999999, 0]
    mesh(unit_box, 0.25)
    @test length(A.mesh.get_nodes()[1]) == 134 && [number(2, 2, f) for f in 1:6] == fill(44, 6)
    for (f, tag, x) in ((1, 45, [0, 0.625, 0.21650635094610965]), (2, 60, [1, 0.7890759238962054, 0.61533121635129673]), (3, 75, [0.21169301126395795, 0, 0.62394065767978091]))
        tags, xyz, _ = A.mesh.get_nodes(2, f)
        @test tags[1] == tag && xyz[1:3] == x
    end
    for (f, elements, nodes) in ((1, [57, 58], [45, 49, 51, 49, 45, 50]), (2, [101, 102], [25, 65, 26, 65, 71, 26]))
        _, tags, connectivity = A.mesh.get_elements(2, f)
        @test tags[1][1:2] == elements && connectivity[1][1:6] == nodes
    end
end

# Plane faces are meshed in the plane's own frame with OpenCASCADE's pcurves.
# Rows: nodes, triangles, first interior node, its position and parameters.
# Another libm can place a node or two differently.
const EXACT = Sys.iswindows() && Sys.ARCH === :x86_64
function check_faces(rows)
    for (f, (nodes, triangles, first_tag, xyz, uv)) in enumerate(rows)
        tags, x, u = A.mesh.get_nodes(2, f, false, true)
        n = number(2, 2, f)
        if EXACT
            @test (length(tags), n, tags[1], x[1:3], u[1:2]) == (nodes, triangles, first_tag, xyz, uv)
        else
            @test abs(length(tags) - nodes) <= max(3, nodes ÷ 25) && abs(n - triangles) <= max(6, triangles ÷ 25)
        end
    end
end
@testset "plane faces of a wedge and of a drilled box" begin
    mesh(() -> occ.add_wedge(0, 0, 0, 1, 1, 1), 0.1)
    # the slanted edge ends one ulp short of √2, as `ElCLib::Parameter` gives it
    @test A.model.get_value(2, 2, [0.0, 0.0]) == [1, 0, 0] && A.model.get_parametrization_bounds(1, 7)[2] == [1.414213562373095]
    check_faces(((104, 246, 98, [0.0, 0.45315970937165706, 0.08477828132215667], [0.08477828132215667, -0.45315970937165706]),
        (162, 372, 202, [0.6279869455849221, 0.372013054415078, 0.922705188061941], [-0.5261059069336435, -0.922705188061941]),
        (103, 244, 364, [0.4639102936910174, 0.0, 0.90499991188184], [0.90499991188184, 0.4639102936910174]),
        (50, 133, 467, [0.4409867813822568, 0.44002934719909637, 0.0], [0.4409867813822568, 0.44002934719909637]),
        (50, 133, 517, [0.4409867813822568, 0.44002934719909637, 1.0], [0.4409867813822568, 0.44002934719909637])))
    mesh(() -> occ.cut([(3, occ.add_box(0, 0, 0, 2, 2, 2))], [(3, occ.add_cylinder(1, 1, -1, 0, 0, 4, 0.5))]), 0.2)
    @test A.model.get_value(0, 1, Float64[]) == [0, 0, 2] && A.model.get_derivative(2, 3, [0.0, 0.0]) == [1, 0, 0, 0, 1, 0]
    check_faces(((102, 242, 158, [0.0, 1.8267949192431123, 0.9], [0.9, -1.8267949192431123]),
        (104, 246, 260, [0.9, 0.0, 1.8267949192431123], [1.8267949192431123, 0.9]),
        (80, 216, 364, [0.17320508075688767, 1.5000000000000004, 2.0], [0.17320508075688767, 1.5000000000000004]),
        (104, 246, 444, [0.9, 2.0, 1.8267949192431123], [1.8267949192431123, 0.9]),
        (80, 216, 548, [0.17320508075688767, 1.5000000000000004, 0.0], [0.17320508075688767, 1.5000000000000004]),
        (103, 244, 628, [2.0, 0.1880544819271021, 0.9272606834196836], [0.9272606834196836, -0.1880544819271021])))
end

# Statistics of the triangles of some surfaces: `closed` when each edge is
# used once in each direction, the volume they enclose, the smallest angle and
# the mean edge length over size(midpoint).
function shell(surfaces=A.model.get_entities(2); size=_ -> 1.0)
    tags, xyz, _ = A.mesh.get_nodes()
    p = Dict(t => xyz[3i-2:3i] for (i, t) in enumerate(tags))
    edges, used, area, volume, angle, n = Set{NTuple{2,UInt}}(), Set{UInt}(), 0.0, 0.0, 180.0, 0
    for (_, f) in surfaces, (a, b, c) in Iterators.partition(only(A.mesh.get_elements(2, f)[3]), 3)
        for (u, v, w) in ((a, b, c), (b, c, a), (c, a, b))
            push!(edges, (u, v)); e1, e2 = p[v] - p[u], p[w] - p[u]
            angle = min(angle, atand(norm(cross(e1, e2)), dot(e1, e2)))
        end
        n += 1; union!(used, (a, b, c))
        area += norm(cross(p[b] - p[a], p[c] - p[a])) / 2; volume += dot(p[a], cross(p[b], p[c])) / 6
    end
    ratio = sum(norm(p[a] - p[b]) / size((p[a] + p[b]) / 2) for (a, b) in edges) / length(edges)
    closed = length(edges) == 3n && all(((a, b),) -> (b, a) in edges, edges)
    return (; closed, area, volume, angle, ratio, nodes=length(used), cells=n, points=p, edges)
end

# The points of an oblique plane are a few ulps off it, which an exact
# coplanarity test refused.
@testset "oblique plane faces" begin
    turn(shape) = occ.rotate([shape], 0.1, 0.2, 0.3, 1, 1, 0.5, 0.7)
    shapes = ((6, 1, () -> occ.rotate([(3, unit_box())], 0, 0, 0, 1, 1, 1, 0.3)), (10, 2, () -> turn((3, occ.add_box(5, 0, 0, 2, 1, 1)))),
        (10, 2, () -> occ.mirror([(3, occ.add_box(9, 0, 0, 2, 1, 1))], 1, 1, 0.5, 0.25)), (3 + sqrt(2), nothing, () -> turn((3, occ.add_wedge(0, 9, 0, 1, 1, 1)))),
        (2π * 0.5 * sqrt(14) + π / 2, π * sqrt(14) / 4, () -> occ.add_cylinder(20, 0, 0, 1, 2, 3, 0.5)), (2π, π / 3, () -> occ.add_sphere(-9, 0, 0, 1; angle3=π / 2)),
        (2, nothing, () -> turn((2, occ.add_rectangle(0, 0, 9, 2, 1)))))
    mesh(() -> foreach(s -> s[3](), shapes), 0.4)
    solids = [A.model.get_boundary([v], false, false) for v in A.model.get_entities(3)]
    push!(solids, [last(A.model.get_entities(2))])
    for (k, faces) in enumerate(solids)
        area, volume, _ = shapes[k]
        s = shell(faces)
        if !(k in (5, 6))
            @test s.area ≈ area rtol = 1e-9
            volume === nothing || @test s.closed && s.volume ≈ volume
        else                                            # a polyhedron inscribed in the cylinder or sphere
            @test s.closed
            @test 0.95area < s.area < area
            @test 0.9volume < s.volume < volume
        end
    end
    # What the test admits: a rim sample two ulps from the circle's vertex,
    # which must not give the plane's basis; not a corner 1e-6 or 1e-9 off a
    # unit square, nor one that itself spans the widest triangle.
    project(points, curves=1:4) = M._model_surface_projection(NTuple{3,Float64}[points...], collect(curves), 1, "test")
    cap = ((1.237053211105853e-16, 0.4160251471689219, -0.2773500981126146), (-1.7225868909353747e-18, 0.41602514716892186, -0.2773500981126146),
        (-0.4172614801981402, -0.1438184997078239, 0.23496615987126265), (0.4172614801981401, -0.2722066474610981, 0.04238393824135202))
    a, b, c, _ = project(cap, fill(2, 4))
    @test maximum(abs.(b .- a)) > 0.1 && maximum(abs.(c .- a)) > 0.1
    for off in ((1, 1, 1e-6), (1, 1, 1e-9))
        @test_throws ArgumentError project(((0, 0, 0), (1, 0, 0), off, (0, 1, 0)))
    end
    for z in (1e-9, 0.5)
        @test_throws ArgumentError project(((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, z)))
    end
    a, b, _, axes = project(((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 3e-17)))
    @test (a, b, axes) == ((0, 0, 0), (1, 0, 0), (1, 2))
end

# Curved faces are refined in their chart under the surface's metric.
sphere() = occ.add_sphere(0, 0, 0, 1)
@testset "curved faces: $name" for (name, build, h, off, cells, gmsh_angle, ratio) in (
        # a pole's fan once left slivers of 7°
        ("sphere", sphere, 0.2, x -> norm(x) - 1, (710, 870), 28.9, (0.9, 1.06)),
        ("torus", () -> occ.add_torus(0, 0, 0, 1, 0.4), 0.35, x -> hypot(hypot(x[1], x[2]) - 1, x[3]) - 0.4, (310, 400), 25, (0.9, 1.06)),
        ("cone", () -> occ.add_cone(0, 0, 0, 0, 0, 1, 1, 0), 0.35, x -> min(abs(x[3]), abs(hypot(x[1], x[2]) - 1 + x[3]) / sqrt(2)), (165, 215), 28, (0, Inf)),
        ("sphere with a size field", sphere, x -> 0.25 + 0.4 * abs(x[3]), x -> norm(x) - 1, (180, 240), 20, (0.85, 1.1)))
    if h isa Function
        fresh(); build(); occ.synchronize()
        field = A.mesh.field.add("MathEval")
        A.mesh.field.set_string(field, "F", "0.25+0.4*Fabs(z)"); A.mesh.field.set_as_background_mesh(field)
        foreach(o -> A.option("Mesh.MeshSize$o", 0), ("ExtendFromBoundary", "FromPoints", "FromCurvature"))
        A.mesh.generate(2)
    else
        mesh(build, h)
    end
    s = shell(; size=h isa Function ? h : _ -> h)
    @test s.closed && maximum(abs ∘ off, values(s.points)) <= 1e-12
    @test cells[1] <= s.cells <= cells[2]              # Gmsh: 790, 354, 190, 208
    @test s.angle > gmsh_angle && ratio[1] <= s.ratio <= ratio[2]
    if name == "sphere"                                # each pole is an ordinary vertex
        poles = [t for (t, x) in s.points if abs(x[3]) ≈ 1]
        @test length(poles) == 2 && all(t -> 4 <= count(e -> e[1] == t, s.edges) <= 7, poles)
    end
end

# A cell more than half way around has a small flat image and once counted as
# resolved. Gmsh's volumes: sphere 3.23 and 2.85, cone 0.912.
@testset "sizes larger than the model: $name" for (name, build, h, euler, low, high) in (("sphere", sphere, 1, 2, 2.2, 4π / 3), ("sphere", sphere, 2, 2, 2.2, 4π / 3),
        ("torus", () -> occ.add_torus(0, 0, 0, 2, 0.5), 2, 0, 2, π^2), ("cone", () -> occ.add_cone(0, 0, 0, 0, 0, 1, 1, 0), 2, 2, 0.8, π / 3))
    dim = name == "sphere" && h == 2 ? 3 : 2
    mesh(build, h, dim)
    s = shell()
    @test s.closed && s.nodes - s.cells ÷ 2 == euler && low < s.volume < high
    dim == 3 && @test sum(A.mesh.get_element_qualities(A.mesh.get_elements(3)[2][1], "volume")) ≈ s.volume rtol = 1e-12
end

@testset "the size on a curved face" begin
    fresh(); sphere(); occ.synchronize()
    A.option("Mesh.MeshSizeMax", 0.2)
    m = A._with_model(identity); geometry = m.surface_geometry[1]
    # A constant size takes a typed path without allocation, equal to the
    # general one.
    size = M._OCCSurfaceParamBackgroundSize(m, 1, geometry, M._model_algorithm_size_options(m, nothing, "test"), nothing, "test")
    @test all(size(u, v) === M._occ_surface_param_size(size, u, v) for (u, v) in ((0.3, 0.2), (4.0, -1.1), (6.0, 1.5)))
    @test (@allocated size(1.0, 0.5)) == 0
end

# The points of a sphere are cospherical, so rounding decides their Delaunay
# mesh, which misses two edges of this surface (405 points, size 0.2). They
# are recovered without another vertex.
@testset "recovery of a sphere's surface" begin
    rows = split.(readlines(joinpath(@__DIR__, "..", "fixtures", "sphere_surface_h02.txt")))
    n = parse(Int, rows[1][1])
    coords = reduce(hcat, parse.(Float64, r) for r in rows[2:n+1]); triangles = reduce(hcat, parse.(Int32, r) for r in rows[n+2:end])
    @test size(coords) == (3, 405) && size(triangles) == (3, 806)
    fill, _ = Tessella.Mesh3D._keep_surface_fill(coords, triangles)
    @test fill !== nothing && validate(fill).ok
    @test Tessella.Mesh3D._fill_boundary_is_surface(Tessella.Mesh(coords; tris=triangles), fill)
    @test fill.coords == coords
end

# A curve whose end points carry no size is graded with a tenth of the model's
# box diagonal, the union of each edge's and face's own `BRepBndLib` box.
@testset "the model size and coarse curves" begin
    converted(shape) = occ.convert_to_nurbs([(3, shape)])
    for (size, build, segments) in ((2.449490069, () -> occ.add_cylinder(0, 0, 0, 0, 0, 2, 0.5), [13, 9, 13]), (3.464101962, () -> occ.add_cone(0, 0, 0, 0, 0, 2, 1, 0.5), [10, 6, 19]),
            (7.718720651, () -> occ.add_torus(0, 0, 0, 2, 0.5), [40, 8]), (3.464101962, sphere, nothing), (3.741657707, () -> occ.add_box(0, 0, 0, 1, 2, 3), nothing),
            (2.236068246, () -> occ.add_disk(0, 0, 0, 1, 0.5), nothing), (2.179504756, () -> occ.add_sphere(0, 0, 0, 1; angle1=-0.5, angle2=1.0, angle3=2.0), nothing),
            (4.796567649, () -> occ.add_torus(0, 0, 0, 2, 0.5; angle=2.0), nothing), (3.146264716, () -> occ.add_cylinder(1, 2, 3, 1, 1, 1, 0.5), nothing),
            (3.041381609, () -> converted(occ.add_cylinder(0, 0, 0, 0, 0, 2, 0.5)), nothing), (11.586630535, () -> converted(occ.add_torus(0, 0, 0, 2, 0.5)), nothing))
        fresh(); build(); occ.synchronize()
        @test A.NATIVE_CONTEXT_LC[] ≈ size atol = 2e-9
        segments === nothing && continue
        A.option("Mesh.MeshSizeMax", 0.4); A.mesh.generate(1)
        @test [length(A.mesh.get_elements(1, c)[2][1]) for (_, c) in A.model.get_entities(1)] == segments
    end
    # a translated box: the model API, the OCC kernel and a .geo file
    for corner in ((10, 20, 30, 1, 2, 3), (-20, -10, 12, -1, 2, -3))
        fresh(); A.model.add_box(corner...)
        @test A.option("General.BoundingBoxSize") ≈ sqrt(14) atol = 1e-14
        grading() = (size = A.option("General.BoundingBoxSize"); A.mesh.generate(1); (size, A.mesh.get_nodes()[2]))
        fresh(); occ.add_box(corner...); occ.synchronize(); expected = grading()
        path = joinpath(mktempdir(), "box.geo"); write(path, "SetFactory(\"OpenCASCADE\");\nBox(1)={$(join(corner, ','))};\n")
        fresh(); A.open(path)
        @test grading() == expected
    end
end

# Mesh.MeshSizeFromCurvature follows the curve and the faces it bounds: a
# cylinder's straight seam, and a torus's seam around the outside.
@testset "size from the curvature of adjacent faces" begin
    for (build, n, segments) in ((() -> occ.add_cylinder(0, 0, 0, 0, 0, 2, 0.5), 16, [11, 16, 16]), (() -> occ.add_torus(0, 0, 0, 2, 0.5), 12, [12, 60]))
        fresh(); build(); occ.synchronize()
        A.option("Mesh.MeshSizeFromCurvature", n); A.option("Mesh.MeshSizeMax", 10); A.mesh.generate(1)
        counts = sort([length(A.mesh.get_elements(1, c)[2][1]) for (_, c) in A.model.get_entities(1)])
        @test all(abs.(counts - segments) .<= [i < length(counts) || n == 12 && i == 2 ? 1 : 0 for i in eachindex(counts)])
    end
    fresh(); unit_box(); occ.synchronize()             # plane faces have none
    A.option("Mesh.MeshSizeFromCurvature", 16); A.option("Mesh.MeshSizeMax", 10); A.mesh.generate(1)
    @test allequal(length(A.mesh.get_elements(1, c)[2][1]) for c in 1:12)
    # a spline that leaves the axis of its surface of revolution
    fresh(); occ.add_spline([occ.add_point(sinh(u), 2cosh(u), 0) for u in range(0, 1, length=20)])
    occ.revolve([(1, 1)], 0, 0, 0, 0, 1, 0, 2pi); occ.synchronize()
    A.option("Mesh.MeshSizeFromCurvature", 20); A.mesh.generate(1)
    @test sort(A.mesh.get_nodes(1, 1, false, true)[3]) ≈ [0.1483, 0.3123, 0.5037, 0.7326, 1.0073, 1.3274] atol = 1e-4
end

# A volume is filled from its faces by Delaunay insertion.
@testset "volumes of boxes" begin
    from_file() = (path = joinpath(mktempdir(), "box.geo"); write(path, "SetFactory(\"OpenCASCADE\");\nBox(1) = {0,0,0,1,1,1};\n"); A.open(path))
    for (build, h, n) in ((unit_box, 0.3, (143, 264, 387)), (unit_box, 0.25, (144, 264, 391)), (from_file, 0.3, (143, 264, 387)),
            (() -> occ.add_box(0, 0, 0, 1, 2, 3), 0.4, (223, 400, 635)), (() -> (unit_box(); occ.add_box(1, 0, 0, 1, 1, 1)), 0.3, (286, 528, 773)))
        mesh(build, h, 3)
        @test numbers() == n
    end
    # Mesh.MaxIterDelaunay3D stops the insertion; the result is still optimized
    for (limit, n) in ((1, (135, 264, 332)), (4, (138, 264, 355)), (-1, (143, 264, 387)))
        mesh(unit_box, 0.3, 3; MaxIterDelaunay3D=limit)
        @test numbers() == n
    end
    result(algorithm) = (mesh(unit_box, 0.3, 3; Algorithm3D=algorithm); (A.mesh.get_nodes(), A.mesh.get_elements(3)))
    @test result(9) == result(1)
    # Faces and volume generated in one call: the volume sees the quadrangles
    # before their final orientation.
    for (staged, tetrahedra) in ((false, 1715), (true, 1695))
        fresh(); unit_box(); occ.synchronize()
        A.option("Mesh.MeshSizeMax", 0.3); A.option("Mesh.RecombineAll", 1)
        staged && A.mesh.generate(2)
        A.mesh.generate(3)
        @test number(3, 7) == 268 && number(3, 4) == tetrahedra
        @test Tessella.validate(A.mesh.get()).ok
    end
end

# A sphere on the corner of a box keeps seven octants outside: that face passes
# its pole with two separate edges, where Gmsh 4.15.2 finds no closed loop. On a
# face of 2π by 1e9 the noise that decides ties moved points by a radian.
@testset "curved faces at size $s" for s in (2.0^-19, 1.0, 2.0^30)
    filled() = sum(A.mesh.get_element_qualities(reduce(vcat, A.mesh.get_elements(3)[2]), "volume")) / s^3
    mesh(() -> occ.fragment([(3, occ.add_box(0, 0, 0, s, s, s))], [(3, occ.add_sphere(s, s, s, s / 2))]), 0.2s, 3)
    @test length(A.model.get_entities(3)) == 3
    @test filled() ≈ 1 + 7π / 48 rtol = 0.02
    mesh(() -> occ.fillet([unit_scaled(s)], [1], [0.2s]), 0.3s, 3)
    @test filled() ≈ 1 - (1 - π / 4) * 0.04 rtol = 0.005
end
