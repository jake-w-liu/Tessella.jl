# `model.occ.add_box`, `add_wedge`, `add_cylinder`, `add_cone`, `add_sphere` and
# `add_torus`: scripts address the faces and edges of a primitive by tag, so
# the tags land where OpenCASCADE puts them. Tag lists are Gmsh 4.15.2's,
# measures are closed forms. test/geometry/occ_primitives_test.jl covers the
# same solids below the API.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
counts() = [length(A.model.get_entities(d)) for d in 0:3]
types(d) = [A.model.get_type(d, t) for (_, t) in A.model.get_entities(d)]
boundary(d, t) = [s for (_, s) in A.model.get_boundary([(d, t)], false, true, false)]
point(t) = round.(A.model.get_value(0, t, Float64[]); digits=4) .+ 0.0
mass(d, t) = occ.get_mass(d, t)
center(d, t) = collect(occ.get_center_of_mass(d, t))
box(d, t) = collect(occ.get_bounding_box(d, t))

@testset "layout, chart and volume: $name" for (name, build, shape, curves, faces, shell, wires, volume, bounds, values, normals) in (
        ("cylinder", () -> occ.add_cylinder(0, 0, 0, 0, 0, 2, 1.5), [2, 3, 3, 1],
            ["Circle", "Line", "Circle"], ["Cylinder", "Plane", "Plane"], [1, 2, -3],
            [[-1, -2, 3, 2], [1], [3]], 4.5π, [-1.5, -1.5, 0, 1.5, 1.5, 2],
            ((1, [0, 0], [1.5, 0, 0]), (1, [π / 2, 1], [0, 1.5, 1]), (1, [π, 2], [-1.5, 0, 2])),
            ((1, [0, 1], [1, 0, 0]), (2, [0, 0], [0, 0, 1]), (3, [0, 0], [0, 0, -1]))),
        ("sphere", () -> occ.add_sphere(1, 2, 3, 2.5), [2, 3, 1, 1],
            ["Unknown", "Circle", "Unknown"], ["Sphere"], [1], [[-1, -2, 3, 2]],
            4π / 3 * 2.5^3, [-1.5, -0.5, 0.5, 3.5, 4.5, 5.5],
            ((1, [0, 0], [3.5, 2, 3]), (1, [0, π / 2], [1, 2, 5.5]), (1, [0, -π / 2], [1, 2, 0.5])),
            ((1, [0, 0], [1, 0, 0]),)),
        ("frustum", () -> occ.add_cone(0, 0, 10, 0, 0, 3, 2, 1), [2, 3, 3, 1],
            ["Circle", "Line", "Circle"], ["Cone", "Plane", "Plane"], [1, 2, -3],
            [[-1, -2, 3, 2], [1], [3]], 7π, [-2, -2, 10, 2, 2, 13],
            ((1, [0, 0], [2, 0, 10]), (1, [0, sqrt(10)], [1, 0, 13])), ()),
        ("cone, apex on top", () -> occ.add_cone(0, 0, 0, 0, 0, 3, 2, 0), [2, 3, 2, 1],
            ["Unknown", "Line", "Circle"], ["Cone", "Plane"], [1, -2],
            [[-1, -2, 3, 2], [3]], 4π, [-2, -2, 0, 2, 2, 3], ((1, [0, sqrt(13)], [0, 0, 3]),), ()),
        ("cone, apex below", () -> occ.add_cone(0, 0, 0, 0, 0, 3, 0, 2), [2, 3, 2, 1],
            ["Circle", "Line", "Unknown"], ["Cone", "Plane"], [1, 2],
            [[-1, -2, 3, 2], [1]], 4π, [-2, -2, 0, 2, 2, 3], ((1, [0, 0], [0, 0, 0]),), ()),
        ("torus", () -> occ.add_torus(0, 0, 0, 5, 1), [1, 2, 1, 1], ["Circle", "Circle"],
            ["Torus"], [1], [[-1, 2, 1, -2]], 10π^2, [-6, -6, -1, 6, 6, 1],
            ((1, [0, 0], [6, 0, 0]), (1, [π, 0], [-6, 0, 0])), ((1, [0, 0], [1, 0, 0]),)),
        ("torus about x", () -> occ.add_torus(0, 0, 0, 5, 1; zAxis=[1, 0, 0]), [1, 2, 1, 1],
            ["Circle", "Circle"], ["Torus"], [1], [[-1, 2, 1, -2]], 10π^2,
            [-1, -6, -6, 1, 6, 6], ((1, [0, 0], [0, 0, 6]),), ()),
        ("torus sector", () -> occ.add_torus(0, 0, 0, 5, 1; angle=π / 2), [2, 3, 3, 1],
            fill("Circle", 3), ["Torus", "Plane", "Plane"], [1, 2, -3],
            [[-1, -3, 1, 2], [3], [2]], 2.5π^2, [0, 0, -1, 6, 6, 1], ((1, [π / 2, 0], [0, 6, 0]),), ()))
    fresh()
    @test build() == 1
    @test mass(3, 1) ≈ volume rtol = 1e-12          # before any synchronize
    occ.synchronize()
    @test counts() == shape
    @test (types(1), types(2)) == (curves, faces)
    @test boundary(3, 1) == shell
    @test [boundary(2, t) for t in eachindex(faces)] == wires
    @test collect(A.model.get_bounding_box(3, 1)) ≈ bounds atol = 1e-9
    @test all(isapprox(A.model.get_value(2, f, Float64.(uv)), xyz; atol=1e-12) for (f, uv, xyz) in values)
    @test all(isapprox(A.model.get_normal(f, Float64.(uv)), n; atol=1e-12) for (f, uv, n) in normals)
    # every pcurve of the side face lies on its curve
    model = A._with_model(identity)
    for (c, uses) in model.surface_geometry[1].pcurves, pc in (uses.fwd, uses.rev)
        pc === nothing && continue
        lo, hi = only.(A.model.get_parametrization_bounds(1, c))
        @test all(isapprox(A.model.get_value(2, 1, collect(M._occ_pcurve_d0(pc, t))),
                           A.model.get_value(1, c, [t]); atol=1e-12) for t in range(lo, hi; length=5))
    end
end

@testset "chart bounds" begin
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 2, 1.5); occ.add_sphere(9, 0, 0, 1)
    occ.add_torus(0, 0, 0, 5, 1; angle=π / 2)
    occ.synchronize()
    for (d, t, lo, hi) in ((2, 1, [0, 0], [2π, 2]), (2, 2, [-1.5, -1.5], [1.5, 1.5]),
                           (2, 4, [0, -π / 2], [2π, π / 2]), (1, 7, [0], [π / 2]))
        @test A.model.get_parametrization_bounds(d, t)[1] ≈ lo atol = 1e-12
        @test A.model.get_parametrization_bounds(d, t)[2] ≈ hi atol = 1e-12
    end
end

@testset "a primitive on an oblique axis" begin
    fresh()
    occ.add_cylinder(0, 0, 0, 1, 1, 1, 0.5); occ.synchronize()
    d = 0.5 * sqrt(2 / 3)
    @test collect(A.model.get_bounding_box(3, 1)) ≈ [-d, -d, -d, 1 + d, 1 + d, 1 + d] atol = 1e-12
end

@testset "box layout" begin
    fresh()
    occ.add_box(1, 2, 3, 0.5, 0.25, 2); occ.synchronize()
    @test [point(t) for t in 1:8] == [[1, 2, 5], [1, 2, 3], [1, 2.25, 5], [1, 2.25, 3],
        [1.5, 2, 5], [1.5, 2, 3], [1.5, 2.25, 5], [1.5, 2.25, 3]]
    @test [boundary(1, t) for t in 1:12] == [[2, 1], [1, 3], [4, 3], [2, 4], [6, 5], [5, 7],
        [8, 7], [6, 8], [2, 6], [1, 5], [4, 8], [3, 7]]
    @test [boundary(2, t) for t in 1:6] == [[-1, 4, 3, -2], [-5, 8, 7, -6], [-9, 1, 10, -5],
        [-11, 3, 12, -7], [-4, 9, 8, -11], [-2, 10, 6, -12]]
    @test boundary(3, 1) == [-1, 2, -3, 4, -5, 6]
    @test mass(3, 1) ≈ 0.25 rtol = 1e-14
    @test center(3, 1) ≈ [1.25, 2.125, 4] rtol = 1e-14
end

@testset "wedge layout" begin
    fresh()
    occ.add_wedge(0, 0, 0, 2, 3, 4); occ.synchronize()
    @test [point(t) for t in 1:6] == [[0, 0, 4], [0, 0, 0], [0, 3, 4], [0, 3, 0], [2, 0, 4], [2, 0, 0]]
    @test [boundary(1, t) for t in 1:9] == [[2, 1], [1, 3], [4, 3], [2, 4], [6, 5], [5, 3],
        [6, 4], [2, 6], [1, 5]]
    @test [boundary(2, t) for t in 1:5] == [[-1, 4, 3, -2], [-5, 7, 3, -6], [-8, 1, 9, -5],
        [-4, 8, 7], [-2, 9, 6]]
    @test boundary(3, 1) == [-1, 2, -3, -4, 5]
    @test A.model.get_normal(2, [0.5, 0.5]) ≈ [3, 2, 0] ./ sqrt(13)      # the slope
    # A truncated wedge keeps the box's plane frames: Gmsh's ymax face has its
    # origin at (x, y+dy, z), u along z and v along x.
    fresh()
    occ.add_wedge(14, 0, 0, 0.5, 0.5, 0.5; ltx=0.8); occ.synchronize()
    @test counts() == [8, 12, 6, 1]
    @test [A.model.get_value(2, 4, uv) for uv in ([0.0, 0.0], [1.0, 0.0], [0.0, 1.0])] ≈
        [[14, 0.5, 0], [14, 0.5, 1], [15, 0.5, 0]] atol = 1e-12
    @test vcat(A.model.get_parametrization_bounds(2, 4)...) ≈ [0, 0, 0.5, 0.8] atol = 1e-12
end

@testset "wedge extents" begin
    fresh()
    for (origin, extent, options, volume, centroid, bounds) in (
            ((0, 0, 0), (2, 3, 4), (;), 12, [2 / 3, 1, 2], [0, 0, 0, 2, 3, 4]),
            ((0, 0, 0), (3, 2, 4), (; ltx=1), 16, [13 / 12, 5 / 6, 2], [0, 0, 0, 3, 2, 4]),
            ((1, 2, 3), (2, 2, 2), (; ltx=2), 8, [2, 3, 4], [1, 2, 3, 3, 4, 5]),
            ((0, 0, 0), (2, 1, 2), (; ltx=5), 7, [13 / 7, 4 / 7, 1], [0, 0, 0, 5, 1, 2]),
            ((0, 0, 0), (-2, -3, -4), (;), 12, [-2 / 3, -1, -2], [-2, -3, -4, 0, 0, 0]),
            ((0, 0, 0), (-1, -1, -1), (; ltx=-0.5), 0.75, [-7 / 18, -4 / 9, -0.5], [-1, -1, -1, 0, 0, 0]),
            ((0, 0, 0), (2, 3, 4), (; zAxis=[1, 0, 0]), 12, [2, -1, 2 / 3], [0, -3, 0, 4, 0, 2]),
            ((5, 0, 0), (1.5e-7, 1, 1), (;), 7.5e-8, [5, 1 / 3, 0.5], [5, 0, 0, 5, 1, 1]))
        v = occ.add_wedge(origin..., extent...; options...)
        @test mass(3, v) ≈ volume rtol = 1e-9
        @test center(3, v) ≈ centroid atol = 1e-6
        @test box(3, v) ≈ bounds atol = 1e-6
    end
end

@testset "sectors" begin
    fresh()
    # `BRepPrim_Sphere` lists the top bound first: point 1 the north pole or
    # top rim, curve 1 the top bound, the meridian at the sweep's end, the
    # bottom bound, the meridian at its start, the cap radii and the axis;
    # faces sphere, top cap, bottom cap, start side, end side.
    occ.add_sphere(0, 0, 0, 0.3; angle1=-π / 4, angle2=π / 4, angle3=π / 2); occ.synchronize()
    @test [point(t) for t in 1:6] == [[0, 0.2121, 0.2121], [0.2121, 0, 0.2121],
        [0, 0.2121, -0.2121], [0.2121, 0, -0.2121], [0, 0, 0.2121], [0, 0, -0.2121]]
    @test [boundary(1, t) for t in 1:9] == [[2, 1], [3, 1], [4, 3], [4, 2], [5, 2], [5, 1],
        [6, 3], [6, 4], [6, 5]]
    @test [boundary(2, t) for t in 1:5] == [[-1, -4, 3, 2], [1, -6, 5], [8, 3, -7],
        [8, 4, -5, -9], [2, -6, -9, 7]]
    fresh()
    occ.add_sphere(0, 0, 0, 0.3; angle3=π / 4); occ.synchronize()
    @test [point(1), point(2)] == [[0, 0, 0.3], [0, 0, -0.3]]
    @test types(1) == ["Unknown", "Circle", "Unknown", "Circle", "Line"]
    @test [boundary(2, t) for t in 1:3] == [[-1, -4, 3, 2], [-5, 4], [2, -5]]
    fresh()
    for (build, volume, faces) in (
            (() -> occ.add_cylinder(0, 0, 0, 0, 0, 1, 1; angle=π), π / 2, 5),
            (() -> occ.add_cone(0, 0, 0, 0, 0, 1, 1, 0.5; angle=π), 7π / 24, 5),
            (() -> occ.add_sphere(0, 0, 0, 1; angle1=0), 2π / 3, 2),
            (() -> occ.add_sphere(0, 0, 0, 1; angle3=π), 2π / 3, 3))
        before = length(occ.get_entities(2))
        @test mass(3, build()) ≈ volume rtol = 1e-12
        @test length(occ.get_entities(2)) - before == faces
    end
end

@testset "rejected arguments change nothing" begin
    fresh()
    z, up = (0, 0, 0), (0, 0, 1)
    for (message, call) in (
            ("radius must be positive", () -> occ.add_cylinder(z..., up..., 0)),
            ("Cannot build cylinder of zero height", () -> occ.add_cylinder(z..., z..., 1)),
            ("Cannot build cylinder with angle <= 0 or angle > 2*Pi", () -> occ.add_cylinder(z..., up..., 1; angle=0)),
            ("Cannot build cylinder with angle <= 0 or angle > 2*Pi", () -> occ.add_cylinder(z..., up..., 1; angle=3π)),
            ("coordinates must be finite", () -> occ.add_cylinder(NaN, 0, 0, up..., 1)),
            ("coordinates must be finite", () -> occ.add_cylinder(z..., 0, 0, Inf, 1)),
            ("Sphere radius should be positive", () -> occ.add_sphere(z..., 0)),
            ("Cannot build sphere with angle <= 0 or angle > 2*Pi", () -> occ.add_sphere(z..., 1; angle3=0)),
            ("Cannot build sphere with angle <= 0 or angle > 2*Pi", () -> occ.add_sphere(z..., 1; angle3=3π)),
            ("coordinates must be finite", () -> occ.add_sphere(NaN, 0, 0, 1)),
            ("Cannot build cone of zero height", () -> occ.add_cone(z..., z..., 1, 0.5)),
            ("Cone angle should be positive", () -> occ.add_cone(z..., up..., 1, 0.5; angle=0)),
            ("radii must be non-negative with at least one positive", () -> occ.add_cone(z..., up..., -1, 0.5)),
            ("radii must be non-negative with at least one positive", () -> occ.add_cone(z..., up..., 0, 0)),
            ("coordinates must be finite", () -> occ.add_cone(z..., 0, NaN, 1, 1, 0.5)),
            ("Torus radii should be positive", () -> occ.add_torus(z..., -5, 1)),
            ("Torus radii should be positive", () -> occ.add_torus(z..., 5, 0)),
            ("angle must lie in (0, 2*Pi]", () -> occ.add_torus(z..., 5, 1; angle=0)),
            ("angle must lie in (0, 2*Pi]", () -> occ.add_torus(z..., 5, 1; angle=3π)),
            ("zAxis must be a 3-vector", () -> occ.add_torus(z..., 5, 1; zAxis=[1, 0])),
            ("zAxis must have positive length", () -> occ.add_torus(z..., 5, 1; zAxis=[0, 0, 0])),
            ("r2 must be finite", () -> occ.add_torus(z..., 5, NaN)),
            ("Degenerate box", () -> occ.add_box(z..., 1e-7, 1, 1)),
            ("Degenerate wedge", () -> occ.add_wedge(z..., 0, 1, 1)),
            # BRepPrim_GWedge refuses spans up to Precision::Confusion ...
            ("Degenerate wedge", () -> occ.add_wedge(z..., 1e-7, 1, 1)),
            ("Degenerate wedge", () -> occ.add_wedge(z..., 1, -1e-7, 1)),
            ("Degenerate wedge", () -> occ.add_wedge(z..., 1, 1, 1e-7)),
            # ... and a top extent that would cross the ridge
            ("Standard_DomainError", () -> occ.add_wedge(z..., 1, 1, 1; ltx=-1e-12)),
            ("Standard_DomainError", () -> occ.add_wedge(z..., -1, 1, 1; ltx=0.5)),
            ("must be finite", () -> occ.add_wedge(NaN, 0, 0, 1, 1, 1)),
            ("must be finite", () -> occ.add_wedge(z..., 1, 1, Inf)),
            ("ltx must be finite", () -> occ.add_wedge(z..., 1, 1, 1; ltx=NaN)),
            ("zAxis must be a 3-vector", () -> occ.add_wedge(z..., 1, 1, 1; zAxis=[1, 0])),
            ("zAxis must have positive length", () -> occ.add_wedge(z..., 1, 1, 1; zAxis=[0, 0, 0])))
        @test_throws message call()
        @test isempty(occ.get_entities())
    end
    @test occ.add_torus(0, 0, 0, 5, 1) == 1       # no tag was consumed
end

@testset "tags, synchronize and removal" begin
    fresh()
    @test occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.5; tag=7) == 7
    for add in (() -> occ.add_sphere(0, 0, 0, 1; tag=7), () -> occ.add_wedge(0, 0, 0, 1, 1, 1; tag=7))
        @test_throws "OCC Volume[7] already exists" add()
    end
    @test occ.add_sphere(0, 0, 0, 1) == 8
    @test occ.get_max_tag(3) == 8
    occ.synchronize()
    synchronized = A.model.get_entities()
    @test synchronized == [[(0, t) for t in 1:4]; [(1, t) for t in 1:6]; [(2, t) for t in 1:4]; (3, 7); (3, 8)]
    occ.synchronize()
    @test A.model.get_entities() == synchronized
    # removing the cylinder leaves the sphere and its boundary
    occ.remove([(3, 7)], true); occ.synchronize()
    @test counts() == [2, 3, 1, 1]
    @test occ.get_entities(3) == [(3, 8)]
    @test boundary(3, 8) == [4]
    @test mass(3, 8) ≈ 4π / 3 rtol = 1e-12
end

# examples/boolean/primitives.geo in small. The allocator observer once
# evaluated a parameter list twice (`x++` advanced by 2), `Spline`/`Bezier`
# were not recorded, so `newl` named an existing curve, the side planes of a
# partial cylinder measured 0.375, and a face with a Bezier side had no plane.
@testset "primitives.geo in small" begin
    path = joinpath(mktempdir(), "primitives.geo")
    write(path, """
        SetFactory("OpenCASCADE");
        x = 0; y = 0;
        Box(newv) = {x++,y,0, 0.5,0.5,0.5};
        Cylinder(newv) = {x++,y,0, 0.5,0,0, 0.5, Pi/3};
        p = newp;
          Point(p) = {x++,y,0}; Point(p+1) = {x-0.7,y+0.5,0};
          Point(p+2) = {x-0.3,y+0.5,0};
          Point(p+3) = {x-0.1,y,0}; Point(p+4) = {x-0.9,y-0.2,0};
        l = newl;
          Bezier(l) = {p,p+4,p+3,p+2}; Line(l+1) = {p+2,p+1};
          Line(l+2) = {p+1,p};
        ll = newll;
          Curve Loop(ll) = {l:l+2};
        Plane Surface(news) = {ll};
        p = newp; Point(p) = {x++,y,0}; Point(p+1) = {x-0.5,y+0.3,0};
        Point(p+2) = {x-0.2,y,0};
        Spline(newl) = {p:p+2};
        p = newp; Point(p) = {x++,y,0}; Point(p+1) = {x-0.5,y+0.3,0};
        Point(p+2) = {x-0.2,y,0};
        Bezier(newl) = {p:p+2};
        """)
    fresh()
    A.open(path)
    @test counts() == [25, 26, 12, 2]
    @test A.model.get_bounding_box(-1, -1)[4] ≈ 4.8 atol = 1e-6
    @test [mass(3, 1), mass(3, 13)] ≈ [0.125, 0.0654498469497874] rtol = 1e-12
    @test [mass(2, t) for t in 7:11] ≈
        [0.261799387799149, 0.130899693899575, 0.130899693899575, 0.25, 0.25] rtol = 1e-12
    @test mass(2, 26) ≈ 0.2905 rtol = 1e-12
    @test sort!(last.(A.model.get_entities(1)))[end-1:end] == [27, 28]
end

@testset "volume meshes stay inside their solids" begin
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 2, 1); occ.add_sphere(10, 0, 0, 2); occ.add_wedge(0, 0, 0, 2, 3, 4)
    occ.translate([(3, 1)], 3, -4, 5); occ.translate([(3, 3)], -10, 0, 0)
    occ.synchronize()
    A.mesh.generate(3)
    e = 1e-9
    for (v, inside) in ((1, (x, y, z) -> hypot(x - 3, y + 4) <= 1 + e && 5 - e <= z <= 7 + e),
                        (2, (x, y, z) -> hypot(x - 10, y, z) <= 2 + e),
                        (3, (x, y, z) -> -10 - e <= x <= -8 + e && -e <= y <= 3 + e && -e <= z <= 4 + e))
        tags, xyz, _ = A.mesh.get_nodes(3, v, true)
        @test !isempty(tags) && all(inside(p...) for p in eachcol(reshape(xyz, 3, :)))
        families, cells, _ = A.mesh.get_elements(3, v)
        @test families == [4] && !isempty(cells[1])
    end
end
