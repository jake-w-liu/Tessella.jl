# Signs, normals and measures of OpenCASCADE solids after a transform, and the
# outward orientation of their surface meshes. Signs are Gmsh 4.15.2's,
# measures are closed forms.
const A = Tessella.API
const occ = A.model.occ
fresh() = (A.initialize(); A.option("General.Terminal", 0))
signed(v = 1) = last.(A.model.get_boundary([(3, v)], false, true))
box!() = occ.add_box(0, 0, 0, 1, 1, 1)
cylinder!() = occ.add_cylinder(0, 0, 0, 0, 0, 1, 1)
drilled!() = occ.cut([(3, box!())], [(3, occ.add_cylinder(0.5, 0.5, -1, 0, 0, 3, 0.2))])

# volume enclosed by the triangles of the boundary of a volume
function enclosed(v = 1)
    total = 0.0
    for f in signed(v)
        types, _, nodes = A.model.mesh.get_elements(2, abs(f))
        @test types == [2]
        for t in Iterators.partition(only(nodes), 3)
            a, b, c = (A.model.mesh.get_node(n)[1] for n in t)
            total += (a[1] * (b[2] * c[3] - b[3] * c[2]) - a[2] * (b[1] * c[3] - b[3] * c[1]) +
                      a[3] * (b[1] * c[2] - b[2] * c[1])) / 6
        end
    end
    return total
end

@testset "a reflection turns every face of a solid" begin
    for (make!, before, after) in ((box!, [-1, 2, -3, 4, -5, 6], [1, -2, 3, -4, 5, -6]),
                                   (drilled!, [-1, -2, 3, 4, -5, 6, -7], [1, 2, -3, -4, 5, -6, 7]))
        fresh(); make!(); occ.synchronize()
        @test signed() == before
        occ.mirror([(3, 1)], 1, 0, 0, 0); occ.synchronize()
        @test signed() == after
        occ.mirror([(3, 1)], 1, 0, 0, 0); occ.synchronize()
        @test signed() == before
    end
end

@testset "unequal and negative dilation keep the exact measure" begin
    for (make!, volume) in ((box!, 1.0), (cylinder!, pi), (() -> occ.add_sphere(0, 0, 0, 1), 4pi / 3),
                            (() -> occ.add_cone(0, 0, 0, 0, 0, 1, 1, 0.3), 1.39pi / 3),
                            (() -> occ.add_torus(0, 0, 0, 2, 0.5), pi^2)),
        factors in ((1, 2, 0.5), (1, 2, -1)), synchronized in (false, true)
        fresh(); make!(); synchronized && occ.synchronize()
        occ.dilate([(3, 1)], 0, 0, 0, factors...)
        occ.synchronize()
        @test occ.get_mass(3, 1) ≈ volume * abs(prod(factors)) rtol = 1e-9
    end
end

@testset "setOutwardOrientation: $name" for (name, make!, volume) in (
        ("cylinder", cylinder!, pi), ("drilled box", drilled!, 1 - 0.04pi),
        ("cavity", () -> occ.cut([(3, box!())], [(3, occ.add_sphere(0.5, 0.5, 0.5, 0.3))]), 1 - 0.036pi),
        ("mirrored", () -> (drilled!(); occ.mirror([(3, 1)], 1, 0, 0, 0)), 1 - 0.04pi),
        ("negative dilation", () -> (cylinder!(); occ.dilate([(3, 1)], 0, 0, 0, 1, 2, -1)), 2pi)),
    before in (true, false)
    fresh(); make!(); occ.synchronize()
    before && A.model.mesh.set_outward_orientation(1)
    A.model.mesh.generate(2)
    before || A.model.mesh.set_outward_orientation(1)
    @test enclosed() ≈ volume rtol = 0.07
end

@testset "normals of a wedge" begin
    fresh(); occ.add_wedge(0, 0, 0, 1, 1, 1); occ.synchronize()
    h = sqrt(0.5)
    for (face, normal) in enumerate(((-1, 0, 0), (h, h, 0), (0, -1, 0), (0, 0, -1), (0, 0, 1)))
        @test collect(A.model.get_normal(face, [0.3, 0.3])) ≈ collect(normal) atol = 1e-14
    end
end

@testset "a converted arc keeps the angle as its parameter" begin
    fresh()
    foreach(p -> occ.add_point(p...), ((0, 0, 0), (1, 0, 0), (0, 1, 0)))
    occ.add_circle_arc(2, 1, 3); occ.convert_to_nurbs([(1, 1)]); occ.synchronize()
    lo, hi = only.(A.model.get_parametrization_bounds(1, 1))
    @test collect(A.model.get_value(1, 1, [lo + 0.23 * (hi - lo)])) ≈ [0.94098, 0.33847, 0] atol = 1e-5
end

# A ray through the ends of the pieces' seam arcs must not count them twice.
@testset "bounding box of a trimmed sphere face" begin
    fresh()
    sphere = occ.add_sphere(1, 1, 1, 0.5)
    out, _ = occ.fragment([(3, sphere)], [(3, box!())])
    occ.synchronize()
    corner = only(v for (_, v) in out if occ.get_mass(3, v) < 0.1)
    @test collect(occ.get_bounding_box(3, corner)) ≈ [0.5, 0.5, 0.5, 1, 1, 1] atol = 1e-9
    @test occ.get_mass(3, corner) ≈ pi / 48 rtol = 1e-9
end

@testset "polylines of the built-in kernel" begin
    fresh()
    geo = A.model.geo
    foreach(p -> geo.add_point(p..., 0.2), ((0, 0, 0), (1, 0, 0), (1, 1, 0), (3, 1, 0)))
    @test (geo.add_polyline([1, 2, 3, 4]), geo.add_polyline([4, 1], 7)) == (1, 7)
    geo.synchronize()
    @test A.model.get_type(1, 1) == "Line"
    @test A.model.get_boundary([(1, 1)], false, false) == [(0, 1), (0, 4)]
    @test collect(A.model.get_value(1, 1, [0.2, 0.5, 0.9])) ≈ [0.6, 0, 0, 1, 0.5, 0, 2.4, 1, 0]
    A.model.mesh.generate(1)
    @test [length(A.model.mesh.get_nodes(1, t, true)[1]) for t in (1, 7)] == [21, 17]
end

@testset "Surface(n) = {loop} under OpenCASCADE fills the loop" begin
    fresh()
    mktempdir() do dir
        file = joinpath(dir, "fill.geo")
        write(file, """
            SetFactory("OpenCASCADE");
            Point(1)={0,0,0};Point(2)={1,0,0};Point(3)={1,1,0.3};Point(4)={0,1,0};Point(5)={0.5,-0.3,0.2};
            Spline(1)={1,5,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
            Curve Loop(1)={1,2,3,4};Surface(1)={1};
            """)
        A.open(file)
    end
    @test [length(A.model.get_entities(d)) for d in 0:3] == [5, 4, 1, 0]
    @test occ.get_mass(2, 1) ≈ 1.253737 rtol = 1e-4
end
