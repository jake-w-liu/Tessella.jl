# `model.occ.convert_to_nurbs`, and curves and faces on B-spline geometry.
# `BRepBuilderAPI_NurbsConvert` keeps tags, topology and parameter ranges;
# a line becomes a degree-1 spline on its arc length, a conic a rational
# quadratic one whose parameter is no longer the angle.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
point(p...) = occ.add_point(p...)
model() = A._with_model(identity)
mass(d, t) = occ.get_mass(d, t)
value(d, t, uv...) = A.model.get_value(d, t, Float64[uv...])
derivative(c, t) = A.model.get_derivative(1, c, [t])
bounds(d, t) = A.model.get_parametrization_bounds(d, t)
convert(e...) = (occ.convert_to_nurbs([e]); occ.synchronize())

# Convert_ConicToBSplineCurve (TgtThetaOver2): the angle at a parameter of an
# arc over [lo, hi], and its two derivatives. IntegerPart(1.2Δ/π)+1 spans.
function angle_at(t, lo, hi)
    n = trunc(Int, 1.2 * (hi - lo) / π) + 1
    width = (hi - lo) / n
    start = lo + clamp(floor(Int, (t - lo) / width), 0, n - 1) * width
    q = tan(width / 4); z = (2 * (t - start) / width - 1) * q
    d = 4q / (width * (1 + z^2))
    return start + width / 2 + 2atan(z), d, -d^2 * z
end

# Gmsh's getValue after convertToNURBS, at fractions of the range.
@testset "span counts of converted arcs" for (a, b, lo, hi, spans, samples) in (
        (3, 1, -1.7, 0.9, 1, ((0.1, 0.23374896499101908, -0.996959902312226), (0.23, 1.1453587272126622, -0.9242506505872018),
            (0.4, 2.2911009415326573, -0.6455709338517661), (0.77, 2.7870296110081196, 0.37005494297227604), (0.9, 2.3083802471310046, 0.6386949049650996))),
        (1, 1, 0.2, 0.2 + deg2rad(130), 1, ((0.1, 0.9242313898670166, 0.38183286655876414), (0.23, 0.7827071974460745, 0.6223901052122469),
            (0.4, 0.4704447414366906, 0.8824294562482404), (0.77, -0.4135403402397268, 0.9104857972502431), (0.9, -0.6490637646256049, 0.7607340070287626))),
        (2, 1, 0.3, 0.3 + deg2rad(250), 2, ((0.1, 1.5393179934951027, 0.6384551892854758), (0.23, 0.5469035614018704, 0.9618857123543774), (0.4, -0.9909399148684891, 0.8686250752080026),
            (0.77, -1.72771955472636, -0.5037323545833012), (0.9, -0.854692227146351, -0.9040881036790067))),
        (1.5, 1.5, 0, 2π, 3, ((0.1, 1.2436708860759491, 0.8386195365760702), (0.23, 0.13729169316880818, 1.4937037828789355),
            (0.4, -1.1785714285714282, 0.9278843611976126), (0.77, 0.13729169316880768, -1.4937037828789355),
            (0.9, 1.243670886075949, -0.8386195365760702))))
    fresh()
    c = a == b ? occ.add_circle(0, 0, 0, a; angle1=lo, angle2=hi) : occ.add_ellipse(0, 0, 0, a, b; angle1=lo, angle2=hi)
    convert(1, c)
    @test length(model().curve_geometry[c].curve.curve.controls) == 2spans + 1
    lo, hi = only.(bounds(1, c))
    @test all(isapprox(value(1, c, lo + f * (hi - lo)), [x, y, 0]; rtol=0, atol=5e-15) for (f, x, y) in samples)
end

@testset "converted conics" begin
    fresh()
    for (build, a, b) in (
            (() -> occ.add_circle(0, 0, 0, 1; angle1=0.1, angle2=1.1), 1, 1),
            (() -> occ.add_circle(0, 0, 0, 1), 1, 1),
            (() -> occ.add_circle(0, 0, 0, 1; angle1=0.4, angle2=0.4 + 2π), 1, 1),
            (() -> occ.add_ellipse(0, 0, 0, 3, 1; angle1=0.1, angle2=3.7), 3, 1),
            (() -> occ.add_ellipse(0, 0, 0, 3, 1; angle1=-1.7, angle2=0.9), 3, 1))
        c = build(); occ.synchronize()
        range0 = bounds(1, c); lo, hi = only.(range0)
        probe = lo + 0.23 * (hi - lo)
        before, len = value(1, c, probe), mass(1, c)
        convert(1, c)
        @test A.model.get_type(1, c) == "BSpline"
        @test bounds(1, c) == range0
        @test norm(value(1, c, probe) - before) > 1e-4         # another parameter
        @test mass(1, c) ≈ len rtol = 2e-12
        geometry = model().curve_geometry[c]
        spans = trunc(Int, 1.2 * (hi - lo) / π) + 1
        for t in (lo, probe, lo + 0.4 * (hi - lo), hi, (spans > 1 ? (lo + (hi - lo) / spans,) : ())...)
            θ, d, dd = angle_at(t, lo, hi)
            p, dp = [a * cos(θ), b * sin(θ), 0], [-a * sin(θ), b * cos(θ), 0]
            @test value(1, c, t) ≈ p atol = 2e-14
            @test derivative(c, t) ≈ d * dp atol = 3e-14
            # Gmsh's second derivative is a difference of first ones over 1e-3
            h = 1e-3
            expected = t - h <= lo ? (derivative(c, t + h) - derivative(c, t)) / h :
                       t + h >= hi ? (derivative(c, t) - derivative(c, t - h)) / h :
                       (derivative(c, t + h) - derivative(c, t - h)) / 2h
            @test A.model.get_second_derivative(1, c, [t]) ≈ expected atol = 1e-12
            # the kernel's own is exact, but jumps at an inner knot
            t == lo + (hi - lo) / spans && spans > 1 ||
                @test collect(M._model_occ_curve_d2(geometry.curve, t)[3]) ≈ dd * dp - d^2 * p atol = 8e-14
        end
        convert(1, c)                                          # nothing left to do
        @test model().curve_geometry[c] == geometry
        # a reflection keeps the parameters
        before = value(1, c, probe)
        occ.mirror([(1, c)], 1, 0, 0, 0); occ.synchronize()
        @test collect(only.(bounds(1, c))) ≈ [lo, hi] rtol = 1e-12
        @test value(1, c, probe) ≈ before .* [-1, 1, 1] atol = 2e-13
    end
    # unequal factors, also tiny ones, turn a circle into an ellipse
    for (x, y, z, tol) in ((-2, 1, 1, 3e-13), (-1e-15, 2e-15, 1e-15, 2e-28))
        c = occ.add_circle(0, 0, 0, 1); convert(1, c)
        occ.affine_transform([(1, c)], Float64[x, 0, 0, 0, 0, y, 0, 0, 0, 0, z, 0]); occ.synchronize()
        for t in (0, 0.7, 2.4, 5.9)
            θ, _, _ = angle_at(t, 0, 2π)
            @test value(1, c, t) ≈ [x * cos(θ), y * sin(θ), 0] rtol = 0 atol = tol
        end
    end
end

@testset "converted lines, splines and wires" begin
    fresh()
    p = [point(x, y, 0) for (x, y) in ((0, 0), (3, 4), (3, 6), (0, 6))]
    lines = [occ.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4]
    w = occ.add_curve_loop(lines); s = occ.add_plane_surface([w])
    splines = [occ.add_bspline(p), occ.add_bezier(p)]
    occ.convert_to_nurbs([(0, p[1])])                          # a vertex is accepted
    before = occ.get_entities()
    @test_throws "OCC.convertToNURBS: Unknown OpenCASCADE entity of dimension 1 with tag 999" occ.convert_to_nurbs([(1, 999)])
    @test occ.get_entities() == before
    occ.convert_to_nurbs([(1, t) for t in [lines[1]; splines]])
    occ.convert_to_nurbs([(-1, w)]); occ.synchronize()
    @test all(A.model.get_type(1, c) == "BSpline" for c in [lines; splines])
    @test [value(1, 1, t) for t in (0, 1.7, 5)] ≈ [[0.6t, 0.8t, 0] for t in (0, 1.7, 5)] atol = 1e-14
    @test derivative(1, 1.7) ≈ [0.6, 0.8, 0] atol = 1e-14
    # the face's pcurves still follow its edges
    for c in lines, x in (0.1, 0.8)
        t = x * mass(1, c)
        @test A.model.get_value(2, s, A.model.reparametrize_on_surface(1, c, [t], s)) ≈ value(1, c, t) atol = 1e-12
    end
    # an arc through points keeps its range and its ends
    arc = occ.add_circle_arc(point(1, 0, 0), point(0, 0, 0), point(0, 1, 0)); occ.synchronize()
    lo, hi = only.(bounds(1, arc)); convert(1, arc)
    @test A.model.get_type(1, arc) == "BSpline" && only.(bounds(1, arc)) == (lo, hi)
    @test [value(1, arc, lo) value(1, arc, hi)] ≈ [1 0; 0 1; 0 0] atol = 1e-13
    # queries take a converted circle through its new geometry
    c = occ.add_circle(0, 0, 0, 1); occ.convert_to_nurbs([(1, c)]); occ.translate([(1, c)], 1, 2, 3)
    tags, distance, _ = occ.get_closest_entities(3, 2, 3, [(1, c)])
    @test tags == [(1, c)]
    @test distance ≈ [1] rtol = 1e-12
    s = occ.add_rectangle(0, 0, 9, 2, 3); occ.synchronize()
    before = value(2, s, 0.3, -0.7)
    convert(2, s)
    @test value(2, s, 0.3, -0.7) ≈ before atol = 1e-13           # bilinear: the same chart
    @test A.model.get_type(2, s) == "BSpline surface"
end

@testset "converted $kind" for (kind, build, volume, angular) in (
        (:cylinder, () -> occ.add_cylinder(0, 0, 0, 0, 0, 2, 1), 2π, (true, false)),
        (:cone, () -> occ.add_cone(0, 0, 0, 0, 0, 2, 1, 0.5), 7π / 6, (true, false)),
        (:sphere, () -> occ.add_sphere(0, 0, 0, 1), 4π / 3, (true, true)),
        (:torus, () -> occ.add_torus(0, 0, 0, 3, 1), 6π^2, (true, true)))
    fresh()
    v = build(); occ.synchronize()
    analytic = deepcopy(model().surface_geometry[1])
    lo, hi = bounds(2, 1); area = mass(2, 1)
    uv = lo + 0.17 * (hi - lo)
    before = value(2, 1, uv...)
    # every edge's parameters on the face give the edge's points
    function follows()
        g = model().surface_geometry[1]
        return all(Iterators.product(A.model.get_boundary([(3, v)], false, false, false), (0, 0.23, 1))) do ((_, f), x)
            f = abs(f)
            all(model().loops[l] for l in model().surfaces[f]) do loop
                all(loop) do signed
                    entry = M._occ_face_pcurve(model(), model().surface_geometry[f], signed)
                    entry === nothing && return true
                    pc, t0, t1 = entry; t = t0 + x * (t1 - t0)
                    isapprox(value(2, f, M._occ_pcurve_d0(pc, t)...), value(1, abs(signed), t); atol=2e-12)
                end
            end
        end
    end
    for selection in ((2, 1), (3, v))          # the face first, then all of the solid
        convert(selection...)
        @test A.model.get_type(2, 1) == "BSpline surface"
        @test bounds(2, 1) == (lo, hi)
        @test norm(value(2, 1, uv...) - before) > 1e-4
        g = model().surface_geometry[1]
        for x in (0, 0.17, 1 / 3, 0.63, 1)
            u, w = lo + x * (hi - lo)
            (a, da, dda), (b, db, ddb) = (angular[k] ? angle_at((u, w)[k], lo[k], hi[k]) : ((u, w)[k], 1.0, 0.0) for k in 1:2)
            p, du, dv, duu, dvv, duv = collect.(M._occ_surface_d2(analytic, a, b))
            expected = [p, da * du, db * dv, da^2 * duu + dda * du, db^2 * dvv + ddb * dv, da * db * duv]
            x == 1 / 3 && (expected = expected[[1, 2, 3]])      # a knot: second derivatives jump
            @test all(isapprox(collect(x), y; rtol=0, atol=8e-13) for (x, y) in zip(M._occ_surface_d2(g, u, w), expected))
        end
        @test mass(2, 1) ≈ area rtol = 2e-12
        @test follows()
    end
    @test mass(3, v) ≈ volume rtol = 1e-9
    # an affine map acts on the poles and keeps the parameters
    for (transform, image, scale) in (
            (e -> occ.dilate(e, 0, 0, 0, 2, 2, 2), p -> 2p, 2),
            (e -> occ.rotate(e, 0, 0, 0, 0, 0, 1, π / 2), p -> [-p[2], p[1], p[3]], 1),
            (e -> occ.translate(e, 1, 2, 3), p -> p + [1, 2, 3], 1),
            (e -> occ.mirror(e, 1, 0, 0, 0), p -> p .* [-1, 1, 1], 1))
        expected = image(value(2, 1, uv...)); area *= scale^2; volume *= scale^3
        transform([(3, v)]); occ.synchronize()
        @test value(2, 1, uv...) ≈ expected atol = 1e-12
        @test mass(2, 1) ≈ area rtol = 2e-12
        @test mass(3, v) ≈ volume rtol = 1e-9
    end
    @test follows()
    # projection recovers the rational parameters
    @test A.model.get_parametrization(2, 1, value(2, 1, uv...)) ≈ uv atol = 1e-9
end

# A converted torus is closed both ways and is meshed on a sheet that can lie
# one period off the knots. The last span's polynomial was used there: other
# points of the torus, and a surface mesh folded over itself.
@testset "a closed patch is periodic outside its knots" begin
    fresh()
    occ.add_torus(0, 0, 0, 2, 0.5); occ.add_cylinder(5, 0, 0, 0, 0, 2, 0.5)
    occ.convert_to_nurbs([(3, 1), (3, 2)]); occ.synchronize()
    torus, wall = model().surface_geometry[1], model().surface_geometry[2]
    same(a, b) = all(isapprox(collect(p), collect(q); atol=1e-11) for (p, q) in zip(a, b))
    for (u, v) in ((0.3, 1.0), (6.2, 0.2), (4.0, 5.5)), (du, dv) in ((0.0, 2π), (2π, 0.0), (0.0, -2π), (-2π, 2π), (4π, 0.0))
        inside = M._occ_surface_d2(torus, u, v)
        @test same(M._occ_surface_d2(torus, u + du, v + dv), inside)
        @test same(M._occ_surface_d1(torus, u + du, v + dv), inside[1:3])
        @test same((M._occ_surface_point(torus, u + du, v + dv),), inside[1:1])
    end
    # within rounding of the domain the one-sided evaluation is kept
    @test M._model_nurbs_closed_parameters(torus.patch, 2π + 1e-12, -1e-12) == (2π + 1e-12, -1e-12)
    # a cylinder closes around its axis only
    @test M._model_nurbs_closed_parameters(wall.patch, 2π + 1, 2.5) == (2π + 1 - 2π, 2.5)
    bytes(u, v) = (M._model_nurbs_patch_d2(torus.patch, u, v); @allocated M._model_nurbs_patch_d2(torus.patch, u, v))
    @test bytes(0.3, 1.0 + 2π) == bytes(0.3, 1.0)
end

@testset "a rational patch across repeated knots" begin
    U = [0, 0, 0, 0, 0.25, 0.5, 0.5, 0.8, 1, 1, 1, 1.0]
    V = [0, 0, 0, 0.4, 1, 1, 1.0]
    surface = Tessella.NURBS.NURBSSurface(3, 2, U, V, [(i / 8, j / 4, sin(i + j)) for i in 1:8, j in 1:4],
                                          [1 + i * j / 32 for i in 1:8, j in 1:4])
    patch = M._ModelNURBSSurface(:bspline, surface)
    scratch = M._model_nurbs_scratch(patch)
    function deboor(points, p, knots, x)
        start = Tessella.NURBS._span(p, knots, x) - p
        M._model_nurbs_deboor_h!(points[start+1:start+p+1], p, knots, start, x)
    end
    for (u, v) in ((0.0, 0.0), (0.25, 0.2), (prevfloat(0.5), 0.4), (0.5, 0.4), (nextfloat(0.5), 0.7), (0.92, 0.83), (1.0, 1.0))
        d2 = M._model_nurbs_patch_d2(patch, u, v)
        @test all(isapprox.(d2[1], Tessella.NURBS.nurbs_eval(surface, u, v); atol=1e-14))
        @test M._occ_quadrature_d1((; patch), u, v, scratch) === d2[1:3]
        # the active knot span gives what all the rows would
        for (slot, (a, b)) in enumerate(((0, 0), (1, 0), (0, 1), (2, 0), (0, 2), (1, 1)))
            rows = [deboor(row, 2 - b, V[1+b:end-b], v) for row in eachrow(patch.nets[slot])]
            @test M._model_nurbs_homogeneous(patch, slot, u, v) === deboor(rows, 3 - a, U[1+a:end-a], u)
        end
    end
    @test (@allocated M._occ_quadrature_d1((; patch), 0.63, 0.47, scratch)) <= 128
end

# The four edges of an untrimmed patch are lines of constant parameter. Without
# pcurves for them the face went to the plane mesher, which refused it.
@testset "an untrimmed $name patch" for (name, add, height) in (
        ("B-spline", occ.add_bspline_surface, (x, y) -> 0.4 * sin(2x) * cos(1.5y)),
        ("Bezier", occ.add_bezier_surface, (x, y) -> 0.5 * (x - 1)^2 - 0.3 * (y - 1)^2))
    fresh()
    s = add([point(x, y, height(x, y)) for y in (0, 2 / 3, 4 / 3, 2) for x in (0, 2 / 3, 4 / 3, 2)], 4)
    occ.synchronize()
    g = model().surface_geometry[s]
    edges = last.(A.model.get_boundary([(2, s)], false, false))
    @test length(edges) == 4 && sort!(collect(keys(g.pcurves))) == sort(edges)
    for c in edges, x in (0, 0.7, 1)
        lo, hi = only.(bounds(1, c)); t = lo + x * (hi - lo)
        @test value(2, s, M._occ_pcurve_d0(g.pcurves[c].fwd, t)...) ≈ value(1, c, t) atol = 1e-13
    end
    # points and first derivatives read fewer nets than the full evaluation:
    # the same numbers, and few allocations
    for (u, v) in ((0.0, 0.0), (0.3, 0.7), (1.0, 0.45), (0.999, 1.0))
        full = M._occ_surface_d2(g, u, v)
        @test (M._occ_surface_point(g, u, v), M._occ_surface_d1(g, u, v)) === (full[1], full[1:3])
    end
    for f in (M._model_nurbs_patch_point, M._model_nurbs_patch_d2)
        f(g.patch, 0.3, 0.7)
        @test (@allocated f(g.patch, 0.3, 0.7)) <= 512
    end
    A.option("Mesh.MeshSizeMax", 0.5); A.mesh.generate(2)
    uv, xyz = A.mesh.get_nodes(2, s, true, true)[[3, 2]]
    @test A.model.get_value(2, s, uv) ≈ xyz atol = 1e-12
end

# The converted cap of a cylinder has no vertex table, which the mesher read.
@testset "a converted cylinder meshes in 3D" begin
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 4, 1.5); convert(3, 1)
    A.option("Mesh.MeshSizeMax", 1); A.mesh.generate(3)
    types, tags, _ = A.mesh.get_elements(3, 1)
    @test types == [4] && !isempty(tags[1])
end

# A periodic spline read from a BREP file: its upper knot is the range's end,
# which the writer rounded to just above 2π.
@testset "the last knot of a periodic spline" begin
    fresh()
    @test occ.import_shapes(joinpath(@__DIR__, "..", "fixtures", "brep_native_periodic_circle.brep")) == [(1, 1)]
    occ.synchronize()
    @test bounds(1, 1) == ([0], [6.28318530717959])
    curve = model().curve_geometry[1].curve
    for t in (0.0, 0.21, 2π / 3, 4π / 3, 6.28318530717959 - 1e-7, 2π, 6.28318530717959)
        θ, d, dd = angle_at(t, 0, 2π)
        p, dp = [cos(θ), sin(θ), 0], [-sin(θ), cos(θ), 0]
        @test value(1, 1, t) ≈ p atol = 8e-15
        @test derivative(1, t) ≈ d * dp atol = 8e-15
        @test collect(M._model_occ_curve_d2(curve, t)[3]) ≈ dd * dp - d^2 * p atol = 3e-14
        @test all(isfinite, A.model.get_second_derivative(1, 1, [t]))
    end
    inertia = [π, 0, 0, 0, π, 0, 0, 0, 2π]
    @test mass(1, 1) ≈ 2π rtol = 1e-11
    @test collect(occ.get_center_of_mass(1, 1)) ≈ zeros(3) atol = 2e-14
    @test occ.get_matrix_of_inertia(1, 1) ≈ inertia atol = 8e-14
    A.option("Mesh.MeshSizeMin", 0.4); A.option("Mesh.MeshSizeMax", 0.4); A.mesh.generate(1)
    _, xyz, t = A.mesh.get_nodes(1, 1)
    @test A.model.get_value(1, 1, t) ≈ xyz atol = 2e-13
    cells = only(A.mesh.get_elements(1, 1)[3])
    @test all(count(==(n), cells) == 2 for n in cells)         # closed
    A.mesh.clear()
    occ.dilate([(1, 1)], 0, 0, 0, 1e-12, 1e-12, 1e-12); occ.synchronize()
    @test mass(1, 1) ≈ 2π * 1e-12 rtol = 1e-11
    @test collect(occ.get_center_of_mass(1, 1)) ≈ zeros(3) atol = 2e-26
    @test occ.get_matrix_of_inertia(1, 1) ≈ 1e-36 .* inertia rtol = 1e-11 atol = 1e-47
end
