# `model.occ.get_mass`, `get_center_of_mass` and `get_matrix_of_inertia`: exact
# measures of the bound shapes, without `synchronize`. The inertia tensor is
# taken about the centroid, as Gmsh 4.15.2 does. References are closed forms,
# or Gmsh 4.15.2 where a comment says so.
const A = Tessella.API
const occ = A.model.occ
const FIXTURES = joinpath(@__DIR__, "..", "fixtures")

fresh() = (A.initialize(); A.option("General.Terminal", 0))
mass(d, t) = occ.get_mass(d, t)
center(d, t) = collect(occ.get_center_of_mass(d, t))
inertia(d, t) = occ.get_matrix_of_inertia(d, t)
tensor(xx, yy, zz, xy=0, xz=0, yz=0) = [xx, xy, xz, xy, yy, yz, xz, yz, zz]
solid(out) = only(t for (d, t) in out if d == 3)
point(p...) = occ.add_point(p...)
polyline(pts) = (p = [point(q...) for q in pts]; [occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p)])
polygon(pts, holes...) = occ.add_plane_surface([occ.add_wire(polyline(pts)); holes...])
faces(v) = sort!([abs(t) for (_, t) in A.model.get_boundary([(3, v)], false, false)])

# (name, shape, mass, centroid, inertia or nothing, tolerance)
@testset "$name" for (name, build, m, c, I, tol) in (
        ("line", () -> (1, occ.add_line(point(0, 0, 0), point(3, 4, 0))),
            5, [1.5, 2, 0], 125 / 12 .* tensor(0.64, 0.36, 1, -0.48), 1e-12),
        ("circle arc", () -> (1, occ.add_circle_arc(point(1, 0, 0), point(0, 0, 0), point(0, 1, 0))),
            π / 2, [2 / π, 2 / π, 0], tensor(π / 4 - 2 / π, π / 4 - 2 / π, π / 2 - 4 / π, 2 / π - 1 / 2), 1e-9),
        ("circle", () -> (1, occ.add_circle(0, 0, 0, 2)), 4π, [0, 0, 0], tensor(8π, 8π, 16π), 1e-9),
        ("ellipse", () -> (1, occ.add_ellipse(0, 0, 0, 2, 1)),
            9.6884482205, [0, 0, 0], tensor(5.61855692932, 16.27956516493, 21.89812209425), 1e-6),
        ("half ellipse", () -> (1, occ.add_ellipse(0, 0, 0, 2, 1; angle1=0, angle2=π)),
            4.8442241103, [0, (1 + 4π / sqrt(27)) / 4.8442241103, 0], nothing, 1e-6),
        ("B-spline", () -> (1, occ.add_bspline([point(x, y, 0) for (x, y) in ((0, 0), (1, 2), (2, 2), (3, 0))])),
            4.4368285726337923, [1.5, 0.8850296737845436, 0],
            tensor(0.9549159322853869, 4.09277687201192, 5.047692804297379), 1e-9),
        ("square with a round hole", () -> begin
                arcs = [occ.add_circle_arc(point(1 + s, 1, 0), point(1, 1, 0), point(1 - s, 1, 0)) for s in (0.5, -0.5)]
                (2, polygon(((0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0)), occ.add_wire(arcs)))
            end, 4 - π / 4, [1, 1, 0], tensor(4 / 3 - π / 64, 4 / 3 - π / 64, 8 / 3 - π / 32), 1e-9),
        ("rectangle", () -> (2, polygon(((1, 2, 1), (3, 2, 1), (3, 6, 1), (1, 6, 1)))),
            8, [2, 4, 1], tensor(32 / 3, 8 / 3, 40 / 3), 1e-12),
        ("disk", () -> (2, occ.add_disk(0, 0, 0, 1, 1)), π, [0, 0, 0], tensor(π / 4, π / 4, π / 2), 1e-9),
        ("cylinder wall", () -> (occ.add_cylinder(0, 0, 0, 0, 0, 2, 1); (2, 1)),
            4π, [0, 0, 1], tensor(10π / 3, 10π / 3, 4π), 1e-8),
        ("cone wall", () -> (occ.add_cone(0, 0, 0, 0, 0, 3, 2, 1); (2, 1)),
            3π * sqrt(10), [0, 0, 4 / 3], nothing, 1e-9),
        ("sphere surface", () -> (occ.add_sphere(0, 0, 0, 1); (2, 1)),
            4π, [0, 0, 0], tensor(8π / 3, 8π / 3, 8π / 3), 1e-7),
        ("torus surface", () -> (occ.add_torus(0, 0, 0, 3, 1); (2, 1)), 12π^2, [0, 0, 0], nothing, 1e-8),
        ("box", () -> (3, occ.add_box(0, 0, 0, 2, 1, 3)), 6, [1, 0.5, 1.5], tensor(5, 6.5, 2.5), 1e-12),
        ("wedge", () -> (3, occ.add_wedge(0, 0, 0, 4, 3, 2)),
            12, [4 / 3, 1, 1], tensor(10, 44 / 3, 50 / 3, 4), 1e-12),
        ("sphere", () -> (3, occ.add_sphere(1, 2, 3, 1)),
            4π / 3, [1, 2, 3], tensor(8π / 15, 8π / 15, 8π / 15), 1e-12),
        ("cylinder", () -> (3, occ.add_cylinder(0, 0, 0, 0, 0, 3, 2)),
            12π, [0, 0, 1.5], tensor(21π, 21π, 24π), 1e-12),
        ("frustum", () -> (3, occ.add_cone(0, 0, 0, 0, 0, 3, 2, 1)), 7π, [0, 0, 33 / 28], nothing, 1e-12),
        ("cone", () -> (3, occ.add_cone(0, 0, 0, 0, 0, 3, 2, 0)),
            4π, [0, 0, 0.75], tensor(15π / 4, 15π / 4, 24π / 5), 1e-12),
        ("torus", () -> (3, occ.add_torus(0, 0, 0, 3, 1)),
            6π^2, [0, 0, 0], tensor(303.490335333498, 303.490335333498, 577.371857463727), 1e-9),
        # sector tensors printed by Gmsh
        ("cylinder sector", () -> (3, occ.add_cylinder(0, 0, 0, 0, 0, 3, 2; angle=π / 2)),
            3π, [8 / 3π, 8 / 3π, 1.5], tensor(9.702750526092, 9.702750526092, 5.26833411103, 0.790610905254), 1e-9),
        ("cone sector", () -> (3, occ.add_cone(0, 0, 0, 0, 0, 3, 2, 0.5; angle=π / 2)), 21π / 16, nothing,
            tensor(2.973887818387, 2.973887818387, 1.599334555321, 0.112714975951, 0.461383928571, 0.461383928571), 1e-9),
        ("sphere sector", () -> (3, occ.add_sphere(0, 0, 0, 2; angle1=-π / 4, angle2=π / 4, angle3=π / 2)),
            5sqrt(2) * π / 3, nothing, tensor(5.958878968496, 5.958878968496, 3.62437645243, 0.501865106343), 1e-9),
        ("torus sector", () -> (3, occ.add_torus(0, 0, 0, 3, 1; angle=π / 2)),
            1.5π^2, [37 / 6π, 37 / 6π, 0], tensor(18.830917166708, 18.830917166708, 30.259631032599, 11.095874107916), 1e-8),
        ("lower half of a sphere", () -> occ.cut([(3, occ.add_sphere(0, 0, 0, 1))], [(3, occ.add_box(-2, -2, 0, 4, 4, 2))])[1][1],
            2π / 3, [0, 0, -0.375], tensor(0.543233729683, 0.543233729683, 0.837758040957), 1e-7),
        ("box with a spherical cavity", () -> occ.cut([(3, occ.add_box(0, 0, 0, 2, 2, 2))], [(3, occ.add_sphere(1, 1, 1, 0.5))])[1][1],
            8 - π / 6, [1, 1, 1], tensor(fill(64 / 12 - π / 60, 3)...), 1e-12),
        # no GProp arm upstream: zero mass, the origin, a zero tensor
        ("point", () -> (0, point(1, 2, 3)), 0, [0, 0, 0], zeros(9), 0),
        ("wire", () -> (-1, occ.add_wire([occ.add_line(point(1, 0, 0), point(2, 0, 0))])), 0, [0, 0, 0], zeros(9), 0),
        ("shell", () -> (occ.add_box(0, 0, 0, 1, 1, 1); (-2, 1)), 0, [0, 0, 0], zeros(9), 0),
        ("volume without a shell", () -> (3, occ.add_volume(Int[])), 0, [0, 0, 0], zeros(9), 0),
        # Gmsh's x87 cos(π/2) is 3.3e-5 off the rounded value
        ("pole of a sphere", () -> (occ.add_sphere(0, 0, 0, 2); (1, 1)), 7.694428649415526e-16, [0, 0, 2], zeros(9), 1e-4),
        # not closed: ∑ over the two disks, M = 3π·(0,0,3) for V = π
        ("two disks as a shell", () -> begin
                disks = [occ.add_disk(0, 0, z, 1, 1) for z in (0, 3)]
                (3, occ.add_volume([occ.add_surface_loop(disks)]))
            end, π, [0, 0, 2.25], nothing, 1e-9))
    fresh()
    e = build()
    @test mass(e...) ≈ m rtol = tol
    c === nothing || @test center(e...) ≈ c atol = tol
    I === nothing || @test inertia(e...) ≈ I rtol = tol atol = tol
end

@testset "unknown entities" begin
    fresh()
    for f in (occ.get_mass, occ.get_center_of_mass, occ.get_matrix_of_inertia)
        @test_throws "Unknown OpenCASCADE entity of dimension 3 with tag 99" f(3, 99)
        @test_throws "dimension" f(4, 1)
    end
end

@testset "tiny shapes, against OpenCASCADE's thresholds" begin
    # The threshold for areas and volumes is 1e-20, not Precision::Confusion.
    # Gmsh: mass 1.0000000002e-18, face 1.000000000279556e-12.
    fresh()
    v = occ.add_box(1, 2, 3, 1e-6, 1e-6, 1e-6)
    @test mass(3, v) ≈ 1e-18 rtol = 1e-8
    @test mass(2, 1) ≈ 1.000000000279556e-12 rtol = 1e-12
    @test center(3, v) ≈ [1.0000005, 2.0000005, 3.0000005] atol = 1e-9
    @test center(2, 1) ≈ [1, 2.0000005, 3.0000005] atol = 1e-12
    v = occ.add_box(1, 1, 1, 2e-7, 2e-7, 2e-7)
    @test mass(3, v) ≈ 8e-21 rtol = 1e-8
    @test center(3, v) == [0, 0, 0]
end

@testset "shapes far from the origin of space, of their plane or of their line" begin
    fresh()
    # Fluxes about the global origin put this centre 30 units outside the box.
    v = occ.add_box(1e9, 1e9, 1e9, 2, 2, 2)
    @test mass(3, v) ≈ 8 rtol = 1e-12
    @test center(3, v) ≈ fill(1e9 + 1, 3) rtol = 0 atol = 1e-6
    @test inertia(3, v) ≈ 16 / 3 .* tensor(1, 1, 1) rtol = 1e-9 atol = 1e-9
    v = solid(occ.cut([(3, occ.add_box(1e6, 0, 0, 1, 1, 1))], [(3, occ.add_box(1e6 + 0.25, 0.25, -1, 0.5, 0.5, 3))])[1])
    @test mass(3, v) ≈ 0.75 rtol = 1e-12
    @test center(3, v) ≈ [1e6 + 0.5, 0.5, 0.5] rtol = 0 atol = 1e-9
    # A loft cut by a cylinder has whole spline patches beside a trimmed one. About the
    # global origin the small gaps between them moved this centre by 0.038.
    function cut_loft(x)
        ring(z, h) = (p = [point(x + a, b, z) for (a, b) in ((-h, -h), (h, -h), (h, h), (-h, h))];
            occ.add_wire([occ.add_line(p[i], p[mod1(i + 1, 4)]) for i in 1:4]))
        loft = solid(occ.add_thru_sections([ring(0.0, 1.0), ring(1.0, 0.6), ring(2.0, 1.2)]))
        return solid(occ.cut([(3, loft)], [(3, occ.add_cylinder(x + 0.4, 0, 1, 2, 0, 0, 0.2))])[1])
    end
    near, far = cut_loft(0.0), cut_loft(1e5)
    @test mass(3, far) ≈ mass(3, near) rtol = 1e-10
    @test center(3, far) .- [1e5, 0, 0] ≈ center(3, near) rtol = 0 atol = 1e-8
    # The disk keeps the plane record of a square centred 1.3e5 away; the
    # moments about that origin cancelled to (1.21, -0.14, 1.07).
    f = occ.intersect([(2, occ.add_rectangle(0, 0, 0, 2e5, 2e5))], [(2, occ.add_disk(1e4, 1e4, 0, 1, 1))])[1][1][2]
    @test mass(2, f) ≈ π rtol = 1e-13
    @test center(2, f) ≈ [1e4, 1e4, 0] atol = 1e-9
    @test inertia(2, f) ≈ tensor(π / 4, π / 4, π / 2) rtol = 1e-11
    # OpenCASCADE keeps a split line's parameters: Gmsh writes the last
    # millimetre of a line of 1e6 over [999999.999, 1e6]. Its tensor was -31.9.
    fresh()
    occ.import_shapes(joinpath(FIXTURES, "occ_brep_line_far_parameter.brep")); occ.synchronize()
    @test A.model.get_parametrization_bounds(1, 1) == ([999999.999], [1e6])
    L = mass(1, 1)
    @test inertia(1, 1)[[5, 9]] ≈ fill(L^3 / 12, 2) rtol = 1e-6
    @test maximum(abs, inertia(1, 1)[[1, 2, 3, 4, 6, 7, 8]]) <= 1e-20
    fresh()
    occ.fragment([(1, occ.add_line(point(1e6, 0, 0), point(0, 0, 0)))], [(0, point(1e-3, 0, 0))])
    c = only(t for (_, t) in occ.get_entities(1) if mass(1, t) < 1)
    L = mass(1, c)
    @test L ≈ 1e-3 rtol = 1e-6
    @test inertia(1, c)[[5, 9]] ≈ fill(L^3 / 12, 2) rtol = 1e-9
    @test abs(inertia(1, c)[1]) <= 1e-24
end

@testset "centroidal inertia of short circular arcs" begin
    fresh()
    # The first arc had negative polar inertia. The second has very little
    # inertia about y. Check that entry separately from the larger moments.
    for (angle1, angle2, radius) in ((1.0, 1.00001, 1e5), (0.0, 1e-5, 1e5),
                                    (0.0, 1.0, 1.0), (0.0, 1.001, 1.0))
        arc = occ.add_circle(0, 0, 0, radius; angle1, angle2)
        # Integrate the Cartesian coordinates between the original endpoints
        # in high precision, then shift the moments to the centroid.
        a, b, r = BigFloat(angle1), BigFloat(angle2), BigFloat(radius)
        Δ = b - a
        dx, dy = sin(b) - sin(a), cos(a) - cos(b)
        d = (sin(2b) - sin(2a)) / 4
        xx = Δ / 2 + d - dx^2 / Δ
        yy = Δ / 2 - d - dy^2 / Δ
        xy = (sin(b)^2 - sin(a)^2) / 2 - dx * dy / Δ
        expected = Float64.(r^3 .* tensor(yy, xx, xx + yy, -xy))
        @test all(isapprox.(inertia(1, arc), expected; rtol=1e-12))
    end
end

@testset "plane segments bounded by a short conic arc and its chord" begin
    for (a, b, angle) in ((1e6, 1e6, 1e-5), (5e5, 2e5, 2e-5), (3.0, 2.0, 0.25))
        fresh()
        arc = a == b ? occ.add_circle(0, 0, 0, a; angle2=angle) :
                       occ.add_ellipse(0, 0, 0, a, b; angle2=angle)
        face = occ.add_plane_surface([occ.add_wire([arc, occ.add_line(2, 1)])])
        # The unit circular segment has its centroid on the bisector.
        # Stretch that segment to the ellipse after computing its moments.
        h = BigFloat(angle) / 2
        s, c = sincos(h)
        area = h - s * c
        radius = 2s^3 / (3area)
        @test mass(2, face) ≈ Float64(a * b * area) rtol = 1e-10
        @test center(2, face) ≈ Float64.([a * c * radius, b * s * radius, 0]) rtol = 0 atol = 64eps(a)
        u2 = h / 4 - sin(4h) / 16 - area * radius^2
        v2 = h / 4 - sin(2h) / 6 + sin(4h) / 48
        @test inertia(2, face)[1] ≈ Float64(a * b^3 * (s^2 * u2 + c^2 * v2)) rtol = 1e-5
    end
end

@testset "revolved polygon by $φ" for φ in (2π, π / 3)
    # L profile [1,3]×[0,1] ∪ [1,2]×[1,3]: tensor from ∬ r^a z^b dr dz.
    # Gmsh's diagonal for the full turn: 119.006521711 (twice), 172.787595947.
    s, c = sincos(φ)
    volume = 7φ
    first_moments = [40 / 3 * s, 40 / 3 * (1 - c), 8φ]
    second = [27.5(φ / 2 + sin(2φ) / 4) 27.5s^2/2 41/3*s
              27.5s^2/2 27.5(φ / 2 - sin(2φ) / 4) 41/3*(1-c)
              41/3*s 41/3*(1-c) 43/3*φ]
    Q = second - first_moments * first_moments' / volume
    expected = vec(tr(Q) * Matrix(I, 3, 3) - Q)
    fresh()
    profile = polygon(((1, 0, 0), (3, 0, 0), (3, 0, 1), (2, 0, 1), (2, 0, 3), (1, 0, 3)))
    v = solid(occ.revolve([(2, profile)], 0, 0, 0, 0, 0, 1, φ))
    @test mass(3, v) ≈ volume rtol = 1e-14
    @test inertia(3, v) ≈ expected rtol = 1e-12 atol = 1e-12
end

@testset "cone and torus pieces at $offset" for (offset, tol) in (((0, 0, 0), 1e-9), ((1e6, 0, 0), 1e-4))
    # Trimmed quadric faces were once integrated over a triangulated polygon
    # about the global origin: the torus piece measured 38.6 at 1e6. The
    # section traces carry the remaining error (Gmsh: 7e-7). References are
    # independent quadratures.
    close(a, b) = all(abs.(a .- b) .<= tol .* max.(abs.(b), 1))
    cut(d, t, b) = solid(occ.intersect([(d, t)], [(3, occ.add_box(offset .+ b[1:3]..., b[4:6]...))])[1])
    fresh()
    v = cut(3, occ.add_cone(offset..., 0, 0, 2, 1, 0.3), (-2, 0.2, -1, 4, 2, 4))
    @test mass(3, v) ≈ 0.9450324504185325 rtol = tol
    @test close(center(3, v), offset .+ (0, 0.4462830610684868, 0.5966258804653057) |> collect)
    @test inertia(3, v) ≈ tensor(0.224705743943465, 0.328576111304416, 0.161725544709443, 0, 0, 0.0288493111647371) rtol = tol
    v = cut(3, occ.add_torus(offset..., 2, 0.5), (0.5, -3, -1, 3, 6, 2))
    @test mass(3, v) ≈ 4.140535129688177 rtol = tol
    @test close(center(3, v) .- offset, [1.492964661889279, 0, 0])
    @test inertia(3, v) ≈ tensor(7.43341038957881, 1.29522791668461, 8.21105215502991) rtol = tol
    occ.synchronize()
    sides = [f for f in faces(v) if A.model.get_type(2, f) == "Torus"]      # split at the seam
    @test length(sides) == 2
    for f in sides
        s = sign(center(2, f)[2])
        @test mass(2, f) ≈ 8.280117094325643 rtol = tol
        @test close(center(2, f) .- offset, [1.516806210337793, s * 1.185668865624619, 0])
        @test inertia(2, f) ≈ tensor(4.57122710757951, 3.44109615219982, 5.94205569493524, s * 1.93214045180643) rtol = tol
    end
end

# A box that cuts a sphere off its centre leaves section curves that are
# neither parallels nor meridians. Their length "did not converge": the
# centroid's component normal to the plane is rounding noise.
@testset "traced section curves" begin
    fresh()
    occ.cut([(3, occ.add_box(-1, -1, -1, 2, 2, 2))], [(3, occ.add_sphere(0.8, 0.55, 0.35, 0.6))]); occ.synchronize()
    # circle in x = 1, cut off at y = 1
    r = sqrt(0.32); φ = acos(0.45 / r)
    arcs = [t for (_, t) in A.model.get_entities(1) if A.model.get_type(1, t) != "Line" &&
            all(isapprox(A.model.get_bounding_box(1, t)[k], 1; atol=1e-6) for k in (1, 4))]
    lengths = [mass(1, t) for t in arcs]
    @test sum(lengths) ≈ 2r * (π - φ) rtol = 1e-8
    @test sum(lengths .* [center(1, t) for t in arcs]) / sum(lengths) ≈
        [1, 0.55 - r * sin(φ) / (π - φ), 0.35] atol = 1e-7
    # each box follows the edge's own range
    for t in arcs
        lo, hi = only.(A.model.get_parametrization_bounds(1, t))
        p = reshape(A.model.get_value(1, t, collect(range(lo, hi; length=201))), 3, :)
        b = collect(A.model.get_bounding_box(1, t))
        @test b ≈ [vec(minimum(p; dims=2)); vec(maximum(p; dims=2))] atol = 1e-3
    end
end

@testset "faces converted to NURBS" begin
    # The volume integrated a trimmed cap over its whole square (6.855457).
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 2, 1); occ.convert_to_nurbs([(3, 1)]); occ.synchronize()
    v = occ.add_volume([occ.add_surface_loop([1, 2, 3])]); occ.synchronize()
    @test mass(3, v) ≈ 2π rtol = 1e-9
    @test center(3, v) ≈ [0, 0, 1] atol = 1e-9
    # A converted Boolean piece keeps its trimming wires.
    for build in (() -> occ.add_cylinder(0, 0, 0, 0, 0, 2, 1), () -> occ.add_cone(0, 0, 0, 0, 0, 2, 1, 0.3),
                  () -> occ.add_sphere(0, 0, 0, 1), () -> occ.add_torus(0, 0, 0, 2, 0.5))
        fresh()
        v = solid(occ.intersect([(3, build())], [(3, occ.add_box(0.2, -3, -1, 4, 6, 4))])[1])
        measures() = (occ.synchronize(); (mass(3, v), center(3, v), sort!([mass(2, f) for f in faces(v)])))
        before = measures()
        occ.convert_to_nurbs([(3, v)])
        after = measures()
        @test after[1] ≈ before[1] rtol = 1e-7
        @test after[2] ≈ before[2] atol = 1e-6
        @test after[3] ≈ before[3] rtol = 1e-7
    end
end

# Solids of one closed patch on its natural bounds (`+2 0` for the fixture's
# locations drops their transform). The weighted patch's section is the
# rational cubic x = (1-6u²+7u³)/(1+u³), y = (3u-3u²)/(1+u³), scaled by
# (1-z²)/2; its moments are independent 60-digit Green integrals.
@testset "natural patch solids: $name" for (name, volume, centroid, tensor0) in (
        ("natural_sphere", 4π / 3, zeros(3), tensor(8π / 15, 8π / 15, 8π / 15)),
        ("natural_torus", π^2 / 8, zeros(3), π^2 / 8 .* tensor(69 / 128, 69 / 128, 67 / 64)),
        ("weighted_closed", 0.060643007402725003, [0.28014171466987302, 0.16470712757482137, 0],
            tensor(0.0090184087660961650, 0.0092088865132836452, 0.00090072173574409504, 0.00014805187961320998)))
    source = replace(read(joinpath(FIXTURES, "brep_native_$name.brep"), String), r"(?m)^\+4 0[ \t]*\r?$" => "+2 0")
    path = joinpath(mktempdir(), "natural.brep"); write(path, source)
    precision = iszero(centroid) ? 1e-12 : 1e-10
    function load()
        fresh()
        occ.import_shapes(path)
        isempty(occ.get_entities(3)) && occ.add_volume([occ.add_surface_loop([1])])
    end
    for (scale, shift) in ((1, (0, 0, 0)), (1, (1e8, -2e8, 3e8)), (1e-3, (0, 0, 0)), (1e-3, (1e9, -2e9, 3e9)))
        # the poles of a general patch round to the spacing at 1e9
        name == "weighted_closed" && shift[1] == 1e9 && continue
        load()
        scale == 1 || occ.dilate([(3, 1)], 0, 0, 0, scale, scale, scale)
        iszero(shift[1]) || occ.translate([(3, 1)], shift...)
        @test mass(3, 1) ≈ volume * scale^3 rtol = 2e-10
        @test center(3, 1) ≈ scale .* centroid .+ shift rtol = 0 atol = max(precision * scale, 4eps(maximum(abs, Float64.(shift))))
        @test inertia(3, 1) ≈ tensor0 .* scale^5 rtol = 2e-9 atol = 2e-12scale^5 * maximum(tensor0)
    end
    if name == "weighted_closed"      # factors whose product, not whose parts, is 1
        load(); occ.dilate([(3, 1)], 0, 0, 0, 1e200, 1e-100, 1e-100)
        @test mass(3, 1) ≈ volume rtol = 2e-10
        @test all(isapprox.(center(3, 1), centroid .* [1e200, 1e-100, 1e-100]; rtol=2e-9, atol=1e-112))
    end
end

# When two orders of the quadrature agree. No solid above notices a criterion
# that always holds, so it is tested by itself.
@testset "convergence of the natural quadrature" begin
    converged(a, b) = Tessella.Model._occ_natural_integrals_converged(a, b, (:volume,))
    sums(volume, scale) = (volume=volume, absolute=(volume=scale,))
    @test !converged(sums(1.0, 1.0), sums(2.0, 2.0))
    @test !converged(sums(1.0, 1.0), sums(2.0, Inf))
    @test converged(sums(0.0, 1.0), sums(1e-13, 1.0))        # rounding of a cancelling sum
end

@testset "Gauss rule of order $order" for order in (8, 16, 32, 64, 128)
    x, w = Tessella.Model._occ_natural_gauss_rule(order)
    @test all(0 .< x .< 1) && all(>(0), w)
    @test sum(w) ≈ 1 atol = 3e-15
    @test all(isapprox(2sum(w .* x .^ d), 2 / (d + 1); rtol=3e-12, atol=3e-15) for d in 0:2:2order-2)
end
