# `model.occ.add_thru_sections`, `add_pipe` and `add_thick_sections`.
# References are closed forms or Gmsh 4.15.2 (`BRepOffsetAPI_ThruSections`,
# `BRepOffsetAPI_MakePipe`).
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
point(p...) = occ.add_point(p...)
function loop(P)
    p = [point(q...) for q in P]
    return occ.add_curve_loop([occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p)])
end
square(h, z, x=0) = loop([(x + h * a, h * b, z) for (a, b) in ((1, 1), (-1, 1), (-1, -1), (1, -1))])
circle(r, z, x=0, y=0) = occ.add_curve_loop([occ.add_circle(x, y, z, r)])
segment(a, b) = occ.add_wire([occ.add_line(point(a...), point(b...))])
mass(d, t) = occ.get_mass(d, t)
center(d, t) = collect(occ.get_center_of_mass(d, t))
counts() = (occ.synchronize(); [length(A.model.get_entities(d)) for d in 0:3])
kernel() = A._with_model(m -> m.occ_kernel)
function unchanged(message, call)
    before = deepcopy(kernel())
    @test_throws message call()
    @test kernel() == before
end

@testset "lofts of circles" begin
    fresh()
    @test occ.add_thru_sections([circle(1, 0), circle(0.5, 2)]) == [(3, 1)]
    @test mass(3, 1) ≈ 7π / 6 rtol = 1e-6
    @test center(3, 1)[1:2] ≈ [0, 0] atol = 1e-6
    @test center(3, 1)[3] ≈ 2 * 2.75 / 7 rtol = 1e-4
    @test collect(occ.get_bounding_box(3, 1)) ≈ [-1, -1, 0, 1, 1, 2] atol = 1e-6
    @test length(occ.get_entities(2)) == 3
    (d, wall), = occ.add_thru_sections([circle(1, 4), circle(0.5, 6)]; makeSolid=false)
    @test d == 2
    @test mass(2, wall) ≈ 1.5π * sqrt(4.25) rtol = 1e-3
    waist = only(occ.add_thru_sections([circle(1, 8), circle(0.6, 9), circle(0.9, 10)]))
    @test 0.36 * 2π < mass(waist...) < 2π
    # the converted sections kept their angle charts and the loft threw
    fresh()
    @test occ.add_thru_sections([circle(0.5, 0), circle(0.2, 1, 0.1, 0.05)]; makeRuled=true) == [(3, 1)]
    @test counts() == [2, 3, 3, 1]
    @test sort!([mass(2, t) for t in 1:3 if A.model.get_type(2, t) == "Plane"]) ≈ [0.04π, 0.25π] rtol = 1e-12
end

# The per-face centroid test flipped the notch of a U (Gmsh 7.0), and circles
# lofted around a ring past 180° came out inside-out.
@testset "lofts are oriented by their winding" begin
    U = ((0, 0), (3, 0), (3, 3), (2, 3), (2, 1), (1, 1), (1, 3), (0, 3))
    for makeRuled in (true, false), z in ((0, 1), (1, 0))
        fresh()
        v = only(occ.add_thru_sections([loop([(x, y, h) for (x, y) in U]) for h in z]; makeRuled))
        @test mass(v...) ≈ 7 rtol = 1e-12
        @test center(v...) ≈ [1.5, 19 / 14, 0.5] atol = 1e-12
    end
    for side in (1, -1)                      # of the ring where the seams lie
        fresh()
        v = only(occ.add_thru_sections([begin
            s, c = sincosd(a)
            occ.add_curve_loop([occ.add_circle(c, s, 0, 0.2; zAxis=[-s, c, 0], xAxis=[side * c, side * s, 0])])
        end for a in (0, 90, 180, 270)]))
        @test mass(v...) ≈ 0.5906194 rtol = 1e-6
    end
end

@testset "ruled lofts" begin
    fresh()
    v = only(occ.add_thru_sections([square(1, 0), square(0.5, 2)]; makeRuled=true))
    @test mass(v...) ≈ 14 / 3 rtol = 1e-9
    @test center(v...) ≈ [0, 0, 11 / 14] atol = 1e-9
    needle = only(occ.add_thru_sections([square(1, 5), square(1e-3, 7)]; makeRuled=true))
    @test mass(needle...) ≈ 2 / 3 * (4 + 4e-3 + 4e-6) rtol = 1e-9
    # A ruling from a rational section (end weights 2) to a line runs at a
    # rational pace; a linear pcurve put the seams' points off the surface.
    s = occ.add_bspline([point(x, y, 9) for (x, y) in ((0, 0), (1, 1), (2, -1), (3, 0))]; degree=3, weights=[2.0, 1, 1, 2])
    rational = only(occ.add_thru_sections([occ.add_wire([s]), segment((0, 0.5, 10), (3, 0.5, 10))]; makeSolid=false, makeRuled=true))
    occ.synchronize()
    checked = 0
    for (_, f) in [rational; A.model.get_boundary([v], false, false)]
        surface = kernel().shapes[kernel().bindings[(2, f)]].geometry.geometry
        for (e, entry) in get(surface, :pcurves, ()), pcurve in (entry.fwd, entry.rev), x in (0.1, 0.25, 0.5, 0.75, 0.9)
            pcurve === nothing && continue
            lo, hi = only.(A.model.get_parametrization_bounds(1, e))
            t = lo + x * (hi - lo)
            @test collect(M._occ_surface_point(surface, M._occ_pcurve_d0(pcurve, t)...)) ≈ A.model.get_value(1, e, [t]) atol = 1e-12
            checked += 1
        end
    end
    @test checked >= 20
end

# Walls between two sections: a cylinder or a cone around one axis, a plane between
# parallel or coplanar lines, else a ruled surface over the longer parameter range of
# the two (points of Gmsh's getValue).
@testset "ruled walls between $name" for (name, sections, type, low, high, uv, xyz) in (
        ("equal circles", () -> [circle(0.5, 0), circle(0.5, 1)], "Cylinder", [0, 0], [2π, 1],
            (0.6π, 0.6), (0.5cos(0.6π), 0.5sin(0.6π), 0.6)),
        ("coaxial circles", () -> [circle(0.5, 1), circle(0.3, 0)], "Cone", [0, 0], [2π, sqrt(1.04)],
            (0.6π, 0.6sqrt(1.04)), (0.38cos(0.6π), 0.38sin(0.6π), 0.4)),
        ("shifted circles", () -> [circle(0.5, 0), circle(0.3, 1, 0.2)], "BSpline surface", [0, 0], [2π, 1],
            (0.6π, 0.6), (0.12 + 0.38cos(0.6π), 0.38sin(0.6π), 0.6)),
        ("squares", () -> [square(1, 0), square(0.5, 2)], "Plane", nothing, nothing, nothing, nothing),
        ("closed splines", () -> [occ.add_curve_loop([occ.add_spline((p = [point(r * cospi(0.4i), r * sinpi(0.4i), z) for i in 0:4]; [p; p[1]]))])
            for (r, z) in ((0.5, 0), (0.4, 1))], "BSpline surface", nothing, nothing, nothing, nothing))
    fresh()
    @test occ.add_thru_sections(sections()) == [(3, 1)]
    occ.synchronize()
    @test A.model.get_type(2, 1) == type
    low === nothing || @test all(isapprox.(A.model.get_parametrization_bounds(2, 1), (low, high); atol=1e-12))
    uv === nothing || @test A.model.get_value(2, 1, collect(uv)) ≈ collect(xyz) atol = 1e-12
    A.mesh.generate(3)
    @test sum(A.mesh.get_element_qualities(Int.(A.mesh.get_elements_by_type(4)[1]), "volume")) ≈ mass(3, 1) rtol = 0.06
end

# A face made of an end's wire keeps the wire, but turns it where it runs clockwise about
# the normal that BRepBuilderAPI_FindPlane sets: that of a circle, or through the first
# point, the farthest one and the first farthest from their line (Gmsh 4.15.2).
@testset "the ends of a loft" begin
    corners(z, h=0, w=1) = [(h, h, z), (h + w, h, z), (h + w, h + w, z), (h, h + w, z)]
    curves(t) = Int.(last.(A.model.get_boundary([(2, t)], false, true)))
    fresh(); w = [loop(corners(0)), loop(corners(1, 0.2, 0.5))]
    occ.add_thru_sections(w); occ.synchronize()
    @test occ.get_max_tag(-1) == 6                       # two loops and four walls: the ends add none
    @test curves(5) == [-4, -3, -2, -1] && curves(6) == [-8, -7, -6, -5]
    @test [Int.(occ.get_curve_loops(t)[2][1]) for t in 5:6] == [[1, 4, 3, 2], [5, 6, 7, 8]]
    @test all(isapprox.(A.model.get_parametrization_bounds(2, 5), ([0, -sqrt(0.5)], [sqrt(2), sqrt(0.5)]); atol=1e-12))
    @test Int.(last.(A.model.get_boundary([(3, 1)], false, true))) == [1, 2, 3, 4, 5, -6]
    fresh(); occ.add_thru_sections([loop(corners(0)), loop(corners(1, 0.2, 0.5)), loop(corners(2))]); occ.synchronize()
    @test curves(5) == [-13, -23, -20, -17] && curves(6) == [-24, -22, -19, -15]
    fresh(); occ.add_thru_sections([occ.add_curve_loop([-occ.add_circle(0, 0, z, r)]) for (z, r) in ((0, 0.5), (1, 0.3))]); occ.synchronize()
    @test curves(2) == [1] && curves(3) == [2]
end

# Closed sections with different numbers of edges are cut where the corners of the
# others are seen from the centre; Gmsh pairs the first edges and leaves the solid open.
# From a square of half side h to a circle of radius R, the areas and the mixed area
# 8√2hR/π count a third each.
@testset "$name" for (name, sections, options, walls, volume) in (
        ("square to circle", () -> [square(0.4, 0), circle(0.5, 1)], (;), 4, (0.64 + 1.6sqrt(2) / π + 0.25π) / 3),
        ("circle to square", () -> [circle(0.5, 0), square(0.4, 1)], (;), 4, (0.64 + 1.6sqrt(2) / π + 0.25π) / 3),
        ("triangle to square, turned the other way",
            () -> [loop([(0.4, -0.4, 0), (-0.4, -0.4, 0), (0, 0.5, 0)]), square(0.4, 1)], (;), 5, nothing),
        ("square, circle, square", () -> [square(0.4, 0), circle(0.5, 1), square(0.4, 2)], (; makeRuled=true), 8,
            2 * (0.64 + 1.6sqrt(2) / π + 0.25π) / 3),
        ("square, circle, square, smooth", () -> [square(0.4, 0), circle(0.5, 1), square(0.4, 2)], (;), 4, nothing))
    fresh()
    v = only(occ.add_thru_sections(sections(); options...)); occ.synchronize()
    @test length(A.model.get_boundary([v], false, false)) == walls + 2
    volume === nothing || @test mass(v...) ≈ volume rtol = 1e-10
    A.option("Mesh.MeshSizeMax", 0.1); A.mesh.generate(3)
    @test sum(A.mesh.get_element_qualities(Int.(A.mesh.get_elements_by_type(4)[1]), "volume")) ≈ mass(v...) rtol = 5e-3
end

# OpenCASCADE's conics are 1e-7 off whatever their size: Gmsh's loft of circles of one
# micrometre is 5 % too small. A stretched line keeps its parameter range; its traces
# in the plane it bounds went a part of their way only. A wire keeps the curves it was
# made of, which take new numbers in the faces made of it (tags of Gmsh 4.15.2).
@testset "small circles, stretched lines, curves moved from their wire" begin
    volume(s) = (fresh(); mass(only(occ.add_thru_sections([circle(r * s, z * s) for (r, z) in ((1, 0), (0.6, 1), (0.9, 2))]))...) / s^3)
    @test all(v -> isapprox(v, 3.29809; rtol=1e-4), (volume(1e-6), volume(1)))
    unit(z=0) = loop([(x, y, z) for (x, y) in ((0, 0), (1, 0), (1, 1), (0, 1))])
    lines = [(1, t) for t in 1:4]
    fresh(); unit(); occ.dilate(lines, 0, 0, 0, 2, 3, 1)
    s = occ.add_plane_surface([occ.add_curve_loop(1:4)])
    @test mass(2, s) ≈ 6 rtol = 1e-12
    occ.synchronize()
    @test A.model.get_closest_point(1, 1, [0.7, 1.1, 0.3])[2] ≈ [0.35] atol = 1e-12
    bounds(d, t) = Int.(last.(A.model.get_boundary([(d, t)], false, true)))
    fresh(); w = unit(); occ.translate(lines, 5, 0, 0)
    s = occ.add_plane_surface([w]); occ.synchronize()
    @test mass(2, s) ≈ 1 && counts() == [8, 8, 1, 0] && bounds(2, s) == [5, 6, 7, 8]
    fresh(); w = unit(); occ.translate(lines, 5, 0, 0); v = only(occ.add_thru_sections([w, unit(1)])); occ.synchronize()
    @test mass(v...) ≈ 1 && counts() == [12, 16, 6, 1] && bounds.(2, 1:4) == [[9, 10, -5, -11], [12, 13, -6, -10], [14, 15, -7, -13], [16, 11, -8, -15]]
end

# OpenCASCADE approximates the compatible section poles in v
# (Approx_BSplComputeLine): chord-length parameters over the poles of the
# closed section, one Bezier of degree n-1 where maxDegree allows it, else knots
# at fractional-index parameters, or the C2 cubic through all sections.
# Volumes are Gmsh's getMass where it integrates its own surface to 1e-12, else
# 16-point Gauss per knot span of Gmsh's surface. `at` are Gmsh's getValue.
const S3 = [(1, 0, 0), (0.5, 1, 0), (0.8, 2.5, 0)]
const S5 = [(1, 0, 0), (0.5, 1, 0.1), (0.8, 2.5, 0), (0.6, 3.0, 0.2), (1.1, 4.5, 0)]
wavy(n) = [(1 + 0.3sin(1.7i), 0.6i + 0.08i^2, 0.04i * (-1)^i) for i in 0:n-1]
@testset "smooth loft of $(length(sections)) squares, $options" for (sections, options, volume, degree, knots, at, tol) in (
        (S3, (;), 3.96972736527163, 2, [0, 1], (), 0),
        (S5[1:4], (;), 5.40813485316669, 3, [0, 1], (), 0),
        (S5, (;), 7.36347848441191, 4, [0, 1], (), 0),
        ([(1, 0, 0), (0.5, 1, 0.3), (0.8, 2.5, 0)], (;), 3.96943039167197, 2, [0, 1], (), 0),
        (S3, (; parametrization="IsoParametric"), 3.98933333333333, 2, [0, 1], (), 0),
        (S3, (; parametrization="Centripetal"), 3.99110958981064, 2, [0, 1], (), 0),
        # this skin turns back just above its first section: only the signed
        # volume of the shell orients it
        (S5, (; parametrization="IsoParametric"), 8.29294618139063, 4, [0, 1], (), 0),
        (S5, (; parametrization="Centripetal"), 7.88224531234533, 4, [0, 1], (), 0),
        (S5, (; maxDegree=2), 8.8068269445373, 2, [0, 0.34578789700849644, 0.6310447142925487, 1],
            (((0.3, 0.1), (0.35455122756586532, 0.65077191660531319, 0.37859144076165974)),
             ((0.7, 0.45), (-0.3819901221711664, 0.81106232085753505, 2.0295618317805064)),
             ((0.1, 0.97), (0.85483055915307515, 0.97170224484434176, 4.353873462919319))), 1e-12),
        (S5, (; maxDegree=3), 7.5508327605934, 3, [0, 0.5522210348218949, 1], (), 0),
        (S5, (; maxDegree=3, continuity="C1"), 7.1046403566006, 3,
            [0, 0.2425713281017972, 0.5522210348218949, 0.6704565540278756, 1],
            (((0.3, 0.1), (0.3896167706667592, 0.47009028263981134, 0.3409262725852758)),
             ((0.5, 0.8), (0.43806078190863218, 0.33733487284371272, 3.5210089798907571)),
             ((0.1, 0.97), (0.8348576407561763, 0.82441709838554711, 4.3266261951281608))), 1e-12),
        (S3, (; maxDegree=1), 3.96972736527163, 2, [0, 1], (), 0),       # OpenCASCADE's minimum is 2
        (wavy(6), (; maxDegree=4), 23.6978522758551, 3,
            [0, 0.142977101252968, 0.320606681143973, 0.5117343290869322, 0.7545214187953211, 1], (), 0),
        (wavy(7), (; maxDegree=4), 29.431616717225, 4, [0, 0.39515446499671075, 0.39515446499671075, 1], (), 0),
        # end tangents from fits of 9 sections, solved through normal equations
        (wavy(10), (;), 47.1991235787042, 3,
            [0, 0.06106826994621732, 0.13693728001954814, 0.21857157457777499, 0.32227061032431625, 0.42711923385668465,
             0.5531294568051872, 0.6847612532456019, 0.8397680092022143, 1],
            (((0.3, 0.1), (0.58030195433690346, 1.1468831323838273, 1.0857243694419025)),
             ((0.5, 0.8), (-2.1090516948875599, 1.2630421212316698, 9.8080829872774018)),
             ((0.1, 0.97), (8.2227505205699671, 0.87766899961034994, 10.337270227297008))), 1e-9),
        (wavy(12), (; maxDegree=5), 65.3026029373752, 5,
            [0; fill(0.21115435858773968, 3); fill(0.5404870885419444, 3); 1],
            (((0.3, 0.1), (0.45298512590906792, 0.92709594784194327, 1.5116386197948533)),
             ((0.7, 0.45), (-0.062161745274470347, 0.68332289746935626, 7.2028212023384208)),
             ((0.1, 0.97), (2.5908587579865681, 0.76999335228556287, 15.619811260319462))), 1e-12))
    fresh()
    n = length(sections)
    @test occ.add_thru_sections([square(s...) for s in sections]; options...) == [(3, 1)]
    @test mass(3, 1) ≈ volume rtol = 1e-11
    @test counts() == [4n, 4n + 12, 6, 1]                  # the sections stay
    surface = kernel().shapes[kernel().bindings[(2, 1)]].geometry.geometry.patch.surface
    @test surface.degree_v == degree
    @test length(surface.knots_v) == 2degree + length(knots)
    @test surface.knots_v[degree+1:end-degree] ≈ knots atol = 1e-14
    @test all(isapprox(A.model.get_value(2, 1, collect(uv)), collect(p); atol=tol) for (uv, p) in at)
end

@testset "Geometry.OCCThruSectionsDegree" begin
    lofts(; options...) = (occ.add_thru_sections([square(s...) for s in S5]; options...); mass(3, occ.get_max_tag(3)))
    fresh(); A.option("Geometry.OCCThruSectionsDegree", 2)
    @test lofts() ≈ 8.8068269445373 rtol = 1e-11
    @test lofts(maxDegree=3) ≈ 7.5508327605934 rtol = 1e-11
end

# Gmsh 4.15.2 closes a loft only between two flat ends. With a bent one the walls alone make
# the solid. They can be meshed, the open volume stays empty.
@testset "a loft with a bent end" begin
    fresh()
    bottom = [(-0.5, -0.5, 0), (0.5, -0.5, 0), (0.5, 0.5, 0), (-0.5, 0.5, 0)]
    top = [(0.1, 0.1, 1), (0.8, 0, 1), (1, 0.9, 1), (0, 0.7, 1.2)]
    @test occ.add_thru_sections([loop(bottom), loop(top)]) == [(3, 1)]
    @test counts() == [8, 12, 4, 1]
    @test [mass(2, t) for t in 1:4] ≈ [0.983386749, 1.015941356, 1.190202471, 0.969444715] rtol = 1e-7
    A.option("Mesh.MeshSizeMax", 0.2); A.option("Mesh.MeshSizeMin", 0.2); A.mesh.generate(3)
    @test length(only(A.mesh.get_elements(2)[2])) == 273
    @test isempty(A.mesh.get_elements(3)[2])
    # so does any volume whose faces do not close: a box without its top
    fresh(); occ.add_box(0, 0, 0, 1, 1, 1); occ.synchronize()
    occ.add_volume([occ.add_surface_loop(1:5)]); occ.remove([(3, 1)]); occ.synchronize()
    A.option("Mesh.MeshSizeMax", 0.5); A.mesh.generate(3)
    @test isempty(A.mesh.get_elements(3)[2]) && !isempty(A.mesh.get_elements(2, 1)[2])
end

@testset "tags and errors of lofts" begin
    fresh()                                                # tag 0 is unset here
    @test occ.add_thru_sections([square(1, 0), square(0.5, 1)]; tag=0) == [(3, 1)]
    @test occ.add_thru_sections([square(1, 2), square(0.5, 3)]; tag=0, makeSolid=false) == [(2, t) for t in 7:10]
    @test occ.add_thru_sections([circle(1, 6), circle(0.5, 7)]; tag=50, makeSolid=false) == [(2, 50)]
    w = [square(1, 4), square(0.5, 5)]
    for (message, wires, options) in (
            ("at least 2 wires", w[1:1], (;)), ("Unknown OpenCASCADE", [w[1], 99999], (;)),
            ("smoothing", w, (; smoothing=true)), ("continuity", w, (; continuity="bogus")),
            ("parametrization", w, (; parametrization="bogus")),
            ("multiple surfaces", w, (; tag=60, makeSolid=false)))
        unchanged(message, () -> occ.add_thru_sections(wires; options...))
    end
    @test occ.add_box(9, 0, 0, 1, 1, 1; tag=0) == 0        # and bound here
    unchanged("already exists", () -> occ.add_thru_sections(w; tag=0))
end

quarter() = occ.add_wire([occ.add_circle_arc(point(1, 0, 0), point(0, 0, 0), point(0, 1, 0))])
turned(degrees, x) = (occ.add_disk(1, 0, 0, 0.2, 0.2; zAxis=[0, 1, 0], xAxis=[x, 0, 0]),
                      occ.add_wire([occ.add_circle(0, 0, 0, 1; angle1=0, angle2=deg2rad(degrees))]))
# The pipe alone is bound: every transported section stayed (13 points and 14
# curves for the quarter circle). `n` are Gmsh's counts, `new` its new wires
# and shells. A dimension 1 names a curve; it was read as a wire.
@testset "pipe: $name" for (name, build, n, new, volume, tol) in (
        ("a disk along a quarter circle", () -> ((2, occ.add_disk(1, 0, 0, 0.2, 0.2; zAxis=[0, 1, 0])), quarter()),
            [6, 5, 4, 1], (3, 1), 0.02π^2, 1e-5),
        ("a circular wire along a quarter circle", () -> (occ.add_wire([occ.add_circle(1, 0, 0, 0.3; zAxis=[0, 1, 0])]), quarter()),
            [6, 5, 1, 0], (1, 0), 0.3π^2, 3e-2),
        ("a circular wire along a line", () -> (circle(0.5, 0), segment((0, 0, 0), (0, 0, 1))), [5, 5, 1, 0], (1, 0), π, 1e-12),
        ("a circle along a line", () -> ((1, occ.add_circle(0, 0, 0, 0.5)), segment((0, 0, 0), (0, 0, 1))), [5, 5, 1, 0], (1, 0), π, 1e-12),
        ("a disk along a line", () -> ((2, occ.add_disk(0, 0, 0, 0.5, 0.5)), segment((0, 0, 0), (0, 0, 1))), [5, 5, 4, 1], (3, 1), π / 4, 1e-12),
        ("a ring upwards", () -> ((2, occ.add_plane_surface([circle(1, 0), circle(0.5, 0)])), segment((0, 0, 0), (0, 0, 1))), [8, 9, 5, 1], (6, 1), 3π / 4, 1e-12),
        # past 180° a pipe came out inside-out
        ("a disk along 270°", () -> (((s, w) = turned(270, 1)); ((2, s), w)), nothing, (3, 1), 0.06π^2, 1e-5),
        ("a disk along 270°, seam inside", () -> (((s, w) = turned(270, -1)); ((2, s), w)), nothing, (3, 1), 0.06π^2, 1e-5),
        ("a disk along 180°", () -> (((s, w) = turned(180, 1)); ((2, s), w)), nothing, (3, 1), 0.04π^2, 1e-5))
    fresh()
    profile, spine = build()
    before = occ.get_max_tag.((-1, -2))
    (d, t), = out = occ.add_pipe(profile, spine)
    @test length(out) == 1 && d == (new[2] == 1 ? 3 : 2)
    @test mass(d, t) ≈ volume rtol = tol
    n === nothing || @test counts() == n
    @test occ.get_max_tag.((-1, -2)) == before .+ new
    if endswith(name, "line")
        d == 3 && @test center(d, t) ≈ [0, 0, 0.5] atol = 1e-9
        box = [-0.5, -0.5, 0, 0.5, 0.5, 1] .+ 1e-7 .* [-1, -1, -1, 1, 1, 1]     # Gmsh's, as its type of the wall
        @test collect(occ.get_bounding_box(d, t)) ≈ box atol = 1e-12
        occ.synchronize()
        @test collect(A.model.get_bounding_box(d, t)) ≈ box atol = 1e-12
        @test "Unknown" in [A.model.get_type(2, f) for (_, f) in A.model.get_entities(2)]
    end
end

@testset "errors of pipes" begin
    fresh()
    w = segment((0, 0, 0), (0, 0, 1)); c = circle(0.5, 0)
    square = occ.add_rectangle(-0.5, -0.5, 0, 1, 1)
    corner = (p = [point(x...) for x in ((0, 0, 0), (0, 0, 1), (1, 1, 1))]; occ.add_wire([occ.add_line(p[1], p[2]), occ.add_line(p[2], p[3])]))
    occ.add_cylinder(9, 0, 0, 0, 0, 1, 0.5); occ.synchronize()
    lateral = only(t for (_, t) in A.model.get_entities(2) if A.model.get_type(2, t) == "Cylinder")
    for (message, profile, spine) in (("unknown", 99999, w), ("unknown", c, 99999), ("unknown", (2, 99999), w),
            ("unknown", (1, 999), w), ("dimension", (0, 1), w), ("stays in the face", (2, square), corner),
            (ArgumentError, (2, lateral), segment((9, 0, 0), (11, 0, 0))))     # fails after transporting the sections
        unchanged(message, () -> occ.add_pipe(profile, spine))
    end
end

# How the section turns along a curve, `Geometry.PipeDefaultTrihedron` or the argument:
# the corner is Gmsh's. As the spine passes the middle of the section, the volume is the
# area times the length times the cosine of the angle that the two keep.
@testset "trihedron $name of a pipe" for (name, corner) in (
        ("DiscreteTrihedron", [0.215369881318, 1.10789507778, 1.9133995838]),
        ("Frenet", [0.0714422428539, 1.48174676463, 1.82100039578]),
        ("bogus", [0.215369881318, 1.10789507778, 1.9133995838]))
    for by_option in (false, true)
        fresh(); A.logger.start()
        by_option && A.option_string("Geometry.PipeDefaultTrihedron", name)
        f = occ.add_rectangle(-0.2, -0.1, 0, 0.4, 0.2)
        s = occ.add_spline([point(x...) for x in ((0, 0, 0), (0, 0, 0.5), (0.5, 0.2, 1), (0.8, 0.9, 1.2), (0.2, 1.3, 1.8))])
        options = by_option ? (;) : (; trihedron=name)
        (_, v), = occ.add_pipe([(2, f)], occ.add_wire([s]); options...)
        occ.synchronize()
        along = A.model.get_derivative(1, s, [0.0])
        @test mass(3, v) ≈ 0.08 * mass(1, s) * along[3] / sqrt(sum(abs2, along)) rtol = 2e-5
        @test minimum(maximum(abs, A.model.get_value(0, t, Float64[]) - corner) for (_, t) in A.model.get_entities(0)) < 1e-10
        @test (name == "bogus") == any(contains("Unknown trihedron mode"), A.logger.get())
        A.logger.stop()
        A.option_string("Geometry.PipeDefaultTrihedron", "DiscreteTrihedron")
    end
end

# A Tessella extension: each offset bounds a slab along the face's normal, and
# neighbours share the section between them.
@testset "thick sections" begin
    fresh()
    f = occ.add_rectangle(0, 0, 0, 3, 2); n = length(occ.get_entities(2))
    (_, a), (_, b) = out = occ.add_thick_sections(f, [0.5, 1.5])
    @test first.(out) == [3, 3] && a != b
    @test [mass(3, v) for v in (a, b)] ≈ [3, 6] atol = 1e-6
    @test center(3, b) ≈ [1.5, 1, 1] atol = 1e-6
    faces = [only(occ.get_surface_loops(v)[2]) for v in (a, b)]
    @test length.(faces) == [6, 6]
    @test center(2, only(intersect(faces...))) ≈ [1.5, 1, 0.5] atol = 1e-6
    @test length(occ.get_entities(2)) == n + 10
    for (face, offset, volume, z) in ((occ.add_rectangle(0, 0, 10, 1, 1), 1.5, 1.5, (10, 11.5)),
            (occ.add_rectangle(0, 0, 20, 1, 1), -1.0, 1, (19, 20)), (-occ.add_rectangle(0, 0, 30, 1, 1), 2.0, 2, (28, 30)),
            (occ.add_disk(0, 0, 40, 1, 1), 2.0, 2π, (40, 42)))
        v = only(occ.add_thick_sections(face, [offset]))
        @test mass(v...) ≈ volume atol = 1e-6
        @test collect(occ.get_bounding_box(v...))[[3, 6]] ≈ collect(z) atol = 1e-6
    end
    @test occ.add_thick_sections(f, [0.25]; tag=77) == [(3, 77)]
    occ.add_sphere(0, 0, 100, 1); ball = occ.get_max_tag(2); oval = occ.add_disk(0, 0, 200, 2, 1)
    for (message, face, offsets, options) in (("unknown OCC Surface", 99999, [1.0], (;)), ("at least one offset", f, Float64[], (;)),
            ("non-zero", f, [0.0], (;)), ("strictly monotone", f, [1.0, 0.5], (;)), ("strictly monotone", f, [1.0, 1.0], (;)),
            ("cannot bind", f, [1.0, 2.0], (; tag=88)), (ArgumentError, f, [NaN], (;)), ("planar", ball, [0.1], (;)),
            ("circular", oval, [1.0], (;)))
        unchanged(message, () -> occ.add_thick_sections(face, offsets; options...))
    end
end
