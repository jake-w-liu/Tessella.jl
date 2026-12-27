# `model.occ.import_shapes` of STEP and IGES files: which shapes are returned
# and bound, trimmed curves, cavities, units, assemblies and rejected files.
# Tags, counts and boxes are Gmsh 4.15.2's, measures closed forms.
const A = Tessella.API
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
file(name) = joinpath(@__DIR__, "..", "fixtures", name)
load(path; o...) = (fresh(); out = occ.import_shapes(path; o...); occ.synchronize(); out)
counts() = [length(A.model.get_entities(d)) for d in 0:3]
value(d, t, uv...) = collect(A.model.get_value(d, t, Float64[uv...]))
bounds(d, t) = A.model.get_parametrization_bounds(d, t)
mass(d, t) = occ.get_mass(d, t)
center(d, t) = collect(occ.get_center_of_mass(d, t))
box(d, t) = collect(A.model.get_bounding_box(d, t))
type(d, t) = A.model.get_type(d, t)
# A fixture's text with replacements, each of which must match; a checkout may
# give the fixtures CRLF line ends.
text(name) = replace(read(file(name), String), "\r\n" => "\n")
function edited(source, edits...; ext=".step")
    for e in edits
        @test occursin(first(e), source)
        source = replace(source, e)
    end
    path = joinpath(mktempdir(), "edited" * ext); write(path, source)
    return path
end
function unchanged(message, call)
    before = deepcopy(A._with_model(m -> m.occ_kernel))
    @test_throws message call()
    @test A._with_model(m -> m.occ_kernel) == before
end

# (file, result, entities; result and entities with highestDimOnly=false)
# _multiBind stops after the first dimension that has shapes, and binds none
# of the others. The free point of iges_occ_curves is at (5,5,5) m.
const FILES = (("brep_occ_box.step", [(3, 1)], [8, 12, 6, 1], [48, 24, 6, 1], [8, 12, 6, 1]),
    ("brep_iges_msbo_tet.igs", [(3, 1)], [4, 6, 4, 1], [24, 12, 4, 1], [4, 6, 4, 1]),
    ("iges_occ_curves.igs", [(1, 1), (1, 2), (1, 3)], nothing, [7, 3, 0, 0], nothing),
    ("occ_step_box_free_face.step", [(3, 1)], [8, 12, 6, 1], [56, 28, 7, 1], [12, 16, 7, 1]),
    ("occ_step_box_free_curves.step", [(3, 1)], [8, 12, 6, 1], [58, 27, 6, 1], [18, 15, 6, 1]),
    ("occ_step_free_curves_only.step", [(1, 1), (1, 2)], [3, 2, 0, 0], [5, 2, 0, 0], [4, 2, 0, 0]),
    ("occ_step_box_spherical_void.step", [(3, 1)], [10, 15, 7, 1], nothing, [10, 15, 7, 1]),
    ("occ_step_sphere_surface.step", [(2, 1)], [2, 3, 1, 0], nothing, [2, 3, 1, 0]))
@testset "highestDimOnly: $name" for (name, top, bound, returned, all_bound) in FILES
    @test load(file(name)) == top
    bound === nothing || @test counts() == bound
    points = counts()[1]
    @test occ.add_point(9, 9, 9) == points + 1               # no hidden tags
    fresh(); occ.add_point(-7, -8, -9)
    out = occ.import_shapes(file(name); highestDimOnly=false)
    @test out[1:length(top)] == top && issorted(first.(out); rev=true)
    returned === nothing || @test [count(e -> e[1] == d, out) for d in 0:3] == returned
    @test issetequal(out, setdiff(occ.get_entities(), [(0, 1)]))
    occ.synchronize()
    @test issetequal(A.model.get_entities(), union(out, [(0, 1)]))
    all_bound === nothing || @test counts() == all_bound + [1, 0, 0, 0]
    if name == "iges_occ_curves.igs"
        @test counts()[1] == points + 2                      # the free point and mine
        @test count(e -> value(e...) ≈ [5000, 5000, 5000], A.model.get_entities(0)) == 1
    end
end

@testset "the format argument decides, not the extension" begin
    for (name, format, ext, dim) in (("iges_occ_curves.igs", "iges", ".stp", 1), ("brep_occ_box.step", "step", ".igs", 3)), e in (".dat", ext)
        path = joinpath(mktempdir(), "payload" * e); cp(file(name), path)
        out = load(path; format)
        @test !isempty(out) && all(e -> e[1] == dim, out)
    end
    fresh(); occ.add_point(2, 3, 4)
    for format in ("unknown", "igs", "stp", "IGES", ".step", 7, "iges")
        unchanged(ArgumentError, () -> occ.import_shapes(file("brep_occ_box.step"); format))
    end
    unchanged(ArgumentError, () -> occ.import_shapes(file("iges_occ_curves.igs"); format="step"))
    unchanged("missing file", () -> occ.import_shapes("no_such_file.step"))
    unchanged("ISO-10303-21", () -> occ.import_shapes(joinpath(@__DIR__, "..", "..", "Project.toml")))
    # after a valid box, a solid of a missing shell; after valid curves, bad ones
    solid = text("brep_occ_box.step"); i = first(findlast("ENDSEC;", solid))
    path = edited(solid[1:i-1] * "#9001 = MANIFOLD_SOLID_BREP('',#9002);\n" * solid[i:end])
    unchanged("missing shell", () -> occ.import_shapes(path))
    for (record, bad, message) in (("116,5.,5.,5.,0;", "116,5.;", "truncated"), ("102,2,1,3;", "102,2,1,7;", "cyclic IGES"))
        path = edited(text("iges_occ_curves.igs"), record => rpad(bad, length(record)); ext=".igs")
        unchanged(message, () -> occ.import_shapes(path))
    end
    @test occ.add_point(0, 0, 0) == 2
end

@testset "imported shapes take part in Booleans" begin
    # a unit box with half of it cut away; a plate with a square hole
    load(file("brep_occ_box.step"))
    b = box(3, 1); side = b[4:6] - b[1:3]
    @test mass(3, 1) ≈ prod(side) rtol = 1e-12
    out, _ = occ.cut([(3, 1)], [(3, occ.add_box(b[1] + side[1] / 2, b[2], b[3], side...))])
    @test mass(only(out)...) ≈ prod(side) / 2 rtol = 1e-12
    load(file("brep_occ_planar_through_hole.step"))
    @test all(e -> mass(e...) > 0, occ.get_entities(3)) && !isempty(occ.get_entities(3))
    # a free face of 0.5 × 0.5, embedded in a box. Gmsh lists it once more
    # after the box's faces.
    @test load(file("brep_occ_surface_sheet.step")) == [(2, 1)]
    @test box(2, 1) ≈ [0.25, 0.25, 0.5, 0.75, 0.75, 0.5]
    @test mass(2, 1) ≈ 0.25 rtol = 1e-12
    occ.add_box(0, 0, 0, 1, 1, 1); occ.synchronize()
    @test occ.fragment([(3, 1)], [(2, 1)]) == ([(3, 1); [(2, f) for f in 1:7]; (2, 1)], [[(3, 1)], [(2, 1)]])
    occ.synchronize()
    @test A.mesh.get_embedded(3, 1) == [(2, 1)] && occ.get_entities(2) == [(2, f) for f in 1:7]
    @test mass(3, 1) ≈ 1 rtol = 1e-12
    @test mass(2, 1) ≈ 0.25 rtol = 1e-12
    @test occ.intersect([(3, 1)], [(2, 1)]) == ([(2, 1)], [[], [(2, 1)]])
    @test mass(2, 1) ≈ 0.25 rtol = 1e-12
end

# An unclamped knot vector extends past the curve's domain: the edge must span
# [0, 12], not [-3, 15]. The hole's area is Green's integral of its poles.
@testset "periodic B-spline edges" begin
    load(file("occ_iges_closed_unclamped_bspline.igs"))
    @test bounds(1, 1) == ([0], [12])
    @test mass(1, 1) ≈ 2.709207965 rtol = 1e-9
    @test load(file("occ_step_plate_periodic_bspline_hole.step")) == [(2, 1)]
    c = only(c for (_, c) in A.model.get_entities(1) if type(1, c) == "BSpline")
    @test bounds(1, c) == ([0], [12])
    @test mass(1, c) ≈ 2.70920796495993 rtol = 1e-12
    @test mass(2, 1) ≈ 6 - 0.5733247420398125 rtol = 1e-12
    # circular holes of r = 0.4 wound against their plane's axis
    load(file("occ_iges_gmsh_holed_box.igs"))
    holed = [f for (_, f) in A.model.get_entities(2) if type(2, f) == "Plane" && 3 < mass(2, f) < 3.9]
    @test [mass(2, f) for f in holed] ≈ fill(4 - 0.16π, 2) rtol = 1e-12
    @test all(center(2, f)[1:2] ≈ [1, 1] for f in holed)
end

# BREP_WITH_VOIDS: the cavity is a whole sphere bounded by one vertex at a pole.
@testset "a box with a spherical cavity" begin
    name = "occ_step_box_spherical_void.step"
    load(file(name))
    @test mass(3, 1) ≈ 8 - π / 6 rtol = 1e-12
    @test center(3, 1) ≈ [1, 1, 1] atol = 1e-12
    @test reshape(occ.get_matrix_of_inertia(3, 1), 3, 3) ≈ (64 / 12 - 0.4 * (π / 6) / 4) * I(3) rtol = 1e-8
    @test type(2, 7) == "Sphere"
    @test mass(2, 7) ≈ π rtol = 1e-12
    @test center(2, 7) ≈ [1, 1, 1] atol = 1e-12
    @test [sort(collect(f)) for f in occ.get_surface_loops(1)[2]] == [1:6, [7]]
    @test last(A.model.get_boundary([(3, 1)], false, true)) == (2, -7)       # used reversed
    @test sort(A.model.get_boundary([(2, 7)], false, false)) == [(1, 13), (1, 13), (1, 14), (1, 15)]
    @test sort([value(0, 9), value(0, 10)]) ≈ [[1, 1, 0.5], [1, 1, 1.5]] atol = 1e-12
    @test mass(1, 13) ≈ π / 2 rtol = 1e-12
    @test bounds(1, 13) == ([-π / 2], [π / 2])
    A.option("Mesh.MeshSizeMax", 0.5); A.mesh.generate(3)
    @test 6.8 < sum(A.mesh.get_element_qualities(A.mesh.get_elements(3)[2][1], "volume")) < 8
    # a free sphere of the same kind
    load(file("occ_step_sphere_surface.step"))
    @test mass(2, 1) ≈ 4π * 0.49 rtol = 1e-12
    @test center(2, 1) ≈ [1, 2, 3] atol = 1e-12
    shell = "#345 = ORIENTED_CLOSED_SHELL('',*,#346,.F.);"
    for (edit, message) in ((shell => replace(shell, "#346" => "#999"), "references a missing shell"),
            (shell => replace(shell, ".F." => "\$"), "has no orientation flag"),
            ("#346 = CLOSED_SHELL('',(#347));" => "#346 = OPEN_SHELL('',(#347));", "references OPEN_SHELL"))
        path = edited(text(name), edit)
        unchanged(message, () -> occ.import_shapes(path))
    end
    # The point of a face without edges is not at a pole in every file.
    load(edited(text(name), "#351 = CARTESIAN_POINT('',(1.,1.,0.5));" => "#351 = CARTESIAN_POINT('',(1.5,1.,1.));"))
    @test counts() == [10, 15, 7, 1]
    @test mass(3, 1) ≈ 8 - π / 6 rtol = 1e-12
end

# (`import_step` of such files: test/geometry/brep_step_sphere_functional_test.jl)
@testset "a sphere without seam edges" begin
    source = replace(text("brep_occ_sphere.step"), "FACE_OUTER_BOUND('',#19,.T.)" => "FACE_BOUND('',#19,.T.)",
        "EDGE_LOOP('',(#20,#49,#71,#72))" => "VERTEX_LOOP('',#22)",
        "#25 = CARTESIAN_POINT('',(0.,0.,-2.5))" => "#25 = CARTESIAN_POINT('',(2.,3.,1.5))",
        "#33 = CARTESIAN_POINT('',(0.,0.,0.))" => "#33 = CARTESIAN_POINT('',(2.,3.,4.))")
    pole = "(2.,3.,1.5)"
    turned = (pole => "(2.,5.5,4.)", "#34 = DIRECTION('',(0.,0.,1.))" => "#34 = DIRECTION('',(0.,1.,0.))",
        "SI_UNIT(.MILLI.,.METRE.)" => "SI_UNIT(.CENTI.,.METRE.)")
    for (edits, scale, axis) in (((), 1, [0, 0, 1]), (turned, 10, [0, 1, 0]))
        c = scale * [2, 3, 4]
        @test load(edited(source, edits...)) == [(3, 1)]
        @test mass(3, 1) ≈ 4π * (2.5scale)^3 / 3 rtol = 1e-12
        @test center(3, 1) ≈ c rtol = 1e-12
        @test sort([value(e...) for e in A.model.get_entities(0)]) ≈ [c - 2.5scale * axis, c + 2.5scale * axis] rtol = 1e-12
    end
    loop = "VERTEX_LOOP('',#22)"
    # the point can lie anywhere, and the face can have no bounds at all
    for edit in (pole => "(2.,3.,1.6)", pole => "(2.,0.5,4.)", "('',(#18),#31,.T.)" => "('',(),#31,.T.)")
        @test load(edited(source, edit)) == [(3, 1)]
        @test counts() == [2, 3, 1, 1]
        @test mass(3, 1) ≈ 4π * 2.5^3 / 3 rtol = 1e-12
    end
    for edit in (loop => "VERTEX_LOOP('',#25)", loop => "VERTEX_LOOP('',#9999)",
                 loop => "VERTEX_LOOP('',#22,#23)", "SPHERICAL_SURFACE('',#32,2.5)" => "SPHERICAL_SURFACE('',#32,-2.5)",
                 "('',(#18),#31,.T.)" => "('',(#18,#18),#31,.T.)", "CLOSED_SHELL('',(#17))" => "CLOSED_SHELL('',(#17,#17))")
        path = edited(source, edit)
        unchanged(ArgumentError, () -> occ.import_shapes(path))
    end
end

@testset "free curves and points of a STEP file" begin
    load(file("occ_step_box_free_curves.step"); highestDimOnly=false)
    @test [type(1, c) for c in 13:15] == ["Line", "Circle", "BSpline"]
    @test all(isempty(A.model.get_entity_name(1, c)) for c in 13:15)
    # the cubic (8,0,0),(9,1,0),(10,0,.5),(11,1,1) by 30-digit quadrature
    @test [mass(1, c) for c in 13:15] ≈ [sqrt(2), 0.85, 3.4474471706702025] rtol = 1e-11
    @test mass(1, 15) ≈ 3.4474471706702025 rtol = 1e-12
    @test vcat(bounds(1, 14)...) ≈ [0.3, 2] rtol = 1e-12
    for (p, x) in ((9, [3, 0, 0]), (10, [4, 1, 0]), (11, [6.477668245, 0.147760103, 0]), (13, [8, 0, 0]), (14, [11, 1, 1]), (15, [6, 0, 0]), (18, [13, 2, 3]))
        @test value(0, p) ≈ x atol = 1e-9
    end
    @test load(file("occ_step_free_curves_only.step"); highestDimOnly=false) == [(1, 1), (1, 2), (0, 1), (0, 2), (0, 3), (0, 3), (0, 4)]
end

# A line or B-spline runs from its first trim to the second whatever the sense
# flag says; a circle or an ellipse from the first to the second along (T) or
# against (F) its parametrization, the start brought into [0, 2π).
@testset "TRIMMED_CURVE" begin
    line = "#42 = TRIMMED_CURVE('',#43,(#47,PARAMETER_VALUE(0.)),(#48,\n    PARAMETER_VALUE(2.2360679775)),.T.,.PARAMETER.);"
    circle = "#69 = TRIMMED_CURVE('',#70,(#75,PARAMETER_VALUE(0.)),(#76,\n    PARAMETER_VALUE(6.28318530718)),.T.,.PARAMETER.);"
    trim(t, a, b, s) = "#$t = TRIMMED_CURVE('',#$(t+1),(PARAMETER_VALUE($a)),(PARAMETER_VALUE($b)),.$s.,.PARAMETER.);"
    ellipse = "#70 = CIRCLE('',#71,1.);" => "#70 = ELLIPSE('',#71,2.,1.);"
    r5, h = sqrt(5), 1.5707963267949
    mid, tip = [0.5, 1, 0] / r5, [1, 2, 0]
    on(t, a=1) = [5 + a * cos(t), sin(t), 0]
    # ellipse lengths by 25-digit quadrature
    for (edits, c, (lo, hi), first, last, len) in (
            ([line => trim(42, 2.2360679775, 0.5, "F")], 1, (-r5, -0.5), tip, mid, r5 - 0.5),
            ([line => trim(42, 0.5, 2.2360679775, "F")], 1, (0.5, r5), mid, tip, r5 - 0.5),
            ([line => trim(42, 2.2360679775, 0.5, "T")], 1, (-r5, -0.5), tip, mid, r5 - 0.5),
            ([line => "#42 = TRIMMED_CURVE('',#43,(#48),(#47),.F.,.CARTESIAN.);"], 1, (-r5, 0), tip, [0, 0, 0], r5),
            ([circle => trim(69, 0.0, h, "F")], 2, (0, 1.5π), on(0), on(π / 2), 1.5π),
            ([circle => trim(69, h, 0.0, "F")], 2, (1.5π, 2π), on(π / 2), on(0), 0.5π),
            ([circle => trim(69, h, 0.0, "T")], 2, (0.5π, 2π), on(π / 2), on(0), 1.5π),
            ([circle => trim(69, -1.0, 8.0, "T")], 2, (2π - 1, 8), on(-1), on(8), 9 - 2π),
            ([ellipse, circle => trim(69, 5.5, 1.0, "F")], 2, (2π - 5.5, 2π - 1), on(5.5, 2), on(1, 2), 7.400617787887468907),
            ([ellipse], 2, (0, 2π), on(0, 2), on(0, 2), 9.688448220547676198),
            ([line => "#42 = POLYLINE('',(#47,#48,#200,#201));", "ENDSEC;\nEND-ISO" => "#200 = CARTESIAN_POINT('',(3.,1.,0.));\n" *
              "#201 = CARTESIAN_POINT('',(1.,3.,0.5));\nENDSEC;\nEND-ISO"], 1, (0, 3), [0, 0, 0], [1, 3, 0.5], 2r5 + sqrt(8.25)),
            (["SI_UNIT(.MILLI.,.METRE.)" => "SI_UNIT(\$,.METRE.)"], 2, (0, 2π), [6000, 0, 0], [6000, 0, 0], 2000π),
            (["GEOMETRIC_CURVE_SET" => "GEOMETRIC_SET"], 1, (0, r5), [0, 0, 0], tip, r5),
            ((), 2, (0, 2π), on(0), on(0), 2π))
        @test load(edited(text("occ_step_free_curves_only.step"), edits...)) == [(1, 1), (1, 2)]
        l, u = bounds(1, c)
        @test [l; u] ≈ [lo, hi] atol = 1e-9
        @test value(1, c, l...) ≈ first atol = 1e-9
        @test value(1, c, u...) ≈ last atol = 1e-9
        @test mass(1, c) ≈ len rtol = 1e-11
    end
end

@testset "units" begin
    for (unit, side) in (("inch", 25.4), ("metre", 1000), ("yard", 914.4), ("angular_prefix", 1), ("uncertainty_alias", 1))
        @test load(file("brep_unit_$unit.step")) == [(3, 1)]
        @test box(3, 1) ≈ [0, 0, 0, side, side, side]
        @test mass(3, 1) ≈ side^3 rtol = 1e-12
    end
    cm = "SI_UNIT(.MILLI.,.METRE.)" => "SI_UNIT(.CENTI.,.METRE.)"
    # an omitted axis is +z; it must not shift the X direction into its place
    path = edited(text("brep_occ_cylinder.step"), cm, "#38 = AXIS2_PLACEMENT_3D('',#12,#13,#14)" => "#38 = AXIS2_PLACEMENT_3D('',#12,\$,#14)")
    @test load(path) == [(3, 1)]
    @test box(3, 1) ≈ [-10, -10, 0, 10, 10, 40]
    @test mass(3, 1) ≈ 4000π rtol = 1e-12
    @test load(edited(text("brep_occ_surface_sheet.step"), cm)) == [(2, 1)]
    @test box(2, 1) ≈ [2.5, 2.5, 5, 7.5, 7.5, 5]
    @test mass(2, 1) ≈ 25 rtol = 1e-12
    # the semi-angle in milliradians: radii 20 and 10, height 30
    path = edited(text("brep_occ_frustum.step"), cm, "SI_UNIT(\$,.RADIAN.)" => "SI_UNIT(.MILLI.,.RADIAN.)",
        "-0.32175055439664219" => "-321.75055439664219")
    @test load(path) == [(3, 1)]
    @test mass(3, 1) ≈ 7000π rtol = 1e-12
    @test sort([mass(e...) for e in A.model.get_entities(2)]) ≈ π .* [100, 400, 30sqrt(1000)] rtol = 1e-9
end

# One solid per usage path: the box is moved by (5,0,0), and turned a quarter
# about z then moved to (0,3,1).
@testset "assemblies" begin
    solid = text("brep_occ_box.step"); i = first(findlast("ENDSEC;", solid))
    place(extra) = edited(solid[1:i-1] * extra * solid[i:end])
    use(n, k, placement) = """
        #$n = NEXT_ASSEMBLY_USAGE_OCCURRENCE('BOX::$k','','BOX::$k',#9003,#5,\$);
        #$(n+1) = PRODUCT_DEFINITION_SHAPE('','',#$n);
        #$(n+2) = ITEM_DEFINED_TRANSFORMATION('','',#11,$placement);
        #$(n+3) = ( REPRESENTATION_RELATIONSHIP('','',#10,#9020) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#$(n+2)) SHAPE_REPRESENTATION_RELATIONSHIP() );
        #$(n+4) = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#$(n+3),#$(n+1));
        """
    extra = """
        #9001 = PRODUCT('asm','asm','',(#8));
        #9002 = PRODUCT_DEFINITION_FORMATION('','',#9001);
        #9003 = PRODUCT_DEFINITION('design','',#9002,#9);
        #9010 = CARTESIAN_POINT('',(0.,0.,0.));
        #9011 = DIRECTION('',(0.,0.,1.));
        #9012 = DIRECTION('',(1.,0.,0.));
        #9013 = AXIS2_PLACEMENT_3D('',#9010,#9011,#9012);
        #9014 = CARTESIAN_POINT('',(5.,0.,0.));
        #9015 = AXIS2_PLACEMENT_3D('',#9014,#9011,#9012);
        #9016 = CARTESIAN_POINT('',(0.,3.,1.));
        #9018 = DIRECTION('',(0.,1.,0.));
        #9017 = AXIS2_PLACEMENT_3D('',#9016,#9011,#9018);
        #9020 = SHAPE_REPRESENTATION('',(#9013,#9015,#9017),#345);
        #9030 = SHAPE_DEFINITION_REPRESENTATION(#9031,#9020);
        #9031 = PRODUCT_DEFINITION_SHAPE('','',#9003);
        """ * use(9021, 1, "#9015") * use(9041, 2, "#9017")
    fresh(); A.merge(place(extra))
    @test counts() == [16, 24, 12, 2]
    @test box(3, 1) ≈ [5, 0, 0, 6, 1, 1] && box(3, 2) ≈ [-1, 3, 1, 0, 4, 2]
    @test all(startswith(A.model.get_entity_name(3, k), "Shapes/asm/BOX::$k/") for k in 1:2)
    @test mass(3, 2) ≈ 1 rtol = 1e-12
    # A placement is in the units of its own representation (the parent's are
    # centimetres), also when both representations share the origin.
    extra = replace(extra, "(#9013,#9015,#9017),#345" => "(#11,#9013,#9015,#9017),#9051") * """
        #9051 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#9052)) REPRESENTATION_CONTEXT('parent','3D') );
        #9052 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) );
        """
    A.open(place(extra))
    @test box(3, 1) ≈ [50, 0, 0, 51, 1, 1] && box(3, 2) ≈ [-1, 30, 10, 0, 31, 11]
    # A representation for validation properties lists the solid again. It is no other part.
    A.open(place(extra * """
        #9060 = PROPERTY_DEFINITION('','Shape for Validation Properties',#4);
        #9061 = SHAPE_REPRESENTATION('',(#15),#345);
        #9062 = SHAPE_DEFINITION_REPRESENTATION(#9060,#9061);
        """))
    @test counts() == [16, 24, 12, 2]
    for (reference, message) in (("#10,#10", "cyclic STEP assembly"), ("#10,\$", "lacks a representation"))
        path = place(replace(extra, "#10,#9020" => reference))
        unchanged(message, () -> occ.import_shapes(path))
    end
    # twenty nested assemblies of two uses each: over two million solids
    for n in 1:20
        rep, parent = 10000 + 10n, n == 1 ? 9020 : 9990 + 10n
        extra *= """
            #$rep = SHAPE_REPRESENTATION('',(#9013,#9015),#9051);
            #$(rep+1) = ( REPRESENTATION_RELATIONSHIP('','',#$parent,#$rep) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#9023) SHAPE_REPRESENTATION_RELATIONSHIP() );
            #$(rep+2) = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#$(rep+1),#9022);
            #$(rep+3) = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#$(rep+1),#9022);
            """
    end
    path = place(extra)
    unchanged("STEP assembly expansion", () -> occ.import_shapes(path))
end

# The placements of a part whose own frame is turned or moved, of mapped items, and of
# parts outside the assembly. Corners of Gmsh 4.15.2, which does not read the last file.
@testset "placed parts: $name" for (name, corners) in (
        ("brep_relationship_shifted_boxes.step", ([2, 0, 0], [4, 0, 0])),
        ("brep_relationship_nested_mixed_units.step", ([9990, 2029, 0], [9990, 2058, 0])),
        ("brep_mapped_boxes.step", ([3, 0, 0], [5, 0, 0])),
        ("brep_mapped_metre.step", ([3000, 0, 0], [5000, 0, 0])),
        ("brep_relationship_mixed_roots.step", ([10, 0, 0], [2, 0, 0], [5, 0, 0], [10, 3, 5], [20, 0, 0])))
    @test load(file(name)) == [(3, k) for k in eachindex(corners)]
    @test all(k -> isapprox(box(3, k)[1:3], corners[k]; atol=1e-9), eachindex(corners))
end

# The axes among the items of a part place it, unless an assembly refers to them. Then they are
# the frame from which the assembly places the part, a sheet like a solid.
@testset "a part with axes of its own: $name" for (name, corners) in (
        ("brep_occ_box.step", [2, 1, 0, 3, 2, 1]),
        ("occ_step_sphere_surface.step", [0.3, 1.3, 2.3, 1.7, 2.7, 3.7]),
        ("occ_step_plate_periodic_bspline_hole.step", [-1, 0, 0, 1, 3, 0]))
    result = load(edited(text(name), "#11 = AXIS2_PLACEMENT_3D('',#12,#13,#14);" => "#11 = AXIS2_PLACEMENT_3D('',#99100,#13,#99101);",
        "ENDSEC;\nEND-ISO" => "#99100 = CARTESIAN_POINT('',(3.,1.,0.));\n#99101 = DIRECTION('',(0.,1.,0.));\nENDSEC;\nEND-ISO"))
    @test box(result[1]...) ≈ corners atol = 1e-6
end

# A file can hold faces, loops and edges that run against the rest of their solid. Reading
# STEP turns them as OpenCASCADE does: volumes are positive and normals look outwards.
@testset "a solid with turned parts: $name" for (name, volume) in (
        ("brep_occ_nurbs_bump_plate.step", 2 + 1 / 9), ("brep_occ_nurbs_rational_bump.step", 2.066041),
        ("brep_occ_ellipse_hole_plate.step", 20 - π / 2),
        ("brep_occ_cylinder.step", 4π), ("brep_occ_frustum.step", 7π))      # both rims run one way
    @test load(file(name)) == [(3, 1)]
    @test mass(3, 1) ≈ volume rtol = 1e-6
    middle = center(3, 1)
    for (_, f) in A.model.get_entities(2)
        lo, hi = bounds(2, f); uv = (lo + hi) / 2
        occursin("hole", name) && type(2, f) == "Unknown" && continue     # looks into the hole
        @test dot(A.model.get_normal(f, uv), value(2, f, uv...) - middle) > 0
    end
end

@testset "a box with turned faces, loops and edges" begin
    solid = text("brep_occ_box.step")
    turned(source, ids...) = foldl(ids; init=source) do s, id
        line = match(Regex("(?m)^#$id = .*;"), s).match
        i = last(collect(eachmatch(r"\.[TF]\.", line))).offset + 1
        replace(s, line => line[1:i-1] * (line[i] == 'T' ? "F" : "T") * line[i+1:end])
    end
    boundary(d) = [[t for (_, t) in A.model.get_boundary([e], false, true)] for e in A.model.get_entities(d)]
    load(file("brep_occ_box.step")); loops, ends = boundary(2), boundary(1)
    # every face; the loop of a face; an edge from its end to its start along the same curve
    for source in (turned(solid, 17, 137, 237, 284, 331, 338), turned(solid, 18),
            turned(replace(solid, "#22,#24,#26,.T." => "#24,#22,#26,.F."), 20, 261))
        @test source != solid
        load(edited(source))
        @test mass(3, 1) ≈ 1 rtol = 1e-12
        @test boundary(2) == loops && boundary(1) == ends
    end
    for ids in ((17,), (237, 338))                             # some faces only
        load(edited(turned(solid, ids...)))
        @test counts() == [8, 12, 6, 1]
        @test mass(3, 1) ≈ 1 rtol = 1e-12
        @test center(3, 1) ≈ fill(0.5, 3)
        A.option("Mesh.MeshSizeMax", 0.5); A.mesh.generate(3)
        @test sum(A.mesh.get_element_qualities(only(A.mesh.get_elements(3)[2]), "volume")) ≈ 1
    end
end

# Faces whose loops leave out the seam and the pole edges, as many CAD systems write them:
# a tube whose circles begin at angles of 0.4 and 2, a cone with its tip, a ball cut beside
# its axis, a cap whose circle begins at an angle of 1, a whole torus and an elbow. Counts,
# loops and points are those of Gmsh 4.15.2.
@testset "faces without seams" begin
    volumes = [2π, 2π / 3, 4π / 3 - 0.16π * 2.6 / 3, 0.49π * 2.3 / 3, π^2, π^2 / 4]
    @test load(file("occ_step_no_seams.step")) == [(3, k) for k in 1:6]
    @test counts() == [14, 20, 13, 6]
    @test [mass(3, k) for k in 1:6] ≈ volumes rtol = 1e-9
    loops(f) = [t for (_, t) in A.model.get_boundary([(2, f)], false, true)]
    @test loops(1) == [1, 2, -3, -4, -2]                       # the upper circle is parted at the seam
    @test loops(4) == [5, -6, 7, 6]
    @test loops(8) == [12, 13, 14, -13, 15]
    @test value(0, 2) ≈ [cos(0.4), sin(0.4), 2] atol = 1e-12
    A.option("Mesh.MeshSizeMax", 0.3); A.mesh.generate(3)
    for k in 1:6
        cells = only(A.mesh.get_elements(3, k)[2])
        @test sum(A.mesh.get_element_qualities(cells, "volume")) ≈ volumes[k] rtol = 0.05
        @test minimum(A.mesh.get_element_qualities(cells, "gamma")) > 0.05
    end
end

# A spline dome on a cylinder, and a sphere on a spline zone: closed by one circle, or with
# the pole edge first in its loop. Gmsh's volumes are 2e-4 to 2e-3 off, as it changes the splines.
@testset "a dome: $name" for (name, volume) in (("brep_occ_nurbs_cyl_dome.step", 5π / 3),
        ("brep_occ_nurbs_sph_cap.step", 9π / 8), ("brep_occ_nurbs_sph_seam.step", 9π / 8))
    @test load(file(name)) == [(3, 1)]
    @test counts() == [3, 5, 3, 1]
    @test mass(3, 1) ≈ volume rtol = 1e-9
    A.option("Mesh.MeshSizeMax", 0.2); A.mesh.generate(3)
    cells = only(A.mesh.get_elements(3)[2])
    @test sum(A.mesh.get_element_qualities(cells, "volume")) ≈ volume rtol = 0.02
    @test minimum(A.mesh.get_element_qualities(cells, "gamma")) > 0.1
end

# An elliptic cylinder of radii 2 and 1, a plate with a spline side, and a closed spline turned
# by 1.3 about the z axis, whose ends the file joins to 13 digits only. Types of Gmsh.
@testset "a face swept by a curve: $name" for (name, kind, size) in (
        ("brep_occ_elliptical_pipe.step", "Unknown", 0.15), ("brep_occ_prism_spline_plate.step", "Unknown", 0.15),
        ("occ_step_spline_sector.step", "Surface of Revolution", 0.05))
    @test load(file(name)) == [(3, 1)]
    @test count(f -> type(f...) == kind, A.model.get_entities(2)) == 1
    caps = [f for f in A.model.get_entities(2) if type(f...) == "Plane"]
    volume = startswith(name, "occ") ? 1.3mass(caps[1]...) * hypot(center(caps[1]...)[1:2]...) :
        maximum(mass(f...) for f in caps)                      # height 1
    @test mass(3, 1) ≈ volume rtol = 1e-6
    A.option("Mesh.MeshSizeMax", size); A.mesh.generate(3)
    cells = only(A.mesh.get_elements(3)[2])
    volumes = A.mesh.get_element_qualities(cells, "volume")
    @test minimum(volumes) > 0
    @test sum(volumes) ≈ volume rtol = 0.01
end

# OpenCASCADE writes FACE_BOUND for all loops of a face with holes, and any of them first.
@testset "the outer loop of a face comes last" begin
    name = "brep_occ_planar_through_hole.step"
    load(file(name)); volume = mass(3, 1); areas = [mass(2, t) for (_, t) in occ.get_entities(2)]
    path = edited(text(name), "(#214,#262)" => "(#262,#214)", "(#418,#444)" => "(#444,#418)")
    @test load(path) == [(3, 1)]
    @test mass(3, 1) ≈ volume
    @test [mass(2, t) for (_, t) in occ.get_entities(2)] ≈ areas
    # the walls of the hole go, and so does the hole
    middle = center(3, 1)
    walls = [t for (_, t) in occ.get_entities(2) if box(2, t)[1] > box(3, 1)[1] + 1e-3 && box(2, t)[4] < box(3, 1)[4] - 1e-3 &&
        box(2, t)[2] > box(3, 1)[2] + 1e-3 && box(2, t)[5] < box(3, 1)[5] - 1e-3]
    outer = box(3, 1)
    occ.defeature([(3, 1)], walls); occ.synchronize()
    @test counts() == [8, 12, 6, 1]
    @test mass(3, 1) ≈ prod(outer[4:6] .- outer[1:3]) rtol = 1e-6
    @test center(3, 1) ≈ middle
end
