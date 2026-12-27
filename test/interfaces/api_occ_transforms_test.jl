# `model.occ.translate`, `rotate`, `dilate`, `mirror` (`symmetrize`),
# `affine_transform` and `copy`. A transformed shape keeps its tag, its
# re-created sub-shapes take new ones, and a sub-shape that another shape
# still uses stays behind. Tags and counts are Gmsh 4.15.2's, measures are
# closed forms.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
counts() = [length(A.model.get_entities(d)) for d in 0:3]
tags(d) = last.(A.model.get_entities(d))
xyz(t) = A.model.get_value(0, t, Float64[])
ends(c) = last.(A.model.get_boundary([(1, c)], false, true))
mass(d, t) = occ.get_mass(d, t)
center(d, t) = collect(occ.get_center_of_mass(d, t))
box(d, t) = collect(A.model.get_bounding_box(d, t))
polygon(pts) = (p = [occ.add_point(q...) for q in pts];
    occ.add_plane_surface([occ.add_wire([occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p)])]))

@testset "translate: tags of the re-created sub-shapes" begin
    fresh()
    occ.add_box(0, 0, 0, 2, 1, 3)
    line = occ.add_line(occ.add_point(10, 0, 0), occ.add_point(20, 0, 0))
    occ.synchronize()
    occ.translate([(3, 1)], 5, 0, 0)
    # the kernel's queries see the move before `synchronize`
    @test collect(occ.get_bounding_box(3, 1)) ≈ [5, 0, 0, 7, 1, 3] atol = 1e-12
    @test center(3, 1) ≈ [6, 0.5, 1.5] atol = 1e-12
    @test occ.get_matrix_of_inertia(3, 1) ≈ [5, 0, 0, 0, 6.5, 0, 0, 0, 2.5] atol = 1e-9
    for _ in 1:2      # synchronizing again changes nothing
        occ.synchronize()
        @test tags(1) == 13:25 && tags(2) == 1:6 && tags(3) == [1]
        @test ends(line) == [9, 10]
        @test box(3, 1) ≈ [5, 0, 0, 7, 1, 3] atol = 1e-12
    end
end

@testset "translate: a vertex shared with another curve stays" begin
    fresh()
    p = [occ.add_point(0, 0, 0), occ.add_point(1, 0, 0), occ.add_point(1, 1, 0)]
    moved, kept = occ.add_line(p[1], p[2]), occ.add_line(p[2], p[3])
    occ.synchronize()
    occ.translate([(1, moved)], 0, 0, 5); occ.synchronize()
    @test (ends(kept), ends(moved)) == ([2, 3], [4, 5])
    @test [xyz(t) for t in (2, 4, 5)] ≈ [[1, 0, 0], [0, 0, 5], [1, 0, 5]] rtol = 1e-12
end

# Moving a corner of a box dragged the corner. Gmsh moves a copy: Point 1 is a
# free vertex at the new place and the corner is bound again as Point 9. If the
# model has a Point 1 already, that one stays the corner and Point 9 is free.
@testset "translate: a vertex owned by a solid, synchronized before: $first" for first in (false, true)
    fresh()
    occ.add_box(0, 0, 0, 1, 1, 1)
    first && occ.synchronize()
    occ.translate([(0, 1)], 0, 0, 1); occ.synchronize()
    @test counts() == [9, 12, 6, 1]
    @test (xyz(1), xyz(9)) == ([0, 0, first ? 1 : 2], [0, 0, 1])
    corner, free = first ? (1, 9) : (9, 1)
    @test isempty(A.model.get_adjacencies(0, free)[1])
    @test sort(A.model.get_adjacencies(0, corner)[1]) == [1, 2, 10]
    @test ends.((1, 2, 10)) == ([2, corner], [corner, 3], [corner, 5])
    @test mass(3, 1) ≈ 1 rtol = 1e-12
    @test box(3, 1) ≈ [0, 0, 0, 1, 1, 1] atol = 1e-6
end

# Gmsh takes the tags of a part and of what bounds it even if a solid uses them
# (`Geometry.OCCFastUnbind`), and `synchronize` tags what the solid keeps: points
# and curves with the next free numbers, a face with Surface 7. The solid stays whole.
@testset "translate: $name of a box, solid moved: $solid" for (name, part, points, curves, faces) in
        (("a point", (0, 1), 1:9, 1:12, 1:6), ("an edge", (1, 1), 3:12, 1:13, 1:6), ("a face", (2, 1), 5:16, 5:20, 1:7)), solid in (false, true)
    fresh()
    occ.add_box(0, 0, 0, 1, 1, 1)
    occ.translate([part], 0, 0, 0.7)
    @test [length(occ.get_entities(d)) for d in 0:3] == [8, 12, 6, 1]
    solid && occ.translate([(3, 1)], 0.3, 0, 0.1)
    occ.synchronize()
    @test solid || (tags(0), tags(1), tags(2)) == (points, curves, faces)
    @test counts() == [length(points), length(curves), length(faces), 1]
    @test mass(3, 1) ≈ 1 && length(A.model.get_boundary([(3, 1)])) == 6
    @test box(3, 1) ≈ (solid ? [0.3, 0, 0.1, 1.3, 1, 1.1] : [0, 0, 0, 1, 1, 1]) atol = 1e-12
    @test all(length(A.model.get_boundary([(2, abs(f))], false)) == 4 for (_, f) in A.model.get_boundary([(3, 1)]))
    @test box(part...)[3] ≈ (part == (0, 1) ? 1.7 : 0.7) atol = 1e-12
end

# One of many shapes moves at the cost of its own parts.
@testset "translate: the cost of one box among $n" for n in (3, 60)
    fresh()
    foreach(i -> occ.add_box(2i, 0, 0, 1, 1, 1), 1:n)
    move() = occ.translate([(3, 2)], 0, 0, 0.1)
    move(); move()
    @test (@allocated move()) < 400_000
    occ.synchronize()
    @test mass(3, 2) ≈ 1 && box(3, 2) ≈ [4, 0, 0.3, 5, 1, 1.3]
end

@testset "rotate" begin
    fresh()
    occ.add_box(0, 0, 0, 4, 1, 2); occ.add_cylinder(0, 0, 0, 0, 0, 2, 1); occ.synchronize()
    occ.rotate([(3, 1)], 0, 0, 0, 0, 0, 1, π / 2); occ.rotate([(3, 2)], 0, 0, 0, 1, 0, 0, π / 2)
    occ.synchronize()
    @test box(3, 1) ≈ [-1, 0, 0, 0, 4, 2] atol = 1e-12
    @test box(3, 2) ≈ [-1, -2, -1, 1, 0, 1] atol = 1e-12
end

# Volume, area and centroid of a transformed solid. A dilation with unequal
# factors turns round shapes into rational B-splines, as in OpenCASCADE.
let brick = () -> occ.add_box(0, 0, 0, 2, 1, 1),
    rod = () -> occ.add_cylinder(0.5, 0.5, -0.5, 0, 0, 2, 0.3),
    cone = () -> occ.add_cone(0, 0, 0, 0, 0, 1, 0.5, 0.2),
    ball = () -> occ.add_sphere(0.3, -0.2, 0.1, 0.6),
    dilate(f...) = (t -> occ.dilate(t, 0.1, 0.2, 0.3, f...), c -> [0.1, 0.2, 0.3] .+ f .* (c .- [0.1, 0.2, 0.3])),
    mirror(a, b, c, d) = (t -> occ.mirror(t, a, b, c, d),
        p -> p .- 2 * ([a, b, c]' * p + d) / (a^2 + b^2 + c^2) .* [a, b, c]),
    rod_measures = (0.18π, 1.2π + 0.18π), cone_measures = (0.13π, 0.7π * hypot(1, 0.3) + 0.29π),
    ball_measures = (4π / 3 * 0.6^3, 4π * 0.6^2)
    for (name, build, (transform, image), volume, area, shape) in (
            ("box dilated", brick, dilate(2, 2, 2), 16, 40, [8, 12, 6, 1]),
            ("box stretched", brick, dilate(2, 1, 0.5), 2, 13, [8, 12, 6, 1]),
            ("cylinder dilated", rod, dilate(2, 2, 2), 8 * rod_measures[1], 4 * rod_measures[2], [2, 3, 3, 1]),
            ("cone dilated", cone, dilate(2, 2, 2), 8 * cone_measures[1], 4 * cone_measures[2], [2, 3, 3, 1]),
            ("cylinder mirrored", rod, mirror(1, 0, 0, 0.5), rod_measures..., [2, 3, 3, 1]),
            ("cylinder mirrored obliquely", rod, mirror(1, 1, 0.5, 0.25), rod_measures..., [2, 3, 3, 1]),
            ("cone mirrored obliquely", cone, mirror(1, 1, 0.5, 0.25), cone_measures..., [2, 3, 3, 1]),
            ("sphere mirrored obliquely", ball, mirror(1, 1, 0.5, 0.25), ball_measures..., [2, 3, 1, 1]),
            ("sphere stretched", ball, dilate(2, 1, 0.5), ball_measures[1], nothing, [2, 3, 1, 1]),
            ("cylinder stretched", rod, dilate(2, 1, 0.5), rod_measures[1], nothing, [2, 3, 3, 1]))
        @testset "$name" begin
            fresh()
            v = build()
            expected = image(center(3, v))
            transform([(3, v)]); occ.synchronize()
            @test counts() == shape
            @test mass(3, v) ≈ volume rtol = area === nothing ? 1e-10 : 1e-12
            area === nothing || @test sum(mass(2, t) for t in tags(2)) ≈ area rtol = 1e-12
            @test center(3, v) ≈ expected atol = 1e-9
            # Gmsh types every face of a mirrored or dilated shape so
            @test all(A.model.get_type(2, t) == "BSpline surface" for t in tags(2))
            if build === ball && area !== nothing
                @test box(3, v) ≈ [expected .- 0.6; expected .+ 0.6] atol = 1e-9
            elseif name == "box dilated"
                @test occ.get_matrix_of_inertia(3, v)[[1, 5, 9]] ≈ 16 / 12 .* [8, 20, 20] rtol = 1e-12
            elseif name == "cylinder stretched"      # elliptic caps, one patch each
                @test [mass(2, t) for t in (2, 3)] ≈ fill(0.09π * 2, 2) rtol = 1e-10
            elseif name == "box stretched"
                # Gmsh has 1266 triangles; plane frames that took the stretch gave 1098
                A.model.add("coarse"); occ.add_box(0, 0, 0, 1, 2, 3)
                occ.dilate([(3, 1)], 0, 0, 0, 2, 1, 0.5); occ.synchronize()
                A.option("Mesh.MeshSizeMax", 0.2); A.mesh.generate(2)
                @test 1200 < sum(length(A.mesh.get_elements(2, t)[2][1]) for t in 1:6) < 1340
            end
        end
    end
end

# The sphere's encoding has no polar axis, yet its check once required the
# poles on the world's z diameter.
@testset "a rotated sphere keeps a consistent encoding" begin
    fresh()
    occ.add_sphere(0.3, -0.2, 0.1, 0.6)
    occ.rotate([(3, 1)], 0.1, 0.2, 0.3, 1, 1, 0.5, 0.7); occ.synchronize()
    c = center(3, 1)
    @test box(3, 1) ≈ [c .- 0.6; c .+ 0.6] atol = 1e-9
    @test mass(3, 1) ≈ 4π / 3 * 0.6^3 rtol = 1e-12
end

@testset "dilate: a synchronized sphere" begin
    fresh()
    occ.add_sphere(1, 0, 0, 0.5); occ.synchronize()
    occ.dilate([(3, 1)], 0, 0, 0, 2, 2, 2); occ.synchronize()
    @test box(3, 1) ≈ [1, -1, -1, 3, 1, 1] atol = 1e-12
    occ.dilate([(3, 1)], 0, 0, 0, 2, 1, 1); occ.synchronize()
    # the box of the control points, as in Gmsh 4.15.2; the volume is exact
    @test box(3, 1) ≈ [0, -sqrt(3), -1, 6, sqrt(3), 1] atol = 1e-6
    @test mass(3, 1) ≈ 8π / 3 rtol = 1e-12
    @test center(3, 1) ≈ [4, 0, 0] atol = 1e-12
end

@testset "mirror: poles and shells" begin
    fresh()
    occ.add_sphere(1, 2, 3, 2); occ.synchronize()
    occ.symmetrize([(3, 1)], 0, 0, 1, 0); occ.synchronize()
    poles = [A.model.get_value(1, t, [0.0]) for t in tags(1) if A.model.get_type(1, t) == "Unknown"]
    @test sort(poles; by=last) ≈ [[1, 2, -5], [1, 2, -1]] atol = 1e-12
    # The frame of a mirrored cylinder, sphere or cone is left-handed, so its
    # shell has to use the face the other way round: the first volume came out
    # 2.0942, the rod's below -0.2618.
    for (tool, lost) in ((() -> occ.add_cylinder(0.5, 0.5, -0.5, 0, 0, 2, 0.3), 0.09π), (() -> occ.add_sphere(2, 1, 1, 0.5), π / 48),
                         (() -> occ.add_cone(0.5, 0.5, 0, 0, 0, 1, 0.3, 0.2), 0.19π / 3))
        fresh()
        out, _ = occ.cut([(3, occ.add_box(0, 0, 0, 2, 1, 1))], [(3, tool())])
        occ.mirror(out, 1, 0, 0, 0.5)
        @test mass(3, out[1][2]) ≈ 2 - lost rtol = 1e-12
        lost == 0.09π && @test center(3, out[1][2]) ≈ [-1 - (2 - 0.045π) / (2 - 0.09π), 0.5, 0.5] rtol = 1e-12
    end
    # a mirrored cap's pcurve broke get_mass
    fresh()
    occ.add_cone(0, 0, 0, 0, 0, 1, 0.5, 0.2); occ.mirror([(3, 1)], 1, 1, 0.5, 0.25); occ.synchronize()
    @test mass(3, 1) ≈ 0.13π rtol = 1e-12
    @test sum(mass(2, t) for t in tags(2)) ≈ π * (0.7hypot(1, 0.3) + 0.29) rtol = 1e-12
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 2, 0.5)
    occ.mirror([(3, 1)], 1, 0, 0, 0.5)
    out, _ = occ.cut([(3, 1)], [(3, occ.add_box(-1.5, -1, 1, 2, 2, 2))])
    @test mass(3, out[1][2]) ≈ π / 4 rtol = 1e-12
    # `(neg2d=(pc,))` is a bare tuple, not the record of a left-handed pcurve
    circle = (circ2d=((0.0, 0.0), (1.0, 0.0), 0.3),)
    line = (neg2d=((lin2d=((0.0, 0.0), (1.0, 0.0)),),),)
    for pc in (M._model_occ_sew_shift_pc(circle, -1.0, 0.0, 1e-9, "test"), M._occ_pcurve_reparam(line, 0.5, 2.0))
        @test pc isa NamedTuple && pc.neg2d isa Tuple
    end
end

@testset "affine_transform" begin
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 3, 1); occ.synchronize()
    occ.affine_transform([(3, 1)], Float64[1, 0, 0, 3, 0, 1, 0, 4, 0, 0, 1, 5]); occ.synchronize()
    @test box(3, 1) ≈ [2, 3, 5, 4, 5, 8] atol = 1e-12
    # A shear turns the faces into degree-1 patches, whose box carries
    # OpenCASCADE's 1e-7 gap.
    fresh()
    occ.add_box(0, 0, 0, 1, 1, 1); occ.synchronize()
    occ.affine_transform([(3, 1)], Float64[1, 0.5, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0]); occ.synchronize()
    @test box(3, 1) ≈ [-1e-7, -1e-7, -1e-7, 1.5000001, 1.0000001, 1.0000001] atol = 1e-12
    @test A.model.get_normal(2, [0.5, 0.5]) ≈ [2, -1, 0] ./ sqrt(5) atol = 1e-12
end

@testset "copy" begin
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 3, 1); occ.synchronize()
    @test occ.copy([(3, 1)]) == [(3, 2)]
    p = [occ.add_point(q...) for q in ((0, 0, 10), (1, 0, 10), (1, 1, 10))]
    wire = occ.add_wire([occ.add_line(p[1], p[2]), occ.add_line(p[2], p[3])])
    @test first.(occ.copy([(-1, wire)])) == [1, 1]          # its edges, never the wire
    (d, t) = only(occ.copy([(0, p[1])]))
    @test d == 0 && t != p[1]
    @test length(occ.copy([(3, 1), (3, 1)])) == 1
    occ.synchronize()
    @test xyz(t) == [0, 0, 10]
    @test tags(3) == 1:3
    @test all(box(3, v) ≈ [-1, -1, 0, 1, 1, 3] && mass(3, v) ≈ 3π for v in 1:3)
end

@testset "a rejected transform changes nothing" begin
    fresh()
    occ.add_box(0, 0, 0, 1, 1, 1); occ.synchronize()
    before = [(e, A.model.get_bounding_box(e...)) for e in A.model.get_entities()]
    for (message, call) in (
            ("Unknown OpenCASCADE entity", () -> occ.translate([(3, 99)], 1, 0, 0)),
            ("listed twice", () -> occ.translate([(3, 1), (3, 1)], 1, 0, 0)),
            ("finite", () -> occ.translate([(3, 1)], NaN, 0, 0)),
            ("nonzero", () -> occ.rotate([(3, 1)], 0, 0, 0, 0, 0, 0, 1)))
        @test_throws message call()
        occ.synchronize()
        @test [(e, A.model.get_bounding_box(e...)) for e in A.model.get_entities()] == before
    end
end

@testset "a transformed solid is removed completely" begin
    fresh()
    occ.add_cylinder(0, 0, 0, 0, 0, 2, 1); occ.synchronize()
    occ.translate([(3, 1)], 1, 0, 0); occ.synchronize()
    model = A._with_model(identity)
    @test length(model.surface_loops) == 1          # the replaced shell is gone
    occ.remove([(3, 1)], true); occ.synchronize()
    @test counts() == zeros(4) && isempty(model.surface_loops) && isempty(model.cylinders)
end

@testset "measures of a revolved solid follow each transform" begin
    fresh()
    face = polygon(((1, 0, 0), (2, 0, 0), (2, 0, 1), (1.5, 0, 1), (1.5, 0, 0.5), (1, 0, 0.5)))
    v = only(t for (d, t) in occ.revolve([(2, face)], 0, 0, 0, 0, 0, 1, π) if d == 3)
    volume, c = mass(3, v), center(3, v)
    @test volume ≈ 3.730641276137879 rtol = 1e-12
    @test c ≈ [0, 1.0386954180734225, 0.4342105263157895] atol = 1e-12
    for (transform, image, scale) in (
            (() -> occ.translate([(3, v)], 10, 20, 30), p -> p + [10, 20, 30], 1),
            (() -> occ.dilate([(3, v)], 0, 0, 0, 2, 2, 2), p -> 2p, 8),
            (() -> occ.mirror([(3, v)], 0, 0, 1, 0), p -> [p[1], p[2], -p[3]], 1),
            (() -> occ.rotate([(3, v)], 0, 0, 0, 0, 0, 1, π / 3),
             p -> [p[1] / 2 - sqrt(3) / 2 * p[2], sqrt(3) / 2 * p[1] + p[2] / 2, p[3]], 1))
        transform(); occ.synchronize()
        volume *= scale; c = image(c)
        @test mass(3, v) ≈ volume rtol = 1e-14
        @test center(3, v) ≈ c atol = 1e-12
    end
end

# A filleted copy shares faces with its box. Moved away it gets new ones, and the box keeps its own.
@testset "a solid leaves another with which it shares faces" begin
    fresh()
    occ.add_box(0, 0, 0, 1, 1, 1); occ.synchronize()
    @test occ.fillet([1], [10], [0.1]; removeVolume=false) == [(3, 2)]
    occ.synchronize(); @test counts() == [12, 20, 11, 2]
    occ.translate([(3, 2)], 3, 0, 0); occ.synchronize()
    @test counts() == [18, 27, 13, 2]
    @test box(3, 1) ≈ [0, 0, 0, 1, 1, 1] atol = 1e-9
    @test box(3, 2) ≈ [3, 0, 0, 4, 1, 1] atol = 1e-9
    A.option("Mesh.MeshSizeMax", 0.3); A.mesh.generate(3)
    @test sum(A.mesh.get_element_qualities(only(A.mesh.get_elements(3)[2]), "volume")) ≈ 2 - 0.01 * (1 - π / 4) rtol = 1e-3
end
