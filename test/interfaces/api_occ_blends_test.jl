# `model.occ.fillet` and `model.occ.chamfer`. Volumes, counts and tags are
# Gmsh 4.15.2's (`BRepFilletAPI`) or closed forms: a blend of radius r along a
# straight right-angled edge removes r²(1-π/4) per unit length.
const A = Tessella.API
const M = Tessella.Model
const occ = A.model.occ
const Q = 1 - π / 4

fresh() = (A.initialize(); A.option("General.Terminal", 0))
counts() = (occ.synchronize(); [length(A.model.get_entities(d)) for d in 0:3])
mass(d, t) = occ.get_mass(d, t)
areas() = sort!([mass(2, t) for (_, t) in occ.get_entities(2)])
kernel() = A._with_model(m -> m.occ_kernel)
adjacent(d, t) = Int.(A.model.get_adjacencies(d, t)[2])
faces(edges) = [Int(A.model.get_adjacencies(1, e)[1][1]) for e in edges]
between(d, lo, hi) = [t for (_, t) in occ.get_entities_in_bounding_box((lo .- 0.01)..., (hi .+ 0.01)...; dim=d)]
blend(op, volumes, edges, d) = op === :fillet ? occ.fillet(volumes, edges, d) : occ.chamfer(volumes, edges, faces(edges), d)
function unchanged(message, call)
    before = deepcopy(kernel())
    @test_throws message call()
    @test kernel() == before
end
# Box k = 0, 1, … at x = 3k. Of its curves 12k + (1:12), 1, 3, 5 and 7 run along
# z, 4 and 8 along y; 1, 4 and 9 meet at its first corner.
function boxes(n)
    fresh()
    for k in 0:n-1
        occ.add_box(3k, 0, 0, 1, 1, 1)
    end
    occ.synchronize()
end

@testset "$op of the box edges $edges by $d" for (op, edges, d, volume, n, face_areas) in (
        (:fillet, [1], [0.25], 1 - 0.25^2 * Q, [10, 15, 7, 1], nothing),
        (:fillet, [1, 3, 5, 7], fill(0.15, 4), 1 - 4 * 0.15^2 * Q, [16, 24, 10, 1], nothing),
        # two cylinders meet on their ellipse
        (:fillet, [1, 4], [0.1], 1 - (0.02Q - 0.001 * (5 / 3 - π / 2)), [11, 17, 8, 1], nothing),
        (:chamfer, [1], [0.25], 1 - 0.25^2 / 2, [10, 15, 7, 1], nothing),
        (:chamfer, [1, 3, 5, 7], [0.2], 0.92, [16, 24, 10, 1], nothing),
        # a curve listed twice added a second blend
        (:fillet, [1, 1], [0.1], 1 - 0.01Q, [10, 15, 7, 1], nothing),
        (:fillet, [1, 1, 4], [0.1], 0.9958038336078203, [11, 17, 8, 1], nothing),
        (:chamfer, [1, 1], [0.1], 0.995, [10, 15, 7, 1], nothing),
        (:chamfer, [1, 1, 4], [0.1], 0.9903333333333333, [11, 17, 8, 1], nothing),
        # examples/boolean/chamfer.geo: a distance per curve
        (:chamfer, [1, 2], [0.2, 0.05], 0.978979166666667, [12, 18, 8, 1],
            [0.0583363094478901, 0.281074945521653, 0.76, 0.8, 0.93875, 0.98, 0.99875, 1]))
    boxes(1)
    @test blend(op, [1], edges, d) == [(3, 1)]
    @test counts() == n && [last.(occ.get_entities(k)) for k in 0:2] == [1:n[k] for k in 1:3]
    @test mass(3, 1) ≈ volume rtol = 1e-12
    @test collect(occ.get_bounding_box(3, 1)) ≈ [0, 0, 0, 1, 1, 1] atol = 1e-12
    face_areas === nothing || @test areas() ≈ face_areas rtol = 1e-12
end

@testset "chamfers with two distances" begin
    boxes(1)                                # 0.1 on Surface 3, 0.3 on the other
    occ.chamfer([1], [1], [3], [0.1, 0.3])
    @test areas() ≈ [0.316227766016838, 0.7, 0.9, 0.985, 0.985, 1, 1] rtol = 1e-12
    boxes(1)                                # the form without surfaces
    @test occ.chamfer([1], [1], 0.2, 0.4) == [(3, 1)]
    @test mass(3, 1) ≈ 0.96 rtol = 1e-12
end

# Gmsh blends the compound of all listed volumes. The blended solids come first,
# by their first edge, then the others as listed. Every curve had to be an
# edge of every volume. `want` lists the box and the number of its blends.
@testset "$op of several volumes" for (op, loss) in ((:fillet, 0.01Q), (:chamfer, 0.005))
    for (n, volumes, edges, want) in (
            (2, [1, 2], [9, 21], [(0, 1), (1, 1)]), (2, [1, 2], [21, 9], [(1, 1), (0, 1)]),
            (2, [1, 2], [21], [(1, 1), (0, 0)]), (2, [2, 1], [9], [(0, 1), (1, 0)]),
            (2, [1, 2], [9, 7, 19], [(0, 2), (1, 1)]), (3, [3, 2, 1], [21], [(1, 1), (2, 0), (0, 0)]),
            (3, [2, 3, 1], [7, 33], [(0, 1), (2, 1), (1, 0)]))
        boxes(n)
        @test blend(op, volumes, edges, [0.1]) == [(3, i) for i in 1:n]
        @test [(round(Int, occ.get_bounding_box(3, i)[1] / 3), mass(3, i)) for i in 1:n] |>
            got -> first.(got) == first.(want) && all(isapprox(m, 1 - loss * k; rtol=k == 0 ? 1e-14 : 1e-12) for ((_, m), (_, k)) in zip(got, want))
    end
    # the numbering of every dimension
    boxes(2)
    blend(op, [1, 2], [21], [0.1])
    @test counts() == [18, 27, 13, 2]
    @test adjacent.(2, (1, 3, 8)) == ([1, 2, 4, 5, 3], op === :fillet ? [2, 9, 10, 7] : [2, 7, 10, 9], [16, 19, 18, 17])
    @test adjacent(1, 16) == [12, 11]
    if op === :fillet
        @test adjacent.(2, (7, 13)) == ([6, 10, 14, 15, 12], [17, 25, 21, 27])
        @test adjacent(1, 27) == [13, 17]
        @test [A.model.get_value(0, t, Float64[]) for t in (1, 11, 18)] ≈ [[3, 0, 0.1], [0, 0, 1], [1, 1, 0]] atol = 1e-12
    end
    # an edge of an unlisted volume is ignored, and other entities keep their tags
    boxes(2)
    @test blend(op, [1], [9, 21], [0.1]) == [(3, 3)]
    @test counts() == [18, 27, 13, 2]
    @test [mass(3, 2), mass(3, 3)] ≈ [1, 1 - loss] rtol = 1e-12
end

# Wires and shells are rebound with the solid: each face's loop has the face's
# tag, and the next loops follow without gaps.
@testset "loops after a $op of $volumes" for (op, n, volumes, edges, next) in (
        (:fillet, 1, [1], [1], (8, 2)), (:chamfer, 1, [1], [1], (8, 2)),
        (:fillet, 2, [1, 2], [1, 13], (15, 3)), (:fillet, 2, [1, 2], [13], (14, 3)))
    boxes(n)
    out = blend(op, volumes, edges, [0.1]); occ.synchronize()
    @test all(occ.get_surface_loops(v)[1] == [v] for (_, v) in out)
    @test all(occ.get_curve_loops(f)[1] == [f] for (_, f) in occ.get_entities(2))
    p = [occ.add_point(x, 50, 0) for x in 0:1]
    @test (occ.add_wire([occ.add_line(p...)]), occ.add_surface_loop([1])) == next
end

@testset "a .geo Box after a Fillet" begin
    # examples/boolean/fillet3.geo: the second box took over the wire and the
    # shell that the fillet had left at its loop tags
    fresh()
    path = tempname() * ".geo"
    write(path, "SetFactory(\"OpenCASCADE\");\n" * join("""
        v = newv; Box(v) = {-$a,-0.15,-$a, 2*$a,0.3,2*$a};
        f_[] = Boundary{ Volume{v}; }; e_[] = Unique( Boundary{ Surface{f_[]}; } );
        v = Fillet{v}{e_[1], e_[3], e_[5], e_[7]}{$r};
        """ for (a, r) in ((0.5, 0.3), (0.3, 0.1))))
    A.open(path); rm(path)
    @test counts() == [32, 48, 20, 2]
    @test [mass(3, 1), mass(3, 2)] ≈ [0.276823001646924, 0.105424777960769] rtol = 1e-12
end

drilled() = (occ.cut([(3, occ.add_box(0, 0, 0, 1, 1, 1))], [(3, occ.add_cylinder(0.5, 0.5, -0.1, 0, 0, 1.2, 0.2))]); occ.synchronize())
@testset "rims of cylinders and holes" begin
    # A second copy of the seam, without a pcurve, broke get_mass.
    for (rims, n, volume) in (([1], 5, 0.778957433419712), ([3], 5, 0.778957433419712), ([1, 3], 7, 0.772516703441976))
        fresh()
        occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.5); occ.synchronize()
        @test occ.fillet([1], rims, [0.1]) == [(3, 1)]
        @test counts()[2] == n
        @test mass(3, 1) ≈ volume rtol = 1e-12
    end
    fresh(); drilled()
    top, rim = between(1, (0, 0, 1), (1, 0, 1)), between(1, (0.3, 0.3, 1), (0.7, 0.7, 1))
    occ.fillet([1], [top; rim], [0.05])
    @test mass(3, 1) ≈ 0.8730879495171546 rtol = 1e-10
    fresh(); drilled()
    occ.fillet([1], rim, [0.05])
    @test counts() == [11, 17, 8, 1]
    @test mass(3, 1) ≈ 0.8736244541086609 rtol = 1e-10
    # a face rebuilt for a straight edge keeps its hole
    fresh(); drilled()
    occ.fillet([1], top, [0.1]); occ.synchronize()
    face = only(between(2, (0, 0, 1), (1, 1, 1)))
    @test length(occ.get_curve_loops(face)[1]) == 2
    @test mass(2, face) ≈ 0.9 - 0.04π rtol = 1e-13
    @test mass(3, 1) ≈ 1 - 0.04π - 0.01Q rtol = 1e-12
end

# The pole of the sphere is a degenerate curve of the face the strip runs
# on. Volumes by Pappus (Gmsh is 1.6e-7 and 3.8e-7 off).
@testset "the equator of a hemisphere" begin
    for (r, volume) in ((0.1, 2.0788300620159791), (0.3, 1.8890047898598308), (0.5, nothing))
        fresh()
        occ.add_sphere(0, 0, 0, 1; angle1=0); occ.synchronize()
        equator = only(e for e in between(1, (-1, -1, 0), (1, 1, 0)) if mass(1, e) > 1)
        volume === nothing && (unchanged("axis", () -> occ.fillet([1], [equator], [r])); continue)
        @test occ.fillet([1], [equator], [r]) == [(3, 1)]
        @test mass(3, 1) ≈ volume rtol = 1e-12
        @test counts() == [3, 5, 3, 1]
    end
end

function prism(P, d)
    p = [occ.add_point(x, y, 0) for (x, y) in P]
    s = occ.add_plane_surface([occ.add_curve_loop([occ.add_line(p[i], p[mod1(i + 1, end)]) for i in eachindex(p)])])
    return occ.extrude([(2, s)], d...)
end

@testset "a concave edge gains material" begin
    fresh()
    prism(((0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)), (0, 0, 1)); occ.synchronize()
    occ.fillet([1], between(1, (1, 1, 0), (1, 1, 1)), [0.1])
    @test mass(3, 1) ≈ 3 + 0.01Q rtol = 1e-12
    occ.fillet([1], between(1, (2, 0, 0), (2, 0, 1)), [0.1])
    @test mass(3, 1) ≈ 3 rtol = 1e-12
end

@testset "chamfers that meet at a corner" begin
    # Two at the 45° corner of a wedge: a face took the other edge's plane,
    # and the volume depended on the order.
    for (edges, volume) in (([5, 8], 0.491901352817994), ([8, 5], 0.491901352817994), ([5, 7], 0.489996951672795),
            ([7, 5], 0.489996951672795), ([7, 8], 0.488900336708926), ([2, 5], 0.491631132760734), ([1, 4], 0.4905))
        fresh()
        occ.add_wedge(0, 0, 0, 1, 1, 1); occ.synchronize()
        blend(:chamfer, [1], edges, [0.1])
        @test mass(3, 1) ≈ volume rtol = 1e-12
    end
    # Three (ChFi3d_ChBuilder::PerformThreeCorner): the triangle of the chamfer
    # lines' crossings, a plane quadrilateral, or the bilinear patch on four sides.
    wedge() = occ.add_wedge(0, 0, 0, 1, 1, 1)
    wedge5() = occ.add_wedge(0, 0, 0, 1, 1, 1; ltx=0.5)
    box() = occ.add_box(0, 0, 0, 1, 1, 1)
    triangle() = prism(((0, 0), (1, 0), (0.5, sqrt(3) / 2)), (0, 0, 1))
    skew() = prism(((0, 0), (1, 0), (1.3, 0.9), (0.3, 0.9)), (0.2, 0.3, 1))
    for (make, corner, d, order, volume, n, patch) in (
            (wedge, (1, 0, 0), [0.1], 1:3, 0.485517171730055, 12, 0.01675650979),
            (wedge, (1, 0, 0), [0.1], 3:-1:1, 0.485517171730055, 12, 0.01675650979),
            (wedge, (1, 0, 0), [0.2], 1:3, 0.446563780711633, 12, 0.06702603916),
            (wedge5, (1, 0, 0), [0.1], 1:3, 0.735645782294126, 14, 0.011559129342),
            (wedge5, (0.5, 1, 0), [0.1], 1:3, 0.737946491835334, 14, 0),
            (wedge5, (0, 1, 0), [0.1], 1:3, 0.738083333333333, 13, 0),
            (box, (0, 0, 0), [0.1], 1:3, 0.985666666666667, 13, 0),
            (box, (0, 0, 0), [0.2, 0.1, 0.1], 1:3, 0.971166666666667, 14, 0),
            (box, (0, 0, 0), [0.1, 0.2, 0.1], 1:3, 0.971166666666667, 14, 0),
            (box, (0, 0, 0), [0.12, 0.1, 0.1], 1:3, 0.983613333333333, 13, 0),
            (box, (0, 0, 0), [0.1, 0.15, 0.2], 1:3, 0.965729166666667, 14, 0.02998210299),
            (box, (0, 0, 0), [0.1, 0.2, 0.1, 0.2, 0.1, 0.2], 1:3, 0.972, 13, 0),
            (triangle, (0, 0, 0), [0.1], 1:3, 0.41968821915046, 12, 0.012241851692),
            (skew, (0, 0, 0), [0.1], 1:3, 0.88605380798281, 13, 0),
            (skew, (1, 0, 0), [0.1], 1:3, 0.885981166518092, 14, 0.014628312553))
        fresh(); make(); occ.synchronize()
        vertex = only(between(0, corner, corner))
        blend(:chamfer, [1], [e for (_, e) in occ.get_entities(1) if vertex in adjacent(1, e)][order], d)
        @test mass(3, 1) ≈ volume rtol = 1e-12
        @test counts()[1] == n
        curved = [t for (_, t) in occ.get_entities(2) if A.model.get_type(2, t) != "Plane"]
        @test length(curved) == (patch > 0)
        patch > 0 || continue
        @test A.model.get_type(2, curved[1]) == "BSpline surface"
        @test mass(2, curved[1]) ≈ patch rtol = 1e-9
        d == [0.2] || continue
        A.option("Mesh.MeshSizeMax", 0.3); A.mesh.generate(3)
        @test A.mesh.get_elements(3, 1)[1] == [4]
    end
end

# The tolerances were an absolute 1e-7: 1e-6 cubes kept their edges or lost
# faces. The ratios and the topology are the unit cube's.
@testset "chamfers on any scale" begin
    topology() = [adjacent(1, e) for (_, e) in A.model.get_entities(1)]
    for (n, ratio) in ((1, 0.995), (2, 0.9903333333333333), (3, 0.9856666666666667))
        reference = nothing
        for (s, x) in ((1.0, 0), (1e-6, 0), (1e3, 0), (1.0, 1e6), (1e-3, 1))
            fresh()
            occ.add_box(x, x, x, s, s, s); occ.synchronize()
            blend(:chamfer, [1], [1, 4, 9][1:n], [0.1s]); occ.synchronize()
            @test mass(3, 1) / s^3 ≈ ratio rtol = x == 0 ? 1e-12 : 1e-9
            reference = something(reference, topology())
            @test topology() == reference
        end
    end
    for s in (1e-5, 1e-6)               # a bilinear corner with an edge of 0.077s
        fresh()
        occ.add_wedge(0, 0, 0, s, s, s); occ.synchronize()
        call() = blend(:chamfer, [1], [5, 7, 8], [0.1s])
        s == 1e-6 && (unchanged("shorter than Precision::Confusion", call); continue)
        call()
        @test mass(3, 1) / s^3 ≈ 0.485517171730055 rtol = 1e-10
        @test counts() == [12, 19, 9, 1]
    end
end

loft(z...) = occ.add_thru_sections([occ.add_curve_loop([c]) for c in z])
three_circles(x=0) = loft(occ.add_circle(x, 0, 0, 0.5), occ.add_circle(x + 0.1, 0.05, 1, 0.1), occ.add_circle(x - 0.1, -0.1, 2, 0.3))

@testset "rejected blends change nothing" begin
    boxes(2)
    for op in (:fillet, :chamfer), (message, volumes, edges, d) in (
            ("unknown OCC Volume", [9], [1], [0.1]), ("must be positive", [1], [1], [0.0]),
            ("not an edge", [1], [13], [0.1]), ("listed twice", [1, 1], [1], [0.1]), ("over", [1], [1], [1.1]))
        op === :chamfer && message == "must be positive" && (message = "degenerate chamfer")
        unchanged(message, () -> blend(op, volumes, edges, d))
    end
    unchanged("unknown OCC Curve", () -> occ.fillet([1], [99], 0.1))
    unchanged("unknown OCC Curve", () -> occ.chamfer([1], [99], 0.1, 0.1))
    # a smooth loft has rims of its own; the circles it was built from stay free
    fresh()
    three_circles(); occ.synchronize()
    bottom = only(e for (_, f) in A.model.get_boundary([(3, 1)], false, false) for e in adjacent(2, f)
                  if A.model.get_type(2, f) == "Plane" && occ.get_bounding_box(1, e)[6] < 1e-6)
    seam = only(e for (_, e) in occ.get_entities(1) if occ.get_bounding_box(1, e)[6] - occ.get_bounding_box(1, e)[3] > 1)
    for (message, edge, r) in (("not an edge shared", 1, 0.4), ("tube centre", bottom, 0.4),
                               ("overruns", bottom, 0.9), ("no valid edges", seam, 0.1))
        unchanged(message, () -> occ.fillet([1], [edge], r))
    end
end

# Tutorial t19: a loft filleted along all its edges, the seam included and
# skipped, next to a pipe along a spline.
@testset "t19" begin
    fresh()
    @test three_circles() == [(3, 1)]
    occ.synchronize(); before = mass(3, 1)
    faces19() = last.(A.model.get_boundary([(3, 1)], true, false))
    edges = unique(e for f in faces19() for e in adjacent(2, f))
    @test length(edges) == 3
    occ.fillet([1], edges, fill(0.1, 3)); occ.synchronize()
    volume = mass(3, 1)
    @test 0.28 < volume < before
    blended = sort(faces19())
    @test length(blended) == 5
    box = occ.get_bounding_box(3, 1)
    @test box[1] > -0.8 && box[4] < 0.8 && box[3] > -1e-6 && box[6] < 2 + 1e-6
    # No gaps: each pcurve lies on its edge (2.4e-3 off on the caps), and
    # those of the lateral face meet exactly, or their polygon overlaps.
    model = A._with_model(identity)
    trace(f, e) = (p = model.surface_geometry[f].pcurves[abs(e)]; e < 0 && p.rev !== nothing ? p.rev : p.fwd)
    range_of(e) = only.(A.model.get_parametrization_bounds(1, abs(e)))
    for f in blended, e in only(model.loops[l] for l in model.surfaces[f])
        haskey(model.surface_geometry[f], :pcurves) || continue
        @test all(range(range_of(e)...; length=101)) do t
            uv = M._occ_pcurve_d0(trace(f, e), t)
            norm(A.model.get_value(2, f, collect(uv)) - A.model.get_value(1, abs(e), [t])) < 2e-7
        end
    end
    lateral = only(f for f in blended if get(model.surface_geometry[f], :trimmed, false) && length(model.loops[only(model.surfaces[f])]) == 4)
    loop = model.loops[only(model.surfaces[lateral])]
    corner(e, start) = M._occ_pcurve_d0(trace(lateral, e), range_of(e)[(e > 0) == start ? 1 : 2])
    @test all(corner(loop[i], false) == corner(loop[mod1(i + 1, 4)], true) for i in 1:4)
    # a rigid copy
    (_, twin), = copies = occ.copy([(3, 1)]); occ.translate(copies, 5, 0, 0)
    @test mass(3, twin) ≈ volume atol = 2e-4
    @test collect(occ.get_center_of_mass(3, twin)) ≈ collect(occ.get_center_of_mass(3, 1)) .+ [5, 0, 0] atol = 5e-4
    occ.remove(copies, true)
    # A closed curve keeps both ends of its range as stations: dropping the
    # last one, close to its neighbour, left a gap in the ring.
    sizes = M._model_default_mesh1d_options(model, "test")
    changed = Dict(:lc_min => 0.001, :lc_max => 0.3, :from_curvature => 20.0)
    options = M._ModelMesh1DOptions((get(changed, n, getfield(sizes, n)) for n in fieldnames(M._ModelMesh1DOptions))...)
    closed = [c for (c, (a, b)) in model.curves if a == b]
    @test !isempty(closed)
    for c in closed
        grade = M._model_mesh_curve!(model, c, options, "test"; _native_producer=true)
        stations = grade isa M._ModelNativeCurveGrade ? grade.parameters : grade
        @test issorted(stations) && length(stations) >= 3 && (stations[1], stations[end]) == range_of(c)
    end
    # The fillet's new shell takes over its old surface loop's tag; until the old
    # shell is swept, by an unrelated removal, both had the tag, and the
    # loft and the pipe ended up with one list of faces.
    spine = occ.add_wire([occ.add_spline([occ.add_point(cos(θ), sin(θ), θ / 2π) for θ in range(0, 2π; length=21)[1:20]])])
    disk = occ.add_disk(1, 0, 0, 0.2, 0.2); occ.rotate([(2, disk)], 0, 0, 0, 1, 0, 0, π / 2)
    (_, pipe), = occ.add_pipe((2, disk), spine)
    occ.remove([(2, disk)], false); occ.synchronize()
    @test sort(faces19()) == blended
    @test length(A.model.get_boundary([(3, pipe)], true, false)) == 3
    @test isdisjoint(blended, last.(A.model.get_boundary([(3, pipe)], true, false)))
    A.mesh.generate(3)
    @test all(A.mesh.get_elements(3, v)[1] == [4] for v in (1, pipe))
end

# Whether the vertex of the rim lies at the angle 0 or -4e-16 depends on how the
# centre of the hole rounds. The new rim must cover the turn of the wall either way:
# it began at 2π, and the wall could not be meshed. The bounds and the mass are Gmsh's.
@testset "fillet of the rim of a hole about $centre" for centre in ((2.0, 1.5), (1.9, 1.3), (0.7, 1.1), (1.0, 1.0))
    fresh()
    block = occ.cut([(3, occ.add_box(0, 0, 0, 4, 3, 1))], [(3, occ.add_cylinder(centre..., -1, 0, 0, 3, 0.5))])[1][1][2]; occ.synchronize()
    rim = only(between(1, [centre .- 0.5..., 1], [centre .+ 0.5..., 1]))
    occ.fillet([block], [rim], [0.1]); occ.synchronize()
    @test mass(3, block) ≈ 11.2075587355 rtol = 1e-10
    wall = only(t for (_, t) in A.model.get_entities(2) if A.model.get_type(2, t) == "Cylinder")
    low, high = A.model.get_parametrization_bounds(2, wall)
    @test low ≈ [0, 1] atol = 1e-12
    @test high ≈ [2π, 1.9]
    A.option("Mesh.MeshSizeMax", 0.4); A.mesh.generate(3)
    @test sum(sum(A.mesh.get_element_qualities(t, "volume")) for t in A.mesh.get_elements(3)[2]) ≈ 11.2 rtol = 0.02
    A.finalize()
end

# Edges that need tools: concave ones, rims, arcs, and edges that go on in one another.
# Between faces at right angles a blend by d has the section `area`, whose centroid lies
# at the distance `off` from the edge along either face; two that meet at a right angle
# share `corner`.
area(op, d) = op === :fillet ? Q * d^2 : d^2 / 2
off(op, d) = op === :fillet ? (5 / 6 - π / 4) / Q * d : d / 3
corner(op, d) = op === :fillet ? (5 / 3 - π / 2) * d^3 : d^3 / 3
ring(op, d, r, out) = area(op, d) * 2π * (r + out * off(op, d))
result(out) = out[1][1][2]
plate(z=0.5) = occ.add_box(0, 0, 0, 2, 2, z)
boss() = result(occ.fuse([(3, plate())], [(3, occ.add_cylinder(1, 1, 0.5, 0, 0, 0.4, 0.3))]))
hole() = result(occ.cut([(3, plate())], [(3, occ.add_cylinder(1, 1, -1, 0, 0, 3, 0.3))]))
shaft() = result(occ.fuse([(3, occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.5))], [(3, occ.add_cylinder(0, 0, 1, 0, 0, 1, 0.3))]))
bracket() = result(occ.fuse([(3, occ.add_box(0, 0, 0, 2, 1, 0.4))], [(3, occ.add_box(0, 0, 0.4, 0.4, 1, 1.2))]))
block() = result(occ.fuse([(3, plate())], [(3, occ.add_box(0.5, 0.5, 0.5, 1, 1, 0.5))]))
pocket() = result(occ.cut([(3, plate(1))], [(3, occ.add_box(0.5, 0.5, 0.5, 1, 1, 1))]))
half() = occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.5; angle=π)
function rounded()                  # a plate 2 x 1 x 0.3 with corners of radius 0.4
    p = [occ.add_point(x, y, 0) for (x, y) in ((0.4, 0), (1.6, 0), (2, 0.4), (2, 0.6), (1.6, 1), (0.4, 1), (0, 0.6), (0, 0.4))]
    c = [occ.add_point(x, y, 0) for (x, y) in ((1.6, 0.4), (1.6, 0.6), (0.4, 0.6), (0.4, 0.4))]
    l = [isodd(k) ? occ.add_line(p[k], p[k+1]) : occ.add_circle_arc(p[k], c[k÷2], p[mod1(k + 1, 8)]) for k in 1:8]
    s = occ.add_plane_surface([occ.add_curve_loop(l)])
    return only(t for (d, t) in occ.extrude([(2, s)], 0, 0, 0.3) if d == 3)
end
square(z) = [(1, 0.5, z), (1.5, 1, z), (1, 1.5, z), (0.5, 1, z)]
posts(z) = [(x, y, z) for x in (0.5, 1.5) for y in (0.5, 1.5)]
const FRONT = [(1, 0, 0), (2, 0, 0.2), (1.2, 0, 0.4), (0.4, 0, 1), (0.2, 0, 1.6), (0, 0, 0.8)]
const ROUND = 0.3 * (2 - 0.16 * (4 - π))
edges_at(v, places) = unique!([e for f in adjacent(3, v) for e in adjacent(2, f) if
    any(p -> maximum(abs, collect(occ.get_center_of_mass(1, e)) .- p) < 1e-6, places)])

@testset "$op by $d of $body at $(places[1])" for (body, places, d, counted, volume) in (
        (boss, [(1, 1, 0.5)], 0.1, [11, 17, 9, 1], op -> 2 + 0.036π + ring(op, 0.1, 0.3, 1)),
        (boss, [(1, 1, 0.9)], 0.1, [11, 17, 9, 1], op -> 2 + 0.036π - ring(op, 0.1, 0.3, -1)),
        # a straight and a round edge on one face
        (hole, [(1, 1, 0.5), (1, 0, 0.5)], 0.1, [13, 20, 9, 1], op -> 2 - 0.045π - ring(op, 0.1, 0.3, 1) - 2area(op, 0.1)),
        # the shoulder of a shaft, and its foot with it
        (shaft, [(0, 0, 1)], 0.05, [6, 10, 7, 1], op -> 0.34π + ring(op, 0.05, 0.3, 1) - ring(op, 0.05, 0.5, -1)),
        (bracket, [(0.4, 0.5, 0.4)], 0.2, [14, 21, 9, 1], op -> 1.28 + area(op, 0.2)),
        # all edges of a face with an inner corner
        (bracket, FRONT, 0.05, [18, 30, 14, 1], op -> 1.28 - 7.2area(op, 0.05) + 4corner(op, 0.05)),
        (block, square(0.5), 0.1, [20, 32, 15, 1], op -> 2.5 + 4area(op, 0.1) + 4corner(op, 0.1)),
        (block, posts(0.75), 0.1, [24, 36, 15, 1], op -> 2.5 - 2area(op, 0.1)),
        (pocket, square(0.5), 0.1, [20, 32, 15, 1], op -> 3.5 + 4area(op, 0.1) - 4corner(op, 0.1)),
        # one edge brings the whole rim with it
        (rounded, [(1, 0, 0.3)], 0.1, [28, 40, 18, 1], op -> ROUND - 2.8area(op, 0.1) - ring(op, 0.1, 0.4, -1)),
        (half, [(0, 1 / π, 1)], 0.1, [8, 12, 6, 1], op -> π / 8 - ring(op, 0.1, 0.5, -1) / 2)), op in (:fillet, :chamfer)
    fresh()
    v = body()
    occ.synchronize()
    @test blend(op, [v], edges_at(v, places), [d]) == [(3, v)]
    @test counts() == counted
    @test mass(3, v) ≈ volume(op) rtol = 1e-7
end

@testset "corners of three concave blends, and rounds that meet on a round body" begin
    for (body, places, d, op, counted, volume) in (             # volumes of Gmsh 4.15.2
            (pocket, [square(0.5); posts(0.75)], 0.1, :fillet, [28, 52, 23, 1], 3.51220649),
            (pocket, [square(0.5); posts(0.75)], 0.1, :chamfer, [28, 48, 23, 1], 3.52733333),
            (half, [(0, 1 / π, 1), (0.25, 0, 1), (-0.25, 0, 1)], 0.05, :fillet, [9, 15, 8, 1], 0.39136287),
            (half, [(0, 1 / π, 1), (0.25, 0, 1), (-0.25, 0, 1)], 0.05, :chamfer, [9, 15, 8, 1], 0.38963550))
        fresh()
        v = body()
        occ.synchronize()
        blend(op, [v], edges_at(v, places), [d])
        @test counts() == counted
        @test mass(3, v) ≈ volume atol = 1e-7
    end
    A.option("Mesh.MeshSizeMax", 0.1)
    A.mesh.generate(3)
    @test minimum(A.mesh.get_element_qualities(reduce(vcat, A.mesh.get_elements(3)[2]), "minSICN")) > 0.1
end

@testset "a blend that runs over an edge leaves the model as it was" begin
    fresh()
    v = boss()
    occ.synchronize()
    foot = edges_at(v, [(1, 1, 0.5)])
    unchanged("runs over", () -> occ.fillet([v], foot, [0.45]))
    unchanged("runs over", () -> occ.chamfer([v], foot, faces(foot), [0.8]))
end
A.finalize()

# A blend leaves the rest of the solid as it is. The old solid and the new one share it, and
# so do the solid beside it and the new one. Counts of Gmsh 4.15.2.
@testset "shared shapes: $op, $name" for op in (:fillet, :chamfer), (name, solid, at, keep, n) in (
        ("one edge", () -> occ.add_box(0, 0, 0, 1, 1, 1), (0.5, 0, 1), true, [12, 20, 11, 2]),
        ("the rim of a rod", () -> occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.5), (0, 0, 1), true, [4, 7, 6, 2]),
        ("the foot of a boss", () -> last(only(occ.fuse([(3, occ.add_box(0, 0, 0, 1, 1, 1))],
            [(3, occ.add_cylinder(0.5, 0.5, 1, 0, 0, 0.4, 0.2))])[1])), (0.5, 0.5, 1), true, [12, 19, 11, 2]),
        ("one of two joined boxes", nothing, (0, 0.5, 1), true, [16, 28, 16, 3]),
        ("one of two joined boxes, which goes", nothing, (0, 0.5, 1), false, [14, 23, 12, 2]))
    fresh()
    v = solid === nothing ? last(first(occ.fragment([(3, occ.add_box(0, 0, 0, 1, 1, 1))],
        [(3, occ.add_box(1, 0, 0, 1, 1, 1))])[1])) : solid()
    occ.synchronize()
    before = Set(occ.get_entities())
    edge = only(t for (_, t) in occ.get_entities(1) if A.model.get_type(1, t) in ("Line", "Circle") &&
        maximum(abs, occ.get_center_of_mass(1, t) .- at) < 1e-9)
    out = op === :fillet ? occ.fillet([v], [edge], [0.1]; removeVolume=!keep) :
        occ.chamfer([v], [edge], faces([edge]), [0.1]; removeVolume=!keep)
    @test counts() == n
    keep && @test before ⊆ Set(occ.get_entities()) && only(out)[2] == length(occ.get_entities(3))
    # the common wall is one face with one mesh
    solid === nothing && !keep || continue
    A.mesh.generate(3)
    @test isempty(A.mesh.get_duplicate_nodes())
end

# Two radii for a curve: the radius runs from the first at its start to the second at its end,
# r + d (3t + 12t^2 - 8t^3)/7 for a change d along an edge that ends free, and the blend takes
# Q r^2 off every section between two planes at right angles. Volumes and counts are Gmsh's.
@testset "a radius that varies along the edge: $name" for (name, solid, at, radii, volume, n) in (
        ("up", () -> occ.add_box(0, 0, 0, 1, 1, 1), [(0.5, 0, 1)], [0.1, 0.2], 1 - Q * (0.02 + 991 / 280000), [10, 15, 7, 1]),
        ("down", () -> occ.add_box(0, 0, 0, 1, 1, 1), [(0.5, 0, 1)], [0.2, 0.1], 1 - Q * (0.02 + 991 / 280000), [10, 15, 7, 1]),
        ("two edges", () -> occ.add_box(0, 0, 0, 1, 1, 1), [(0.5, 0, 1), (0.5, 1, 1)], [0.1, 0.2, 0.3, 0.1],
            1 - Q * (0.02 + 991 / 280000 + 0.03 + 4 * 991 / 280000), [12, 18, 8, 1]),
        ("a concave edge", () -> last(only(occ.cut([(3, occ.add_box(0, 0, 0, 1, 1, 1))], [(3, occ.add_box(0.5, -1, 0.5, 2, 3, 2))])[1])),
            [(0.5, 0.5, 0.5)], [0.1, 0.2], 0.75 + Q * (0.02 + 991 / 280000), [14, 21, 9, 1]),
        # equal ones, and those of a closed curve, of which the first counts
        ("equal", () -> occ.add_box(0, 0, 0, 1, 1, 1), [(0.5, 0, 1)], [0.1, 0.1], 1 - 0.01Q, [10, 15, 7, 1]),
        ("a rim", () -> occ.add_cylinder(0, 0, 0, 0, 0, 1, 0.5), [(0, 0, 1)], [0.1, 0.2], 0.7789574332643463, [3, 5, 4, 1]))
    fresh(); v = solid(); occ.synchronize()
    picked = [only(t for (_, t) in occ.get_entities(1) if maximum(abs, occ.get_center_of_mass(1, t) .- p) < 1e-9 &&
        length(A.model.get_adjacencies(1, t)[1]) == 2) for p in at]
    out = last(only(occ.fillet([v], picked, radii)))
    @test mass(3, out) ≈ volume rtol = 1e-7
    @test counts() == n
    A.option("Mesh.MeshSizeMax", 0.15); A.mesh.generate(3)
    cells = only(A.mesh.get_elements(3)[2])
    @test minimum(A.mesh.get_element_qualities(cells, "volume")) > 0
    @test sum(A.mesh.get_element_qualities(cells, "volume")) ≈ volume rtol = 0.025    # the chords of the round faces
end

@testset "a contour with several radii" begin
    # an edge, and the rounded one that it goes on in: at their common point the later radius counts
    function body()
        fresh()
        p = [occ.add_point(x, y, 0) for (x, y) in ((0, 0), (2, 0), (3, 1), (3, 2), (0, 2))]; c = occ.add_point(2, 1, 0)
        l = [occ.add_line(p[1], p[2]), occ.add_circle_arc(p[2], c, p[3]), occ.add_line(p[3], p[4]), occ.add_line(p[4], p[5]), occ.add_line(p[5], p[1])]
        v = last(occ.extrude([(2, occ.add_plane_surface([occ.add_curve_loop(l)]))], 0, 0, 1)[2]); occ.synchronize()
        edge(kind, y) = only(t for (_, t) in occ.get_entities(1) if A.model.get_type(1, t) == kind &&
            abs(occ.get_center_of_mass(1, t)[3] - 1) < 1e-9 && occ.get_center_of_mass(1, t)[2] < y)
        return v, edge("Line", 0.1), edge("Circle", 0.9)
    end
    for radii in ([0.1, 0.2], nothing)
        v, straight, bent = body()
        out = radii === nothing ? occ.fillet([v], [straight], [0.1, 0.2]) : occ.fillet([v], [straight, bent], radii)
        @test mass(3, last(only(out))) ≈ 5.75294343 rtol = 1e-7
        @test counts() == [15, 22, 10, 1]
    end
    boxes(1)
    unchanged("meet in a corner", () -> occ.fillet([1], [1, 4], [0.1, 0.2, 0.1, 0.2]))
    unchanged("one per curve or two", () -> occ.fillet([1], [1, 4], [0.1, 0.2, 0.1]))
end


@testset "fillet on an elliptical loft rim" begin
    fresh()
    oval = occ.add_ellipse(0.05, 0.02, 1, 0.4, 0.25)
    loft(occ.add_circle(0, 0, 0, 0.5), oval)
    @test occ.fillet([1], [oval], 0.05) == [(3, 1)]
    @test counts() == [3, 5, 4, 1]
    @test mass(3, 1) ≈ 0.535992877 atol = 1e-6  # Gmsh
end

# A ball of radius r rolls along a tee with its centre on both cylinders
# of radii R + r and b + r. Integrating the gap between the ball and the
# two cylinders along that curve gives the fillet volume below. The
# chamfer reference is Gmsh's. Cutting in the plane of the axes halves
# both volumes and turns each closed contour into an open one.
@testset "$op of a tee, half=$half" for (op, volume, tol) in (
        (:fillet, 1.7761805265707, 2e-9), (:chamfer, 1.778750899, 1e-6)), half in (false, true)
    fresh()
    occ.fuse([(3, occ.add_cylinder(0, 0, -1, 0, 0, 2, 0.5))],
             [(3, occ.add_cylinder(0, 0, 0, 1.2, 0, 0, 0.3))])
    half && occ.cut([(3, 1)], [(3, occ.add_box(-2, -2, -2, 4, 2, 4))])
    occ.synchronize()
    crossing = [e for (_, e) in occ.get_entities(1) if !(A.model.get_type(1, e) in ("Circle", "Line"))]
    if op === :fillet && !half
        # A deep copy gives spline evaluators a new identity.
        before = M._model_occ_kernel_copy(kernel())
        @test_throws "runs over" occ.fillet([1], crossing, [0.8])
        @test_throws "constant radius" occ.fillet([1], crossing, [0.03, 0.06])
        @test kernel() == before
    end
    # One of the two edges suffices for a closed contour.
    @test blend(op, [1], [first(crossing)], [0.06]) == [(3, 1)]
    @test counts() == (half ? [10, 15, 7, 1] : [7, 12, 7, 1])
    @test mass(3, 1) ≈ volume / (half ? 2 : 1) atol = tol
    for (_, f) in occ.get_entities(2), c in adjacent(2, f)
        lo, hi = only.(A.model.get_parametrization_bounds(1, c))
        t = collect(range(lo, hi; length=11))
        uv = A.model.reparametrize_on_surface(1, c, t, f)
        @test A.model.get_value(2, f, uv) ≈ A.model.get_value(1, c, t) atol = 1e-7
    end
    A.option("Mesh.MeshSizeMax", 0.14)
    A.option("Mesh.MeshSizeMin", 0.14)
    A.mesh.generate(3)
    volumes = A.mesh.get_element_qualities(only(A.mesh.get_elements(3)[2]), "volume")
    @test minimum(volumes) > 0
    @test sum(volumes) ≈ mass(3, 1) rtol = 0.02
end

# The end of a chamfer can cross a seam on an oblique or curved cut.
# On the last body, the contact curve goes from a plane to a cylinder.
@testset "chamfer of a branch at a $kind" for (kind, width, n, volume) in (
        (:slope, 0.04, [10, 16, 8, 1], 0.707276481),
        (:cylinder, 0.05, [15, 24, 11, 1], 1.111776268),
        (:join, 0.05, [13, 21, 10, 1], 2.850539687))
    fresh()
    occ.add_cylinder(0, 0, -1, 0, 0, 2, 0.5)
    if kind === :join
        occ.fuse([(3, 1)], [(3, occ.add_box(-1, -0.5, -1, 1, 1, 2))])
        occ.fuse([(3, 1)], [(3, occ.add_cylinder(0, 0, 0, 0, 1, 0, 0.2))])
    else
        occ.fuse([(3, 1)], [(3, occ.add_cylinder(0, 0, 0, 1.2, 0, 0, 0.3))])
        if kind === :slope
            occ.add_box(-3, -3, -3, 6, 3, 6)
            occ.translate([(3, 2)], 0, 0.1, 0)
            occ.rotate([(3, 2)], 0, 0, 0, 1, 0, 0, 0.6)
        else
            occ.add_cylinder(0, -2.05, -2, 0, 0, 4, 2)
        end
        occ.cut([(3, 1)], [(3, 2)])
    end
    occ.synchronize()
    function on_branch(e)
        x, y, z = occ.get_center_of_mass(1, e)
        t = A.model.get_type(1, e)
        kind === :join && return t != "Line" && abs(z) < 0.21 && 0.1 < y < 0.9 && mass(1, e) < 1
        return !(t in ("Line", "Circle", "Ellipse")) && 0.3 < x < 0.6 && abs(z) <= 0.3
    end
    crossing = [e for (_, e) in occ.get_entities(1) if on_branch(e)]
    @test blend(:chamfer, [1], crossing, [width]) == [(3, 1)]
    @test counts() == n
    @test mass(3, 1) ≈ volume atol = 2e-6
end
