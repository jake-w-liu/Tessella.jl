# The tags after a Boolean: what bounds every volume, surface and curve, and
# where every point is, in Gmsh 4.15.2, for solids, sheets and curves, for several
# operations in a row, for bodies that share curved surfaces and for unions. Then
# what decides over tags and mesh sizes: the two options, the order of the operands,
# what lies inside them, and what takes no part.
using TOML
const A = Tessella.API
const occ = A.model.occ

fresh() = (A.initialize(); A.option("General.Terminal", 0))
tags(d) = Int[t for (_, t) in A.model.get_entities(d)]
counts() = [length(tags(d)) for d in 0:3]
bnd(d, t) = Int[s for (_, s) in A.model.get_boundary([(d, t)], false, true)]
rows(text) = Dict(parse(Int, k) => parse.(Float64, split(v)) for (k, v) in split.(split(text, "; "; keepempty=false), ": "))

@testset "$(case["name"])" for case in
        TOML.parsefile(joinpath(@__DIR__, "..", "fixtures", "occ_boolean_tags.toml"))["case"]
    path = joinpath(mktempdir(), "case.geo")
    write(path, "SetFactory(\"OpenCASCADE\");\n", case["geo"], "\n")
    fresh(); A.open(path)
    for (d, name) in ((3, "volumes"), (2, "faces"), (1, "curves"))
        @test Dict(t => bnd(d, t) for t in tags(d)) == rows(case[name])
    end
    points = rows(case["points"])
    @test tags(0) == sort!(collect(keys(points)))
    @test all(isapprox(A.model.get_value(0, t, Float64[]), p; atol=6e-5) for (t, p) in points)
end

box(b...) = (3, occ.add_box(b...))
boxes() = ([box(0, 0, 0, 1, 1, 1)], [box(1, 0, 0, 1, 1, 1)])
lines() = Tuple([(1, occ.add_line(occ.add_point(x, 0, 0), occ.add_point(x + 1, 0, 0)))] for x in 0:1)
# the rectangle's edge divides the top of the box
divided() = (b = box(0, 0, 0, 1, 1, 1); occ.fragment([b], [(2, occ.add_rectangle(0, 0, 1, 0.5, 1))]);
    ([b], [box(0.2, 0.2, 0.5, 0.6, 0.6, 1)]))
@testset "Geometry.OCCBooleanSimplify: $op" for (op, operands, results) in (
        (:fuse, boxes, ([12, 20, 10, 1], [8, 12, 6, 1], [8, 12, 6, 1])), (:fuse, lines, ([3, 2, 0, 0], [2, 1, 0, 0], [2, 1, 0, 0])),
        (:fragment, lines, ([3, 2, 0, 0], [3, 2, 0, 0], [2, 1, 0, 0])), (:fragment, boxes, ([12, 20, 11, 2], [12, 20, 11, 2], [12, 20, 11, 2])),
        (:intersect, divided, ([10, 15, 7, 1], [10, 15, 7, 1], [8, 12, 6, 1])), (:cut, divided, ([20, 30, 12, 1], [20, 30, 12, 1], [16, 24, 11, 1])))
    for (level, n) in zip(0:2, results)
        fresh(); A.option("Geometry.OCCBooleanSimplify", level)
        getproperty(occ, op)(operands()...); occ.synchronize()
        @test counts() == n
    end
end

@testset "Geometry.OCCBooleanPreserveNumbering" begin
    for (keep, volumes) in ((1, [3, 7]), (0, [1, 2]))
        fresh(); A.option("Geometry.OCCBooleanPreserveNumbering", keep)
        out, _ = occ.fragment([(3, occ.add_box(0, 0, 0, 1, 1, 1; tag=7))], [(3, occ.add_box(5, 0, 0, 1, 1, 1; tag=3))])
        @test sort(last.(out)) == volumes
    end
end

@testset "the same entity as object and tool" begin
    V(t...) = [(3, x) for x in t]
    for (op, out, images) in ((:fuse, V(1), [V(1), V(1)]), (:intersect, V(1), [V(1), V(1)]), (:cut, [], [[], []]), (:fragment, [], []))
        fresh(); b = box(0, 0, 0, 1, 1, 1)
        @test getproperty(occ, op)([b], [b]) == (out, images)
    end
    fresh(); box(0, 0, 0, 1, 1, 1); box(0.5, 0, 0, 1, 1, 1)
    @test occ.fragment(V(1, 2), V(1, 2)) == (V(1, 2, 3), [V(1, 2), V(2, 3), V(1, 2), V(2, 3)])
end

# Gmsh keeps mesh sizes by place: a point's size stays where the point was.
@testset "mesh sizes" begin
    size(p) = (occ.synchronize(); only(A.mesh.get_sizes([(0, only(t for t in tags(0) if A.model.get_value(0, t, Float64[]) ≈ p))])))
    corners(b, s) = (occ.synchronize(); occ.mesh.set_size([e for e in A.model.get_boundary([b], false, false, true) if e[1] == 0], s))
    fresh(); occ.add_point(0, 0, 0; meshSize=0.1); occ.translate([(0, 1)], 3, 0, 0); box(0, 0, 0, 1, 1, 1)
    @test size([0, 0, 0]) == size([3, 0, 0]) == 0.1 && size([1, 0, 0]) == 0
    # the wall of two boxes has the size that was set last, a new corner none, and
    # one where the tool had its corner the tool's
    fresh(); a, b = box(0, 0, 0, 1, 1, 1), box(1, 0, 0, 1, 1, 1); corners(a, 0.2); corners(b, 0.4); occ.fragment([a], [b])
    @test size.([[0, 0, 0], [1, 0, 0], [2, 0, 0]]) == [0.2, 0.4, 0.4]
    fresh(); a, b = box(0, 0, 0, 1, 1, 1), box(0.5, 0.5, 0.5, 1, 1, 1); corners(a, 0.2); corners(b, 0.4); occ.cut([a], [b])
    @test size.([[0, 0, 0], [0.5, 0.5, 1], [0.5, 0.5, 0.5]]) == [0.2, 0, 0.4]
end

# The operands are scaled for the operation; other bodies are not touched.
@testset "other bodies stay as they are (size $s)" for s in (1e-6, 1e-3, 1.0, 1e4)
    M = Tessella.Model
    fresh()
    occ.fragment([(3, occ.add_cylinder(0, 0, 0, 0, 0, 3s, s))], [(2, occ.add_disk(0, 0, s, 2s, 2s))])
    occ.add_torus(9s, 0, 0, 2s, 0.5s); occ.add_sphere(-7s, 0, 0, s)
    shapes() = A._with_model(m -> copy(m.occ_kernel.shapes))
    before = shapes()
    for op in (:fuse, :cut, :fragment, :intersect)
        getproperty(occ, op)([box(20s, 0, 0, s, s, s)], [(3, occ.add_cylinder(20.5s, 0.5s, -s, 0, 0, 3s, 0.2s))])
    end
    after = shapes()
    @test all(haskey(after, id) && M._model_occ_geometry_equal(shape.geometry, after[id].geometry) for (id, shape) in before)
end

# What lies inside a face or a solid is copied, moved and cut along with it. The
# tags are Gmsh 4.15.2's: a curve or a point directly in a solid gets a new one only
# in `synchronize`, and stays in the model when the solid is removed.
@testset "parts inside a solid and a face (OCCFastUnbind $fast)" for fast in (0, 1)
    line(p, q) = (1, occ.add_line(occ.add_point(p...), occ.add_point(q...)))
    function model()
        fresh(); A.option("Geometry.OCCFastUnbind", fast)
        occ.add_box(0, 0, 0, 1, 1, 1)
        occ.fragment([(3, 1)], [line((0.2, 0.5, 0.5), (0.8, 0.5, 0.5)), (0, occ.add_point(0.3, 0.4, 0.2)),
            line((0.2, 0.5, 1), (0.8, 0.5, 1)), (0, occ.add_point(0.3, 0.2, 1)), (2, occ.add_disk(0.5, 0.5, 0.8, 0.1, 0.1))])
    end
    inside(d, t) = [(Int(x), Int(y)) for (x, y) in A.mesh.get_embedded(d, t)]
    place(t) = round.(A.model.get_value(0, t, Float64[]); digits=6)
    # Volume 1 holds two ends, a point, a line and a disk, its top a point and a line
    model(); occ.synchronize()
    @test sort(inside(3, 1)) == [(0, 9), (0, 10), (0, 11), (1, 13), (2, 7)] && sort(inside(2, 10)) == [(0, 14), (1, 14)]
    model(); occ.translate([(3, 1)], 3, 0, 0); occ.synchronize()
    points, in_solid, face, in_face = fast == 1 ? (15, [(0, 13), (0, 14), (0, 15), (1, 15), (2, 7)], 3, [(0, 12), (1, 10)]) :
        (19, [(0, 27), (0, 28), (0, 29), (1, 28), (2, 7)], 3, [(0, 26), (1, 23)])
    @test length(tags(0)) == points && sort(inside(3, 1)) == in_solid && sort(inside(2, face)) == in_face
    @test place.(t for (d, t) in in_solid if d == 0) == [[3.2, 0.5, 0.5], [3.8, 0.5, 0.5], [3.3, 0.4, 0.2]]
    model(); @test occ.copy([(3, 1)]) == [(3, 2)]
    occ.synchronize()
    @test counts() == [30, 30, 14, 2] && sort(inside(3, 2)) == [(0, 38), (0, 39), (0, 40), (1, 42), (2, 20)]
    model(); occ.remove([(3, 1)], true); occ.synchronize()
    @test (tags(0), tags(1), tags(2), tags(3)) == ([9, 10, 11, 14], [13], [], [])
end
