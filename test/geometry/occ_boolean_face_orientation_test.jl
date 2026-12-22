# The faces of a solid point out of it, those cut by a Boolean and curved ones too,
# and still do after any transform: the wall of a drilled hole kept the normal of
# the drill, and a mirrored solid was inside out. The triangles follow the normals,
# so the signed volumes under them add up to the volume of the solid.
module OCCBooleanFaceOrientation
using Test, LinearAlgebra, Tessella
const A = Tessella.API
const occ = A.model.occ

box(x=0, y=0, z=0, a=2, b=2, c=1) = (3, occ.add_box(x, y, z, a, b, c))
ball() = (3, occ.add_sphere(1, 1, 1, 0.5))
drill(r=0.5) = (3, occ.add_cylinder(1, 1, -1, 0, 0, 3, r))
cut(a, b) = occ.cut([a], [b])[1]
flux(p, q, r) = dot(p, cross(q, r)) / 6

@testset "$name" for (name, build, volumes) in (
        ("drilled hole", () -> cut(box(), drill()), [4 - pi / 4]),
        ("tube", () -> cut((3, occ.add_cylinder(1, 1, 0, 0, 0, 1, 1)), drill()), [3pi / 4]),
        ("spherical pocket", () -> cut(box(0, 0, 0, 2, 2, 2), (3, occ.add_sphere(1, 1, 2, 0.5))), [8 - pi / 12]),
        ("conical hole", () -> cut(box(), (3, occ.add_cone(1, 1, -1, 0, 0, 3, 0.5, 0.2))), [4 - 0.37pi / 3]),
        ("common part", () -> occ.intersect([box()], [drill()])[1], [pi / 4]),
        ("union", () -> occ.fuse([box()], [drill()])[1], [4 + pi / 2]),
        ("two holes in turn", () -> cut(cut(box(), drill(0.3))[1], (3, occ.add_cylinder(0.3, 0.3, -1, 0, 0, 3, 0.2))), [4 - 0.13pi]),
        (("$shape, $move", () -> (r = make(); apply(r); r), [volume])
            for (shape, make, volume) in (
                ("drilled hole", () -> cut(box(), drill()), 4 - pi / 4),
                ("spherical pocket", () -> cut(box(), ball()), 4 - pi / 12),
                ("torus", () -> [(3, occ.add_torus(1, 1, 1, 0.6, 0.3))], 2pi^2 * 0.6 * 0.09)),
                (move, apply) in (
                ("moved", r -> occ.translate(r, 1, 2, 3)),
                ("mirrored", r -> occ.mirror(r, 1, 0, 0, 1)),
                ("mirrored twice", r -> (occ.mirror(r, 1, 0, 0, 1); occ.mirror(r, 0, 1, 0, 1))),
                ("turned inside out by a dilation", r -> occ.dilate(r, 0, 0, 0, -1, -1, -1))))...,
        # The same Booleans with the tool replaced by its own mirror image, whose
        # surfaces have left-handed frames.
        (("$name with a mirrored $shape", () -> (b = tool(); occ.mirror([b], 1, 0, 0, -1); apply(box(), b)), [volume(inside, whole)])
            for (shape, tool, inside, whole) in (
                ("rod", drill, pi / 4, 3pi / 4),
                ("ball", ball, pi / 12, pi / 6),
                ("cone", () -> (3, occ.add_cone(1, 1, -1, 0, 0, 3, 0.5, 0.2)), 0.37pi / 3, 0.39pi)),
                (name, apply, volume) in (
                ("cut", cut, (i, w) -> 4 - i),
                ("common part", (a, b) -> occ.intersect([a], [b]), (i, w) -> i),
                ("union", (a, b) -> occ.fuse([a], [b]), (i, w) -> 4 + w - i)))...)
    A.initialize()
    try
        A.option("General.Terminal", 0)
        build()
        occ.synchronize()
        A.option("Mesh.MeshSizeMax", 0.25)
        A.mesh.generate(2)
        ids, xyz, _ = A.mesh.get_nodes()
        at = Dict(uid => xyz[3i-2:3i] for (i, uid) in enumerate(ids))
        for ((_, solid), volume) in zip(A.model.get_entities(3), volumes)
            total = 0.0
            for (_, face) in A.model.get_boundary([(3, solid)], false, false)
                kinds, _, nodes = A.mesh.get_elements(2, face)
                @test kinds == [2]
                triangles = eachcol(reshape(only(nodes), 3, :))
                total += sum(flux(at[a], at[b], at[c]) for (a, b, c) in triangles)
                # The reported normal is that of the triangles.
                @test all(triangles) do (a, b, c)
                    centre = (at[a] + at[b] + at[c]) / 3
                    uv = A.model.get_parametrization(2, face, centre)
                    dot(cross(at[b] - at[a], at[c] - at[a]), A.model.get_normal(face, uv)) > 0
                end
            end
            @test total ≈ volume rtol=0.1
            @test occ.get_mass(3, solid) ≈ volume
        end
        @test length(A.model.get_entities(3)) == length(volumes)
    finally
        A.finalize()
    end
end

# The point at t of a mirrored circle is the image of the point at t (Gmsh 4.15.2).
@testset "mirrored circle" begin
    A.initialize()
    circle = (1, occ.add_circle(1, 2, 3, 0.5))
    occ.mirror([circle], 1, 0, 0, 0)
    occ.synchronize()
    @test A.model.get_parametrization_bounds(circle...) == ([0.0], [2pi])
    @test A.model.get_value(circle..., [pi / 4]) ≈ [-1 - sqrt(2) / 4, 2 + sqrt(2) / 4, 3]
    A.finalize()
end

# A solid that a fragment only touches, or that fills a hole, stays the operand it
# was: tags, normals and all. Its neighbour is rebuilt around it. `kept` are the
# operand's surfaces, `inner` the signed volume under the shared ones and `new`
# the surfaces of the neighbour's own, all from Gmsh 4.15.2.
rod(z=0) = (3, occ.add_cylinder(1, 1, z, 0, 0, 1, 0.5))
@testset "whole operand: $name" for (name, build, solids, surfaces, points, shared, under) in (
        ("ball in a box", () -> [box(0, 0, 0, 2, 2, 2), ball()], [2, 3], 7:13, 9:18, [7], pi / 6),
        ("box in a box", () -> [box(0, 0, 0, 2, 2, 2), box(0.5, 0.5, 0.5, 1, 1, 1)], [2, 3], 7:18, 9:24, 7:12, 1),
        ("box on a box", () -> [box(), box(0.5, 0.5, 1, 1, 1, 1)], [1, 2], 7:18, 9:24, [11], -1 / 3),
        ("rod on a box", () -> [box(), rod(1)], [1, 2], 7:15, 9:18, [9], -pi / 12),
        ("rod in a plate", () -> [box(), rod()], [2, 3], 7:15, 9:18, [7], pi / 6),
        ("plate around a rod", () -> [rod(), box()], [1, 2], 1:9, 1:10, [1], pi / 6),
        ("stack of three", () -> [box(), box(0.5, 0.5, 1, 1, 1, 1), box(0.7, 0.7, 2, 0.5, 0.5, 1)], 1:3, nothing, nothing, [], 0))
    A.initialize()
    try
        A.option("General.Terminal", 0)
        operands = build()
        occ.fragment(operands[1:1], operands[2:end])
        occ.synchronize()
        entities(dim) = [tag for (_, tag) in A.model.get_entities(dim)]
        @test entities(3) == solids
        if surfaces === nothing
            # The faces between the boxes are those of the upper ones.
            of(solid) = abs.(last.(A.model.get_boundary([(3, solid)])))
            @test intersect(of(1), of(2)) == [11] && issubset([13, 14, 15, 16, 17, 18], of(3))
        else
            @test entities(2) == surfaces && entities(0) == points
            A.option("Mesh.MeshSizeMax", 0.25)
            A.mesh.generate(2)
            ids, xyz, _ = A.mesh.get_nodes()
            at = Dict(uid => xyz[3i-2:3i] for (i, uid) in enumerate(ids))
            total = sum(sum(flux(at[a], at[b], at[c]) for (a, b, c) in
                eachcol(reshape(only(A.mesh.get_elements(2, face)[3]), 3, :))) for face in shared)
            @test total ≈ under rtol=0.08
        end
    finally
        A.finalize()
    end
end

# The corners of the wall between touching boxes are new vertices, and its edges
# new edges that list their start first (Gmsh 4.15.2).
@testset "wall between touching boxes" begin
    A.initialize()
    a, b = box(0, 0, 0, 1, 1, 1), box(1, 0, 0, 1, 1, 1)
    occ.fragment([a], [b])
    occ.synchronize()
    @test [A.model.get_value(0, p, Float64[]) for p in 4:7] == [[0, 1, 0], [1, 0, 0], [1, 0, 1], [1, 1, 1]]
    A.finalize()
end
end
