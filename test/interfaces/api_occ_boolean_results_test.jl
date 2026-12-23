module OCCBooleanResultTests
# The tags of Boolean results and their history (`outDimTagsMap`), as Gmsh
# 4.15.2 gives them, and Booleans of mirrored solids, whose surfaces have a
# left-handed frame.
using Test, Tessella
const g = Tessella.gmsh
const occ = g.model.occ

function session(f)
    g.initialize()
    try
        g.option.setNumber("General.Terminal", 0)
        f()
    finally
        g.finalize()
    end
end

# 1 and 2 are the same box, 3 sticks out of them and 4 lies inside
const BOXES = Dict(1 => (0, 0, 0, 2, 2, 2), 2 => (0, 0, 0, 2, 2, 2), 3 => (1, 0, 0, 3, 1, 1),
                   4 => (.2, .2, .2, .5, .5, .5))
volumes(tags) = [(3, tag) for tag in tags]

# operation, objects, tools, (remove objects, remove tools), result, history, Volumes left
@testset "tags and history" begin
    session() do
        for (op, objects, tools, remove, result, history, left) in [
                (occ.intersect, [1], [3], (true, true), [1], [[1], [1]], [1]),
                (occ.intersect, [3], [1], (true, true), [3], [[3], [3]], [3]),
                (occ.cut, [3], [1], (true, true), [3], [[3], []], [3]),
                (occ.fuse, [3], [1], (true, true), [1], [[], [1]], [1]),
                (occ.fragment, [3], [1], (true, true), [1, 2, 3], [[1, 2], [3, 1]], [1, 2, 3]),
                # a kept operand without a piece in the result stands for itself
                (occ.cut, [1], [2], (false, true), Int[], [[1], []], [1]),
                (occ.cut, [1], [4], (true, false), [1], [[1], [4]], [1, 4]),
                # operands of a group overlap: no piece counts twice
                (occ.intersect, [2, 3], [1], (true, true), [4, 3], [[4, 3], [3], [4, 3]], [3, 4]),
                (occ.cut, [2, 3], [1], (true, true), [3], [[], [3], []], [3]),
                (occ.intersect, [3, 4], [1], (false, true), [5, 4], [[5], [4], [5, 4]], [3, 4, 5]),
                # an exact duplicate has the history of the other
                (occ.fragment, [3], [1, 2], (true, true), [1, 2, 3], [[1, 2], [3, 1], [3, 1]], [1, 2, 3])]
            foreach(tag -> occ.addBox(BOXES[tag]..., tag), sort([objects; tools]))
            out, map = op(volumes(objects), volumes(tools), -1, remove...)
            @testset "$(nameof(op)) $objects $tools $remove" begin
                @test Set(out) == Set(volumes(result)) && length(out) == length(result)
                @test map == volumes.(history)
                @test sort(last.(occ.getEntities(3))) == left
            end
            g.clear()
        end
    end
end

@testset "Booleans of a mirrored $name" for (name, volume, build) in [
        ("sphere", 4pi / 3, () -> occ.addSphere(.2, 0, 0, 1)),
        ("cylinder", 2pi, () -> occ.addCylinder(.2, 0, -1, 0, 0, 2, 1)),
        ("cone", 2pi / 3 * 1.56, () -> occ.addCone(.2, 0, -1, 0, 0, 2, 1, .4)),
        ("torus", 2pi^2 * .09, () -> occ.addTorus(.2, 0, 0, 1, .3))]
    session() do
        function mass(op)
            build(); occ.mirror([(3, 1)], 1, 0, 0, 0)
            occ.addBox(-3, -.3, -3, 6, 6, 6)
            result = sum(((dim, tag),) -> occ.getMass(dim, tag), first(op()))
            occ.synchronize()
            # every face of the result points outwards
            g.option.setNumber("Mesh.MeshSizeMax", .4); g.model.mesh.generate(2)
            tags, xyz, _ = g.model.mesh.getNodes()
            row = Dict(tag => i for (i, tag) in enumerate(tags))
            _, nodes = g.model.mesh.getElementsByType(2)
            point(k) = xyz[3row[nodes[k]]-2:3row[nodes[k]]]
            enclosed = sum(1:3:length(nodes)) do k
                a, b, c = point(k), point(k + 1), point(k + 2)
                (a[1] * (b[2] * c[3] - b[3] * c[2]) + a[2] * (b[3] * c[1] - b[1] * c[3]) +
                 a[3] * (b[1] * c[2] - b[2] * c[1])) / 6
            end
            g.clear()
            @test .8result < enclosed < 1.001result || result > 100 && isapprox(enclosed, result; rtol = 1e-2)
            return result
        end
        outside = mass(() -> occ.cut([(3, 1)], [(3, 2)]))
        inside = mass(() -> occ.intersect([(3, 1)], [(3, 2)]))
        rest = mass(() -> occ.cut([(3, 2)], [(3, 1)]))
        @test outside > 0 && inside > 0
        @test outside + inside ≈ volume rtol = 1e-6
        @test rest + inside ≈ 216 rtol = 1e-8
    end
end
end
