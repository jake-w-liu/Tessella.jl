# Booleans of spline curves and faces. Counts are Gmsh 4.15.2's, measures exact (its own
# are up to 0.2 % off for bodies converted to NURBS).
module OCCBooleanSplineTests
using Test, Tessella
const g = Tessella.gmsh
const occ = g.model.occ
const M = Tessella.Model

function session(f)
    g.initialize()
    try
        g.option.setNumber("General.Terminal", 0)
        f()
    finally
        g.finalize()
    end
end
counts() = [length(g.model.getEntities(d)) for d in 0:3]
masses(d) = [occ.getMass(d, t) for (_, t) in g.model.getEntities(d)]

# y = s x² + l over [a, b]
parabola(a, b, s=1.0, l=0.0) = (spl2d=([0.0, 0, 0, 1, 1, 1], 2,
    [(a, s * a^2 + l), ((a + b) / 2, s * a * b + l), (b, s * b^2 + l)]),)
meet(a, b; kw...) = [M._brep_pc_eval(b, t)[1] for t in M._brep_pc_curve_hits(a, b, M._brep_pc_grid(b, 0.0, 1.0), 1e-9; kw...)]

@testset "where two traces meet" begin
    whole = parabola(-1.0, 1.0)
    @test meet(parabola(-1.0, 0.3), parabola(0.1, 1.0)) ≈ [0.1, 0.3]      # a stretch by its ends
    @test meet(whole, parabola(0.1, 0.2)) ≈ meet(parabola(0.1, 0.2), whole) ≈ [0.1, 0.2]
    @test meet(parabola(-1.0, 0.1), parabola(0.1, 1.0)) ≈ [0.1]
    @test meet(whole, parabola(-1.0, 1.0, 2.0)) ≈ [0.0] atol = 1e-12      # they touch
    @test meet(whole, parabola(-1.0, 1.0, 2.0, -1e-6)) ≈ [-1e-3, 1e-3]
    @test isempty(meet(whole, parabola(-1.0, 1.0, 2.0, 1e-6)))
    @test meet(whole, parabola(4.5, 5.5, 0.0, 0.25); pu=5.0) ≈ [4.5, 5.5]   # one turn on
    wave(p...) = (spl2d=([0.0, 0, 0, 0, 1, 1, 1, 1], 3, collect(p)),)
    a = wave((0.0, 0.0), (0.3, 0.9), (0.7, -0.8), (1.0, 0.1))
    b = wave((0.1, 0.5), (0.4, -0.7), (0.6, 0.8), (0.9, -0.5))
    @test meet(a, b) ≈ [0.16942968, 0.50762286, 0.80619277] atol = 1e-8
    @test all(x -> M._brep_pc_project_res(a, x, 0.0, 1.0)[2] < 1e-14, M._brep_pc_eval(a, t) for t in 0:0.01:1)
end

@testset "the nearest point of a trace that folds" begin
    fold = (spl2d=([0.0, 0, 0, 0.02, 0.5, 1, 1, 1], 2, [(0.0, 0.0), (1.0, 0.02), (0.2, 0.0), (0.9, 0.3), (0.0, 0.31)]),)
    fine = [M._brep_pc_eval(fold, t) for t in 0:1e-4:1]
    for x in 0:0.1:1, y in -0.05:0.06:0.35
        @test M._brep_pc_project_res(fold, (x, y), 0.0, 1.0)[2] <= minimum(p -> hypot(p[1] - x, p[2] - y), fine) + 1e-12
    end
end

box(x...) = occ.addBox(x...)
cylinder(x...) = occ.addCylinder(x...)
@testset "$name of bodies converted to NURBS" for (name, op, a, b) in (
        ("a drilled hole", occ.cut, () -> box(0, 0, 0, 1, 1, 1), () -> cylinder(0.5, 0.5, -0.5, 0, 0, 2, 0.3)),
        ("a longer cylinder", occ.fuse, () -> cylinder(0, 0, 0, 0, 0, 1, 0.5), () -> cylinder(0, 0, 0.5, 0, 0, 1, 0.5)),
        ("a corner", occ.intersect, () -> box(0, 0, 0, 1, 1, 1), () -> occ.addSphere(1, 1, 1, 0.5)),
        ("flush boxes", occ.fragment, () -> box(0, 0, 0, 1, 1, 1), () -> box(0.5, 0.25, 0, 1, 0.5, 1)))
    results = map(((), (1,), (2,), (1, 2))) do converted
        session() do
            tags = (a(), b())
            foreach(k -> occ.convertToNURBS([(3, tags[k])]), converted)
            op([(3, tags[1])], [(3, tags[2])]); occ.synchronize()
            counts(), sort(masses(3)), sum(masses(2))
        end
    end
    for got in results[2:end]
        @test got[1] == results[1][1]
        @test got[2] ≈ results[1][2] rtol = 1e-9
        @test got[3] ≈ results[1][3] rtol = 1e-9
    end
end

# Two halves of a cylinder stand on two others: they share the circle between them, which
# each pair divides at places of its own (the bolts of as1-tu-203.stp).
@testset "half cylinders turned by $turn" for (turn, n) in ((0.0, [9, 18, 14, 4]), (π / 2, [11, 22, 16, 4]), (1.0, [11, 22, 16, 4]))
    session() do
        halves = Tuple{Int,Int}[]
        for (z, start) in ((0, 0.0), (1, turn)), k in 0:1
            t = occ.addCylinder(0, 0, z, 0, 0, 1, 1, -1, π); occ.rotate([(3, t)], 0, 0, 0, 0, 0, 1, start + k * π)
            push!(halves, (3, t))
        end
        occ.convertToNURBS(halves); occ.fragment(halves, Tuple{Int,Int}[]); occ.synchronize()
        @test counts() == n
        @test masses(3) ≈ fill(π / 2, 4) rtol = 1e-9
    end
end

# A profile, extruded and closed by two quarter turns about its chord. The faces go on
# smoothly in one another, and the two halves of the profile are one curve in space.
@testset "a wing with a round tip" begin
    session() do
        half = [(0.0, 0.0), (0.1, 0.08), (0.4, 0.1), (1.0, 0.02)]; z = 0.5
        p = [[occ.addPoint(x, -y, 0) for (x, y) in half[end:-1:2]]; [occ.addPoint(x, y, 0) for (x, y) in half]]
        rim = [(1, occ.addSpline(p)), (1, occ.addCircleArc(p[end], occ.addPoint(1, 0, 0), p[1]))]
        occ.extrude(rim, 0, 0, z)
        lines = [(1, occ.addLine(occ.addPoint(x, 0, 0), occ.addPoint(x, 0, z))) for x in (0, 1.02)]
        occ.fragment(lines, occ.getEntities(2)); occ.synchronize()
        @test counts() == [14, 12, 4, 0]
        top = g.model.getEntitiesInBoundingBox(-1e-6, -1e-6, z - 1e-6, 1.1, 1, z + 1e-6, 1)
        first_turn = occ.revolve(top, 0, 0, z, 1, 0, 0, π / 2)
        occ.revolve(first_turn[1:4:end], 0, 0, z, 1, 0, 0, π / 2)
        out, _ = occ.fragment(occ.getEntities(2), Tuple{Int,Int}[]); occ.synchronize()
        @test out == [(2, t) for t in 1:6] && counts() == [15, 17, 6, 0]
        @test sum(masses(1)) ≈ 6.43258045 atol = 1e-6
        @test sum(masses(2)) ≈ 1.0858398 atol = 1e-7                      # Gmsh: 1.0858104
        g.option.setNumber("Mesh.MeshSizeMax", 0.1); g.model.mesh.generate(2)
        @test length(g.model.mesh.getNodes()[1]) > 100
    end
end

# A cylinder that touches the sphere from inside: Viviani's curve crosses itself, and the
# faces are pinched there.
@testset "$name of a ball and a cylinder that touch inside" for (name, op, volume, n) in (
        ("common", occ.intersect, 2π / 3 - 8 / 9, [3, 10, 5, 1]), ("cut", occ.cut, 2π / 3 + 8 / 9, [3, 6, 2, 1]))
    session() do
        occ.addSphere(0, 0, 0, 1); occ.addCylinder(0.5, 0, -2, 0, 0, 4, 0.5)
        op([(3, 1)], [(3, 2)]); occ.synchronize()
        @test counts() == n
        @test only(masses(3)) ≈ volume rtol = 1e-8
        g.option.setNumber("Mesh.MeshSizeMax", 0.2); g.model.mesh.generate(3)
        @test minimum(g.model.mesh.getElementQualities(reduce(vcat, g.model.mesh.getElements(3)[2]), "minSICN")) > 0.05
    end
end
end
