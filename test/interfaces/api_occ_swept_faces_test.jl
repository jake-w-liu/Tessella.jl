module OCCSweptFaceTests
# A Curve extruded or revolved by the OpenCASCADE factory gives a face with
# OpenCASCADE's own type and parameters. The Points and meshes of other tools
# refer to those, so they are compared with Gmsh 4.15.2.
using Test, Tessella
const g = Tessella.gmsh
const occ = g.model.occ
const FULL = 2pi

spline(points...) = occ.addSpline([occ.addPoint(p...) for p in points])
extrude(curve, vector...) = occ.extrude([(1, curve)], vector...)
revolve(curve, angle) = occ.revolve([(1, curve)], 0, 0, 0, 0, 0, 1, angle)
arc(x, z, r, a, b; side = -1, start = [1, 0, 0]) =
    occ.addCircle(x, 0, z, r, -1, a, b, [0, side, 0], start)
wave() = spline((0, 0, 0), (.5, .4, 0), (1.1, .1, 0), (1.7, .5, 0))
vase() = spline((1, 0, 0), (1.3, 0, .5), (.8, 0, 1.1))

# type, parameter bounds (u0, u1, v0, v1), area
const CASES = [
    ("Unknown", (0, 2.032243, -1.3, 0), 2.870527, () -> extrude(wave(), 0, 0, 1.3)),
    ("Unknown", (0, 2.032243, -1.374773, 0), 2.950589, () -> extrude(wave(), .4, -.2, 1.3)),
    ("Unknown", (.4, 2.5, -.8, 0), nothing,
        () -> extrude(occ.addEllipse(0, 0, 0, 1.3, .7, -1, .4, 2.5), 0, 0, .8)),
    ("Unknown", (0, FULL, -.9433981, 0), nothing, () -> extrude(occ.addCircle(0, 0, 0, 1), .5, 0, .8)),
    ("Surface of Revolution", (0, 2.2, 0, 1.36412), nothing, () -> revolve(vase(), 2.2)),
    ("Surface of Revolution", (0, FULL, 0, sqrt(2)), nothing,
        () -> revolve(occ.addLine(occ.addPoint(1, -.5, 0), occ.addPoint(1, .5, 1)), FULL)),
    ("Torus", (0, 1.9, FULL - 1, FULL + 1), 1.9 * .5 * (4 + sin(1)), () -> revolve(arc(2, 0, .5, -1, 1), 1.9)),
    ("Torus", (0, 1.9, .4, 2.5), 4.089301, () -> revolve(arc(2, 0, .5, .4, 2.5; side = 1), 1.9)),
    ("Torus", (0, 1.9, 4.326991, 6.426991), 4.498231,
        () -> revolve(arc(2, 0, .5, .4, 2.5; side = 1, start = [-1, 0, 1]), 1.9)),
    ("Sphere", (0, 1.9, -1, 1), 1.9 * .81 * 2sin(1), () -> revolve(arc(0, .3, .9, -1, 1), 1.9)),
    ("Sphere", (0, FULL, -pi / 2, 1), FULL * .81 * (1 + sin(1)), () -> revolve(arc(0, .3, .9, -pi / 2, 1), FULL)),
]

@testset "OpenCASCADE's parameters of swept faces" begin
    g.initialize()
    try
        g.option.setNumber("General.Terminal", 0)
        for (index, (type, bounds, area, build)) in enumerate(CASES)
            g.clear(); build(); occ.synchronize()
            face = last(only(g.model.getEntities(2)))
            @testset "case $index: $type" begin
                @test g.model.getType(2, face) == type
                low, high = g.model.getParametrizationBounds(2, face)
                @test collect(bounds) ≈ [low[1], high[1], low[2], high[2]] rtol = 1e-6 atol = 1e-6
                area === nothing || @test occ.getMass(2, face) ≈ area rtol = 1e-6
                # OpenCASCADE finds this box from samples of the face
                box = collect(g.model.getBoundingBox(2, face))
                grid = [(low[1] + a * (high[1] - low[1]), low[2] + b * (high[2] - low[2]))
                        for a in 0:1/64:1, b in 0:1/64:1]
                points = reshape(g.model.getValue(2, face, collect(Iterators.flatten(grid))), 3, :)
                inner = [vec(minimum(points; dims = 2)); vec(maximum(points; dims = 2))]
                @test maximum(abs, box .- inner) < 1e-2
                # both Curves' parameters and the normal agree with the face
                for (_, curve) in g.model.getBoundary([(2, face)], false, false)
                    from, to = g.model.getParametrizationBounds(1, curve)
                    middle = (from .+ to) ./ 2
                    uv = g.model.reparametrizeOnSurface(1, curve, middle, face)
                    @test g.model.getValue(2, face, uv) ≈ g.model.getValue(1, curve, middle) atol = 1e-9
                end
                uv = collect((low .+ high) ./ 2)
                d = g.model.getDerivative(2, face, uv)
                cross = [d[2] * d[6] - d[3] * d[5], d[3] * d[4] - d[1] * d[6], d[1] * d[5] - d[2] * d[4]]
                @test abs(sum(cross .* g.model.getNormal(face, uv))) ≈ sqrt(sum(abs2, cross))
            end
        end
    finally
        g.finalize()
    end
end
end
