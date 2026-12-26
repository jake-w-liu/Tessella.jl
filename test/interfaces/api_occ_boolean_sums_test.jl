module APIOCCBooleanSumsTest
using Test
using Tessella: gmsh
const occ = gmsh.model.occ

# Bodies in general position, some converted to NURBS, some with spline walls.
closed(points, h) = (c = occ.addSpline([points; points[1]]); solid(occ.extrude([(2, face([c]))], 0, 0, h)))
face(curves) = occ.addPlaneSurface([occ.addCurveLoop(curves)])
solid(out) = only(t for (d, t) in out if d == 3)
prism(points, h) = closed([occ.addPoint(x, y, -h / 2) for (x, y) in points], h)
function turned(r, z)
    p = [occ.addPoint(x, 0, y - 0.5) for (x, y) in zip(r, z)]
    a, b = occ.addPoint(0, 0, z[1] - 0.5), occ.addPoint(0, 0, z[end] - 0.5)
    curves = [occ.addLine(a, p[1]), occ.addSpline(p), occ.addLine(p[end], b), occ.addLine(b, a)]
    return solid(occ.revolve([(2, face(curves))], 0, 0, 0, 0, 0, 1, 2pi))
end
nurbs(t) = (occ.convertToNURBS([(3, t)]); t)
placed(t, (shift, axis, angle)) = (occ.rotate([(3, t)], 0, 0, 0, axis..., angle); occ.translate([(3, t)], shift...); t)

const CONE = () -> placed(nurbs(occ.addCone(0, 0, -0.469, 0, 0, 0.931, 0.538, 0.158)), ((-0.283, -0.078, -0.471), (-0.557, -0.124, -0.008), 0.699))
const BOX = () -> placed(occ.addBox(-0.523, -0.569, -0.592, 0.9, 1.18, 0.905), ((-0.084, 0.416, 0.422), (-0.8, 0.259, 0.447), 0.889))
const CORNER = () -> placed(occ.addBox(-0.403, -0.54, -0.447, 1.163, 0.667, 0.987), ((0.213, 0.187, -0.056), (-0.658, -0.707, 0.984), 1.311))
const ROD = () -> placed(nurbs(occ.addCylinder(0, 0, -0.642, 0, 0, 1.315, 0.589)), ((0.163, -0.07, 0.342), (0.505, 0.277, -0.77), 0.662))
const VASE = () -> placed(turned((0.297, 0.599, 0.352, 0.533), (0, 0.34, 0.693, 1)), ((-0.408, 0.044, 0.001), (-0.743, 0.696, 0.414), 1.181))
const STAR = () -> placed(prism([(0.394, 0.0), (0.1891, 0.582), (-0.3115, 0.2263), (-0.449, -0.3262), (0.2206, -0.6791)], 0.664), ((-0.062, -0.433, 0.092), (0.732, -0.261, -0.808), 0.317))
const WHEEL = () -> placed(prism([(0.449, 0.0), (0.4152, 0.5207), (-0.1451, 0.6357), (-0.4586, 0.2208), (-0.418, -0.2013), (-0.1478, -0.6474), (0.2388, -0.2994)], 0.996), ((0.367, -0.079, -0.14), (-0.317, -0.48, -0.263), 2.133))
const RING = () -> placed(occ.addTorus(0, 0, 0, 0.514, 0.202), ((-0.086, -0.374, 0.051), (0.282, -0.53, -0.802), 2.165))

volume() = sum(occ.getMass(3, t) for (_, t) in occ.getEntities(3); init=0.0)
function session(f)
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    try f() finally gmsh.finalize() end
end
counts() = (occ.synchronize(); [length(gmsh.model.getEntities(d)) for d in 0:3])

# Fuse and common have the volumes of both bodies together, cut and common that of the
# first. The entities of the fuse are those of Gmsh 4.15.2.
@testset "volumes of a pair add up: $name" for (name, a, b, fused) in (("turned cone, box", CONE, BOX, nothing),
        ("a wall over the seam", CORNER, ROD, [18, 27, 11, 1]), ("spline walls", VASE, STAR, nothing))
    session() do
        result = map((occ.fuse, occ.intersect, occ.cut)) do operation
            gmsh.clear(); x, y = a(), b(); vx, vy = occ.getMass(3, x), occ.getMass(3, y)
            operation([(3, x)], [(3, y)])
            operation === occ.fuse && fused !== nothing && @test counts() == fused
            (volume(), vx, vy)
        end
        (fuse, vx, vy), (common, _, _), (cut, _, _) = result
        @test fuse + common ≈ vx + vy rtol = 1e-9
        @test cut + common ≈ vx rtol = 1e-9
    end
end

@testset "a moved converted body keeps its flat faces" begin
    session() do
        x, y = CONE(), BOX(); vx = occ.getMass(3, x)
        _, images = occ.fragment([(3, x)], [(3, y)])
        @test counts() == [11, 17, 11, 3]
        @test sum(occ.getMass(3, t) for (_, t) in images[1]) ≈ vx rtol = 1e-9
    end
end

# Two faces of this body share an edge of cells that lies on no Curve.
@testset "an edge that two faces share away from their curves" begin
    session() do
        occ.fragment([(3, WHEEL())], [(3, RING())]); occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMax", 0.2)
        gmsh.model.mesh.generate(3)
        @test all(t -> !isempty(gmsh.model.mesh.getElements(3, t)[1]), last.(gmsh.model.getEntities(3)))
        gmsh.model.mesh.setOrder(2)
        @test gmsh.model.mesh.getElementTypes(3) == [11]
    end
end
end
