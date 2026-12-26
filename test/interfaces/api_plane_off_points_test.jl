module APIPlaneOffPointsTest
using Test
using Tessella: gmsh

# Gmsh 4.15.2 meshes a Plane Surface whose corners are not on one plane on its mean
# plane: area 1.0815 with 84 triangles for the lifted corner below, and a volume of
# 0.91248 for the solid on it.
function lifted!(height)
    geo=gmsh.model.geo
    corners=[geo.addPoint(x,y,z,0.2) for (x,y,z) in ((0,0,0),(1,0,0),(1,1,height),(0,1,0))]
    sides=[geo.addLine(corners[i],corners[mod1(i+1,4)]) for i in 1:4]
    return sides,geo.addPlaneSurface([geo.addCurveLoop(sides)])
end
measure(dim,tag=-1)=sum(sum(gmsh.model.mesh.getElementQualities(tags,"volume"))
    for tags in gmsh.model.mesh.getElements(dim,tag)[2])

@testset "a Plane Surface with a corner off the plane" begin
    gmsh.initialize()
    try
        for height in (1e-9,1e-4,0.2)
            gmsh.model.add("lifted")
            _,face=lifted!(height)
            gmsh.model.geo.synchronize()
            gmsh.model.mesh.generate(2)
            normal=gmsh.model.getNormal(face,[0.0,0.0])
            @test normal ≈ [0,-height,1]/hypot(height,1) atol=1e-6
            @test measure(2,face) ≈ 1+0.4*height rtol=0.02
            # The nodes inside are on the mean plane, those of the sides are on the sides.
            origin=gmsh.model.getValue(2,face,[0.0,0.0])
            _,places,_=gmsh.model.mesh.getNodes(2,face)
            @test !isempty(places)
            @test all(abs(sum(normal.*(places[i:i+2]-origin)))<1e-12 for i in 1:3:length(places))
            @test gmsh.model.mesh.getNodes(0,3)[2] ≈ [1,1,height]
        end
        gmsh.model.add("solid")
        geo=gmsh.model.geo
        low,face=lifted!(0.2)
        top=[geo.addPoint(x,y,1,0.2) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        high=[geo.addLine(top[i],top[mod1(i+1,4)]) for i in 1:4]
        up=[geo.addLine(i,top[i]) for i in 1:4]
        faces=[geo.addPlaneSurface([geo.addCurveLoop([low[i],up[mod1(i+1,4)],-high[i],-up[i]])]) for i in 1:4]
        lid=geo.addPlaneSurface([geo.addCurveLoop(high)])
        geo.addVolume([geo.addSurfaceLoop([face;lid;faces])])
        geo.synchronize()
        gmsh.model.mesh.generate(3)
        @test measure(3) ≈ 0.91248 rtol=2e-3
        gmsh.model.mesh.setOrder(2)
        @test Int.(gmsh.model.mesh.getElementTypes(3)) == [11]
    finally
        gmsh.finalize()
    end
end

end
