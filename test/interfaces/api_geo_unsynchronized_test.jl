module APIGeoUnsynchronizedTest
using Test
using Tessella: gmsh

# As in Gmsh 4.15.2, the entities of an extrusion, a copy or a layer are listed after the
# next synchronize only. A second call on all listed surfaces does not take the first's.
@testset "built-in entities before synchronize" begin
    counts()=[length(gmsh.model.getEntities(dim)) for dim in 0:3]
    function square!()
        geo=gmsh.model.geo
        points=[geo.addPoint(x,y,0) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        return geo.addPlaneSurface([geo.addCurveLoop([geo.addLine(points[i],points[mod1(i+1,4)]) for i in 1:4])])
    end
    gmsh.initialize()
    try
        geo=gmsh.model.geo
        gmsh.model.add("extrude")
        face=square!()
        geo.synchronize()
        geo.extrude([(2,face)],0,0,1)
        @test counts() == [4,4,1,0]
        @test isempty(gmsh.model.getEntitiesInBoundingBox(-1,-1,0.5,2,2,2))
        @test length(geo.extrude(gmsh.model.getEntities(2),0,0,-1)) == 6
        @test counts() == [4,4,1,0]
        geo.synchronize()
        @test counts() == [12,20,11,2]
        gmsh.model.add("first")
        geo.extrude([(2,square!())],0,0,1)
        @test counts() == [0,0,0,0]
        gmsh.model.addDiscreteEntity(0,40)
        @test gmsh.model.getEntities(0) == [(0,40)]
        geo.synchronize()
        @test counts() == [9,12,6,1]
        gmsh.model.add("copy")
        face=square!()
        geo.synchronize()
        geo.translate(geo.copy([(2,face)]),2,0,0)
        @test counts() == [4,4,1,0]
        geo.synchronize()
        @test counts() == [8,8,2,0]
    finally
        gmsh.finalize()
    end
end

end
