module APINegativeLayersTest
using Test
using Tessella: API, gmsh

measure(dim)=sum(sum(gmsh.model.mesh.getElementQualities(tags,"volume"))
    for tags in gmsh.model.mesh.getElements(dim)[2])

# Layers on the other side of a face have negative heights. The cells are those of
# Gmsh 4.15.2.
@testset "layers of negative thickness" begin
    for (heights,layers,recombine,cells) in (([-0.2],[2],true,324),([-0.01,-0.05,-0.2],[1,1,1],false,1458))
        gmsh.initialize()
        try
            gmsh.model.add("plate")
            geo=gmsh.model.geo
            points=[geo.addPoint(x,y,0) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
            face=geo.addPlaneSurface([geo.addCurveLoop([geo.addLine(points[i],points[mod1(i+1,4)]) for i in 1:4])])
            top=first(geo.extrudeBoundaryLayer([(2,face)],layers,heights,recombine))
            geo.synchronize()
            gmsh.option.setNumber("Mesh.MeshSizeMax",0.5)
            gmsh.model.mesh.generate(3)
            @test length(gmsh.model.mesh.getElements(3)[2][1]) == cells
            @test measure(3) ≈ 0.2
            @test collect(gmsh.model.getBoundingBox(top...)) ≈ [0,0,-0.2,1,1,-0.2] atol=1e-12
        finally
            gmsh.finalize()
        end
    end
end

# Three facets meet in the point at distance one from each. More need not, and then the
# layer follows their mean normal.
@testset "the direction of a layer over a corner" begin
    walls=[(0.6,0.0,0.8),(-0.6,0.0,0.8),(0.0,0.28,0.96),(0.0,-0.28,0.96)]
    @test all(API._blv_direction(walls[1:3],(),nothing,"test").≈(0.0,-0.2/0.28,1.25))
    @test all(isapprox.(API._blv_direction(walls,(),nothing,"test"),(0.0,0.0,1/0.88);atol=1e-12))
end

end
