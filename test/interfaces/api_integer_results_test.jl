module APIIntegerResultsTest
using Test
using Tessella: gmsh

# Gmsh's Julia interface returns all tags as `Int32`.
@testset "tags are Int32" begin
    gmsh.initialize()
    try
        geo,occ,model=gmsh.model.geo,gmsh.model.occ,gmsh.model
        points=[geo.addPoint(x,y,0) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        lines=[geo.addLine(points[i],points[mod1(i+1,4)]) for i in 1:4]
        path=geo.addPolyline(points[1:3])
        loops=geo.addCurveLoops(lines)
        @test loops isa Vector{Int32}
        geo.addPlaneSurface(loops)
        @test geo.splitCurve(path,points[2:2]) isa Vector{Int32}
        geo.synchronize()
        @test model.getAdjacencies(1,1) isa Tuple{Vector{Int32},Vector{Int32}}
        integers,reals=model.getEntityProperties(2,1)
        @test integers isa Vector{Int32} && reals isa Vector{Float64}
        @test model.getPartitions(2,1) isa Vector{Int32}
        model.addPhysicalGroup(2,[1],7)
        @test model.getPhysicalGroupsForEntity(2,1) == Int32[7]
        @test model.getPhysicalGroupsForEntity(2,1) isa Vector{Int32}
        box=occ.addBox(0,0,0,1,1,1)
        for (tags,members) in (occ.getCurveLoops(occ.getEntities(2)[1][2]),occ.getSurfaceLoops(box))
            @test tags isa Vector{Int32}
            @test members isa Vector{Vector{Int32}}
        end
    finally
        gmsh.finalize()
    end
end

end
