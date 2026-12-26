module APISharedCellsRefineTest
using Test
using Tessella: gmsh

# Two Surfaces with the same cells. As in Gmsh 4.15.2, all nodes then belong to the
# Surface with the lower tag, whichever was made first.
@testset "refining cells that two surfaces share" begin
    for (type,cells) in ((2,[1,2,3,1,3,4]),(3,[1,2,3,4])),surfaces in ((1,2),(5,2))
        gmsh.initialize()
        try
            gmsh.model.add("shared")
            count=length(cells)÷(type+1)
            foreach(tag->gmsh.model.addDiscreteEntity(2,tag),surfaces)
            gmsh.model.mesh.addNodes(2,first(surfaces),1:4,[0,0,0,1,0,0,1,1,0,0,1,0])
            for (i,tag) in enumerate(surfaces)
                gmsh.model.mesh.addElementsByType(tag,type,(i-1)*count+1:i*count,cells)
            end
            gmsh.model.mesh.refine()
            nodes(tag)=length(gmsh.model.mesh.getNodes(2,tag)[1])
            low,high=minmax(surfaces...)
            @test nodes(low) == 9
            @test nodes(high) == 0
            for tag in surfaces
                @test length.(gmsh.model.mesh.getElements(2,tag)[2]) == [4count]
            end
        finally
            gmsh.finalize()
        end
    end
end

end
