module APIPartitionViewRegressionsTest
# Partitions, files, discrete surfaces and views that once differed from Gmsh.
# The expected values are those of Gmsh 4.15.2 unless a comment says otherwise.
using Test, Tessella

const g=Tessella.gmsh

function session(f)
    g.initialize()
    g.option.setNumber("General.Terminal",0)
    try
        return f()
    finally
        g.finalize()
    end
end

elements(entity)=[Int.(tags) for tags in g.model.mesh.getElements(entity...)[2]]

@testset "a hexahedron with two tetrahedra on one face" begin
    # Each tetrahedron has half of the hexahedron's face, so it has three of
    # its nodes, and two quadrangle-faced elements would need four.
    function parts(count,topology)
        mesh=g.model.mesh
        g.model.addDiscreteEntity(3,1)
        mesh.addNodes(3,1,1:10,Float64[0,0,0, 1,0,0, 1,1,0, 0,1,0, 0,0,1,
            1,0,1, 1,1,1, 0,1,1, .6,.3,2, .3,.6,2])
        mesh.addElementsByType(1,4,[1,2],[5,6,7,9,5,7,8,10])
        mesh.addElementsByType(1,5,[3],1:8)
        g.option.setNumber("Mesh.PartitionCreateTopology",topology)
        mesh.partition(count)
        return [(tag,elements((3,tag))) for (_,tag) in g.model.getEntities(3)]
    end
    empty=Vector{Int}[]
    whole=[(1,empty),(2,[[1,2],[3]])]
    apart=[(1,empty),(2,[[1]]),(3,[[2]]),(4,[[3]])]
    @test session(()->parts(1,0))==whole
    # Gmsh does not come back from this one.
    @test session(()->parts(1,1))==whole
    @test session(()->parts(2,0))==[(1,empty),(2,[[1,2]]),(3,[[3]])]
    @test session(()->parts(2,1))==[(1,empty),(3,[[3]]),(4,[[1]]),(5,[[2]])]
    @test session(()->parts(3,0))==apart
    @test session(()->parts(3,1))==apart
end

end
