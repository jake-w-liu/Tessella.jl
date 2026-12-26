module APIMergeEntityTagsTest
using Test
using Tessella: gmsh

tags(dim)=Int[tag for (_,tag) in gmsh.model.getEntities(dim)]

# The entities of files that name none get tags after those of the model, by the rules
# of Gmsh 4.15.2 for each format.
@testset "entities of merged mesh files" begin
    mktempdir() do folder
        file(extension)=joinpath(folder,"box.$extension")
        for (extension,points,curves,surfaces) in (("wrl",Int[],21:32,33:38),
                ("vtk",1:8,10:10,6:6),("ply2",Int[],Int[],21:21),("off",Int[],Int[],6:6),
                ("obj",Int[],Int[],6:6),("stl",Int[],Int[],6:6))
            gmsh.initialize()
            try
                gmsh.model.add("box")
                gmsh.model.occ.addBox(0,0,0,1,1,1)
                gmsh.model.occ.synchronize()
                gmsh.model.mesh.generate(2)
                gmsh.write(file(extension))
                gmsh.model.add("other")
                foreach(entity->gmsh.model.addDiscreteEntity(entity...),((2,1),(2,5),(1,9),(3,20)))
                gmsh.merge(file(extension))
                @test tags(0) == points
                @test tags(1) == [9;curves]
                @test tags(2) == [1;5;surfaces]
            finally
                gmsh.finalize()
            end
        end
        # The faces of a VRML 1.0 file share its nodes.
        write(file("wrl"),"""
            #VRML V1.0 ascii
            Coordinate3 { point [
            0 0 0, 1 0 0, 1 1 0, 0 1 0, 1 0 1, 1 1 1 ] }
            DEF Low IndexedFaceSet { coordIndex [
            0, 1, 2, 3, -1 ] }
            DEF Side IndexedFaceSet { coordIndex [
            1, 4, 5, -1, 1, 5, 2, -1 ] }
            """)
        gmsh.initialize()
        try
            gmsh.open(file("wrl"))
            @test tags(2) == [1,2]
            @test sort(Int.(gmsh.model.mesh.getNodes()[1])) == 1:6
            @test Int.(gmsh.model.mesh.getElements(2,2)[3][1]) == [2,5,6,2,6,3]
        finally
            gmsh.finalize()
        end
    end
end

end
