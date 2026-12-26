module APIMergeNamesTest
using Test
using Tessella: gmsh

# As in Gmsh 4.15.2, the first file merged into a model without a name names it.
@testset "the name of a model after merge" begin
    mktempdir() do folder
        file(extension)=joinpath(folder,"part.$extension")
        gmsh.initialize()
        try
            gmsh.model.add("box")
            gmsh.model.occ.addBox(0,0,0,1,1,1)
            gmsh.model.occ.synchronize()
            gmsh.model.mesh.generate(1)
            foreach(extension->gmsh.write(file(extension)),("msh","brep"))
        finally
            gmsh.finalize()
        end
        write(file("geo"),"Point(1) = {0,0,0};\n")
        write(file("pos"),"View \"v\" { SP(0,0,0){1}; };\n")
        for extension in ("msh","brep","geo","pos")
            gmsh.initialize()
            try
                gmsh.merge(file(extension))
                @test gmsh.model.getCurrent() == "part"
                @test gmsh.model.list() == ["part"]
                @test gmsh.model.getFileName() == file(extension)
                gmsh.model.add("other")
                gmsh.merge(file(extension))
                @test gmsh.model.getCurrent() == "other"
                @test gmsh.model.getFileName() == ""
            finally
                gmsh.finalize()
            end
        end
        # A script can still name the model itself.
        write(file("geo"),"SetName \"own\";\n")
        gmsh.initialize()
        try
            gmsh.merge(file("geo"))
            @test gmsh.model.getCurrent() == "own"
        finally
            gmsh.finalize()
        end
    end
end

end
