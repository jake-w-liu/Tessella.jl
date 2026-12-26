module APIOCCCurveTypesTest
using Test
using Tessella: gmsh

# The curves in which faces meet, by Gmsh 4.15.2's names.
@testset "types of intersection curves" begin
    gmsh.initialize()
    try
        occ=gmsh.model.occ
        types()=sort([gmsh.model.getType(1,tag) for (_,tag) in gmsh.model.getEntities(1)])
        function check(make,expected)
            gmsh.model.add("types")
            make()
            occ.synchronize()
            @test types() == sort(reduce(vcat,fill(name,count) for (name,count) in expected))
        end
        check(["BSpline"=>2,"Circle"=>4,"Line"=>3]) do
            occ.fuse([(3,occ.addCylinder(-1,0,0,2,0,0,0.5))],[(3,occ.addCylinder(0,-1,0,0,2,0,0.3))])
        end
        check(["BSpline"=>4,"Circle"=>4]) do
            occ.intersect([(3,occ.addTorus(0,0,0,1,0.3))],[(3,occ.addBox(0.8,-2,-1,3,4,3))])
        end
        check(["Hyperbola"=>2,"Circle"=>2,"Line"=>2]) do
            occ.intersect([(3,occ.addCone(0,0,0,0,0,1,1,0.2))],[(3,occ.addBox(0.3,-2,-1,3,4,3))])
        end
    finally
        gmsh.finalize()
    end
end

end
