module APIOCCThickOutwardTest
using Test
using Tessella: gmsh

# Thick solids with a positive offset. Masses, faces and boxes are those of Gmsh 4.15.2.
@testset "walls outside of a solid" begin
    gmsh.initialize()
    try
        occ=gmsh.model.occ
        for (size,offset,open,mass,faces,box) in (
                ((4,3,1),0.1,[6],2.743466,24,[-0.1,-0.1,-0.1,4.1,3.1,1.0]),
                ((2,2,2),0.2,[6],4.519410,24,[-0.2,-0.2,-0.2,2.2,2.2,2.0]),
                ((2,2,2),0.2,[6,1],3.522537,19,[0.0,-0.2,-0.2,2.2,2.2,2.0]),
                ((2,2,2),0.2,[6,5],3.451327,16,[-0.2,-0.2,0.0,2.2,2.2,2.0]),
                # Gmsh gives this solid the mass -13.587493.
                ((2,2,2),0.2,[],13.587493,32,[-0.2,-0.2,-0.2,2.2,2.2,2.2]))
            gmsh.model.add("thick")
            source=occ.addBox(0,0,0,size...)
            made=occ.addThickSolid(source,open,offset)
            @test made == [(3,2)]
            occ.synchronize()
            @test occ.getMass(3,2) ≈ mass atol=1e-6
            # The inner walls are the faces of the box, which stays.
            @test length(gmsh.model.getEntities(2)) == faces
            @test collect(gmsh.model.getBoundingBox(3,2)) ≈ box atol=1e-6
            @test occ.getMass(3,source) ≈ prod(size)
        end
        gmsh.model.add("mesh")
        source=occ.addBox(0,0,0,4,3,1)
        occ.addThickSolid(source,[6],0.1,9)
        occ.remove([(3,source)])
        occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMax",0.4)
        gmsh.model.mesh.generate(3)
        cells=gmsh.model.mesh.getElements(3,9)[2]
        @test sum(sum(gmsh.model.mesh.getElementQualities(tags,"volume")) for tags in cells) ≈ 2.7023 atol=5e-3
        cube=occ.addBox(9,0,0,2,2,2)
        occ.synchronize()
        sides=[tag for (_,tag) in gmsh.model.getBoundary([(3,cube)],false,false)][1:4]
        @test_throws ArgumentError occ.addThickSolid(cube,sides,0.2)
    finally
        gmsh.finalize()
    end
end

end
