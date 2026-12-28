module APISubdivisionAlgorithmTest
# Mesh.SubdivisionAlgorithm 1 / 2 after generate and in refine(), against
# Gmsh 4.15.2 (gmsh.open, option.setNumber, mesh.generate / mesh.refine):
# node counts and element counts by type.
using Test, Tessella

const _A=Tessella.API
const _SQUARE="""Point(1)={0,0,0,0.5};Point(2)={1,0,0,0.5};Point(3)={1,1,0,0.5};Point(4)={0,1,0,0.5};
Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
"""
const _GRID=_SQUARE*"Transfinite Curve{:}=3;Transfinite Surface{1};Recombine Surface{1};\n"

function _counts()
    out=Dict{Int,Int}()
    for dim in 0:3
        types,tags,_=_A.mesh.get_elements(dim)
        for (type,cells) in zip(types,tags)
            out[Int(type)]=get(out,Int(type),0)+length(cells)
        end
    end
    return length(_A.mesh.get_nodes()[1]),out
end

function _run(source,dim,algorithm;refine=false)
    _A.initialize()
    try
        mktempdir() do directory
            path=joinpath(directory,"case.geo")
            write(path,source)
            _A.open_geo!(path;mesh_dim=0)
            refine || _A.option("Mesh.SubdivisionAlgorithm",algorithm)
            _A.mesh.generate(dim)
            if refine
                _A.option("Mesh.SubdivisionAlgorithm",algorithm)
                _A.mesh.refine()
            end
            @test validate(_A.mesh.get()).ok
            return _counts()
        end
    finally
        _A.finalize()
    end
end

@testset "Hex subdivision detects a bad corner despite positive volume" begin
    gm=Tessella.gmsh
    for z in (1.0,0.0,-0.125)
        gm.initialize()
        try
            gm.option.setNumber("General.Terminal",0)
            gm.model.add("warped")
            gm.model.addDiscreteEntity(3,1)
            # The corner over (1,1) drops through the bottom face.
            xyz=[0.,0,0, 1,0,0, 1,1,0, 0,1,0, 0,0,1, 1,0,1, 1,1,z, 0,1,1]
            gm.model.mesh.addNodes(3,1,1:8,xyz)
            gm.model.mesh.addElementsByType(1,5,[1],1:8)
            gm.option.setNumber("Mesh.SubdivisionAlgorithm",2)
            gm.logger.start()
            gm.model.mesh.refine()
            warnings=filter(m->occursin("nonpositive corner Jacobian",m),gm.logger.get())
            gm.logger.stop()
            @test length(warnings)==(z>0 ? 0 : 1)
            elements=only(gm.model.mesh.getElements(3)[2])
            @test length(elements)==8
            @test all(>(0),gm.model.mesh.getElementQualities(elements,"volume"))
            # Both children along the collapsed or reversed vertical edge
            # fail, although each still has positive integrated volume.
            @test count(<=(0),gm.model.mesh.getElementQualities(elements,"minDetJac"))==(z>0 ? 0 : 2)
            z<=0 && @test occursin("2 hexahedra",only(warnings))
        finally
            gm.finalize()
        end
    end
end

@testset "Mesh.SubdivisionAlgorithm as in Gmsh" begin
    # Triangles into three quadrangles after generate(2).
    @test _run(_SQUARE,2,1)==(51,Dict(1=>16,3=>42,15=>4))
    # Algorithm 1 leaves a volume mesh alone, 2 a surface mesh.
    @test _run(_GRID*"Extrude{0,0,1}{Surface{1};Layers{2};Recombine;}\n",3,1)==
        (27,Dict(1=>24,3=>24,5=>8,15=>8))
    @test _run(_SQUARE,2,2)==(12,Dict(1=>8,2=>14,15=>4))
    # refine() splits by the option too, here into quadrangles.
    @test _run(_SQUARE,2,2;refine=true)==(51,Dict(1=>16,3=>42,15=>4))
    # Prisms into six hexahedra, the lateral quadrangles into four.
    @test _run(_SQUARE*"Extrude{0,0,1}{Surface{1};Layers{2};}\n",3,2)==
        (467,Dict(1=>48,3=>180,5=>336,15=>8))
    # Hexahedra into eight.
    @test _run(_GRID*"Extrude{0,0,1}{Surface{1};Layers{2};Recombine;}\n",3,2)==
        (125,Dict(1=>48,3=>96,5=>64,15=>8))
    # Gmsh decides by the mesh status, not the requested dimension:
    # generate(3) on a model without volumes splits under algorithm 1 and
    # leaves the triangles under algorithm 2.
    @test _run(_SQUARE,3,1)==(51,Dict(1=>16,3=>42,15=>4))
    @test _run(_SQUARE,3,2)==(12,Dict(1=>8,2=>14,15=>4))
    # Algorithm 3 is BarycentricRefineMesh: every simplex of the model
    # dimension splits at its barycenter (it used to be ignored after
    # generate and to fall back to the red refinement in refine()).
    @test _run(_SQUARE,2,3)==(26,Dict(1=>8,2=>42,15=>4))
    @test _run(_SQUARE,3,3)==(26,Dict(1=>8,2=>42,15=>4))
    @test _run(_SQUARE,2,3;refine=true)==(26,Dict(1=>8,2=>42,15=>4))
    box="SetFactory(\"OpenCASCADE\");Box(1)={0,0,0,1,1,1};Mesh.MeshSizeMax=0.6;\n"
    @test _run(box,3,3)==(1464,Dict(1=>72,2=>540,4=>4500,15=>8))
    @test _run(box,3,3;refine=true)==(1464,Dict(1=>72,2=>540,4=>4500,15=>8))
    # At order 2 GenerateMesh splits the linear mesh and then raises the
    # order (Gmsh: 93 nodes, 8 P2 lines, 42 P2 triangles). refine() on a P2
    # mesh would leave Gmsh with linear children beside P2 lines and 17
    # unconnected nodes; the session refuses it instead of returning the
    # mesh unchanged.
    @test _run(_SQUARE*"Mesh.ElementOrder=2;\n",2,3)==(93,Dict(8=>8,9=>42,15=>4))
    @test_throws ArgumentError _run(_SQUARE*"Mesh.ElementOrder=2;\n",2,3;refine=true)
    # After a synchronize with new geometry only the entity records hold the mesh;
    # refine() under algorithm 3 used the red refinement there (Gmsh: the
    # 42 barycentric triangles split again into 126).
    let gm=Tessella.gmsh
        _A.initialize()
        try
            gm.option.setNumber("General.Terminal",0)
            geo=gm.model.geo
            p=[geo.addPoint(x,y,0,0.5) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
            geo.addPlaneSurface([geo.addCurveLoop([geo.addLine(p[i],p[mod1(i+1,4)]) for i in 1:4])])
            geo.synchronize()
            gm.option.setNumber("Mesh.SubdivisionAlgorithm",3)
            gm.model.mesh.generate(2)
            @test _counts()==(26,Dict(1=>8,2=>42,15=>4))
            geo.addPoint(9,9,0); geo.synchronize()
            @test _A.LAST_MESH[]===nothing
            gm.model.mesh.refine()
            @test validate(_A.mesh.get()).ok
            @test _counts()==(68,Dict(1=>8,2=>126,15=>4))
        finally
            _A.finalize()
        end
    end
end

end
