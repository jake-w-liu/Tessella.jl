module CLINativeImportDispatchChecks
using Test,Tessella
const A=Tessella.API
const C=Tessella.CLI
const E=Tessella.Elements

function check_solid(path,npoints,ntriangles,volume)
    shell=import_step(path;fill=false)
    @test Tessella.validate(shell).ok
    @test size(shell.coords,2)==npoints
    @test size(shell.tris,2)==ntriangles
    point(i)=Tuple(shell.coords[:,i])
    origin=point(1)
    enclosed=sum(Tessella.tet_signed_volume(origin,point(a),point(b),point(c))
                 for (a,b,c) in eachcol(shell.tris))
    @test enclosed≈volume rtol=1e-10
    return shell
end

@testset "STEP geometry output from CLI, GEO and API" begin
    mktempdir() do directory
        source=joinpath(directory,"source.geo")
        dest=joinpath(directory,"unit.step")
        box="SetFactory(\"OpenCASCADE\");\nBox(1) = {0,0,0,1,1,1};\n"
        write(source,box)
        @test C.main([source,"-0","-o",dest])==dest
        check_solid(dest,8,12,1.0)
        records=values(Tessella.BRep.parse_step_entities(read(dest,String)))
        @test count(e->e.kind=="CARTESIAN_POINT",records)==8
        @test count(e->e.kind=="POLY_LOOP",records)==6
        @test count(e->e.kind=="FACETED_BREP",records)==1
        stp=joinpath(directory,"source.stp")
        @test C.main(["-0",source,"-format","stp"])==stp
        check_solid(stp,8,12,1.0)
        write(source,box*"Save \"saved.STP\";\n")
        @test isempty(execute_geo(source;mesh_dim=0).errors)
        check_solid(joinpath(directory,"saved.STP"),8,12,1.0)

        A.initialize()
        try
            occ=A.model.occ
            fixture=joinpath(@__DIR__,"..","fixtures","brep_occ_planar_through_hole.step")
            occ.import_shapes(fixture)
            occ.synchronize()
            @test A.write(dest)===nothing
            check_solid(dest,16,32,0.75)
            saved=read(dest)
            occ.add_sphere(5,0,0,0.4)
            @test_throws ArgumentError A.write(dest)
            @test read(dest)==saved
            occ.synchronize()
            @test_throws ArgumentError A.write(dest)
            @test read(dest)==saved
        finally
            A.finalize()
        end

        for (offset,side) in ((1.0e9,2.0),(0.0,1.0e-4))
            A.initialize()
            try
                occ=A.model.occ
                occ.add_box(offset,offset,offset,side,side,side)
                occ.synchronize()
                A.option("Mesh.ScalingFactor",10)
                A.write(dest)
                shell=check_solid(dest,8,12,side^3)
                @test extrema(shell.coords)==(offset,offset+side)
            finally
                A.finalize()
            end
            # Exercise the editable solid path, including its plane fit.
            A.initialize()
            try
                @test only(A.model.occ.import_shapes(dest))==(3,1)
            finally
                A.finalize()
            end
        end
    end
end

@testset "CLI native CAD and mesh inputs use API import" begin
    mktempdir() do directory
        stl=joinpath(directory,"triangle.stl")
        write(stl,"solid triangle\nfacet normal 0 0 1\nouter loop\n"*
            "vertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\n"*
            "endloop\nendfacet\nendsolid triangle\n")
        vtk=joinpath(directory,"triangle.vtk")
        write(vtk,"# vtk DataFile Version 2.0\ntriangle\nASCII\n"*
            "DATASET UNSTRUCTURED_GRID\nPOINTS 3 double\n0 0 0\n1 0 0\n0 1 0\n"*
            "CELLS 1 4\n3 0 1 2\nCELL_TYPES 1\n5\n")
        for path in (stl,vtk)
            @test C.main([path,"-parse_and_exit"])==path
            output=joinpath(directory,basename(path)*".msh")
            @test C.main([path,"-save","-o",output])==output
            mesh=E.read_mixed_msh(output)
            @test Tessella.validate(mesh).ok
            @test size(mesh.coords,2)==3
            @test sum(size(block.nodes,2) for block in mesh.blocks if
                E.msh_dimension(Int(block.msh))==2)==1
            @test_throws ArgumentError C.main([path,"-string","n=7;"])
        end
        for fixture in ("brep_native_plane.brep","brep_contact_vertex.step",
                        "brep_iges_msbo_tet.igs")
            path=normpath(joinpath(@__DIR__,"..","fixtures",fixture))
            @test C.main([path,"-parse_and_exit"])==path
        end
        # Extensionless GEO sources retain their standalone execution path.
        path=joinpath(directory,"script")
        write(path,"Point(1)={0,0,0,1};\n")
        @test C.main([path,"-parse_and_exit"])==path
    end
end
end
