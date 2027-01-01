mktempdir() do directory
    file=joinpath(directory,"check.msh")
    text="\$MeshFormat\n2.2 0 8\n\$EndMeshFormat\n\$Nodes\n2\n1 0 0 0\n2 1 0 0\n\$EndNodes\n\$Elements\n1\n1 1 2 0 1 1 2\n\$EndElements\n"
    write(file,text)
    @test Tessella.CLI.main([file,"-check"])==file && read(file,String)==text
    @test_throws ArgumentError Tessella.CLI.main(["-log",file,file,"-check"])
    @test_throws ArgumentError Tessella.CLI.main([file,"-check","-4"])
    @test_throws ArgumentError Tessella.CLI.main([file,"-check","-statreport",file])
    @test read(file,String)==text
    write(file,replace(text," 1 2\n"=>" 1 99\n"))
    @test_throws ArgumentError Tessella.CLI.main([file,"-check"])
end

@testset "CLI protects inputs and distinct output files" begin
    mktempdir() do dir
        geo=joinpath(dir,"input.geo")
        other=joinpath(dir,"other.geo")
        mesh=joinpath(dir,"input.msh")
        write(geo,"Point(1)={0,0,0,1};")
        write(other,"x=1;")
        write(mesh,"old output")
        # A link to an output directory can alias two files before
        # either one exists. Reject the collision before opening the log.
        target = mkdir(joinpath(dir,"products"))
        link = joinpath(dir,"linked")
        symlink(abspath(target),link; dir_target=true)
        dest = joinpath(target,"new.msh")
        alt = joinpath(link,"new.msh")
        @test_throws "alias" Tessella.CLI.main([geo,"-2","-o",dest,"-log",alt])
        @test !ispath(dest)
        alias=joinpath(dir,"alias.geo")
        Sys.iswindows() ? hardlink(geo,alias) : symlink(geo,alias)
        for flags in (["-log",geo],["-log",alias],["-statreport",geo],
                      ["-append_statreport",alias],["-log",mesh],
                      ["-option",other,"-log",other],["-merge",other,"-statreport",other])
            @test_throws ArgumentError Tessella.CLI.main([geo,"-2",flags...])
            @test read(geo,String)=="Point(1)={0,0,0,1};"
            @test read(other,String)=="x=1;"
            @test read(mesh,String)=="old output"
        end
        for (name,format) in (("out.celum",String[]),("out.dat",["-format","celum"]))
            out=joinpath(dir,name)
            hardlink(geo,out*"_f")
            log=out*"_s"
            write(log,"prior")
            @test_throws "alias" Tessella.CLI.main([geo,"-2","-o",out,format...])
            @test read(geo,String)=="Point(1)={0,0,0,1};"
            rm(out*"_f")
            @test_throws "alias" Tessella.CLI.main([geo,"-2","-o",out,format...,"-log",log])
            @test read(log,String)=="prior"
            @test !ispath(out*"_f")
        end
        # Split output names must be protected before a log is truncated.
        out=joinpath(dir,"split.msh")
        first_part=joinpath(dir,"split_1.msh")
        second_part=joinpath(dir,"split_2.msh")
        write(first_part,"prior")
        for count in ("2","1000000000")
            @test_throws "alias" Tessella.CLI.main([geo,"-2","-part",count,
                "-part_split","-o",out,"-log",first_part])
            @test read(first_part,String)=="prior"
        end
        hardlink(first_part,second_part)
        @test_throws "alias" Tessella.CLI.main([geo,"-2","-part","2","-part_split","-o",out])
        @test read(second_part,String)=="prior"
        topology=joinpath(dir,"split_topology.pro")
        hardlink(geo,topology)
        for flags in (String[],["-part","2"]),
            request in (["-savePartTopology"],["-setnumber","Mesh.PartitionTopologyFile","1"])
            @test_throws "alias" Tessella.CLI.main([geo,"-2","-o",out,request...,flags...])
            @test read(geo,String)=="Point(1)={0,0,0,1};"
        end
        @test_throws "alias" Tessella.CLI.main([geo,"-2","-part","2","-o",out,
            "-setnumber","Mesh.PartitionSplitMeshFiles","1","-log",first_part])
        @test read(first_part,String)=="prior"
        @test Tessella.CLI.main([geo,"-2","-o",out,"-setnumber",
            "Mesh.PartitionTopologyFile","0.5","-string","Exit;"])==geo
        @test_throws "Int32" Tessella.CLI.main([geo,"-part","1e30","-o",out])
        # A later input aliases an earlier output. Reject the batch before
        # truncating the log or executing the first script.
        write(geo,"Point(1)={0,0,0,1}; Mesh 0;")
        hardlink(other,geo*"_new")
        log=joinpath(dir,"normal.log")
        @test_throws ArgumentError Tessella.CLI.main(["-log",log,"-convert",geo,other])
        @test !ispath(log)
        @test read(geo*"_new",String)=="x=1;"
        @test read(other,String)=="x=1;"
        # A distinct second destination must not replace the first payload
        # via a hard link. Neither a log nor a partial result may be written.
        a,b=joinpath(dir,"a.pos"),joinpath(dir,"b.pos")
        write(a,"View \"a\" { SP(0,0,0){1}; };")
        write(b,"View \"b\" { SP(0,0,0){2}; };")
        write(a*"_new","prior")
        hardlink(a*"_new",b*"_new")
        @test_throws "alias another output" Tessella.CLI.main(["-log",log,"-convert",a,b])
        @test !ispath(log)
        @test read(a*"_new",String)==read(b*"_new",String)=="prior"
        write(geo,"Printf(\"probe\");")
        @test Tessella.CLI.main(["-log",log,geo])==geo
        @test occursin("probe",read(log,String))
    end
end

@testset "CLI OpenCASCADE format overrides and unrolled geometry sidecar" begin
    mktempdir() do dir
        geo=joinpath(dir,"box.geo")
        gmsh=Tessella.gmsh
        gmsh.initialize()
        try
            gmsh.model.occ.addBox(0,0,0,1,1,1)
            gmsh.model.occ.synchronize()
            gmsh.write(joinpath(dir,"shape.xao"))
        finally
            gmsh.finalize()
        end
        write(geo,"Merge \"shape.xao\";")
        for (format,marker) in (("brep","CASCADE Topology"),("xao","<XAO"))
            out=joinpath(dir,format*".dat")
            @test Tessella.CLI.main([geo,"-0","-format",format,"-o",out])==out
            @test occursin(marker,read(out,String))
        end
        out=joinpath(dir,"box.geo_unrolled")
        sidecar=out*".xao"
        write(sidecar,"prior")
        for flags in (String[],["-combine"])
            @test_throws "alias" Tessella.CLI.main([geo,"-0","-log",sidecar,flags...])
            @test read(sidecar,String)=="prior"
            @test !ispath(out)
        end
        @test Tessella.CLI.main([geo,"-0"])==out
        @test occursin("Merge \"box.geo_unrolled.xao\";",read(out,String))
        @test occursin("<XAO",read(sidecar,String))
        # A GEO primitive has no reason to bind its shape before export.
        write(geo,"SetFactory(\"OpenCASCADE\"); Box(1)={0,0,0,1,2,3};")
        brep=joinpath(dir,"box.brep")
        @test Tessella.CLI.main([geo,"-0","-format","brep"])==brep
        @test Tessella.CLI.main([geo,"-0"])==out
        @test occursin("Merge \"box.geo_unrolled.xao\";",read(out,String))
        write(geo,read(geo,String)*" Save \"saved.xao\";")
        model=Tessella.GeoExec.execute_geo(geo;mesh_dim=0).model
        @test isempty(model.occ_kernel.bindings)
        @test (3,1) in model.occ_kernel.unbound
        @test !model.occ_kernel.changed
        gmsh.initialize()
        try
            for path in (brep,sidecar,joinpath(dir,"saved.xao"))
                gmsh.open(path)
                @test length(gmsh.model.getEntities(3))==1
                @test gmsh.model.occ.getMass(3,1)≈6.0
            end
            gmsh.model.add("builtin")
            Tessella.API.model.add_box(0,0,0,1,2,3)
            saved=read(brep)
            @test_throws "no OpenCASCADE geometry" gmsh.write(brep)
            gmsh.model.occ.addBox(2,0,0,1,1,1)
            @test_throws "synchronize" gmsh.write(brep)
            @test read(brep)==saved
        finally
            gmsh.finalize()
        end
    end
end

@testset "Exit stops automatic batch output" begin
    mktempdir() do dir
        geo=joinpath(dir,"early.geo")
        output=joinpath(dir,"early.msh")
        write(geo,"Point(1)={0,0,0,1};")
        write(output,"prior")
        @test Tessella.CLI.main(["-3",geo,"-o",output,"-format","msh2",
                                 "-string","Exit;"])==geo
        @test read(output,String)=="prior"
        write(geo,"Point(1)={0,0,0,1}; Exit 0;")
        @test Tessella.CLI.main([geo,"-0"])==geo
        @test !isfile(joinpath(dir,"early.geo_unrolled"))
        write(geo,"Mesh 0; Exit;")
        Tessella.CLI.main(["-convert",geo])
        @test !isfile(geo*"_new")
        next=joinpath(dir,"next.geo")
        line="Point(1)={0,0,0,1}; Point(2)={1,0,0,1}; Line(1)={1,2}; Mesh 1;"
        write(next,line)
        write(geo,line*" Exit;")
        @test Tessella.CLI.main(["-convert",geo,next])==geo
        @test !isfile(next*"_new")
        for (flags,suffix) in ((["-save"],".msh"),(["-1","-combine"],".msh"),
                               (["-0","-combine"],".geo_unrolled"),(["-1","-format","vtk"],".vtk"))
            target=joinpath(dir,"session"*suffix)
            write(target,"prior")
            @test Tessella.CLI.main([geo;flags;"-o";target])==geo
            @test read(target,String)=="prior"
            @test Tessella.gmsh.isInitialized()==0
        end
        write(geo,"Exit 0;")
        @test Tessella.CLI.main([geo,"-1","-o",output])==geo
        @test read(output,String)=="prior"
        @test Tessella.CLI.main([next,"-merge",geo,"-save","-o",output])==geo
        @test read(output,String)=="prior"
        write(geo,"Exit 2;")
        @test_throws ArgumentError Tessella.CLI.main([geo,"-3","-o",output])
        @test read(output,String)=="prior"
    end
end
