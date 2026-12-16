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
        log=joinpath(dir,"normal.log")
        write(geo,"Printf(\"probe\");")
        @test Tessella.CLI.main(["-log",log,geo])==geo
        @test occursin("probe",read(log,String))
    end
end
