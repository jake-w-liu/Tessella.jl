module CLIPreludeTest
using Test, Tessella

# The statements that the command line puts before a script need no files beside it.
@testset "command line statements before a script" begin
    mktempdir() do folder
        script=joinpath(folder,"part.geo")
        listing=(Sys.iswindows() ? "dir /b" : "ls")*" > seen.txt"
        write(script,"""
            DefineConstant[ n = 1 ];
            Printf(StrCat("%g ", CurrentFileName), n) > "name.txt";
            SystemCall "$listing";
            Point(1) = {n, 0, 0}; Point(2) = {n + 1, 0, 0}; Line(1) = {1, 2};
            """)
        mesh=joinpath(folder,"part.msh");other=joinpath(folder,"other.geo")
        write(other,"y = 1;")
        cd(folder) do
            # One script runs alone, two run in a session.
            for (flags,index) in ((["-1"],3),(["-1","-setnumber","Mesh.SaveAll","1"],4),
                                  (["-merge",other,"-1"],5))
                foreach(name->rm(name;force=true),("seen.txt","name.txt"))
                Tessella.CLI.main([script,flags...,"-setnumber","n",string(index),"-o",mesh])
                @test strip(read("name.txt",String)) == "$index part.geo"
                @test issubset(split(read("seen.txt",String)),
                    ["part.geo","other.geo","part.msh","seen.txt","name.txt"])
                @test minimum(Tessella.IO.read_msh(mesh).mesh.coords[1,:]) == index
            end
        end
        # Errors name the line of the script.
        write(script,"x = 1;\nPoint(1) = {0, 0, 0};\nLine(1) = {1};\n")
        log=joinpath(folder,"run.log")
        @test_throws ArgumentError Tessella.CLI.main(
            [script,"-1","-setnumber","n","2","-o",mesh,"-log",log])
        @test occursin(r"part\.geo', line 3: Could not add line",read(log,String))
    end
end

end
