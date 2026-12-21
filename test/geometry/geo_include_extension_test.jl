# `Include "file"` parses the file as `.geo` whatever its extension (Gmsh's
# `tInclude` always calls `ParseFile`), as in examples/simple_geo/tower.geo
# (`Include "tower.i1"`).
using Test
using Tessella

@testset "geo Include of non-.geo extensions" begin
    dir=mktempdir()
    write(joinpath(dir,"part.i1"),"a = 3;\nPoint(1) = {a,0,0,0.1};\n")
    path=joinpath(dir,"main.geo")
    write(path,"Include \"part.i1\";\nb = a + 1;\n")
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.values["b"]==4
    @test ex.model.points[1]==(3.0,0.0,0.0)
end

# Gmsh 4.15.2 ignores the exit status of `SystemCall`/`System`/
# `NonBlockingSystemCall` (`SystemCallExe` drops it): `x = 1;
# SystemCall "cmd /c exit 3"; y = 2;` sets both variables with no error.
@testset "geo SystemCall ignores the command exit status" begin
    dir=mktempdir()
    path=joinpath(dir,"main.geo")
    write(path,"x = 1;\nSystemCall \"exit 3\";\nSystem \"exit 4\";\n" *
        "NonBlockingSystemCall \"exit 5\";\ny = 2;\n")
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.msg_error_count==0
    @test ex.values["x"]==1
    @test ex.values["y"]==2
end

# `CurrentDirectory` is the directory of the file being read, absolute, with
# the platform's separators and a trailing one, as Gmsh 4.15.2 prints it for
# all three spellings of the path. Tessella ended it with '/' on Windows.
@testset "geo CurrentDirectory" begin
    mktempdir() do dir
        mkdir(joinpath(dir,"sub"))
        write(joinpath(dir,"main.geo"),"""
            here = CurrentDirectory;
            Include "sub/part.geo";
            back = CurrentDir;
            """)
        write(joinpath(dir,"sub","part.geo"),"there = CurrentDirectory;\n")
        cd(dir) do
            separator=Base.Filesystem.path_separator
            for path in ("main.geo",joinpath(pwd(),"main.geo"),
                         replace(joinpath(pwd(),"main.geo"),'\\'=>'/'))
                ex=execute_geo(path)
                @test isempty(ex.errors)
                @test only(ex.strings["here"])==pwd()*separator
                @test only(ex.strings["there"])==joinpath(pwd(),"sub")*separator
                @test only(ex.strings["back"])==pwd()*separator
            end
        end
    end
end
