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
