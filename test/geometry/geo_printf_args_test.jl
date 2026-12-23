# `Printf` arguments may contain comparisons (`StrLen(CurrentFileName) > 0`):
# the statement is split at the argument list's own closing parenthesis, so
# `> 0)` is no longer taken for a `> file` redirection. Quoted strings may
# span lines (tutorials/t4.geo's DoubleClickedCurveCommand). Gmsh 4.15.2
# prints `c 1`, `f 7` and the two-line string for this script.
module GeoPrintfArgsTest
using Test, Tessella

@testset "geo Printf arguments and multi-line strings" begin
    dir=mktempdir()
    path=joinpath(dir,"cf2.geo")
    write(path,"""
        Printf("c %g", StrLen("abc") > 0);
        Printf("f %g", StrLen(CurrentFileName));
        Printf("x %g", 3) > "pr.txt";
        s = "a
        b";
        Geometry.DoubleClickedCurveCommand = "Printf('Curve %g',
          Geometry.DoubleClickedEntityTag);";
        """)
    output=mktemp() do out,io
        ex=redirect_stdout(io) do
            execute_geo(path)
        end
        flush(io)
        @test isempty(ex.errors)
        @test ex.strings["s"]==["a\nb"]
        read(out,String)
    end
    @test occursin("c 1",output)
    @test occursin("f 7",output)
    @test strip(read(joinpath(dir,"pr.txt"),String))=="x 3"
end

@testset "a conversion without a value" begin
    # Gmsh prints what is in memory. Here a missing value is 0.
    path=joinpath(mktempdir(),"text.geo")
    write(path,"""
        Printf("%d|%5.2f|100%%");
        Printf(StrCat("format ","%g"));
        """)
    output=mktemp() do out,io
        ex=redirect_stdout(()->execute_geo(path),io)
        flush(io)
        @test isempty(ex.errors)
        read(out,String)
    end
    @test occursin("0| 0.00|100%\n",output)
    @test occursin("format 0\n",output)
end

@testset "conversions to text" begin
    # Such a conversion reads the last bytes of the number: "A" in the first
    # one, and in 65 a zero, which ends the text. Gmsh 4.15.2 prints the same.
    path=joinpath(mktempdir(),"text.geo")
    write(path,"""
        Printf("a%c|b",1.0000000000000144);
        Printf("a%c|b",65);
        Printf("%s|",0);
        Printf("%s|");
        """)
    output=mktemp() do out,io
        ex=redirect_stdout(()->execute_geo(path),io)
        flush(io)
        @test isempty(ex.errors)
        readlines(out)
    end
    @test output==["aA|b","a","(null)|","(null)|"]
end
end
