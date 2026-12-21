# Control headers may span several lines (`If(a &&\n b)` in tutorials/t18.geo):
# Gmsh's flex scanner has no line structure. Output matches Gmsh 4.15.2.
using Test
using Tessella

@testset "geo multi-line control headers" begin
    dir=mktempdir()
    path=joinpath(dir,"control.geo")
    write(path,"""
        a = 1; b = 2; r = 0;
        If (a == 1 &&
            b == 2) // trailing comment
          r += 1;
        EndIf
        If (a == 2 ||
            // a comment line
            b == 3)
          r += 10;
        ElseIf (a +
                b == 3)
          r += 100;
        EndIf
        n = 0;
        For i In {1:
                  3}
          n += i;
        EndFor
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.values["r"]==101
    @test ex.values["n"]==6
    # The parameter scanner splits statements the same way.
    params=Tessella.IO.read_geo_params(path)
    @test isempty(params.scan_errors)
end

@testset "comments and line breaks inside control headers" begin
    # The lexer drops comments before the parser sees the header, and a
    # header keyword may take its bracket from a later line. These used to
    # reach the evaluator (`syntax error (*)`, `(/)`, `(;)`) and discard the
    # bodies. Gmsh 4.15.2: a=1 b=3 c=1 d=1 e=2 f=1 g=1 i=4 j=3, no errors.
    dir=mktempdir()
    path=joinpath(dir,"comments.geo")
    write(path,"""
        a = 0; b = 0; c = 0; d = 0; e = 0; f = 0;
        If (1 /* always */)
          a = 1;
        EndIf
        For i In {1:3 /* three */}
          b += 1;
        EndFor
        If (a == 1 && // first condition
            b == 3)
          c = 1;
        EndIf
        If (a == 1 /* x */ &&
            b == 3)
          d = 1;
        EndIf
        For j In {1: // start
          2}
          e += 1;
        EndFor
        If (a == 1) // trailing comment
          f = 1;
        EndIf
        g = 1;
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test [ex.values[k] for k in ("a","b","c","d","e","f","g","i","j")]==
        [1,3,1,1,2,1,1,4,3]
    # Gmsh 4.15.2: a=3 b=1 c=1 i=4.
    write(path,"""
        a = 0;
        For i In
          {1:3}
          a += 1;
        EndFor
        b = 0;
        If
          (a == 3)
          b = 1;
        EndIf
        c = 1;
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test [ex.values[k] for k in ("a","b","c","i")]==[3,1,1,4]
end
