# `.geo` diagnostic file/line prefixes — Gmsh 4.15.2's `yyerror`/`yymsg`
# print `'gmsh_yyname', line gmsh_yylineno - 1: <msg>` where the reported
# number counts the line feeds the lexer has *consumed*. Because `YY_INPUT`
# refills one source line per buffer and bumps `yylineno` only on `'\n'`,
# the same statement reports different numbers on LF and CRLF input: a LF
# line's feed is inside its own refill (tokens report their true line)
# while a CRLF line stops at `'\r'` and defers the feed into the next
# refill (tokens report one less), exactly like an unterminated last line.
# Statement actions (`Could not add line`, affectation errors) report the
# terminator line; mid-expression errors report the lookahead line; a
# `Call`ed function body reports inside the file that *defined* it —
# `FunctionManager::enterFunction` swaps `gmsh_yyname`/`gmsh_yylineno` for
# the duration of the call. Every expectation below was pinned against the
# pinned Gmsh 4.15.2 binary on equivalent scripts.
using Test
using Tessella

function _capture_stderr(f)
    return mktemp() do errpath,errstream
        result=redirect_stderr(errstream) do
            try f();nothing catch error;error end
        end
        flush(errstream)
        (result,read(errpath,String))
    end
end

function _execute_captured(source::AbstractString;
                           files=Dict{String,String}(),mesh_dim=0,
                           filename="script.geo")
    dir=mktempdir()
    path=joinpath(dir,filename)
    write(path,source)
    for (name,content) in files
        write(joinpath(dir,name),content)
    end
    return (path,_capture_stderr(()->execute_geo(path;mesh_dim=mesh_dim)))
end

_err_lines(err::AbstractString)=
    [line for line in split(err,'\n') if startswith(line,"Error   :")]
_warn_lines(err::AbstractString)=
    [line for line in split(err,'\n') if startswith(line,"Warning :")]

@testset "Unicode whitespace preserves statement byte and line offsets" begin
    for whitespace in ("\u00a0","\u2003","\u3000")
        path,(result,err)=_execute_captured(
            whitespace*"Point(1)={0,0,0,1};\n"*
            whitespace*"bad=undef;\n"*whitespace*"Point(2)={1,0,0,1};\n")
        @test result===nothing
        @test _err_lines(err)==
            ["Error   : '$path', line 2: Unknown variable 'undef'"]
        statements,locations=Tessella.GeoExec._geo_exec_statements(
            IOBuffer(whitespace*"n=7;\n"*whitespace*"\n"*whitespace))
        @test statements==["n=7;"]
        @test only(locations)[1]==1
        statements,locations=Tessella.GeoExec._geo_exec_statements(IOBuffer(whitespace))
        @test isempty(statements) && isempty(locations)
        @test_throws ArgumentError Tessella.GeoExec._geo_exec_statements(
            IOBuffer(whitespace*"n=7"))
    end
end

@testset "LF lines report their physical line" begin
    path,(result,err)=_execute_captured(
        "Point(1) = {0, 0, 0, 1};\nbad = undef;\nPoint(2) = {1, 0, 0, 1};\n")
    @test result===nothing
    @test _err_lines(err)==
        ["Error   : '$path', line 2: Unknown variable 'undef'"]
    # A second failing statement keeps reporting its own line.
    path,(result,err)=_execute_captured(
        "Point(1) = {0, 0, 0, 1};\nbad_a = undef_a;\nPoint(2) = {1, 0, 0, 1};"*
        "\nbad_b = undef_b;\nPoint(3) = {2, 0, 0, 1};\n")
    @test _err_lines(err)==
        ["Error   : '$path', line 2: Unknown variable 'undef_a'",
         "Error   : '$path', line 4: Unknown variable 'undef_b'"]
end

@testset "CRLF and unterminated lines report one less" begin
    # `YY_INPUT` leaves a CRLF line's `'\n'` in the next refill, so the
    # feed count lags one line behind the LF convention.
    dir=mktempdir();path=joinpath(dir,"script.geo")
    write(path,"Point(1) = {0, 0, 0, 1};\r\nbad_a = undef_a;\r\n"*
               "Point(2) = {1, 0, 0, 1};\r\nbad_b = undef_b;\r\n"*
               "Point(3) = {2, 0, 0, 1};\r\n")
    (result,err)=_capture_stderr(()->execute_geo(path))
    @test _err_lines(err)==
        ["Error   : '$path', line 1: Unknown variable 'undef_a'",
         "Error   : '$path', line 3: Unknown variable 'undef_b'"]
    # An unterminated final line has no feed to consume either.
    write(path,"Point(1) = {0, 0, 0, 1};\nbad = undef;")
    (result,err)=_capture_stderr(()->execute_geo(path))
    @test _err_lines(err)==
        ["Error   : '$path', line 1: Unknown variable 'undef'"]
end

@testset "statement actions report the terminator line" begin
    # `Could not add line` fires at the `tEND`-adjacent reduction upstream —
    # on the `;` line, not on the last expression token's line.
    path,(result,err)=_execute_captured(
        "Point(1) = {0, 0, 0, 1};\nLine(1) = {\n  999, 998\n};\n"*
        "Point(2) = {1, 0, 0, 1};\n")
    @test "Error   : '$path', line 4: Could not add line" in _err_lines(err)
    # Mid-expression errors keep their lookahead position instead: the
    # reduce of `undef2` sees `+` on its own line; `undef_var`'s reduce
    # already sees `+` on the terminator line.
    path,(result,err)=_execute_captured(
        "Point(1) = {0, 0, 0, 1};\nbad = 1 +\n  undef_var\n  + 3;\n"*
        "bad2 = undef2 +\n  4;\nPoint(2) = {1, 0, 0, 1};\n")
    @test _err_lines(err)==
        ["Error   : '$path', line 4: Unknown variable 'undef_var'",
         "Error   : '$path', line 5: Unknown variable 'undef2'"]
    # The same without blanks at the start of the lines.
    for (source,line) in (("x[] = {1,\nundef};\n",3),("x[] = {1,\n\nundef,\n2};\n",4),
                          ("x = 1+\nundef;\n",3),("x = 1+\nundef\n+2;\n",4)),
        (ending,shift) in (("\n",0),("\r\n",1))
        path,(result,err)=_execute_captured(replace("a = 1;\n"*source,"\n"=>ending))
        @test _err_lines(err)==["Error   : '$path', line $(line-shift): Unknown variable 'undef'"]
    end
end

@testset "Include and Call report their own file and line" begin
    # `ParseFile` swaps `gmsh_yyname`/`gmsh_yylineno` for the child file
    # and restores them when it returns.
    dir=mktempdir()
    write(joinpath(dir,"inner.geo"),
          "// comment\ninner_bad = undef_inner;\nPoint(5) = {2, 0, 0, 1};\n")
    path=joinpath(dir,"outer.geo")
    write(path,"Point(1) = {0, 0, 0, 1};\nInclude \"inner.geo\";\n"*
               "Point(2) = {1, 0, 0, 1};\nouter_bad = undef_outer;\n")
    (result,err)=_capture_stderr(()->execute_geo(path))
    @test _err_lines(err)==
        ["Error   : '$(joinpath(dir,"inner.geo"))', line 2: Unknown variable 'undef_inner'",
         "Error   : '$path', line 4: Unknown variable 'undef_outer'"]
    # A `Call`ed body reports inside the file that defined it — upstream's
    # `enterFunction` swaps `gmsh_yyname` for the body's definition site.
    write(joinpath(dir,"inner.geo"),
          "// comment\nFunction mk\n  inner_bad = undef_inner;\nReturn\n")
    write(path,"Include \"inner.geo\";\nCall mk;\nPoint(2) = {1, 0, 0, 1};\n")
    (result,err)=_capture_stderr(()->execute_geo(path))
    @test _err_lines(err)==
        ["Error   : '$(joinpath(dir,"inner.geo"))', line 3: Unknown variable 'undef_inner'"]
end

@testset "syntax errors, warnings and Msg channels" begin
    # `yyerror` diagnostics carry the same prefix as `yymsg(0)`.
    path,(result,err)=_execute_captured(
        "Point(1) = {0, 0, 0, 1};\na = 1 +;\nPoint(2) = {1, 0, 0, 1};\n")
    @test _err_lines(err)==
        ["Error   : '$path', line 2: syntax error (;)"]
    # `Warning("...")`/`Error("...")` run through `Msg::Warning`/`Msg::Error`
    # — plain channels with no parser prefix.
    path,(result,err)=_execute_captured(
        "Warning(\"hello\");\nError(\"bomb\");\nPoint(1) = {0, 0, 0, 1};\n")
    @test _err_lines(err)==["Error   : bomb"]
    @test _warn_lines(err)==["Warning : hello"]
    # `SetFactory` rejects an unknown factory through `yymsg(1)` — prefixed.
    path,(result,err)=_execute_captured(
        "SetFactory(\"bogus\");\nPoint(1) = {0, 0, 0, 1};\n")
    @test _warn_lines(err)==
        ["Warning : '$path', line 1: Unknown factory \"bogus\" - using " *
         "\"Built-in\" instead"]
end

@testset "API .geo diagnostics respect AbortOnError across Include" begin
    dir=mktempdir()
    write(joinpath(dir,"inner.geo"),"inner_bad = undef_inner;\n")
    path=joinpath(dir,"outer.geo")
    write(path,"Include \"inner.geo\";\nouter_bad = undef_outer;\n"*
               "Point(1) = {0, 0, 0, 1};\n")
    messages=["Error   : '$(joinpath(dir,"inner.geo"))', line 1: Unknown variable 'undef_inner'",
              "Error   : '$path', line 2: Unknown variable 'undef_outer'"]
    for mode in (2,1,0)
        Tessella.API.initialize()
        try
            # Exercise the API default without overriding it.
            mode==2 || Tessella.API.option("General.AbortOnError",mode)
            result,err=_capture_stderr(()->Tessella.API.open(path))
            if mode==2
                @test result isa ArgumentError
                @test _err_lines(err)==messages[1:1]
                @test isempty(Tessella.API.model.get_entities(0))
            else
                @test result===nothing
                @test _err_lines(err)==messages
                @test Tessella.API.model.get_entities(0)==[(0,1)]
            end
        finally
            Tessella.API.finalize()
        end
    end
end

@testset "a failing tag re-read stays inside its statement" begin
    # The statement reports the Int32 tag overflow; the allocator observer's
    # re-read of the same tag used to throw out of execute_geo and drop the
    # rest of the file. Gmsh 4.15.2 keeps executing (x = 1; its x86 cast
    # auto-tags the point, which Tessella rejects with this diagnostic).
    dir=mktempdir();path=joinpath(dir,"script.geo")
    write(path,"Point(1) = {0, 0, 0, 1};\nPoint(3e9) = {2, 0, 0, 1};\n"*
               "x = 1;\nPoint(newp) = {3, 0, 0, 1};\n")
    ex=nothing
    (result,err)=_capture_stderr(()->(ex=execute_geo(path)))
    @test result===nothing
    @test _err_lines(err)==["Error   : '$path', line 2: Point tag is outside " *
                            "Gmsh's signed 32-bit integer range"]
    @test ex.values["x"]==1.0
    # `newp` reads the model-resynchronized allocator: Point 2.
    @test sort!(collect(keys(ex.model.points)))==[1,2]
end

@testset "more than 20 errors stop the file without failing the open" begin
    # `ParseFile` breaks out after the 21st yymsg(0) with an unprefixed
    # `Msg::Error`; Gmsh 4.15.2 (AbortOnError 0) keeps x1..x21 = 0 and never
    # reaches x22 or y.
    dir=mktempdir();path=joinpath(dir,"script.geo")
    write(path,join(("x$i = u$i;" for i in 1:25),"\n")*"\ny = 1;\n")
    ex=nothing
    (result,err)=_capture_stderr(()->(ex=execute_geo(path)))
    @test result===nothing
    @test _err_lines(err)==vcat(
        ["Error   : '$path', line $i: Unknown variable 'u$i'" for i in 1:21],
        ["Error   : Too many errors: aborting parser..."])
    @test all(ex.values["x$i"]==0.0 for i in 1:21)
    @test !haskey(ex.values,"x22") && !haskey(ex.values,"y")
    for mode in (0,1)
        Tessella.API.initialize()
        try
            Tessella.API.option("General.AbortOnError",mode)
            result,err=_capture_stderr(()->Tessella.API.open(path))
            @test result===nothing
            defined=Tessella.API.parser.get_names("")
            @test "x21" in defined
            @test !("x22" in defined) && !("y" in defined)
        finally
            Tessella.API.finalize()
        end
    end
end

@testset "a malformed end of file keeps the complete statements" begin
    # Gmsh 4.15.2 (AbortOnError 0, the CLI default) reports these and keeps
    # Point 1; `gmsh f.geo -1` still meshes it. The line is the number of
    # line feeds the lexer consumed by end of file.
    cases=[
        ("Point(1) = {0,0,0};\nx = 1",
         ["Error   : '%PATH%', line 1: syntax error ()"]),
        ("Point(1) = {0,0,0};\ns = \"abc;\ny = 2;\n",
         ["Error   : End of file in string",
          "Error   : '%PATH%', line 3: syntax error ()"]),
        ("Point(1) = {0,0,0};\n/* open comment\nv = 4;\n",
         ["Error   : End of file in commented region"])]
    for (source,expected) in cases
        dir=mktempdir();path=joinpath(dir,"script.geo")
        write(path,source)
        ex=nothing
        (result,err)=_capture_stderr(()->(ex=execute_geo(path)))
        @test result===nothing
        @test _err_lines(err)==[replace(line,"%PATH%"=>path) for line in expected]
        @test sort!(collect(keys(ex.model.points)))==[1]
        @test isempty(intersect(keys(ex.values),("x","y","v")))
    end
    # An unclosed brace also leaves Point 1 standing (Gmsh resynchronizes at
    # the `;` inside the list instead of at end of file).
    dir=mktempdir();path=joinpath(dir,"script.geo")
    write(path,"Point(1) = {0,0,0};\nz[] = {1,2;\nw = 3;\n")
    ex=nothing
    (result,err)=_capture_stderr(()->(ex=execute_geo(path)))
    @test result===nothing
    @test length(_err_lines(err))==1
    @test sort!(collect(keys(ex.model.points)))==[1]
    # Through the API the default AbortOnError 2 still rejects the file.
    write(path,"Point(1) = {0,0,0};\nx = 1")
    for mode in (0,2)
        Tessella.API.initialize()
        try
            mode==2 || Tessella.API.option("General.AbortOnError",mode)
            result,err=_capture_stderr(()->Tessella.API.open(path))
            if mode==2
                @test result isa ArgumentError
                @test isempty(Tessella.API.model.get_entities(0))
            else
                @test result===nothing
                @test Tessella.API.model.get_entities(0)==[(0,1)]
            end
        finally
            Tessella.API.finalize()
        end
    end
end

@testset "Delete of a missing entity: silent built-in, OCC warning" begin
    # Gmsh 4.15.2 on these scripts: no message with the built-in kernel
    # (`GEO_Internals::remove` skips unknown tags), two `Msg::Warning`s with
    # OpenCASCADE, and `gmsh.open` succeeds at General.AbortOnError 2 with
    # Points 1, 2 and Curve 1 left (Point 1 is still used by Curve 1).
    # A spurious `Unknown model vertex` error used to make `API.open` throw.
    dir=mktempdir()
    body="Point(1) = {0, 0, 0, 1};\nPoint(2) = {1, 0, 0, 1};\nLine(1) = {1, 2};\n"*
         "Delete {Point{99};}\nDelete {Curve{77};}\nDelete {Point{1};}\n"
    for (name,source,warnings) in (
            ("builtin.geo",body,String[]),
            ("occ.geo","SetFactory(\"OpenCASCADE\");\n"*body,
             ["Unknown OpenCASCADE entity of dimension 0 with tag 99",
              "Unknown OpenCASCADE entity of dimension 1 with tag 77"]))
        path=joinpath(dir,name)
        write(path,source)
        (result,err)=_capture_stderr(()->begin
            ex=execute_geo(path)
            @test isempty(ex.errors)
            @test ex.msg_error_count==0
            @test ex.warnings==warnings
            @test sort!(collect(keys(ex.model.points)))==[1,2]
            @test sort!(collect(keys(ex.model.curves)))==[1]
        end)
        @test result===nothing
        @test isempty(_err_lines(err))
        Tessella.API.initialize()
        try
            # The API default AbortOnError (2) opens the model like Gmsh.
            (result,err)=_capture_stderr(()->Tessella.API.open(path))
            @test result===nothing
            @test Tessella.API.model.get_entities(0)==[(0,1),(0,2)]
            @test Tessella.API.model.get_entities(1)==[(1,1)]
        finally
            Tessella.API.finalize()
        end
    end
end

@testset "Transfinite diagnostics still apply the constraint" begin
    # Gmsh 4.15.2: an unknown `Using` law is a `yymsg(0)` that falls back to
    # Progression, and a corner list of 5 is a `Msg::Error` that leaves the
    # corners automatic. Both scripts still mesh the unit square as a 5 x 5
    # transfinite grid: 32 triangles on 25 nodes (26 with the free Point 5).
    # Tessella used to drop both statements and mesh 4 and 31 nodes.
    dir=mktempdir()
    square="Point(1)={0,0,0,1}; Point(2)={1,0,0,1}; Point(3)={1,1,0,1}; Point(4)={0,1,0,1};\n"*
           "Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};\n"*
           "Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};\n"
    for (name,source,message,nodes) in (
            ("law.geo",
             square*"Transfinite Curve{1,2,3,4} = 5 Using Foo 1.0;\n"*
             "Transfinite Surface{1};\nMesh 2;\n",
             path->"Error   : '$path', line 4: Unknown transfinite mesh type",25),
            ("corners.geo",
             square*"Point(5)={2,2,0,1};\nTransfinite Curve{1,2,3,4} = 5;\n"*
             "Transfinite Surface{1} = {1,2,3,4,5};\nMesh 2;\n",
             path->"Error   : Transfinite surface requires 3 or 4 corner points",26))
        path=joinpath(dir,name)
        write(path,source)
        Tessella.API.initialize()
        try
            Tessella.API.option("General.AbortOnError",0)
            (result,err)=_capture_stderr(()->Tessella.API.open(path))
            @test result===nothing
            @test _err_lines(err)==[message(path)]
            @test length(Tessella.API.mesh.get_nodes()[1])==nodes
            types,_,cells=Tessella.API.mesh.get_elements(2)
            @test types==[2] && length(only(cells))==3*32
        finally
            Tessella.API.finalize()
        end
    end
end

@testset "HealShapes diagnostics" begin
    # Built-in kernel: Gmsh 4.15.2's own `yymsg(0)` on line 2. Under
    # OpenCASCADE Gmsh heals and rebinds every entity with new tags (Box(5)
    # and Box(9) come back as Volumes 1 and 2) even with all healing options
    # off. Tessella does not reproduce that, so it names the statement as not
    # implemented instead of claiming OpenCASCADE is missing.
    path,(result,err)=_execute_captured(
        "Point(1)={0,0,0,1};\nHealShapes;\nPoint(2)={1,0,0,1};\n")
    @test result===nothing
    @test _err_lines(err)==["Error   : '$path', line 2: HealShapes only " *
                            "available with OpenCASCADE geometry kernel"]
    path,(result,err)=_execute_captured(
        "SetFactory(\"OpenCASCADE\");\nBox(5)={0,0,0,1,1,1};\nHealShapes;\n")
    @test result===nothing
    @test _err_lines(err)==["Error   : '$path', line 3: HealShapes is not " *
        "implemented (Gmsh rebinds every OpenCASCADE entity with new tags)"]
end
