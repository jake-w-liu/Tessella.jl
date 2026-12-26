# `-0` unrolled output details pinned against the Gmsh 4.15.2 binary on the
# same script: a point declared without a size writes `1e+22`, a reversed
# `Transfinite Curve {-1}` keeps its sign, and embedded curves are spelled
# `Line {..} In Surface {..}`.
using Test
using Tessella

@testset "CLI -0 unrolled details" begin
    dir=mktempdir()
    geo=joinpath(dir,"details.geo")
    write(geo,"""
        Point(1) = {0,0,0,0.5}; Point(2) = {1,0,0,0.5}; Point(3) = {1,1,0}; Point(4) = {0,1,0,0.5};
        Point(5) = {0.2,0.5,0,0.5}; Point(6) = {0.8,0.5,0,0.5};
        Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
        Line(5) = {5,6};
        Curve Loop(1) = {1,2,3,4};
        Plane Surface(1) = {1};
        Line{5} In Surface{1};
        Transfinite Curve{-1, 3} = 5 Using Progression 1.2;
        """)
    out=joinpath(dir,"details.geo_unrolled")
    Tessella.CLI.main([geo,"-0","-o",out])
    expected="""
        cl__1 = 0.5;
        cl__2 = 1e+22;
        Point(1) = {0, 0, 0, cl__1};
        Point(2) = {1, 0, 0, cl__1};
        Point(3) = {1, 1, 0, cl__2};
        Point(4) = {0, 1, 0, cl__1};
        Point(5) = {0.2, 0.5, 0, cl__1};
        Point(6) = {0.8, 0.5, 0, cl__1};
        Line(1) = {1, 2};
        Transfinite Curve {-1} = 5 Using Progression 1.2;
        Line(2) = {2, 3};
        Line(3) = {3, 4};
        Transfinite Curve {3} = 5 Using Progression 1.2;
        Line(4) = {4, 1};
        Line(5) = {5, 6};
        Curve Loop(1) = {1, 2, 3, 4};
        Plane Surface(1) = {1};
        Line {5} In Surface {1};
        """
    @test replace(read(out,String),"\r\n"=>"\n")==expected
end

@testset "CLI parser input and option precedence" begin
    mktempdir() do dir
        geo=joinpath(dir,"input.geo")
        write(geo,"Point(1) = {x,ys(1),Mesh.MeshSizeFactor,1};")
        dest=Tessella.CLI.main([geo,"-0","-setnumber","x","11",
            "-setlist","ys","2","3","7","-clscale","0.5"])
        @test occursin("Point(1) = {11, 7, 0.5,",read(dest,String))
        saved=read(dest)
        @test Tessella.CLI.main([geo,"-combine","-0","-setnumber","x","11",
            "-setlist","ys","2","3","7","-clscale","0.5"])==dest
        @test read(dest)==saved
        @test_throws ArgumentError Tessella.CLI.main([geo,"-0","-setlist","ys","1","Inf"])
        @test read(dest)==saved
        before=readdir(dir)
        @test_throws "absent.geo" Tessella.CLI.main([joinpath(dir,"absent.geo"),
            "-setnumber","x","1"])
        @test readdir(dir)==before

        # -combine selects the API session, which must expose command-line
        # options to GEO before evaluating later script assignments.
        write(geo,"""
            Point(1) = {0,0,0,.25}; Point(2) = {Mesh.MeshSizeFactor,0,0,.25};
            Line(1) = {1,2}; Mesh.CharacteristicLengthFactor=4; Mesh.ElementOrder=1;
            """)
        dest=Tessella.CLI.main([geo,"-combine","-1","-clscale","0.5","-order","3"])
        mesh=Tessella.Elements.read_mixed_msh(dest)
        @test maximum(mesh.coords[1,:])==0.5
        line=only(filter(b->Tessella.Elements.msh_dimension(b.msh)==1,mesh.blocks))
        @test line.msh==1 && size(line.nodes,2)==1
    end
end

@testset "CLI parser input keeps the script's name and line numbers" begin
    # Gmsh 4.15.2 with -setnumber prints `file=input.geo` here and reports
    # `Error   : 'input.geo', line 3: Could not add line`: the injected
    # statements must not rename the script or shift its lines.
    mktempdir() do dir
        geo=joinpath(dir,"input.geo")
        write(geo,"""
            Printf(StrCat("file=", CurrentFileName));
            Point(1) = {x,0,0,1};
            Line(1) = {1,9};
            """)
        log=joinpath(dir,"log.txt")
        open(log,"w") do io
            redirect_stdout(io) do
                redirect_stderr(io) do
                    @test_throws ArgumentError Tessella.CLI.main([geo,"-setnumber","x","7","-0"])
                end
            end
        end
        text=read(log,String)
        @test occursin("file=input.geo",text)
        @test occursin("'$geo', line 3: Could not add line",text)
        @test !any(name->startswith(name,"jl_"),readdir(dir))
    end
end

# `GRegion::writeGEO` writes `Transfinite Volume {t};` for a transfinite
# volume declared without corners (Gmsh 4.15.2 `-0` output).
@testset "CLI -0 writes a transfinite volume without corners" begin
    mktempdir() do dir
        geo=joinpath(dir,"cube.geo")
        write(geo,"""
            Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
            Point(5)={0,0,1}; Point(6)={1,0,1}; Point(7)={1,1,1}; Point(8)={0,1,1};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
            Line(5)={5,6}; Line(6)={6,7}; Line(7)={7,8}; Line(8)={8,5};
            Line(9)={1,5}; Line(10)={2,6}; Line(11)={3,7}; Line(12)={4,8};
            Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
            Curve Loop(2)={5,6,7,8}; Plane Surface(2)={2};
            Curve Loop(3)={1,10,-5,-9}; Plane Surface(3)={3};
            Curve Loop(4)={2,11,-6,-10}; Plane Surface(4)={4};
            Curve Loop(5)={3,12,-7,-11}; Plane Surface(5)={5};
            Curve Loop(6)={4,9,-8,-12}; Plane Surface(6)={6};
            Surface Loop(1)={1,2,3,4,5,6}; Volume(1)={1};
            Transfinite Curve{:} = 3; Transfinite Surface{:}; Transfinite Volume{1};
            """)
        out=joinpath(dir,"cube.geo_unrolled")
        Tessella.CLI.main([geo,"-0","-o",out])
        @test occursin("Volume(1) = {1};\nTransfinite Volume {1};\n",read(out,String))
    end
end

# Reversed curve and surface meshes survive `-0` (Gmsh 4.15.2 writes this
# exact text: `Reverse Line` after the curve, `Reverse Surface` after
# `Recombine Surface`).
@testset "CLI -0 writes reversed curve and surface meshes" begin
    mktempdir() do dir
        geo=joinpath(dir,"reverse.geo")
        write(geo,"""
            Point(1)={0,0,0,0.5}; Point(2)={1,0,0,0.5}; Point(3)={1,1,0,0.5}; Point(4)={0,1,0,0.5};
            Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
            Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
            Recombine Surface{1};
            Reverse Curve{1};
            Reverse Surface{1};
            """)
        out=joinpath(dir,"reverse.geo_unrolled")
        Tessella.CLI.main([geo,"-0","-o",out])
        @test read(out,String)=="""
            cl__1 = 0.5;
            Point(1) = {0, 0, 0, cl__1};
            Point(2) = {1, 0, 0, cl__1};
            Point(3) = {1, 1, 0, cl__1};
            Point(4) = {0, 1, 0, cl__1};
            Line(1) = {1, 2};
            Reverse Line {1};
            Line(2) = {2, 3};
            Line(3) = {3, 4};
            Line(4) = {4, 1};
            Curve Loop(1) = {1, 2, 3, 4};
            Plane Surface(1) = {1};
            Recombine Surface {1};
            Reverse Surface {1};
            """
    end
end

# `gmshEdge::writeGEO` writes a Nurbs curve with its float knots and
# inferred degree and returns before any `Transfinite Curve` (Gmsh 4.15.2
# writes this exact text).
@testset "CLI -0 writes Nurbs curves" begin
    mktempdir() do dir
        geo=joinpath(dir,"nurbs.geo")
        write(geo,"""
            Point(1)={0,0,0,0.1}; Point(2)={1,1,0,0.1}; Point(3)={2,-1,0,0.1}; Point(4)={3,0,0,0.1};
            Nurbs(1) = {1,2,3,4} Knots {0,0,0,0.1,1,1,1} Order 2;
            Transfinite Curve{1} = 5;
            """)
        out=joinpath(dir,"nurbs.geo_unrolled")
        Tessella.CLI.main([geo,"-0","-o",out])
        @test read(out,String)=="""
            cl__1 = 0.1;
            Point(1) = {0, 0, 0, cl__1};
            Point(2) = {1, 1, 0, cl__1};
            Point(3) = {2, -1, 0, cl__1};
            Point(4) = {3, 0, 0, cl__1};
            Nurbs(1) = {1, 2, 3, 4}
              Knots {0, 0, 0, 0.1000000014901161, 1
                    , 1, 1}
              Order 2;
            """
    end
end

# OpenCASCADE circles keep analytic geometry and have no `.geo` statement.
# The writer omits them with the loops, faces, shells and volumes that use
# them and warns, instead of writing `Circle(14) = {};`, which Gmsh 4.15.2
# rejects ("Circle requires 3 points"); Gmsh exports such models to `.xao`.
@testset "-0 output omits curves without a .geo statement" begin
    mktempdir() do dir
        geo=joinpath(dir,"cut.geo")
        write(geo,"""
            SetFactory("OpenCASCADE");
            Box(1) = {0,0,0,1,1,1};
            Sphere(2) = {0,0,0,0.35};
            BooleanDifference(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };
            """)
        model=Tessella.GeoExec.execute_geo(geo).model
        io=IOBuffer()
        @test_logs (:warn,r"have no \.geo statement") match_mode=:any Tessella.GeoUnrolled.write_geo_unrolled(io,model)
        text=String(take!(io))
        @test !occursin("= {};",text)
        @test occursin(r"\nLine\(\d+\) = \{\d+, \d+\};\n",text)
        @test !occursin(r"\nVolume\(",text)
    end
end

@testset "CLI -0 writes size fields" begin
    # Gmsh also lists the options left at their default. Without the field
    # definitions the script read back with another mesh size.
    dir=mktempdir()
    geo=joinpath(dir,"fields.geo")
    write(geo,"""
        lc = 0.03;
        Point(1) = {0,0,0,0.5}; Point(2) = {1,0,0,0.5}; Line(1) = {1,2};
        Field[1] = Distance; Field[1].CurvesList = {1};
        Field[2] = Threshold; Field[2].InField = 1; Field[2].SizeMin = lc/3; Field[2].SizeMax = 0.1;
        Field[4] = MathEval; Field[4].F = Sprintf("0.1 + F%g", 2);
        Background Field = 2;
        """)
    out=joinpath(dir,"fields.geo_unrolled")
    Tessella.CLI.main([geo,"-0","-o",out])
    @test endswith(read(out,String),"""
        Line(1) = {1, 2};
        Field[1] = Distance;
        Field[1].CurvesList = {1};
        Field[2] = Threshold;
        Field[2].InField = 1;
        Field[2].SizeMax = 0.1;
        Field[2].SizeMin = 0.01;
        Field[4] = MathEval;
        Field[4].F = "0.1 + F2";
        Background Field = 2;
        """)
    # The script the session writes and the one that is read back agree.
    session=joinpath(dir,"session.geo_unrolled")
    Tessella.CLI.main([geo,"-0","-format","geo_unrolled","-o",session])
    @test read(session,String)==read(out,String)
    again=joinpath(dir,"again.geo_unrolled")
    copied=joinpath(dir,"copy.geo");cp(out,copied)
    Tessella.CLI.main([copied,"-0","-o",again])
    @test read(again,String)==read(out,String)
    @test Tessella.execute_geo(copied;mesh_dim=1).mesh.coords ==
        Tessella.execute_geo(geo;mesh_dim=1).mesh.coords
end
