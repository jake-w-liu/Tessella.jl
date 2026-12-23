module GeoOCCThruSectionsShellChecks
using Test,Tessella
const A=Tessella.API

# The bare `ThruSections{wires}` term lofts a shell — Gmsh.y calls
# `addThruSections(-1, wires, false, …)` — and only the tagged definition
# `ThruSections(tag) = {wires};` makes a solid. Tessella asked for a solid in
# both, so open section wires failed with "Making solid requires closed
# wires" (thrusections.geo lines 49 and 51, hyperboloid.geo). Gmsh 4.15.2
# has 4 points, 4 curves and 1 surface for the two arcs below.
@testset "geo bare ThruSections lofts a shell" begin
    dir=mktempdir()
    path=joinpath(dir,"loft.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Circle(1) = {0,0,0, 0.2, Pi/3};
        Circle(2) = {0.1,0.04,1, 0.3, Pi/2};
        Wire(1) = 1; Wire(2) = 2;
        out[] = ThruSections{1,2};
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test length(ex.lists["out"])==1
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==(4,4,1,0)
    finally
        A.finalize()
    end
end

# `BSpline Surface(t) = {loop};` and `Bezier Surface(t) = {loop};` fill a
# single curve loop: Gmsh.y runs `addBSplineFilling`/`addBezierFilling(num,
# wires[0])` and gmsh.texi documents "Create a BSpline surface filling". They
# are not control-point grids. Tessella read the list as a square grid of
# points, so examples/boolean/surface_filling.geo failed with "need at least
# two control points along U". Gmsh 4.15.2 on the quarter-cylinder wall below
# (two arcs, two lines): 6 points, 4 curves and surface 10 bounded by
# 1 2 -3 4 (area 1.570796326780286), with exactly these diagnostics.
@testset "geo BSpline/Bezier Surface fills one curve loop" begin
    dir=mktempdir()
    wall="""
        SetFactory("OpenCASCADE");
        Point(1) = {1,0,0}; Point(2) = {0,1,0}; Point(3) = {1,0,1}; Point(4) = {0,1,1};
        Point(5) = {0,0,0}; Point(6) = {0,0,1};
        Circle(1) = {1,5,2};
        Line(2) = {2,4};
        Circle(3) = {3,6,4};
        Line(4) = {3,1};
        Curve Loop(1) = {1,2,-3,4};
        """
    path=joinpath(dir,"fill.geo")
    write(path,wall*"""
        Curve Loop(2) = {1,2,-3,4};
        BSpline Surface(10) = {1};
        BSpline Surface(11) = {1, 2};
        Bezier Surface(12) = {1};
        BSpline Surface(10) = {1};
        BSpline Surface(13) = {9};
        """)
    ex=execute_geo(path)
    @test sort!(collect(keys(ex.model.surfaces)))==[10]
    seen(text)=count(e->occursin(text,e),ex.errors)
    @test seen("OpenCASCADE BSpline filling requires a single curve loop")==1
    @test seen("Bounding curve for Bezier filling should be a Bezier curve")==4
    @test seen("Bezier filling requires between 2 and 4 boundary Bezier curves")==1
    @test seen("Could not add Bezier surface")==1
    @test seen("OpenCASCADE surface with tag 10 already exists")==1
    @test seen("Unknown OpenCASCADE curve loop with tag 9")==1
    @test seen("Could not add BSpline surface")==2
    clean=joinpath(dir,"wall.geo")
    write(clean,wall*"BSpline Surface(10) = {1};\n")
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(clean)
        @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==(6,4,1,0)
        @test sort!([abs(t) for (_,t) in A.model.get_boundary([(2,10)],false,true,false)])==
            [1,2,3,4]
    finally
        A.finalize()
    end
    # examples/boolean/surface_filling.geo: three spline sides. Surface 2 is
    # Gmsh's patch. Surface 1 is a patch, too, where Gmsh optimizes a plate
    # (area 0.048931), and one that has to pass through Points is refused.
    example=joinpath(dir,"surface_filling.geo")
    write(example,"""
        SetFactory("OpenCASCADE");
        Point(1) = {-0.8, 0.1, -0.2, 1.0}; Point(2) = {-0.5, 0.1, -0.2, 1.0};
        Point(3) = {-0.6, 0, -0.1, 1.0}; Point(4) = {-0.7, -0, -0.1, 1.0};
        Point(5) = {-0.7, 0.2, -0.2, 1.0}; Point(6) = {-0.6, 0.1, -0.1, 1.0};
        Spline(1) = {1, 5, 2}; Spline(2) = {2, 6, 3}; Spline(3) = {3, 4, 1};
        Curve Loop(1) = {1, 2, 3};
        Surface(1) = {1};
        BSpline Surface(2) = {1};
        Point(7) = {-0.7, 0.1, -0.2, 1.0}; Point(8) = {-0.67, 0.1, -0.2, 1.0};
        Surface(4) = {1} Using Point {7,8};
        """)
    ex=execute_geo(example)
    @test sort!(collect(keys(ex.model.surfaces)))==[1,2]
    @test count(e->occursin("Using Point",e),ex.errors)==length(ex.errors)==1
    A.initialize()
    try
        A.option("General.Terminal",0)
        write(example,replace(read(example,String),r"Surface\(4\).*"=>""))
        A.open(example)
        @test A.model.occ.get_mass(2,2)≈0.04792983843930629 rtol=1e-5
        @test A.model.occ.get_mass(2,1)≈0.048931 rtol=0.03
    finally
        A.finalize()
    end
end
end
