# OCC `Circle(t) = {x,y,z,r,angle2}` (5 parameters) and
# `Ellipse(t) = {x,y,z,rx,ry,angle2}` (6 parameters) take angle1 = 0, as in
# Gmsh 4.15.2's grammar (examples/boolean/primitives.geo). Values printed by
# Gmsh on the same script.
using Test
using Tessella

@testset "geo OCC center-form arcs with one angle" begin
    dir=mktempdir()
    path=joinpath(dir,"arcs.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Circle(1) = {0,0,0, 0.3, Pi/3};
        Ellipse(2) = {2,0,0, 0.4,0.1, Pi/3};
        l1 = Mass Curve{1};
        l2 = Mass Curve{2};
        b1() = Boundary{ Curve{1}; };
        p() = Point{b1(1)};
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.values["l1"]≈0.31415927 atol=1e-7
    @test ex.values["l2"]≈0.22830658 atol=1e-7
    @test length(ex.lists["b1"])==2
    @test ex.lists["p"][1:2]≈[0.15,0.25980762] atol=1e-7
end

# Under `SetFactory("OpenCASCADE")` the `Spline`/`BSpline`/`Bezier`/`Nurbs`
# statements run OCC's addSpline/addBSpline/addBezier (Gmsh.y). Tessella built
# the built-in curve records instead: a Catmull-Rom curve for Spline (another
# shape than OCC's C2 interpolation), [0,1] parameters, built-in curve types.
# Types, parameter ranges and points at 1/4, 1/2, 3/4 of the range are Gmsh
# 4.15.2's for the same script (examples/boolean/spline.geo pieces).
@testset "geo OCC Spline/BSpline/Bezier/Nurbs are OCC curves" begin
    path=joinpath(mktempdir(),"occ_curves.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        For i In {1:10}
          Point(i) = {i, Sin(i/9*2*Pi), 0};
        EndFor
        Bezier(2) = {1:10};
        Spline(3) = {1:10};
        BSpline(4) = {1:10};
        Point(101) = {0.2,-1.6,0,0.1}; Point(102) = {1.2,-1.6,0,0.1}; Point(103) = {1.2,-1.1,0,0.1};
        Point(104) = {0.3,-1.1,0,0.1}; Point(105) = {0.7,-1,0,0.1};
        Spline(100) = {103,102,101,104,105,103};
        Curve Loop(100) = {100}; Plane Surface(100) = {100};
        Point(201) = {0,-2,0,0.1}; Point(202) = {1,-2,0,0.1}; Point(203) = {1,-3,0,0.1}; Point(204) = {0,-3,0,0.1};
        Nurbs(201) = {201,202,203,204} Knots {0,0,0, 0.5, 1,1,1} Order 2;
        BSpline(5) = {1,2,3};
        c = newc;
        p = newp;
        """)
    A=Tessella.API
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        expected=Dict(
            2=>("Bezier",1.0,(0,1),(0,10),[3.25,0.52711,0,5.5,-0.36723,0,7.75,-0.48517,0]),
            3=>("BSpline",9.974865854601918,(0,1),(0,10),
                [3.39669,0.70061,0,5.49973,-0.64532,0,7.89587,-0.69651,0]),
            4=>("BSpline",7.0,(0,1),(0,10),[3.7487,0.46087,0,5.5,-0.59225,0,7.2513,-0.86528,0]),
            5=>("BSpline",1.0,(0,1),(0,3),[1.5,0.785,0,2.0,0.86961,0,2.5,0.89662,0]),
            100=>("BSpline",2.932114465280323,(0,103),(0,103),
                [0.98182,-1.73345,0,0.21636,-1.62907,0,0.46649,-1.03225,0]),
            201=>("BSpline",1.0,(0,201),(0,204),[0.75,-2.125,0,1.0,-2.5,0,0.75,-2.875,0]))
        for (curve,(type,upper,first_point,last_point,points)) in expected
            low,high=A.model.get_parametrization_bounds(1,curve)
            @test A.model.get_type(1,curve)==type
            @test low[1]==0.0
            @test high[1]≈upper rtol=1e-12
            @test A.model.get_boundary([(1,curve)],false,true)==[first_point,last_point]
            @test A.model.get_value(1,curve,[high[1]*f for f in (0.25,0.5,0.75)])≈points atol=1e-5
        end
        @test sort!([t for (_,t) in A.model.get_entities(0)])==
              [1:10;101:105;201:204]
        @test A.parser.get_number("c")==[202.0]
        @test A.parser.get_number("p")==[205.0]
        # Green's theorem on the shared periodic spline (Simpson, 200000
        # intervals) gives 0.76437366363496 on both programs' curves; Gmsh's
        # GProp reports 0.76471965, 4.5e-4 off.
        @test A.model.occ.get_mass(2,100)≈0.7643736636349628 rtol=1e-10
    finally
        A.finalize()
    end
    # A periodic BSpline: Gmsh makes an OCC curve that starts at
    # (1.0333, -1.5167) with a new vertex 106 there. The built-in record
    # would keep control point 103 as an end vertex that is not on the curve.
    path=joinpath(mktempdir(),"occ_periodic_bspline.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Point(101) = {0.2,-1.6,0}; Point(102) = {1.2,-1.6,0}; Point(103) = {1.2,-1.1,0};
        Point(104) = {0.3,-1.1,0}; Point(105) = {0.7,-1,0};
        BSpline(101) = {103,102,101,104,105,103};
        """)
    ex=execute_geo(path)
    if haskey(ex.model.curves,101)
        @test 106 in keys(ex.model.points)
        @test collect(ex.model.points[106])≈[1.0333333333333332,-1.5166666666666668,0.0] atol=1e-12
    else
        @test any(e->occursin("Could not add BSpline",e),ex.errors)
    end
end

# `Curve(n) = {a, b}` is the grammar's alias of `Line(n)` (`addLine` in both
# kernels). Under OpenCASCADE it lacked the line geometry `Line(n)` records,
# so it was parametrized on [0, 1] instead of [0, edge length]. Gmsh 4.15.2
# on this script: both Curves have bounds [0, 2] and pass through x = 0.5 at
# t = 0.5.
@testset "geo OCC Curve(n) alias matches Line(n)" begin
    dir=mktempdir()
    path=joinpath(dir,"curve_alias.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Point(1)={0,0,0,1}; Point(2)={2,0,0,1};
        Point(3)={0,1,0,1}; Point(4)={2,1,0,1};
        Line(1)={1,2};
        Curve(2)={3,4};
        """)
    api=Tessella.API
    api.initialize()
    try
        api.option("General.Terminal",0)
        api.open(path)
        for (curve,y) in ((1,0.0),(2,1.0))
            lo,hi=api.model.get_parametrization_bounds(1,curve)
            @test lo≈[0.0] atol=1e-12
            @test hi≈[2.0] atol=1e-12
            @test api.model.get_value(1,curve,[0.5])≈[0.5,y,0.0] atol=1e-12
        end
    finally
        api.finalize()
    end
end
