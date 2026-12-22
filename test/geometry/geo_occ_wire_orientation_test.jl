# Under SetFactory("OpenCASCADE"):
# - `Curve Loop` ignores curve signs and orients each connected edge itself
#   (`OCC_Internals::addWire` / `BRepBuilderAPI_MakeWire`), so `{1,2,3}`
#   with Line(2) = {3,2} is a valid loop;
# - the point form `Ellipse(t) = {start, center, major, end}` builds an OCC
#   ellipse arc record (examples/boolean/twist.geo).
# Values printed by Gmsh 4.15.2 on the same script.
using Test
using Tessella

@testset "geo OCC wire orientation and point-form ellipse" begin
    dir=mktempdir()
    path=joinpath(dir,"occwire.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Point(1) = {0,0,0}; Point(2) = {1,0,0}; Point(3) = {0,1,0};
        Line(1) = {1,2}; Line(2) = {3,2}; Line(3) = {3,1};
        Curve Loop(1) = {1,2,3};
        Plane Surface(1) = {1};
        a1 = Mass Surface{1};
        Point(5) = {0, 0, 2};
        Point(6) = {1, 0, 2};
        Point(7) = {0, 0.5, 2};
        Ellipse(5) = {6, 5, 6, 7};
        l5 = Mass Curve{5};
        b() = Boundary{ Curve{5}; };
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.model.loops[1]==[1,-2,3]
    @test ex.values["a1"]≈0.5
    @test ex.values["l5"]≈1.211056 atol=1e-6
    @test ex.lists["b"]==[6.0,7.0]
end

@testset "geo OCC curve loops chain in listed order" begin
    # `addWire` builds the wire in listed order and reverses it when the
    # first curve is negative; its face boundary then starts at the last
    # listed curve. The built-in `SortEdgesInLoop` order used to win
    # whenever it succeeded. Gmsh 4.15.2 Boundary/OrientedBoundary values.
    dir=mktempdir()
    path=joinpath(dir,"occloops.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Point(1)={0,0,0}; Point(2)={1,0,0}; Point(3)={1,1,0}; Point(4)={0,1,0};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Curve Loop(11) = {1,2,3,4}; Plane Surface(1) = {11};
        Curve Loop(21) = {-4,-3,-2,-1}; Plane Surface(2) = {21};
        Curve Loop(31) = {2,3,4,1}; Plane Surface(3) = {31};
        Curve Loop(41) = {-1,-4,-3,-2}; Plane Surface(4) = {41};
        Curve Loop(51) = {1,-4,3,-2}; Plane Surface(5) = {51};
        b1() = Boundary{ Surface{1}; }; o1() = OrientedBoundary{ Surface{1}; };
        b2() = Boundary{ Surface{2}; }; o2() = OrientedBoundary{ Surface{2}; };
        b3() = Boundary{ Surface{3}; }; o3() = OrientedBoundary{ Surface{3}; };
        b4() = Boundary{ Surface{4}; }; o4() = OrientedBoundary{ Surface{4}; };
        b5() = Boundary{ Surface{5}; }; o5() = OrientedBoundary{ Surface{5}; };
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test [ex.lists["b$s"] for s in 1:5]==
        [[1,2,3,4],[1,4,3,2],[2,3,4,1],[2,1,4,3],[1,2,3,4]]
    @test [ex.lists["o$s"] for s in 1:5]==
        [[1,2,3,4],[-1,-4,-3,-2],[2,3,4,1],[-2,-1,-4,-3],[1,2,3,4]]
end

@testset "an extrusion numbers a hole's sides against the outer loop" begin
    path=joinpath(mktempdir(),"holes.geo")
    write(path,"""
        SetFactory("OpenCASCADE");
        Point(1)={0,0,0};Point(2)={4,0,0};Point(3)={4,4,0};Point(4)={0,4,0};
        Point(5)={1,1,0};Point(6)={2,1,0};Point(7)={2,2,0};Point(8)={1,2,0};
        Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
        Line(5)={5,6};Line(6)={6,7};Line(7)={7,8};Line(8)={8,5};
        Curve Loop(1)={1,2,3,4};Curve Loop(2)={5,6,7,8};
        Plane Surface(1)={1,2};
        Rectangle(2)={10,0,0,1,1};Rectangle(3)={10.5,0,0,1,1};
        BooleanUnion(4)={Surface{2};Delete;}{Surface{3};Delete;};
        e()=Extrude{0,0,1}{Surface{1};};
        top()=Boundary{Surface{e(0)};};
        first()=Boundary{Surface{e(6)};};
        """)
    lists=execute_geo(path).lists
    @test lists["top"]==[15,17,19,20,28,27,25,23]
    @test sort(lists["first"])==[5,21,22,23]
end
