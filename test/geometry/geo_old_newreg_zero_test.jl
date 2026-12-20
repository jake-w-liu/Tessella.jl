# `Geometry.OldNewReg = 0`: Extrude/Duplicata copies draw each dimension's
# own `getMaxTag(dim) + 1` and coherence merges no longer reset the counters.
# Expected tags printed by Gmsh 4.15.2 for the same script (with the default
# OldNewReg = 1 the same script gives top surface 72 and newp 15).
module GeoOldNewRegZeroTest
using Test, Tessella

@testset "geo Geometry.OldNewReg = 0 tag allocation" begin
    dir=mktempdir()
    path=joinpath(dir,"oldnewreg0.geo")
    write(path,"""
        Geometry.OldNewReg = 0;
        Point(1) = {0,0,0,0.1}; Point(2) = {1,0,0,0.1};
        Point(3) = {1,1,0,0.1}; Point(4) = {0,1,0,0.1};
        Line(1) = {1,2}; Line(2) = {2,3}; Line(3) = {3,4}; Line(4) = {4,1};
        Curve Loop(10) = {1,2,3,4};
        Plane Surface(1) = {10};
        Physical Surface(50) = {1};
        a[] = Extrude {0,0,1} { Surface{1}; };
        n1[] = {newp, newl, news, newv, newreg};
        b[] = Translate {3,0,0} { Duplicata { Surface{1}; } };
        c[] = Translate {0,3,0} { Duplicata { Volume{a[1]}; } };
        n2[] = {newp, newl, news, newv, newreg};
        """)
    ex=execute_geo(path)
    @test isempty(ex.errors)
    @test ex.lists["a"]==[7.0,1.0,3.0,4.0,5.0,6.0]
    @test ex.lists["n1"]==[45.0,21.0,8.0,2.0,51.0]
    @test ex.lists["b"]==[8.0]
    @test ex.lists["c"]==[2.0]
    @test ex.lists["n2"]==[157.0,49.0,15.0,3.0,51.0]
end

# `Split Curve` breaks a multi-point `Line` (a polyline) at its control points
# and allocates the pieces through NEWREG. Splitting used to read only the
# end points of a `Line`, so 1-2-3-4 became the single straight Curve 1->4.
# Gmsh 4.15.2 on these scripts: Curves 2 = 1->2, 3 = 2->3, 4 = 3->4; the
# zigzag pieces 1->3 and 3->5 keep their middle points (value at u = 0.5).
@testset "geo Split Curve on a multi-point Line" begin
    dir=mktempdir()
    A=Tessella.API
    function split_curves(source)
        path=joinpath(dir,"split.geo")
        write(path,source)
        A.initialize()
        try
            A.option("General.Terminal",0)
            A.open(path)
            return [(t,[p for (_,p) in A.model.get_boundary([(1,t)],false,true,false)],
                     A.model.get_value(1,t,[0.5])) for (_,t) in A.model.get_entities(1)]
        finally
            A.finalize()
        end
    end
    pieces=split_curves("""
        Point(1)={0,0,0,1}; Point(2)={1,0,0,1}; Point(3)={2,0,0,1}; Point(4)={3,1,0,1};
        Line(1)={1,2,3,4};
        Split Curve{1} Point{2,3};
        """)
    @test [(t,b) for (t,b,_) in pieces]==[(2,[1,2]),(3,[2,3]),(4,[3,4])]
    @test pieces[3][3]≈[2.5,0.5,0.0] atol=1e-12
    pieces=split_curves("""
        Point(1)={0,0,0,1}; Point(2)={1,1,0,1}; Point(3)={2,0,0,1};
        Point(4)={3,1,0,1}; Point(5)={4,0,0,1};
        Line(1)={1,2,3,4,5};
        Split Curve{1} Point{3};
        """)
    @test [(t,b) for (t,b,_) in pieces]==[(2,[1,3]),(3,[3,5])]
    # Gmsh evaluates a multi-point Line as the polyline through its control
    # points; Tessella's curve evaluation (and 1-D mesh) still follows the
    # endpoint chord, so the pieces' interior points are pinned as broken.
    @test_broken pieces[1][3]≈[1.0,1.0,0.0] atol=1e-12
    @test_broken pieces[2][3]≈[3.0,1.0,0.0] atol=1e-12
end
end
