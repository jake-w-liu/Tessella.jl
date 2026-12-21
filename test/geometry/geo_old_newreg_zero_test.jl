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
    # points.
    @test pieces[1][3]≈[1.0,1.0,0.0] atol=1e-12
    @test pieces[2][3]≈[3.0,1.0,0.0] atol=1e-12
end

@testset "a Line through more than two points is a polyline" begin
    # Gmsh 4.15.2 evaluates `MSH_SEGM_LINE` along its control points and
    # meshes it so; the endpoint chord gave 12 nodes for the zigzag.
    A=Tessella.API
    zigzag="""
        Point(1)={0,0,0,0.5}; Point(2)={1,1,0,0.5}; Point(3)={2,0,0,0.5};
        Point(4)={3,1,0,0.5}; Point(5)={4,0,0,0.5}; Line(1)={1,2,3,4,5};
        """
    function counts(source,dimension)
        path=joinpath(mktempdir(),"polyline.geo");write(path,source)
        A.initialize()
        try
            A.option("General.Terminal",0);A.open(path);A.mesh.generate(dimension)
            types,tags,_=A.mesh.get_elements()
            table=Dict(Int(type)=>length(list) for (type,list) in zip(types,tags))
            return length(A.mesh.get_nodes()[1]),table
        finally
            A.finalize()
        end
    end
    @test counts(zigzag,1)==(16,Dict(1=>12,15=>5))
    # transfinite and curvature-sized (without a point size) polylines
    bent="Point(1)={0,0,0}; Point(2)={2,0.5,0}; Point(3)={3,-1,0.7}; Line(1)={1,2,3};"
    @test counts(bent*"Transfinite Curve{1}=8 Using Progression 1.3;",1)==(9,Dict(1=>7,15=>3))
    @test counts(bent*"Mesh.MeshSizeFromCurvature=12;",1)==(14,Dict(1=>12,15=>3))
    # closed polylines bound a face; a coarse triangle keeps its three sides
    @test counts("""
        Point(1)={0,0,0,5}; Point(2)={1,0,0,5}; Point(3)={0,1,0,5};
        Line(1)={1,2,3,1}; Curve Loop(1)={1}; Plane Surface(1)={1};
        """,2)==(5,Dict(1=>3,2=>1,15=>3))
    @test counts("""
        Point(1)={0,0,0,0.3}; Point(2)={1,0,0,0.3}; Point(3)={1,1,0,0.3}; Point(4)={0,1,0,0.3};
        Line(1)={1,2,3,4,1}; Curve Loop(1)={1}; Plane Surface(1)={1};
        """,2)==(28,Dict(1=>14,2=>34,15=>4))
    # an extruded face with two polyline sides
    @test counts("""
        Point(1)={0,0,0,0.2}; Point(2)={1,0,0,0.1}; Point(3)={1,1,0,0.4}; Point(4)={0,1,0,0.2};
        Line(1)={1,2,3}; Line(2)={3,4,1};
        Curve Loop(1)={1,2}; Plane Surface(1)={1};
        Extrude{0,0,0.5}{Surface{1};}
        """,3)==(85,Dict(1=>33,2=>152,4=>195,15=>8))
    path=joinpath(mktempdir(),"zigzag.geo")
    write(path,zigzag*"Translate{0,0,2}{Curve{1};}")
    model=execute_geo(path).model
    M=Tessella.Model
    @test M.model_value(model,1,1,[0.0,0.1,0.25,0.5,0.75,1.0])≈
        [0,0,2, 0.4,0.4,2, 1,1,2, 2,0,2, 3,1,2, 4,0,2] atol=1e-15
    # Gmsh's finite difference (step 1e-5 for a Line) averages at the corner
    @test M.model_derivative(model,1,1,[0.25])≈[4.0,0.0,0.0] atol=1e-9
    @test M.model_closest_point(model,1,1,[1.1,1.0,2.2])==([1.05,0.95,2.0],[0.2625])
    @test M.model_parametrization(model,1,1,[1.0,1.0,2.0])==[0.25]
    @test M.model_entity_type(model,1,1)=="Line"
end

end
