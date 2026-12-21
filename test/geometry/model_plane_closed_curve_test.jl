module ModelPlaneClosedCurveTests
using Test,Tessella,LinearAlgebra
const M=Tessella.Model

function closed_patch(;scale=1.0)
    model=GeoModel()
    points=[add_point!(model,scale*x,scale*y,2.0;mesh_size=scale) for
            (x,y) in ((0.,0.),(1.,0.),(1.,1.),(0.,1.))]
    curve=add_spline!(model,[points;points[1]])
    loop=add_curve_loop!(model,[curve])
    surface=add_plane_surface!(model,[loop])
    M.set_transfinite_curve!(model,curve,9)
    model.meshing.algorithm_2d=3
    return model,surface,curve
end

@testset "Direct closed-Curve Plane uses its constructor singular-vector fit" begin
    for scale in (1.0,1e-5)
        model,surface,curve=closed_patch(;scale)
        # A single closed Curve contributes only two fast-path samples; its
        # declared endpoint completes the same fit native GEO synchronization
        # already uses. No synchronization receipt exists for a direct model.
        @test isempty(model.meshing.native_geo_kernel.plane_frames)
        options=M._model_default_mesh1d_options(model,"closed Plane regression")
        fit=M._gmsh_native_surface_frame(model,surface,options,"closed Plane regression")
        @test abs(fit.normal[3])≈1.0
        @test fit.origin[3]≈2.0
        uv=M.model_parametrization(model,2,surface,[0.5scale,0.5scale,2.0])
        @test M.model_value(model,2,surface,uv)≈[0.5scale,0.5scale,2.0]
        @test M.model_normal(model,surface,uv)≈[0.,0.,1.]

        mesh=mesh_model_surface(model,surface)
        @test validate(mesh).ok && size(mesh.tris,2)>0
        @test all(z->isapprox(z,2.0;atol=8eps(2.0),rtol=0),mesh.coords[3,:])
        incidence=Dict{Tuple{Int32,Int32},Int}()
        for cell in eachcol(mesh.tris),(a,b) in ((1,2),(2,3),(3,1))
            edge=minmax(cell[a],cell[b])
            incidence[edge]=get(incidence,edge,0)+1
        end
        @test all(in((1,2)),values(incidence))
        boundary=[edge for (edge,count) in incidence if count==1]
        @test length(boundary)==8
        # Compare triangle area to the independently measured retained wire
        # polygon, rather than any mesher-specific triangle count or ordering.
        expected=0.0
        for index in 0:7
            p=M._model_curve_point(model,curve,index/8,"closed Plane regression")
            q=M._model_curve_point(model,curve,(index+1)/8,"closed Plane regression")
            expected+=p[1]*q[2]-p[2]*q[1]
        end
        actual=sum(norm(cross(mesh.coords[:,c[2]]-mesh.coords[:,c[1]],
                              mesh.coords[:,c[3]]-mesh.coords[:,c[1]]))/2
                   for c in eachcol(mesh.tris))
        @test actual≈abs(expected)/2 rtol=1e-12
    end
end

# computeMeanPlane samples each Curve with GEdge::point, the value the API's
# getValue returns (on Windows x86, MinGW's paired FSINCOS). The native frame
# read `_model_curve_point` instead, one ulp away at u=0.666 of a unit quarter
# Circle: the first axis tilted to (-0.0,0.9999999999999999,0.0) and the disk of
# an extruded GEO cylinder broke its cocircular Delaunay ties otherwise (162
# triangles where Gmsh 4.15.2 has 158; with the frame of Gmsh's own samples
# both disks match it cell for cell).
@testset "Plane frame samples its Curves as GEdge::point" begin
    path=tempname()*".geo"
    write(path,"""
lc=0.25;
Point(1)={0,0,0,lc}; Point(2)={1,0,0,lc}; Point(3)={0,1,0,lc};
Point(4)={-1,0,0,lc}; Point(5)={0,-1,0,lc};
Circle(1)={2,1,3}; Circle(2)={3,1,4}; Circle(3)={4,1,5}; Circle(4)={5,1,2};
Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
out[]=Extrude {0,0,1} { Surface{1}; };
""")
    A=Tessella.API
    A.initialize()
    try
        A.option("General.Terminal",0)
        A.open(path)
        model=A.CURRENT[]
        for curve in 1:4,u in (0.333,0.666)
            @test M._gmsh_native_curve_sample(model,curve,u,"test")==
                Tuple(A.model.get_value(1,curve,[u]))
        end
        A.mesh.generate(2)
        @test validate(A.mesh.get()).ok
        if Sys.iswindows() && Sys.ARCH===:x86_64
            # The Windows wheel: 158 triangles on the base and on the top.
            for surface in (1,26)
                @test length(only(A.mesh.get_elements(2,surface)[2]))==158
            end
        end
    finally
        A.finalize()
        rm(path;force=true)
    end
end

@testset "coplanar Compound Surface members mesh as one patch, each by its loop" begin
    # Two unit squares sharing Curve 2; Surface 2's loop runs clockwise. The
    # merge rejected the parts ("has no ownership metadata"); Gmsh 4.15.2
    # orients the members like the same surfaces without the Compound: 1 up,
    # 2 down.
    path=tempname()*".geo"
    write(path,"""
        Point(1)={0,0,0,0.25}; Point(2)={1,0,0,0.25}; Point(3)={1,1,0,0.25}; Point(4)={0,1,0,0.25};
        Point(5)={2,0,0,0.25}; Point(6)={2,1,0,0.25};
        Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};
        Line(5)={2,5}; Line(6)={5,6}; Line(7)={6,3};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Curve Loop(2)={2,-7,-6,-5}; Plane Surface(2)={2};
        Compound Surface{1,2};
        """)
    A=Tessella.API
    A.initialize()
    try
        A.option("General.Terminal",0);A.open(path);A.mesh.generate(2)
        tags,xyz,_=A.mesh.get_nodes()
        point=Dict(tag=>(xyz[3i-2],xyz[3i-1]) for (i,tag) in enumerate(tags))
        area=0.0
        for (surface,sign) in ((1,1),(2,-1))
            types,_,nodes=A.mesh.get_elements(2,surface)
            @test types==[2]
            for i in 1:3:length(only(nodes))
                a,b,c=(point[node] for node in only(nodes)[i:i+2])
                twice=(b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1])
                @test sign*twice>0
                area+=abs(twice)/2
            end
        end
        @test area≈2 atol=1e-12
        # The shared Curve stays an edge chain of both members.
        @test validate(A.mesh.get()).ok
    finally
        A.finalize()
    end
end

end
