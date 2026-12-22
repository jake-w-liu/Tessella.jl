using Test,Tessella

function _mcp_point_model(points)
    model=Tessella.Model.GeoModel()
    for (tag,p) in enumerate(points)
        Tessella.Model.add_point!(model,p...;tag)
    end
    return model
end

function _mcp_execute(source;dim=3)
    mktempdir() do directory
        path=joinpath(directory,"coherence.geo")
        write(path,source)
        return execute_geo(path;mesh_dim=dim)
    end
end

@testset "coherence uses a local GEO characteristic length" begin
    model_module=Tessella.Model
    # Pinned Gmsh 4.15.2 GEO Coherence uses the unpadded diagonal: the
    # synchronized API's separate padded characteristic length is not used.
    for plane in (:xy,:xz,:x),tol in (1e-8,1e-3),factor in (0.5,1.2,1.5,2.5)
        corners=plane===:xy ? [(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.)] :
            plane===:xz ? [(0.,0.,0.),(1.,0.,0.),(1.,0.,1.),(0.,0.,1.)] :
                         [(0.,0.,0.),(1.,0.,0.)]
        count=length(corners)
        push!(corners,(tol*factor,0.,0.))
        for shift in (0.,2.0^50)
            # Shift the unused plane coordinate so the test separation remains
            # representable and independent of world-coordinate magnitude.
            points=[plane===:xy ? (p[1],p[2],p[3]+shift) :
                                 (p[1],p[2]+shift,p[3]) for p in corners]
            model=_mcp_point_model(points)
            scale=plane===:x ? 1. : sqrt(2.)
            @test model_module._coherence_eps(model,tol)≈tol*scale rtol=2eps(Float64)
            merged=plane===:x ? factor<1. : factor<sqrt(2.)
            @test model_module.coherence!(model;tol)==merged
            @test length(model.points)==count+1-Int(merged)
            @test haskey(model.points,count+1)==!merged
        end
    end
    for shift in (0.,2.0^50),tol in (0.,1e-8)
        model=_mcp_point_model([(0.,-0.,shift),(-0.,0.,shift)])
        @test model_module._coherence_eps(model,tol)==tol
        @test model_module.coherence!(model;tol)
        @test collect(keys(model.points))==[1]
    end
    # Tiny positive tolerances and exact-zero underflow retain distinct Points
    # without either overflowing Int bins or introducing approximate merges.
    for tol in (0.,nextfloat(0.),1e-300)
        model=_mcp_point_model([(0.,0.,0.),(1.,0.,0.),(1.,0.,0.),
                                (2.,0.,0.),(2.,0.,0.)])
        @test model_module.coherence!(model;tol)
        @test sort!(collect(keys(model.points)))==[1,2,4]
    end
    model=_mcp_point_model([(0.,0.,0.),(1e-200,0.,0.),(1e-200,0.,0.)])
    @test model_module._coherence_eps(model,nextfloat(0.))==0.
    @test model_module.coherence!(model;tol=nextfloat(0.))
    @test sort!(collect(keys(model.points)))==[1,2]
    # Rounded origin subtraction previously placed these close Points two
    # bins apart at a quotient near 2^53, despite satisfying actual tolerance.
    model=_mcp_point_model([(-1.,0.,0.),(nextfloat(1.),0.,0.),
        (nextfloat(nextfloat(1.)),0.,0.)])
    tolerance=2.0^-53
    @test model_module._points_close(model.points[2],model.points[3],
                                    model_module._coherence_eps(model,tolerance))
    @test model_module.coherence!(model;tol=tolerance)
    @test sort!(collect(keys(model.points)))==[1,2]
    origin=(-floatmax(Float64),0.,0.)
    positive=model_module._coherence_spatial_cell((floatmax(Float64),0.,0.),origin,1e-300)
    negative=model_module._coherence_spatial_cell(origin,(floatmax(Float64),0.,0.),1e-300)
    @test positive==(model_module._COHERENCE_BIN_LIMIT,0,0)
    @test negative==(-model_module._COHERENCE_BIN_LIMIT,0,0)
    @test positive[1]+1>positive[1] && negative[1]-1<negative[1]
    model=_mcp_point_model([origin,(floatmax(Float64),0.,0.),origin])
    @test isfinite(model_module._coherence_eps(model))
    @test model_module.coherence!(model)
    @test sort!(collect(keys(model.points)))==[1,2]
    extreme=floatmax(Float64)
    model=_mcp_point_model([(-extreme,-extreme,-extreme),
                           (extreme,extreme,extreme),(-extreme,-extreme,-extreme)])
    @test isfinite(model_module._coherence_eps(model))
    @test model_module._coherence_eps(model)≈Float64(
        2BigFloat(extreme)*sqrt(BigFloat(3))*BigFloat(1e-8)) rtol=4eps(Float64)
    @test model_module.coherence!(model)
    @test sort!(collect(keys(model.points)))==[1,2]
end

@testset "coherence keeps closed OCC-circle extents" begin
    model_module=Tessella.Model
    model=model_module.GeoModel()
    p=model_module.add_point!(model,1e8,0,2.0^50)
    model_module._add_occ_circle!(model,p,p,(0.,0.,2.0^50),(0.,0.,1.),
        (1.,0.,0.),(0.,1.,0.),1e8,0.,2π)
    copy=model_module.add_point!(model,1e8,-2e-8,2.0^50)
    @test model_module._coherence_eps(model)≈2sqrt(2.) rtol=2eps(Float64)
    @test model_module.coherence!(model)
    @test haskey(model.points,p) && !haskey(model.points,copy)
    # Seam lookup shares the relative bins and still checks actual distance.
    point=(1.,2.,2.0^50)
    tolerance=1e-8
    cell=model_module._coherence_spatial_cell(point,point,tolerance)
    index=(Dict(cell=>[point]),tolerance,point)
    @test model_module._extrude_quadtri_snap_seam(index,point,"precision test")==point
    @test_throws r"does not match" model_module._extrude_quadtri_snap_seam(
        index,(2.,2.,2.0^50),"precision test")
end

@testset "direct GEO extrusion preserves shifted source identities" begin
    for laterals in (false,true)
        source="""
        B=2^50;
        Point(1)={0,0,B,1};Point(2)={1,0,B,1};
        Point(3)={1,1,B,1};Point(4)={0,1,B,1};
        Line(1)={1,2};Line(2)={2,3};Line(3)={3,4};Line(4)={4,1};
        Curve Loop(1)={1,2,3,4};Plane Surface(1)={1};
        Transfinite Curve{1,2,3,4}=2;Transfinite Surface{1} Left;
        Extrude{0,0,1}{Surface{1};Layers{4};Recombine;
          QuadTriNoNewVerts $(laterals ? "RecombLaterals" : "");}
        """
        result=_mcp_execute(source)
        @test length(result.model.points)==8
        @test all(result.model.curves[c][1]!=result.model.curves[c][2] for c in 1:4)
        volume=geo_entity_mesh(result,3,1;geometry=true)
        @test Tessella.MeshTypes.nnodes(volume)==20
        @test Tessella.MeshTypes.validate(volume).ok
        @test sort!(unique(volume.coords[3,:])).-2.0^50==[0.,0.25,0.5,0.75,1.]
        if laterals
            @test only(volume.blocks).msh==6
            @test size(only(volume.blocks).nodes,2)==8
        else
            @test size(volume.tets,2)==24
        end
    end
end

# A homology request names physical groups and chain dimensions. Merging
# Point 2 into Point 1 renamed physical group 2 and dimension 2 in it, and
# the computation silently ran on another pair of groups.
@testset "coherence leaves homology requests alone" begin
    result=_mcp_execute("""
        Point(1)={0,0,0,0.4}; Point(2)={0,0,0,0.4}; Point(3)={1,0,0,0.4};
        Point(4)={1,1,0,0.4}; Point(5)={0,1,0,0.4};
        Line(1)={1,3}; Line(2)={3,4}; Line(3)={4,5}; Line(4)={5,2};
        Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1};
        Physical Surface(1)={1}; Physical Curve(2)={1,2,3,4};
        Homology(2){{1},{2}};
        Coherence;
        """;dim=2)
    @test length(result.model.points)==4
    # The square relative to its boundary: one class of dimension 2.
    @test [name for (key,name) in result.model.physical_names if key[1]==2]==["H_2{1},{2}1"]
end

# Two copies of an n x n board of separate squares. Rebuilding every store
# once per dropped entity took 388 MiB at n = 20 and 6.2 GiB at n = 40.
@testset "coherence merges many duplicates in one pass" begin
    model_module=Tessella.Model
    function board(n)
        model=model_module.GeoModel()
        point=curve=0
        for copy in 1:2,i in 0:n-1,j in 0:n-1
            for (x,y) in ((i,j),(i+1,j),(i+1,j+1),(i,j+1))
                model_module.add_point!(model,x,y,0;tag=point+=1)
            end
            for side in 0:3
                model_module.add_line!(model,point-3+side,point-3+mod(side+1,4);tag=curve+=1)
            end
            loop=model_module.add_curve_loop!(model,collect(curve-3:curve))
            model_module.add_plane_surface!(model,[loop])
        end
        return model
    end
    model_module.coherence!(board(2))
    model=board(20)
    allocated=@allocated model_module.coherence!(model)
    @test (length(model.points),length(model.curves),length(model.surfaces))==(441,840,400)
    @test length(model.loops)==400
    @test all(loop->all(c->haskey(model.curves,abs(c)),loop),values(model.loops))
    @test allocated<20*2^20
end
