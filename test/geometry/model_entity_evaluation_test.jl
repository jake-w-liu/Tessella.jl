using Test
using Tessella
using Tessella.Model: model_value, model_derivative, model_second_derivative,
                      model_curvature, model_principal_curvatures, model_normal,
                      model_parametrization, model_parametrization_bounds,
                      model_is_inside, model_closest_point,
                      model_reparametrize_on_surface, model_set_tag!,
                      model_bounding_box

function _evaluation_plane_with_hole()
    model=GeoModel()
    for (tag,x,y,z) in ((1,1.0,2.0,3.0),(2,5.0,2.0,3.0),
                        (3,5.0,6.0,3.0),(4,1.0,6.0,3.0),
                        (5,2.0,3.0,3.0),(6,3.0,3.0,3.0),
                        (7,2.5,4.0,3.0))
        add_point!(model,x,y,z;tag=tag)
    end
    for (tag,first_point,last_point) in
            ((1,1,2),(2,2,3),(3,3,4),(4,4,1),
             (5,5,6),(6,6,7),(7,7,5))
        add_line!(model,first_point,last_point;tag=tag)
    end
    add_curve_loop!(model,[1,2,3,4];tag=1)
    add_curve_loop!(model,[5,6,7];tag=2)
    add_plane_surface!(model,[1,2];tag=1)
    return model
end

@testset "native Point and Line evaluation" begin
    model=GeoModel()
    add_point!(model,1,2,3;tag=1)
    add_point!(model,5,2,3;tag=2)
    add_line!(model,1,2;tag=1)

    @test model_value(model,0,1,[])==[1.0,2.0,3.0]
    @test model_parametrization(model,0,1,[1,2,3])==Float64[]
    @test model_parametrization_bounds(model,0,1)==(Float64[],Float64[])
    @test model_is_inside(model,0,1,[1,2,3])==0

    parameters=[-1.0,0.0,0.5,1.0,2.0]
    @test model_value(model,1,1,parameters)==
          [-3.0,2.0,3.0,1.0,2.0,3.0,3.0,2.0,3.0,
           5.0,2.0,3.0,9.0,2.0,3.0]
    @test model_derivative(model,1,1,parameters)==
          repeat([4.0,0.0,0.0],length(parameters))
    @test model_second_derivative(model,1,1,parameters)==zeros(15)
    @test model_curvature(model,1,1,parameters)==zeros(5)
    lower,upper=model_parametrization_bounds(model,1,1)
    @test lower==[0.0]
    @test upper==[1.0]
    lower[1]=-9;upper[1]=9
    @test model_parametrization_bounds(model,1,1)==([0.0],[1.0])
    @test model_parametrization(
        model,1,1,[1,2,3,3,2,3,7,2,3,3,9,8])==[0.0,0.5,1.5,0.5]
    @test model_is_inside(
        model,1,1,[1,2,3,3,2,3,5,2,3,7,2,3,3,2.1,3])==3
    @test model_is_inside(model,1,1,parameters,true)==3
    closest,closest_parameters=model_closest_point(
        model,1,1,[3,9,8,7,2,3])
    @test closest==[3.0,2.0,3.0,5.0,2.0,3.0]
    @test closest_parameters==[0.5,1.0]
    fill!(closest,0);fill!(closest_parameters,0)
    @test model_closest_point(model,1,1,[3,9,8])==
          ([3.0,2.0,3.0],[0.5])
end

@testset "native Plane evaluation" begin
    model=_evaluation_plane_with_hole()
    @test model_parametrization_bounds(model,2,1)==([2.0,1.0],[6.0,5.0])
    parameters=[0.0,0.0,1.0,2.0,-1.0,4.0,7.0,8.0]
    @test model_value(model,2,1,parameters)==
          [0.0,0.0,3.0,2.0,1.0,3.0,4.0,-1.0,3.0,8.0,7.0,3.0]
    @test model_derivative(model,2,1,[0.0,0.0,1.0,2.0])==
          repeat([0.0,1.0,0.0,1.0,0.0,0.0],2)
    @test model_second_derivative(model,2,1,[0.0,0.0,1.0,2.0])==zeros(18)
    @test model_curvature(model,2,1,[0.0,0.0,1.0,2.0])==zeros(2)
    maximum_curvature,minimum_curvature,maximum_direction,minimum_direction=
        model_principal_curvatures(model,1,[0.0,0.0,1.0,2.0])
    @test maximum_curvature==minimum_curvature==zeros(2)
    @test maximum_direction==repeat([0.0,1.0,0.0],2)
    @test minimum_direction==repeat([1.0,0.0,0.0],2)
    @test model_normal(model,1,[0.0,0.0,1.0,2.0])==
          repeat([0.0,0.0,1.0],2)
    @test model_parametrization(
        model,2,1,[1,2,3,3,4,3,9,9,8])==[2.0,1.0,4.0,3.0,9.0,9.0]
    @test model_is_inside(
        model,2,1,[1,2,3,1.1,2.1,3,3,4,3,
                   2.5,3.5,3,9,9,3,3,4,4])==2
    @test model_is_inside(
        model,2,1,[2,1,4,3,3.5,2.5,9,9],true)==3
    @test model_closest_point(model,2,1,[3,4,8,9,9,8])==
          ([prevfloat(3.0),prevfloat(4.0),3.0,9.0,9.0,3.0],
           [prevfloat(4.0),prevfloat(3.0),9.0,9.0])
    @test model_reparametrize_on_surface(model,0,1,[],1)==[2.0,1.0]
    @test model_reparametrize_on_surface(
        model,1,1,[-1.0,0.0,0.5,1.0,2.0],1,-2)==
        [2.0,-3.0,2.0,1.0,2.0,3.0,2.0,5.0,2.0,9.0]

    add_point!(model,0,0,4;tag=8)
    add_point!(model,1,0,4;tag=9)
    add_line!(model,8,9;tag=8)
    @test model_reparametrize_on_surface(model,1,8,[0.0,0.5,1.0],1)==
          [0.0,0.0,0.0,0.5,0.0,1.0]

    model_set_tag!(model,2,1,10)
    @test model_normal(model,10,[4.0,3.0])==[0.0,0.0,1.0]
    @test model_reparametrize_on_surface(model,1,1,[0.5],10)==[2.0,3.0]
    @test_throws ArgumentError model_value(model,2,1,[4.0,3.0])

    tilted=GeoModel()
    for (tag,point) in pairs(((1.0,2.0,3.0),(2.0,1.0,3.0),(2.0,2.0,2.0)))
        add_point!(tilted,point...;tag=tag)
    end
    for (tag,first_point,last_point) in ((1,1,2),(2,2,3),(3,3,1))
        add_line!(tilted,first_point,last_point;tag=tag)
    end
    add_curve_loop!(tilted,[1,2,3];tag=1)
    add_plane_surface!(tilted,[1];tag=1)
    coordinates=[1.0,2.0,3.0,2.0,1.0,3.0,2.0,2.0,2.0]
    tilted_parameters=model_parametrization(tilted,2,1,coordinates)
    @test all(isapprox.(model_value(tilted,2,1,tilted_parameters),coordinates;
                       rtol=8eps(Float64),atol=8eps(Float64)))
    @test all(isapprox.(model_normal(tilted,1,[0.0,0.0]),
                       fill(inv(sqrt(3.0)),3);rtol=4eps(Float64)))
end

@testset "native evaluation validation" begin
    model=_evaluation_plane_with_hole()
    invalid_calls=(
        ()->model_value(model,3,1,[]),
        ()->model_value(model,0,1,[0.0]),
        ()->model_value(model,2,1,[0.0]),
        ()->model_derivative(model,0,1,[]),
        ()->model_derivative(model,1,99,[0.0]),
        ()->model_second_derivative(model,2,1,[0.0]),
        ()->model_curvature(model,1,1,[NaN]),
        ()->model_principal_curvatures(model,99,[0.0,0.0]),
        ()->model_normal(model,1,[0.0]),
        ()->model_parametrization(model,1,1,[0.0,0.0]),
        ()->model_parametrization_bounds(model,3,1),
        ()->model_is_inside(model,2,1,[0.0,0.0],false),
        ()->model_is_inside(model,2,1,[0.0],1),
        ()->model_closest_point(model,0,1,[0.0,0.0,0.0]),
        ()->model_reparametrize_on_surface(model,2,1,[],1),
        ()->model_reparametrize_on_surface(model,0,1,[0.0],1),
        ()->model_reparametrize_on_surface(model,1,1,[0.5],99),
        ()->model_reparametrize_on_surface(model,1,1,[0.5],1,true),
        ()->model_reparametrize_on_surface(
            model,1,1,[0.5],1,big(typemax(Int32))+1),
        ()->model_reparametrize_on_surface(model,1,1,[NaN],1),
    )
    for call in invalid_calls
        @test_throws ArgumentError call()
    end

    degenerate=GeoModel()
    add_point!(degenerate,0,0,0;tag=1)
    add_point!(degenerate,0,0,0;tag=2)
    add_line!(degenerate,1,2;tag=1)
    @test_throws ArgumentError model_value(degenerate,1,1,[0.5])

    wide=GeoModel()
    add_point!(wide,-floatmax(Float64),0,0;tag=1)
    add_point!(wide,floatmax(Float64),0,0;tag=2)
    add_line!(wide,1,2;tag=1)
    @test model_value(wide,1,1,[0.5])==[0.0,0.0,0.0]
    @test_throws ArgumentError model_derivative(wide,1,1,[0.5])

end

@testset "points evaluated on slanted built-in entities are inside" begin
    model=GeoModel()
    for (tag,p) in enumerate(((1.0,2.0,3.0),(2.0,2.0,3.5),(2.2,3.0,3.6),(1.2,3.0,3.1)))
        add_point!(model,p...;tag)
    end
    for i in 1:4;add_line!(model,i,mod1(i+1,4);tag=i);end
    add_plane_surface!(model,[add_curve_loop!(model,[1,2,3,4])];tag=1)
    u=collect(0.0:0.1:1.0)
    for line in 1:4
        x=model_value(model,1,line,u)
        @test model_is_inside(model,1,line,x)==length(u)
        # Off the Line, and on its extension.
        @test model_is_inside(model,1,line,x.+1e-6)==0
        @test model_is_inside(model,1,line,model_value(model,1,line,[-0.01,1.01]))==0
    end
    # Gmsh 4.15.2 takes the shifted points too: it only looks along the normal.
    inner=Float64[]
    for (a,b) in ((0.5,0.5),(0.3,0.4),(0.7,0.2))
        append!(inner,(1-a)*(1-b)*[1,2,3]+a*(1-b)*[2,2,3.5]+a*b*[2.2,3,3.6]+(1-a)*b*[1.2,3,3.1])
    end
    @test model_is_inside(model,2,1,inner)==3
    @test model_is_inside(model,2,1,inner.+repeat([0.0,0.0,1e-6],3))==0
end

@testset "bounds of revolved and inclined arcs hold their extrema" begin
    path=tempname()*".geo"
    write(path,"""
        Point(1)={1,2,3.1}; Point(2)={1.2,3,3.1};
        Extrude{{0,0,1},{1,2,0},Pi/5}{Point{2};}
        Extrude{{0,0,1},{1,2,0},-Pi/5}{Point{2};}
        Extrude{{1,1,1},{1,2,0},2.9}{Point{2};}
        Point(10)={0,0,0}; Point(11)={2*Cos(0.4),2*Sin(0.4),0};
        Point(12)={1,0.1,0}; Point(13)={-0.3,0.9,0};
        Ellipse(20)={12,10,11,13};
        """)
    model=execute_geo(path).model
    # The top of the circle of radius sqrt(1.04) about (1,2).
    @test model_bounding_box(model,1,1)[5]≈2+sqrt(1.04)
    for curve in sort!(collect(keys(model.curves)))
        lower,upper=model_parametrization_bounds(model,1,curve)
        x=reshape(model_value(model,1,curve,collect(range(lower[1],upper[1];length=4001))),3,:)
        box=model_bounding_box(model,1,curve)
        for axis in 1:3
            @test box[axis]≈minimum(x[axis,:]) atol=1e-6
            @test box[axis+3]≈maximum(x[axis,:]) atol=1e-6
        end
    end
end

const _EVALUATION_OCTANT="""
    lc=1; Point(1)={0,0,0,lc}; Point(2)={1,0,0,lc}; Point(3)={0,1,0,lc}; Point(4)={0,0,1,lc};
    Circle(1)={2,1,3}; Circle(2)={3,1,4}; Circle(3)={4,1,2};
    Curve Loop(1)={1,2,3}; Surface(1)={1};
    Point(5)={3,0,0,lc}; Point(6)={4,0,0,lc}; Point(7)={3,1,0,lc}; Circle(4)={6,5,7};
    side()=Extrude{0,0,2}{Curve{4};};
    """

@testset "closest point and curvature of built-in curved surfaces" begin
    path=tempname()*".geo";write(path,_EVALUATION_OCTANT)
    result=execute_geo(path);model=result.model;cylinder=Int(result.lists["side"][2])
    uv=[0.5,0.3,0.9,0.2,0.7,0.65,0.35,0.1]
    x=model_value(model,2,1,uv)
    # Off the unit sphere the closest point is the normalized one. Gmsh
    # 4.15.2 is up to 0.014 away from it.
    q=x.*repeat([1.05,0.98,1.1,1.02];inner=3)
    closest,parameters=model_closest_point(model,2,1,q)
    @test closest≈x atol=1e-7
    @test parameters≈uv atol=1e-6
    @test model_is_inside(model,2,1,x)==4
    @test model_is_inside(model,2,1,q)==0
    @test model_is_inside(model,2,1,[0.5,0.3,1.2,0.3],true)==1
    # Gmsh differentiates 1e-8 differences twice: 0.06 to 4.7 on this sphere.
    @test model_curvature(model,2,1,uv)≈ones(4) rtol=1e-4
    @test model_curvature(model,2,cylinder,uv)≈ones(4) rtol=1e-4
    largest,smallest,first_direction,second_direction=
        model_principal_curvatures(model,cylinder,[0.5,0.5])
    @test largest≈[1] rtol=1e-4
    @test smallest≈[0] atol=1e-6
    @test abs(first_direction[3])<1e-6 && abs(second_direction[3])≈1
end

# The curvature of an arc or a spline came from differences of differences; on
# that noise the adaptive integration of the size took minutes (Gmsh 4.15.2 as
# well).
@testset "MeshSizeFromCurvature on arcs takes n elements per turn" begin
    api=Tessella.API
    for (n,quarter) in ((12,3),(30,8),(60,15))
        api.initialize()
        try
            api.option("General.Terminal",0)
            geo=api.model.geo
            geo.add_point(0,0,0,1;tag=5)
            for i in 1:4
                geo.add_point((1,0,-1,0)[i],(0,1,0,-1)[i],0,1;tag=i)
            end
            for i in 1:4;geo.add_circle_arc(i,5,mod1(i+1,4);tag=i);end
            geo.add_curve_loop([1,2,3,4];tag=1);geo.add_plane_surface([1];tag=1)
            geo.synchronize()
            api.option("Mesh.MeshSizeFromCurvature",n)
            api.mesh.generate(1)
            @test all(t->length(only(api.mesh.get_elements(1,t)[2]))==quarter,1:4)
            # The query keeps the differences of Gmsh 4.15.2.
            (Sys.iswindows() && Sys.ARCH===:x86_64) &&
                @test api.model.get_curvature(1,1,[0.3,0.5,0.9])==
                      [0.9805697128486208,0.9545017527783494,1.137437577809078]
        finally
            api.finalize()
        end
    end
end

# The boundary of these faces has a spline in the parameter plane. Asking
# whether a point is inside stopped with "unsupported pcurve kind spl2d".
@testset "points inside faces trimmed by spline curves" begin
    api=Tessella.API
    api.initialize()
    try
        api.option("General.Terminal",0)
        occ=api.model.occ
        # A cylinder cut by the plane through (0,0,1.5) with normal n.
        angle=0.5;n=(sin(angle),0.0,cos(angle))
        occ.add_cylinder(0,0,0,0,0,3,1;tag=1)
        occ.add_box(-3,-3,1.5,6,6,4;tag=2)
        occ.rotate([(3,2)],0,0,1.5,0,1,0,angle)
        occ.cut([(3,1)],[(3,2)];tag=3)
        # The end caps of a loft through circles.
        for (tag,z,r) in ((101,5,1.0),(102,6,0.5),(103,7,0.8))
            occ.add_circle(0,0,z,r;tag);occ.add_curve_loop([tag];tag)
        end
        occ.add_thru_sections([101,102,103];tag=4)
        occ.synchronize()
        sides=[t for (d,t) in api.model.get_entities(2) if api.model.get_type(2,t)=="Cylinder"]
        points=Float64[];expected=0
        for i in 0:22,j in 0:22
            u=2pi*(i+0.3)/23;z=2.6*(j+0.4)/23
            height=n[1]*cos(u)+n[3]*(z-1.5)
            abs(height)>1e-6 || continue
            append!(points,(cos(u),sin(u),z));expected+=height<0
        end
        @test 100<expected<400
        @test api.model.is_inside(2,only(sides),points)==expected
        caps=0
        for (_,t) in api.model.get_entities(2)
            api.model.get_type(2,t)=="Plane" || continue
            center=api.model.occ.get_center_of_mass(2,t)
            z=round(center[3];digits=12);z in (5.0,7.0) || continue
            caps+=1;radius=z==5 ? 1.0 : 0.8
            points=Float64[];expected=0
            for x in range(-1.1,1.1;length=20),y in range(-1.13,1.07;length=20)
                r=hypot(x,y);abs(r-radius)>1e-5 || continue
                append!(points,(x,y,z));expected+=r<radius
            end
            @test api.model.is_inside(2,t,points)==expected
        end
        @test caps==2
    finally
        api.finalize()
    end
end

# The record of a cylinder, sphere, cone or torus keeps the extent of the
# primitive; OCCFace reports the box of the face's own boundary.
@testset "parameter bounds and closest points of trimmed quadric faces" begin
    api=Tessella.API
    function trimmed(kind,make)
        api.initialize()
        try
            api.option("General.Terminal",0)
            make(api.model.occ);api.model.occ.synchronize()
            face=only(t for (d,t) in api.model.get_entities(2) if api.model.get_type(2,t)==kind)
            lower,upper=api.model.get_parametrization_bounds(2,face)
            return lower,upper,api.model.get_closest_point(2,face,[1.4,1.1,7.0])[1]
        finally
            api.finalize()
        end
    end
    hole(tool)=occ->(occ.add_box(0,0,0,2,2,2;tag=1);tool(occ);occ.cut([(3,1)],[(3,2)]))
    lower,upper,_=trimmed("Cylinder",hole(occ->occ.add_cylinder(1,1,-1,0,0,4,0.5;tag=2)))
    @test lower≈[0,1] && upper≈[2pi,3]
    lower,upper,_=trimmed("Cone",hole(occ->occ.add_cone(1,1,-1,0,0,4,0.7,0.2;tag=2)))
    @test lower≈[0,hypot(4,0.5)/4] && upper≈[2pi,3hypot(4,0.5)/4]
    lower,upper,closest=trimmed("Sphere",hole(occ->occ.add_sphere(1,1,2,0.6;tag=2)))
    @test lower≈[0,-pi/2]
    @test upper≈[2pi,0]
    # Only the lower half is left, so the nearest point of the whole sphere,
    # above it, is not on the face; Gmsh 4.15.2 gives this one.
    away=[0.4,0.1,5.0]
    @test closest≈[1,1,2].-0.6away/hypot(away...)
    lower,upper,_=trimmed("Torus",hole(occ->occ.add_torus(1,1,2,0.6,0.2;tag=2)))
    @test lower≈[0,pi] && upper≈[2pi,2pi]
    # Distance to a small cap of a large sphere, trimmed by splines.
    api.initialize()
    try
        occ=api.model.occ
        occ.add_sphere(0,0,0,50;tag=1);occ.add_box(49,-3,-3,3,6,6;tag=2)
        occ.intersect([(3,1)],[(3,2)];tag=3);occ.add_point(51,0.7,0.4;tag=500)
        occ.synchronize()
        caps=[t for (d,t) in api.model.get_entities(2) if api.model.get_type(2,t)=="Sphere"]
        # The seam of the sphere cuts the cap in two.
        distances=sort!([first(occ.get_distance(0,500,2,t)) for t in caps])
        @test length(caps)==2
        @test distances[1]≈hypot(51,0.7,0.4)-50 atol=1e-7
        @test distances[2]≈hypot(hypot(51,0.4)-50,0.7) rtol=1e-3
    finally
        api.finalize()
    end
end

# Segments of the mesher of Gmsh 4.15.2 when a size callback gives it the exact
# curvature.
@testset "MeshSizeFromCurvature on splines" begin
    api=Tessella.API;path=tempname()*".geo"
    write(path,"""
        Point(1)={0,0,0,1};Point(2)={1,0.5,0.1,1};Point(3)={2,-0.3,0.3,1};Point(4)={3,0.2,0,1};Point(5)={3.5,1.5,0.5,1};
        Spline(1)={1:4};BSpline(2)={1:5};Bezier(3)={1:4};Nurbs(4)={1:5} Knots{0,0,0,0.5,1,2,2,2} Order 2;
        """)
    for (n,segments) in ((12,[13,7,4,10]),(24,[18,12,7,16]))
        api.initialize()
        try
            api.option("General.Terminal",0);api.open(path)
            api.option("Mesh.MeshSizeFromCurvature",n)
            api.mesh.generate(1)
            @test [length(only(api.mesh.get_elements(1,t)[2])) for t in 1:4]==segments
        finally
            api.finalize()
        end
    end
end

# The curvature of both surfaces is 1. Gmsh 4.15.2 reads rounding noise there,
# from 0 to 6, and refines at random; the triangles and nodes are those it
# makes with the size 2pi/n everywhere.
@testset "MeshSizeFromCurvature on built-in curved surfaces" begin
    api=Tessella.API;path=tempname()*".geo"
    write(path,_EVALUATION_OCTANT)
    for (n,triangles,nodes) in ((12,[15,34],41),(24,[58,126],120))
        api.initialize()
        try
            api.option("General.Terminal",0);api.open(path)
            api.option("Mesh.MeshSizeFromCurvature",n)
            api.mesh.generate(2)
            segments(curve)=length(only(api.mesh.get_elements(1,curve)[2]))
            curves=[t for (_,t) in api.model.get_entities(1)]
            arcs=filter(t->api.model.get_type(1,t)=="Circle",curves)
            lines=setdiff(curves,arcs)
            @test length(arcs)==5 && length(lines)==2
            # n elements per turn: n/4 on a quarter circle, and the straight
            # sides of the cylinder, 2 long, take the same size 2pi/n.
            @test all(==(n÷4),segments.(arcs))
            @test all(==(ceil(Int,2/(2pi/n))),segments.(lines))
            found=[length(only(api.mesh.get_elements(2,t)[2])) for (_,t) in api.model.get_entities(2)]
            exact=Sys.iswindows() && Sys.ARCH===:x86_64
            @test all(isapprox.([found;length(api.mesh.get_nodes()[1])],[triangles;nodes];rtol=exact ? 0 : 0.1))
            for (surface,area) in ((1,pi/2),(only(setdiff(last.(api.model.get_entities(2)),1)),pi))
                tags=only(api.mesh.get_elements(2,surface)[2])
                @test sum(api.mesh.get_element_qualities(tags,"volume"))≈area rtol=20/n^2
                @test minimum(api.mesh.get_element_qualities(tags,"minSICN"))>0.4
            end
        finally
            api.finalize()
        end
    end
end

# The two parameter lines of its equator were exchanged, so that no point of
# the face was inside. Values from Gmsh 4.15.2.
@testset "points of a whole torus are inside its face" begin
    api=Tessella.API
    api.initialize()
    try
        api.model.occ.add_torus(0,0,0,2,0.5);api.model.occ.synchronize()
        uv=[3.1,3.1,0.4,5.0,6.2,0.1]
        @test api.model.is_inside(2,1,uv,true)==3
        @test api.model.is_inside(2,1,api.model.get_value(2,1,uv))==3
        @test api.model.is_inside(2,1,[0.0,0.0,0.0,2.0,0.0,0.0])==0
        for (curve,which,expected) in ((1,0,[1.5,0]),(1,1,[1.5,2pi]),(2,0,[0,1.5]),(2,1,[2pi,1.5]))
            @test api.model.reparametrize_on_surface(1,curve,[1.5],1,which)≈expected
        end
    finally
        api.finalize()
    end
end
