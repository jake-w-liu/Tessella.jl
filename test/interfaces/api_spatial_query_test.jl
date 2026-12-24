using Test
using Tessella

const _SPATIAL_API=Tessella.API

@testset "synchronized API spatial queries" begin
    _SPATIAL_API.finalize()
    try
        _SPATIAL_API.initialize()
        @test_throws ArgumentError _SPATIAL_API.model.get_bounding_box(-1,-1)
        @test isempty(_SPATIAL_API.model.get_entities_in_bounding_box(
            -1,-1,-1,1,1,1))

        _SPATIAL_API.model.add_box(-2,1,3,4,5,6;tag=1)
        generated=_SPATIAL_API.mesh.generate(3)
        cached=_SPATIAL_API.LAST_MESH[]
        @test _SPATIAL_API.model.get_bounding_box(3,1)==
              (-2.0,1.0,3.0,2.0,6.0,9.0)
        @test _SPATIAL_API.model.get_bounding_box(-1,-1)==
              (-2.0,1.0,3.0,2.0,6.0,9.0)
        all_box_entities=[(0,i) for i in 1:8]
        append!(all_box_entities,[(1,i) for i in 1:12])
        append!(all_box_entities,[(2,i) for i in 1:6])
        push!(all_box_entities,(3,1))
        @test _SPATIAL_API.model.get_entities_in_bounding_box(
            -2,1,3,2,6,9)==all_box_entities
        @test _SPATIAL_API.model.get_entities_in_bounding_box(
            -2,1,3,2,6,8.9)==
              [(0,2),(0,4),(0,6),(0,8),
               (1,4),(1,8),(1,9),(1,11),(2,5)]
        @test _SPATIAL_API.LAST_MESH[]===cached

        detached=_SPATIAL_API.model.get_entities_in_bounding_box(
            -2,1,3,2,6,9)
        empty!(detached)
        @test _SPATIAL_API.model.get_entities_in_bounding_box(
            -2,1,3,2,6,9)==all_box_entities
        @test _SPATIAL_API.LAST_MESH[]===cached

        for call in (
            ()->_SPATIAL_API.model.get_bounding_box(3,99),
            ()->_SPATIAL_API.model.get_bounding_box(4,1),
            ()->_SPATIAL_API.model.get_entities_in_bounding_box(
                NaN,1,3,2,6,9),
            ()->_SPATIAL_API.model.get_entities_in_bounding_box(
                -2,1,3,2,6,9,4),
        )
            @test_throws ArgumentError call()
            @test _SPATIAL_API.LAST_MESH[]===cached
        end

        _SPATIAL_API.model.set_tag(3,1,10)
        @test _SPATIAL_API.mesh.get_elements(3,10)[1]==[4]
        @test _SPATIAL_API.model.get_bounding_box(3,10)==
              (-2.0,1.0,3.0,2.0,6.0,9.0)
        @test_throws ArgumentError _SPATIAL_API.model.get_bounding_box(3,1)
        @test _SPATIAL_API.model.remove_entities([(3,10)])===nothing
        @test _SPATIAL_API.model.get_bounding_box(-1,-1)==
              (-2.0,1.0,3.0,2.0,6.0,9.0)

        @test (@doc _SPATIAL_API.model.get_bounding_box)!==nothing
        @test (@doc _SPATIAL_API.model.get_entities_in_bounding_box)!==nothing
    finally
        _SPATIAL_API.finalize()
    end
end

# Which points lie in a solid, against its formula. Its boundary counts as inside.
@testset "points in Volumes" begin
    g=Tessella.gmsh
    g.initialize()
    try
        g.option.setNumber("General.Terminal",0)
        o=g.model.occ;k=g.model.geo
        lattice=[[x,y,z] for x in -1.45:0.61:1.6 for y in -1.42:0.57:1.5 for z in -1.31:0.53:1.4]
        check(f)=[g.model.isInside(3,1,p)==1 for p in lattice]==[f(p...)<0 for p in lattice]
        ball(x,y,z,r)=x^2+y^2+z^2-r^2
        o.cut([(3,o.addBox(-1,-1,-1,2,2,2))],[(3,o.addSphere(0,0,0,1.2))]);o.synchronize()
        @test check((x,y,z)->max(maximum(abs,(x,y,z))-1,-ball(x,y,z,1.2)))
        @test g.model.isInside(3,1,[1.0,1,1, 1,1,0.9, 1,0.8,0.8, 1.001,1,1, 0,0,0])==3
        @test g.model.isInside(3,1,reduce(vcat,lattice))==count(p->g.model.isInside(3,1,p)==1,lattice)
        g.clear();o.addTorus(0,0,0,1,0.45,1,3.0);o.synchronize()
        @test check((x,y,z)->max(hypot(hypot(x,y)-1,z)-0.45,-y,y*cos(3)-x*sin(3)))
        g.clear();o.addCone(0,0,-1,0,0,2,1.4,0.3);o.synchronize()
        @test check((x,y,z)->max(hypot(x,y)-0.85+0.55z,abs(z)-1))
        # An oblique elliptic cylinder, whose wall is a spline surface, with a slot through it.
        g.clear();o.extrude([(2,o.addDisk(-0.2,0,-1,1.2,0.7))],0.4,0,2)
        o.cut([(3,1)],[(3,o.addBox(-5,-0.3,-0.2,10,0.6,0.4))]);o.synchronize()
        slot(y,z)=max(abs(y)-0.3,abs(z)-0.2)
        @test check((x,y,z)->max(((x-0.2z)/1.2)^2+(y/0.7)^2-1,abs(z)-1,-slot(y,z)))
        a=0.3/0.7
        @test o.getMass(3,1)≈pi*1.2*0.7*2-0.4*2*1.2*0.7*(asin(a)+a*sqrt(1-a^2)) rtol=1e-8
        @test o.getDistance(3,1,0,o.addPoint(0,0,0))[1]≈0.2 rtol=1e-9
        wall=only(t for (_,t) in g.model.getEntities(2) if g.model.getType(2,t)!="Plane")
        (u0,v0),(u1,v1)=g.model.getParametrizationBounds(2,wall)
        for i in 1:30,j in 1:9
            uv=[u0+(u1-u0)*(i-0.5)/30,v0+(v1-v0)*(j-0.5)/9]
            x=g.model.getValue(2,wall,uv)
            @test g.model.isInside(2,wall,uv,true)==(slot(x[2],x[3])>0)
        end
        # Built-in Volumes, of patches that bulge out of the box of their curves.
        g.clear();c=k.addPoint(1,0,0)
        p=[k.addPoint(1+0.4cos(t),0,0.4sin(t)) for t in (0,2,4)]
        l=[k.addCircleArc(p[i],c,p[mod1(i+1,3)]) for i in 1:3]
        k.revolve([(2,k.addPlaneSurface([k.addCurveLoop(l)]))],0,0,0,0,0,1,2.0);k.synchronize()
        @test check((x,y,z)->max(hypot(hypot(x,y)-1,z)-0.4,-y,y*cos(2)-x*sin(2)))
        # Without a geometry the elements decide.
        g.clear();o.addBox(-1,-1,-1,2,2,2);o.synchronize();g.option.setNumber("Mesh.MeshSizeMax",1)
        g.model.mesh.generate(3)
        mktempdir() do directory
            file=joinpath(directory,"box.msh");g.write(file);g.clear();g.merge(file)
            @test check((x,y,z)->maximum(abs,(x,y,z))-1)
            @test [g.model.isInside(d,1,[-1.0,-1,0.5]) for d in 0:3]==[0,1,1,1]
            @test [g.model.isInside(d,1,[0.5,-1,0.5]) for d in 1:3]==[0,0,1]
        end
    finally
        g.finalize()
    end
end
