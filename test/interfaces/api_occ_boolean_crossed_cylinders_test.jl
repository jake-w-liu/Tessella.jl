module OCCBooleanCrossedCylindersChecks
using Test,Tessella
const A=Tessella.API

# Equal radii (boolean.geo's cylinders, r = 0.98, length 5.6): the section
# is two ellipses crossing where the cylinders touch. The fuse once returned
# one cylinder unchanged and the fragment both untouched. Exact volumes: the
# common part 16r³/3 (Steinmetz), the three-cylinder common part 8(2−√2)r³;
# Gmsh 4.15.2 gives 28.7727878844, pieces 5.93827430/5.01969066 and
# 40.0403459044, and 8/14/8/1 and 8/14/12/5 entities: each section ellipse
# keeps a vertex at its own origin (r,±r,0), and the pieces come as each
# cylinder's shell splitter meets them, the common piece between the ends.
# Interpreted these take over half an hour (the fitted ellipse pcurves and
# the sphere): compiled runs only.
@testset "OCC Booleans of crossed cylinders of equal radius" begin
  if Base.JLOptions().compile_enabled==1
    r=1.4*0.7;L=5.6
    cyl=π*r^2*L;common=16r^3/3
    function run(f,n)
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_cylinder(-L/2,0,0,L,0,0,r;tag=4)
            occ.add_cylinder(0,-L/2,0,0,L,0,r;tag=5)
            n==3 && occ.add_cylinder(0,0,-L/2,0,0,L,r;tag=6)
            occ.synchronize()
            f(occ)
        finally
            A.finalize()
        end
    end
    run(2) do occ
        out,_=occ.fuse([(3,4)],[(3,5)];tag=7)
        @test out==[(3,7)]
        @test occ.get_mass(3,7)≈2cyl-common rtol=1e-8
        @test Tuple(length(occ.get_entities(d)) for d in 0:3)==(8,14,8,1)
    end
    run(2) do occ
        out,images=occ.fragment([(3,4)],[(3,5)])
        @test length(out)==5
        ms=sort([occ.get_mass(3,t) for (_,t) in out])
        @test ms≈sort([fill((cyl-common)/2,4);common]) rtol=1e-8
        @test images==[[(3,1),(3,2),(3,3)],[(3,4),(3,2),(3,5)]]
        @test Tuple(length(occ.get_entities(d)) for d in 0:3)==(8,14,12,5)
    end
    run(3) do occ
        out,_=occ.fuse([(3,4)],[(3,5),(3,6)];tag=7)
        @test out==[(3,7)]
        @test occ.get_mass(3,7)≈3cyl-3common+8*(2-sqrt(2))*r^3 rtol=1e-8
        # boolean.geo's last step: (box ∩ sphere) less the cross. The box
        # face around each cylinder is an annulus whose interior probe sat
        # in the hole ("cannot orient boolean result face"). Gmsh 4.15.2:
        # 3.98182885452
        occ.add_box(-1.4,-1.4,-1.4,2.8,2.8,2.8;tag=1)
        occ.add_sphere(0,0,0,1.75;tag=2)
        occ.intersect([(3,1)],[(3,2)];tag=3)
        out,_=occ.cut([(3,3)],[(3,7)];tag=8)
        @test out==[(3,8)]
        @test occ.get_mass(3,8)≈3.98182885452 rtol=1e-6
    end
  end
end

# Two cylinders crossing at right angles, radii 0.5 and 0.3: the fuse once
# measured 0.63. The common part of two perpendicular cylinders through one
# axis point is 8 ∫₀^r √(r²−x²) √(R²−x²) dx = 0.2693703275 for these radii,
# so fuse = π/2 + 0.18π − 0.2693703275 and cut = π/2 − 0.2693703275. Gmsh
# 4.15.2 gives 1.8669200576 and 1.3014335187, off in the sixth digit. The
# section is a traced curve, minutes when interpreted: compiled runs only.
@testset "OCC Booleans of two crossed cylinders" begin
    if Base.JLOptions().compile_enabled==1
        common=0.2693703275
        for (operation,exact) in ((:fuse,π/2+0.18π-common),
                (:cut,π/2-common),(:intersect,common))
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                upright=occ.add_cylinder(0,0,0,0,0,2,0.5)
                across=occ.add_cylinder(-1,0,1,2,0,0,0.3)
                out,_=getproperty(occ,operation)([(3,upright)],[(3,across)])
                @test length(out)==1
                @test occ.get_mass(3,out[1][2])≈exact atol=2e-6
            finally
                A.finalize()
            end
        end
    end
end

@testset "Conservative trim bounds and winding" begin
    M=Tessella.Model
    line(a,b)=(lin2d=(a,b.-a),)
    flat=line((1.,0.75),(0.,0.75))
    @test M._brep_pc_ray_crossings(flat,0.,1.,1.375,0.75,0.)==0

    # A quadratic dip touches v=0.75 at its midpoint. It contributes
    # two crossings or none to a ray from the interior, never one.
    arc=(spl2d=([0.,0.,0.,1.,1.,1.],2,[(4.,1.75),(3.5,-0.25),(3.,1.75)]),)
    pcs=(line((0.,0.),(4.,0.)),line((4.,0.),(4.,1.75)),arc,
         line((3.,1.75),(0.,1.75)),line((0.,1.75),(0.,0.)))
    wire=[(i,1,pc) for (i,pc) in enumerate(pcs)]
    S=(edges=fill((t0=0.,t1=1.),length(wire)),)
    spans=M._brep_trim_wire(S,wire)
    @test spans!==nothing
    @test M._brep_trim_overlaps(spans,(0.75,0.5,1.25,1.),0.75)
    @test M._brep_trim_overlaps(spans,(3.25,0.5,3.75,1.),0.75)
    @test !M._brep_trim_overlaps(spans,(-2.,0.5,-1.,1.),0.75)
    @test !M._brep_trim_overlaps(spans,(5.,0.5,6.,1.),0.75)
    @test M._brep_trim_wire(S,wire[1:end-1])===nothing

    # Twice the signed area must survive a large translation and reversal.
    rect=[(0.,0.,0.),(2.,0.,0.),(2.,3.,0.),(0.,3.,0.)]
    @test Tessella.BRep._newell_normal(rect)==(0.,0.,12.)
    @test Tessella.BRep._newell_normal([p.+1e9 for p in reverse(rect)])==(0.,0.,-12.)
end

@testset "A shared circular rim follows the retained edge frame" begin
    M=Tessella.Model
    X=(1.,0.,0.);Y=(0.,1.,0.);Z=(0.,0.,1.)
    plane=(occ=:plane,center=(0.,0.,0.3),X=X,Y=Y,axis=Z)
    edge=(occ=:circle,center=(0.25,-0.5,0.3),X=Y,Y=X,r=0.07)
    for rim in (edge,merge(edge,(Y=.-X,)))
        pc=M._model_occ_boolean_rim_trace(plane,rim)
        @test pc!==nothing
        for t in (0.,0.32,2.75,5.7)
            uv=M._brep_pc_eval(pc,t)
            @test M._b3dist(M._brep_surface_eval(plane,uv...),
                            M._occ_circle_point(rim,t))<1e-14
        end
    end
    for rim in (merge(edge,(X=2 .* Y,)),merge(edge,(Y=Z,)),
                merge(edge,(center=(0.,0.,0.),)))
        @test M._model_occ_boolean_rim_trace(plane,rim)===nothing
    end
end

@testset "OCC sections at physical component scales" begin
    if Base.JLOptions().compile_enabled==1
        for radius in (0.0003,0.001), tee in (false,true)
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                len=0.003
                y=tee ? -len : 0.0
                dy=tee ? 2len : -len
                body=occ.add_cylinder(0,y,0,0,dy,0,radius)
                branch=occ.add_cylinder(0,0,0,0,0,len,radius)
                result,_=occ.fuse([(3,body)],[(3,branch)])
                # Half or one quarter of a Steinmetz solid is shared.
                common=(tee ? 8 : 4)*radius^3/3
                expected=π*radius^2*(abs(dy)+len)-common
                @test length(result)==1
                @test occ.get_mass(only(result)...)≈expected rtol=5e-7
            finally
                A.finalize()
            end
        end
        # The two sections must not inherit a tolerance proportional to
        # their distance from the origin. The common cap is bisected.
        for offset in (0.0,1.0)
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                r=3e-5
                a=occ.add_cylinder(offset,offset-3r,offset,0,6r,0,r)
                b=occ.add_cylinder(offset,offset,offset,0,0,3r,r)
                result,_=occ.fuse([(3,a)],[(3,b)])
                expected=(9π-8/3)*r^3
                @test occ.get_mass(only(result)...)≈expected rtol=5e-7
                center=occ.get_center_of_mass(only(result)...)
                @test center[1]≈offset atol=1e-10
                @test center[2]≈offset atol=1e-10
                # The upper half has first moment
                # ∫₋ᵣʳ (r²-x²)^(3/2) dx = 3πr⁴/8 about the base.
                @test center[3]≈offset+(4.5π-3π/8)*r^4/expected atol=1e-10
            finally
                A.finalize()
            end
        end
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            # A right-angle trace, including the 7.5 μm × 2 μm end strips
            # created by the overlapping stock.
            w=15e-6
            t=2e-6
            a=occ.add_box(-w/2,0,-t/2,w,5w,t)
            b=occ.add_box(0,-w/2,-t/2,10w,w,t)
            out,_=occ.fuse([(3,a)],[(3,b)])
            @test length(out)==1
            @test occ.get_mass(only(out)...)≈(15-1/4)*t*w^2 rtol=1e-8
        finally
            A.finalize()
        end
    end
end

@testset "nested T-junctions share the two terminal annuli" begin
    if Base.JLOptions().compile_enabled==1
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            junctions=Tuple{Int,Int}[]
            for (r,h) in ((0.001,0.006),(0.0003,0.005))
                body=occ.add_cylinder(0,-0.003,0,0,h,0,r)
                branch=occ.add_cylinder(0,0,0,0,0,0.003,r)
                fused,_=occ.fuse([(3,body)],[(3,branch)])
                push!(junctions,only(fused))
            end
            result,_=occ.fragment(junctions,Tuple{Int,Int}[])
            @test length(result)==2
            total=π*0.001^2*0.009-8*0.001^3/3
            pin=π*0.0003^2*0.008-8*0.0003^3/3
            @test sort([occ.get_mass(dt...) for dt in result])≈[pin,total-pin] rtol=5e-7
            occ.synchronize()
            annulus=π*(0.001^2-0.0003^2)
            @test count(dt->isapprox(occ.get_mass(dt...),annulus;rtol=1e-7),
                        occ.get_entities(2))==2
        finally
            A.finalize()
        end
    end
end
end
