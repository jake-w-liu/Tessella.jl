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

# At an offset of 100 the branch of a tee touches the body along lines
# and at points whose position is known to one rounding of 100.3-100.
# The chord through such a contact is the square root of that rounding.
@testset "Contacts within the rounding of an offset" begin
    M=Tessella.Model
    o=100.0;r=0.3
    # The rounded position lies just inside the body.
    x=prevfloat(o+r)-o
    @test 0<r-x<1e-13
    rim=((0.0,0.0),(1.0,0.0),r)
    # A line touching the base rim of the branch: one double root.
    touch=M._brep_ix_lin_circ(((x,-1.0),(0.0,1.0)),rim,0.0,2π,1e-9;
                              ptol=M._brep_position_tol((c=(o,o,o),),rim))
    @test length(touch)==2 && touch[1]==touch[2]
    # A resolvable chord, 1e-11 deep, keeps both ends.
    cross=M._brep_ix_lin_circ(((r-1e-11,-1.0),(0.0,1.0)),rim,0.0,2π,1e-9;
                              ptol=M._brep_position_tol((c=(o,o,o),),rim))
    @test length(cross)==2 && cross[2]<cross[1]
    # A tiny disk intersected along its diameter, with the line origin
    # far from both chord ends. The squared distances cancel in B²-4AC.
    small=((o,o),(1.0,0.0),3e-6)
    chord=((o,0.),(0.,1.))
    @test sort(M._brep_ix_lin_circ(chord,small,0.,2π,1e-9))≈
          [o-3e-6,o+3e-6] atol=2eps(o)
    @test sort(M._brep_ix_circ_lin(small,chord,0.,2o,1e-9))≈[π/2,3π/2]
    # The branch seam is tangent to the body cylinder at its base.
    body=(occ=:cylinder,center=(o,o-3r,o),axis=(0.0,1.0,0.0),radius=r)
    ts=M._brep_line_surface(body,(kind=:line,o=(prevfloat(o+r),o,o),
                                  d=(0.0,0.0,1.0)))
    @test length(ts)==2 && ts[1]==ts[2] && abs(ts[1])<=1e-12
    ts=M._brep_line_surface(body,(kind=:line,o=(o+r-1e-6,o,o),d=(0.0,0.0,1.0)))
    @test length(ts)==2 && ts[1]≈-ts[2] && ts[1]>1e-4
    # The two section ellipses of the tee lie on both cylinders. They
    # cross at the two points where the cylinders touch, not wherever
    # rounding changes the sign of a level field.
    a=(0.0,1.0,0.0);b=(0.0,0.0,1.0)
    function ellipse(sg,axis=a,radius=r)
        X=M._b3unit(M._b3add(axis,M._b3mul(b,sg)))
        n=M._b3unit(M._b3(axis,M._b3mul(b,sg)))
        g=(center=(o,o,o),X=X,Y=M._b3cross(n,X),rx=radius*sqrt(2),ry=radius)
        (kind=:ellipse,c=g.center,n=n,x=X,y=g.Y,rx=g.rx,ry=g.ry,g=g)
    end
    ts=M._brep_ellipse_plane_params(ellipse(1.0),ellipse(-1.0))
    @test length(ts)==2
    e=ellipse(1.0)
    at(t)=M._b3add(e.c,M._b3add(M._b3mul(e.x,e.rx*cos(t)),M._b3mul(e.y,e.ry*sin(t))))
    points=sort(at.(ts))
    @test all(isapprox.(points[1],(o-r,o,o);atol=1e-13))
    @test all(isapprox.(points[2],(o+r,o,o);atol=1e-13))
    # The imprinted edge still cuts the section at a true interior
    # crossing. The opposite crossing lies beyond both trimmed arcs.
    cuts=Dict{Int,Vector{Float64}}()
    splits=Dict{Int,Vector{Float64}}()
    section=(curve=e,spans=[(0.,Float64(π))])
    @test M._brep_imprint_ellipses!(cuts,1,section,splits,2,ellipse(-1.),
                                    -Float64(π),0.,1e-9)
    @test only(cuts[1])≈π/2
    @test only(splits[2])≈-π/2
    # At the edge's endpoint only the section needs a cut. Rounding the
    # translated intersection put it just inside the edge at 5° and just
    # outside at 15°, adding a sliver or missing the cut altogether.
    for angle in (5.,15.)
        axis=(sind(angle),cosd(angle),0.)
        sec=(curve=ellipse(1.,axis,3e-6),spans=[(0.,Float64(π))])
        edge=ellipse(-1.,axis,3e-6)
        empty!(cuts);empty!(splits)
        @test M._brep_imprint_ellipses!(cuts,1,sec,splits,2,edge,-π/2,0.,1e-9)
        @test haskey(cuts,1) && only(cuts[1])≈π/2
        @test isempty(splits)
    end
    # A plane that touches the ellipse meets it once.
    top=merge(e,(c=M._b3add(e.c,M._b3mul(e.y,e.ry)),n=e.y))
    @test length(M._brep_ellipse_plane_params(e,top))==1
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
        # Away from the origin the two section ellipses once cut each other
        # at every rounding sign change of a level field that vanishes on
        # both (a vertex every few degrees, then "duplicate forward
        # pcurve"), and the branch's base cap, tangent to the body at two
        # points, left a rounding-sized chord as a stray section edge.
        @testset "translated tee r=$r offset=$offset reversed=$reversed" for
                (r,offset,reversed) in ((0.3,0.0,false),(0.3,100.0,true),
                (3e-4,1.0,true),(3e-5,13.37,false),(3e-6,0.0,true),(3e-6,100.0,false))
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                a=occ.add_cylinder(offset,offset-3r,offset,0,6r,0,r)
                b=occ.add_cylinder(offset,offset,offset,0,0,3r,r)
                objects,tools=reversed ? ([(3,b)],[(3,a)]) : ([(3,a)],[(3,b)])
                result,images=occ.fuse(objects,tools)
                # Gmsh 4.15.2 returns the same images and 7/10/5/1 entities.
                @test result==[(3,1)]
                @test images==(reversed ? [Tuple{Int,Int}[],[(3,1)]] :
                                          [[(3,1)],Tuple{Int,Int}[]])
                occ.synchronize()
                @test Tuple(length(occ.get_entities(d)) for d in 0:3)==(7,10,5,1)
                expected=(9π-8/3)*r^3
                @test occ.get_mass(3,1)≈expected rtol=5e-7
                center=occ.get_center_of_mass(3,1)
                # Relative to the radius, or the rounding of the offset.
                ctol=max(1e-9*r,16eps(offset))
                @test center[1]≈offset atol=ctol
                @test center[2]≈offset atol=ctol
                # The upper half has first moment
                # ∫₋ᵣʳ (r²-x²)^(3/2) dx = 3πr⁴/8 about the base.
                @test center[3]≈offset+(4.5π-3π/8)*r^4/expected atol=ctol
            finally
                A.finalize()
            end
        end
        # A traced section must not be fitted to a tolerance proportional
        # to its distance from the origin: at an offset of 100 this ball
        # lost 1.5e-5 of its volume. Its part outside the 0.3 cylinder is
        # ∫ (π s² - lens(0.3,s,0.25)) dz with s² = 0.1² - z², integrated to
        # 30 digits.
        for offset in (0.0,1.0,100.0)
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                wall=occ.add_cylinder(offset,offset,offset,0,0,1,0.3)
                ball=occ.add_sphere(offset+0.25,offset,offset+0.5,0.1)
                result,_=occ.fuse([(3,wall)],[(3,ball)])
                @test occ.get_mass(only(result)...)≈0.28348235080967839 rtol=2e-6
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

# Extending the elbow with the opposite leg imprints its two quarter
# ellipses on the new cylinder. Both level fields vanish along both curves,
# so numerical level roots once left 18 vertices and an unmeasurable curve.
# For an axis-aligned tee Gmsh 4.15.2 has eight vertices and four quarter
# ellipses, merging the two legs into one cylindrical face. Our opposite seams
# keep a separate chart for each leg and one extra quarter-circle edge.
@testset "Extending an elbow to a tee" begin
    if Base.JLOptions().compile_enabled==1
        for (r,o,angle,reversed) in ((0.002,0.,0.,false),(3e-6,100.,0.,true),(3e-6,0.,5.,true),
                (3e-6,100.,5.,false),(3e-6,0.,15.,false),(3e-6,100.,15.,true))
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                dx,dy=3r*sind(angle),3r*cosd(angle)
                occ.add_cylinder(o,o,o,-dx,-dy,0,r;tag=1)
                occ.add_cylinder(o,o,o,0,0,3r,r;tag=2)
                occ.add_cylinder(o,o,o,dx,dy,0,r;tag=3)
                elbow,_=occ.fuse([(3,1)],[(3,2)])
                leg=[(3,3)]
                result,_=reversed ? occ.fuse(leg,elbow) : occ.fuse(elbow,leg)
                occ.synchronize()
                @test length(A.model.get_entities(0))==8
                @test occ.get_mass(only(result)...)≈(9π-8/3)*r^3 rtol=5e-8
                faces=A.model.get_boundary(result,false,true)
                @test isempty(A.model.get_boundary(faces,true,true))
                curves=A.model.get_entities(1)
                lengths=[occ.get_mass(c...) for c in curves]
                @test all(x->isfinite(x) && x>0,lengths)
                ellipses=[x for (c,x) in zip(curves,lengths)
                          if A.model.get_type(c...)=="Ellipse"]
                # Gmsh quarter-ellipse arc length for semiaxes √2r and r.
                quarter=1.91009889451875r
                if iszero(angle)
                    @test length(ellipses)==4
                    @test all(x->isapprox(x,quarter;rtol=1e-8),ellipses)
                else
                    # Turning the horizontal arms moves the vertical cylinder's
                    # seam into one of the four intersection arcs, splitting it.
                    sort!(ellipses)
                    @test length(ellipses)==5
                    @test all(x->isapprox(x,quarter;rtol=1e-8),ellipses[3:end])
                    @test sum(ellipses[1:2])≈quarter rtol=1e-8
                end
            finally
                A.finalize()
            end
        end
    end
end

# Fitted sections snap their ends within 1e-4 of the operands' extent; the
# distance from the origin made that 0.1 at an offset of 1000.
@testset "Section anchoring follows the feature size" begin
    M=Tessella.Model
    m=GeoModel()
    add_cylinder!(m,0,0,0,0,0,1e-3,3e-4;tag=1)
    add_cylinder!(m,1000,1000,1000,0,0,1e-3,3e-4;tag=2)
    near,far=(M._brep_anchor_scale((M._brep_extract(m,t,"anchor"),)) for t in (1,2))
    @test 3e-4<=near<=1e-3
    # Only coordinate rounding (6.4e10 ulps of 1000) may widen it.
    @test near<=far<=max(near,6.4e10*eps(1000.0))
end

# A ball through a cylinder wall, a ball whose poles lie on the wall, and
# a ball of the cylinder's own radius on its axis. Exact volumes: the ball
# part outside the cylinder of radius 0.3 is ∫ (π s² - lens(0.3,s,d)) dz,
# s² = 0.1² - z², integrated to 30 digits (mpmath); Gmsh 4.15.2 agrees to
# 4e-7 (d = 0.25) and 3e-9 (d = 0.3) and gives the entity counts.
@testset "Cylinder and ball contacts across offsets and scales" begin
    if Base.JLOptions().compile_enabled==1
        function boolean(op,s,o,cylinder,ball)
            A.initialize()
            A.option("General.Terminal",0)
            occ=A.model.occ
            a=occ.add_cylinder((o.+s.*cylinder[1:3])...,(s.*cylinder[4:6])...,s*cylinder[7])
            b=occ.add_sphere((o.+s.*ball[1:3])...,s*ball[4])
            out,_=getproperty(occ,op)([(3,a)],[(3,b)])
            occ.synchronize()
            return out,occ
        end
        counts()=Tuple(length(A.model.get_entities(d)) for d in 0:3)
        # The volume was measured about the global origin (0.4% lost for
        # a 1e-4 ball at an offset of 1000) and the section fitted to a
        # tolerance growing with the offset; offset 1000 failed outright.
        for (s,o) in ((1.0,0.0),(1.0,1000.0),(1e-3,100.0),(1e-3,1000.0))
            try
                out,occ=boolean(:fuse,s,o,(0,0,0,0,0,1,0.3),(0.25,0,0.5,0.1))
                @test out==[(3,1)] && counts()==(5,7,4,1)
                @test occ.get_mass(3,1)≈0.28348235080967839*s^3 rtol=3e-8
            finally
                A.finalize()
            end
        end
        # Through both poles: the longitude jumps by π there, and the trace
        # never fitted ("tensor×analytic section trace did not converge").
        poles=Dict(:fuse=>(0.284968939022972755,(4,10,4,1)),
                   :cut=>(0.280780148818186364,(4,8,4,1)),
                   :intersect=>(0.00196319000489502734,(2,5,3,1)))
        for o in (0.0,100.0), (op,(exact,n)) in poles
            try
                out,occ=boolean(op,1.0,o,(0,0,0,0,0,1,0.3),(0.3,0,0.5,0.1))
                # Gmsh splits each pole once more on its rebuilt face: 8 curves.
                @test counts()==n
                @test occ.get_mass(only(out)...)≈exact rtol=3e-7
            finally
                A.finalize()
            end
        end
        # An equal ball on the axis touches the wall along a great circle
        # ("tangent cylinder×sphere contact is unsupported"). Gmsh 4.15.2
        # entity counts for the fuse, cut and intersection.
        r=0.1;cap=2π*r^3/3;cyl=π*r^2
        slab=π*(r^3/2-r^3/24)
        for (cylinder,ball,parts,n) in (
                ((0,0,0,0,0,1,r),(0,0,1,r),(cap,cyl-cap,cyl+cap),((2,3,2,1),(3,5,3,1),(3,5,3,1))),
                ((0,0,0,0,0,1,r),(0,0,0,r),(cap,cyl-cap,cyl+cap),((2,3,2,1),(3,5,3,1),(3,5,3,1))),
                ((0,0,0,1,0,0,r),(1,0,0,r),(cap,cyl-cap,cyl+cap),((2,4,2,1),(3,6,3,1),nothing)),
                ((0,0,0,0,0,r/2,r),(0,0,r/2,r),(slab,cyl*r/2-slab,cyl*r/2+4π*r^3/3-slab),
                 ((2,3,3,1),(3,5,3,1),(5,8,4,1)))),
            o in (0.0,100.0), (k,op) in enumerate((:intersect,:cut,:fuse))
            try
                out,occ=boolean(op,1.0,o,cylinder,ball)
                @test length(out)==1
                @test occ.get_mass(only(out)...)≈parts[k] rtol=1e-9
                n[k]===nothing || @test counts()==n[k]
            finally
                A.finalize()
            end
        end
        # Radii equal to 1e-9 of their size share the two section ellipses;
        # 1e-7 apart they do not (an absolute 1e-9 once merged 3e-6 and
        # 3.0000003e-6 and missed the volume by 2e-5).
        common(R,ρ)=(n=4000;h=(π/2)/n;8h/3*sum((i==0 || i==n ? 1 : iseven(i) ? 2 : 4)*
            sqrt(R^2-ρ^2*sin(i*h)^2)*ρ^2*cos(i*h)^2 for i in 0:n))
        for (r,δ) in ((3e-3,1e-7),(3e-3,1e-4),(3e-6,1e-7)), o in (0.0,100.0)
            R=r*(1+δ)
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                a=occ.add_cylinder(o,o-3r,o,0,6r,0,R)
                b=occ.add_cylinder(o,o,o,0,0,3r,r)
                exact=6r*π*R^2+3r*π*r^2-common(R,r)/2
                result=try
                    first(occ.fuse([(3,a)],[(3,b)]))
                catch err
                    # The 3 μm pair is still refused (its near-tangent
                    # trace at an offset of 100 duplicates a pcurve), but
                    # never answered with a wrong volume.
                    (r,δ)==(3e-6,1e-7) || rethrow()
                    nothing
                end
                (r,δ)==(3e-6,1e-7) || @test result!==nothing
                result===nothing ||
                    @test occ.get_mass(only(result)...)≈exact rtol=1e-8
            finally
                A.finalize()
            end
        end
    end
end

# The pin of a dielectric-loaded coax bend: a quarter torus (R = 4 mm,
# tube 1.52 mm) inside the 3.51 mm fill cylinders. Its traced sections
# refine slowly where the contour turns sharply; a pass limit stopped the
# fit short of 1e-7 of the face extent ("tensor×analytic section trace did
# not converge") or left a 4e-9 m³ piece unsplit. Gmsh 4.15.2 volumes.
const COAX_BEND_FRAGMENT="""
SetFactory("OpenCASCADE");
sm_c1_vertical = newv; Cylinder(sm_c1_vertical) = {0, 0, 0, 0, 0, 0.01448, 0.0015200000000000001};
sm_c_bend_torus = newv; Torus(sm_c_bend_torus) = {0, 0.0040000000000000001, 0.01448, 0.0040000000000000001, 0.0015200000000000001, 1.5707963267948966};
Rotate { {0, 1, 0}, {0, 0.0040000000000000001, 0.01448}, 1.5707963267948966 } { Volume{sm_c_bend_torus}; }
Rotate { {1, 0, 0}, {0, 0.0040000000000000001, 0.01448}, 3.1415926535897931 } { Volume{sm_c_bend_torus}; }
sm_c2_horizontal = newv; Cylinder(sm_c2_horizontal) = {0, 0.0040000000000000001, 0.01848, 0, 0.0043600000000000002, 0, 0.0015200000000000001};
sm_c3_thick = newv; Cylinder(sm_c3_thick) = {0, 0.0083599999999999994, 0.01848, 0, 0.012999999999999999, 0, 0.0022499999999999998};
Rotate { {0, 0.99999999999999989, 0}, {0, 0.021360000000000001, 0.01848}, 1.5707963267948966 } { Volume{sm_c3_thick}; }
sm_f_male = newv; Cylinder(sm_f_male) = {0, 0, 0, 0, 0, 0.023480000000000001, 0.0035100000000000001};
sm_f_fbend = newv; Cylinder(sm_f_fbend) = {0, -0.0040000000000000001, 0.01848, 0, 0.012359999999999999, 0, 0.0035100000000000001};
sm_f_female = newv; Cylinder(sm_f_female) = {0, 0.0083599999999999994, 0.01848, 0, 0.012999999999999999, 0, 0.00511};
Rotate { {0, 0.99999999999999989, 0}, {0, 0.021360000000000001, 0.01848}, 1.5707963267948966 } { Volume{sm_f_female}; }
sm_shield = newv; Box(sm_shield) = {-0.0064999999999999997, -0.0060000000000000001, 0, 0.012999999999999999, 0.027359999999999999, 0.024};
sm_tv1_out = newv; Cylinder(sm_tv1_out) = {0, 0, 0.0045999999999999999, 0, 0, 0.0027599999999999999, 0.00511};
sm_tv1_in = newv; Cylinder(sm_tv1_in) = {0, 0, 0.0045999999999999999, 0, 0, 0.0027599999999999999, 0.0015200000000000001};
sm_rv_out = newv; Cylinder(sm_rv_out) = {0, 0, 0.0073600000000000002, 0, 0, 0.0023600000000000001, 0.00511};
sm_rv_in = newv; Cylinder(sm_rv_in) = {0, 0, 0.0073600000000000002, 0, 0, 0.0023600000000000001, 0.0035100000000000001};
sm_tvr_out = newv; Cylinder(sm_tvr_out) = {0, 0, 0.0073600000000000002, 0, 0, 0.0023600000000000001, 0.0035100000000000001};
sm_tvr_in = newv; Cylinder(sm_tvr_in) = {0, 0, 0.0073600000000000002, 0, 0, 0.0023600000000000001, 0.0015200000000000001};
sm_tv2_out = newv; Cylinder(sm_tv2_out) = {0, 0, 0.0097199999999999995, 0, 0, 0.0027599999999999999, 0.00511};
sm_tv2_in = newv; Cylinder(sm_tv2_in) = {0, 0, 0.0097199999999999995, 0, 0, 0.0027599999999999999, 0.0015200000000000001};
sm_th_out = newv; Cylinder(sm_th_out) = {0, 0.0060000000000000001, 0.01848, 0, 0.0023600000000000001, 0, 0.00511};
sm_th_in = newv; Cylinder(sm_th_in) = {0, 0.0060000000000000001, 0.01848, 0, 0.0023600000000000001, 0, 0.0015200000000000001};
sm_c_pin[] = BooleanUnion{ Volume{sm_c1_vertical}; Delete; }{ Volume{sm_c_bend_torus, sm_c2_horizontal}; Delete; };
sm_center_conductor[] = BooleanUnion{ Volume{sm_c_pin[]}; Delete; }{ Volume{sm_c3_thick}; Delete; };
sm_fill[] = BooleanUnion{ Volume{sm_f_male}; Delete; }{ Volume{sm_f_fbend, sm_f_female}; Delete; };
sm_teflon_v1[] = BooleanDifference{ Volume{sm_tv1_out}; Delete; }{ Volume{sm_tv1_in}; Delete; };
sm_ring_v[] = BooleanDifference{ Volume{sm_rv_out}; Delete; }{ Volume{sm_rv_in}; Delete; };
sm_teflon_v_ring_inner[] = BooleanDifference{ Volume{sm_tvr_out}; Delete; }{ Volume{sm_tvr_in}; Delete; };
sm_teflon_v2[] = BooleanDifference{ Volume{sm_tv2_out}; Delete; }{ Volume{sm_tv2_in}; Delete; };
sm_teflon_h[] = BooleanDifference{ Volume{sm_th_out}; Delete; }{ Volume{sm_th_in}; Delete; };
BooleanFragments{ Volume{sm_shield, sm_center_conductor[], sm_fill[], sm_teflon_v1[], sm_ring_v[], sm_teflon_v_ring_inner[], sm_teflon_v2[], sm_teflon_h[]}; Delete; }{ }
"""
const COAX_BEND_PIN="""
SetFactory("OpenCASCADE");
t = newv; Torus(t) = {0, 0.004, 0.01448, 0.004, 0.00152, 1.5707963267948966};
Rotate { {0, 1, 0}, {0, 0.004, 0.01448}, 1.5707963267948966 } { Volume{t}; }
Rotate { {1, 0, 0}, {0, 0.004, 0.01448}, 3.1415926535897931 } { Volume{t}; }
"""
@testset "Torus pin bend in its dielectric fill at millimetre scale" begin
    if Base.JLOptions().compile_enabled==1
        function fragment_volumes(geo)
            path,io=mktemp()
            write(io,geo);close(io)
            A.initialize()
            try
                A.option("General.Terminal",0)
                A.open(path)
                occ=A.model.occ
                return sort([occ.get_mass(3,t) for (_,t) in A.model.get_entities(3)])
            finally
                A.finalize()
                rm(path;force=true)
            end
        end
        fill="f = newv; Cylinder(f) = {0, -0.004, 0.01848, 0, 0.01236, 0, 0.00351};\n"
        male="m = newv; Cylinder(m) = {0, 0, 0, 0, 0, 0.02348, 0.00351};\n"
        for (tools,gmsh) in ((fill,[4.1858e-9,4.1419615e-8,4.36970907e-7]),
                             (male*fill,[4.185792e-9,4.1419659e-8,4.78390533e-7,
                                         8.67367532e-7]))
            names=occursin("m = newv",tools) ? "m" : "f"
            ms=fragment_volumes(COAX_BEND_PIN*tools*
                "BooleanFragments{ Volume{t}; Delete; }{ Volume{$names}; Delete; }\n")
            @test length(ms)==length(gmsh)
            length(ms)==length(gmsh) && @test ms≈sort(gmsh) rtol=5e-6
        end
        ms=fragment_volumes(COAX_BEND_FRAGMENT)
        gmsh=sort([1.02256076e-7,7.4213504e-8,3.89108578e-7,5.869698674e-6,
                   8.59680493e-7,1.4465344e-7,1.02256076e-7,8.6792064e-8,
                   1.19587615e-7,7.4213504e-8,5.07495327e-7,8.6792064e-8,
                   1.19587615e-7])
        @test length(ms)==13
        # The fill and the shield split their 3e-11 m³ interface
        # differently from Gmsh (6.5e-5 and 8e-6), as before.
        length(ms)==13 && @test all(abs.(ms.-gmsh)./gmsh.<1e-4)
    end
end

# A Boolean that fails inside an opened script must not leave its operands
# standing for the caller to count: with a section fit stopped short, the
# pin x fill fragment returned 2 volumes for 3. As upstream's API
# (General.AbortOnError = 2), `open` and `merge` throw the first error and
# leave the session as it was; a script setting the option to 0 continues.
@testset "A failed Boolean in an opened script throws" begin
    mktempdir() do dir
        script="SetFactory(\"OpenCASCADE\");\nBox(1)={0,0,0,1,1,1};\n"*
            "BooleanUnion{ Volume{1}; Delete; }{ Volume{7}; Delete; }\n"*
            "Box(2)={2,0,0,1,1,1};\n"
        failing=joinpath(dir,"failing.geo");write(failing,script)
        lenient=joinpath(dir,"lenient.geo")
        write(lenient,"General.AbortOnError=0;\n"*script)
        A.initialize()
        try
            A.option("General.Terminal",0)
            models=A.model.list()
            @test_throws ArgumentError A.open(failing)
            @test A.model.list()==models && isempty(A.model.get_entities(3))
            @test_throws ArgumentError A.merge(failing)
            @test isempty(A.model.get_entities(3))
            A.open(lenient)
            @test A.model.get_entities(3)==[(3,1),(3,2)]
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

# Solids whose faces only touch, and sections running beside a sphere's
# poles. Interpreted these take tens of minutes: compiled runs only.

# The ball joint of a coax pin (mm scale), united one operand at a time: a
# rod along z ends in a ball, and a rod along y leaves from its centre,
# whose section with the ball is a ring traced across the rod's seam. One
# closed solid with Gmsh 4.15.2's five faces and volume (the same unions
# there; the fitted sections hold it to 1e-7).
@testset "Ball joint between two rods" begin
    if Base.JLOptions().compile_enabled==1
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_cylinder(0,0,0,0,0,0.01848,0.00152;tag=1)
            occ.add_sphere(0,0,0.01848,0.002;tag=2)
            occ.add_cylinder(0,0,0.01848,0,0.00836,0,0.00152;tag=3)
            pin,_=occ.fuse([(3,1)],[(3,2)])
            out,_=occ.fuse(pin,[(3,3)])
            occ.synchronize()
            @test length(out)==1
            @test length(A.model.get_entities(2))==5
            @test occ.get_mass(only(out)...)≈2.0399335692897244e-7 rtol=1e-7
            # closed but for the ball's degenerate pole edge
            faces=A.model.get_boundary(out,false,true,false)
            open=A.model.get_boundary(faces,true,true,false)
            @test all(c->occ.get_mass(1,abs(c[2]))<1e-12,open)
        finally
            A.finalize()
        end
    end
end

# A cylinder inscribed in a box touches four of its side faces along a line
# each and the sides of its top and bottom faces at a point each. The cut
# leaves four corner solids that meet only along the tangent lines; it
# failed ("Curve[25] must occur once on each of two distinct surfaces (found
# 4 occurrences on 4 surfaces)"), and so did the fragments. The fuse came
# back with the four corners of the top face as one face pinched at the
# tangent points. Counts (points, curves, surfaces, volumes), output tags
# and masses are Gmsh 4.15.2's for the same calls.
@testset "OCC Booleans of a cylinder inscribed in a box" begin
    if Base.JLOptions().compile_enabled==1
        q=1-pi/4
        for (op,counts,masses) in ((:cut,(16,32,20,4),fill(q,4)),
                                   (:fuse,(18,32,16,1),[4+pi]),
                                   (:intersect,(8,12,6,1),[pi]),
                                   (:fragment,(18,36,26,7),[q,q,pi,q,q,pi/2,pi/2]))
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                occ.add_box(0,0,0,2,2,1)
                occ.add_cylinder(1,1,-0.5,0,0,2,1)
                out,_=getproperty(occ,op)([(3,1)],[(3,2)])
                occ.synchronize()
                @test out==[(3,k) for k in eachindex(masses)]
                @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==counts
                @test [occ.get_mass(3,t) for (_,t) in out]≈masses rtol=1e-12
                # each result solid is closed by its own faces
                for v in out
                    faces=A.model.get_boundary([v],false,true,false)
                    @test isempty(A.model.get_boundary(faces,true,true,false))
                end
            finally
                A.finalize()
            end
        end
    end
end

# A ball inscribed in a box touches each face at one point, among them the
# ends and the middle of its seam: the containment vote over those three
# points took the cavity for a solid outside the box (the cut returned
# volumes 8 and −4.19). A ball inside a cylinder tangent at its equator cuts
# it into two halves meeting along that circle, which joined into one solid
# with a cavity touching its wall: the four faces on the circle pair by
# their order around it. Outputs, masses and (for the cylinder) entity
# counts are Gmsh 4.15.2's.
@testset "OCC Booleans of a ball touching its container" begin
    if Base.JLOptions().compile_enabled==1
        ball=4pi/3
        box(occ)=(occ.add_box(-1,-1,-1,2,2,2),occ.add_sphere(0,0,0,1))
        tube(occ)=(occ.add_cylinder(0,0,-2,0,0,4,1),occ.add_sphere(0,0,0,1))
        for (build,op,expected,masses,counts) in (
                (box,:cut,[(3,1)],[8-ball],nothing),
                (box,:fragment,[(3,3),(3,2)],[8-ball,ball],nothing),
                (tube,:cut,[(3,1),(3,2)],[ball,ball],(5,9,6,2)),
                (tube,:fragment,[(3,3),(3,4),(3,2)],[ball,ball,ball],(5,9,6,3)))
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                a,b=build(occ)
                out,_=getproperty(occ,op)([(3,a)],[(3,b)])
                occ.synchronize()
                @test out==expected
                @test [occ.get_mass(3,t) for (_,t) in out]≈masses rtol=1e-9
                counts===nothing ||
                    @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==counts
                # closed but for the ball's pole edges (length 4e-16 here as
                # in Gmsh), which its face uses once
                for v in out
                    faces=A.model.get_boundary([v],false,true,false)
                    open=A.model.get_boundary(faces,true,true,false)
                    @test all(c->occ.get_mass(1,abs(c[2]))<1e-12,open)
                end
            finally
                A.finalize()
            end
        end
    end
end

# A ball centred d inside a box face that is parallel to its polar axis: the
# section circle passes d from both poles. On the sphere's chart it is traced
# as a ring, which started one grid column before the seam crossing beside
# the south pole, 6.5e-6 away in space for d = 1e-4. The end anchoring
# welded that start onto the crossing, and the piece between them became a
# loop the face split could not sample ("could not sample a Boolean wiring
# region"). Outputs, surfaces and volumes are Gmsh 4.15.2's. Gmsh has one
# point and one curve fewer: OpenCASCADE's circle happens to start on the
# seam crossing, where the traced ring keeps a start vertex of its own.
# Masses are the closed forms of the two caps, to the trace's fit.
@testset "OCC fragment of a ball whose section passes beside its poles" begin
    if Base.JLOptions().compile_enabled==1
        r=0.25
        for d in (5e-4,1e-4,1e-5)
            A.initialize()
            try
                A.option("General.Terminal",0)
                occ=A.model.occ
                box=occ.add_box(0,0,0,1,1,1)
                ball=occ.add_sphere(1-d,0.5,0.5,r)
                out,_=occ.fragment([(3,box)],[(3,ball)])
                occ.synchronize()
                h=r-d
                outside=π*h^2*(3r-h)/3
                inside=4π*r^3/3-outside
                @test out==[(3,1),(3,2),(3,3)]
                @test Tuple(length(A.model.get_entities(k)) for k in 0:3)==(13,20,10,3)
                @test [occ.get_mass(3,t) for (_,t) in out]≈
                    [1-inside,inside,outside] rtol=2e-8
                # closed but for the ball's degenerate pole edges
                for v in out
                    faces=A.model.get_boundary([v],false,true,false)
                    open=A.model.get_boundary(faces,true,true,false)
                    @test all(c->occ.get_mass(1,abs(c[2]))<1e-12,open)
                end
            finally
                A.finalize()
            end
        end
    end
end

# The ball joint united in one operation: the rod's rim and the cross rod's
# rim cross on the ball where the two rods meet it, three operands' faces
# meeting inside all three. Nothing cut the sections there and the union
# left "Curve[17] must occur once on each of two distinct surfaces". Its
# volume is exact by inclusion-exclusion (the rods' common part inside the
# ball integrated to 1e-15); Gmsh 4.15.2's one-step union is 7e-6 short.
# The joint then extends with a thicker coaxial rod, as in a coax pin: the
# ball's face of the joint carries a fitted rim ending 1.7e-7 off the exact
# one in its chart, and that face's wire fell apart in the second union.
@testset "Ball joint united in one operation, then extended" begin
    if Base.JLOptions().compile_enabled==1
        A.initialize()
        try
            A.option("General.Terminal",0)
            occ=A.model.occ
            occ.add_cylinder(0,0,0,0,0,0.01848,0.00152;tag=1)
            occ.add_sphere(0,0,0.01848,0.002;tag=2)
            occ.add_cylinder(0,0,0.01848,0,0.00836,0,0.00152;tag=3)
            pin,_=occ.fuse([(3,1)],[(3,2),(3,3)])
            occ.synchronize()
            joint=2.039933578732133e-7
            @test length(pin)==1
            @test occ.get_mass(only(pin)...)≈joint rtol=1e-7
            @test length(A.model.get_entities(2))==5
            occ.add_cylinder(0,0.00836,0.01848,0,0.013,0,0.00225;tag=10)
            out,_=occ.fuse(pin,[(3,10)])
            occ.synchronize()
            @test length(out)==1
            @test occ.get_mass(only(out)...)≈joint+π*0.00225^2*0.013 rtol=1e-7
            # closed but for the ball's degenerate pole edge
            faces=A.model.get_boundary(out,false,true,false)
            open=A.model.get_boundary(faces,true,true,false)
            @test all(c->occ.get_mass(1,abs(c[2]))<1e-12,open)
        finally
            A.finalize()
        end
    end
end

# A tee of a cylinder and a branch from its axis. With radii equal to 1e-12
# the section is the two ellipses of equal radii, crossing where the
# cylinders touch; the branch's seam pierced the main cylinder 4.2e-9 from
# that point, the ellipses were tied to the pierce, and at the origin the
# fuse stopped with "Curve[6] geometry is inconsistent with its endpoints"
# (at an offset of 100 it already matched Gmsh). Radii 1e-8 apart give a
# section whose two branches pass 8.5e-7 apart where the cylinders nearly
# touch, within the reach of the trace's end anchoring: refused, and the
# model is unchanged (1e-7 apart they are cut, above).
# Unequal radii below a millimetre failed outright: a fitted section's end
# 3.4e-4 above the branch's bottom circle was anchored onto it in uv.
@testset "Tees of near-equal and of sub-millimetre cylinders" begin
    if Base.JLOptions().compile_enabled==1
        function simpson(f,a,b,n=2000)
            h=(b-a)/n;s=f(a)+f(b)
            for i in 1:n-1
                s+=(isodd(i) ? 4 : 2)*f(a+i*h)
            end
            return s*h/3
        end
        # the branch's part inside the main cylinder of radius R ≥ r
        common(R,r)=4*simpson(t->sqrt(R^2-r^2*sin(t)^2)*r^2*cos(t)^2,0,π/2)
        tee(r,R)=6r*π*R^2+3r*π*r^2-common(R,r)
        function fuse(r,R,o=0.0)
            A.initialize()
            A.option("General.Terminal",0)
            occ=A.model.occ
            a=occ.add_cylinder(o,o-3r,o,0,6r,0,R)
            b=occ.add_cylinder(o,o,o,0,0,3r,r)
            return occ,a,b
        end
        try
            occ,a,b=fuse(0.003,0.003*(1+1e-12))
            out,_=occ.fuse([(3,a)],[(3,b)])
            occ.synchronize()
            @test length(out)==1
            @test occ.get_mass(only(out)...)≈(9π-8/3)*0.003^3 rtol=1e-9
        finally
            A.finalize()
        end
        try
            occ,a,b=fuse(0.003,0.003*(1+1e-8))
            before=[length(occ.get_entities(d)) for d in 0:3]
            @test_throws "nearly touch" occ.fuse([(3,a)],[(3,b)])
            @test [length(occ.get_entities(d)) for d in 0:3]==before
        finally
            A.finalize()
        end
        for (r,R) in ((3e-4,4.5e-4),(3e-6,3.03e-6))
            try
                occ,a,b=fuse(r,R)
                out,_=occ.fuse([(3,a)],[(3,b)])
                occ.synchronize()
                @test length(out)==1
                @test occ.get_mass(only(out)...)≈tee(r,R) rtol=1e-8
            finally
                A.finalize()
            end
        end
        # At offset 100 the fitted curve's roundoff allowance used to
        # project the branch intersection onto the bottom cap.
        for ratio in (1.001,1.01,1.1,1.5)
            r=3e-6
            R=r*ratio
            try
                occ,a,b=fuse(r,R,100.)
                out,_=occ.fuse([(3,a)],[(3,b)])
                occ.synchronize()
                @test length(out)==1
                @test occ.get_mass(only(out)...)≈tee(r,R) rtol=1e-7
                faces=A.model.get_boundary(out,false,true,false)
                @test isempty(A.model.get_boundary(faces,true,true,false))
            finally
                A.finalize()
            end
        end
    end
end
end
