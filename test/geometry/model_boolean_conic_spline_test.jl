# Boolean engine support for ellipse and B-spline edge records —
# `_brep_edge_curve` accepts the `occ=:ellipse` family and imported
# `occ=:copied_curve` NURBS evaluators, pcurve machinery covers
# `ellips2d`/`spl2d`, and the mixed-dimensional engine materializes
# ellipse-arc result edges. Genuinely unrepresentable records and
# unsupported surface pairs still reject atomically by name.

using Test
using Tessella
const A=Tessella.API
const M=Tessella.Model

const _FIX=joinpath(@__DIR__,"..","fixtures")

_errtext(f)=(try;f();catch err;return sprint(showerror,err);end;"")
_ueq(a,b,rt=1e-12)=all(abs.(collect(a).-collect(b)).<=rt*max(1.0,maximum(abs,collect(b))))

@testset "A swept section fits its original parameter interval" begin
    helix(t)=((cos(t),sin(t),t),(-sin(t),cos(t),1.),(-cos(t),-sin(t),0.))
    fit=M._occ_hermite_spline(helix,0.,6.,1.e-9)
    @test maximum(maximum(abs.(nurbs_eval(fit,t).-helix(t)[1]))
                  for t in range(0.,6.;length=201)) <= 1.e-9

    # Subdivision must make progress even when the interval is only
    # one floating-point step wide. Bound the calls if this regresses.
    calls=Ref(0)
    function short_line(t)
        calls[]+=1
        calls[]<=10 || error("subdividing an interval without a midpoint")
        return ((t-1.,0.,0.),(1.,0.,0.),(0.,0.,0.))
    end
    hi=nextfloat(1.)
    segment=M._occ_hermite_spline(short_line,1.,hi,1.e-25)
    @test nurbs_eval(segment,1.)==(0.,0.,0.)
    @test nurbs_eval(segment,hi)==(hi-1.,0.,0.)

    # Translating x far from zero must not force endless refinement of
    # the other coordinates, whose precision remains unchanged.
    calls[]=0
    function distant(t)
        calls[]+=1
        calls[]<=100 || error("refining below coordinate precision")
        return ((1.e9+0.123t,sin(t),0.),(0.123,cos(t),0.),(0.,-sin(t),0.))
    end
    translated=M._occ_hermite_spline(distant,0.,1.,1.e-9)
    @test maximum(abs(nurbs_eval(translated,t)[2]-sin(t)) for t in 0:.01:1)<=1.e-9
end

@testset "Boolean edge extraction — ellipse and copied curves" begin
    A.initialize()
    try
        occ=A.model.occ
        e=occ.add_ellipse(0.0,0.0,0.0,1.4,0.8)
        pa=[occ.add_point(x,y,0.0) for (x,y) in
            ((0.0,0.0),(1.0,0.3),(2.0,-0.2),(3.0,0.5))]
        bs=occ.add_bspline(pa)
        occ.synchronize()
        m=A._with_model(identity)

        ce,t0,t1=M._brep_edge_curve(m,e)
        @test ce.kind===:ellipse
        @test ce.rx≈1.4 && ce.ry≈0.8
        @test _ueq(ce.c,(0.0,0.0,0.0))
        @test t0≈0.0 && t1≈2π
        @test _ueq(M._brep_curve_eval(ce,0.0),(1.4,0.0,0.0))
        @test _ueq(M._brep_curve_eval(ce,π/2),(0.0,0.8,0.0))

        cb,bt0,bt1=M._brep_edge_curve(m,bs)
        @test cb.kind===:bspline
        @test M._brep_curve_eval(cb,0.5*(bt0+bt1)) ==
            M._model_occ_curve_d2(cb.curve,0.5*(bt0+bt1))[1]

        # a genuinely unrepresentable record keeps the named rejection
        ctag=maximum(keys(m.curve_geometry))+1
        m.curves[ctag]=m.curves[e]
        m.curve_geometry[ctag]=(occ=:bezier,)
        err=_errtext(()->M._brep_edge_curve(m,ctag))
        @test occursin("_brep_edge_curve: unsupported curve record",err)
    finally
        A.finalize()
    end
end

@testset "Boolean pcurve machinery — ellips2d and spl2d" begin
    pc=(ellips2d=((0.0,0.0),(1.0,0.0),1.4,0.8),)
    tol=1e-9
    ev(t)=M._brep_pc_eval(pc,t)
    crossings(pc,pu,pv)=M._brep_chain_crossings(_->pc,_->(0.0,2π),1,pu,pv,tol)
    @test _ueq(ev(0.0),(1.4,0.0))
    @test ev(π/2)[2]≈0.8

    # ray parity: inside odd, outside even (an outside ray hits a closed
    # conic twice)
    for (pu,pv,inside) in ((0.0,0.0,true),(2.0,0.0,false),(0.0,0.5,true),
                           (0.0,0.9,false),(-2.0,0.3,false))
        @test isodd(crossings(pc,pu,pv))==inside
    end

    # section-line × ellipse intersections invert onto the line's parameter
    sec=(lin2d=((1.0,0.0),(0.0,1.0)),)
    its=M._brep_pc_intersect(sec,pc,0.0,2π,tol)
    ey=0.8*sqrt(1-1/1.96)
    @test length(its)==2 && all(abs.(sort(abs.(its)).-ey).<1e-6)

    # Green's-theorem arc area: the full period is the ellipse area
    @test M._brep_pc_arc_area(pc,0.0,2π)≈π*1.4*0.8
    @test _ueq(M._brep_pc_urange(pc,0.0,2π),(-1.4,1.4))

    # inversion, flip, affine reparam
    s=M._brep_pc_param(pc,(1.0,ey),0.0,2π,tol)
    @test s!==nothing && abs(ev(s)[1]-1.0)<1e-7 && abs(ev(s)[2]-ey)<1e-7
    # near/param must use the ABSOLUTE conic level — a point deep inside
    # the disk is neither near the locus nor invertible onto it (the
    # signed level is negative there and once passed the band check)
    circ=(circ2d=((0.0,0.0),(1.0,0.0),1.0),)
    @test !M._brep_pc_near(circ,0.0,2π,(0.0,0.0),1e-7)
    @test M._brep_pc_param(circ,(0.0,0.0),0.0,2π,tol)===nothing
    @test !M._brep_pc_near(pc,0.0,2π,(0.0,0.0),1e-7)
    @test M._brep_pc_param(pc,(0.0,0.0),0.0,2π,tol)===nothing
    pf=M._brep_flip_pc(pc,"test")
    @test _ueq(M._brep_pc_eval(pf,-0.7),ev(0.7))
    pq,neg=M._brep_pc_reparam(pc,1.0,π/2,tol,"test")
    @test !neg && _ueq(M._brep_pc_eval(pq,0.4),ev(0.4+π/2))
    # an axis-mismatched phase map falls back to a spl2d carrier
    pb,negb=M._brep_pc_reparam(pc,1.0,0.3,tol,"test")
    @test !negb && hasproperty(pb,:spl2d) &&
          _ueq(M._brep_pc_eval(pb,0.4),ev(0.7),3e-4)

    # spl2d pcurve through the same machinery (PCHIP fit of the ellipse)
    ts=[2π*i/16 for i in 0:16]
    sp=(spl2d=M._pchip_bspline_2d(ts,[ev(t) for t in ts]),)
    @test isodd(crossings(sp,0.0,0.0))
    @test crossings(sp,2.0,0.0)==0
    # a joint level with the point, where rounding puts its two ends on either side
    for gap in (-1e-12,-2e-16,0.0,2e-16,1e-12), turn in (false,true)
        knots,degree,poles=M._pchip_bspline_2d(ts,[ev(turn ? -t : t) for t in ts])
        poles[end]=(poles[end][1],poles[end][2]+gap)
        oval=(spl2d=(knots,degree,poles),)
        @test [isodd(crossings(oval,u,0.0)) for u in (-2.0,-1.0,0.0,1.0,2.0)]==[false,true,true,true,false]
        halves=[((ellips2d=((0.0,0.0),(1.0,0.0),1.4,0.8),),0.0,1π),
                ((ellips2d=((0.0,gap),(1.0,0.0),1.4,0.8),),1π,2π)]
        turn && (halves=[(pc,b,a) for (pc,a,b) in reverse(halves)])
        @test [isodd(M._brep_chain_crossings(i->halves[i][1],i->halves[i][2:3],2,u,0.0,tol)) for u in (-2.0,0.0,2.0)]==[false,true,false]
    end
    # the sides of a square, listed head to tail and backwards
    corners=((0.0,0.0),(1.0,0.0),(1.0,1.0),(0.0,1.0))
    for order in (1:4,4:-1:1), (u,v,inside) in ((0.5,0.5,true),(-0.5,0.5,false),(1.5,0.5,false),(-0.5,0.0,false),(-0.5,1.0,false))
        side(i)=(k=order[i];a=corners[k];(lin2d=(a,corners[mod1(k+1,4)].-a),))
        @test isodd(M._brep_chain_crossings(side,_->(0.0,1.0),4,u,v,tol))==inside
    end
    @test abs(M._brep_pc_arc_area(sp,0.0,2π)-π*1.4*0.8)<1e-2
    @test M._brep_pc_urange(sp,0.0,2π)[2]≈1.4 atol=1e-6
    spf=M._brep_flip_pc(sp,"test")
    @test _ueq(M._brep_pc_eval(spf,-1.0),M._brep_pc_eval(sp,1.0))
    spp=M._brep_pc_param(sp,M._brep_pc_eval(sp,1.0),0.0,2π,tol)
    @test spp≈1.0 atol=1e-7
end

@testset "occ.intersect — elliptical disk clipped by a box slab" begin
    A.initialize()
    try
        occ=A.model.occ
        # 1.4×0.8 disk at z=0 ∩ slab |x|≤1: the result boundary carries
        # ellipse arcs; the enclosed area is analytic.
        d=occ.add_disk(0.0,0.0,0.0,1.4,0.8)
        occ.add_box(-1.0,-2.0,-1.0,2.0,4.0,2.0)
        occ.synchronize()
        out,_=occ.intersect([(2,d)],[(3,1)])
        occ.synchronize()
        @test out==[(2,d)]
        rx,ry=1.4,0.8
        expected=2*ry*(sqrt(1-1/rx^2)+rx*asin(1/rx))
        @test occ.get_mass(2,d)≈expected rtol=1e-9
        # the result face wires still reference ellipse edge pieces
        m=A._with_model(identity)
        stags=A.model.get_entities(2)
        @test length(stags)==1
        sg=m.surface_geometry[stags[1][2]]
        kinds=Set{Symbol}()
        for pcs in values(sg.pcurves), ent in (pcs.fwd,pcs.rev)
            ent===nothing && continue
            inner=hasproperty(ent,:neg2d) ? ent.neg2d[1] : ent
            push!(kinds,first(propertynames(inner)))
        end
        @test :ellips2d in kinds && :lin2d in kinds
    finally
        A.finalize()
    end
end

@testset "B-spline edge pcurve synthesis on a plane record" begin
    A.initialize()
    try
        occ=A.model.occ
        # `_brep_pc_on_surface`'s `_brep_synth_pcurve` branch: a planar
        # non-rational B-spline projects its poles into the plane frame,
        # giving an exact spl2d pcurve evaluated against the 3-D trace
        pa=[occ.add_point(x,y,0.0) for (x,y) in
            ((0.2,0.1),(0.6,0.8),(1.1,0.2),(1.4,0.6))]
        bs=occ.add_bspline(pa)
        occ.synchronize()
        m=A._with_model(identity)
        crv,t0,t1=M._brep_edge_curve(m,bs)
        sg=(occ=:plane,center=(0.0,0.0,0.0),axis=(0.0,0.0,1.0),
            X=(1.0,0.0,0.0),Y=(0.0,1.0,0.0),reversed=false,
            pcurves=Dict{Int,NamedTuple}())
        pc,neg=M._brep_pc_on_surface(sg,crv,t0,t1,1e-9,"test")
        @test !neg && hasproperty(pc,:spl2d)
        for s in range(t0,t1,length=9)
            p3=M._brep_curve_eval(crv,s)
            uv=M._brep_pc_eval(pc,s)
            @test uv[1]≈p3[1] atol=1e-12
            @test uv[2]≈p3[2] atol=1e-12
        end
    finally
        A.finalize()
    end
end

@testset "occ.intersect — coincident sheets: ellipse disk vs rectangle" begin
    A.initialize()
    try
        occ=A.model.occ
        # coincident z=0 sheets: the 2×2 rectangle's corners sit outside
        # the 1.4×0.8 ellipse, so the overlap is the slab-clipped lens —
        # 2 ellipse arcs joined by 2 chords, analytic area
        d=occ.add_disk(0.0,0.0,0.0,1.4,0.8)
        r=occ.add_rectangle(-1.0,-1.0,0.0,2.0,2.0)
        occ.synchronize()
        out,_=occ.intersect([(2,d)],[(2,r)])
        occ.synchronize()
        @test length(out)==1
        @test occ.get_mass(2,out[1][2])≈
            2*0.8*(sqrt(1-1/1.96)+1.4*asin(1/1.4)) rtol=1e-9
    finally
        A.finalize()
    end
    A.initialize()
    try
        occ=A.model.occ
        # and the reverse: a wide rectangle swallows the ellipse whole —
        # the intersection is the full disk with its ellipse boundary
        d=occ.add_disk(0.0,0.0,0.0,1.4,0.8)
        r=occ.add_rectangle(-3.0,-3.0,0.0,6.0,6.0)
        occ.synchronize()
        out,_=occ.intersect([(2,d)],[(2,r)])
        occ.synchronize()
        @test length(out)==1
        @test occ.get_mass(2,out[1][2])≈π*1.4*0.8 rtol=1e-9
    finally
        A.finalize()
    end
end

@testset "occ.fragment — tensor B-spline face fragmented by box" begin
    A.initialize()
    try
        occ=A.model.occ
        # imported trimmed B-spline surface × a box's six plane faces —
        # the tensor_bspline×plane pair sections the face on each plane's
        # zero level set and emits same-parameter section curves.
        v=occ.import_shapes(joinpath(_FIX,"iges_occ_trimmed_bspline.igs"))
        occ.synchronize()
        (x0,y0,z0,x1,y1,z1)=occ.get_bounding_box(v[1][1],v[1][2])
        pad=max(x1-x0,y1-y0)/4
        occ.add_box(x0+0.1*(x1-x0),y0-pad,z0-pad,
                    0.4*(x1-x0),y1-y0+2pad,z1-z0+2pad)
        occ.synchronize()
        out,_=occ.fragment([(v[1][1],v[1][2])],[(3,1)])
        occ.synchronize()
        # the pair no longer rejects — both operands survive as fragments
        @test (3,1) in out
        ents=occ.get_entities()
        @test count(e->e[1]==2,ents)>=7
    finally
        A.finalize()
    end
end

@testset "Boolean face sections — tensor patch × analytic partners" begin
    A.initialize()
    try
        occ=A.model.occ
        # mildly wavy 4×4 B-spline sheet over [0,2.1]² × z≤0.15, pierced
        # by each analytic primitive — the marching-squares contour and
        # the Hermite-fitted same-parameter pcurves must ride both
        # surfaces within the fit tolerance.
        tags=Int[]
        for j in 0:3, i in 0:3
            x,y=i*0.7,j*0.7
            push!(tags,occ.add_point(x,y,0.15*sin(π*x)*sin(π*y)))
        end
        occ.add_bspline_surface(tags,4)
        occ.add_sphere(1.05,1.05,0.0,0.9)
        occ.add_cylinder(0.4,0.4,-1.0,0.0,0.0,3.0,0.5)
        occ.add_cone(1.5,0.5,-0.5,0.0,0.0,2.0,0.7,0.2)
        occ.add_torus(1.05,1.05,0.0,0.8,0.25)
        occ.synchronize()
        m=A._with_model(identity)
        tsg=nothing
        sgs=Dict{Symbol,NamedTuple}()
        for sg in values(m.surface_geometry)
            k=get(sg,:occ,nothing)
            k in (:tensor_bspline,:tensor_bezier) && (tsg=sg)
            k in (:sphere,:cylinder,:cone,:torus) &&
                !haskey(sgs,k) && (sgs[k]=sg)
        end
        @test tsg!==nothing
        @test length(sgs)==4
        # the tracer asks for the distance and its gradient at some ten thousand points
        bytes(f,P)=(f(P);@allocated f(P))
        for kind in (:sphere,:cylinder,:cone,:torus)
            sgB=sgs[kind]
            fld,grd=M._brep_partner_field(sgB)
            @test bytes(fld,(0.4,-0.3,0.2))==0==bytes(grd,(0.4,-0.3,0.2))
            step=1e-6 .*grd((0.4,-0.3,0.2))
            @test fld((0.4,-0.3,0.2).+step)-fld((0.4,-0.3,0.2).-step)≈2e-6 rtol=1e-6
            secs=M._brep_face_sections((sg=tsg,),(sg=sgB,),"test")
            @test !isempty(secs)
            for s in secs
                kn=s.curve.g.curve.curve.knots
                t0,t1=kn[1],kn[end]
                md=0.0
                for i in 0:20
                    tt=fma(t1-t0,i/20,t0)
                    p=M._brep_curve_eval(s.curve,tt)
                    md=max(md,abs(fld(p)))
                end
                # the section curve stays on the partner surface —
                # the fitted pcurves share the section parameter, so the
                # mid-span lifts name the same contour point
                @test md<5e-6
                tm=(t0+t1)/2
                PA=M._brep_surface_eval(tsg,M._brep_pc_eval(s.pcA,tm)...)
                PB=M._brep_surface_eval(sgB,M._brep_pc_eval(s.pcB,tm)...)
                @test M._b3dist(PA,PB)<5e-6
            end
        end
    finally
        A.finalize()
    end
end

@testset "Boolean face sections — analytic × analytic pairs" begin
    A.initialize()
    try
        occ=A.model.occ
        # mutually piercing analytic primitives covering the formerly
        # unsupported pairs — the generic level-set section traces the
        # contour on the better-conditioned chart, unwraps periodic
        # parameters, and emits shared-parameter fitted pcurves.
        occ.add_sphere(0.0,0.0,0.0,1.2)
        occ.add_cone(0.3,0.0,-0.7,0.0,0.0,1.6,0.5,0.95)
        occ.add_cylinder(0.0,0.0,-1.0,0.0,0.0,2.4,0.55)
        occ.add_torus(0.55,0.0,0.0,0.9,0.3)
        occ.synchronize()
        m=A._with_model(identity)
        sgs=NamedTuple[]
        for sg in values(m.surface_geometry)
            get(sg,:occ,nothing) in (:sphere,:cone,:cylinder,:torus) &&
                push!(sgs,sg)
        end
        @test length(sgs)>=4
        by=Dict(s.occ=>s for s in sgs)
        for (ka,kb) in ((:sphere,:cone),(:cone,:cylinder),
                        (:torus,:cylinder),(:sphere,:torus))
            sa,sb=by[ka],by[kb]
            fld,_=M._brep_partner_field(sb)
            secs=M._brep_face_sections((sg=sa,),(sg=sb,),"test")
            @test !isempty(secs)
            for s in secs
                kn=s.curve.g.curve.curve.knots
                t0,t1=kn[1],kn[end]
                md=0.0
                for i in 0:20
                    tt=fma(t1-t0,i/20,t0)
                    p=M._brep_curve_eval(s.curve,tt)
                    md=max(md,abs(fld(p)))
                end
                @test md<5e-6
                tm=(t0+t1)/2
                PA=M._brep_surface_eval(sa,M._brep_pc_eval(s.pcA,tm)...)
                PB=M._brep_surface_eval(sb,M._brep_pc_eval(s.pcB,tm)...)
                @test M._b3dist(PA,PB)<5e-6
            end
        end
    finally
        A.finalize()
    end
end

@testset "occ.boolean — sphere × cone all four operations materialize" begin
    # Upstream Gmsh 4.15.2 on this fixture: cut/fuse/intersect each emit
    # one volume, fragment emits three. The generic level-set section
    # crosses the sphere's periodic-u seam; the fitted pcurve endpoints
    # must lift into each piece's u band (not the canonical band) and the
    # closed-carrier merge must not join across the evaluator's domain
    # wrap — both regressions produced dangling/one-edge wires here.
    A.initialize()
    try
        occ=A.model.occ
        occ.add_sphere(0.0,0.0,0.0,1.2)
        occ.add_cone(0.3,0.0,-0.7,0.0,0.0,1.6,0.5,0.95)
        occ.synchronize()
        for (op,want) in ((occ.cut,1),(occ.fuse,1),
                          (occ.intersect,1),(occ.fragment,3))
            out,_=op([(3,1)],[(3,2)];removeObject=false,removeTool=false)
            @test length(out)==want
            for (_,t) in out
                # materialized volume evaluates a finite bounding box —
                # a dropped/merged section would leave a degenerate loop
                bb=collect(occ.get_bounding_box(3,t))
                @test all(isfinite,bb)
                @test bb[4]-bb[1]>0.1 && bb[5]-bb[2]>0.1 &&
                      bb[6]-bb[3]>0.1
            end
        end
    finally
        A.finalize()
    end
end

@testset "occ.fuse — sphere × cone unifies the seam-split lateral face" begin
    # Gmsh 4.15.2 on this fixture binds the fused volume with THREE
    # boundary faces: the sphere piece, the cone's top-disc crescent, and
    # ONE cone-lateral band — OCC unifies the two pieces the canonical
    # periodic-u chart split across its seam (they share a seam edge and
    # tile one contiguous uv patch). Tessella previously emitted the two
    # pieces separately (4 faces); `_brep_merge_union_faces` now unwraps
    # member charts onto one domain so the shared seam arcs cancel and
    # the band materializes as a single face.
    A.initialize()
    try
        occ=A.model.occ
        occ.add_sphere(0.0,0.0,0.0,1.2)
        occ.add_cone(0.3,0.0,-0.7,0.0,0.0,1.6,0.5,0.95)
        occ.synchronize()
        out,_=occ.fuse([(3,1)],[(3,2)];removeObject=false,removeTool=false)
        occ.synchronize()
        @test length(out)==1
        (_,t)=only(out)
        b=M.model_boundary(A._with_model(identity),[(3,t)],true,false,false)
        faces=sort!([t2 for (d2,t2) in b if d2==2])
        @test length(faces)==3
        kinds=sort!([get(A._with_model(identity).surface_geometry,
                         s,(occ=:?,)).occ for s in faces];by=String)
        @test kinds==[:cone,:plane,:sphere]
        # mass parity is preserved through the merge — the unified face
        # covers the union of its members' domains exactly once
        @test occ.get_mass(3,t)≈7.3999795 atol=1e-5
    finally
        A.finalize()
    end
end

# Numbers of points, curves, surfaces and volumes and the volumes' sizes in Gmsh 4.15.2.
@testset "two bodies around one axis or centre: $name" for (name,a,b,results) in (
        ("equal spheres",o->o.add_sphere(0,0,0,1),o->o.add_sphere(0,0,0,1),
            ((2,3,1,1),[4.188790205],(2,3,1,1),[4.188790205],(0,0,0,0),Float64[],(2,3,1,1),[4.188790205])),
        ("equal cones",o->o.add_cone(0,0,0,0,0,2,0.5,0.95),o->o.add_cone(0,0,0,0,0,2,0.5,0.95),
            ((2,3,3,1),[3.408628029],(2,3,3,1),[3.408628029],(0,0,0,0),Float64[],(2,3,3,1),[3.408628029])),
        ("equal tori",o->o.add_torus(0,0,0,1,0.3),o->o.add_torus(0,0,0,1,0.3),
            ((1,2,1,1),[1.776528792],(1,2,1,1),[1.776528792],(0,0,0,0),Float64[],(1,2,1,1),[1.776528792])),
        ("cylinders of one radius",o->o.add_cylinder(0,0,-1,0,0,3,0.5),o->o.add_cylinder(0,0,0,0,0,2,0.5),
            ((2,3,3,1),[2.35619449],(2,3,3,1),[1.570796327],(2,3,3,1),[0.785398163],
             (3,5,5,2),[1.570796327,0.785398163])),
        ("cones that cross",o->o.add_cone(0,0,0,0,0,2,0.5,1),o->o.add_cone(0,0,0,0,0,2,0.6,0.9),
            ((3,5,4,1),[3.858922976],(3,5,4,1),[3.387684078],(3,5,3,1),[0.277507351],
             (5,9,8,3),[0.277507351,3.387684078,0.193731547])),
        ("nested tori",o->o.add_torus(0,0,0,1,0.3),o->o.add_torus(0,0,0,1,0.25),
            ((1,2,1,1),[1.776528792],(1,2,1,1),[1.23370055],(2,4,2,1),[0.542828242],
             (2,4,2,2),[1.23370055,0.542828242])),
        ("nested spheres",o->o.add_sphere(0,0,0,1),o->o.add_sphere(0,0,0,0.6),
            ((2,3,1,1),[4.188790205],(2,3,1,1),[0.904778684],(4,6,2,1),[3.284011521],
             (4,6,2,2),[0.904778684,3.284011521])))
    occ=A.model.occ
    for (k,op) in enumerate((:fuse,:intersect,:cut,:fragment))
        A.initialize()
        try
            a(occ);b(occ);getproperty(occ,op)([(3,1)],[(3,2)]);occ.synchronize()
            @test Tuple(length(A.model.get_entities(d)) for d in 0:3)==results[2k-1]
            masses=Float64[occ.get_mass(3,t) for (_,t) in A.model.get_entities(3)]
            @test length(masses)==length(results[2k]) && isapprox(masses,results[2k];rtol=1e-9)
        finally
            A.finalize()
        end
    end
end

# The level of a fitted section is a projection onto a patch for each point, slowest far
# away from it, so an edge that no crossing can lie on asks for none.
@testset "a section asks for its level only next to an edge" begin
    asked=Ref(0)
    trace=M._hermite_bspline_2d([0.0,1.0],[(0.0,0.0),(1.0,0.0)],[(1.0,0.0),(1.0,0.0)])
    section=(spl2d=trace,lvl2d=M._BrepLevel(uv->(asked[]+=1;uv[2])))
    hits(u;turn=0.0)=(asked[]=0;sort(M._brep_pc_intersect(section,(circ2d=((u,0.0),(1.0,0.0),0.2),),
        0.0,2π,1e-9;pu=turn)))
    @test hits(0.5)≈[0.3,0.7] && asked[]>0
    @test isempty(hits(30.0)) && asked[]==0
    @test hits(0.5+2π;turn=2π)≈[0.3,0.7] && asked[]>0        # one turn of the chart further
end

# A short fitted section can need the spatial check at a chart crossing.
# Reversing a circular edge must leave the same hit inside the section.
@testset "spatial intersection on a reversed pcurve" begin
    trace=M._hermite_bspline_2d([0.0,0.01],[(0.001,0.995),(0.001,1.005)],[(0.0,1.0),(0.0,1.0)])
    section=(spl2d=trace,lvl2d=M._BrepLevel(uv->uv[1]))
    edge=(circ2d=((0.0,0.0),(1.0,0.0),1.0),)
    sec_crv=(kind=:line,o=(0.0,0.995,0.0),d=(0.0,1.0,0.0))
    for sign in (1.0,-1.0)
        edge_crv=(kind=:circle,c=(0.0,0.0,0.0),x=(1.0,0.0,0.0),y=(0.0,sign,0.0),r=1.0)
        pc=sign>0 ? edge : (neg2d=(edge,),)
        a,b=minmax(sign*π/4,sign*3π/4)
        @test M._brep_pc_intersect(section,pc,a,b,1e-9;sec_crv,edge_crv)≈[0.005]
    end
end

@testset "section grids respect narrow trims and unwrapped knots" begin
    knots=[0.,0.,0.,.375,.5,.5,.522,.75,1.,1.,1.]
    for (lo,hi,period,knot) in ((1/3,2/3,0.,.375),(.521,.523,0.,.522),
                               (.92,1.07,1.,1.),(-.2001,.081,1.,0.))
        grid=M._brep_msq_steps(knots,nothing,lo,hi,period)
        @test extrema(grid)==(lo,hi)
        @test knot in grid && all(diff(grid).>0)
    end
    @test length(M._brep_msq_steps(knots,nothing,.31,.32,0.))==25
    # An extruded ellipse has three rational spans in one turn.
    step=2π/3
    breaks=[k*step for k in 0:3]
    conic=M._ModelOCCConicReparam(breaks,fill(M._gm_tan(step/4),3))
    @test [M._occ_conic_reparam_inv(conic,t) for t in breaks]==breaks
    grid=M._brep_msq_steps(breaks,conic,0.,2π,2π)
    @test length(grid)==73 && all(>(0.08),diff(grid))
end

@testset "a closed section crosses the same seam only once" begin
    frame=(center=(0.,0.,0.),axis=(0.,0.,1.),X=(1.,0.,0.),Y=(0.,1.,0.),reversed=false)
    cylinder=(;frame...,occ=:cylinder,radius=1.,height=1.)
    plane=(;frame...,occ=:plane)
    ring=[(k*π/2,0.) for k in 0:3]
    push!(ring,ring[1])
    fit(pts)=M._brep_fit_section_pcs(cylinder,plane,(u,v)->(mod(u,2π),0.,true),
        pts,true,5e-10,"test";tuper=2π)
    original=fit(ring)
    @test all(>(0),diff(original[1]))
    @test original[2][end]==(2π,0.)
    for u in (2π,prevfloat(2π),nextfloat(2π))
        @test fit(insert!(copy(ring),2,(u,0.)))==original
        @test fit(insert!(copy(ring),length(ring),(u,0.)))==original
    end
end

# Two branches that cross on the border of a chart end there. Their grid line can lie
# beside the crossing, where another crossing next to it has taken it.
@testset "branches that cross on the border of a chart stay apart" begin
    f(u,v)=(v-0.5)^2-(0.37u)^2
    lines=collect(range(0.0,1.0,11))
    grid=M._BrepMsqGrid(lines,lines,[(u,v,0.0) for u in lines, v in lines],
        [f(u,v) for u in lines, v in lines],fill((NaN,NaN),11,11))
    for v in (0.5,0.5+1e-9)
        chains=M._brep_msq_trace(f,(u,v)->(u,v,true),grid,1e-12,"test";crossings=[(0.0,v)])
        @test length(chains)==2 && all(c->(0.0,0.5) in (c[1][1],c[1][end]),chains)
    end
end
