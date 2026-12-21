# `gmsh.model.occ` kernel-side BRepGProp measures — `get_mass` and
# `get_center_of_mass` on the bound kernel graph (unsynchronized, like
# upstream `OCC_Internals::getMass`/`getCenterOfMass`). Curve measures
# are per-record closed forms or Gauss-Legendre panel quadrature; faces
# use the plane shoelace with conic-segment corrections, quadric
# closed-form patch integrals, or NURBS tensor quadrature; solids use
# the compact `primitive` record, torus-sector Pappus integrals, or the
# divergence theorem over all-plane shells.
using Test

using Tessella
const A=Tessella.API

function _occ_setup()
    A.initialize()
    return A.model.occ
end

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

@testset "occ.get_mass / get_center_of_mass — curves" begin
    occ=_occ_setup()
    p1=occ.add_point(0.0,0.0,0.0); p2=occ.add_point(3.0,4.0,0.0)
    l=occ.add_line(p1,p2)
    @test occ.get_mass(1,l)≈5.0
    @test collect(occ.get_center_of_mass(1,l))≈[1.5,2.0,0.0]
    # Quarter arc: L=r·Δθ; centroid rides the bisector at r·sinc(Δθ/2).
    c0=occ.add_point(0.0,0.0,0.0)
    a=occ.add_point(1.0,0.0,0.0); b=occ.add_point(0.0,1.0,0.0)
    arc=occ.add_circle_arc(a,c0,b)
    @test occ.get_mass(1,arc)≈π/2
    @test collect(occ.get_center_of_mass(1,arc))≈[2/π,2/π,0.0] atol=1e-9
    # Full ellipse: quadrature recovers the elliptic-integral length and
    # the center centroid to panel accuracy.
    e=occ.add_ellipse(0.0,0.0,0.0,2.0,1.0)
    @test occ.get_mass(1,e)≈9.6884482245 atol=1e-6
    @test collect(occ.get_center_of_mass(1,e))≈[0.0,0.0,0.0] atol=1e-9
    # Half-ellipse: symmetric about the minor axis.
    ea=occ.add_ellipse(0.0,0.0,0.0,2.0,1.0;angle1=0.0,angle2=Float64(π))
    @test occ.get_mass(1,ea)≈4.8442241103 atol=1e-6
    cx,cy,_=occ.get_center_of_mass(1,ea)
    @test cx≈0.0 atol=1e-9
    @test 0.0<cy<1.0
    # Spline curves measure by per-knot-span quadrature; the symmetric
    # control polygon puts the centroid on x=1.5.
    pts=[occ.add_point(x,y,0.0) for (x,y) in ((0,0),(1,2),(2,2),(3,0))]
    bs=occ.add_bspline(pts)
    @test occ.get_mass(1,bs)>4.0
    cx2,_,_=occ.get_center_of_mass(1,bs)
    @test cx2≈1.5 atol=1e-9
end

@testset "occ.get_mass / get_center_of_mass — faces" begin
    occ=_occ_setup()
    # Unit square: shoelace area and polygon centroid.
    p=[occ.add_point(x,y,0.0) for (x,y) in ((0,0),(2,0),(2,2),(0,2))]
    ls=[occ.add_line(p[i],p[mod1(i+1,4)]) for i in 1:4]
    w=occ.add_wire(ls)
    f=occ.add_plane_surface([w])
    @test occ.get_mass(2,f)≈4.0
    @test collect(occ.get_center_of_mass(2,f))≈[1.0,1.0,0.0]
    # Square minus centered circular hole — the conic-segment shoelace
    # path keeps area |outer|−|hole| and the symmetric centroid.
    cp=[occ.add_point(1.5,1.0,0.0),occ.add_point(1.0,1.0,0.0),
        occ.add_point(0.5,1.0,0.0)]
    c1=occ.add_circle_arc(cp[1],cp[2],cp[3])
    c2=occ.add_circle_arc(cp[3],cp[2],cp[1])
    wh=occ.add_wire([c1,c2])
    fh=occ.add_plane_surface([w,wh])
    @test occ.get_mass(2,fh)≈4.0-π/4 atol=1e-9
    @test collect(occ.get_center_of_mass(2,fh))≈[1.0,1.0,0.0] atol=1e-9
end

@testset "occ.get_mass / get_center_of_mass — quadric faces" begin
    occ=_occ_setup()
    occ.add_cylinder(0.0,0.0,0.0,0.0,0.0,2.0,1.0)
    @test occ.get_mass(2,1)≈4.0π atol=1e-9   # lateral face
    @test collect(occ.get_center_of_mass(2,1))≈[0.0,0.0,1.0] atol=1e-9
    @test occ.get_mass(2,2)≈π atol=1e-9     # top cap
    @test collect(occ.get_center_of_mass(2,2))≈[0.0,0.0,2.0] atol=1e-9
    # Cone lateral A=π(r1+r2)·slant; centroid at h·(r1+2r2)/(3(r1+r2))
    # from the r1 base — the apex limit is h/3, cylinder limit h/2.
    occ.add_cone(0.0,0.0,0.0,0.0,0.0,3.0,2.0,1.0)
    @test occ.get_mass(2,4)≈3.0π*sqrt(10.0) atol=1e-9
    @test collect(occ.get_center_of_mass(2,4))≈
        [0.0,0.0,4.0/3] atol=1e-9
    occ.add_sphere(0.0,0.0,0.0,2.0)
    @test occ.get_mass(2,7)≈16.0π atol=1e-9
    @test collect(occ.get_center_of_mass(2,7))≈[0.0,0.0,0.0] atol=1e-9
    occ.add_torus(0.0,0.0,0.0,3.0,1.0)
    @test occ.get_mass(2,8)≈12.0π*π atol=1e-8
    @test collect(occ.get_center_of_mass(2,8))≈[0.0,0.0,0.0] atol=1e-9
end

@testset "occ.get_mass / get_center_of_mass — solids" begin
    occ=_occ_setup()
    b=occ.add_box(0.0,0.0,0.0,1.0,1.0,1.0)
    @test occ.get_mass(3,b)≈1.0
    @test collect(occ.get_center_of_mass(3,b))≈[0.5,0.5,0.5]
    b2=occ.add_box(0.0,0.0,0.0,2.0,1.0,1.0)
    @test occ.get_mass(3,b2)≈2.0
    @test collect(occ.get_center_of_mass(3,b2))≈[1.0,0.5,0.5]
    c=occ.add_cylinder(0.0,0.0,0.0,0.0,0.0,2.0,1.0)
    @test occ.get_mass(3,c)≈2.0π atol=1e-12
    @test collect(occ.get_center_of_mass(3,c))≈[0.0,0.0,1.0] atol=1e-12
    s=occ.add_sphere(1.0,2.0,3.0,2.0)
    @test occ.get_mass(3,s)≈32.0π/3 atol=1e-12
    @test collect(occ.get_center_of_mass(3,s))≈[1.0,2.0,3.0] atol=1e-12
    # Frustum r1=2,r2=1,h=3: V=7π; z̄=h(r1²+2r1r2+3r2²)/(4(r1²+r1r2+r2²)).
    k=occ.add_cone(0.0,0.0,0.0,0.0,0.0,3.0,2.0,1.0)
    @test occ.get_mass(3,k)≈7.0π atol=1e-12
    @test collect(occ.get_center_of_mass(3,k))≈[0.0,0.0,33.0/28] atol=1e-12
    t=occ.add_torus(0.0,0.0,0.0,3.0,1.0)
    @test occ.get_mass(3,t)≈6.0π*π atol=1e-10
    @test collect(occ.get_center_of_mass(3,t))≈[0.0,0.0,0.0] atol=1e-9
end

@testset "occ.get_mass / get_center_of_mass — partial torus" begin
    occ=_occ_setup()
    # Sector φ=π/2, R=3, r=1: V=φ·πr²·R=3π²/2; centroid rides the
    # u=π/4 bisector at (R+r²/4R)·sinc(φ/2)=37/12·2√2/π.
    tp=occ.add_torus(0.0,0.0,0.0,3.0,1.0;angle=Float64(π)/2)
    @test occ.get_mass(3,tp)≈3.0π*π/2 atol=1e-10
    arm=(37/12)*2*sqrt(2)/π
    @test collect(occ.get_center_of_mass(3,tp))≈
        [arm*sqrt(2)/2,arm*sqrt(2)/2,0.0] atol=1e-9
end

@testset "occ.get_mass / get_center_of_mass — misc dims + lifecycle" begin
    occ=_occ_setup()
    # Points, wires and shells hit no GProp arm upstream → 0 + origin.
    p=occ.add_point(1.0,2.0,3.0)
    @test occ.get_mass(0,p)≈0.0
    @test collect(occ.get_center_of_mass(0,p))≈[0.0,0.0,0.0]
    p2=occ.add_point(2.0,0.0,0.0)
    l=occ.add_line(p,p2); w=occ.add_wire([l])
    @test occ.get_mass(-1,w)≈0.0
    @test collect(occ.get_center_of_mass(-1,w))≈[0.0,0.0,0.0]
    b=occ.add_box(0.0,0.0,0.0,1.0,1.0,1.0)
    @test occ.get_mass(-2,1)≈0.0
    @test collect(occ.get_center_of_mass(-2,1))≈[0.0,0.0,0.0]
    # Empty volume: no shells → the empty-GProp result upstream reports.
    v=occ.add_volume(Int[])
    @test occ.get_mass(3,v)≈0.0
    @test collect(occ.get_center_of_mass(3,v))≈[0.0,0.0,0.0]
    # Degenerate pole edges: centroid on the pole.
    occ.add_sphere(0.0,0.0,0.0,2.0)
    m=A._with_model(identity)
    deg=sort([t for ((d,t),id) in m.occ_kernel.bindings
              if d==1 && m.occ_kernel.shapes[id].geometry.geometry.occ===
                  :degenerate])
    @test length(deg)==2
    # Gmsh 4.15.2: 2π·r·|cos(π/2)| with the x87 cos of its Windows build
    # (6.1230e-17, 3.3e-5 below the correctly rounded cos(π/2) that the
    # interpreter and other platforms evaluate)
    @test isapprox(occ.get_mass(1,deg[1]),7.694428649415526e-16;rtol=1e-4)
    cx,cy,cz=occ.get_center_of_mass(1,deg[1])
    @test abs(cz)≈2.0
    # Unknown entity and out-of-range dims reject.
    @test occursin("Unknown OpenCASCADE entity of dimension 3 with tag 99",
                   _errtext(()->occ.get_mass(3,99)))
    @test occursin("dimension",_errtext(()->occ.get_mass(4,1)))
end

@testset "occ.get_mass — kernel-side view across transforms" begin
    occ=_occ_setup()
    v=occ.add_cylinder(0.0,0.0,0.0,0.0,0.0,2.0,1.0)
    occ.translate([(3,v)],5.0,0.0,0.0)
    # Transform preserves volume and shifts the centroid — visible
    # kernel-side before synchronization, like upstream's registry.
    @test occ.get_mass(3,v)≈2.0π atol=1e-12
    @test collect(occ.get_center_of_mass(3,v))≈[5.0,0.0,1.0] atol=1e-12
    occ.synchronize()
    @test collect(occ.get_center_of_mass(3,v))≈[5.0,0.0,1.0] atol=1e-12
    # Mirror preserves volume.
    occ2=_occ_setup()
    b=occ2.add_box(2.0,0.0,0.0,1.0,1.0,1.0)
    occ2.mirror([(3,b)],1.0,0.0,0.0,0.0)
    @test occ2.get_mass(3,b)≈1.0
    @test collect(occ2.get_center_of_mass(3,b))≈[-2.5,0.5,0.5] atol=1e-12
end

@testset "occ.get_mass — conic-faced solid split" begin
    occ=_occ_setup()
    # Circular-boundary faces reach the divergence path for get_mass
    # (their shoelace handles conics); the centroid uses the closed-form
    # plane-face moment (n̂·c̄)·A·c̄ so conic wires compute too.
    d1=occ.add_disk(0.0,0.0,0.0,1.0,1.0)
    d2=occ.add_disk(0.0,0.0,3.0,1.0,1.0)
    sh=occ.add_surface_loop([d1,d2])
    v=occ.add_volume([sh])
    @test occ.get_mass(3,v)≈π atol=1e-9
    cx,cy,cz=occ.get_center_of_mass(3,v)
    @test cx≈0.0 atol=1e-12
    @test cy≈0.0 atol=1e-12
    @test cz≈2.25 atol=1e-12   # M=π·3·(0,0,3); V=π → z̄=9/4
end

@testset "Boolean pieces of cones, tori and spheres: exact measures at any offset" begin
    # Trimmed cone and torus faces integrated a triangulated uv polygon (CDT)
    # about the global origin. The cone piece's centroid was 3.3e-6 off at the
    # origin (Gmsh 4.15.2 1e-10), and every error grew with the distance to
    # the origin: at (1000,2000,-500) the cone centroid moved by 0.77, the
    # torus centroid by 1.6e-2, and at 1e6 the torus piece measured 38.6
    # instead of 4.14 so intersect refused it. References are independent
    # quadratures: cone r(z)=1-0.35z, z∈[0,2], cut at y=0.2 (y=r·cos t);
    # torus R=2, r=0.5 cut at x=0.5 in (u,ρ,v).
    rel(a,b)=abs(a-b)/abs(b)
    dist(a,b)=maximum(abs.(collect(a).-collect(b)))
    # Away from the origin the Boolean's section traces themselves carry the
    # error: 1e-8 at a distance of 2000, 2e-5 at 1e6 (input quantization and
    # the section fit; Gmsh 4.15.2 7e-7 at both). At the origin the measures
    # are exact to 2e-11.
    for (off,tol) in (((0.0,0.0,0.0),1e-9),((1000.0,2000.0,-500.0),1e-6),
                      ((1e6,0.0,0.0),1e-4))
        occ=_occ_setup()
        try
            A.option("General.Terminal",0)
            c=occ.add_cone(off...,0,0,2,1,0.3)
            b=occ.add_box(-2+off[1],0.2+off[2],-1+off[3],4,2,4)
            out,_=occ.intersect([(3,c)],[(3,b)])
            v=only(t for (d,t) in out if d==3)
            @test rel(occ.get_mass(3,v),0.9450324504185325)<=tol
            @test dist(occ.get_center_of_mass(3,v),
                       off.+(0.0,0.4462830610684868,0.5966258804653057))<=tol
            I=occ.get_matrix_of_inertia(3,v)
            @test rel(I[1],0.224705743943465)<=tol
            @test rel(I[5],0.328576111304416)<=tol
            @test rel(I[9],0.161725544709443)<=tol
            @test rel(I[6],0.0288493111647371)<=tol
            @test abs(I[2])+abs(I[3])<=tol

            t=occ.add_torus(off...,2,0.5)
            tb=occ.add_box(0.5+off[1],-3+off[2],-1+off[3],3,6,2)
            out,_=occ.intersect([(3,t)],[(3,tb)])
            w=only(t for (d,t) in out if d==3)
            @test rel(occ.get_mass(3,w),4.140535129688177)<=tol
            @test dist(occ.get_center_of_mass(3,w),off.+(1.492964661889279,0,0))<=tol
            I=occ.get_matrix_of_inertia(3,w)
            @test rel(I[1],7.43341038957881)<=tol
            @test rel(I[5],1.29522791668461)<=tol
            @test rel(I[9],8.21105215502991)<=tol
            # the two torus faces of the piece (split at the azimuth seam)
            occ.synchronize()
            faces=[abs(f) for (_,f) in A.model.get_boundary([(3,w)],false,false)
                   if A.model.get_type(2,abs(f))=="Torus"]
            @test length(faces)==2
            for f in faces
                @test rel(occ.get_mass(2,f),8.280117094325643)<=tol
                cf=occ.get_center_of_mass(2,f)
                s=cf[2]>off[2] ? 1.0 : -1.0
                @test dist(cf,off.+(1.516806210337793,s*1.185668865624619,0))<=tol
                If=occ.get_matrix_of_inertia(2,f)
                @test rel(If[1],4.57122710757951)<=tol
                @test rel(If[5],3.44109615219982)<=tol
                @test rel(If[9],5.94205569493524)<=tol
                @test rel(If[2],s*1.93214045180643)<=tol
            end
        finally
            A.finalize()
        end
    end
    # a spherical cavity: box minus sphere, Gmsh 4.15.2 diag 5.280973455774
    occ=_occ_setup()
    try
        b=occ.add_box(0,0,0,2,2,2); s=occ.add_sphere(1,1,1,0.5)
        occ.cut([(3,b)],[(3,s)])
        I=occ.get_matrix_of_inertia(3,b)
        Iexact=64/12-0.4*(π/6)*0.25
        @test maximum(abs.(I.-[Iexact,0,0,0,Iexact,0,0,0,Iexact]))<=1e-12
    finally
        A.finalize()
    end
end

@testset "Volumes from NURBS-converted faces integrate their trimmed caps" begin
    # A cylinder converted to NURBS and rebuilt with add_volume from its three
    # faces: the volume integrated a trimmed cap patch over its whole square
    # and gave 6.855457 instead of 2π (Gmsh 4.15.2 6.337, off by its own
    # conversion). The face's trim bounds the integration, as on the area path.
    occ=_occ_setup()
    try
        A.option("General.Terminal",0)
        occ.add_cylinder(0,0,0,0,0,2,1.0;tag=1); occ.convert_to_nurbs([(3,1)])
        occ.synchronize()
        sl=occ.add_surface_loop([1,2,3]); v=occ.add_volume([sl])
        occ.synchronize()
        @test occ.get_mass(3,v)≈2π rtol=1e-9
        c=occ.get_center_of_mass(3,v)
        @test maximum(abs.(collect(c).-[0.0,0.0,1.0]))<=1e-9
    finally
        A.finalize()
    end
end

@testset "NURBS-converted Boolean pieces keep their measures" begin
    # convert_to_nurbs keeps a face's trimming wire; the converted pieces of a
    # cylinder, cone, sphere and torus cut by a box were integrated over their
    # whole patch instead (the cylinder piece measured 8.8986 for 2.3470, face
    # areas off by up to 30). The converted record keeps its analytic chart
    # maps, so it measures as the analytic face it represents.
    for (label,make) in (("cylinder",occ->occ.add_cylinder(0,0,0,0,0,2,1)),
                         ("cone",occ->occ.add_cone(0,0,0,0,0,2,1,0.3)),
                         ("sphere",occ->occ.add_sphere(0,0,0,1)),
                         ("torus",occ->occ.add_torus(0,0,0,2,0.5)))
        occ=_occ_setup()
        try
            A.option("General.Terminal",0)
            a=make(occ); b=occ.add_box(0.2,-3,-1,4,6,4)
            out,_=occ.intersect([(3,a)],[(3,b)])
            v=only(t for (d,t) in out if d==3)
            occ.synchronize()
            V=occ.get_mass(3,v); c=occ.get_center_of_mass(3,v)
            faces=sort([abs(t) for (_,t) in A.model.get_boundary([(3,v)],false,false)])
            areas=sort([occ.get_mass(2,f) for f in faces])
            occ.convert_to_nurbs([(3,v)]); occ.synchronize()
            @test occ.get_mass(3,v)≈V rtol=1e-7
            @test maximum(abs.(collect(occ.get_center_of_mass(3,v)).-collect(c)))<=1e-6
            faces2=sort([abs(t) for (_,t) in A.model.get_boundary([(3,v)],false,false)])
            @test sort([occ.get_mass(2,f) for f in faces2])≈areas rtol=1e-7
        finally
            A.finalize()
        end
    end
end
