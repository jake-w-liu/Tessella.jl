# `model.occ.fillet2D`/`chamfer2D` — `ChFi2d_FilletAPI`/`ChFi2d_ChamferAPI`
# corner trims. Two edges sharing a coincident endpoint are cut back to the
# fillet tangency / chamfer distance points and a fresh joining edge binds
# under `tag` (auto otherwise); the trimmed edges keep their tags with fresh
# points, the joining edge has its own two, and the corner point is released,
# matching `OCC_Internals::fillet2D`/`chamfer2D` on Gmsh 4.15.2 (temporary
# wire/face gates, `pointTag` result selection, recursive rebind conventions).

using Test
using Tessella
const A=Tessella.API
const M=Tessella.Model

function _occ_setup()
    A.initialize()
    return A.model.occ
end

_current_model()=A._with_model(identity)

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

@testset "occ.fillet2D line-line" begin
    occ=_occ_setup()
    p1=occ.add_point(0,0,0); p2=occ.add_point(1,0,0); p3=occ.add_point(1,1,0)
    e1=occ.add_line(p1,p2); e2=occ.add_line(p2,p3)
    ftag=occ.fillet_2d(e1,e2,0.2)
    @test ftag==3
    occ.synchronize()
    m=_current_model()
    g1,g2,gf=m.curve_geometry[e1],m.curve_geometry[e2],m.curve_geometry[ftag]
    @test g1.t1≈0.8; @test g2.t0≈0.2
    @test gf.occ===:circle
    @test collect(gf.center)≈[0.8,0.2,0.0]
    @test gf.r≈0.2
    @test gf.t1-gf.t0≈pi/2
    @test collect(M._occ_circle_point(gf,gf.t0))≈[0.8,0,0]
    @test collect(M._occ_circle_point(gf,gf.t1))≈[1.0,0.2,0]
    @test occ.get_mass(1,ftag)≈0.2*pi/2
    # tangent continuity with e1's travel direction
    dT=M._occ_circle_derivative(gf,gf.t0)
    @test dT[1]>0 && abs(dT[2])<1e-12 && abs(dT[3])<1e-12
    # Gmsh 4.15.2 rebinds the trimmed curves with fresh points and gives the
    # fillet two of its own at the same places; the corner point is released
    # (six points, none at (1,0,0)).
    @test m.curves[e1][2]!=m.curves[ftag][1]
    @test collect(m.points[m.curves[e1][2]])≈collect(m.points[m.curves[ftag][1]])
    @test collect(m.points[m.curves[ftag][2]])≈collect(m.points[m.curves[e2][1]])
    @test sort!(collect(keys(m.points)))==1:6
    @test all(p->maximum(abs.(collect(p).-(1.0,0.0,0.0)))>1e-9,values(m.points))
end

@testset "occ.fillet2D concave and end-end corners" begin
    occ=_occ_setup()
    # Right turn: wedge is the lower-left sector.
    a=occ.add_point(0,0,0); v=occ.add_point(1,0,0); b=occ.add_point(1,-1,0)
    e1=occ.add_line(a,v); e2=occ.add_line(v,b)
    ftag=occ.fillet_2d(e1,e2,0.2)
    occ.synchronize(); m=_current_model()
    @test collect(m.curve_geometry[ftag].center)≈[0.8,-0.2,0.0]
    @test m.curve_geometry[ftag].t1-m.curve_geometry[ftag].t0≈pi/2
    # Both edges ENDING at the corner: e4 travels -y into V.
    v2=occ.add_point(1,0,0); d=occ.add_point(1,1,0); a2=occ.add_point(0,0,0)
    e3=occ.add_line(a2,v2); e4=occ.add_line(d,v2)
    ft2=occ.fillet_2d(e3,e4,0.2)
    occ.synchronize(); m=_current_model()
    @test collect(m.curve_geometry[ft2].center)≈[0.8,0.2,0.0]
    @test m.curve_geometry[e4].t1≈0.8   # e4 trimmed at its END
end

@testset "occ.fillet2D line-circle (native record)" begin
    occ=_occ_setup()
    pa=occ.add_point(0,0,0); pv=occ.add_point(1,0,0)
    pc=occ.add_point(0,0,0); pend=occ.add_point(0,1,0)
    e1=occ.add_line(pa,pv)
    e2=occ.add_circle_arc(pv,pc,pend)   # arc (1,0)->(0,1) about origin, r=1
    r=0.2
    ftag=occ.fillet_2d(e1,e2,r)
    occ.synchronize(); m=_current_model()
    gf=m.curve_geometry[ftag]
    # Analytic solution: C on y=r offset of the line, |C|=R-r internally.
    @test collect(gf.center)≈[sqrt(0.6),0.2,0.0]
    @test collect(M._occ_circle_point(gf,gf.t0))≈[sqrt(0.6),0.0,0.0]
    T2=M._occ_circle_point(gf,gf.t1)
    @test abs(M._occ_modulus(M._arc_sub(T2,gf.center))-r)<1e-12
    @test collect(T2)≈[sqrt(0.6)/0.8,0.25,0.0]
    # The trimmed circle arc still evaluates through its native frame.
    g2=m.curve_geometry[e2]
    @test collect(M._occ_circle_point(g2,g2.t0))≈collect(T2)
    @test collect(M._occ_circle_point(g2,g2.t1))≈[0,1,0]
end

@testset "occ.fillet2D circle-circle with pointTag" begin
    occ=_occ_setup()
    # circle1 c=(0,0) r=1 and circle2 c=(0.8,0) r=0.5 meet transversally at
    # V±=(0.86875,±0.49525); arcs run V+ -> V- through the right of each.
    x1=0.86875; y1=sqrt(1-x1^2)
    v1=occ.add_point(x1,y1,0); v2=occ.add_point(x1,-y1,0)
    mid1=occ.add_point(1,0,0); mid2=occ.add_point(1.3,0,0)
    arc1=occ.add_circle_arc(v1,mid1,v2;center=false)
    arc2=occ.add_circle_arc(v1,mid2,v2;center=false)
    r=0.1
    ftag=occ.fillet_2d(arc1,arc2,r;pointTag=v1)
    occ.synchronize(); m=_current_model()
    gf=m.curve_geometry[ftag]
    T1=M._occ_circle_point(gf,gf.t0); T2=M._occ_circle_point(gf,gf.t1)
    @test abs(M._occ_modulus(M._arc_sub(T1,gf.center))-r)<1e-12
    @test abs(M._occ_modulus(M._arc_sub(T2,gf.center))-r)<1e-12
    # The v1 corner was cut (v1 side trimmed, v2 side kept).
    g1=m.curve_geometry[arc1]
    dT1v1=M._occ_modulus(M._arc_sub(T1,(x1,y1,0.0)))
    dT1v2=M._occ_modulus(M._arc_sub(T1,(x1,-y1,0.0)))
    @test dT1v1<dT1v2
    @test collect(M._occ_circle_point(g1,g1.t1))≈[x1,-y1,0]
    # Tangent continuity on both sides.
    tT1=M._occ_2df_param(m.curve_geometry[arc1],T1)
    d1=M._occ_circle_derivative(m.curve_geometry[arc1],tT1)
    dF=M._occ_circle_derivative(gf,gf.t0)
    @test M._occ_modulus(M._occ_cross(d1,dF))<1e-10*max(M._occ_modulus(d1),1.0)
end

@testset "occ.fillet2D closed-circle seam corner" begin
    occ=_occ_setup()
    circ=occ.add_circle(0.5,0,0,0.5)
    occ.synchronize(); m=_current_model()
    gc=m.curve_geometry[circ]
    P0=M._occ_circle_point(gc,gc.t0)
    svtag=only(filter(t->M._points_close(m.points[t],P0,1e-7),
                      [t for (d,t) in occ.get_entities(0)]))
    ln=occ.add_line(svtag,occ.add_point(P0[1]-1,P0[2],P0[3]))
    r=0.1
    ftag=occ.fillet_2d(circ,ln,r)
    occ.synchronize(); m=_current_model()
    gf=m.curve_geometry[ftag]
    T1=M._occ_circle_point(gf,gf.t0)
    @test abs(M._occ_modulus(M._arc_sub(T1,gf.center))-r)<1e-12
    # Tangency point is on the circle and near the seam corner.
    gcl=m.curve_geometry[circ]
    tT=M._occ_2df_param(gcl,T1)
    @test M._points_close(M._occ_circle_point(gcl,tT),T1,1e-9)
    @test M._occ_modulus(M._arc_sub(T1,P0))<0.5
    # The circle kept its tag with a narrowed span.
    @test m.curve_geometry[circ].t1-m.curve_geometry[circ].t0 < 2pi-0.05
end

@testset "occ.chamfer2D" begin
    occ=_occ_setup()
    q1=occ.add_point(0,10,0); q2=occ.add_point(1,10,0); q3=occ.add_point(1,11,0)
    f1=occ.add_line(q1,q2); f2=occ.add_line(q2,q3)
    ctag=occ.chamfer_2d(f1,f2,0.3,0.25)
    @test ctag==3
    occ.synchronize(); m=_current_model()
    gc=m.curve_geometry[ctag]
    @test gc.occ===:line
    @test collect(M._occ_line_point(gc,gc.t0))≈[0.7,10,0]
    @test collect(M._occ_line_point(gc,gc.t1))≈[1.0,10.25,0]
    @test occ.get_mass(1,ctag)≈hypot(0.3,0.25)
    # Gmsh: the chamfer's own points sit on the trimmed ends
    @test collect(m.points[m.curves[f1][2]])≈collect(m.points[m.curves[ctag][1]])
    @test collect(m.points[m.curves[ctag][2]])≈collect(m.points[m.curves[f2][1]])
    # Chamfer on a circle edge: the distance is the angle (curve parameter).
    p1=occ.add_point(0,20,0); pv=occ.add_point(1,20,0)
    pc=occ.add_point(0,20,0); pe=occ.add_point(0,21,0)
    h1=occ.add_line(p1,pv)
    h2=occ.add_circle_arc(pv,pc,pe)   # arc (1,20)->(0,21) about (0,20), r=1
    ct2=occ.chamfer_2d(h1,h2,0.4,0.5)
    occ.synchronize(); m=_current_model()
    @test collect(M._occ_line_point(m.curve_geometry[h1],
        m.curve_geometry[h1].t1))≈[0.6,20,0]
    @test collect(M._occ_circle_point(m.curve_geometry[h2],
        m.curve_geometry[h2].t0))≈[cos(0.5),20+sin(0.5),0]
end

@testset "occ.fillet2D/chamfer2D guards and atomicity" begin
    occ=_occ_setup()
    a=occ.add_point(0,0,0); v=occ.add_point(1,0,0); b=occ.add_point(1,1,0)
    e1=occ.add_line(a,v); e2=occ.add_line(v,b)
    # A disconnected edge and a bspline (ChFi2d scope: lines/circles).
    ua=occ.add_point(0,5,0); ub=occ.add_point(1,5,0)
    e3=occ.add_line(ua,ub)
    bs=occ.add_bspline([v,occ.add_point(1.5,0.5,0),
                        occ.add_point(2,1,0)])
    nb_curve=length(occ.get_entities(1)); nb_vert=length(occ.get_entities(0))
    for (name,f) in (
        ("radius zero",()->occ.fillet_2d(e1,e2,0.0)),
        ("radius negative",()->occ.fillet_2d(e1,e2,-1.0)),
        ("radius NaN",()->occ.fillet_2d(e1,e2,NaN)),
        ("radius exceeds",()->occ.fillet_2d(e1,e2,5.0)),
        ("unconnected",()->occ.fillet_2d(e1,e3,0.2)),
        ("unknown edge",()->occ.fillet_2d(e1,999,0.2)),
        ("tag clash",()->occ.fillet_2d(e1,e2,0.2;tag=e1)),
        ("bspline edge",()->occ.fillet_2d(bs,e2,0.2)),
        ("unknown pointTag",()->occ.fillet_2d(e1,e2,0.2;pointTag=999)),
        ("chamfer exceeds",()->occ.chamfer_2d(e1,e2,2.0,0.5)),
        ("chamfer zero",()->occ.chamfer_2d(e1,e2,0.0,0.5)),
        ("chamfer NaN",()->occ.chamfer_2d(e1,e2,0.2,NaN)))
        msg=_errtext(f)
        @test msg!=""
    end
    @test length(occ.get_entities(1))==nb_curve
    @test length(occ.get_entities(0))==nb_vert
    # Requested tags and return values.
    @test occ.fillet_2d(e1,e2,0.2;tag=42)==42
    @test (1,42) in occ.get_entities(1)
    c=occ.add_point(3,0,0); d2=occ.add_point(3,1,0)
    e5=occ.add_line(c,occ.add_point(4,0,0)); e6=occ.add_line(occ.add_point(4,0,0),d2)
    # e5 took the next auto tag (43) after the explicit 42 bumped the maximum.
    @test e5==43
    @test occ.chamfer_2d(e5,e6,0.1,0.1;tag=77)==77
    @test (1,77) in occ.get_entities(1)
    occ.synchronize()
    m=_current_model()
    @test haskey(m.curve_geometry,42)
    @test haskey(m.curve_geometry,77)
end

@testset "fillet2D/chamfer2D as Gmsh builds them (ChFi2d)" begin
    # ChFi2d_AnaFilletAlgo puts a two-segment fillet on the corner's
    # bisector, so `reverse` (which only flips the plane normal) changes
    # nothing there: Gmsh 4.15.2 fillets a right-angle corner either way,
    # where `reverse=true` threw. For an arc it takes the tangent as if the
    # arc ran counterclockwise about the normal (its `isCW` is always
    # false); the normal for which that is false builds no corner fillet at
    # all (the arc is lengthened past the corner into a cusp: 1.738 > π/2)
    # or fails, so both flags build the corner fillet of the curves as they
    # run. Gmsh also trims the second curve by the first curve's
    # orientation (keeping the corner piece when only one is reversed) and
    # divides an arc ending at a chamfer the long way round; the valid
    # pieces are kept here. `_fillet2D` rebinds the trimmed curves with
    # fresh points and the new curve gets its own two; points nothing uses
    # any more are released. Chamfer distances on arcs are angles (curve
    # parameters), as OpenCASCADE measures them.
    occ=A.model.occ
    r6(x)=round(x;digits=6)+0.0
    pt(t)=Tuple(collect(occ.get_bounding_box(0,t)[1:3]))
    pts()=[(t,pt(t)) for (_,t) in occ.get_entities(0)]
    # point lists against Gmsh's: equal tags, coordinates within 1e-6
    # (Gmsh prints its tolerance-inflated vertex boxes)
    same(a,b)=length(a)==length(b) && all(z->z[1][1]==z[2][1] &&
        maximum(abs.(collect(z[1][2]).-collect(z[2][2])))<=1e-6,zip(a,b))
    function crv()
        occ.synchronize()
        return [(c,Int.(collect(A.model.get_adjacencies(1,c)[2])),r6(occ.get_mass(1,c)))
                for (_,c) in A.model.get_entities(1)]
    end
    P(x,y)=occ.add_point(x,y,0)
    function run(build,op;r=0.2,rev=false,d=(0.2,0.3))
        A.initialize(); A.option("General.Terminal",0)
        try
            e1,e2=build()
            t=op===:fillet ? occ.fillet_2d(e1,e2,r;reverse=rev) :
                occ.chamfer_2d(e1,e2,d[1],d[2])
            return t,pts(),crv()
        finally
            A.finalize()
        end
    end
    ll(a,b,c)=()->(p=[P(a...),P(b...),P(c...)];
                   (occ.add_line(p[1],p[2]),occ.add_line(p[2],p[3])))
    la(a,b,o,c)=()->(p=[P(a...),P(b...),P(o...),P(c...)];
                     (occ.add_line(p[1],p[2]),occ.add_circle_arc(p[2],p[3],p[4])))
    for rev in (false,true)
        # two lines: Gmsh's points, curves (point tags) and lengths
        t,p,c=run(ll((0,0),(1,0),(1,1)),:fillet;rev)
        @test t==3
        @test same(p,[(1,(0.0,0.0,0.0)),(2,(0.8,0.0,0.0)),(3,(1.0,0.2,0.0)),
                  (4,(1.0,1.0,0.0)),(5,(0.8,0.0,0.0)),(6,(1.0,0.2,0.0))])
        @test c==[(1,[1,2],0.8),(2,[3,4],0.8),(3,[5,6],0.314159)]
        t,p,c=run(ll((0,0),(1,0),(1,-1)),:fillet;rev)
        @test c==[(1,[1,2],0.8),(2,[3,4],0.8),(3,[5,6],0.314159)]
        @test same(p[3:3],[(3,(1.0,-0.2,0.0))])
        t,p,c=run(ll((0,0),(1,0),(0.2,0.6)),:fillet;rev)
        @test c==[(1,[1,2],0.4),(2,[3,4],0.4),(3,[5,6],0.499618)]
        t,p,c=run(ll((0,0),(1,0),(2,1)),:fillet;rev)
        @test c==[(1,[1,2],0.917157),(2,[3,4],1.331371),(3,[5,6],0.15708)]
        # line-arc: the corner fillet for both flags (Gmsh: the down arc by
        # default, the up arc with reverse=true; the other flag lengthens
        # the arc to 1.738244)
        for (y,c3) in ((1,(1.013987,0.166667,0.0)),(-1,(1.013987,-0.166667,0.0)))
            t,p,c=run(la((0,0),(1,0),(2,0),(2,y)),:fillet;rev)
            @test c==[(1,[4,5],0.816784),(2,[6,7],1.403348),(3,[8,9],0.28067)]
            @test same(p,[(3,(2.0,0.0,0.0)),(4,(0.0,0.0,0.0)),(5,(0.816784,0.0,0.0)),
                      (6,c3),(7,(2.0,Float64(y),0.0)),(8,(0.816784,0.0,0.0)),(9,c3)])
        end
        t,p,c=run(la((0,0),(1,0),(3,0),(3,-2)),:fillet;rev)
        @test c[1:3]==[(1,[4,5],0.80911),(2,[6,7],2.959523),(3,[8,9],0.295952)]
        # arc-arc (Gmsh: reverse=true; the default fails)
        t,p,c=run(()->(p=[P(0,0),P(1,0),P(1,1),P(2,1),P(2,2)];
                       (occ.add_circle_arc(p[1],p[2],p[3]),
                        occ.add_circle_arc(p[3],p[4],p[5]))),:fillet;rev)
        @test c==[(1,[5,6],1.415535),(2,[7,8],1.415535),(3,[9,10],0.252055)]
        @test same(p[3:4],[(5,(0.0,0.0,0.0)),(6,(0.845362,0.987971,0.0))])
    end
    # one curve stored the other way: each keeps its far piece and its
    # direction (Gmsh keeps the corner piece of the second, length 0.2)
    t,p,c=run(()->(p=[P(0,0),P(1,0),P(1,1)];
                   (occ.add_line(p[1],p[2]),occ.add_line(p[3],p[2]))),:fillet)
    @test c==[(1,[1,2],0.8),(2,[3,4],0.8),(3,[5,6],0.314159)]
    @test same(p[3:4],[(3,(1.0,1.0,0.0)),(4,(1.0,0.2,0.0))])
    t,p,c=run(()->(p=[P(0,0),P(1,0),P(1,1)];
                   (occ.add_line(p[2],p[1]),occ.add_line(p[2],p[3]))),:fillet)
    @test c==[(1,[1,2],0.8),(2,[3,4],0.8),(3,[5,6],0.314159)]
    @test same(p[1:4],[(1,(0.8,0.0,0.0)),(2,(0.0,0.0,0.0)),(3,(1.0,0.2,0.0)),(4,(1.0,1.0,0.0))])
    t,p,c=run(()->(p=[P(0,0),P(1,0),P(2,0),P(2,1)];
                   (occ.add_line(p[1],p[2]),occ.add_circle_arc(p[4],p[3],p[2]))),:fillet)
    @test c[2]==(2,[6,7],1.403348)
    @test same(p[1:3],[(3,(2.0,0.0,0.0)),(4,(0.0,0.0,0.0)),(5,(0.816784,0.0,0.0))])
    @test same(p[4:5],[(6,(2.0,1.0,0.0)),(7,(1.013987,0.166667,0.0))])
    # chains: the neighbour keeps the old corner point, the trimmed curve
    # gets a fresh one; a free point keeps its tag
    A.initialize(); A.option("General.Terminal",0)
    try
        p=[P(x,y) for (x,y) in ((-1,0),(0,0),(1,0),(1,1))]
        l0=occ.add_line(p[1],p[2]); l1=occ.add_line(p[2],p[3]); l2=occ.add_line(p[3],p[4])
        @test occ.fillet_2d(l1,l2,0.2)==4
        @test same(pts(),[(1,(-1.0,0.0,0.0)),(2,(0.0,0.0,0.0)),(3,(0.0,0.0,0.0)),
                          (4,(0.8,0.0,0.0)),(5,(1.0,0.2,0.0)),(6,(1.0,1.0,0.0)),
                          (7,(0.8,0.0,0.0)),(8,(1.0,0.2,0.0))])
        @test crv()==[(1,[1,2],1.0),(2,[3,4],0.8),(3,[5,6],0.8),(4,[7,8],0.314159)]
        # MakeWire then copies the curves whose points only coincide
        occ.add_wire([l0,l1,4,l2])
        @test crv()[5:7]==[(5,[2,4],0.8),(6,[4,8],0.314159),(7,[8,6],0.8)]
    finally
        A.finalize()
    end
    A.initialize(); A.option("General.Terminal",0)
    try
        p=[P(0,0),P(1,0),P(1,1)]
        l1=occ.add_line(p[1],p[2]); l2=occ.add_line(p[2],p[3]); occ.add_point(5,5,5)
        @test occ.fillet_2d(l1,l2,0.2;tag=42)==42
        @test [t for (t,_) in pts()]==[4,5,6,7,8,9,10]
        @test crv()==[(1,[5,6],0.8),(2,[7,8],0.8),(42,[9,10],0.314159)]
    finally
        A.finalize()
    end
    # end to end: fillet a corner of free lines, then a surface from them
    A.initialize(); A.option("General.Terminal",0)
    try
        p=[P(x,y) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        ls=[occ.add_line(p[i],p[mod1(i+1,4)]) for i in 1:4]
        t=occ.fillet_2d(ls[1],ls[2],0.2)
        s=occ.add_plane_surface([occ.add_curve_loop([ls[1],t,ls[2],ls[3],ls[4]])])
        @test occ.get_mass(2,s)≈1-0.04*(1-π/4) rtol=1e-12
    finally
        A.finalize()
    end
    # curves of a surface: Gmsh keeps the surface on the untrimmed curves
    # while their tags move to the trimmed ones; refused here
    A.initialize(); A.option("General.Terminal",0)
    try
        occ.add_rectangle(0,0,0,1,1); occ.synchronize()
        k0=deepcopy(A.CURRENT[].occ_kernel)
        @test occursin("bounds a surface",_errtext(()->occ.fillet_2d(1,2,0.2)))
        @test occursin("bounds a surface",_errtext(()->occ.chamfer_2d(1,2,0.1,0.1)))
        @test A.CURRENT[].occ_kernel==k0
    finally
        A.finalize()
    end
    # chamfers: distances along lines, angles along arcs
    t,p,c=run(ll((0,0),(1,0),(1,1)),:chamfer)
    @test c==[(1,[1,2],0.8),(2,[3,4],0.7),(3,[5,6],0.360555)]
    t,p,c=run(()->(p=[P(0,0),P(1,0),P(1,1)];
                   (occ.add_line(p[1],p[2]),occ.add_line(p[3],p[2]))),:chamfer)
    @test c==[(1,[1,2],0.8),(2,[3,4],0.7),(3,[5,6],0.360555)]
    @test same(p[3:4],[(3,(1.0,1.0,0.0)),(4,(1.0,0.3,0.0))])
    t,p,c=run(la((0,0),(1,0),(2,0),(2,1)),:chamfer)
    @test c==[(1,[4,5],0.8),(2,[6,7],1.270796),(3,[8,9],0.383657)]
    @test same(p[4:4],[(6,(1.044663,0.29552,0.0))])
    t,p,c=run(la((0,0),(1,0),(3,0),(3,2)),:chamfer)
    @test c==[(1,[4,5],0.8),(2,[6,7],2.541593),(3,[8,9],0.658057)]
    @test same(p[4:4],[(6,(1.089327,0.59104,0.0))])
    # an arc ending at the corner keeps its own piece (Gmsh: 4.912389)
    t,p,c=run(()->(p=[P(0,1),P(1,1),P(1,0),P(2,0)];
                   (occ.add_circle_arc(p[1],p[2],p[3]),occ.add_line(p[3],p[4]))),:chamfer)
    @test c==[(1,[3,4],1.370796),(2,[5,6],0.7),(3,[7,8],0.499068)]
    @test same(p[3:3],[(4,(0.801331,0.019933,0.0))])
end
