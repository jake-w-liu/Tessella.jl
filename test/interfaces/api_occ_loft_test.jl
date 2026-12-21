# `model.occ.addThruSections` — `BRepOffsetAPI_ThruSections` lofting over
# consecutive wire sections. Smooth mode interpolates section centroids
# along a spine (approximating cones/frustums); `makeRuled` interpolates
# degree-1 between matching vertices (exact for prisms/pyramid frustums).
# `makeSolid` adds planar caps and binds shell+solid; surface mode binds
# one face per lateral. All failures are atomic.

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

# Axis-aligned circular wire at height z with radius r.
_circle_wire(occ,r,z)=occ.add_wire([occ.add_circle(0.0,0.0,z,r)])

# Axis-aligned square wire of half-side h at height z.
function _square_wire(occ,h,z)
    ps=[occ.add_point(h*q[1],h*q[2],z)
        for q in [(1,1),(-1,1),(-1,-1),(1,-1)]]
    occ.add_wire([occ.add_line(ps[i],ps[mod1(i+1,4)]) for i in 1:4])
end

@testset "occ.add_thru_sections" begin
    occ=_occ_setup()
    try
        # ── two-section circular frustum, makeSolid ──────────────────
        w1=_circle_wire(occ,1.0,0.0)
        w2=_circle_wire(occ,0.5,2.0)
        out=occ.add_thru_sections([w1,w2])
        @test out==[(3,out[1][2])]
        @test out[1][1]==3
        solid=out[1][2]
        # Analytic frustum: V = πh/3 (R²+Rr+r²) = π·2/3·1.75.
        @test occ.get_mass(3,solid)≈3.665191429188092 rtol=1e-6
        cx,cy,cz=occ.get_center_of_mass(3,solid)
        @test cx≈0.0 atol=1e-6
        @test cy≈0.0 atol=1e-6
        # Frustum centroid measured from the wider base:
        #   z̄ = h(R²+2Rr+3r²)/(4(R²+Rr+r²)) = 2·2.75/7.
        @test cz≈2*2.75/7 rtol=1e-4
        bb=occ.get_bounding_box(3,solid)
        @test bb[1]≈-1.0 atol=1e-6   # Confusion-margin padded like upstream
        @test bb[4]≈1.0 atol=1e-6
        @test bb[3]≈0.0 atol=1e-6
        @test bb[6]≈2.0 atol=1e-6
        # Caps + one lateral per section pair = 3 surfaces.
        @test length(occ.get_entities(2))==3

        # ── surface mode ─────────────────────────────────────────────
        w3=_circle_wire(occ,1.0,4.0)
        w4=_circle_wire(occ,0.5,6.0)
        out=occ.add_thru_sections([w3,w4];makeSolid=false)
        @test all(d==2 for (d,_) in out)
        # Lateral area of a circular frustum: π(R+r)·slant,
        # slant=√(h²+(R−r)²)=√4.25; smooth spine approximates the cone.
        @test occ.get_mass(2,out[1][2])≈pi*1.5*sqrt(4.25) rtol=1e-3

        # ── three-section loft through a waist ───────────────────────
        w5=_circle_wire(occ,1.0,8.0)
        w6=_circle_wire(occ,0.6,9.0)
        w7=_circle_wire(occ,0.9,10.0)
        out=occ.add_thru_sections([w5,w6,w7])
        @test out[1][1]==3
        m=occ.get_mass(3,out[1][2])
        @test 1.0<m<8.0   # smooth waist — between cylinders of the extremes

        # ── ruled square frustum (exact planar laterals) ─────────────
        s1=_square_wire(occ,1.0,12.0)
        s2=_square_wire(occ,0.5,14.0)
        out=occ.add_thru_sections([s1,s2];makeRuled=true)
        # Pyramid frustum: V = h/3·(A1+√A1A2+A2) = 2/3·(4+2+1) = 14/3.
        @test occ.get_mass(3,out[1][2])≈14/3 rtol=1e-9
        cx,cy,cz=occ.get_center_of_mass(3,out[1][2])
        @test cx≈0.0 atol=1e-9
        @test cy≈0.0 atol=1e-9
        @test 12.0<cz<14.0

        # ── ruled square→near-apex pyramid ───────────────────────────
        s3=_square_wire(occ,1.0,16.0)
        apex=_square_wire(occ,1e-3,18.0)
        out=occ.add_thru_sections([s3,apex];makeRuled=true)
        m=occ.get_mass(3,out[1][2])
        @test m>2.6 && m<2.68   # → 8/3 as apex half-side → 0

        # ── atomic rejection ─────────────────────────────────────────
        before=length(occ.get_entities(-1))
        @test occursin("at least 2 wires",
                       _errtext(()->occ.add_thru_sections([w1])))
        @test occursin("Unknown OpenCASCADE",
                       _errtext(()->occ.add_thru_sections([w1,99999])))
        @test occursin("smoothing",
                       _errtext(()->occ.add_thru_sections([w1,w2];
                                                         smoothing=true)))
        @test occursin("continuity",
                       _errtext(()->occ.add_thru_sections([w1,w2];
                                                         continuity="bogus")))
        @test occursin("parametrization",
                       _errtext(()->occ.add_thru_sections([w1,w2];
                                                         parametrization="bogus")))
        @test length(occ.get_entities(-1))==before
    finally
        A.finalize()
    end
end

@testset "Loft solids are oriented by the section winding, not by a centroid" begin
    # A U-shaped section (area 7) lofted by 1: Gmsh 4.15.2 7.0 with the
    # centroid at z=0.5; the per-face centroid test flipped the notch faces
    # (8.5714). Circles lofted around a ring past 180° and pipes along a
    # 270° arc came out inside-out (-0.5906, -0.59218).
    function uwire(o,z)
        P=[(0,0),(3,0),(3,3),(2,3),(2,1),(1,1),(1,3),(0,3)]
        ps=[o.add_point(x,y,z) for (x,y) in P]
        o.add_curve_loop([o.add_line(ps[i],ps[mod1(i+1,8)]) for i in 1:8])
    end
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        for ruled in (true,false), flip in (false,true)
            A.model.add("u$ruled$flip")
            w1=uwire(o,flip ? 1.0 : 0.0); w2=uwire(o,flip ? 0.0 : 1.0)
            v=o.add_thru_sections([w1,w2];makeRuled=ruled)[1][2]
            o.synchronize()
            @test o.get_mass(3,v)≈7.0 rtol=1e-12
            @test collect(o.get_center_of_mass(3,v))≈[1.5,19/14,0.5] atol=1e-12
        end
        for seam_out in (true,false)
            A.model.add("ring$seam_out")
            ws=Int[]
            for a in (0,90,180,270)
                t=deg2rad(a); c=(cos(t),sin(t),0.0)
                x=seam_out ? [c[1],c[2],0.0] : [-c[1],-c[2],0.0]
                push!(ws,o.add_curve_loop([o.add_circle(c...,0.2;
                    zAxis=[-sin(t),cos(t),0.0],xAxis=x)]))
            end
            v=o.add_thru_sections(ws)[1][2]
            o.synchronize()
            @test o.get_mass(3,v)≈0.5906194 rtol=1e-6
        end
        for (deg,xax) in ((270,[1.0,0,0]),(270,[-1.0,0,0]),(180,[1.0,0,0]))
            A.model.add("pipe$deg$(xax[1])")
            w=o.add_wire([o.add_circle(0,0,0,1;angle1=0,angle2=deg2rad(deg))])
            dk=o.add_disk(1,0,0,0.2,0.2;zAxis=[0.0,1,0],xAxis=xax)
            v=only(t for (d,t) in o.add_pipe((2,dk),w) if d==3)
            o.synchronize()
            @test o.get_mass(3,v)≈π*0.04*deg2rad(deg) rtol=1e-5
        end
    finally
        A.finalize()
    end
end

@testset "Smooth lofts skin the sections like OpenCASCADE (Gmsh 4.15.2)" begin
    # BRepOffsetAPI_ThruSections approximates the compatible section poles
    # in v with Approx_BSplComputeLine: chord-length parameters over the
    # poles of the whole (closed) section, one Bezier of degree nsec-1 when
    # maxDegree allows it, else knots at fractional-index parameters (or the
    # C2 cubic through every section). Tessella used section barycentres and
    # capped the degree at 3 (s3 3.90417, s5 8.09329 against 7.36348).
    # Volumes: Gmsh's getMass where it integrates its own surface to 1e-12,
    # else 16-point Gauss per knot span of Gmsh's surface (GProp is off by up
    # to 6.3e-5 on knotted patches: s5 maxDegree=3 7.5502523407, maxDegree=2
    # 8.8098819199, 12 sections 65.3067149940).
    sq(o,h,z,dx)=begin
        ps=[o.add_point(dx+h*a,h*b,z) for (a,b) in ((1,1),(-1,1),(-1,-1),(1,-1))]
        o.add_curve_loop([o.add_line(ps[i],ps[mod1(i+1,4)]) for i in 1:4])
    end
    s3=[(1,0,0),(0.5,1,0),(0.8,2.5,0)]
    s4=[(1,0,0),(0.5,1,0.1),(0.8,2.5,0),(0.6,3.0,0.2)]
    s5=[(1,0,0),(0.5,1,0.1),(0.8,2.5,0),(0.6,3.0,0.2),(1.1,4.5,0)]
    s3x=[(1,0,0),(0.5,1,0.3),(0.8,2.5,0)]
    spec(n)=[(1+0.3*sin(1.7i),0.6i+0.08i^2,0.04i*(-1)^i) for i in 0:n-1]
    flat(km)=reduce(vcat,[fill(k,m) for (k,m) in km])
    # Gmsh's getValue on surface 1 at (u,v)
    md2pts=[((0.3,0.1),(0.35455122756586532,0.65077191660531319,0.37859144076165974)),
            ((0.7,0.45),(-0.3819901221711664,0.81106232085753505,2.0295618317805064)),
            ((0.1,0.97),(0.85483055915307515,0.97170224484434176,4.353873462919319))]
    c1pts=[((0.3,0.1),(0.3896167706667592,0.47009028263981134,0.3409262725852758)),
           ((0.5,0.8),(0.43806078190863218,0.33733487284371272,3.5210089798907571)),
           ((0.1,0.97),(0.8348576407561763,0.82441709838554711,4.3266261951281608))]
    s10pts=[((0.3,0.1),(0.58030195433690346,1.1468831323838273,1.0857243694419025)),
            ((0.5,0.8),(-2.1090516948875599,1.2630421212316698,9.8080829872774018)),
            ((0.1,0.97),(8.2227505205699671,0.87766899961034994,10.337270227297008))]
    s12pts=[((0.3,0.1),(0.45298512590906792,0.92709594784194327,1.5116386197948533)),
            ((0.7,0.45),(-0.062161745274470347,0.68332289746935626,7.2028212023384208)),
            ((0.1,0.97),(2.5908587579865681,0.76999335228556287,15.619811260319462))]
    # (sections, options, volume, v-degree, v-knots, surface points, atol)
    cases=[
        (s3,(;),3.96972736527163,2,flat([(0.0,3),(1.0,3)]),nothing,0.0),
        (s4,(;),5.40813485316669,3,flat([(0.0,4),(1.0,4)]),nothing,0.0),
        (s5,(;),7.36347848441191,4,flat([(0.0,5),(1.0,5)]),nothing,0.0),
        (s3x,(;),3.96943039167197,2,flat([(0.0,3),(1.0,3)]),nothing,0.0),
        (s3,(;parametrization="IsoParametric"),3.98933333333333,2,nothing,nothing,0.0),
        (s3,(;parametrization="Centripetal"),3.99110958981064,2,nothing,nothing,0.0),
        # this skin turns back just above its first section (z falls), so
        # only the shell's signed volume orients it
        (s5,(;parametrization="IsoParametric"),8.29294618139063,4,nothing,nothing,0.0),
        (s5,(;parametrization="Centripetal"),7.88224531234533,4,nothing,nothing,0.0),
        (s5,(;maxDegree=2),8.8068269445373,2,flat([(0.0,3),
            (0.34578789700849644,1),(0.6310447142925487,1),(1.0,3)]),md2pts,1e-12),
        (s5,(;maxDegree=3),7.5508327605934,3,flat([(0.0,4),
            (0.5522210348218949,1),(1.0,4)]),nothing,0.0),
        (s5,(;maxDegree=3,continuity="C1"),7.1046403566006,3,flat([(0.0,4),
            (0.2425713281017972,1),(0.5522210348218949,1),
            (0.6704565540278756,1),(1.0,4)]),c1pts,1e-12),
        # maxDegree=1 still skins at degree 2 (OpenCASCADE's minimum)
        (s3,(;maxDegree=1),3.96972736527163,2,nothing,nothing,0.0),
        (spec(6),(;maxDegree=4),23.6978522758551,3,flat([(0.0,4),
            (0.142977101252968,1),(0.320606681143973,1),
            (0.5117343290869322,1),(0.7545214187953211,1),(1.0,4)]),nothing,0.0),
        (spec(7),(;maxDegree=4),29.431616717225,4,flat([(0.0,5),
            (0.39515446499671075,2),(1.0,5)]),nothing,0.0),
        # end tangents from 9-section Bezier fits, solved through normal
        # equations upstream (4.3e-11 here)
        (spec(10),(;),47.1991235787042,3,flat([(0.0,4),
            (0.06106826994621732,1),(0.13693728001954814,1),
            (0.21857157457777499,1),(0.32227061032431625,1),
            (0.42711923385668465,1),(0.5531294568051872,1),
            (0.6847612532456019,1),(0.8397680092022143,1),(1.0,4)]),s10pts,1e-9),
        (spec(12),(;maxDegree=5),65.3026029373752,5,flat([(0.0,6),
            (0.21115435858773968,3),(0.5404870885419444,3),(1.0,6)]),s12pts,1e-12),
    ]
    A.initialize()
    try
        A.option("General.Terminal",0)
        for (i,(sections,kw,volume,vdeg,vknots,points,atol)) in enumerate(cases)
            A.model.add("smooth$i")
            o=A.model.occ
            out=o.add_thru_sections([sq(o,h,z,dx) for (h,z,dx) in sections];kw...)
            o.synchronize()
            @test o.get_mass(3,out[1][2])≈volume rtol=1e-11
            kernel=A.CURRENT[].occ_kernel
            patch=kernel.shapes[kernel.bindings[(2,1)]].geometry.geometry.patch.surface
            @test patch.degree_v==vdeg
            vknots===nothing || @test length(patch.knots_v)==length(vknots) &&
                isapprox(patch.knots_v,vknots;atol=1e-14)
            points===nothing || for (uv,p) in points
                @test A.model.get_value(2,1,collect(uv))≈collect(p) atol=atol
            end
            # four laterals and two caps; the section curves stay free
            n=length(sections)
            @test [length(A.model.get_entities(d)) for d in 0:3]==[4n,4n+12,6,1]
        end
    finally
        A.finalize()
    end
end

@testset "addThruSections reads tag 0 as unset, like _multiBind" begin
    # Gmsh 4.15.2: tag=0 lofts (3,1) and fresh faces 7-10; a bound tag 0 is
    # refused ("entity of dimension 3 with tag 0 already exists"); one
    # positive tag for four lateral faces is refused ("Cannot bind multiple
    # surfaces to single tag 50"). Tessella bound Volume[0], Surface[0] and
    # spread the four faces over 50 and fresh tags.
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        sq(h,z)=begin
            ps=[o.add_point(h*a,h*b,z) for (a,b) in ((1,1),(-1,1),(-1,-1),(1,-1))]
            o.add_curve_loop([o.add_line(ps[i],ps[mod1(i+1,4)]) for i in 1:4])
        end
        @test o.add_thru_sections([sq(1,0),sq(0.5,1)];tag=0)==[(3,1)]
        @test o.add_thru_sections([sq(1,2),sq(0.5,3)];tag=0,makeSolid=false)==
            [(2,7),(2,8),(2,9),(2,10)]
        w1=sq(1,4); w2=sq(0.5,5)
        k0=deepcopy(A.CURRENT[].occ_kernel)
        @test occursin("multiple surfaces",_errtext(()->
            o.add_thru_sections([w1,w2];tag=50,makeSolid=false)))
        @test A.CURRENT[].occ_kernel==k0
        # one lateral face takes the tag
        c1=o.add_curve_loop([o.add_circle(0,0,6,1)])
        c2=o.add_curve_loop([o.add_circle(0,0,7,0.5)])
        @test o.add_thru_sections([c1,c2];tag=50,makeSolid=false)==[(2,50)]
        A.model.add("taken")
        @test o.add_box(0,0,0,1,1,1;tag=0)==0
        @test occursin("already exists",_errtext(()->
            o.add_thru_sections([sq(1,0),sq(0.5,1)];tag=0)))
    finally
        A.finalize()
    end
end

@testset "Ruled seams follow their faces' rational rulings" begin
    # A ruling between a rational section (end weights 2) and a line is a
    # straight segment run at a rational pace: the seam's linear pcurve put
    # the seam's midpoint (0,0.25,0.5) at the surface point (0,0.1667,0.3333).
    # Every seam point must be the surface point at its pcurve.
    A.initialize()
    try
        A.option("General.Terminal",0)
        o=A.model.occ
        pts=[o.add_point(x,y,0) for (x,y) in ((0,0),(1,1),(2,-1),(3,0))]
        e1=o.add_bspline(pts;degree=3,weights=[2.0,1.0,1.0,2.0])
        top=o.add_line(o.add_point(0,0.5,1),o.add_point(3,0.5,1))
        squares=[begin
            ps=[o.add_point(h*a,h*b,z) for (a,b) in ((1,1),(-1,1),(-1,-1),(1,-1))]
            o.add_curve_loop([o.add_line(ps[i],ps[mod1(i+1,4)]) for i in 1:4])
        end for (h,z) in ((1.0,3.0),(0.5,4.0))]
        lofts=[only(o.add_thru_sections([o.add_wire([e1]),o.add_wire([top])];
                    makeSolid=false,makeRuled=true))[2],
               only(o.add_thru_sections(squares;makeRuled=true))[2]]
        o.synchronize()
        kernel=A.CURRENT[].occ_kernel
        faces=[lofts[1]; [t for (_,t) in A.model.get_boundary([(3,lofts[2])],false,false)]]
        checked=0
        for f in faces
            g=kernel.shapes[kernel.bindings[(2,f)]].geometry.geometry
            haskey(g,:pcurves) || continue
            for (etag,entry) in g.pcurves
                lo,hi=A.model.get_parametrization_bounds(1,etag)
                for pc in (entry.fwd,entry.rev)
                    pc===nothing && continue
                    for s in (0.1,0.25,0.5,0.75,0.9)
                        t=lo[1]+s*(hi[1]-lo[1])
                        uv=Tessella.Model._occ_pcurve_d0(pc,t)
                        p=Tessella.Model._occ_surface_point(g,uv...)
                        @test collect(p)≈A.model.get_value(1,etag,[t]) atol=1e-12
                        checked+=1
                    end
                end
            end
        end
        @test checked>=20
    finally
        A.finalize()
    end
end
