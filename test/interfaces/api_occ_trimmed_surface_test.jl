# `model.occ.addTrimmedSurface` — `BRepBuilderAPI_MakeFace(S,W)` bounded
# faces on a parametric base. Edges project to `lin2d`/`spl2d` pcurves;
# no surfaceTag falls back to the plane path. Failures are atomic.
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

# Face of `vol` with the largest mass — picks the barrel over the caps.
function _biggest_face(occ)
    best=(0.0,-1)
    for (d,t) in occ.get_entities(2)
        m=occ.get_mass(2,t)
        m>best[1] && (best=(m,t))
    end
    return best[2]
end

@testset "occ.add_trimmed_surface" begin
    occ=_occ_setup()
    try
        # ── plane fallback: no surfaceTag on a planar wire ──────────
        ps=[occ.add_point(q[1],q[2],0.0)
            for q in [(2.,0.),(2.,3.),(0.,3.),(0.,0.)]]
        w=occ.add_wire([occ.add_line(ps[i],ps[mod1(i+1,4)]) for i in 1:4])
        f=occ.add_trimmed_surface(w)
        @test f>0
        @test occ.get_mass(2,f)≈6.0 atol=1e-9

        # ── explicit plane base with the same wire ──────────────────
        base=occ.get_entities(2)   # the face just made — any plane works
        f2=occ.add_trimmed_surface(w,first(t for (d,t) in base))
        @test f2>0
        @test occ.get_mass(2,f2)≈6.0 atol=1e-9

        # ── cylinder barrel trim: half-wrap strip ───────────────────
        # Barrel r=1, z∈[0,4]. Wire = two semicircle arcs on the barrel
        # (θ∈[0,π]) at z=2 and z=3 plus two vertical lines: a closed
        # on-surface loop bounding the θ∈[0,π], z∈[2,3] strip.
        occ.add_cylinder(0.,0.,0.,0.,0.,4.,1.)
        barrel=_biggest_face(occ)
        a=occ.add_point(1.,0.,2.); b=occ.add_point(-1.,0.,2.)
        c=occ.add_point(1.,0.,3.); d=occ.add_point(-1.,0.,3.)
        oc2=occ.add_point(0.,0.,2.); oc3=occ.add_point(0.,0.,3.)
        # The 180° arcs normalize to n=−z so both bulge −y; the wire
        # consumes the second arc reversed (d→c) for a coherent loop.
        arc_lo=occ.add_circle_arc(a,oc2,b)
        lft=occ.add_line(b,d)
        arc_hi=occ.add_circle_arc(c,oc3,d)
        rgt=occ.add_line(c,a)
        wt=occ.add_wire([arc_lo,lft,arc_hi,rgt])
        ft=occ.add_trimmed_surface(wt,barrel)
        @test ft>0
        # strip area = (arc length π·r)·(height 1) = π
        @test occ.get_mass(2,ft)≈π atol=1e-6
        # analytic centroid of the half-cylinder strip: `add_circle_arc`
        # normalizes the 180° a→b arc about n=−z, so the strip sits on
        # the −y side: centroid (0, −2r/π, mid-z).
        cx,cy,cz=occ.get_center_of_mass(2,ft)
        @test cx≈0.0 atol=1e-8
        @test cy≈-2/π atol=1e-6
        @test cz≈2.5 atol=1e-8
        xmin,ymin,zmin,xmax,ymax,zmax=occ.get_bounding_box(2,ft)
        @test xmin≈-1.0 atol=1e-4
        @test xmax≈1.0 atol=1e-4
        @test zmin≈2.0 atol=1e-4
        @test zmax≈3.0 atol=1e-4

        # ── chord edges project to spl2d (non-linear uv traces) ─────
        # Three lines between on-barrel points at different heights: the
        # straight 3-D chords project as curved uv splines bounding a
        # genuine curvilinear patch.
        q1=occ.add_point(1.,0.,1.); q2=occ.add_point(0.,1.,2.)
        q3=occ.add_point(-0.5,-sqrt(3)/2,1.5)
        wc=occ.add_wire([occ.add_line(q1,q2),occ.add_line(q2,q3),
                         occ.add_line(q3,q1)])
        fc=occ.add_trimmed_surface(wc,barrel)
        @test fc>0
        mc=occ.get_mass(2,fc)
        @test mc>0.1
        @test mc<8π   # strictly inside the barrel
        xc,yc,zc=occ.get_center_of_mass(2,fc)
        @test 1.0<zc<2.0                  # centroid within the height span
        @test xc*xc+yc*yc<1.0             # centroid inside the bore

        # ── atomicity ───────────────────────────────────────────────
        nfaces=length(occ.get_entities(2))
        @test occursin("unknown",_errtext(()->occ.add_trimmed_surface(99999)))
        @test occursin("unknown",_errtext(()->occ.add_trimmed_surface(wt,99999)))
        @test length(occ.get_entities(2))==nfaces
    finally
        A.finalize()
    end
end

# A B-spline face trimmed by a wire is the part of its patch inside the wire.
# Gmsh reports the box of the face's pcurves as its parametrization bounds
# (`OCCFace::parBounds` = `ShapeAnalysis::GetFaceUVBounds`) and projects onto
# that box, padded by max(1e-8·width, 1e-12) (`OCCFace::_setup` initializes
# its projector there). The flat cubic patch below has x=3u, y=3v, so each
# box is the wire's own box over 3. Expected values are Gmsh 4.15.2's.
@testset "occ trimmed B-spline faces report and project onto their uv box" begin
    occ=_occ_setup()
    try
        A.option("General.Terminal",0)
        function patch_points()
            tags=Int[]
            for j in 0:3, i in 0:3
                push!(tags,occ.add_point(Float64(i),Float64(j),0.0))
            end
            return tags
        end
        function polygon_wire(points)
            p=[occ.add_point(x,y,0.0) for (x,y) in points]
            return occ.add_wire([occ.add_line(p[k],p[mod1(k+1,length(p))]) for k in eachindex(p)])
        end
        rotated=let c=(1.6,1.4),a=deg2rad(30)
            [(c[1]+cos(a)*x-sin(a)*y,c[2]+sin(a)*x+cos(a)*y) for (x,y) in
             ((-0.5,-0.5),(-0.5,0.5),(0.5,0.5),(0.5,-0.5))]
        end
        # (wire corners, Gmsh bounds, [(query, closest point, parameters)])
        cases=(
            ([(1,1),(1,2),(2,2),(2,1)],
             ([1/3,1/3],[2/3,2/3]),
             [((1.8,1.5,0.7),(1.7999999999999998,1.5,0.0),(0.6,0.5)),
              ((4.0,1.5,1.5),(2.00000001,1.5,0.0),(0.66666667,0.5)),
              ((3.809698831278217,2.4567085809127245,1.5),(2.00000001,2.00000001,0.0),(0.66666667,0.66666667)),
              ((1.8444150891285809,2.331491579260158,-0.4),(1.844415089128581,2.00000001,0.0),(0.614805029709527,0.66666667)),
              ((-0.809698831278217,0.5432914190872759,1.5),(0.99999999,0.99999999,0.0),(0.33333333,0.33333333)),
              ((0.5,0.5,1.0),(0.99999999,0.99999999,0.0),(0.33333333,0.33333333)),
              ((3.0,3.0,-0.5),(2.00000001,2.00000001,0.0),(0.66666667,0.66666667)),
              ((1.5,1.5,-0.3),(1.5,1.5,0.0),(0.5,0.5))]),
            ([(0.3,1.7),(0.3,2.9),(1.1,2.9),(1.1,1.7)],
             ([0.09999999999999988,0.5666666666666665],[0.3666666666666667,0.9666666666666668]),
             [((1.06,2.3,0.7),(1.06,2.3,0.0),(0.35333333333333333,0.7666666666666666)),
              ((3.7,2.3,1.5),(1.100000008,2.3,0.0),(0.36666666933333336,0.7666666666666666)),
              ((1.1132981069542969,3.2977898951121896,-0.4),(1.100000008,2.9000000120000005,0.0),(0.36666666933333336,0.9666666706666668)),
              ((-0.6576450198781711,3.657645019878171,0.2),(0.2999999919999996,2.9000000120000005,0.0),(0.09999999733333322,0.9666666706666668)),
              ((-2.0716385975338607,1.1519497029047308,1.5),(0.2999999919999996,1.6999999879999996,0.0),(0.09999999733333322,0.5666666626666665)),
              ((1.4636753236814712,1.5363246763185283,-0.4),(1.100000008,1.6999999879999996,0.0),(0.36666666933333336,0.5666666626666665)),
              ((0.7,2.3,2.0),(0.7,2.3,0.0),(0.23333333333333334,0.7666666666666666))]),
            (rotated,
             ([0.3056624327025936,0.23899576603592682],[0.7610042339640732,0.6943375672974064]),
             [((2.02,1.4,0.7),(2.02,1.4,0.0),(0.6733333333333333,0.4666666666666666)),
              ((5.1,1.4,1.5),(2.2830127155524735,1.4,0.0),(0.7610042385174912,0.4666666666666666)),
              ((4.833578363789504,2.739392013277814,1.5),(2.2830127155524735,2.083012715552473,0.0),(0.7610042385174912,0.6943375718508243)),
              ((2.0821811247800133,2.564088210964221,-0.4),(2.0821811247800133,2.083012715552473,0.0),(0.694060374926671,0.6943375718508243)),
              ((0.016080810142133917,2.9839191898578665,0.2),(0.9169872844475273,2.083012715552473,0.0),(0.30566242814917577,0.6943375718508243)),
              ((-1.6335783637895038,0.060607986722186036,1.5),(0.9169872844475266,0.7169872844475264,0.0),(0.30566242814917555,0.2389957614825088)),
              ((2.49095454429505,0.5090454557049499,-0.4),(2.2830127155524735,0.7169872844475267,0.0),(0.7610042385174912,0.2389957614825089)),
              ((1.6,1.4,-0.3),(1.6,1.4,0.0),(0.5333333333333333,0.4666666666666666))]))
        for (corners,(lower,upper),queries) in cases
            face=occ.add_bspline_surface(patch_points(),4;wire_tags=[polygon_wire(corners)],wire_3d=true)
            occ.synchronize()
            b0,b1=A.model.get_parametrization_bounds(2,face)
            @test isapprox(b0,lower;atol=1e-12) && isapprox(b1,upper;atol=1e-12)
            for (query,point,parameters) in queries
                closest,uv=A.model.get_closest_point(2,face,collect(query))
                @test isapprox(closest,collect(point);atol=1e-9)
                @test isapprox(uv,collect(parameters);atol=1e-9)
                @test isapprox(A.model.get_parametrization(2,face,collect(query)),collect(parameters);atol=1e-9)
            end
            # The face meshes in its own box: every node's parameters lie in it.
            A.mesh.set_size(A.model.get_entities(0),0.1)
            A.mesh.generate(2)
            tags,_,uvs=A.mesh.get_nodes(2,face,true,true)
            @test length(tags)>100
            pad=1e-8*max(b1[1]-b0[1],b1[2]-b0[2])
            @test all(b0[1]-pad<=uvs[2k-1]<=b1[1]+pad && b0[2]-pad<=uvs[2k]<=b1[2]+pad for k in eachindex(tags))
            A.model.remove(); A.model.add("next")
        end
        # A face over its whole patch keeps the knot domain.
        full=occ.add_bspline_surface(patch_points(),4)
        occ.synchronize()
        @test A.model.get_parametrization_bounds(2,full)==([0.0,0.0],[1.0,1.0])
        @test isapprox(first(A.model.get_closest_point(2,full,[0.5,0.5,1.0])),[0.5,0.5,0.0];atol=1e-12)
        A.model.remove(); A.model.add("booleans")
        # Booleans on a trimmed face keep working on its stored box: the
        # square [1,2]² cut and intersected at x=1.4 by a box, and split
        # at x=1.5 by a plane; areas as Gmsh's.
        for (operation,areas) in ((:cut,[0.4]),(:intersect,[0.6]),(:fragment,[0.5,0.5,10.0]))
            face=occ.add_bspline_surface(patch_points(),4;
                wire_tags=[polygon_wire([(1,1),(1,2),(2,2),(2,1)])],wire_3d=true)
            if operation===:fragment
                r=occ.add_rectangle(1.5,-1,-1,2,5)
                occ.rotate([(2,r)],1.5,0,0,0,1,0,pi/2); occ.translate([(2,r)],1.0,0,0)
                occ.fragment([(2,face)],[(2,r)])
            else
                b=occ.add_box(1.4,0.5,-1,2,2,2)
                operation===:cut ? occ.cut([(2,face)],[(3,b)]) : occ.intersect([(2,face)],[(3,b)])
            end
            occ.synchronize()
            got=sort([occ.get_mass(2,t) for (_,t) in A.model.get_entities(2)])
            @test length(got)==length(areas) && isapprox(got,sort(areas);atol=1e-9)
            A.mesh.set_size(A.model.get_entities(0),0.1)
            A.mesh.generate(2)
            @test length(A.mesh.get_nodes()[1])>50
            A.model.remove(); A.model.add("next")
        end
    finally
        A.finalize()
    end
end

# A trim edge's pcurve follows its edge: lifted onto the support it stays
# within 1e-7 of the edge's size from the edge, or from the edge's projection
# where the edge leaves the surface. The 17-sample monotone fit it replaced
# was 1.8e-4 off on an elliptic trim of a cylinder, 5.7e-3 on a tilted
# circle of a sphere and 9.9e-4 from the projection of a spline (Gmsh 4.15.2:
# 2.6e-6, 5.8e-4 and 5.6e-6).
@testset "occ trimmed faces carry pcurves that follow their edges" begin
    occ=_occ_setup()
    try
        A.option("General.Terminal",0)
        Model=Tessella.Model
        ends(c)=(b=A.model.get_boundary([(1,c)],false,false);(b[1][2],b[2][2]))
        function quarter_cylinder()
            w=sqrt(0.5)
            pts=[occ.add_point(1,0,0),occ.add_point(1,1,0),occ.add_point(0,1,0),
                 occ.add_point(1,0,2),occ.add_point(1,1,2),occ.add_point(0,1,2)]
            return occ.add_bspline_surface(pts,3;degree_u=2,degree_v=1,weights=[1,w,1,1,w,1],
                knots_u=[0.0,1.0],multiplicities_u=[3,3],knots_v=[0.0,1.0],multiplicities_v=[2,2])
        end
        function barrel()
            v=occ.add_cylinder(0,0,0,0,0,2,1.0);occ.synchronize()
            faces=[t for (_,t) in A.model.get_boundary([(3,v)],false,false)]
            return faces[argmax([occ.get_mass(2,t) for t in faces])]
        end
        # The plane z = 1 + x/2 meets the cylinder in an ellipse; a horizontal
        # circle and two generators close the quarter.
        function ellipse_wire()
            e=occ.add_ellipse(0,0,1,sqrt(1.25),1.0;angle1=0.0,angle2=pi/2,
                              zAxis=[-0.5,0,1],xAxis=[1,0,0.5])
            c=occ.add_circle(0,0,0.3,1.0;angle1=0.0,angle2=pi/2)
            occ.synchronize()
            e0,e1=ends(e);c0,c1=ends(c)
            return occ.add_wire([e,occ.add_line(e1,c1),c,occ.add_line(c0,e0)]),Int[]
        end
        # A spline through points of the cylinder leaves it between them.
        function spline_wire()
            th=[0.1+1.3*k/6 for k in 0:6]
            pts=[occ.add_point(cos(t),sin(t),1.2+0.3*sin(3t)) for t in th]
            s=occ.add_spline(pts)
            c=occ.add_circle(0,0,0.3,1.0;angle1=th[1],angle2=th[end])
            occ.synchronize()
            c0,c1=ends(c)
            return occ.add_wire([s,occ.add_line(pts[end],c1),c,occ.add_line(c0,pts[1])]),[s]
        end
        function sphere_cap()
            v=occ.add_sphere(0,0,0,1.0);occ.synchronize()
            base=only(t for (_,t) in A.model.get_boundary([(3,v)],false,false))
            n=(0.0,sin(pi/3),cos(pi/3))
            c=occ.add_circle(0.8n[1],0.8n[2],0.8n[3],0.6;zAxis=collect(n),xAxis=[1.0,0,0])
            return base,occ.add_wire([c])
        end
        cases=((:barrel,ellipse_wire,0.35*pi+0.5),(:quarter,ellipse_wire,0.35*pi+0.5),
               (:barrel,spline_wire,nothing),(:quarter,spline_wire,nothing),(:sphere,nothing,0.4*pi))
        for (support,build,area) in cases
            if support===:sphere
                base,wire=sphere_cap();originals=Int[]
            else
                base=support===:barrel ? barrel() : quarter_cylinder()
                occ.synchronize()
                wire,originals=build()
            end
            occ.synchronize()
            face=occ.add_trimmed_surface(wire,base;wire_3d=true)
            occ.synchronize()
            # The pcurves follow their edges to 1e-7 of their size; so does the area.
            area===nothing || @test occ.get_mass(2,face)≈area rtol=1e-7
            A._with_model() do m
                g=m.surface_geometry[face];support_g=m.surface_geometry[base]
                for (_,signed) in A.model.get_boundary([(2,face)],false,false,false)
                    e=abs(signed);rec=m.curve_geometry[e];pc=g.pcurves[e].fwd
                    lo,hi=A.model.get_bounding_box(1,e)[1:3],A.model.get_bounding_box(1,e)[4:6]
                    tolerance=1e-7*sqrt(sum(abs2,collect(hi).-collect(lo)))
                    # a lifted edge keeps the parameter of the curve it was projected from
                    source=something(findfirst(o->begin
                        r=m.curve_geometry[o]
                        r.t0==rec.t0 && r.t1==rec.t1 && maximum(abs.(A.model.get_value(1,o,[rec.t0]).-
                            A.model.get_value(1,e,[rec.t0])))<1e-9
                    end,originals),0)
                    worst=0.0
                    for k in 0:200
                        t=rec.t0+(rec.t1-rec.t0)*k/200
                        uv=Model._occ_pcurve_d0(pc,t)
                        point=A.model.get_value(2,face,[uv[1],uv[2]])
                        target=if source==0
                            A.model.get_value(1,e,[t])
                        else
                            collect(Model._occ_surface_closest(support_g,
                                Tuple(A.model.get_value(1,originals[source],[t])),1.0)[3])
                        end
                        worst=max(worst,sqrt(sum(abs2,point.-target)))
                    end
                    @test worst<=tolerance
                end
            end
            A.option("Mesh.MeshSizeMax",0.08)
            A.mesh.generate(2)
            @test length(A.mesh.get_nodes(2,face,true)[1])>100
            A.model.remove(); A.model.add("next")
        end
    finally
        A.finalize()
    end
end
