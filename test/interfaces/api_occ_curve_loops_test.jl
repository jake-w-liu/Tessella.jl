# `model.occ.addCurveLoops` — `OCC_Internals::addCurveLoops` searches the
# given curves for closed loops (`ShapeAnalysis_FreeBounds` semantics:
# endpoints connect on `Precision::Confusion` coincidence, not just shared
# vertex entities). Each closed walk publishes a curve loop under a fresh
# tag; unconsumed curves come back as leftovers.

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

function _poly_edges(occ,pts;closed=true)
    n=length(pts)
    ps=[occ.add_point(p...) for p in pts]
    [occ.add_line(ps[i],ps[mod1(i+1,n)]) for i in 1:(closed ? n : n-1)]
end

@testset "occ.add_curve_loops" begin
    occ=_occ_setup()
    try
        # Plain closed square -> one loop, no leftovers.
        es=_poly_edges(occ,[(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.)])
        loops,leftover=occ.add_curve_loops(es)
        @test length(loops)==1
        @test isempty(leftover)
        @test loops[1] isa Int
        # The found loop is a real closed wire usable by add_plane_surface.
        f=occ.add_plane_surface([loops[1]])
        @test occ.get_mass(2,f)≈1.0

        # Square plus a dangling edge -> loop + one leftover.
        es2=_poly_edges(occ,[(0.,0.,2.),(1.,0.,2.),(1.,1.,2.),(0.,1.,2.)])
        tail=occ.add_line(occ.add_point(2.0,0.0,2.0),
                          occ.add_point(3.0,0.0,2.0))
        loops,leftover=occ.add_curve_loops(vcat(es2,tail))
        @test length(loops)==1
        @test leftover==[tail]

        # Two disjoint triangles -> two loops.
        t1=_poly_edges(occ,[(0.,0.,4.),(1.,0.,4.),(0.,1.,4.)])
        t2=_poly_edges(occ,[(2.,0.,4.),(3.,0.,4.),(2.,1.,4.)])
        loops,leftover=occ.add_curve_loops(vcat(t1,t2))
        @test length(loops)==2
        @test isempty(leftover)

        # Purely open chain -> no loops, everything returns.
        open_es=_poly_edges(occ,[(0.,0.,6.),(1.,0.,6.),(2.,0.,6.)];
                            closed=false)
        loops,leftover=occ.add_curve_loops(open_es)
        @test isempty(loops)
        @test sort(leftover)==sort(open_es)

        # Single closed circle edge is a loop by itself.
        c=occ.add_circle(0.0,0.0,8.0,1.0)
        loops,leftover=occ.add_curve_loops([c])
        @test length(loops)==1
        @test isempty(leftover)

        # Figure-8: two squares sharing only vertex v8 — discovery must not
        # fuse them into one self-touching wire.
        v8=occ.add_point(4.0,0.0,0.0)
        sq1=[occ.add_line(v8,occ.add_point(5.0,0.0,0.0)),
             occ.add_line(occ.add_point(5.0,0.0,0.0),
                          occ.add_point(5.0,1.0,0.0)),
             occ.add_line(occ.add_point(5.0,1.0,0.0),
                          occ.add_point(4.0,1.0,0.0)),
             occ.add_line(occ.add_point(4.0,1.0,0.0),v8)]
        sq2=[occ.add_line(v8,occ.add_point(3.0,0.0,0.0)),
             occ.add_line(occ.add_point(3.0,0.0,0.0),
                          occ.add_point(3.0,-1.0,0.0)),
             occ.add_line(occ.add_point(3.0,-1.0,0.0),
                          occ.add_point(4.0,-1.0,0.0)),
             occ.add_line(occ.add_point(4.0,-1.0,0.0),v8)]
        # Interleave the edge order so the walk is tempted to mix loops.
        loops,leftover=occ.add_curve_loops(
            [sq1[1],sq2[1],sq1[2],sq2[2],sq1[3],sq2[3],sq1[4],sq2[4]])
        @test length(loops)==2
        @test isempty(leftover)
        for loop in loops
            f=occ.add_plane_surface([loop])
            @test occ.get_mass(2,f)≈1.0
        end

        # Coincident-but-distinct vertices still connect (FreeBounds).
        q1=[occ.add_line(occ.add_point(0.0,0.0,10.0),
                         occ.add_point(1.0,0.0,10.0)),
            occ.add_line(occ.add_point(1.0,0.0,10.0),
                         occ.add_point(1.0,1.0,10.0)),
            occ.add_line(occ.add_point(1.0,1.0,10.0),
                         occ.add_point(0.0,1.0,10.0)),
            occ.add_line(occ.add_point(0.0,1.0,10.0),
                         occ.add_point(0.0,0.0,10.0))]
        loops,leftover=occ.add_curve_loops(q1)
        @test length(loops)==1
        @test isempty(leftover)

        # Unknown tags reject atomically; empty input returns empty.
        @test occursin("unknown OCC Curve",
                       _errtext(()->occ.add_curve_loops([99999])))
        loops,leftover=occ.add_curve_loops(Int[])
        @test isempty(loops) && isempty(leftover)
    finally
        A.finalize()
    end
end

# `OCC_Internals::addWire`/`addCurveLoop`: `BRepBuilderAPI_MakeWire::Add`
# attaches each curve at either free end of the wire under construction
# (the first curve keeps its direction), copies a curve whose end only
# coincides with a wire vertex (the copy is bound under a new curve tag),
# drops a curve that touches nothing yet, and a negative first tag binds the
# reversed wire. `BRepTools_WireExplorer` gives the traversal, and
# `addPlaneSurface`'s `ShapeFix_Face` rebuilds a wire whose stored order does
# not chain, binding it under the next wire tag. Every expected value below
# was printed by Gmsh 4.15.2 (OpenCASCADE 7.8.1) on the same input.
@testset "occ.add_curve_loop edge order (BRepBuilderAPI_MakeWire)" begin
    kern()=A._with_model(m->m.occ_kernel)
    function traversal(w)
        k=kern()
        return [(rev ? -1 : 1)*k.shape_tags[id][2]
                for (id,rev) in k.shapes[k.bindings[(-1,w)]].geometry.uses]
    end
    function square(occ;shared=true,scale=1.0)
        P=[(0.0,0.0),(1.0,0.0),(1.0,1.0),(0.0,1.0)]
        shared || return [occ.add_line(occ.add_point(P[i]...,0.0),
                                       occ.add_point(P[mod1(i+1,4)]...,0.0))
                          for i in 1:4]
        p=[occ.add_point(scale*x,scale*y,0.0) for (x,y) in P]
        return [occ.add_line(p[i],p[mod1(i+1,4)]) for i in 1:4]
    end
    function face(occ,wires)
        s=occ.add_plane_surface(wires)
        occ.synchronize()
        loops,curves=occ.get_curve_loops(s)
        bnd=[t for (_,t) in A.model.get_boundary([(2,s)],false,true)]
        lo,hi=A.model.get_parametrization_bounds(2,s)
        n=A.model.get_normal(s,[(lo[1]+hi[1])/2,(lo[2]+hi[2])/2])
        m=A._with_model(identity)
        return (s=s,loops=loops,curves=curves,bnd=bnd,n=n,
                area=occ.get_mass(2,s),
                ents=sort!([t for (_,t) in A.model.get_entities(1)]),
                gloops=[m.loops[l] for l in m.surfaces[s]])
    end
    function in_model(f)
        occ=_occ_setup()
        try
            return f(occ)
        finally
            A.finalize()
        end
    end
    # (order, wire tag rebound by the face, outer curves, boundary, normal z)
    square_cases=(([4,3,2,1],2,[4,1,2,3],[4,1,2,3],1.0),
                  ([-4,-3,-2,-1],2,[1,4,3,2],[-1,-4,-3,-2],-1.0),
                  ([-1,-2,-3,-4],1,[4,3,2,1],[-4,-3,-2,-1],-1.0),
                  ([1,2,4,3],2,[1,2,3,4],[1,2,3,4],1.0),
                  ([2,1,4,3],2,[2,3,4,1],[2,3,4,1],1.0),
                  ([-2,1,4,3],2,[3,2,1,4],[-3,-2,-1,-4],-1.0),
                  ([1,-2,3,-4],1,[1,2,3,4],[1,2,3,4],1.0))
    for (order,loop,curves,bnd,nz) in square_cases
        in_model() do occ
            square(occ)
            @test occ.add_curve_loop(order)==1
            r=face(occ,[1])
            @test r.loops==[loop]
            @test r.curves==[curves]
            @test r.bnd==bnd
            @test r.gloops==[bnd]
            @test r.n≈[0.0,0.0,nz] atol=1e-12
            @test r.area≈1.0 atol=1e-12
            @test r.ents==[1,2,3,4]
        end
    end
    for order in ([1,3,2,4],[3,1,2,4])
        in_model() do occ
            square(occ)
            @test occursin("Curve loop is not closed",
                           _errtext(()->occ.add_curve_loop(order)))
            @test occ.get_max_tag(-1)==0
        end
    end
    # Unshared corners: MakeWire copies each curve it attaches through a
    # coincident (not shared) vertex; the copies take curve tags 5, 6, 7 in
    # the stored order and the face meshes (synchronize used to refuse it).
    for (order,loop,curves,bnd,nz) in (([1,2,3,4],1,[1,5,6,7],[1,5,6,7],1.0),
                                       ([4,3,2,1],2,[4,7,6,5],[4,7,6,5],1.0),
                                       ([-1,-2,-3,-4],1,[5,6,7,1],[-5,-6,-7,-1],-1.0),
                                       ([2,1,4,3],2,[2,7,6,5],[2,7,6,5],1.0))
        in_model() do occ
            square(occ;shared=false)
            @test occ.add_curve_loop(order)==1
            r=face(occ,[1])
            @test (r.loops,r.curves,r.bnd)==([loop],[curves],bnd)
            @test r.n≈[0.0,0.0,nz] atol=1e-12
            @test r.ents==collect(1:7)
            A.option("Mesh.MeshSizeMax",0.25)
            A.mesh.generate(2)
            tris,_=A.mesh.get_elements_by_type(2)
            @test !isempty(tris)
        end
    end
    in_model() do occ
        square(occ;shared=false)
        @test occursin("Curve loop is not closed",
                       _errtext(()->occ.add_curve_loop([1,3,2,4])))
    end
    # Triangles, a quarter disk, three 120-degree arcs, a circle, two
    # half-circle arcs: (builder, order, rebound tag, curves, boundary, nz,
    # area).
    tri(occ)=(p=[occ.add_point(x,y,0.0) for (x,y) in ((0,0),(1,0),(0,1))];
              [occ.add_line(p[1],p[2]),occ.add_line(p[2],p[3]),
               occ.add_line(p[3],p[1])])
    quarter(occ)=(c=occ.add_point(0.0,0.0,0.0); a=occ.add_point(1.0,0.0,0.0);
                  b=occ.add_point(0.0,1.0,0.0);
                  [occ.add_circle_arc(a,c,b),occ.add_line(b,c),occ.add_line(c,a)])
    arcs3(occ)=(c=occ.add_point(0.0,0.0,0.0);
                p=[occ.add_point(cos(2pi*k/3),sin(2pi*k/3),0.0) for k in 0:2];
                [occ.add_circle_arc(p[k],c,p[mod1(k+1,3)]) for k in 1:3])
    circ(occ)=[occ.add_circle(0.0,0.0,0.0,1.0)]
    digon(occ)=(a=occ.add_point(1.0,0.0,0.0); b=occ.add_point(-1.0,0.0,0.0);
                t=occ.add_point(0.0,1.0,0.0); d=occ.add_point(0.0,-1.0,0.0);
                [occ.add_circle_arc(a,t,b;center=false),
                 occ.add_circle_arc(b,d,a;center=false)])
    shape_cases=((tri,[3,1,2],1,[3,1,2],[3,1,2],1.0,0.5),
                 (tri,[2,1,3],2,[2,3,1],[2,3,1],1.0,0.5),
                 (tri,[-2,-1,-3],2,[3,2,1],[-3,-2,-1],-1.0,0.5),
                 (quarter,[2,1,3],2,[2,3,1],[2,3,1],1.0,pi/4),
                 (quarter,[-3,-1,-2],1,[2,1,3],[-2,-1,-3],-1.0,pi/4),
                 (quarter,[3,2,1],2,[3,1,2],[3,1,2],1.0,pi/4),
                 (arcs3,[3,2,1],2,[3,1,2],[3,1,2],1.0,pi),
                 (arcs3,[-1,3,2],2,[2,1,3],[-2,-1,-3],-1.0,pi),
                 (circ,[-1],1,[1],[-1],-1.0,pi),
                 (digon,[2,1],1,[2,1],[2,1],1.0,pi),
                 (digon,[-1,2],1,[2,1],[-2,-1],-1.0,pi))
    for (build,order,loop,curves,bnd,nz,area) in shape_cases
        in_model() do occ
            build(occ)
            @test occ.add_curve_loop(order)==1
            r=face(occ,[1])
            @test (r.loops,r.curves,r.bnd)==([loop],[curves],bnd)
            @test r.n≈[0.0,0.0,nz] atol=1e-12
            @test r.area≈area atol=1e-9
        end
    end
    # BRepLib_FindSurface sums the edges in their stored order: the plane
    # origin of the triangle and of a pentagon follow it to the last bit.
    in_model() do occ
        tri(occ)
        occ.add_curve_loop([-2,-1,-3])
        s=occ.add_plane_surface([1])
        occ.synchronize()
        @test A.model.get_value(2,s,[0.0,0.0])==
              [0.35355339059327373,0.35355339059327373,0.0]
        lo,hi=A.model.get_parametrization_bounds(2,s)
        @test lo≈[-0.6464466094067263,-0.35355339059327373] atol=1e-15
        @test hi≈[0.35355339059327395,0.6464466094067265] atol=1e-15
    end
    pentagon(occ)=(p=[occ.add_point(x,y,0.3) for (x,y) in
                      ((-0.2,0.1),(0.7,-0.3),(1.3,0.45),(0.4,1.1),(-0.35,0.8))];
                   [occ.add_line(p[k],p[mod1(k+1,5)]) for k in 1:5])
    for (order,origin,curves) in (([1,2,3,4,5],[0.4310070310383568,0.42004564280631523,0.3],[1,2,3,4,5]),
                                  ([3,2,1,5,4],[0.4310070310383568,0.4200456428063152,0.3],[3,4,5,1,2]),
                                  ([5,4,3,2,1],[0.4310070310383569,0.42004564280631523,0.3],[5,1,2,3,4]),
                                  ([-3,4,5,1,2],[0.43100703103835686,0.4200456428063152,0.3],[2,1,5,4,3]))
        in_model() do occ
            pentagon(occ)
            occ.add_curve_loop(order)
            s=occ.add_plane_surface([1])
            occ.synchronize()
            @test A.model.get_value(2,s,[0.0,0.0])==origin
            @test last(occ.get_curve_loops(s))==[curves]
        end
    end
    # Open wires: the traversal starts at the end the first curve leaves
    # (the other end for a negative first tag); a curve that touches nothing
    # yet is dropped, as MakeWire does.
    polyline(occ)=(p=[occ.add_point(x,y,0.0) for (x,y) in
                      ((0,0),(1,0),(2,0.5),(3,0),(4,1))];
                   [occ.add_line(p[k],p[k+1]) for k in 1:4])
    for (order,trav) in (([4,3,2,1],[1,2,3,4]),([-1,2,3,4],[-4,-3,-2,-1]),
                         ([-2,1,3,4],[-4,-3,-2,-1]),([3,2,4,1],[1,2,3,4]),
                         ([1,2,4,3],[1,2,3]),([3,1,2,4],[2,3,4]),
                         ([2,4,1,3],[1,2,3]))
        in_model() do occ
            polyline(occ)
            @test traversal(occ.add_wire(order))==trav
            @test occursin("Curve loop is not closed",
                           _errtext(()->occ.add_curve_loop(order)))
        end
    end
    # A far curve: rejected last or first, dropped in the middle. A wire
    # whose closure MakeWire never flagged is oriented by OpenCASCADE from
    # its least-squares plane, not from the wire, so Tessella refuses the
    # face instead of guessing that orientation.
    for order in ([1,2,3,4,5],[5,1,2,3,4])
        in_model() do occ
            square(occ); occ.add_line(occ.add_point(5.0,5.0,0.0),occ.add_point(6.0,5.0,0.0))
            @test occursin("Could not create wire",_errtext(()->occ.add_wire(order)))
            @test occursin("Could not create wire",_errtext(()->occ.add_curve_loop(order)))
        end
    end
    in_model() do occ
        square(occ); occ.add_line(occ.add_point(5.0,5.0,0.0),occ.add_point(6.0,5.0,0.0))
        @test occursin("Curve loop is not closed",
                       _errtext(()->occ.add_curve_loop([1,2,5,3,4])))
        w=occ.add_wire([1,2,5,3,4])
        @test traversal(w)==[1,2,3,4]
        @test occursin("not closed by BRepBuilderAPI_MakeWire",
                       _errtext(()->occ.add_plane_surface([w])))
        @test occ.get_max_tag(2)==0
    end
    # Branching input: a spur at a square corner traverses as one path; a
    # repeated curve or a wire the explorer cannot walk through is refused.
    in_model() do occ
        square(occ); occ.add_line(2,occ.add_point(2.0,0.0,0.0))
        @test occursin("Curve loop is not closed",
                       _errtext(()->occ.add_curve_loop([1,2,3,4,5])))
        @test traversal(occ.add_wire([1,2,3,4,5]))==[2,3,4,1,5]
        @test traversal(occ.add_wire([2,5,1,3,4]))==[-5,2,3,4,1]
        @test occursin("Could not create surface",
                       _errtext(()->occ.add_plane_surface([1])))
    end
    for order in ([1,1,2,3,4],[1,2,3,4,1])
        in_model() do occ
            square(occ)
            @test occursin("Curve loop is not closed",
                           _errtext(()->occ.add_curve_loop(order)))
            @test occursin("appears twice",_errtext(()->occ.add_wire(order)))
            @test occ.get_max_tag(-1)==0
        end
    end
    in_model() do occ
        circ(occ); occ.add_line(1,occ.add_point(2.0,0.0,0.0))
        @test traversal(occ.add_wire([1,2]))==[1,2]
        @test traversal(occ.add_wire([-2,1]))==[-2,-1]
        @test occursin("non-manifold",_errtext(()->occ.add_wire([2,1])))
        @test occursin("Curve loop is not closed",
                       _errtext(()->occ.add_curve_loop([1,2])))
    end
    # Holes: the face holds a hole wire reversed, so ShapeFix chains an
    # unordered hole from its last stored curve. Gmsh's oriented boundary is
    # the GModel loops (`get_boundary` checks the outer loop only: it
    # reverses a hole loop a second time, a separate defect).
    hole_cases=(([1,2,3,4],[6,5,8,7],[1,3],[1,2,3,4,-7,-6,-5,-8],1.0),
                ([4,3,2,1],[5,6,7,8],[3,2],[4,1,2,3,-8,-7,-6,-5],1.0),
                ([4,3,2,1],[6,5,8,7],[3,4],[4,1,2,3,-7,-6,-5,-8],1.0),
                ([-1,-2,-3,-4],[-5,-6,-7,-8],[1,2],[-4,-3,-2,-1,5,6,7,8],-1.0))
    for (outer,inner,loops,bnd,nz) in hole_cases
        in_model() do occ
            square(occ;scale=4.0)
            p=[occ.add_point(x,y,0.0) for (x,y) in ((1,1),(3,1),(3,3),(1,3))]
            [occ.add_line(p[k],p[mod1(k+1,4)]) for k in 1:4]
            @test occ.add_curve_loop(outer)==1
            @test occ.add_curve_loop(inner)==2
            r=face(occ,[1,2])
            @test r.loops==loops
            @test r.gloops==[bnd[1:4],bnd[5:8]]
            @test r.bnd[1:4]==bnd[1:4]
            @test first(r.curves)==[abs(t) for t in bnd[1:4]]
            @test r.n≈[0.0,0.0,nz] atol=1e-12
            @test r.area≈12.0 atol=1e-12
            A.option("Mesh.MeshSizeMax",0.25)
            A.mesh.generate(2)
            _,_,ntags=A.mesh.get_elements(2,r.s)
            nodes,coords,_=A.mesh.get_nodes()
            pos=Dict(nodes[i]=>(coords[3i-2],coords[3i-1]) for i in eachindex(nodes))
            @test !isempty(ntags)
            @test count(n->(q=pos[n]; 1.0+1e-9<q[1]<3.0-1e-9 && 1.0+1e-9<q[2]<3.0-1e-9),
                        unique(vcat(ntags...)))==0
        end
    end
    # The rebuilt wire takes the next wire tag at face creation, so later
    # curve loops number as in Gmsh.
    in_model() do occ
        square(occ)
        q=[occ.add_point(x,y,1.0) for (x,y) in ((0,0),(1,0),(1,1),(0,1))]
        [occ.add_line(q[k],q[mod1(k+1,4)]) for k in 1:4]
        @test occ.add_curve_loop([4,3,2,1])==1
        s1=occ.add_plane_surface([1])
        @test occ.add_curve_loop([5,6,7,8])==3
        s2=occ.add_plane_surface([3])
        @test occ.add_wire([8,7,6,5])==4
        @test occ.get_max_tag(-1)==4
        @test first(occ.get_curve_loops(s1))==[2]
        @test first(occ.get_curve_loops(s2))==[3]
    end
end

# MakeWire's vertex lookup scans the wire's vertices (O(n^2) per wire); large
# wires use a grid instead. Both give the same stored wire, including the
# copies made through coincident vertices and the curves dropped.
@testset "occ.add_wire vertex lookup: grid and scan agree" begin
    M=Tessella.Model
    function polygon(occ,n;split=0,offset=0.0,gap=0.0)
        P=[(offset+cos(2pi*k/n),offset+sin(2pi*k/n)) for k in 0:n-1]
        start=Int[]; stop=Int[]
        for k in 1:n
            push!(start,occ.add_point(P[k]...,0.0))
            if split>0 && k%split==0
                push!(stop,occ.add_point(P[k][1]+gap,P[k][2],0.0))
            else
                push!(stop,start[end])
            end
        end
        return [occ.add_line(start[k],stop[mod1(k+1,n)]) for k in 1:n]
    end
    for (n,split,offset,gap,shuffle) in ((7,0,0.0,0.0,[7,1,6,2,5,3,4]),
                                         (9,3,0.0,0.0,[9,8,7,6,5,4,3,2,1]),
                                         (9,2,4e-7,5e-8,[2,1,4,3,6,5,8,7,9]),
                                         (12,4,1e3,9e-8,[1,12,2,11,3,10,4,9,5,8,6,7]),
                                         (12,5,2e6,0.0,[6,5,4,3,2,1,7,8,9,10,11,12]))
        occ=_occ_setup()
        try
            tags=polygon(occ,n;split,offset,gap)
            k=A._with_model(m->m.occ_kernel)
            ids=[k.bindings[(1,tags[i])] for i in shuffle]
            grid=M._model_occ_make_wire(k,ids;grid_min=0)
            scan=M._model_occ_make_wire(k,ids;grid_min=typemax(Int))
            @test grid==scan
            @test grid[2]
        finally
            A.finalize()
        end
    end
    # A 3000-gon with unshared corners every 7 curves, given in reverse:
    # every curve joins at the wire's open end, the copies take the next
    # curve tags and the face is the full polygon.
    occ=_occ_setup()
    try
        n=3000
        tags=polygon(occ,n;split=7)
        w=occ.add_curve_loop(reverse(tags))
        s=occ.add_plane_surface([w])
        @test length(occ.get_entities(1))==n+n÷7
        @test length(only(last(occ.get_curve_loops(s))))==n
        @test occ.get_mass(2,s)≈n/2*sin(2pi/n) rtol=1e-12
    finally
        A.finalize()
    end
end

# BRepLib_FindSurface locates a wire's plane at the chord-weighted mean of
# points sampled on each edge — both ends of a line, 4 equally spaced
# parameters of a circle or ellipse, `degree` per knot span of a B-spline or
# Bezier curve — not at the mean of boundary samples. The plane origin is the
# face's (u,v) = (0,0); values printed by Gmsh 4.15.2.
@testset "occ.add_plane_surface plane origin (BRepLib_FindSurface)" begin
    function origin(f)
        A.initialize()
        occ=A.model.occ
        try
            s=f(occ)
            occ.synchronize()
            return (A.model.get_value(2,s,[0.0,0.0]),
                    A.model.get_parametrization_bounds(2,s)...,occ.get_mass(2,s))
        finally
            A.finalize()
        end
    end
    quarter=origin() do occ
        c=occ.add_point(0.0,0.0,0.0); a=occ.add_point(1.0,0.0,0.0); b=occ.add_point(0.0,1.0,0.0)
        occ.add_plane_surface([occ.add_curve_loop([occ.add_circle_arc(a,c,b),
                                                   occ.add_line(b,c),occ.add_line(c,a)])])
    end
    @test quarter[1]≈[0.4125981418727756,0.41259814187277555,0.0] atol=1e-15
    @test quarter[2]≈[-0.4125981418727756,-0.41259814187277566] atol=1e-15
    @test quarter[3]≈[0.5874018581272245,0.5874018581272245] atol=1e-15
    @test quarter[4]≈pi/4 atol=1e-14
    half=origin() do occ
        a=occ.add_point(1.0,0.0,0.0); m=occ.add_point(0.0,1.0,0.0); b=occ.add_point(-1.0,0.0,0.0)
        occ.add_plane_surface([occ.add_curve_loop([occ.add_circle_arc(a,m,b;center=false),
                                                   occ.add_line(b,a)])])
    end
    @test half[1]≈[0.0,0.34641016151377546,0.0] atol=1e-15
    sector=origin() do occ
        c=occ.add_point(0.0,0.0,0.0)
        e=occ.add_ellipse(0.0,0.0,0.0,2.0,1.0;angle1=0.0,angle2=pi/2)
        occ.synchronize()
        v=[abs(t) for (_,t) in A.model.get_boundary([(1,e)],false,false)]
        occ.add_plane_surface([occ.add_curve_loop([e,occ.add_line(v[2],c),occ.add_line(c,v[1])])])
    end
    @test sector[1]≈[0.8677174913591706,0.39709309422876893,0.0] atol=1e-15
    bezier=origin() do occ
        p=[occ.add_point(x,y,0.0) for (x,y) in ((0.0,5.0),(0.5,6.0),(1.0,5.0))]
        occ.add_plane_surface([occ.add_wire([occ.add_bezier(p),occ.add_line(p[3],p[1])])])
    end
    @test bezier[1]≈[0.5,5.146446609406726,0.0] atol=1e-14
    @test bezier[4]≈1/3 atol=1e-12
    bspline=origin() do occ
        q=[occ.add_point(x,y,0.0) for (x,y) in ((0,0),(0.3,0.8),(1.0,1.0),(1.6,0.6),(2,0))]
        occ.add_plane_surface([occ.add_curve_loop([occ.add_bspline(q;degree=2),
                                                   occ.add_line(q[end],q[1])])])
    end
    @test bspline[1]≈[0.9762099567786504,0.32670926642006015,0.0] atol=1e-14
    rounded=origin(occ->occ.add_rectangle(-0.3,0.2,0.1,3.0,1.5;roundedRadius=0.4))
    @test rounded[1]≈[1.2,0.9500000000000001,0.10000000000000002] atol=1e-15
    disk=origin() do occ
        occ.add_plane_surface([occ.add_curve_loop([occ.add_circle(0.3,0.2,0.0,1.5)])])
    end
    @test disk[1]≈[0.3,0.19999999999999996,0.0] atol=1e-15
end
