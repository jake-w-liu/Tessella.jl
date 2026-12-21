# `model.occ.chamfer` — BRepFilletAPI_MakeChamfer for planar-faced
# solids: each chamfered edge adds one half-space plane through the
# lines at distances d1/d2 inside its adjacent faces; the chamfered
# body is the (exact) extended half-space intersection.
using Test
using Tessella
const A=Tessella.API

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

# Edges of the box rooted at (x0,0,0) — bounding-box query.
function _edges_in_box(occ,x0)
    [t for (d,t) in occ.get_entities_in_bounding_box(
         x0-1e-9,-1e-9,-1e-9,x0+1+1e-9,1+1e-9,1+1e-9;dim=1)]
end

@testset "occ.chamfer" begin
    A.initialize(); occ=A.model.occ
    try
        # Single symmetric chamfer on a unit-cube edge: removes a
        # triangular prism of legs d — V = 1 - d²/2.
        v1=occ.add_box(0,0,0,1,1,1)
        e1=first(_edges_in_box(occ,0))
        out=occ.chamfer([v1],[e1],0.25,0.25)
        @test out==[(3,v1)]
        @test occ.get_mass(3,v1)≈1.0-0.25^2/2 atol=1e-9
        @test length(occ.get_entities(2))==7   # 6 faces + chamfer
        bb=occ.get_bounding_box(3,v1)
        @test all(collect(bb).≈(0.0,0.0,0.0,1.0,1.0,1.0))

        # Asymmetric distances: legs d1,d2 → prism area d1*d2/2.
        v2=occ.add_box(2,0,0,1,1,1)
        e2=first(_edges_in_box(occ,2))
        occ.chamfer([v2],[e2],0.2,0.4)
        @test occ.get_mass(3,v2)≈1.0-0.2*0.4/2 atol=1e-9

        # The four vertical edges of a third cube — disjoint prisms,
        # no corner interaction: V = 1 - 4·d²/2.
        v3=occ.add_box(4,0,0,1,1,1)
        verts3=[t for t in _edges_in_box(occ,4)
                if (b=occ.get_bounding_box(1,t);
                    b[6]-b[3]>0.5 && b[4]-b[1]<1e-6 &&
                    b[5]-b[2]<1e-6)]
        @test length(verts3)==4
        occ.chamfer([v3],verts3,0.2,0.2)
        @test occ.get_mass(3,v3)≈1.0-4*0.2^2/2 atol=1e-9

        # Overrun rejection: a leg longer than the face reaches the
        # opposite corner.
        v4=occ.add_box(6,0,0,1,1,1)
        e4=first(_edges_in_box(occ,6))
        @test occursin("overruns",
                       _errtext(()->occ.chamfer([v4],[e4],1.1,1.1)))
        # Failed chamfer leaves the volume intact (atomicity).
        @test occ.get_mass(3,v4)≈1.0 atol=1e-9

        # Unknown entities and edges of other volumes reject.
        @test occursin("unknown OCC Volume",
                       _errtext(()->occ.chamfer([99999],[1],0.1,0.1)))
        @test occursin("unknown OCC Curve",
                       _errtext(()->occ.chamfer([v1],[99999],0.1,0.1)))
        e_v1=first(_edges_in_box(occ,0))
        @test occursin("not an edge",
                       _errtext(()->occ.chamfer([v4],[e_v1],0.1,0.1)))
    finally
        A.finalize()
    end
end

@testset "Chamfer several volumes at once, numbered as Gmsh numbers them" begin
    # Gmsh 4.15.2 chamfers the compound of every listed volume: each edge
    # goes to the volume that owns it, the chamfered solids come back first
    # (in the order of their first edge), then the untouched ones in the
    # order listed; an edge of no listed volume is ignored. Every curve had
    # to be an edge of every volume. Expected tags and masses are Gmsh's.
    occ=A.model.occ
    xmid(t)=(b=occ.get_bounding_box(3,t); (b[1]+b[4])/2)
    xedge(k)=only(t for (d,t) in occ.get_entities_in_bounding_box(
        3k-0.01,-0.01,-0.01,3k+1.01,0.01,0.01;dim=1))
    zedge(k)=only(t for (d,t) in occ.get_entities_in_bounding_box(
        3k+0.99,0.99,-0.01,3k+1.01,1.01,1.01;dim=1))
    function boxes(n)
        A.initialize(); A.option("General.Terminal",0)
        vs=[occ.add_box(3i,0,0,1,1,1) for i in 0:n-1]
        occ.synchronize()
        return vs
    end
    face(e)=A.model.get_adjacencies(1,e)[1][1]
    for (n,vols,edges,want) in (
            (2,[1,2],[(0,:x),(1,:x)],[(0.5,0.995),(3.5,0.995)]),
            (2,[1,2],[(1,:x)],[(3.5,0.995),(0.5,1.0)]),
            (2,[2,1],[(0,:x)],[(0.5,0.995),(3.5,1.0)]),
            (3,[3,2,1],[(1,:x),(0,:z)],[(3.5,0.995),(0.5,0.995),(6.5,1.0)]))
        boxes(n)
        try
            es=[k==:x ? xedge(b) : zedge(b) for (b,k) in edges]
            r=occ.chamfer(vols,es,face.(es),[0.1]); occ.synchronize()
            @test r==[(3,i) for i in 1:n]
            got=Float64[]
            for (_,t) in r
                push!(got,xmid(t),occ.get_mass(3,t))
            end
            @test got≈collect(Iterators.flatten(want)) rtol=1e-12
        finally
            A.finalize()
        end
    end
    boxes(2)
    try
        r=occ.chamfer([1,2],[xedge(1)],[face(xedge(1))],[0.1]); occ.synchronize()
        @test r==[(3,1),(3,2)]
        @test [length(occ.get_entities(d)) for d in 0:3]==[18,27,13,2]
        bnd(d,t)=Int.(collect(A.model.get_adjacencies(d,t)[2]))
        @test bnd(2,1)==[1,2,4,5,3]
        @test bnd(2,3)==[2,7,10,9]
        @test bnd(2,8)==[16,19,18,17]
        @test bnd(1,16)==[12,11]
    finally
        A.finalize()
    end
    boxes(2)
    try
        es=[xedge(0),xedge(1)]
        r=occ.chamfer([1],es,face.(es),[0.1]); occ.synchronize()
        @test r==[(3,3)]
        @test occ.get_mass(3,2)≈1.0 rtol=1e-14
        @test occ.get_mass(3,3)≈0.995 rtol=1e-12
        m=A.CURRENT[]; k0=deepcopy(m.occ_kernel)
        e=xedge(1)
        @test occursin("not an edge",_errtext(()->occ.chamfer([3],[e],[face(e)],[0.1])))
        @test occursin("listed twice",_errtext(()->occ.chamfer([2,2],[e],[face(e)],[0.1])))
        @test m.occ_kernel==k0
    finally
        A.finalize()
    end
end

@testset "Two chamfers at a non-right corner keep each face on its own plane" begin
    # Chamfering two edges of a wedge that meet at its 45-degree corner:
    # the chamfer face of the later edge took the earlier edge's plane
    # record when both faces of the earlier edge bordered it, so the
    # result depended on the request order ([5,8] 0.485978, [8,5]
    # 0.491902; [5,7] 0.487614). Volumes are Gmsh 4.15.2's, which do not
    # depend on the order.
    occ=A.model.occ
    for (lst,vol) in (([5,8],0.491901352817994),([8,5],0.491901352817994),
                      ([5,7],0.489996951672795),([7,5],0.489996951672795),
                      ([7,8],0.488900336708926),([8,7],0.488900336708926),
                      ([2,5],0.491631132760734),([1,4],0.4905))
        A.initialize(); A.option("General.Terminal",0)
        try
            v=occ.add_wedge(0,0,0,1,1,1); occ.synchronize()
            f=[A.model.get_adjacencies(1,t)[1][1] for t in lst]
            r=occ.chamfer([v],lst,f,[0.1]); occ.synchronize()
            @test occ.get_mass(3,r[1][2])≈vol rtol=1e-12
            # every plane face's vertices lie on its plane record
            k=A.CURRENT[].occ_kernel; off=0.0
            for ((d,t),fid) in k.bindings
                d==2 || continue
                fg=k.shapes[fid].geometry.geometry
                get(fg,:occ,nothing)===:plane || continue
                n=fg.axis./sqrt(sum(abs2,fg.axis))
                for w in k.shapes[fid].children, (u,_) in k.shapes[w].geometry.uses,
                        c in k.shapes[u].children
                    off=max(off,abs(sum((k.shapes[c].geometry.point.-fg.center).*n)))
                end
            end
            @test off<1e-12
        finally
            A.finalize()
        end
    end
end

@testset "Three chamfers at a corner follow OpenCASCADE's corner rule" begin
    # ChFi3d_ChBuilder::PerformThreeCorner: the corner is the triangle of
    # the chamfer lines' crossings, or a quadrilateral (a plane when its
    # four points are coplanar, else the bilinear patch on its straight
    # sides). The corner plane was always pv+(u_i+u_j)d, right only at a
    # right-angled corner with equal distances (wedge 0.485654, Gmsh
    # 0.485517), and different distances were refused. Volumes, counts and
    # the patch area are Gmsh 4.15.2's.
    occ=A.model.occ
    function at(p)
        out=Int[]
        for (d,t) in occ.get_entities(1)
            for (_,q) in A.model.get_boundary([(1,t)],false,false,false)
                b=occ.get_bounding_box(0,abs(q))
                maximum(abs.(collect(b[1:3]).-p))<1e-9 && (push!(out,t); break)
            end
        end
        return out
    end
    wedge()=occ.add_wedge(0,0,0,1,1,1)
    wedge5()=occ.add_wedge(0,0,0,1,1,1;ltx=0.5)
    box()=occ.add_box(0,0,0,1,1,1)
    function prism()
        p=[occ.add_point(0,0,0),occ.add_point(1,0,0),occ.add_point(0.5,sqrt(3)/2,0)]
        l=[occ.add_line(p[i],p[mod1(i+1,3)]) for i in 1:3]
        s=occ.add_plane_surface([occ.add_curve_loop(l)])
        return only(t for (d,t) in occ.extrude([(2,s)],0,0,1) if d==3)
    end
    function skew()
        p=[occ.add_point(x,y,0) for (x,y) in ((0,0),(1,0),(1.3,0.9),(0.3,0.9))]
        l=[occ.add_line(p[i],p[mod1(i+1,4)]) for i in 1:4]
        s=occ.add_plane_surface([occ.add_curve_loop(l)])
        return only(t for (d,t) in occ.extrude([(2,s)],0.2,0.3,1) if d==3)
    end
    # (solid, corner, distances, order, volume, points, patch area or 0)
    for (make,corner,ds,ord,vol,np,patch) in (
            (wedge,(1,0,0),[0.1],[1,2,3],0.485517171730055,12,0.01675650979),
            (wedge,(1,0,0),[0.1],[3,2,1],0.485517171730055,12,0.01675650979),
            (wedge,(1,0,0),[0.1],[2,3,1],0.485517171730055,12,0.01675650979),
            (wedge,(1,0,0),[0.2],[1,2,3],0.446563780711633,12,0.06702603916),
            (wedge5,(1,0,0),[0.1],[1,2,3],0.735645782294126,14,0.011559129342),
            (wedge5,(0.5,1,0),[0.1],[1,2,3],0.737946491835334,14,0.0),
            (wedge5,(0,1,0),[0.1],[1,2,3],0.738083333333333,13,0.0),
            (box,(0,0,0),[0.1],[1,2,3],0.985666666666667,13,0.0),
            (box,(0,0,0),[0.2,0.1,0.1],[1,2,3],0.971166666666667,14,0.0),
            (box,(0,0,0),[0.1,0.2,0.1],[1,2,3],0.971166666666667,14,0.0),
            (box,(0,0,0),[0.12,0.1,0.1],[1,2,3],0.983613333333333,13,0.0),
            (box,(0,0,0),[0.1,0.15,0.2],[1,2,3],0.965729166666667,14,0.02998210299),
            (box,(0,0,0),[0.1,0.2,0.1,0.2,0.1,0.2],[1,2,3],0.972,13,0.0),
            (prism,(0,0,0),[0.1],[1,2,3],0.41968821915046,12,0.012241851692),
            (skew,(0,0,0),[0.1],[1,2,3],0.88605380798281,13,0.0),
            (skew,(1,0,0),[0.1],[1,2,3],0.885981166518092,14,0.014628312553))
        A.initialize(); A.option("General.Terminal",0)
        try
            v=make(); occ.synchronize()
            es=at(corner)[ord]
            fs=[A.model.get_adjacencies(1,t)[1][1] for t in es]
            r=occ.chamfer([v],es,fs,ds); occ.synchronize()
            @test occ.get_mass(3,r[1][2])≈vol rtol=1e-12
            @test length(occ.get_entities(0))==np
            curved=[t for (_,t) in occ.get_entities(2) if A.model.get_type(2,t)!="Plane"]
            @test length(curved)==(patch>0 ? 1 : 0)
            if patch>0
                @test A.model.get_type(2,only(curved))=="BSpline surface"
                @test occ.get_mass(2,only(curved))≈patch rtol=1e-9
            end
        finally
            A.finalize()
        end
    end
    # the bilinear corner meshes
    A.initialize(); A.option("General.Terminal",0)
    try
        v=wedge(); occ.synchronize()
        es=at((1,0,0)); fs=[A.model.get_adjacencies(1,t)[1][1] for t in es]
        r=occ.chamfer([v],es,fs,[0.1]); occ.synchronize()
        A.option("Mesh.MeshSizeMax",0.1)
        A.mesh.generate(3)
        ets,etags,_=A.mesh.get_elements(3,r[1][2])
        @test !isempty(etags[findfirst(==(4),ets)])
    finally
        A.finalize()
    end
end

@testset "Chamfers keep their shape and numbering on any scale" begin
    # The chamfer's tolerances were an absolute 1e-7: a 1e-6 cube chamfered
    # by 1e-7 lost nothing (volume ratio 1.0 for 0.995), two edges failed
    # and three gave 0.998631 with V-E+F = -1. They are relative to the
    # solid now. Ratios are the unit cube's (Gmsh 4.15.2: 0.995, 0.990333,
    # 0.985667; Gmsh crashes on parts below 1e-4).
    occ=A.model.occ
    topo()=[(c,Int.(collect(A.model.get_adjacencies(1,c)[2]))) for (_,c) in A.model.get_entities(1)]
    for (n,ratio,counts) in ((1,0.995,[10,15,7,1]),(2,0.9903333333333333,[11,17,8,1]),
                             (3,0.9856666666666667,[13,21,10,1]))
        ref=nothing
        for (s,off) in ((1.0,0.0),(1e-6,0.0),(1e-3,0.0),(1e3,0.0),(1.0,1e6),(1e-3,1.0))
            A.initialize(); A.option("General.Terminal",0)
            try
                v=occ.add_box(off,off,off,s,s,s); occ.synchronize()
                e=[1,4,9][1:n]; f=[A.model.get_adjacencies(1,t)[1][1] for t in e]
                r=occ.chamfer([v],e,f,[0.1s]); occ.synchronize()
                @test occ.get_mass(3,r[1][2])/s^3≈ratio rtol=(off==0 ? 1e-12 : 1e-9)
                @test [length(occ.get_entities(d)) for d in 0:3]==counts
                ref===nothing && (ref=topo())
                @test topo()==ref
            finally
                A.finalize()
            end
        end
    end
    # a bilinear corner patch on a 1e-5 wedge; on a 1e-6 one it needs an
    # edge of 7.7e-8, below Precision::Confusion: refused, model unchanged
    for (s,ok) in ((1e-5,true),(1e-6,false))
        A.initialize(); A.option("General.Terminal",0)
        try
            v=occ.add_wedge(0,0,0,s,s,s); occ.synchronize()
            es=[5,7,8]; f=[A.model.get_adjacencies(1,t)[1][1] for t in es]
            if ok
                r=occ.chamfer([v],es,f,[0.1s]); occ.synchronize()
                @test occ.get_mass(3,r[1][2])/s^3≈0.485517171730055 rtol=1e-10
                @test [length(occ.get_entities(d)) for d in 0:3]==[12,19,9,1]
            else
                k0=deepcopy(A.CURRENT[].occ_kernel)
                @test occursin("shorter than Precision::Confusion",
                               _errtext(()->occ.chamfer([v],es,f,[0.1s])))
                @test A.CURRENT[].occ_kernel==k0
            end
        finally
            A.finalize()
        end
    end
end
