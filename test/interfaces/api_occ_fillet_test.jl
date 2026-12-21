# `model.occ.fillet` — BRepFilletAPI_MakeFillet for planar-faced
# solids: each filleted edge becomes an exact cylindrical sector
# tangent to both adjacent faces; end vertices become circular arcs
# on the (orthogonal) corner faces.
using Test
using Tessella
const A=Tessella.API
const M=Tessella.Model

function _errtext(f)
    try
        f()
    catch err
        return sprint(showerror,err)
    end
    return ""
end

function _edges_in_box(occ,x0)
    [t for (d,t) in occ.get_entities_in_bounding_box(
         x0-1e-9,-1e-9,-1e-9,x0+1+1e-9,1+1e-9,1+1e-9;dim=1)]
end

@testset "occ.fillet" begin
    A.initialize(); occ=A.model.occ
    try
        # Single-edge fillet on a unit cube: removes the prism
        # between the edge and the tangent lines minus the cylinder
        # sector — V = 1 - r²(1-π/4)·L.
        r=0.25
        v1=occ.add_box(0,0,0,1,1,1)
        e1=first(_edges_in_box(occ,0))
        out=occ.fillet([v1],[e1],r)
        @test out==[(3,v1)]
        @test occ.get_mass(3,v1)≈1.0-r^2*(1-π/4) atol=1e-8

        # Four parallel edges — disjoint fillets.
        v2=occ.add_box(2,0,0,1,1,1)
        ves=[t for t in _edges_in_box(occ,2)
             if (b=occ.get_bounding_box(1,t);
                 b[6]-b[3]>0.5 && b[4]-b[1]<1e-6 && b[5]-b[2]<1e-6)]
        @test length(ves)==4
        occ.fillet([v2],ves,fill(0.15,4))
        @test occ.get_mass(3,v2)≈1.0-4*0.15^2*(1-π/4) atol=1e-8

        # Filleted edges sharing a vertex make a two-blend corner (the
        # cylinders meet on their intersection ellipse).
        v3=occ.add_box(4,0,0,1,1,1)
        es3=_edges_in_box(occ,4)
        # two edges incident at the same corner: pick any pair that
        # shares an endpoint — corner (4,0,0): the three edges whose
        # bbox contains that vertex
        corner=[t for t in es3
                if (b=occ.get_bounding_box(1,t);
                    abs(b[1]-4)<1e-6 && abs(b[2])<1e-6 &&
                    (abs(b[3])<1e-6 || abs(b[6])<1e-6))]
        @test length(corner)>=2
        occ.fillet([v3],corner[1:2],0.1)
        @test occ.get_mass(3,v3)≈1.0-(2*0.1^2*(1-π/4)-0.1^3*(5/3-π/2)) rtol=1e-12

        # Rejections.
        @test occursin("unknown OCC Volume",
                       _errtext(()->occ.fillet([99999],[1],0.1)))
        v4=occ.add_box(6,0,0,1,1,1)
        @test occursin("unknown OCC Curve",
                       _errtext(()->occ.fillet([v4],[99999],0.1)))
        @test occursin("radii must be positive",
                       _errtext(()->occ.fillet([v2],[1],0.0)))
        e_v1=first(_edges_in_box(occ,0))
        @test occursin("not an edge",
                       _errtext(()->occ.fillet([v3],[e_v1],0.1)))
    finally
        A.finalize()
    end
end

# `occ.fillet` on B-rep lofts (the t19 case): a full-circle rim shared
# by a cap face and the periodic tensor-B-spline lateral takes the
# swept rolling-ball path — each rim becomes a periodic tensor-NURBS
# fillet face, the kept faces are rebuilt as trimmed strips and the
# periodic seam edge (the same face on both uses) is skipped per-edge
# inside a list, while a seam-only request reports the upstream
# "no suitable edges" failure.
# Partial arcs and non-circle rims keep the upstream-style
# rejections, and oversized radii carry the spindle/overrun
# certificates.
@testset "occ.fillet loft rims" begin
    A.initialize(); occ=A.model.occ
    try
        # Three-circle smooth loft — the t19 volume.
        c1=occ.add_circle(0,0,0,0.5); l1=occ.add_curve_loop([c1])
        c2=occ.add_circle(0.1,0.05,1,0.1); l2=occ.add_curve_loop([c2])
        c3=occ.add_circle(-0.1,-0.1,2,0.3); l3=occ.add_curve_loop([c3])
        occ.add_thru_sections([l1,l2,l3]); occ.synchronize()
        m0=occ.get_mass(3,1)
        @test m0>0.31

        # The periodic seam spans the full height; the lateral face
        # owns both uses. It is skipped inside a mixed list, but a
        # seam-only request has no suitable edges — matching the
        # OCC "no suitable edges for chamfer or fillet" rejection.
        seam=[t for (d,t) in occ.get_entities(1)
              if (b=occ.get_bounding_box(1,t); b[6]-b[3]>1.0)]
        @test length(seam)==1
        @test occursin("no valid edges",
                       _errtext(()->occ.fillet([1],seam,0.1)))

        # The verbatim t19 edge list — `Unique(Boundary{Surface{f}})`
        # — carries both rims plus the seam; the rims take the swept
        # path and the seam is skipped inline.
        f=A.model.get_boundary([(3,1)],true,false,false)
        etags=sort!(unique!(abs.([t for (d,t) in
            A.model.get_boundary(f,false,false,false)])))
        @test length(etags)==3
        occ.fillet([1],etags,fill(0.1,length(etags))); occ.synchronize()
        m1=occ.get_mass(3,1)
        @test 0.28<m1<m0
        # Rebuilt boundary: trimmed lateral + both caps + 2 fillet
        # pipe faces (the volume's model tables track the rebuild).
        @test length(A.model.get_boundary([(3,1)],true,false,false))==5
        bb=occ.get_bounding_box(3,1)
        @test bb[1]>-0.8 && bb[4]<0.8 && bb[3]>-1e-6 && bb[6]<2.0+1e-6

        # The tangent rims and shortened seam meet at identical corners
        # of the lateral UV wire. A tiny reversal here overlaps a segment
        # when the constrained triangulation recovers this boundary.
        m=A._with_model(identity)
        lateral=only(t for (_,t) in A.model.get_boundary([(3,1)],true,false,false)
                     if get(m.surface_geometry[t],:trimmed,false) &&
                        length(m.loops[only(m.surfaces[t])])==4)
        wire=m.loops[only(m.surfaces[lateral])]
        traces=m.surface_geometry[lateral].pcurves
        function corner(edge,at_start)
            lo,hi=M._model_curve_param_bounds(m,abs(edge),"test")
            entry=traces[abs(edge)]
            pc=edge<0 && entry.rev!==nothing ? entry.rev : entry.fwd
            return M._occ_pcurve_d0(pc,(edge>0)==at_start ? lo : hi)
        end
        for i in eachindex(wire)
            @test corner(wire[i],false)==corner(wire[mod1(i+1,length(wire))],true)
        end

        # Copy/translate: the filleted B-rep is invariant under
        # rigid copies (trimmed-NURBS CDT quadrature level).
        dup=occ.copy([(3,1)]); occ.translate(dup,5,0,0); occ.synchronize()
        vc=dup[1][2]
        @test occ.get_mass(3,vc)≈m1 atol=2e-4
        g0=occ.get_center_of_mass(3,1); gc=occ.get_center_of_mass(3,vc)
        @test gc[1]≈g0[1]+5 atol=5e-4
        @test gc[2]≈g0[2] atol=5e-4
        @test gc[3]≈g0[3] atol=5e-4

        # Partial-circle rims stay rejected — the sector cylinder's
        # top/bottom rims are half arcs (z-span≈0, wide in x and y).
        v2=occ.add_cylinder(10,0,0,0,0,2,0.5;angle=pi)
        occ.synchronize()
        arcs=[t for (d,t) in occ.get_entities_in_bounding_box(
                9.4,-0.6,-0.1,10.6,0.6,2.1;dim=1)
              if (b=occ.get_bounding_box(1,t);
                  b[6]-b[3]<1e-6 && min(b[4]-b[1],b[5]-b[2])>0.3)]
        @test !isempty(arcs)
        @test occursin("full 2π circle",
                       _errtext(()->occ.fillet([v2],arcs[1:1],0.1)))

        # Non-circle rims keep the upstream rejection text.
        ec=occ.add_circle(20,0,0,0.5); lc=occ.add_curve_loop([ec])
        ee=occ.add_ellipse(20.05,0.02,1.0,0.4,0.25)
        le=occ.add_curve_loop([ee])
        ve=occ.add_thru_sections([lc,le])[1][2]; occ.synchronize()
        @test occursin("must be a line or a full circle",
                       _errtext(()->occ.fillet([ve],[ee],0.05)))

        # Oversized radii keep their certificates: the rolling tube
        # centre collapsing onto the rim axis (spindle) and the
        # tangent trace overrunning a face domain.
        d1=occ.add_circle(30,0,0,0.5); m4=occ.add_curve_loop([d1])
        d2=occ.add_circle(30.1,0.05,1,0.1); m5=occ.add_curve_loop([d2])
        d3=occ.add_circle(29.9,-0.1,2,0.3); m6=occ.add_curve_loop([d3])
        v4=occ.add_thru_sections([m4,m5,m6])[1][2]; occ.synchronize()
        # A smooth three-section loft owns new spline rims. The original
        # construction circle stays free and cannot carry a fillet.
        faces=A.model.get_boundary([(3,v4)],true,false,false)
        edges=unique(abs(t) for (_,t) in A.model.get_boundary(faces,false,false,false))
        bottom=only(t for t in edges if occ.get_bounding_box(1,t)[6]<1e-6)
        @test d1 ∉ edges
        @test occursin("not an edge shared",_errtext(()->occ.fillet([v4],[d1],0.4)))
        @test occursin("tube centre",_errtext(()->occ.fillet([v4],[bottom],0.4)))
        @test occursin("overruns",_errtext(()->occ.fillet([v4],[bottom],0.9)))
    finally
        A.finalize()
    end
end

# The rebuilt shell survives a sibling solid's import (t19 verbatim):
# `occ.fillet` rebinds the solid to a fresh kernel shell whose GModel
# surface loop reuses the orphaned tag, and the stale claim only
# releases once the shape GC sweeps the dead id — an `occ.remove` of
# an unrelated entity.  Until then both ids map to the same loop tag;
# deleting the loop with the stale id clobbered the live claimant, so
# the loft and the pipe resolved to the same surface list and the
# volume boundary write-back lost a shared `(2, ·)` source cell.
@testset "occ.fillet rebuilt shell survives sibling import" begin
    A.initialize(); occ=A.model.occ
    try
        c1=occ.add_circle(0,0,0,0.5); l1=occ.add_curve_loop([c1])
        c2=occ.add_circle(0.1,0.05,1,0.1); l2=occ.add_curve_loop([c2])
        c3=occ.add_circle(-0.1,-0.1,2,0.3); l3=occ.add_curve_loop([c3])
        occ.add_thru_sections([l1,l2,l3]); occ.synchronize()
        f=A.model.get_boundary([(3,1)],true,false,false)
        etags=sort!(unique!(abs.([t for (d,t) in
            A.model.get_boundary(f,false,false,false)])))
        occ.fillet([1],etags,fill(0.1,length(etags))); occ.synchronize()
        fillet_boundary=sort!(abs.([t for (d,t) in
            A.model.get_boundary([(3,1)],true,false,false)]))
        @test length(fillet_boundary)==5

        # Verbatim t19 pipe: spline spine, wire, rotated disk profile,
        # pipe, then `Delete{ Surface{1000} }` — the removal sweeps
        # the orphaned kernel shell before the next sync.
        pts=[occ.add_point(cos(θ),sin(θ),(i-1)/20;tag=999+i)
             for (i,θ) in enumerate(2pi .* (0:19) ./ 20)]
        sp=occ.add_spline(pts;tag=1000)
        w=occ.add_wire([sp];tag=1000)
        dk=occ.add_disk(1,0,0,0.2,0.2;tag=1000)
        occ.rotate([(2,dk)],0,0,0,1,0,0,pi/2)
        pipe=occ.add_pipe((2,dk),w)
        occ.remove([(2,dk)],false)
        occ.synchronize()
        pipe_tag=pipe[1][2]

        # The fillet loop keeps its claimant; each volume resolves
        # its own disjoint boundary.
        m=A._with_model(identity)
        loft_loop=only(m.volumes[1]);pipe_loop=only(m.volumes[pipe_tag])
        @test loft_loop!=pipe_loop
        @test sort!(abs.(m.surface_loops[loft_loop]))==fillet_boundary
        pipe_boundary=sort!(abs.(m.surface_loops[pipe_loop]))
        @test length(pipe_boundary)==3
        @test isempty(intersect(fillet_boundary,pipe_boundary))
        @test sort!(abs.([t for (d,t) in
            A.model.get_boundary([(3,pipe_tag)],true,false,false)]))==pipe_boundary

        # The verbatim `Mesh 3` edge: both solids fill their true
        # boundary and the subdivision write-back transports each
        # surface product once — no shared `(2, ·)` source cell loss.
        A.mesh.generate(3)
        for v in (1,pipe_tag)
            ets,etags,_=A.mesh.get_elements(3,v)
            i=findfirst(==(4),ets)
            @test i!==nothing
            @test !isempty(etags[i])
        end
    finally
        A.finalize()
    end
end

# The rebuilt fillet band owns periodic tensor-B-spline seam curves —
# closed native edges (`a==b`, `params` span `[0, 2π]`).  The native
# grader's station list is always open-style `[t0,…,t1]` (its
# `_gmsh_curve_parameters` pins `params[end]=t1`), so the close-point
# filter must protect the trailing endpoint station even on closed
# curves.  At tutorial density the last arc interval can fall inside
# the `0.3·size` close threshold; letting the filter remove the `t1`
# station silently truncates the stored discretization, the dim-1
# emitter then drops the last real interior vertex, and the emitted
# ring no longer covers the boundary the adjacent surfaces consume —
# the verbatim t19 `Mesh 3` write-back rejected exactly that gap
# (`no covering tetrahedron-edge chain`).  Grade every closed native
# curve in this fixture at that density and assert the `[t0,…,t1]`
# contract survives.
@testset "occ.fillet closed-curve endpoint station" begin
    A.initialize(); occ=A.model.occ
    try
        c1=occ.add_circle(0,0,0,0.5); l1=occ.add_curve_loop([c1])
        c2=occ.add_circle(0.1,0.05,1,0.1); l2=occ.add_curve_loop([c2])
        c3=occ.add_circle(-0.1,-0.1,2,0.3); l3=occ.add_curve_loop([c3])
        occ.add_thru_sections([l1,l2,l3]); occ.synchronize()
        f=A.model.get_boundary([(3,1)],true,false,false)
        etags=sort!(unique!(abs.([t for (d,t) in
            A.model.get_boundary(f,false,false,false)])))
        occ.fillet([1],etags,fill(0.1,length(etags))); occ.synchronize()
        m=A._with_model(identity)
        default=M._model_default_mesh1d_options(m,"test")
        opts=M._ModelMesh1DOptions((
            name===:lc_min ? 0.001 :
            name===:lc_max ? 0.3 :
            name===:from_curvature ? 20.0 :
            getfield(default,name) for name in fieldnames(M._ModelMesh1DOptions))...)
        closed=[c for (c,(a,b)) in sort!(collect(m.curves)) if a==b]
        @test !isempty(closed)
        for curve in closed
            t0,t1=M._model_curve_param_bounds(m,curve,"test")
            result=M._model_mesh_curve!(m,curve,opts,"test";
                                        _native_producer=true)
            params=result isa M._ModelNativeCurveGrade ?
                result.parameters : result
            @test params isa Vector{Float64}
            @test length(params)>=3
            @test params[1]==t0
            @test params[end]==t1
            @test all(u->t0<=u<=t1,params)
            @test issorted(params)
        end
    finally
        A.finalize()
    end
end

@testset "A refused fillet or chamfer leaves the kernel unchanged" begin
    # Gmsh validates before it edits OCC_Internals. Tessella's builders
    # refuse some requests late (after rebuilding faces): the kernel and
    # the entity list must still be the ones from before the call.
    A.initialize(); occ=A.model.occ
    try
        A.option("General.Terminal",0)
        b=occ.add_box(0,0,0,1,1,1); c=occ.add_cylinder(0.5,0.5,-0.1,0,0,1.2,0.2)
        out,_=occ.cut([(3,b)],[(3,c)]); occ.synchronize(); v=out[1][2]
        top=[t for (d,t) in occ.get_entities_in_bounding_box(
                 -0.01,-0.01,0.99,1.01,0.01,1.01;dim=1)]
        rim=[t for (d,t) in occ.get_entities_in_bounding_box(
                 0.29,0.29,0.99,0.71,0.71,1.01;dim=1)]
        m=A._with_model(identity); k0=deepcopy(m.occ_kernel); e0=occ.get_entities()
        ok=try
            occ.fillet([v],vcat(top,rim),[0.05]); true
        catch err
            err isa ArgumentError || rethrow(); false
        end
        if ok   # Gmsh 4.15.2 builds this one
            occ.synchronize()
            @test occ.get_mass(3,v)≈0.8730879495171546 rtol=1e-6
        else
            @test m.occ_kernel==k0
            @test occ.get_entities()==e0
        end
        # a 1e-6 box chamfered at two edges by 1e-7 fails while building a
        # face, after the old shell was released (Gmsh refuses the scale)
        A.model.add("tiny"); s=1e-6
        w=occ.add_box(0,0,0,s,s,s); occ.synchronize()
        edges=[t for (d,t) in occ.get_entities(1)
               if maximum(abs.(occ.get_bounding_box(1,t)[1:3]))<1e-12][1:2]
        faces=[A.model.get_adjacencies(1,t)[1][1] for t in edges]
        m=A._with_model(identity); k0=deepcopy(m.occ_kernel)
        threw=try
            occ.chamfer([w],edges,faces,[0.1s]); false
        catch err
            err isa ArgumentError || rethrow(); true
        end
        if threw
            @test m.occ_kernel==k0
            occ.synchronize()
            @test occ.get_mass(3,w)≈s^3 rtol=1e-9
        end
    finally
        A.finalize()
    end
end

@testset "Rim fillets keep one seam edge with its pcurve" begin
    # The lateral face uses its seam twice; both uses must move to one
    # truncated edge. A second copy without a pcurve made get_mass throw
    # (KeyError) after any cylinder, hole or sphere-zone rim fillet.
    # Gmsh 4.15.2: 5 / 7 curves, volumes 0.778957433419712 and
    # 0.772516703441976; the hole rim 17 curves, 0.8736244541086609.
    for (rims,ncurves,volume) in (([1],5,0.778957433419712),
                                  ([3],5,0.778957433419712),
                                  ([1,3],7,0.772516703441976))
        A.initialize(); occ=A.model.occ
        try
            A.option("General.Terminal",0)
            v=occ.add_cylinder(0,0,0,0,0,1,0.5); occ.synchronize()
            r=occ.fillet([v],rims,[0.1]); occ.synchronize()
            @test length(occ.get_entities(1))==ncurves
            @test occ.get_mass(3,r[1][2])≈volume rtol=1e-12
        finally
            A.finalize()
        end
    end
    A.initialize(); occ=A.model.occ
    try
        A.option("General.Terminal",0)
        b=occ.add_box(0,0,0,1,1,1); c=occ.add_cylinder(0.5,0.5,-0.1,0,0,1.2,0.2)
        out,_=occ.cut([(3,b)],[(3,c)]); occ.synchronize(); v=out[1][2]
        rim=[t for (d,t) in occ.get_entities_in_bounding_box(
                 0.29,0.29,0.99,0.71,0.71,1.01;dim=1)]
        r=occ.fillet([v],rim,[0.05]); occ.synchronize()
        @test [length(occ.get_entities(d)) for d in 0:3]==[11,17,8,1]
        @test occ.get_mass(3,r[1][2])≈0.8736244541086609 rtol=1e-10
    finally
        A.finalize()
    end
end

@testset "Concave straight edges are refused, not filleted as convex" begin
    # The inner edge of an extruded L is concave: Gmsh 4.15.2 adds material
    # (3 + r²(1-π/4) = 3.002146). The convexity probe on the bisector of
    # the outward normals passed for every edge, so this was cut like a
    # convex edge (2.996441). Concave fillets are documented unsupported.
    A.initialize(); occ=A.model.occ
    try
        A.option("General.Terminal",0)
        pts=[occ.add_point(p...,0) for p in [(0,0),(2,0),(2,1),(1,1),(1,2),(0,2)]]
        ls=[occ.add_line(pts[i],pts[mod1(i+1,6)]) for i in 1:6]
        s=occ.add_plane_surface([occ.add_curve_loop(ls)])
        ex=occ.extrude([(2,s)],0,0,1); occ.synchronize()
        v=only(t for (d,t) in ex if d==3)
        inner=[t for (d,t) in occ.get_entities_in_bounding_box(
                   0.99,0.99,-0.01,1.01,1.01,1.01;dim=1)]
        outer=[t for (d,t) in occ.get_entities_in_bounding_box(
                   1.99,-0.01,-0.01,2.01,0.01,1.01;dim=1)]
        m=A.CURRENT[]; k0=deepcopy(m.occ_kernel)
        @test occursin("concave",_errtext(()->occ.fillet([v],inner,[0.1])))
        @test m.occ_kernel==k0
        # the convex edge at (2,0) still fillets: 3 - r²(1-π/4)
        r=occ.fillet([v],outer,[0.1]); occ.synchronize()
        @test occ.get_mass(3,r[1][2])≈3-0.01*(1-π/4) rtol=1e-12
    finally
        A.finalize()
    end
end

@testset "A straight-edge fillet keeps the holes of the faces it rebuilds" begin
    # Filleting a top edge of a box drilled through rebuilds the top face:
    # it must keep its hole (Gmsh 4.15.2: area 0.9-0.04π, volume
    # 1-0.04π-r²(1-π/4)). Only the first wire was rebuilt: area 0.9.
    A.initialize(); occ=A.model.occ
    try
        A.option("General.Terminal",0)
        b=occ.add_box(0,0,0,1,1,1); c=occ.add_cylinder(0.5,0.5,-0.1,0,0,1.2,0.2)
        out,_=occ.cut([(3,b)],[(3,c)]); occ.synchronize(); v=out[1][2]
        e=[t for (d,t) in occ.get_entities_in_bounding_box(
               -0.01,-0.01,0.99,1.01,0.01,1.01;dim=1)]
        r=occ.fillet([v],e,[0.1]); occ.synchronize()
        top=only(t for (d,t) in occ.get_entities_in_bounding_box(
                     -0.01,-0.01,0.99,1.01,1.01,1.01;dim=2))
        @test length(occ.get_curve_loops(top)[1])==2
        @test occ.get_mass(2,top)≈0.9-0.04π rtol=1e-13
        @test occ.get_mass(3,r[1][2])≈1-0.04π-0.01*(1-π/4) rtol=1e-12
    finally
        A.finalize()
    end
end

@testset "A curve listed twice is filleted or chamfered once" begin
    # Gmsh 4.15.2 ignores repeated curves. A repeat added a second blend
    # face (chamfer [a,a]: 1.01, larger than the box) or failed inside the
    # corner planner (fillet [a,a,b]).
    for (op,tags,volume,counts) in (
            (:chamfer,[1,1],0.995,[10,15,7,1]),
            (:chamfer,[1,1,4],0.9903333333333333,[11,17,8,1]),
            (:fillet,[1,1],1-0.01*(1-π/4),[10,15,7,1]),
            (:fillet,[1,1,4],0.9958038336078203,[11,17,8,1]))
        A.initialize(); occ=A.model.occ
        try
            A.option("General.Terminal",0)
            v=occ.add_box(0,0,0,1,1,1); occ.synchronize()
            r=op===:fillet ? occ.fillet([v],tags,[0.1]) :
                occ.chamfer([v],tags,0.1,0.1)
            occ.synchronize()
            @test occ.get_mass(3,r[1][2])≈volume rtol=1e-10
            @test [length(occ.get_entities(d)) for d in 0:3]==counts
        finally
            A.finalize()
        end
    end
end

@testset "Fillet several volumes at once, numbered as Gmsh numbers them" begin
    # Gmsh 4.15.2 fillets the compound of every listed volume: each edge
    # goes to the volume that owns it, all inputs are released first, the
    # blended solids come back first (in the order of their first edge),
    # then the untouched ones in the order listed; an edge of no listed
    # volume is ignored (OCC adds nothing for it). Every curve had to be
    # an edge of every volume, so two boxes with one edge each were
    # refused. Expected tags, centres and masses are Gmsh's.
    occ=A.model.occ
    f1=1-0.01*(1-π/4)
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
    # (box count, volumes, edges as (box, :x/:z)) => (x centre, mass) of
    # (3,1), (3,2), ...
    for (n,vols,edges,want) in (
            (2,[1,2],[(0,:x),(1,:x)],[(0.5,f1),(3.5,f1)]),
            (2,[1,2],[(0,:x)],[(0.5,f1),(3.5,1.0)]),
            (2,[1,2],[(1,:x)],[(3.5,f1),(0.5,1.0)]),
            (2,[2,1],[(0,:x)],[(0.5,f1),(3.5,1.0)]),
            (2,[2,1],[(0,:x),(1,:x)],[(0.5,f1),(3.5,f1)]),
            (2,[1,2],[(1,:x),(0,:x)],[(3.5,f1),(0.5,f1)]),
            (2,[1,2],[(0,:x),(0,:z),(1,:z)],[(0.5,1-0.02*(1-π/4)),(3.5,f1)]),
            (3,[1,2,3],[(1,:x)],[(3.5,f1),(0.5,1.0),(6.5,1.0)]),
            (3,[3,2,1],[(1,:x)],[(3.5,f1),(6.5,1.0),(0.5,1.0)]),
            (3,[1,2,3],[(2,:x),(0,:x)],[(6.5,f1),(0.5,f1),(3.5,1.0)]),
            (3,[2,3,1],[(0,:z),(2,:x)],[(0.5,f1),(6.5,f1),(3.5,1.0)]))
        boxes(n)
        try
            es=[k==:x ? xedge(b) : zedge(b) for (b,k) in edges]
            r=occ.fillet(vols,es,[0.1]); occ.synchronize()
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
    # Full numbering of fillet([v1,v2],[edge of v2]) against Gmsh: the
    # blended box takes the first tags, the untouched one follows in its
    # own explorer order.
    boxes(2)
    try
        r=occ.fillet([1,2],[xedge(1)],[0.1]); occ.synchronize()
        @test r==[(3,1),(3,2)]
        @test [length(occ.get_entities(d)) for d in 0:3]==[18,27,13,2]
        bnd(d,t)=Int.(collect(A.model.get_adjacencies(d,t)[2]))
        @test bnd(2,1)==[1,2,4,5,3]
        @test bnd(2,3)==[2,9,10,7]
        @test bnd(2,7)==[6,10,14,15,12]
        @test bnd(2,8)==[16,19,18,17]
        @test bnd(2,13)==[17,25,21,27]
        @test bnd(1,16)==[12,11]
        @test bnd(1,27)==[13,17]
        @test collect(occ.get_bounding_box(0,11))[1:3]≈[0,0,1] atol=1e-12
        @test collect(occ.get_bounding_box(0,18))[1:3]≈[1,1,0] atol=1e-12
        @test collect(occ.get_bounding_box(0,1))[1:3]≈[3,0,0.1] atol=1e-12
    finally
        A.finalize()
    end
    # Other entities keep their tags; an edge of an unlisted volume is
    # ignored (Gmsh: v2 stays (3,2), the result is (3,3)).
    boxes(2)
    try
        r=occ.fillet([1],[xedge(0),xedge(1)],[0.1]); occ.synchronize()
        @test r==[(3,3)]
        @test occ.get_mass(3,2)≈1.0 rtol=1e-14
        @test occ.get_mass(3,3)≈f1 rtol=1e-12
        @test [length(occ.get_entities(d)) for d in 0:3]==[18,27,13,2]
    finally
        A.finalize()
    end
    # No edge of a listed volume, a volume listed twice: refused and the
    # model left as it was (Gmsh errors too).
    boxes(2)
    try
        m=A.CURRENT[]; k0=deepcopy(m.occ_kernel)
        @test occursin("not an edge shared",_errtext(()->occ.fillet([1],[xedge(1)],[0.1])))
        @test occursin("listed twice",_errtext(()->occ.fillet([1,1],[xedge(0)],[0.1])))
        @test m.occ_kernel==k0
    finally
        A.finalize()
    end
end

@testset "The equator of a hemisphere fillets past its pole" begin
    # The strip-overrun check sampled every other boundary curve of the
    # sphere face and refused its pole's degenerate curve ("fillet strip
    # sampling needs line or circle boundary edges (got degenerate)"); the
    # pole is a point of the face's boundary and is checked as one. Gmsh
    # 4.15.2: [(3,1)] with entities [3,5,3,1]; radius 0.5 or more fails
    # there (the tube centre reaches the axis) and is refused here. Volumes
    # are the exact ones (Pappus on the meridian; Gmsh 2.078829720859517 and
    # 1.889004074059049, 1.6e-7 and 3.8e-7 off).
    occ=A.model.occ
    for (r,vol) in ((0.1,2.0788300620159791),(0.3,1.8890047898598308),(0.5,0.0))
        A.initialize(); A.option("General.Terminal",0)
        try
            v=occ.add_sphere(0,0,0,1;angle1=0); occ.synchronize()
            eq=[t for (d,t) in occ.get_entities(1)
                if (b=occ.get_bounding_box(1,t); b[6]-b[3]<1e-6 && b[4]-b[1]>1.9)]
            @test length(eq)==1
            if vol>0
                out=occ.fillet([v],eq,[r]); occ.synchronize()
                @test out==[(3,1)]
                @test occ.get_mass(3,1)≈vol rtol=1e-12
                @test [length(occ.get_entities(d)) for d in 0:3]==[3,5,3,1]
            else
                @test occursin("axis",_errtext(()->occ.fillet([v],eq,[r])))
            end
        finally
            A.finalize()
        end
    end
end

@testset "Swept loft-rim fillets leave no gap between faces" begin
    # Each tangent curve of a swept fillet is a periodic cubic through the
    # station points; its trace on the kept face was a pchip through the
    # station uv values, 2.4e-3 off the curve on the planar caps of the t19
    # loft (1e-4 on the lateral), and the seam arcs' linear v ran up to
    # 3e-3 along them. The traces now use the curve's own knots (exact on a
    # plane), the station count doubles until the lateral trace is within
    # 1e-7 of the rim, and the seam pcurves follow the arcs' rational
    # parameter.
    occ=A.model.occ
    A.initialize(); A.option("General.Terminal",0)
    try
        c1=occ.add_circle(0,0,0,0.5); l1=occ.add_curve_loop([c1])
        c2=occ.add_circle(0.1,0.05,1,0.1); l2=occ.add_curve_loop([c2])
        c3=occ.add_circle(-0.1,-0.1,2,0.3); l3=occ.add_curve_loop([c3])
        occ.add_thru_sections([l1,l2,l3]); occ.synchronize()
        m0=occ.get_mass(3,1)
        f=A.model.get_boundary([(3,1)],true,false,false)
        e=sort!(unique!(abs.([t for (d,t) in A.model.get_boundary(f,false,false,false)])))
        occ.fillet([1],e,fill(0.1,length(e))); occ.synchronize()
        k=A.CURRENT[].occ_kernel
        worst=0.0; nchecked=0
        for ((d,ft),fid) in k.bindings
            d==2 || continue
            fg=k.shapes[fid].geometry.geometry
            hasproperty(fg,:pcurves) || continue
            for wid in k.shapes[fid].children, (u,_) in k.shapes[wid].geometry.uses
                g=k.shapes[u].geometry.geometry
                get(g,:occ,nothing)===:degenerate && continue
                ent=get(fg.pcurves,k.shape_tags[u][2],nothing)
                ent===nothing && continue
                for pc in (ent.fwd,ent.rev)
                    pc===nothing && continue
                    for i in 0:200
                        t=g.t0+(g.t1-g.t0)*i/200
                        uv=M._occ_pcurve_d0(pc,t)
                        P=M._occ_surface_point(fg,uv[1],uv[2])
                        C=get(g,:occ,nothing)===:circle ? M._occ_circle_point(g,t) :
                            M._occ_fillet_edge_point(g,t)
                        worst=max(worst,M._occ_modulus(M._occ3_sub(P,C)))
                    end
                    nchecked+=1
                end
            end
        end
        @test nchecked>=10
        @test worst<2e-7
        @test 0.28<occ.get_mass(3,1)<m0
        A.mesh.generate(2)
        @test !isempty(A.mesh.get_nodes()[1])
    finally
        A.finalize()
    end
end

@testset "Blends renumber the solid's wires and shells as Gmsh does" begin
    # `_multiBind` rebinds the result's shells and wires too (face by face):
    # after a box fillet Gmsh's next curve loop is 8 and its next surface
    # loop 2, each face's curve loop has the face's tag; wires and shells
    # kept their old tags here (next curve loop 12).
    occ=A.model.occ
    function nexttags()
        f=first(t for (_,t) in occ.get_entities(2))
        p=[occ.add_point(50+x,50+y,0) for (x,y) in ((0,0),(1,0),(0,1))]
        l=[occ.add_line(p[i],p[mod1(i+1,3)]) for i in 1:3]
        return occ.add_curve_loop(l),occ.add_surface_loop([f])
    end
    for (label,nb,vols,edges,op,nc,ns) in (("fillet",1,[1],[1],:fillet,8,2),
            ("chamfer",1,[1],[1],:chamfer,8,2),
            ("two-box fillet",2,[1,2],[1,13],:fillet,15,3),
            ("two-box fillet of one",2,[1,2],[13],:fillet,14,3))
        A.initialize(); A.option("General.Terminal",0)
        try
            for i in 0:nb-1
                occ.add_box(3i,0,0,1,1,1)
            end
            occ.synchronize()
            r=op===:fillet ? occ.fillet(vols,edges,[0.1]) :
                occ.chamfer(vols,edges,[A.model.get_adjacencies(1,e)[1][1] for e in edges],[0.1])
            occ.synchronize()
            for (_,v) in r
                @test occ.get_surface_loops(v)[1]==[v]
            end
            for (_,f) in occ.get_entities(2)
                @test occ.get_curve_loops(f)[1]==[f]
            end
            @test nexttags()==(nc,ns)
        finally
            A.finalize()
        end
    end
end
