# OCC Boolean fragments with curve and point operands —
# `BooleanFragments{ Volume{..}; Surface{..}; }{ Curve{..}; Point{..}; }`
# and `gmsh.model.occ.fragment` with (1,·)/(0,·) dim-tags, the way ASCENT
# embeds its port probe lines.
#
# The volumes and surfaces fragment first, through the dimension-2/3 paths of
# `_model_occ_boolean`. The curves and points then go into that result in a
# scratch model, as OpenCASCADE's General Fuse puts them:
#   - a point on a vertex is that vertex, on an edge it splits the edge, on a
#     face it becomes an internal vertex of the face, inside a solid an
#     internal vertex of the solid;
#   - a curve splits where it crosses an edge, another curve or a face, and
#     each piece lies in a face (an internal edge, or two faces when it runs
#     from boundary to boundary and separates them), inside a solid (an
#     internal edge of the solid) or nowhere (a free edge).
# The curves lying in a face divide it as any network does (`_ld_divide_face!`).
# Curves that run along each other or along an edge share the edge. The other
# operations, and fragments of curves and points alone, select their result
# from the pieces (`ModelOCCBooleanSelect.jl`). As in every Boolean the shapes
# are made first and get their tags at the end (`_occ_finish_boolean!`).

# One curve operand: its pieces in parameter order and its disposition
# (:kept, :rebind = replaced 1:1 at its tag, :split).
mutable struct _LDCurve
    tag::Int
    pieces::Vector{Int}
    status::Symbol
end

function _model_occ_boolean_lowdim(m::GeoModel,op::Symbol,odt,tdt,caller;
                                   msg_out::Union{Nothing,AbstractVector{String}}=nothing)
    # what OpenCASCADE allows: a union of operands of one dimension, a
    # difference by tools of the objects' dimension or above
    dims(e)=extrema(first,e;init=(typemax(Int),-1))
    op===:union && !(length(unique(first.(vcat(odt,tdt))))==1) &&
        throw(ErrorException("Union failed - BOPAlgo_AlertBOPNotAllowed"))
    op===:difference && !isempty(tdt) && dims(odt)[2]>dims(tdt)[1] &&
        throw(ErrorException("Difference failed - BOPAlgo_AlertBOPNotAllowed"))
    in_dt=Tuple{Int,Int}[(Int(d),Int(t)) for (d,t) in Iterators.flatten((odt,tdt))]
    upper=filter(e->e[1]>=2,in_dt);lower=filter(e->e[1]<2,in_dt)
    select=op!==:fragments || isempty(upper)
    if select || length(upper)==1
        return _model_occ_lowdim_embed!(m,upper,lower,in_dt,
            Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}(e=>[e] for e in upper),String(caller);
            selection=select ? (;op,nobj=length(odt)) : nothing)
    end
    # The solids and faces cut each other first, and the curves then go into
    # what they became. `m` has a kernel of its own for that.
    out,maps=_model_occ_boolean(m,:fragments,upper[1:1],upper[2:end],-1,true,true,caller;msg_out)
    plan=_model_occ_lowdim_embed!(m,out,lower,in_dt,
        Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}(zip(upper,maps)),String(caller))
    kernel=m.occ_kernel
    return merge(plan,(shapes=merge(kernel.shapes,plan.shapes),
                       explorer=merge(kernel.explorer,plan.explorer)))
end

# ── scratch-model geometry ──────────────────────────────────────────────────

_ld_dist(a::NTuple{3,Float64},b::NTuple{3,Float64})=sqrt(_sqdist(a,b))

function _ld_curve_range(sm::GeoModel,c::Int)
    g=get(sm.curve_geometry,c,nothing)
    (g!==nothing && hasproperty(g,:t0)) && return Float64(g.t0),Float64(g.t1)
    a,b=sm.curves[c]
    return 0.0,_ld_dist(sm.points[a],sm.points[b])
end

_ld_curve_point(sm::GeoModel,c::Int,t::Float64,caller)=
    _model_curve_point(sm,c,t,caller)

# Parameter on curve `c` of its closest point to `q`, and the distance.
function _ld_curve_param(sm::GeoModel,c::Int,q::NTuple{3,Float64},caller)
    g=_occ_geometry_checked(sm,c,caller)
    g===nothing && throw(ErrorException(
        "$caller: Curve[$c] carries no OpenCASCADE geometry"))
    proj=g.occ===:degenerate ? nothing : _occ_curve_project(sm,g,c,q,caller)
    t,pt=proj===nothing ? _occ_curve_closest(sm,g,c,q,caller) : proj
    return Float64(t),_ld_dist(q,pt)
end

# Axis-aligned box of curve `c`, padded: exact for a line, a circle or an
# ellipse arc, the control hull of a B-spline record with positive weights;
# any other curve takes the box of its samples widened by the longest chord
# between two of them (a smooth arc between neighbouring samples stays
# within half its length of one of them). A sampled box missed the extreme
# of an ellipse turned off its axes, and with it the crossings there.
function _ld_curve_box(sm::GeoModel,c::Int,pad::Float64,caller)
    rec=get(sm.curve_geometry,c,nothing)
    b=nothing
    if rec!==nothing && hasproperty(rec,:occ)
        if rec.occ===:line
            b=_model_occ_box_points((_occ_line_point(rec,rec.t0),
                                     _occ_line_point(rec,rec.t1)))
        elseif rec.occ===:circle
            b=_occ_circle_bounding_box(rec)
        elseif rec.occ===:ellipse
            b=_occ_ellipse_bounding_box(rec)
        elseif rec.occ===:degenerate
            b=_model_occ_box_point(sm.points[first(sm.curves[c])])
        elseif rec.occ===:copied_curve && hasproperty(rec,:curve) &&
                rec.curve isa _ModelOCCNURBSCurve &&
                all(>(0.0),rec.curve.curve.weights)
            b=_model_occ_box_points(rec.curve.curve.controls)
        end
    end
    if b===nothing
        t0,t1=_ld_curve_range(sm,c)
        n=64
        lo=[Inf,Inf,Inf];hi=[-Inf,-Inf,-Inf]
        prev=_ld_curve_point(sm,c,t0,caller);reach=0.0
        for i in 0:n
            p=i==0 ? prev : _ld_curve_point(sm,c,t0+(t1-t0)*i/n,caller)
            reach=max(reach,_ld_dist(p,prev));prev=p
            for k in 1:3
                lo[k]=min(lo[k],p[k]);hi[k]=max(hi[k],p[k])
            end
        end
        b=(lo[1]-reach,lo[2]-reach,lo[3]-reach,
           hi[1]+reach,hi[2]+reach,hi[3]+reach)
    end
    return (b[1]-pad,b[2]-pad,b[3]-pad,b[4]+pad,b[5]+pad,b[6]+pad)
end

_ld_box_overlap(a,b)=a[1]<=b[4] && b[1]<=a[4] && a[2]<=b[5] && b[2]<=a[5] &&
                     a[3]<=b[6] && b[3]<=a[6]
_ld_in_box(b,q)=b[1]<=q[1]<=b[4] && b[2]<=q[2]<=b[5] && b[3]<=q[3]<=b[6]

# Surfaces the hit and piercing tests evaluate: an analytic record through
# its own inversion, a tensor patch (a B-spline or Bezier surface, a quadric
# converted to NURBS, a BREP surface of revolution or extrusion) through
# the patch projection. Every OCC face producer makes one of the two.
_ld_analytic(g)=g!==nothing && hasproperty(g,:occ) &&
    !_model_nurbs_surface(g) && g.occ in (:plane,:cylinder,:sphere,:cone,:torus)
_ld_evaluable(g)=_ld_analytic(g) || _model_nurbs_surface(g)

# Box of host face `f` from its kernel shape, padded: exact for analytic
# faces (a plane, cylinder or cone face reaches its extrema on its
# boundary), the control hull of a tensor patch, the natural domain of a
# face without wires.
function _ld_face_box(kernel,kid::UInt64,pad::Float64)
    b=_model_occ_surface_enclosure(()->_model_occ_shape_bbox(kernel,kid),
        kernel.shapes[kid].geometry.geometry)
    return (b[1]-pad,b[2]-pad,b[3]-pad,b[4]+pad,b[5]+pad,b[6]+pad)
end

# Parameter of the foot of `q` on the surface of record `g`, and the foot.
function _ld_surface_foot(g,q::NTuple{3,Float64},lc::Float64)
    if _model_nurbs_surface(g)
        u,v,p=_model_nurbs_surface_project(g,q)
        return Float64(u),Float64(v),p
    end
    u,v=_occ_surface_hit_uv(g,q,lc)
    return u,v,_occ_surface_point(g,u,v)
end

# The Boolean engine's view of face `f` — its wires with the pcurve of
# each edge use, as `_brep_extract` builds a solid's faces — for the uv
# containment test of a trimmed tensor patch.
function _ld_engine_face(sm::GeoModel,f::Int,caller)
    sg=sm.surface_geometry[f]
    edges=NamedTuple[];emap=Dict{Int,Int}()
    wires=Vector{Tuple{Int,Int,NamedTuple}}[]
    for l in sm.surfaces[f]
        wire=Tuple{Int,Int,NamedTuple}[]
        for sc in sm.loops[l]
            ctag=abs(sc);sgn=sc>0 ? 1 : -1
            eidx=get!(emap,ctag) do
                curve,t0,t1=_brep_edge_curve(sm,ctag)
                push!(edges,(curve=curve,t0=t0,t1=t1));length(edges)
            end
            ent=_brep_occ_face_pc(sm,sg,ctag,f,caller)
            pc=(sgn<0 && ent.rev!==nothing) ? ent.rev : ent.fwd
            pc===nothing && throw(ArgumentError(
                "$caller: Surface[$f] lacks a pcurve for Curve[$ctag]"))
            push!(wire,(eidx,sgn,pc))
        end
        push!(wires,wire)
    end
    return edges,(sg=sg,stag=f,orev=1,wires=wires)
end

# Whether the foot (u,v) of `q` on a face without wires lies in the natural
# domain of its surface (a BREP natural face), within the tolerance in
# space. Without stored bounds the face spans its whole surface, as
# OpenCASCADE's classifier takes a face without wires.
function _ld_natural_inside(g,u::Float64,v::Float64,q::NTuple{3,Float64},
                            tol::Float64)
    hasproperty(g,:natural_bounds) || return true
    lo,hi=g.natural_bounds
    uc=clamp(u,lo[1],hi[1]);vc=clamp(v,lo[2],hi[2])
    (uc==u && vc==v) && return true
    return _ld_dist(_occ_surface_point(g,uc,vc),q)<=tol
end

# :in when `q` lies on face `f` inside its trim, :on on its boundary, else
# :off. Faces whose surface has no evaluator are never hit (operands that
# can reach one are refused up front).
function _ld_face_hit(sm::GeoModel,f::Int,q::NTuple{3,Float64},lc::Float64,
                      tol::Float64)
    g=get(sm.surface_geometry,f,nothing)
    _ld_evaluable(g) || return :off
    u,v,p=_ld_surface_foot(g,q,lc)
    _ld_dist(q,p)<=tol || return :off
    loops=sm.surfaces[f]
    for l in loops, sc in sm.loops[l]
        first(_dist_curve_project(sm,abs(sc),q,lc,"_ld_face_hit"))<=tol^2 &&
            return :on
    end
    isempty(loops) && return _ld_natural_inside(g,u,v,q,tol) ? :in : :off
    if _model_nurbs_surface(g)
        # the patch's trimmed domain: even-odd crossings of the face's
        # pcurve wires, the foot wrapped into the wires' period on a closed
        # patch (a converted cylinder)
        edges,face=_ld_engine_face(sm,f,"_ld_face_hit")
        uper=_brep_uperiod(g);vper=_brep_vperiod(g)
        uv=(uper>0 || vper>0) ? _brep_wrap_uv((u,v),
            _brep_face_ubase(edges,face),uper,
            _brep_face_vbase(edges,face),vper) : (u,v)
        return _brep_uv_in_face(edges,face,uv,_BREP_TOL) ? :in : :off
    end
    g.occ===:plane && return _ld_plane_inside(sm,f,q) ? :in : :off
    st=_occ_face_state(sm,f,g,(u,v),_occ_confusion())
    return st===:in ? :in : st===:on ? :on : :off
end

# Point (on the plane of face `f`, off its wires) inside the face: the
# sampled wire polygons projected on the plane's dominant axes.
function _ld_plane_inside(sm::GeoModel,f::Int,q::NTuple{3,Float64})
    loops=sm.surfaces[f]
    n,_=_model_occ_boolean_wire_normal(sm,loops[1])
    k=argmax((abs(n[1]),abs(n[2]),abs(n[3])))
    pr=k==3 ? (1,2) : k==2 ? (1,3) : (2,3)
    for (i,l) in enumerate(loops)
        pts=_model_occ_boolean_wire_pts(sm,l)
        px=Float64[p[pr[1]] for p in pts];py=Float64[p[pr[2]] for p in pts]
        ins=_point_in_polygon(q[pr[1]],q[pr[2]],px,py,collect(1:length(pts)))
        i==1 ? (ins || return false) : (ins && return false)
    end
    return true
end

# Point strictly inside volume `v` (the Boolean engine's ray classifier).
function _ld_in_volume(cache::Dict{Int,Any},sm::GeoModel,v::Int,
                       q::NTuple{3,Float64},caller)
    sv=get!(()->_brep_extract(sm,v,caller),cache,v)
    return _brep_point_in_solid(sv,q,_BREP_TOL,caller)===true
end

# Signed offset of `q` from the surface of face `f` along its normal (plane)
# or the residual vector (other kinds), for crossing detection.
function _ld_face_residual(g,q::NTuple{3,Float64},lc::Float64)
    u,v=_occ_surface_hit_uv(g,q,lc)
    p=_occ_surface_point(g,u,v)
    return (q[1]-p[1],q[2]-p[2],q[3]-p[3])
end

# A vertex at `q`: an existing scratch point within the tolerance, else a
# new one.
function _ld_vertex!(sm::GeoModel,q::NTuple{3,Float64},tol::Float64)
    best=0;bd=Inf
    for (t,p) in sm.points
        d=_ld_dist(p,q)
        (d<=tol && (d<bd || (d==bd && t<best))) && (best=t;bd=d)
    end
    best!=0 && return best
    t=max(maximum(keys(sm.points);init=0),sm.next_tag[1])+1
    sm.next_tag[1]=t
    sm.points[t]=q
    return t
end

# Fresh scratch tags stay above every kernel tag (`next_tag` is seeded with
# the kernel maxima), so a new scratch entity never reads as a bound shape.
function _ld_new_curve_tag(sm::GeoModel)
    t=max(maximum(keys(sm.curves);init=0),sm.next_tag[2])+1
    sm.next_tag[2]=t
    return t
end
function _ld_new_surface_tag(sm::GeoModel)
    t=max(maximum(keys(sm.surfaces);init=0),sm.next_tag[3])+1
    sm.next_tag[3]=t
    return t
end

# Line record through two points.
function _ld_line_record(pa::NTuple{3,Float64},pb::NTuple{3,Float64})
    d=(pb[1]-pa[1],pb[2]-pa[2],pb[3]-pa[3])
    L=sqrt(d[1]^2+d[2]^2+d[3]^2)
    return (occ=:line,origin=pa,dir=(d[1]/L,d[2]/L,d[3]/L),t0=0.0,t1=L)
end

# Split curve `c` at the (parameter, vertex) cuts. Returns the pieces in
# parameter order; `c` itself when there is no cut. Loops, face pcurves and
# embedded lists that used `c` take the pieces.
function _ld_split_curve!(sm::GeoModel,c::Int,cuts::Vector{Tuple{Float64,Int}},
                          rebuild_lines::Bool)
    isempty(cuts) && return Int[c]
    sort!(cuts;by=first)
    a,b=sm.curves[c]
    t0,t1=_ld_curve_range(sm,c)
    verts=Int[a];pars=Float64[t0]
    pole=(g=get(sm.curve_geometry,c,nothing);g!==nothing && get(g,:occ,nothing)===:degenerate)
    for (t,v) in cuts
        v==verts[end] && !pole && continue
        push!(verts,v);push!(pars,t)
    end
    push!(verts,b);push!(pars,t1)
    rec=get(sm.curve_geometry,c,nothing)
    kind=get(sm.curve_types,c,:line)
    pieces=Int[]
    for k in 1:length(verts)-1
        verts[k]==verts[k+1] && a!=b && continue
        nt=_ld_new_curve_tag(sm)
        sm.curves[nt]=(verts[k],verts[k+1])
        haskey(sm.curve_types,c) && (sm.curve_types[nt]=kind)
        if rec!==nothing
            sm.curve_geometry[nt]=(rebuild_lines && rec.occ===:line) ?
                _ld_line_record(sm.points[verts[k]],sm.points[verts[k+1]]) :
                merge(rec,(t0=pars[k],t1=pars[k+1]))
        end
        push!(pieces,nt)
    end
    # The pieces run in parameter order from the edge's own vertex, as
    # OpenCASCADE's pave blocks and Gmsh 4.15.2's numbering of a split
    # free circle or ellipse do (a point at 4.0 on a unit circle makes
    # [0,4] Curve 1 and [4,2pi] Curve 2), and a wire walks them so.
    closed=a==b && length(pieces)>1
    rseq=Int[-pieces[k] for k in length(pieces):-1:1]
    # A wire of the closed edge alone (a disk's, a hole's) starts at the
    # first cut, as the face builder rebuilds it; the pieces of a closed
    # edge sharing its wire with other edges keep that wire connected.
    rot=closed ? vcat(pieces[2:end],pieces[1:1]) : pieces
    rrot=Int[-rot[k] for k in length(rot):-1:1]
    closed && (rrot=vcat(rrot[end:end],rrot[1:end-1]))
    for (l,seq) in sm.loops
        any(x->abs(x)==c,seq) || continue
        alone=length(seq)==1
        out=Int[]
        for x in seq
            if x==c
                append!(out,alone ? rot : pieces)
            elseif x==-c
                append!(out,alone ? rrot : rseq)
            else
                push!(out,x)
            end
        end
        # a wire that started on the reversed edge starts on its first piece
        if seq[1]==-c && length(pieces)>1 && !closed
            k=findfirst(==(-pieces[1]),out)
            out=vcat(out[k:end],out[1:k-1])
        end
        sm.loops[l]=out
    end
    for (s,g) in collect(sm.surface_geometry)
        (hasproperty(g,:pcurves) && haskey(g.pcurves,c)) || continue
        pcs=copy(g.pcurves)
        entry=pcs[c];delete!(pcs,c)
        for p in pieces
            pcs[p]=entry
        end
        sm.surface_geometry[s]=merge(g,(pcurves=pcs,))
    end
    for (key,lst) in sm.embeds
        k=findfirst(==((1,c)),lst)
        k===nothing && continue
        deleteat!(lst,k)
        for p in pieces
            push!(lst,(1,p))
        end
    end
    delete!(sm.curves,c);delete!(sm.curve_geometry,c);delete!(sm.curve_types,c)
    return pieces
end

# Golden-section minimum of the distance from curve `c` at parameter t to
# curve `e`, on [ta,tb].
function _ld_refine_crossing(sm::GeoModel,c::Int,e::Int,ta::Float64,tb::Float64,
                             lc::Float64,caller)
    f(t)=sqrt(first(_dist_curve_project(sm,e,_ld_curve_point(sm,c,t,caller),
                                        lc,caller)))
    gr=(sqrt(5.0)-1)/2
    x1=tb-gr*(tb-ta);x2=ta+gr*(tb-ta)
    f1=f(x1);f2=f(x2)
    for _ in 1:80
        if f1<f2
            tb=x2;x2=x1;f2=f1;x1=tb-gr*(tb-ta);f1=f(x1)
        else
            ta=x1;x1=x2;f1=f2;x2=ta+gr*(tb-ta);f2=f(x2)
        end
        abs(tb-ta)<=1e-15*max(1.0,abs(ta)) && break
    end
    t=(ta+tb)/2
    return t,f(t)
end

# Points on curve `e` where curve `c` crosses or touches it away from the
# ends of both, or where they part after running together: Gmsh splits both
# curves there. The ends of a stretch they share are vertices of one of them,
# which the vertex pass finds on the other.
function _ld_curve_crossings(sm::GeoModel,c::Int,e::Int,lc::Float64,
                             tol::Float64,caller)
    out=NTuple{3,Float64}[]
    # A crossing close to an endpoint need not produce an interior minimum
    # in the sample grid. For straight edges use the two finite segments,
    # checking their common interval before selecting one closest pair.
    segc=_dist_curve_segment(sm,c,caller)
    sege=_dist_curve_segment(sm,e,caller)
    if segc!==nothing && sege!==nothing
        a,b=segc
        u,v=sege
        len=_ld_dist(a,b)
        len>tol || return out
        dir=_occ_mul(_arc_sub(b,a),1/len)
        lo,hi=minmax(_dot3(_arc_sub(u,a),dir),_dot3(_arc_sub(v,a),dir))
        min(hi,len)-max(lo,0.0)>tol && _model_occ_on_line(u,a,dir,tol) &&
            _model_occ_on_line(v,a,dir,tol) && return out
        d2,pc,pe=_dist_seg_seg(a,b,u,v)
        d2<=tol^2 || return out
        # The vertex pass handles endpoint contacts, including T junctions.
        min(_sqdist(pc,a),_sqdist(pc,b),_sqdist(pe,u),_sqdist(pe,v))>tol^2 ||
            return out
        push!(out,pe)
        return out
    end
    # Each curve is sampled against the other: a small loop crossed twice
    # between two samples of a long curve dips twice on its own samples.
    _ld_crossing_scan!(out,sm,c,e,e,lc,tol,caller)
    _ld_crossing_scan!(out,sm,e,c,e,lc,tol,caller)
    return out
end

# Crossings found sampling curve `p` against curve `q`, pushed into `out`
# as points on `e` (one of the two). A sample nearest a crossing is a local
# minimum of the distance to `q`, an end sample included (a crossing in the
# first or last sample interval), and lies within twice the chords next to
# it (the distance changes no faster than the arc length; a curve whose
# parameter speed varies has chords of every length).
function _ld_crossing_scan!(out::Vector{NTuple{3,Float64}},sm::GeoModel,p::Int,
                            q::Int,e::Int,lc::Float64,tol::Float64,caller)
    K=64
    t0,t1=_ld_curve_range(sm,p)
    ts=Float64[t0+(t1-t0)*i/K for i in 0:K]
    xs=NTuple{3,Float64}[_ld_curve_point(sm,p,t,caller) for t in ts]
    dist(x)=sqrt(first(_dist_curve_project(sm,q,x,lc,caller)))
    ds=Float64[dist(x) for x in xs]
    hs=Float64[_ld_dist(xs[i],xs[i+1]) for i in 1:K]
    pa,pb=sm.curves[p];qa,qb=sm.curves[q]
    ends=(sm.points[pa],sm.points[pb],sm.points[qa],sm.points[qb])
    for i in 1:K+1
        lo=max(i-1,1);hi=min(i+1,K+1)
        (ds[i]<=ds[lo] && ds[i]<=ds[hi]) || continue
        max(ds[lo],ds[i],ds[hi])<=tol && continue      # inside a shared stretch
        ds[i]<=2*max(i>1 ? hs[i-1] : 0.0,i<=K ? hs[i] : 0.0)+tol || continue
        t,d=_ld_refine_crossing(sm,p,q,ts[lo],ts[hi],lc,caller)
        d<=tol || continue
        s,_=_ld_curve_param(sm,q,_ld_curve_point(sm,p,t,caller),caller)
        t,s,y=_ld_polish_crossing(sm,p,q,t,s,caller)
        x=_ld_curve_point(sm,p,t,caller)
        _ld_dist(x,y)<=tol || continue
        any(z->_ld_dist(x,z)<=tol || _ld_dist(y,z)<=tol,ends) && continue
        (_ld_end_contact(sm,p,q,t,lc,tol,caller) ||
         _ld_end_contact(sm,q,p,s,lc,tol,caller)) && continue
        # A tangency parts from the other curve quadratically. Curves that
        # stay together on one side of the contact part at the end of the
        # stretch they share.
        δ=(ts[hi]-ts[lo])/4
        together(u)=dist(_ld_curve_point(sm,p,u,caller))<=tol
        sides=Float64[t+σ*δ for σ in (-1,1) if min(t0,t1)<=t+σ*δ<=max(t0,t1)]
        along=map(together,sides)
        all(along) && continue
        if any(along)
            length(sides)==2 || continue
            a,b=t,sides[along[1] ? 2 : 1]
            for _ in 1:60
                c=(a+b)/2
                together(c) ? (a=c) : (b=c)
            end
            x=_ld_curve_point(sm,p,a,caller)
            y=_ld_curve_point(sm,q,first(_ld_curve_param(sm,q,x,caller)),caller)
            any(z->_ld_dist(x,z)<=tol || _ld_dist(y,z)<=tol,ends) && continue
        end
        pe=p==e ? x : y
        any(z->_ld_dist(z,pe)<=tol,out) || push!(out,pe)
    end
    return out
end

# Whether the contact at parameter `u` of curve `r` runs along curve `o` to
# an end of `r` that touches `o`: then it is that end's contact, which the
# vertex pass owns. A tangency stays within the tolerance over a stretch
# (±4.5e-4 on a unit circle): a line tangent to a circle at the circle's
# vertex refined to a contact 1.0e-7 off it and split off a 1e-7 edge.
function _ld_end_contact(sm::GeoModel,r::Int,o::Int,u::Float64,lc::Float64,
                         tol::Float64,caller)
    r0,r1=_ld_curve_range(sm,r)
    near(x)=first(_dist_curve_project(sm,o,x,lc,caller))<=tol^2
    for (te,ve) in ((r0,first(sm.curves[r])),(r1,last(sm.curves[r])))
        near(sm.points[ve]) &&
            near(_ld_curve_point(sm,r,(u+te)/2,caller)) && return true
    end
    return false
end

# Gauss-Newton on c(t)=e(s) from a refined closest pair: where the curves
# meet at an angle it reaches the crossing to rounding (the golden-section
# minimum of the distance sits as far off it as the projection is accurate,
# 4e-8 on a B-spline). Near tangency the normal equations are singular and
# the pair is kept.
function _ld_polish_crossing(sm::GeoModel,c::Int,e::Int,t::Float64,s::Float64,
                             caller)
    gc=get(sm.curve_geometry,c,nothing);ge=get(sm.curve_geometry,e,nothing)
    P=_ld_curve_point(sm,c,t,caller);Q=_ld_curve_point(sm,e,s,caller)
    (gc!==nothing && hasproperty(gc,:occ) && ge!==nothing &&
     hasproperty(ge,:occ)) || return t,s,Q
    c0,c1=_ld_curve_range(sm,c);e0,e1=_ld_curve_range(sm,e)
    best=_ld_dist(P,Q)
    for _ in 1:12
        best==0.0 && break
        a=_occ_curve_first_der(sm,gc,c,t,caller)
        b=_occ_curve_first_der(sm,ge,e,s,caller)
        F=_arc_sub(P,Q)
        aa=_dot3(a,a);bb=_dot3(b,b);ab=_dot3(a,b)
        det=aa*bb-ab*ab
        det>1e-12*aa*bb || break
        ra=-_dot3(a,F);rb=_dot3(b,F)
        tn=clamp(t+(bb*ra+ab*rb)/det,min(c0,c1),max(c0,c1))
        sn=clamp(s+(ab*ra+aa*rb)/det,min(e0,e1),max(e0,e1))
        Pn=_ld_curve_point(sm,c,tn,caller);Qn=_ld_curve_point(sm,e,sn,caller)
        dn=_ld_dist(Pn,Qn)
        dn<best || break
        t,s,P,Q,best=tn,sn,Pn,Qn,dn
    end
    # Where the curves touch, the distance is flat about its minimum, and the
    # pair is as far off the contact as the root of its accuracy: the contact
    # is where the tangents are parallel.
    tangent(g,k,u)=(d=_occ_curve_first_der(sm,g,k,u,caller);_occ_mul(d,1/sqrt(_dot3(d,d))))
    foot(u)=first(_ld_curve_param(sm,e,_ld_curve_point(sm,c,u,caller),caller))
    turn(u)=_arc_cross(tangent(gc,c,u),tangent(ge,e,foot(u)))
    w=turn(t)
    sqrt(_dot3(w,w))<1e-6 || return t,s,Q
    reach=1e-3*abs(c1-c0);lo=max(t-reach,min(c0,c1));hi=min(t+reach,max(c0,c1))
    a=turn(lo);b=turn(hi)
    _dot3(a,b)<0 || return t,s,Q
    for _ in 1:60
        m=(lo+hi)/2
        lo<m<hi || break
        _dot3(turn(m),a)>0 ? (lo=m) : (hi=m)
    end
    t=(lo+hi)/2;s=foot(t)
    return t,s,_ld_curve_point(sm,e,s,caller)
end

# Points where curve `c` pierces the surface of face `f` inside its trim.
function _ld_face_piercings(sm::GeoModel,c::Int,f::Int,lc::Float64,
                            tol::Float64,caller)
    out=NTuple{3,Float64}[]
    g=get(sm.surface_geometry,f,nothing)
    _ld_evaluable(g) || return out
    ca,cb=sm.curves[c]
    if _model_nurbs_surface(g)
        # sign changes of the signed normal offset from the patch along the
        # curve, refined as the Boolean engine pierces edges through
        # tensor faces
        crv,a,b=_brep_edge_curve(sm,c)
        for t in _brep_edge_pierce_tensor(g,crv,min(a,b),max(a,b),_BREP_TOL)
            q=_ld_curve_point(sm,c,t,caller)
            (_ld_dist(q,sm.points[ca])<=tol || _ld_dist(q,sm.points[cb])<=tol) &&
                continue
            _ld_face_hit(sm,f,q,lc,tol)===:in || continue
            any(x->_ld_dist(x,q)<=tol,out) || push!(out,q)
        end
        return out
    end
    t0,t1=_ld_curve_range(sm,c)
    K=64
    ts=Float64[t0+(t1-t0)*i/K for i in 0:K]
    ws=NTuple{3,Float64}[]
    for t in ts
        push!(ws,_ld_face_residual(g,_ld_curve_point(sm,c,t,caller),lc))
    end
    nrm(w)=sqrt(w[1]^2+w[2]^2+w[3]^2)
    all(w->nrm(w)<=tol,ws) && return out          # the curve lies in it
    roots=Float64[]
    for i in 1:K
        wa=ws[i];wb=ws[i+1]
        if nrm(wb)<=tol && 1<i+1<=K
            push!(roots,ts[i+1]);continue
        end
        (nrm(wa)<=tol || nrm(wb)<=tol) && continue
        _dot3(wa,wb)<0 || continue
        ta=ts[i];tb=ts[i+1]
        for _ in 1:100
            tm=(ta+tb)/2
            wm=_ld_face_residual(g,_ld_curve_point(sm,c,tm,caller),lc)
            _dot3(wm,wa)>0 ? (ta=tm) : (tb=tm)
            abs(tb-ta)<=1e-16*max(1.0,abs(ta)) && break
        end
        push!(roots,(ta+tb)/2)
    end
    for t in roots
        q=_ld_curve_point(sm,c,t,caller)
        (_ld_dist(q,sm.points[ca])<=tol || _ld_dist(q,sm.points[cb])<=tol) &&
            continue
        _ld_face_hit(sm,f,q,lc,tol)===:in || continue
        any(x->_ld_dist(x,q)<=tol,out) || push!(out,q)
    end
    return out
end

# lin2d pcurve of a line on a plane face.
function _ld_plane_pcurve(g,rec)
    c=g.center;X=g.X;Y=g.Y
    o=(rec.origin[1]-c[1],rec.origin[2]-c[2],rec.origin[3]-c[3])
    return (fwd=(lin2d=((_dot3(o,X),_dot3(o,Y)),
                        (_dot3(rec.dir,X),_dot3(rec.dir,Y))),),rev=nothing)
end

function _ld_add_pcurves!(sm::GeoModel,f::Int,edges)
    g=get(sm.surface_geometry,f,nothing)
    (g!==nothing && hasproperty(g,:pcurves) && get(g,:occ,:none)===:plane) ||
        return nothing
    pcs=copy(g.pcurves)
    for e in edges
        haskey(pcs,e) && continue
        rec=get(sm.curve_geometry,e,nothing)
        (rec!==nothing && rec.occ===:line) || continue
        pcs[e]=_ld_plane_pcurve(g,rec)
    end
    sm.surface_geometry[f]=merge(g,(pcurves=pcs,))
    return nothing
end

# Let curve `c` take the place of the hosts' edge `e` it runs along end to end.
function _ld_replace_edge!(sm::GeoModel,e::Int,c::Int,caller)
    e0,e1=_ld_curve_range(sm,e);c0,c1=_ld_curve_range(sm,c)
    on_e(x)=first(_ld_curve_param(sm,e,_ld_curve_point(sm,c,c0+x*(c1-c0),caller),caller))
    along=on_e(0.25)<on_e(0.75)
    for (l,seq) in sm.loops
        e in seq || -e in seq || continue
        sm.loops[l]=Int[abs(x)==e ? (along ? sign(x)*c : -sign(x)*c) : x for x in seq]
    end
    for (s,g) in collect(sm.surface_geometry)
        (hasproperty(g,:pcurves) && haskey(g.pcurves,e)) || continue
        crv,_,_=_brep_edge_curve(sm,c)
        pc,neg=_brep_pc_on_surface(g,crv,c0,c1,_BREP_TOL,caller)
        neg && (pc=_ld_turned_pc(pc))
        uper=_brep_uperiod(g);vper=_brep_vperiod(g)
        # on the same turn of a periodic chart as the trace it replaces
        function slot(old)
            old===nothing && return nothing
            a=_brep_pc_eval(old,on_e(0.5));b=_brep_pc_eval(pc,(c0+c1)/2)
            new=uper>0 ? _brep_shift_pc(pc,uper*round((b[1]-a[1])/uper)) : pc
            return vper>0 ? _brep_shift_pc_v(new,vper*round((b[2]-a[2])/vper)) : new
        end
        old=g.pcurves[e];fwd=slot(old.fwd);rev=slot(old.rev)
        pcs=copy(g.pcurves);delete!(pcs,e)
        pcs[c]=_brep_pc_slot(along || rev===nothing ? (fwd=fwd,rev=rev) : (fwd=rev,rev=fwd))
        sm.surface_geometry[s]=merge(g,(pcurves=pcs,))
    end
    for lst in values(sm.embeds)
        replace!(lst,(1,e)=>(1,c))
    end
    delete!(sm.curves,e);delete!(sm.curve_geometry,e);delete!(sm.curve_types,e)
    return nothing
end

# A trace run against its parameter.
function _ld_turned_pc(pc)
    inner,turned=_brep_pc_unneg(pc)
    return turned ? inner : (neg2d=(inner,),)
end

# The internal wires of a face (BOPAlgo_BuilderFace::PerformLoops): connected
# edges, each vertex of the last one followed by the others that end there.
function _ld_internal_wires(sm::GeoModel,edges)
    wires=Vector{Int}[];added=Set{Int}()
    for e in edges
        e in added && continue
        wire=Int[e];push!(added,e)
        for x in wire, v in sm.curves[x], n in edges
            (n in added || !(v in sm.curves[n])) && continue
            push!(added,n);push!(wire,n)
        end
        push!(wires,wire)
    end
    return wires
end

# The edges of a wire as ShapeAnalysis_WireOrder strings them together, which
# Gmsh applies to every wire of a face, internal ones too: the chain grows at
# either end by the edge that comes nearest, and closes when its ends are nearer.
function _ld_wire_order(sm::GeoModel,wire::Vector{Int})
    ends(e)=((a,b)=sm.curves[e];(sm.points[a],sm.points[b]))
    left=copy(wire);chains=Vector{Int}[Int[popfirst!(left)]]
    head,tail=ends(chains[1][1])
    while !isempty(left)
        best=(Inf,3,0)
        for (i,e) in enumerate(left)
            a,b=ends(e)
            at_tail=_sqdist(tail,a)<=_sqdist(tail,b) ? (_sqdist(tail,a),0) : (_sqdist(tail,b),2)
            at_head=_sqdist(head,b)<=_sqdist(head,a) ? (_sqdist(head,b),1) : (_sqdist(head,a),3)
            d,kind=abs(at_tail[1]-at_head[1])<1e-14 ? (at_tail[1],min(at_tail[2],at_head[2])) :
                min(at_tail,at_head)
            (abs(d-best[1])<1e-14 ? kind<best[2] : d<best[1]) && (best=(d,kind,i))
            best[1]<1e-14 && best[2]==0 && break
        end
        d,kind,i=best
        e=left[i];deleteat!(left,i);a,b=ends(e)
        if d>0 && d>=_sqdist(head,tail)
            push!(chains,Int[e]);head,tail=a,b
        elseif kind==0
            push!(chains[end],e);tail=b
        elseif kind==2
            push!(chains[end],e);tail=a
        elseif kind==1
            pushfirst!(chains[end],e);head=a
        else
            pushfirst!(chains[end],e);head=b
        end
    end
    return reduce(vcat,chains)
end

# Divide face `f` along the curves `net` lying in it, by the planar map of the
# wires and the curves' traces in the face's chart (`_brep_face_regions`).
# Returns the faces, `[f]` when the curves separate nothing, and the curves
# that bound none of them. The faces come in the order in which OpenCASCADE's
# face builder finds them, their wires start where it starts them, and
# `stored` tells how it lists the edges of each (`_brep_path_order`). `listing`
# are the curves of the wires as the explorer meets them, `end_first` those of
# them that list their end vertex first.
function _ld_divide_face!(sm::GeoModel,f::Int,net::Vector{Int},stored::Dict{Int,Bool},
                          listing::Vector{Int},end_first::Set{Int},caller)
    if isempty(sm.surfaces[f])
        length(net)<length(unique!([x for c in net for x in sm.curves[c]])) ||
            throw(ArgumentError("$caller: a closed curve on Surface[$f], which " *
                "has no wires, is not supported"))
        return Int[f],net
    end
    # an open network that meets the boundary in one point at most divides nothing
    rep=_occ_sheet_rep(sm,f,caller);face=rep.faces[1];sg=face.sg;tol=_BREP_TOL
    uper=_brep_uperiod(sg);vper=_brep_vperiod(sg)
    lift(uv,near)=(uper>0 ? uv[1]+uper*round((near[1]-uv[1])/uper) : uv[1],
                   vper>0 ? uv[2]+vper*round((near[2]-uv[2])/vper) : uv[2])
    traces=map(net) do c
        crv,t0,t1=_brep_edge_curve(sm,c)
        pc,neg=_brep_pc_on_surface(sg,crv,t0,t1,tol,caller)
        sa,sb=neg ? (-t1,-t0) : (t0,t1)
        x,y=sm.curves[c]
        neg && ((x,y)=(y,x))
        (;c,crv,t0,t1,pc,neg,sa,sb,x,y)
    end
    # a pole is an edge of the chart: a curve that runs into it cuts it there
    cuts=Dict{Int,Vector{Tuple{Float64,Int}}}()
    for w in face.wires,(ei,_,pc) in w
        e=rep.edges[ei]
        e.curve.kind===:degenerate || continue
        lo,hi=minmax(e.t0,e.t1)
        for tr in traces,(s,x) in ((tr.sa,tr.x),(tr.sb,tr.y))
            x==rep.ptags[e.v1] || continue
            t=_brep_pc_param(pc,lift(_brep_pc_eval(tr.pc,s),_brep_pc_eval(pc,(lo+hi)/2)),lo,hi,10tol)
            t===nothing || t<=lo+tol || t>=hi-tol ||
                push!(get!(Vector{Tuple{Float64,Int}},cuts,rep.ctags[ei]),(t,x))
        end
    end
    if !isempty(cuts)
        for (c,at) in cuts
            _ld_split_curve!(sm,c,at,false)
        end
        rep=_occ_sheet_rep(sm,f,caller);face=rep.faces[1];sg=face.sg
    end
    corners=Dict{Int,Vector{NTuple{2,Float64}}}()
    for w in face.wires,(ei,_,pc) in w
        e=rep.edges[ei]
        for (v,t) in ((e.v1,e.t0),(e.v2,e.t1))
            push!(get!(Vector{NTuple{2,Float64}},corners,rep.ptags[v]),_brep_pc_eval(pc,t))
        end
    end
    # the vertex `x` in the chart, next to the end `uv` of a trace
    function place(x,uv)
        spots=get(()->NTuple{2,Float64}[_brep_surface_uv(sg,sm.points[x])],corners,x)
        return argmin(q->hypot(q[1]-uv[1],q[2]-uv[2]),(lift(p,uv) for p in spots))
    end
    extras=NamedTuple[(pc=tr.pc,t0=tr.sa,t1=tr.sb,key=(:e,tr.c,tr.t0,tr.t1),crv=tr.crv,
        neg=tr.neg,esec=true,fix0=place(tr.x,_brep_pc_eval(tr.pc,tr.sa)),
        fix1=place(tr.y,_brep_pc_eval(tr.pc,tr.sb))) for tr in traces]
    joined=NamedTuple[]
    regions,arcs,cycles=_brep_face_regions(rep,face,1,Dict{Int,Vector{Float64}}(),
        NamedTuple[],extras,tol,caller;joined)
    length(regions)<=1 && isempty(joined) && return Int[f],net
    order=_brep_path_order(rep,face,regions,arcs,cycles,tol;sheet=true,every=true,
        listing=vcat(listing,net),joined,end_first)
    starts=Dict{Int,Tuple{Any,Bool,Bool}}()
    order===nothing || ((regions,starts)=order)
    # the new wires run like the face's own
    own=sum(_brep_pc_arc_area(pc,s>0 ? rep.edges[e].t0 : rep.edges[e].t1,
                s>0 ? rep.edges[e].t1 : rep.edges[e].t0) for (e,s,pc) in face.wires[1])
    traced=argmax(abs,(_brep_cycle_area(arcs,cycles[r[1]]) for r in regions))
    flip=(own>0)!=(traced>0)
    faces=Int[];bounds=Set{Int}()
    for region in regions
        loops=Int[];slots=Dict{Int,NamedTuple}()
        for cy in region
            walk=[(i,fwd⊻flip) for (i,fwd) in cycles[cy]]
            flip && reverse!(walk)
            key,fwd,plain=get(starts,cy,(nothing,true,false))
            q=findfirst(((i,d),)->arcs[i].key==key && d==fwd,walk)
            q===nothing || circshift!(walk,1-q)
            seq=map(walk) do (i,fwd)
                ar=arcs[i];c=ar.key[2];along=fwd⊻ar.neg
                push!(bounds,c)
                pc=_brep_stored_pc(sm,c,ar.neg ? _ld_turned_pc(ar.pc) : ar.pc)
                e=get(slots,c,(fwd=nothing,rev=nothing))
                slots[c]=along ? merge(e,(fwd=pc,)) : merge(e,(rev=pc,))
                along ? c : -c
            end
            lt=_alloc_curve_loop_tag(sm,0,caller)
            sm.loops[lt]=seq;push!(loops,lt)
            stored[lt]=plain
        end
        if length(regions)==1
            sm.surfaces[f]=loops
            return Int[f],filter(c->!(c in bounds),net)
        end
        ft=_ld_new_surface_tag(sm)
        sm.surfaces[ft]=loops
        haskey(sm.surface_types,f) && (sm.surface_types[ft]=sm.surface_types[f])
        g=get(sm.surface_geometry,f,nothing)
        if g!==nothing
            hasproperty(g,:pcurves) && (g=merge(g,(pcurves=_brep_pc_slots(slots),)))
            hasproperty(g,:patch) && (g=merge(g,(trimmed=true,)))
            hasproperty(g,:uvb) && (g=merge(g,(uvb=_occ_face_uv_bounds(sm,g),)))
            sm.surface_geometry[ft]=g
            for lt in loops, x in sm.loops[lt]
                get(sm.curve_types,abs(x),:line)===:degenerate &&
                    _occ_bind_degenerate!(sm,abs(x),g)
            end
        end
        push!(faces,ft)
    end
    # the shells and solids that hold `f` take its pieces with its orientation
    for (sl,seq) in sm.surface_loops
        k=findfirst(x->abs(x)==f,seq)
        k===nothing || (sm.surface_loops[sl]=vcat(seq[1:k-1],sign(seq[k]).*faces,seq[k+1:end]))
    end
    for lst in values(sm.embeds)
        k=findfirst(==((2,f)),lst)
        k===nothing || (deleteat!(lst,k);append!(lst,((2,x) for x in faces)))
    end
    delete!(sm.surfaces,f);delete!(sm.surface_geometry,f);delete!(sm.surface_types,f)
    return faces,filter(c->!(c in bounds),net)
end

function _ld_matmap!(sm::GeoModel,kernel,matmap,seen,d::Int,id::UInt64,caller)
    _model_occ_dist_materialize!(sm,kernel,d,id,seen,caller)
    _model_occ_boolean_matmap!(matmap,kernel,id,caller)
    return nothing
end

# ── the embedding ───────────────────────────────────────────────────────────

function _model_occ_lowdim_embed!(m::GeoModel,hosts::Vector{Tuple{Int,Int}},
                                  lo::Vector{Tuple{Int,Int}},
                                  in_dt::Vector{Tuple{Int,Int}},
                                  maps_hi::Dict{Tuple{Int,Int},
                                                Vector{Tuple{Int,Int}}},
                                  caller::String;selection=nothing)
    kernel=m.occ_kernel
    tol=_occ_confusion()
    # host volumes, then the faces that bound or lie in none of them
    hv=Int[];hf=Int[]
    for (d,t) in hosts
        (d==3 && haskey(kernel.bindings,(3,t)) && !(t in hv)) && push!(hv,t)
    end
    for (d,t) in hosts
        (d==2 && haskey(kernel.bindings,(2,t)) && !(t in hf)) || continue
        fid=kernel.bindings[(2,t)]
        inside=false
        for v in hv
            vid=kernel.bindings[(3,v)]
            if _model_occ_contains_shape(kernel,vid,fid) ||
                    fid in get(kernel.shapes[vid].geometry,:internal,())
                inside=true;break
            end
        end
        inside || push!(hf,t)
    end
    sm=GeoModel()
    seen=Set{UInt64}()
    matmap=Dict{Tuple{Int,Int},UInt64}()
    for v in hv
        _ld_matmap!(sm,kernel,matmap,seen,3,kernel.bindings[(3,v)],caller)
    end
    for f in hf
        _ld_matmap!(sm,kernel,matmap,seen,2,kernel.bindings[(2,f)],caller)
    end
    # internal shapes of the hosts (they are no children)
    function internals!(d::Int,t::Int)
        kid=kernel.bindings[(d,t)]
        for iid in get(kernel.shapes[kid].geometry,:internal,())
            entry=get(kernel.shape_tags,iid,nothing)
            entry===nothing && continue
            _ld_matmap!(sm,kernel,matmap,seen,entry[1],iid,caller)
            lst=get!(Vector{NTuple{2,Int}},sm.embeds,(d,t))
            entry in lst || push!(lst,entry)
        end
        return nothing
    end
    for v in hv
        internals!(3,v)
    end
    for f in collect(keys(sm.surfaces))
        haskey(kernel.bindings,(2,f)) && internals!(2,f)
    end
    for (d,t) in lo
        _ld_matmap!(sm,kernel,matmap,seen,d,kernel.bindings[(d,t)],caller)
    end
    # fresh scratch tags start above every kernel and model tag
    for (k,store) in ((1,m.points),(2,m.curves),(3,m.surfaces))
        sm.next_tag[k]=max(sm.next_tag[k],kernel.maxima[k+2],
                           maximum(keys(store);init=0))
    end
    # host entity sets
    hostF=Int[]
    for v in hv, sl in sm.volumes[v], sf in sm.surface_loops[sl]
        abs(sf) in hostF || push!(hostF,abs(sf))
    end
    for v in hv, (d,t) in get(sm.embeds,(3,v),())
        (d==2 && !(t in hostF)) && push!(hostF,t)
    end
    for f in hf
        f in hostF || push!(hostF,f)
    end
    hostE=Set{Int}()
    for f in hostF
        for l in sm.surfaces[f], sc in sm.loops[l]
            push!(hostE,abs(sc))
        end
        for (d,t) in get(sm.embeds,(2,f),())
            d==1 && push!(hostE,t)
        end
    end
    for v in hv, (d,t) in get(sm.embeds,(3,v),())
        d==1 && push!(hostE,t)
    end
    hostP=Set{Int}()
    for e in hostE
        a,b=sm.curves[e];push!(hostP,a);push!(hostP,b)
    end
    for key in keys(sm.embeds), (d,t) in sm.embeds[key]
        d==0 && push!(hostP,t)
    end
    curves=_LDCurve[]
    loP=Int[]
    for (d,t) in lo
        if d==1
            t in hostE || push!(curves,_LDCurve(t,Int[t],:kept))
        else
            t in hostP || push!(loP,t)
        end
    end
    # Prefer explicit point operands to coincident implicit curve ends.
    loV=copy(loP)
    for c in curves, p in sm.curves[c.tag]
        p in loV || push!(loV,p)
    end
    isolated=Set{Int}(p for p in loP
                      if !any(c->p in sm.curves[c.tag],curves))
    # scale
    lc=0.0
    let lo3=[Inf,Inf,Inf],hi3=[-Inf,-Inf,-Inf]
        for p in values(sm.points), k in 1:3
            lo3[k]=min(lo3[k],p[k]);hi3[k]=max(hi3[k],p[k])
        end
        lc=sqrt(sum(abs2,hi3.-lo3))
        lc==0.0 && (lc=1.0)
    end
    vcache=Dict{Int,Any}()
    ebox=Dict{Int,NTuple{6,Float64}}()
    for e in hostE
        ebox[e]=_ld_curve_box(sm,e,tol,caller)
    end
    # The hit and piercing tests evaluate analytic faces and tensor patches.
    # A face of any other record (no OCC producer makes one) has no
    # evaluator and nothing bounds its surface: an operand next to it could
    # not be cut or embedded right, so the fragment is refused.
    if !isempty(loV) || !isempty(curves)
        for f in hostF
            _ld_evaluable(get(sm.surface_geometry,f,nothing)) && continue
            throw(ArgumentError("$caller: fragments of points or curves " *
                "with a Surface of kind $(get(sm.surface_types,f,:unknown)) " *
                "are not supported (Surface[$f] has no surface evaluator)"))
        end
    end
    fbox=Dict{Int,NTuple{6,Float64}}()
    for f in hostF
        kid=get(matmap,(2,f),UInt64(0))
        fbox[f]=kid==0 ? (-Inf,-Inf,-Inf,Inf,Inf,Inf) :
            _ld_face_box(kernel,kid,tol)
    end
    touchedF=Set{Int}()          # host faces changed (scratch tags)
    touchedE=Set{Int}()          # host edges changed
    esplit=Dict{Int,Vector{Tuple{Float64,Int}}}()
    fpts=Dict{Int,Vector{Int}}()
    vpts=Dict{Int,Vector{Int}}()
    renewed=Set{Int}()           # vertices that stand for two
    lomerge=Dict{Int,Int}()      # later operand vertex -> earlier one
    hostmerge=Dict{Int,Int}()    # host vertex -> the operand vertex taking it
    # 1. the operands' vertices against the hosts
    for p in loV
        q=sm.points[p]
        # an earlier operand vertex at the same place
        k=findfirst(x->x!=p && !haskey(lomerge,x) &&
                    _ld_dist(sm.points[x],q)<=tol,loV)
        if k!==nothing && k<findfirst(==(p),loV)
            lomerge[p]=loV[k];push!(renewed,loV[k]);continue
        end
        h=0
        for x in hostP
            _ld_dist(sm.points[x],q)<=tol && (h=x;break)
        end
        if h!=0
            # the operand's vertex is that vertex: the host edges take it
            sm.points[p]=sm.points[h]
            hostmerge[h]=p;push!(renewed,p)
            for e in hostE
                a,b=sm.curves[e]
                (a==h || b==h) || continue
                sm.curves[e]=(a==h ? p : a,b==h ? p : b)
                push!(touchedE,e)
            end
            for (key,lst) in sm.embeds
                kk=findfirst(==((0,h)),lst)
                kk===nothing || (lst[kk]=(0,p);key[1]==2 && push!(touchedF,key[2]))
            end
            delete!(hostP,h);push!(hostP,p)
            continue
        end
        onE=false
        for e in hostE
            _ld_in_box(ebox[e],q) || continue
            t,d=_ld_curve_param(sm,e,q,caller)
            d<=tol || continue
            a,b=sm.curves[e]
            (_ld_dist(q,sm.points[a])<=tol || _ld_dist(q,sm.points[b])<=tol) &&
                continue
            sm.points[p]=_ld_curve_point(sm,e,t,caller)
            push!(get!(Vector{Tuple{Float64,Int}},esplit,e),(t,p))
            onE=true;break
        end
        onE && continue
        onF=false
        for f in hostF
            _ld_in_box(fbox[f],q) || continue
            _ld_face_hit(sm,f,q,lc,tol)===:in || continue
            push!(get!(Vector{Int},fpts,f),p)
            onF=true;break
        end
        onF && continue
        p in isolated || continue
        for v in hv
            _ld_in_volume(vcache,sm,v,q,caller) || continue
            push!(get!(Vector{Int},vpts,v),p);break
        end
    end
    # All curves incident on a merged vertex are rebound, including the
    # curve whose endpoint supplies the coordinates for the merged vertex.
    merged=Set(values(lomerge))
    for c in curves
        a,b=sm.curves[c.tag]
        a=get(lomerge,a,a);b=get(lomerge,b,b)
        (a in merged || b in merged) || continue
        sm.curves[c.tag]=(a,b)
        c.status=:rebind
    end
    # line operands follow their (possibly snapped) end vertices
    for c in curves
        rec=get(sm.curve_geometry,c.tag,nothing)
        (rec!==nothing && rec.occ===:line) || continue
        a,b=sm.curves[c.tag]
        pa=sm.points[a];pb=sm.points[b]
        o=Float64.(rec.origin);dd=Float64.(rec.dir)
        qa=(o[1]+dd[1]*rec.t0,o[2]+dd[2]*rec.t0,o[3]+dd[3]*rec.t0)
        qb=(o[1]+dd[1]*rec.t1,o[2]+dd[2]*rec.t1,o[3]+dd[3]*rec.t1)
        sc=max(1.0,maximum(abs,pa),maximum(abs,pb))
        if _ld_dist(qa,pa)>1e-12*sc || _ld_dist(qb,pb)>1e-12*sc
            sm.curve_geometry[c.tag]=_ld_line_record(pa,pb)
            c.status=:rebind
        end
    end
    # 2. curve crossings: host edges, other operand curves, host faces
    lcross=Dict{Int,Vector{Int}}()        # operand curve -> crossing vertices
    made=Dict{Int,Set{Int}}()             # new vertex -> the operands that made it
    operand=Dict(e=>i for (i,e) in enumerate(in_dt))
    makes!(x,keys...)=for key in keys
        haskey(operand,key) && push!(get!(Set{Int},made,x),operand[key])
    end
    for c in curves
        cb=_ld_curve_box(sm,c.tag,tol,caller)
        for e in hostE
            _ld_box_overlap(cb,ebox[e]) || continue
            for pe in _ld_curve_crossings(sm,c.tag,e,lc,tol,caller)
                x=_ld_vertex!(sm,pe,tol)
                a,b=sm.curves[e]
                if x!=a && x!=b
                    t,_=_ld_curve_param(sm,e,pe,caller)
                    lst=get!(Vector{Tuple{Float64,Int}},esplit,e)
                    any(y->y[2]==x,lst) || push!(lst,(t,x))
                end
                push!(get!(Vector{Int},lcross,c.tag),x);makes!(x,(1,c.tag))
            end
        end
    end
    for i in eachindex(curves), j in i+1:length(curves)
        ci=curves[i].tag;cj=curves[j].tag
        _ld_box_overlap(_ld_curve_box(sm,ci,tol,caller),
                        _ld_curve_box(sm,cj,tol,caller)) || continue
        for pe in _ld_curve_crossings(sm,ci,cj,lc,tol,caller)
            x=_ld_vertex!(sm,pe,tol)
            push!(get!(Vector{Int},lcross,ci),x)
            push!(get!(Vector{Int},lcross,cj),x);makes!(x,(1,ci),(1,cj))
        end
    end
    for c in curves
        cb=_ld_curve_box(sm,c.tag,tol,caller)
        for f in hostF
            _ld_box_overlap(cb,fbox[f]) || continue
            for q in _ld_face_piercings(sm,c.tag,f,lc,tol,caller)
                x=_ld_vertex!(sm,q,tol)
                x in hostP && continue
                lst=get!(Vector{Int},fpts,f)
                x in lst || push!(lst,x)
                push!(get!(Vector{Int},lcross,c.tag),x);makes!(x,(1,c.tag),(2,f))
            end
        end
    end
    # 3. split the host edges
    pieces_of=Dict{Int,Vector{Int}}() # host edge -> its pieces
    for (e,cuts) in esplit
        for f in hostF
            any(l->any(x->abs(x)==e,sm.loops[l]),sm.surfaces[f]) &&
                push!(touchedF,f)
            (1,e) in get(sm.embeds,(2,f),()) && push!(touchedF,f)
        end
        pieces=_ld_split_curve!(sm,e,cuts,false)
        delete!(hostE,e);delete!(touchedE,e)
        pieces_of[e]=pieces
        union!(hostE,pieces)
        for (_,x) in cuts
            push!(hostP,x)
        end
    end
    for e in touchedE, f in hostF
        any(l->any(x->abs(x)==e,sm.loops[l]),sm.surfaces[f]) && push!(touchedF,f)
    end
    # 4. split the operand curves at every vertex on them
    for c in curves
        a,b=sm.curves[c.tag]
        cuts=Tuple{Float64,Int}[]
        cands=Set{Int}(hostP)
        for p in loV
            push!(cands,get(lomerge,p,p))
        end
        for x in get(lcross,c.tag,Int[])
            push!(cands,x)
        end
        for x in cands
            (x==a || x==b || !haskey(sm.points,x)) && continue
            t,d=_ld_curve_param(sm,c.tag,sm.points[x],caller)
            d<=tol || continue
            (_ld_dist(sm.points[x],sm.points[a])<=tol ||
             _ld_dist(sm.points[x],sm.points[b])<=tol) && continue
            any(y->y[2]==x,cuts) || push!(cuts,(t,x))
        end
        if !isempty(cuts)
            c.pieces=_ld_split_curve!(sm,c.tag,cuts,true)
            c.status=:split
        end
    end
    # 5. A piece running along an edge of a host or along a piece before it is
    # one edge with it (OpenCASCADE's common block), as a rule a new one made
    # from the first operand's; an operand curve that becomes this one edge
    # gives it its tag. A curve that is whole and ends in no shared vertex
    # stays as it is if the block lies on a face that comes before it, the
    # face's own edges among them.
    tagged=Dict{Int,Int}()       # edge -> the operand curve that gives its tag
    byends=Dict{NTuple{2,Int},Vector{Int}}()
    for e in hostE
        push!(get!(Vector{Int},byends,minmax(sm.curves[e]...)),e)
    end
    function touch_edge!(e)
        push!(touchedE,e)
        for f in hostF
            ((1,e) in get(sm.embeds,(2,f),()) ||
                any(l->any(x->abs(x)==e,sm.loops[l]),sm.surfaces[f])) && push!(touchedF,f)
        end
    end
    middle(pc)=((t0,t1)=_ld_curve_range(sm,pc);_ld_curve_point(sm,pc,(t0+t1)/2,caller))
    on_host(pc)=(q=middle(pc);any(f->_ld_in_box(fbox[f],q) &&
        _ld_face_hit(sm,f,q,lc,tol)===:in,hostF))
    first_host=something(findfirst(e->e[1]>=2,in_dt),typemax(Int))
    after(c)=first_host<findfirst(==((1,c.tag)),in_dt)
    for c in curves, (n,pc) in enumerate(c.pieces)
        t0,t1=_ld_curve_range(sm,pc)
        at(x)=_ld_curve_point(sm,pc,t0+x*(t1-t0),caller)
        beside=get!(Vector{Int},byends,minmax(sm.curves[pc]...))
        k=findfirst(e->haskey(sm.curves,e) &&
            all(x->_ld_curve_param(sm,e,at(x),caller)[2]<=tol,(0.25,0.5,0.75)),beside)
        if k===nothing
            push!(beside,pc)
            continue
        end
        e=beside[k];host=e in hostE;whole=length(c.pieces)==1
        fresh=any(in(renewed),sm.curves[pc])
        stays=whole && !fresh && after(c) && (host || on_host(pc))
        if stays || host && whole && !after(c)
            if host
                touch_edge!(e)
                _ld_replace_edge!(sm,e,pc,caller)
                pieces_of[e]=Int[pc]
                for list in values(pieces_of)
                    replace!(list,e=>pc)
                end
                delete!(hostE,e);delete!(touchedE,e);push!(hostE,pc);delete!(ebox,e)
            else
                for o in curves
                    replace!(o.pieces,e=>pc)
                end
            end
            beside[k]=pc
            stays || (c.status=:rebind)
            continue
        end
        if host
            (haskey(matmap,(1,e)) && !fresh && !(e in touchedE)) || touch_edge!(e)
        else
            k=findfirst(o->o.tag==e,curves)   # a whole curve before it gives its own tag
            if k!==nothing
                whole=false;o=curves[k]
                o.status===:kept && (fresh || !(after(o) && on_host(e))) && (o.status=:rebind)
            end
        end
        whole && !haskey(tagged,e) && (tagged[e]=c.tag)
        c.pieces[n]=e;c.status=:split
    end
    selection===nothing || return _ld_select!(m,selection.op,
        (;sm,matmap,curves,lomerge,renewed,hostE,touchedE,made,vcache,lc,tol),
        in_dt,selection.nobj,caller)
    # where the other pieces lie
    fedges=Dict{Int,Vector{Int}}()
    vedges=Dict{Int,Vector{Int}}()
    inface=Set{Int}()
    for pc in unique!(Int[pc for c in curves for pc in c.pieces if !(pc in hostE)])
        q=middle(pc)
        placed=false
        for f in hostF
            _ld_in_box(fbox[f],q) || continue
            _ld_face_hit(sm,f,q,lc,tol)===:in || continue
            push!(get!(Vector{Int},fedges,f),pc);push!(inface,pc)
            placed=true;break
        end
        placed && continue
        for v in hv
            _ld_in_volume(vcache,sm,v,q,caller) || continue
            push!(get!(Vector{Int},vedges,v),pc);break
        end
    end
    # 6. faces: the network of curves in a face, those it held before among
    # them, divides it; what bounds none of the pieces is an internal edge
    split_of=Dict{Int,Vector{Int}}()
    # the wires of divided faces, true for those the splitter took as a plain loop
    stored=Dict{Int,Bool}()
    # how the explorer meets a host's edges and vertices: as before, the pieces
    # of a cut edge by parameter in its place; a new edge lists its start first
    function met_before(f)
        id=get(matmap,(2,f),UInt64(0))
        id==0 && return Int[abs(x) for l in sm.surfaces[f] for x in sm.loops[l]]
        edges=get(kernel.explorer,id) do
            UInt64[e for w in kernel.shapes[id].children for (e,_) in kernel.shapes[w].geometry.uses]
        end
        return unique!(Int[x for e in edges for c in (last(kernel.shape_tags[e]),)
                           for x in get(pieces_of,c,(c,))])
    end
    end_first=Set{Int}()
    for ((d,e),id) in matmap
        d==1 && haskey(kernel.explorer,id) && !(e in touchedE) && !haskey(pieces_of,e) &&
            first(kernel.explorer[id])!=first(kernel.shapes[id].children) && push!(end_first,e)
    end
    onloop=Set{Int}()            # operand pieces that became face boundaries
    for f in copy(hostF)
        haskey(fedges,f) || continue
        pcs=fedges[f]
        push!(touchedF,f)
        old_embeds=copy(get(sm.embeds,(2,f),NTuple{2,Int}[]))
        newf,internal=_ld_divide_face!(sm,f,
            vcat(pcs,Int[t for (d,t) in old_embeds if d==1]),stored,met_before(f),
            end_first,caller)
        inner=Set(internal)
        union!(onloop,(pc for pc in pcs if !(pc in inner)))
        filter!(in(pcs),internal)
        if newf==[f]
            lst=get!(Vector{NTuple{2,Int}},sm.embeds,(2,f))
            for pc in internal
                push!(lst,(1,pc))
            end
            _ld_add_pcurves!(sm,f,internal)
            continue
        end
        delete!(sm.embeds,(2,f))
        filter!(((d,t),)->d==0 || t in inner,old_embeds)
        split_of[f]=newf
        k=findfirst(==(f),hostF)
        hostF=vcat(hostF[1:k-1],newf,hostF[k+1:end])
        for nf in newf
            push!(touchedF,nf)
        end
        delete!(touchedF,f)
        kf=findfirst(==(f),hf)
        kf===nothing || (hf=vcat(hf[1:kf-1],newf,hf[kf+1:end]))
        # what lay in `f` goes to the piece that holds it
        for (d,t) in old_embeds
            q=d==0 ? sm.points[t] : begin
                r0,r1=_ld_curve_range(sm,t);_ld_curve_point(sm,t,(r0+r1)/2,caller)
            end
            for nf in newf
                _ld_face_hit(sm,nf,q,lc,tol)===:off && continue
                push!(get!(Vector{NTuple{2,Int}},sm.embeds,(2,nf)),(d,t));break
            end
        end
        for pc in internal
            r0,r1=_ld_curve_range(sm,pc)
            q=_ld_curve_point(sm,pc,(r0+r1)/2,caller)
            for nf in newf
                _ld_face_hit(sm,nf,q,lc,tol)===:in || continue
                push!(get!(Vector{NTuple{2,Int}},sm.embeds,(2,nf)),(1,pc))
                _ld_add_pcurves!(sm,nf,Int[pc]);break
            end
        end
        if haskey(fpts,f)
            for p in fpts[f]
                for nf in newf
                    _ld_face_hit(sm,nf,sm.points[p],lc,tol)===:in || continue
                    push!(get!(Vector{Int},fpts,nf),p);break
                end
            end
            delete!(fpts,f)
        end
    end
    # the internal edges in the order of the wires they form: `inner_wires` as
    # the face builder strings them together, the list as Gmsh reads them
    inner_wires=Dict{Int,Vector{Int}}()
    for f in hostF
        lst=get(sm.embeds,(2,f),nothing)
        (lst===nothing || !(f in touchedF)) && continue
        edges=Int[t for (d,t) in lst if d==1]
        isempty(edges) && continue
        wires=_ld_internal_wires(sm,edges)
        inner_wires[f]=reduce(vcat,wires)
        sm.embeds[(2,f)]=vcat([(1,e) for w in wires for e in _ld_wire_order(sm,w)],
            filter(x->x[1]!=1,lst))
    end
    # internal vertices of faces: not the ends of the face's internal edges
    for (f,pts) in fpts
        haskey(sm.surfaces,f) || continue
        lst=get!(Vector{NTuple{2,Int}},sm.embeds,(2,f))
        ends=Set{Int}()
        for (d,t) in lst
            d==1 && (push!(ends,sm.curves[t][1]);push!(ends,sm.curves[t][2]))
        end
        for p in pts
            (p in ends || (0,p) in lst) && continue
            push!(lst,(0,p));push!(touchedF,f)
        end
    end
    # 7. volumes
    touchedV=Set{Int}()
    for (v,pcs) in vedges
        lst=get!(Vector{NTuple{2,Int}},sm.embeds,(3,v))
        for pc in pcs
            push!(lst,(1,pc))
        end
        push!(touchedV,v)
    end
    for (v,pts) in vpts
        lst=get!(Vector{NTuple{2,Int}},sm.embeds,(3,v))
        for p in pts
            push!(lst,(0,p))
        end
        push!(touchedV,v)
    end
    boundary_changed=Set{Int}()
    for v in hv
        for sl in sm.volumes[v], sf in sm.surface_loops[sl]
            if abs(sf) in touchedF || !haskey(matmap,(2,abs(sf)))
                push!(touchedV,v);push!(boundary_changed,v)
            end
        end
        for (d,t) in get(sm.embeds,(3,v),())
            # Internal edges are not children of the shell. A split leaves
            # new pieces here even if no boundary face changed.
            (!haskey(matmap,(d,t)) || (d==2 && t in touchedF) ||
                (d==1 && t in touchedE)) && push!(touchedV,v)
        end
    end
    # operand curves: lying in a face of a solid, or bounding a face, they
    # are replaced 1:1
    solid_faces=Set{Int}()
    for v in hv, sl in sm.volumes[v], sf in sm.surface_loops[sl]
        push!(solid_faces,abs(sf))
    end
    for c in curves
        c.status===:split && continue
        pc=c.pieces[1]
        if pc in onloop
            c.status=:rebind
        elseif pc in inface
            for f in keys(fedges)
                (pc in fedges[f] && (f in solid_faces || haskey(split_of,f) ||
                    any(nf->nf in solid_faces,get(split_of,f,Int[])))) &&
                    (c.status=:rebind)
            end
        end
    end
    # 8. the new shapes: what the operation touched, and what it renewed
    for c in curves
        c.status===:kept && any(in(renewed),sm.curves[c.tag]) && (c.status=:rebind)
    end
    changed=Set{Tuple{Int,Int}}(Iterators.flatten((((0,p) for p in renewed),
        ((1,e) for e in touchedE),((1,c.tag) for c in curves if c.status!==:kept),
        ((2,f) for f in touchedF),((3,v) for v in touchedV))))
    pub=_ModelOCCBooleanPub(caller,kernel,sm,
        Dict{Tuple{Int,Int},UInt64}(e=>id for (e,id) in matmap if !(e in changed)))
    for v in hv
        v in touchedV && _ld_stage_solid!(pub,v,!(v in boundary_changed),caller)
    end
    for f in hf
        f in touchedF && _ld_stage_face!(pub,f,caller)
    end
    for c in curves, pc in c.pieces
        _model_occ_boolean_edge!(pub,pc,caller)
    end
    for p in loP
        _model_occ_boolean_vertex!(pub,get(lomerge,p,p),caller)
    end
    _ld_explorer!(pub,met_before,stored,inner_wires)
    # 9. the shapes of the result and what each operand turned into
    shape(d,s)=get(()->get(()->kernel.bindings[(d,s)],matmap,(d,s)),pub.ids,(d,s))
    images=map(in_dt) do (d,t)
        ids=UInt64[]
        if d>=2
            for (dd,tt) in get(maps_hi,(d,t),Tuple{Int,Int}[])
                append!(ids,dd==2 && haskey(split_of,tt) ? (shape(2,f) for f in split_of[tt]) :
                    (shape(dd,tt),))
            end
        elseif d==1
            k=findfirst(c->c.tag==t,curves)
            append!(ids,(shape(1,e) for e in (k===nothing ? get(pieces_of,t,(t,)) : curves[k].pieces)))
        else
            push!(ids,shape(0,get(lomerge,t,t)))
        end
        return unique!(ids)
    end
    result=UInt64[]
    for d in 0:3, (i,e) in enumerate(in_dt)
        e[1]==d && append!(result,images[i])
    end
    anew=Set{UInt64}(shape(1,c.tag) for c in curves if c.status===:rebind)
    union!(anew,(shape(1,e) for e in keys(tagged)))
    return (shapes=pub.staged,tags=_model_occ_boolean_tags(kernel,pub),explorer=pub.explorer,
        tops=unique!(result),images=collect(Vector{UInt64},images),stays=Int[],anew)
end

# The orders in which the explorer meets the edges of the new faces. A face whose
# edges alone were cut lists them as before. One the builder made anew around
# internal edges lists them as its splitter collects them, level by level from
# the first one's vertex, and the internal ones at the end. A divided face lists
# a plain loop from both ends of its first edge on, another wire as its first
# edge and then the rest backwards.
function _ld_explorer!(pub::_ModelOCCBooleanPub,met_before,stored,inner_wires)
    sm=pub.sm
    for ((d,s),id) in pub.ids
        d==2 && haskey(pub.staged,id) && !isempty(sm.surfaces[s]) || continue
        inner=get(inner_wires,s,Int[])
        order=if any(l->haskey(stored,l),sm.surfaces[s])
            reduce(vcat,map(enumerate(sm.surfaces[s])) do (index,l)
                # a hole is kept as the reverse of its traversal
                e=abs.(sm.loops[l]);n=length(e)
                index>1 && reverse!(e)
                n<3 ? e : get(stored,l,false) ? e[[isodd(k) ? (k+1)÷2 : n+1-k÷2 for k in 1:n]] :
                    vcat(e[1:1],reverse(e[2:end]))
            end)
        elseif isempty(inner)
            met_before(s)
        else
            reduce(vcat,_ld_levels(sm,met_before(s));init=Int[])
        end
        pub.explorer[id]=unique!(UInt64[pub.ids[(1,e)] for e in vcat(order,inner)
                                        if haskey(pub.ids,(1,e))])
    end
    return nothing
end

# The connected blocks of `edges` as BOPAlgo_WireSplitter collects them.
function _ld_levels(sm::GeoModel,edges)
    blocks=Vector{Int}[];taken=Set{Int}();seen=Set{Int}()
    for e in edges, x in sm.curves[e]
        x in seen && continue
        push!(seen,x);block=Int[];level=Int[x]
        while !isempty(level)
            following=Int[]
            for v in level, n in edges
                (n in taken || !(v in sm.curves[n])) && continue
                push!(taken,n);push!(block,n)
                for y in sm.curves[n]
                    y in seen || (push!(seen,y);push!(following,y))
                end
            end
            level=following
        end
        isempty(block) || push!(blocks,block)
    end
    return blocks
end

ebox_get(ebox,sm,e,tol,caller)=get!(()->_ld_curve_box(sm,e,tol,caller),ebox,e)

# A face without wires (a BREP natural face) staged with its record and its
# internal vertices and edges. `_model_occ_boolean_face!` orients a plane
# record by its outer wire, which such a face does not have.
function _ld_stage_face!(pub::_ModelOCCBooleanPub,f::Int,caller)
    key=(2,f);sm=pub.sm
    isempty(sm.surfaces[f]) || return _model_occ_boolean_face!(pub,f,caller)
    haskey(pub.ids,key) && return pub.ids[key]
    kid=_model_occ_boolean_reuse!(pub,2,f)
    kid!=0 && return kid
    internal=UInt64[]
    for (d,e) in get(sm.embeds,key,())
        d==0 && push!(internal,_model_occ_boolean_vertex!(pub,e,caller))
        d==1 && push!(internal,_model_occ_boolean_edge!(pub,e,caller))
    end
    record=(kind=get(sm.surface_types,f,:plane),
            geometry=_model_occ_boolean_remap_face(pub,sm.surface_geometry[f],caller))
    isempty(internal) || (record=merge(record,(internal=internal,)))
    id,tag=_model_occ_boolean_stage!(pub,2,record,UInt64[])
    pub.ids[key]=id;pub.ktags[key]=tag
    return id
end

# A host solid whose boundary or inside changed: its shells with the stored
# orientations of their faces, and what lies in it. It stays a primitive only
# when its boundary did not change.
function _ld_stage_solid!(pub::_ModelOCCBooleanPub,v::Int,keep_primitive::Bool,caller)
    sm=pub.sm
    children=UInt64[]
    for sl in sm.volumes[v]
        uses=Tuple{UInt64,Bool}[(_ld_stage_face!(pub,abs(f),caller),f<0) for f in sm.surface_loops[sl]]
        push!(children,first(_model_occ_boolean_stage!(pub,-2,(uses=uses,),
            UInt64[first(u) for u in uses])))
    end
    geometry=keep_primitive ? _model_occ_boolean_primitive(sm,v) : (kind=:solid,)
    stage(d,t)=d==2 ? _ld_stage_face!(pub,t,caller) : d==1 ? _model_occ_boolean_edge!(pub,t,caller) :
        _model_occ_boolean_vertex!(pub,t,caller)
    internal=UInt64[stage(d,t) for (d,t) in get(sm.embeds,(3,v),())]
    isempty(internal) || (geometry=merge(geometry,(internal=internal,)))
    id,tag=_model_occ_boolean_stage!(pub,3,geometry,children)
    pub.ids[(3,v)]=id;pub.ktags[(3,v)]=tag
    return id
end
