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
# Numbering follows `OCC_Internals::booleanOperator` with preserved numbering,
# as Gmsh 4.15.2 shows it: an entity the operation leaves alone keeps its tag;
# a modified volume or surface rebinds 1:1 at its own tag while its sub-shapes
# are unbound and numbered afresh; a curve lying in a face of a solid, or
# becoming a face boundary, is rebound 1:1 and its vertices are numbered in
# the last sweep; a split curve is replaced by fresh pieces. Fresh tags follow
# `_multiBind`: solids (recursively), free faces, then edges in operand order,
# then vertices.
#
# Not covered (they raise): overlapping lines, closed cuts inside a face,
# cuts along a hole wire or branching separating chains, a non-planar face
# split, operations other than fragments, an explicit tag, operands kept
# without `Delete`. With more than one volume or surface operand the
# dimension-2/3 fragment binds its result before the curves go in, so its
# fresh tags can differ from Gmsh's single pass (the entities are the same).

# `pub.desired` key that makes wires number an edge's vertices from the
# start of its use (republished kernel faces)
const _LD_USE_ORDER=(-9,0)

# One curve operand: its pieces in parameter order and its disposition
# (:kept, :rebind = replaced 1:1 at its tag, :split).
mutable struct _LDCurve
    tag::Int
    pieces::Vector{Int}
    status::Symbol
end

function _model_occ_boolean_lowdim(m::GeoModel,op::Symbol,odt,tdt,requested,
                                   removeObject,removeTool,caller;
                                   msg_out::Union{Nothing,AbstractVector{String}}=
                                   nothing)
    op===:fragments || throw(ErrorException("$caller: an OCC Boolean " *
        "$(op) with curve or point operands is not yet supported " *
        "(BooleanFragments only)"))
    requested>0 && throw(ErrorException("$caller: an explicit tag on an OCC " *
        "Boolean of curves or points is not yet supported"))
    (removeObject && (isempty(tdt) || removeTool)) || throw(ErrorException("$caller: an OCC " *
        "Boolean of curves or points without Delete is not yet supported"))
    hi_o=Tuple{Int,Int}[];hi_t=Tuple{Int,Int}[];lo=Tuple{Int,Int}[]
    for e in odt
        first(e)>=2 ? push!(hi_o,(Int(first(e)),Int(last(e)))) :
                      push!(lo,(Int(first(e)),Int(last(e))))
    end
    for e in tdt
        first(e)>=2 ? push!(hi_t,(Int(first(e)),Int(last(e)))) :
                      push!(lo,(Int(first(e)),Int(last(e))))
    end
    in_dt=Tuple{Int,Int}[]
    for e in Iterators.flatten((odt,tdt))
        push!(in_dt,(Int(first(e)),Int(last(e))))
    end
    hosts=Tuple{Int,Int}[]
    maps_hi=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}()
    # shapes of the volume and surface operands before their fragment: a
    # host bound to another shape afterwards was rebuilt by it, and Gmsh's
    # single pass numbers it with the curves' result
    kernel=m.occ_kernel
    pre=Set{UInt64}()
    for e in Iterators.flatten((hi_o,hi_t))
        push!(pre,kernel.bindings[e])
    end
    if length(hi_o)+length(hi_t)>=2
        objs=isempty(hi_o) ? hi_t : hi_o
        tls=isempty(hi_o) ? Tuple{Int,Int}[] : hi_t
        outA,mapA=_model_occ_boolean(m,:fragments,objs,tls,-1,true,true,
                                     caller;msg_out=msg_out)
        allhi=vcat(objs,tls)
        for k in eachindex(allhi)
            maps_hi[allhi[k]]=Tuple{Int,Int}[(Int(first(x)),Int(last(x)))
                                            for x in mapA[k]]
        end
        for x in outA
            push!(hosts,(Int(first(x)),Int(last(x))))
        end
    else
        for e in Iterators.flatten((hi_o,hi_t))
            push!(hosts,e);maps_hi[e]=Tuple{Int,Int}[e]
        end
    end
    rebuilt=Set{Tuple{Int,Int}}()
    for e in hosts
        id=get(kernel.bindings,e,nothing)
        (id===nothing || id in pre) || push!(rebuilt,e)
    end
    return _model_occ_lowdim_embed!(m,hosts,lo,in_dt,maps_hi,rebuilt,
                                    String(caller))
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
    for (t,v) in cuts
        (v==verts[end]) && continue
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
# ends of both: Gmsh splits both curves there. Raises on an overlap.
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
        if min(hi,len)-max(lo,0.0)>tol && _model_occ_on_line(u,a,dir,tol) &&
                _model_occ_on_line(v,a,dir,tol)
            throw(ErrorException("$caller: a curve overlapping Curve[$e] " *
                "in a Boolean of curves is not yet supported"))
        end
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
    overlap()=throw(ErrorException("$caller: a curve overlapping Curve[$q] " *
        "in a Boolean of curves is not yet supported"))
    count(<=(tol),ds)>=3 && overlap()
    hs=Float64[_ld_dist(xs[i],xs[i+1]) for i in 1:K]
    pa,pb=sm.curves[p];qa,qb=sm.curves[q]
    ends=(sm.points[pa],sm.points[pb],sm.points[qa],sm.points[qb])
    for i in 1:K+1
        lo=max(i-1,1);hi=min(i+1,K+1)
        (ds[i]<=ds[lo] && ds[i]<=ds[hi]) || continue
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
        # curves that stay together on both sides of the contact overlap
        # (a tangency parts from the other curve quadratically)
        δ=(ts[hi]-ts[lo])/4
        probes=Float64[t+σ*δ for σ in (-1,1) if min(t0,t1)<=t+σ*δ<=max(t0,t1)]
        (!isempty(probes) &&
         all(u->dist(_ld_curve_point(sm,p,u,caller))<=tol,probes)) && overlap()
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
    return t,s,Q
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

# Signed edge sequence of the chain `path` (unsigned curve tags) from `u`.
function _ld_orient_path(sm::GeoModel,path::Vector{Int},u::Int)
    seq=Int[];cur=u;left=copy(path)
    while !isempty(left)
        k=findfirst(e->sm.curves[e][1]==cur || sm.curves[e][2]==cur,left)
        k===nothing && return nothing
        e=left[k];deleteat!(left,k)
        a,b=sm.curves[e]
        if a==cur
            push!(seq,e);cur=b
        else
            push!(seq,-e);cur=a
        end
    end
    return seq,cur
end

_ld_start(sm::GeoModel,x::Int)=x>0 ? sm.curves[x][1] : sm.curves[-x][2]

# Split planar face `f` along the chain `path` that joins two vertices of its
# outer wire. Returns the two new faces (scratch tags).
function _ld_split_face!(sm::GeoModel,f::Int,path::Vector{Int},u::Int,w::Int,
                         caller)
    get(sm.surface_types,f,:plane)===:plane || throw(ErrorException(
        "$caller: a curve splitting a non-planar Surface is not yet supported"))
    loops=sm.surfaces[f]
    L=sm.loops[loops[1]]
    i=findfirst(x->_ld_start(sm,x)==u,L)
    j=findfirst(x->_ld_start(sm,x)==w,L)
    (i===nothing || j===nothing) && throw(ErrorException(
        "$caller: a curve cutting a Surface along a hole wire is not yet " *
        "supported"))
    n=length(L)
    arc(p,q)=begin
        out=Int[];k=p
        while true
            push!(out,L[k]);k=mod1(k+1,n)
            k==q && break
        end
        out
    end
    arc_uw=arc(i,j);arc_wu=arc(j,i)
    r=_ld_orient_path(sm,path,u)
    (r===nothing || r[2]!=w) && throw(ErrorException(
        "$caller: a curve cutting a Surface in a chain that is not a simple " *
        "path is not yet supported"))
    p_uw=r[1]
    p_wu=Int[-x for x in Iterators.reverse(p_uw)]
    # the piece holding the wire's start comes first (`u` is reached first)
    newloops=(vcat(arc_wu,p_uw),vcat(arc_uw,p_wu))
    faces=Int[]
    for nl in newloops
        lt=_alloc_curve_loop_tag(sm,0,caller)
        sm.loops[lt]=nl
        ft=_ld_new_surface_tag(sm)
        sm.surfaces[ft]=Int[lt]
        haskey(sm.surface_types,f) && (sm.surface_types[ft]=sm.surface_types[f])
        g=get(sm.surface_geometry,f,nothing)
        if g!==nothing
            if hasproperty(g,:pcurves)
                keep=Set{Int}(abs(x) for x in nl)
                pcs=Dict{Int,NamedTuple}()
                for (k,v) in g.pcurves
                    k in keep && (pcs[k]=v)
                end
                g=merge(g,(pcurves=pcs,))
            end
            sm.surface_geometry[ft]=g
        end
        _ld_add_pcurves!(sm,ft,path)
        push!(faces,ft)
    end
    # holes go to the piece around them
    for l in loops[2:end]
        q=sm.points[_ld_start(sm,sm.loops[l][1])]
        placed=false
        for ft in faces
            g=sm.surface_geometry[ft]
            n2,_=_model_occ_boolean_wire_normal(sm,sm.surfaces[ft][1])
            k=argmax((abs(n2[1]),abs(n2[2]),abs(n2[3])))
            pr=k==3 ? (1,2) : k==2 ? (1,3) : (2,3)
            poly=_model_occ_boolean_wire_pts(sm,sm.surfaces[ft][1])
            px=Float64[p[pr[1]] for p in poly];py=Float64[p[pr[2]] for p in poly]
            if _point_in_polygon(q[pr[1]],q[pr[2]],px,py,collect(1:length(poly)))
                push!(sm.surfaces[ft],l);placed=true;break
            end
        end
        placed || throw(ErrorException(
            "$caller: cannot place a hole wire after a Surface split"))
    end
    # the shells that used `f` take both pieces with its orientation
    for (sl,seq) in sm.surface_loops
        k=findfirst(x->abs(x)==f,seq)
        k===nothing && continue
        sgn=seq[k]>0 ? 1 : -1
        sm.surface_loops[sl]=vcat(seq[1:k-1],sgn*faces[1],sgn*faces[2],
                                  seq[k+1:end])
    end
    for (key,lst) in sm.embeds
        k=findfirst(==((2,f)),lst)
        k===nothing && continue
        deleteat!(lst,k);push!(lst,(2,faces[1]));push!(lst,(2,faces[2]))
    end
    delete!(sm.surfaces,f);delete!(sm.surface_geometry,f)
    delete!(sm.surface_types,f)
    return faces
end

# Whether the chain `cc` (connected curve pieces inside face `g`) cuts `g`:
# nothing when it does not separate it (it stays an internal edge), else the
# two vertices of the outer wire it joins, the one the wire reaches first
# leading.
function _ld_chain_cut(sm::GeoModel,g::Int,cc::Vector{Int},caller)
    lv=Dict{Int,Int}()
    for (k,l) in enumerate(sm.surfaces[g]), x in sm.loops[l]
        lv[_ld_start(sm,x)]=k
    end
    deg=Dict{Int,Int}()
    for e in cc, x in sm.curves[e]
        deg[x]=get(deg,x,0)+1
    end
    # Each component is connected. A cycle requires a new inner face and
    # a hole in its neighbour, even when it never reaches the outer wire.
    length(cc)<length(deg) || throw(ErrorException(
        "$caller: a closed chain cutting a Surface is not yet supported"))
    contacts=Int[x for x in keys(deg) if haskey(lv,x)]
    byloop=Dict{Int,Vector{Int}}()
    for x in contacts
        push!(get!(Vector{Int},byloop,lv[x]),x)
    end
    any(v->length(v)>=2,values(byloop)) || return nothing
    (length(contacts)==2 && length(byloop)==1 &&
     all(x->deg[x]==1,contacts) &&
     all(kv->kv[2]==2 || kv[1] in contacts,collect(deg)) &&
     only(keys(byloop))==1) || throw(ErrorException("$caller: curves " *
        "cutting a Surface in this pattern are not yet supported"))
    L=sm.loops[sm.surfaces[g][1]]
    u,w=contacts
    findfirst(x->_ld_start(sm,x)==u,L)>findfirst(x->_ld_start(sm,x)==w,L) &&
        ((u,w)=(w,u))
    return u,w
end

# Upstream's recursive `_unbind` of the operands `ids`, simulated: the
# (dim, tag) entries that go, and the per-dimension maxima left.
function _ld_unbind_sim(m::GeoModel,kernel,ids::Vector{UInt64})
    bindings=copy(kernel.bindings)
    gone=Set{Tuple{Int,Int}}()
    owned(id)=begin
        dimension=kernel.shapes[id].dimension
        owner=dimension==0 ? 1 : dimension in (-1,1) ? 2 :
              dimension==2 ? -2 : 3
        res=false
        for ((d,_),parent) in bindings
            d==owner || continue
            _model_occ_contains_shape(kernel,parent,id) && (res=true;break)
        end
        res
    end
    function drop(id)
        entry=get(kernel.shape_tags,id,nothing)
        (entry===nothing || entry in gone) && return nothing
        owned(id) && return nothing
        push!(gone,entry);delete!(bindings,entry)
        foreach(drop,kernel.shapes[id].children)
        return nothing
    end
    foreach(drop,ids)
    maxima=zeros(Int,6)
    for (d,t) in keys(bindings)
        maxima[d+3]=max(maxima[d+3],t)
    end
    for (d,store) in ((0,m.points),(1,m.curves),(2,m.surfaces),
                      (3,m.volumes),(-1,m.loops),(-2,m.surface_loops))
        for t in keys(store)
            ((d,t) in gone || (d,t) in kernel.removed) && continue
            maxima[d+3]=max(maxima[d+3],t)
        end
    end
    return gone,maxima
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
                                  rebuilt::Set{Tuple{Int,Int}},
                                  caller::String)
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
    # bound vertices keep their mesh size through a fresh publication
    for (p,_) in sm.points
        kid=get(matmap,(0,p),UInt64(0))
        kid==0 && continue
        sz=get(kernel.shapes[kid].geometry,:mesh_size,0.0)
        sz>0.0 && (sm.point_size[p]=sz)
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
    # faces holding internal edges before the operation: rebuilt by the
    # face builder, like those new edges go into
    built=Set{Int}(f for f in hostF
                   if any(x->x[1]==1,get(sm.embeds,(2,f),())))
    touchedF=Set{Int}()          # host faces changed (scratch tags)
    touchedE=Set{Int}()          # host edges changed
    esplit=Dict{Int,Vector{Tuple{Float64,Int}}}()
    fpts=Dict{Int,Vector{Int}}()
    vpts=Dict{Int,Vector{Int}}()
    lomerge=Dict{Int,Int}()      # later operand vertex -> earlier one
    hostmerge=Dict{Int,Int}()    # host vertex -> the operand vertex taking it
    # 1. the operands' vertices against the hosts
    for p in loV
        q=sm.points[p]
        # an earlier operand vertex at the same place
        k=findfirst(x->x!=p && !haskey(lomerge,x) &&
                    _ld_dist(sm.points[x],q)<=tol,loV)
        if k!==nothing && k<findfirst(==(p),loV)
            lomerge[p]=loV[k];continue
        end
        h=0
        for x in hostP
            _ld_dist(sm.points[x],q)<=tol && (h=x;break)
        end
        if h!=0
            # the operand's vertex is that vertex: the host edges take it
            sm.points[p]=sm.points[h]
            hostmerge[h]=p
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
                push!(get!(Vector{Int},lcross,c.tag),x)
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
            push!(get!(Vector{Int},lcross,cj),x)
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
                push!(get!(Vector{Int},lcross,c.tag),x)
            end
        end
    end
    # 3. split the host edges
    group=Dict{Int,Vector{Int}}()     # piece -> its siblings in order
    for (e,cuts) in esplit
        for f in hostF
            any(l->any(x->abs(x)==e,sm.loops[l]),sm.surfaces[f]) &&
                push!(touchedF,f)
            (1,e) in get(sm.embeds,(2,f),()) && push!(touchedF,f)
        end
        pieces=_ld_split_curve!(sm,e,cuts,false)
        delete!(hostE,e);delete!(touchedE,e)
        for pc in pieces
            push!(hostE,pc);group[pc]=pieces
        end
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
    # 5. where each piece lies
    fedges=Dict{Int,Vector{Int}}()
    vedges=Dict{Int,Vector{Int}}()
    inface=Set{Int}()
    for c in curves, pc in c.pieces
        t0,t1=_ld_curve_range(sm,pc)
        q=_ld_curve_point(sm,pc,(t0+t1)/2,caller)
        for e in hostE
            _ld_in_box(ebox_get(ebox,sm,e,tol,caller),q) || continue
            _,d=_ld_curve_param(sm,e,q,caller)
            d<=tol && throw(ErrorException("$caller: a curve overlapping " *
                "Curve[$e] in a Boolean of curves is not yet supported"))
        end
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
    # 6. faces: separating chains split them, the rest are internal edges
    split_of=Dict{Int,Vector{Int}}()
    onloop=Set{Int}()            # operand pieces that became face boundaries
    for f in collect(keys(fedges))
        pcs=fedges[f]
        push!(touchedF,f)
        # connected chains
        comps=Vector{Vector{Int}}()
        for pc in pcs
            a,b=sm.curves[pc]
            hit=Int[]
            for (k,cc) in enumerate(comps)
                any(e->(a in sm.curves[e]) || (b in sm.curves[e]),cc) &&
                    push!(hit,k)
            end
            if isempty(hit)
                push!(comps,Int[pc])
            else
                push!(comps[hit[1]],pc)
                for k in reverse(hit[2:end])
                    append!(comps[hit[1]],comps[k]);deleteat!(comps,k)
                end
            end
        end
        # a chain joining two vertices of a piece's outer wire splits that
        # piece; repeat until no chain separates
        cur=Int[f]
        left=comps
        old_embeds=copy(get(sm.embeds,(2,f),NTuple{2,Int}[]))
        progress=true
        while progress
            progress=false
            for (ci,cc) in enumerate(left)
                r0,r1=_ld_curve_range(sm,cc[1])
                q=_ld_curve_point(sm,cc[1],(r0+r1)/2,caller)
                k=findfirst(g->_ld_face_hit(sm,g,q,lc,tol)===:in,cur)
                k===nothing && continue
                sep=_ld_chain_cut(sm,cur[k],cc,caller)
                sep===nothing && continue
                u,w=sep
                cur[k]==f && delete!(sm.embeds,(2,f))
                newf=_ld_split_face!(sm,cur[k],cc,u,w,caller)
                cur=vcat(cur[1:k-1],newf,cur[k+1:end])
                for pc in cc
                    push!(onloop,pc)
                end
                deleteat!(left,ci)
                progress=true
                break
            end
        end
        internal=Int[]
        for cc in left
            append!(internal,cc)
        end
        if length(cur)==1
            lst=get!(Vector{NTuple{2,Int}},sm.embeds,(2,f))
            for pc in internal
                push!(lst,(1,pc))
            end
            _ld_add_pcurves!(sm,f,internal)
            continue
        end
        newf=cur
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
    for (d,t) in rebuilt
        d==3 && push!(touchedV,t)
        (d==2 && t in hf) && push!(touchedF,t)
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
                (pc in fedges[f] && (f in solid_faces ||
                    any(nf->nf in solid_faces,get(split_of,f,Int[])))) &&
                    (c.status=:rebind)
            end
        end
    end
    # 8. what the operand removal unbinds, and the fresh-tag cursors
    unbind=UInt64[]
    rebind_dt=Tuple{Int,Int}[]
    for v in hv
        v in touchedV || continue
        push!(unbind,kernel.bindings[(3,v)]);push!(rebind_dt,(3,v))
    end
    for f in hf
        # a split free face's pieces are fresh; the face itself is gone
        haskey(kernel.bindings,(2,f)) || continue
        (f in touchedF || haskey(split_of,f)) || continue
        push!(unbind,kernel.bindings[(2,f)])
        haskey(split_of,f) || push!(rebind_dt,(2,f))
    end
    for (f,newf) in split_of
        # a split face goes whatever held it (free, internal or boundary)
        haskey(kernel.bindings,(2,f)) && !(kernel.bindings[(2,f)] in unbind) &&
            push!(unbind,kernel.bindings[(2,f)])
    end
    # internal faces are no children of their solid: a changed one goes
    # explicitly (an operand's result rebinds at its tag)
    host_faces=Set{Int}(t for (d,t) in hosts if d==2)
    internal_rebind=Int[]
    for v in hv, (d,t) in get(sm.embeds,(3,v),())
        (d==2 && t in touchedF && haskey(kernel.bindings,(2,t))) || continue
        kid=kernel.bindings[(2,t)]
        kid in unbind && continue
        push!(unbind,kid)
        if t in host_faces
            push!(rebind_dt,(2,t));push!(internal_rebind,t)
        end
    end
    for c in curves
        c.status===:kept && continue
        push!(unbind,kernel.bindings[(1,c.tag)])
        c.status===:rebind && push!(rebind_dt,(1,c.tag))
    end
    # Standalone duplicate points have no parent edge to unbind them.
    for p in loP
        haskey(lomerge,p) && push!(unbind,kernel.bindings[(0,p)])
    end
    gone,maxima=_ld_unbind_sim(m,kernel,unbind)
    # Preserve a merged point named as an operand even when unbinding
    # all its incident curves would drop its last owner. Staging the
    # existing shape restores that binding after the recursive removal.
    for p in loP
        p in merged || continue
        delete!(gone,(0,p))
        maxima[3]=max(maxima[3],p)
    end
    for (d,t) in rebind_dt
        maxima[d+3]=max(maxima[d+3],t)
    end
    # scratch entities that changed never reuse a kernel shape
    changed=Set{Tuple{Int,Int}}()
    for f in touchedF
        push!(changed,(2,f))
    end
    for v in touchedV
        push!(changed,(3,v))
    end
    for e in touchedE
        push!(changed,(1,e))
    end
    for c in curves
        c.status===:kept || push!(changed,(1,c.tag))
    end
    fmatmap=Dict{Tuple{Int,Int},UInt64}()
    for (key,kid) in matmap
        key in changed && continue
        entry=get(kernel.shape_tags,kid,nothing)
        (entry===nothing || entry in gone) && continue
        fmatmap[key]=kid
    end
    splitpieces=Set{Int}()
    for nf in values(split_of)
        union!(splitpieces,nf)
    end
    # 9. staging, in `_multiBind`'s order
    pub=_ModelOCCBooleanPub(caller,kernel,sm,fmatmap,maxima,kernel.next_shape,
        Dict{UInt64,_ModelOCCShape}(),Tuple{Int,Int,UInt64}[],
        Dict{Tuple{Int,Int},UInt64}(),Dict{Tuple{Int,Int},Int}(),
        Dict{Tuple{Int,Int},Int}(),nothing,nothing)
    pub.desired[_LD_USE_ORDER]=0
    # internal vertices (and a solid's internal edges) are bound in the
    # later sweeps: held back from the face and solid staging
    stash=Dict{Tuple{Int,Int},Vector{NTuple{2,Int}}}()
    for (key,lst) in collect(sm.embeds)
        keepd=key[1]==3 ? 2 : 1
        held=NTuple{2,Int}[x for x in lst if x[1]<keepd]
        isempty(held) && continue
        stash[key]=held
        sm.embeds[key]=NTuple{2,Int}[x for x in lst if x[1]>=keepd]
    end
    for c in curves
        c.status===:rebind && _model_occ_boolean_edge!(pub,c.tag,caller;
                                                      rebind=c.tag)
    end
    for f in hf
        (f in touchedF && haskey(kernel.bindings,(2,f))) &&
            (pub.desired[(2,f)]=f)
    end
    for f in internal_rebind
        pub.desired[(2,f)]=f
    end
    # `_multiBind`: an entity rebound 1:1 is bound before it without its
    # sub-shapes, so a rebound solid's faces come in the face sweep and a
    # rebound face's edges in the edge sweep; fresh solids bind recursively
    # in the solid sweep
    rebound_v(v)=!((3,v) in rebuilt) ||
        any(e->e==(3,v) && maps_hi[e]==[(3,v)],keys(maps_hi))
    for v in hv
        (v in touchedV && !rebound_v(v)) || continue
        _ld_stage_solid!(pub,v,group,!(v in boundary_changed),caller)
    end
    for v in keys(fedges)
        push!(built,v)
    end
    fmode(f)=f in splitpieces ? :revsplit : f in built ? :zigzag : :chain
    for f in hf
        (f in touchedF && !haskey(pub.desired,(2,f))) || continue
        _ld_face!(pub,f,group,fmode(f),caller)
    end
    for v in hv
        (v in touchedV && rebound_v(v)) || continue
        for sl in sm.volumes[v], sf in sm.surface_loops[sl]
            _ld_face!(pub,abs(sf),group,:rev,caller)
        end
        for (d,s) in get(sm.embeds,(3,v),())
            (d==2 && !haskey(pub.desired,(2,s))) &&
                _ld_face!(pub,s,group,:zigzag,caller)
        end
    end
    # Visit the operands in order, including the pieces of a split curve
    # before a later intact curve. A split piece already bound as a face
    # boundary appears in its operand map but not in this sweep.
    curve_results=Int[]
    for c in curves, pc in c.pieces
        bound=haskey(pub.ids,(1,pc))
        bound || _model_occ_boolean_edge!(pub,pc,caller)
        (bound && c.status===:split) || push!(curve_results,pub.ktags[(1,pc)])
    end
    edge_sweep=length(pub.planned)+1
    for f in hf
        (f in touchedF && haskey(pub.desired,(2,f))) &&
            _ld_face!(pub,f,group,fmode(f),caller)
    end
    for f in internal_rebind
        _ld_face!(pub,f,group,:zigzag,caller)
    end
    for (key,lst) in stash, (d,t) in lst
        d==1 && (haskey(pub.ids,(1,t)) || _model_occ_boolean_edge!(pub,t,caller))
    end
    vertex_sweep=length(pub.planned)+1
    for p in loP
        q=get(lomerge,p,p)
        haskey(sm.points,q) && _model_occ_boolean_vertex_finalize!(pub,q)
    end
    for c in curves, pc in c.pieces, x in sm.curves[pc]
        _model_occ_boolean_vertex_finalize!(pub,x)
    end
    for (key,lst) in stash, (d,t) in lst
        d==0 && _model_occ_boolean_vertex_finalize!(pub,t)
    end
    sweep_end=length(pub.planned)
    for v in hv
        (v in touchedV && rebound_v(v)) &&
            _ld_stage_solid!(pub,v,group,!(v in boundary_changed),caller)
    end
    # the held-back internal shapes join their staged hosts
    for (key,lst) in stash
        hid=get(pub.ids,key,UInt64(0))
        (hid!=0 && haskey(pub.staged,hid) && !haskey(kernel.shapes,hid)) ||
            continue
        sh=pub.staged[hid]
        internal=collect(UInt64,get(sh.geometry,:internal,UInt64[]))
        for (d,t) in lst
            id=pub.ids[(d,t)]
            id in internal || push!(internal,id)
        end
        pub.staged[hid]=_ModelOCCShape(sh.dimension,
            merge(sh.geometry,(internal=internal,)),sh.children)
    end
    fresh_ids=Set{UInt64}(id for (_,_,id) in pub.planned
                          if !haskey(kernel.shapes,id))
    _ld_restamp_vertex_uv!(pub,hostmerge)
    # 10. kernel: unbind, then bind the staged shapes
    for id in unbind
        _model_occ_unbind!(kernel,id,true)
    end
    for (dim,ktag,id) in pub.planned
        _model_occ_bind_shape!(kernel,dim,ktag,id,pub.staged[id])
    end
    isempty(pub.planned) ||
        (kernel.next_shape=max(kernel.next_shape,pub.next_id))
    _model_occ_collect_shapes!(kernel)
    # 11. output dim-tags and the operand map
    tagof=Dict{UInt64,Int}()
    for (_,ktag,id) in pub.planned
        tagof[id]=ktag
    end
    final(d,s)=begin
        id=get(pub.ids,(d,s),UInt64(0))
        id==0 ? s : get(tagof,id,get(kernel.shape_tags,id,(d,s))[2])
    end
    out=Tuple{Int,Int}[]
    for v in hv
        push!(out,(3,v))
    end
    for f in hf
        dt=(2,final(2,f))
        dt in out || push!(out,dt)
    end
    # a rebound solid's faces are bound (and listed) in the face sweep
    for v in hv
        (v in touchedV && rebound_v(v)) || continue
        for sl in sm.volumes[v], sf in sm.surface_loops[sl]
            dt=(2,final(2,abs(sf)))
            dt in out || push!(out,dt)
        end
    end
    # edges and vertices: the operands kept or rebound at their tags, and
    # what the edge and vertex sweeps bind new
    for t in curve_results
        push!(out,(1,t))
    end
    for k in edge_sweep:vertex_sweep-1
        dim,ktag,id=pub.planned[k]
        (dim==1 && id in fresh_ids) || continue
        dt=(1,ktag)
        dt in out || push!(out,dt)
    end
    for p in loP
        q=get(lomerge,p,p)
        final(0,q)==p && push!(out,(0,p))
    end
    # Gmsh stops listing results below the lowest operand dimension.
    # A rebound curve may still need its endpoints bound in this sweep.
    if any(e->first(e)==0,in_dt)
        for k in vertex_sweep:sweep_end
            dim,ktag,id=pub.planned[k]
            (dim==0 && id in fresh_ids) || continue
            dt=(0,ktag)
            dt in out || push!(out,dt)
        end
    end
    out_map=Vector{Tuple{Int,Int}}[]
    for (d,t) in in_dt
        lst=Tuple{Int,Int}[]
        if d>=2
            for (dd,tt) in get(maps_hi,(d,t),Tuple{Int,Int}[])
                if dd==2 && haskey(split_of,tt)
                    for nf in split_of[tt]
                        push!(lst,(2,final(2,nf)))
                    end
                else
                    push!(lst,(dd,tt))
                end
            end
        elseif d==1
            k=findfirst(c->c.tag==t,curves)
            if k===nothing
                haskey(kernel.bindings,(1,t)) && push!(lst,(1,t))
            else
                for pc in curves[k].pieces
                    push!(lst,(1,curves[k].status===:split ? final(1,pc) : t))
                end
            end
        else
            # Coincident point operands share the surviving point's image.
            # A vertex renumbered along with a rebound edge has no image.
            q=get(lomerge,t,t)
            (haskey(sm.points,q) && final(0,q)==q) && push!(lst,(0,q))
        end
        push!(out_map,lst)
    end
    return out,out_map
end

ebox_get(ebox,sm,e,tol,caller)=get!(()->_ld_curve_box(sm,e,tol,caller),ebox,e)

# A tensor face's record keeps the parameters of its corner vertices
# (`vertex_uv`) by vertex tag. A face published afresh has its vertices
# renumbered: the parameters move to their new tags (a host vertex taken
# by an operand vertex hands them over), and the vertices it no longer has
# lose theirs. Kept stale, a new vertex reusing an old corner's tag read
# that corner's parameters (`reparametrize_on_surface` of the piercing
# vertex of a line through a B-spline surface returned (0,1), and the
# surface mesher found the vertex off the face).
function _ld_restamp_vertex_uv!(pub::_ModelOCCBooleanPub,
                                hostmerge::Dict{Int,Int})
    sm=pub.sm;kernel=pub.kernel
    tagof=Dict{UInt64,Int}()
    for (dim,ktag,id) in pub.planned
        dim==0 && (tagof[id]=ktag)
    end
    for ((d,s),id) in pub.ids
        (d==2 && haskey(pub.staged,id) && !haskey(kernel.shapes,id)) || continue
        sh=pub.staged[id];g=sh.geometry.geometry
        hasproperty(g,:vertex_uv) || continue
        verts=Set{Int}()
        for l in get(sm.surfaces,s,Int[]), sc in sm.loops[l]
            a,b=sm.curves[abs(sc)];push!(verts,a);push!(verts,b)
        end
        vuv=empty(g.vertex_uv)
        for (p,uv) in g.vertex_uv
            q=get(hostmerge,p,p)
            q in verts || continue
            vid=get(pub.ids,(0,q),UInt64(0))
            t=get(tagof,vid,0)
            if t==0
                entry=get(kernel.shape_tags,vid,nothing)
                entry===nothing || (t=entry[2])
            end
            t==0 || (vuv[t]=uv)
        end
        pub.staged[id]=_ModelOCCShape(2,merge(sh.geometry,
            (geometry=merge(g,(vertex_uv=vuv,)),)),sh.children)
    end
    return nothing
end

# Stage the edges of face `f` in the order a fresh binding numbers them, as
# Gmsh 4.15.2 shows it. A face that only gains vertices or split boundary
# edges is OpenCASCADE's draft face: its wires keep their stored order with
# each split edge's pieces together in parameter order, `:rev` for a
# solid's face (the first edge, then the rest backwards) and `:chain` for
# a sheet (the wire as it runs, each edge numbering its vertices in its own
# direction). A face the builder rebuilds around new edges walks its new
# wires: `:revsplit` for a piece of a split face (`:rev` without the
# groups), `:zigzag` for a free face holding new internal edges (the first,
# the last, the second, the one before the last, ...). `group` maps a
# piece to its siblings.
function _ld_prestage_face_edges!(pub::_ModelOCCBooleanPub,f::Int,
                                  group::Dict{Int,Vector{Int}},
                                  mode::Symbol,caller)
    sm=pub.sm
    haskey(pub.ids,(2,f)) && return nothing
    _model_occ_boolean_reuse(pub,2,f)!=0 && return nothing
    for (index,l) in enumerate(sm.surfaces[f])
        signed=sm.loops[l]
        seq=index>1 ? Int[-s for s in Iterators.reverse(signed)] : signed
        units=Vector{Vector{Int}}()
        grouped=mode===:rev || mode===:chain
        for x in seq
            g=grouped ? get(group,abs(x),nothing) : nothing
            if g!==nothing && !isempty(units) && abs(units[end][1]) in g
                push!(units[end],x)
            else
                push!(units,Int[x])
            end
        end
        # a group split across the wire's start joins its tail
        if length(units)>1 && grouped
            g=get(group,abs(units[1][1]),nothing)
            if g!==nothing && abs(units[end][1]) in g
                prepend!(units[1],units[end]);pop!(units)
            end
        end
        order=units
        if (mode===:rev || mode===:revsplit) && length(units)>2
            order=vcat(units[1:1],reverse(units[2:end]))
        elseif mode===:zigzag && length(units)>2
            order=Vector{Vector{Int}}()
            i=1;j=length(units)
            while i<=j
                push!(order,units[i]);i<j && push!(order,units[j])
                i+=1;j-=1
            end
        end
        own=mode===:chain
        for u in order
            g=grouped ? get(group,abs(u[1]),nothing) : nothing
            if g===nothing
                _model_occ_boolean_edge!(pub,abs(u[1]),caller;
                                         rev=!own && u[1]<0)
            else
                sgn=Dict{Int,Bool}(abs(x)=>x<0 for x in u)
                for p in g
                    haskey(sgn,p) &&
                        _model_occ_boolean_edge!(pub,p,caller;rev=!own && sgn[p])
                end
            end
        end
    end
    return nothing
end

function _ld_face!(pub::_ModelOCCBooleanPub,f::Int,group::Dict{Int,Vector{Int}},
                   mode::Symbol,caller)
    isempty(pub.sm.surfaces[f]) && return _ld_natural_face!(pub,f,caller)
    mode===:chain && _ld_draft_wire_start!(pub.sm,f,group)
    _ld_prestage_face_edges!(pub,f,group,mode,caller)
    return _model_occ_boolean_face!(pub,f,caller;
        stored_rev=mode===:rev || mode===:revsplit)
end

# A draft face's outer wire made of one split closed edge runs from the
# edge's own vertex, as the draft face rebuilds it from the pieces in
# order: Gmsh lists a disk split at angle 2 as [0,2] then [2,2pi]. (The
# face builder's wire starts at the first cut; `_ld_split_curve!` lays it
# out so. A hole keeps that start: Gmsh lists an annulus whose hole circle
# is split at angle 1 as 1, -[0,1], -[1,2pi].)
function _ld_draft_wire_start!(sm::GeoModel,f::Int,group::Dict{Int,Vector{Int}})
    for l in sm.surfaces[f][1:min(1,end)]
        seq=sm.loops[l]
        g=get(group,abs(seq[1]),nothing)
        (g!==nothing && length(seq)==length(g) &&
         all(x->x>0 && x in g,seq)) || continue
        k=findfirst(==(g[1]),seq)
        k==1 || (sm.loops[l]=vcat(seq[k:end],seq[1:k-1]))
    end
    return nothing
end

# A face without wires (a BREP natural face) staged with its record and its
# internal vertices and edges. `_model_occ_boolean_face!` orients a plane
# record by its outer wire, which such a face does not have.
function _ld_natural_face!(pub::_ModelOCCBooleanPub,f::Int,caller)
    key=(2,f)
    haskey(pub.ids,key) && return pub.ids[key]
    desired=get(pub.desired,key,0)
    kid=desired<=0 ? _model_occ_boolean_reuse(pub,2,f) : UInt64(0)
    if kid!=0
        t=_model_occ_boolean_alias(pub,2,f)
        _model_occ_boolean_keep!(pub,2,t,kid)
        pub.ids[key]=kid;pub.ktags[key]=t
        return kid
    end
    internal=UInt64[]
    for (d,e) in get(pub.sm.embeds,key,())
        d==0 && push!(internal,_model_occ_boolean_vertex!(pub,e,caller))
        d==1 && push!(internal,_model_occ_boolean_edge!(pub,e,caller))
    end
    g=pub.sm.surface_geometry[f]
    if haskey(g,:pcurves)
        # the traces of its internal edges, keyed by their kernel tags
        pcs=Dict{Int,NamedTuple}()
        for (ct,pc) in g.pcurves
            _model_occ_boolean_edge!(pub,ct,caller)
            pcs[pub.ktags[(1,ct)]]=_model_occ_boolean_shift_pc(pub,ct,
                _brep_pc_slot(pc))
        end
        g=merge(g,(pcurves=pcs,))
    end
    record=(kind=get(pub.sm.surface_types,f,:plane),geometry=g)
    isempty(internal) || (record=merge(record,(internal=internal,)))
    id=_model_occ_boolean_id!(pub)
    tag=desired<=0 ? _model_occ_boolean_tag!(pub,2) : desired
    pub.staged[id]=_ModelOCCShape(2,record,UInt64[])
    push!(pub.planned,(2,tag,id))
    pub.ids[key]=id;pub.ktags[key]=tag
    return id
end

# A host solid published afresh at its own tag: its shells with the stored
# face orientations, its internal faces; the primitive encoding stays only
# when its boundary did not change.
function _ld_stage_solid!(pub::_ModelOCCBooleanPub,v::Int,
                          group::Dict{Int,Vector{Int}},keep_primitive::Bool,
                          caller)
    sm=pub.sm
    children=UInt64[]
    for sl in sm.volumes[v]
        uses=Tuple{UInt64,Bool}[]
        for sf in sm.surface_loops[sl]
            fid=_ld_face!(pub,abs(sf),group,:rev,caller)
            push!(uses,(fid,sf<0))
        end
        id=_model_occ_boolean_id!(pub)
        tag=_model_occ_boolean_tag!(pub,-2)
        pub.staged[id]=_ModelOCCShape(-2,(uses=uses,),
            UInt64[u[1] for u in uses])
        push!(pub.planned,(-2,tag,id))
        push!(children,id)
    end
    geometry=(kind=:solid,)
    if keep_primitive
        rec=get(sm.cylinders,v,nothing)
        if rec!==nothing
            geometry=(kind=:solid,primitive=(occ=:cylinder,record=rec))
        else
            rec=get(sm.spheres,v,nothing)
            if rec!==nothing
                geometry=(kind=:solid,primitive=(occ=:sphere,record=rec))
            else
                rec=get(sm.cones,v,nothing)
                rec===nothing ||
                    (geometry=(kind=:solid,primitive=(occ=:cone,record=rec)))
            end
        end
    end
    internal=UInt64[]
    for (d,s) in get(sm.embeds,(3,v),())
        d==2 && push!(internal,_ld_face!(pub,s,group,:zigzag,caller))
    end
    isempty(internal) || (geometry=merge(geometry,(internal=internal,)))
    id=_model_occ_boolean_id!(pub)
    pub.staged[id]=_ModelOCCShape(3,geometry,children)
    push!(pub.planned,(3,v,id))
    pub.ids[(3,v)]=id
    return id
end
