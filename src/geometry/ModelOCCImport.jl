# `occ.importShapes` / `OCC_Internals::importShapes` — ISO-10303-21 STEP
# solids imported as native OCC records (points/lines/wires/plane
# faces/shells/volumes) rather than the triangulated `import_step`
# meshes. The BRep module supplies the parser and the face/bound/edge
# graph walk; this file converts each closed shell's rings into shared
# vertex/edge entities — identical vertices and edges publish once, so
# the shell validator's two-surface-per-curve rule holds by
# construction.
#
# Two face paths share one per-solid dedupe state: fully straight-edged
# faces on `PLANE` or untyped `FACE` surfaces keep the vertex-ring
# assembly (identical output to earlier revisions); every other face
# takes the structural walk below — ORIENTED_EDGE uses on shared
# EDGE_CURVE entities materialize as native OCC records (line, circle,
# ellipse, degenerate, NURBS `copied_curve`), STEP surfaces become
# plane/cylinder/cone/sphere/torus/tensor_bspline records, and each
# bound wires through `_occ_wire_from_uses!` so the loop-validity
# certificate's <3-edge rejection still applies to degenerate straight
# loops while a legal two-edge curved loop imports intact. Pcurves are
# projected onto the stored face record and shifted into the wire's
# unwrapped uv window; STEP `SEAM_CURVE`/`SURFACE_CURVE` wrappers resolve
# to their innermost geometry.

# The OCC reader needs model-space lengths in millimetres *before* vertex
# welding, edge parametrization and trim projection. Give each representation
# a view of the parsed entities in its own units. Only spatial points (also
# spline poles) and analytic radii carry length here. Cones use the declared
# plane-angle unit. Directions, weights and knots stay in their original units.
struct _OCCStepGeometry
    entities::Dict{Int,BRep.StepEntity}
    factor::Float64
    angle::Float64
end
function Base.get(view::_OCCStepGeometry,id,default)
    entity=get(view.entities,id,nothing)
    entity===nothing && return default
    args=entity.args
    if entity.kind=="CARTESIAN_POINT" && !isempty(args) &&
            args[end] isa Vector && length(args[end])==3
        args=copy(args)
        all(x->x isa Real && !(x isa Bool),args[end]) || throw(ArgumentError(
            "OCC.importShapes: malformed STEP point #$id"))
        point=Float64[x*view.factor for x in args[end]]
        all(isfinite,point) || throw(ArgumentError(
            "OCC.importShapes: STEP unit conversion produced nonfinite coordinates"))
        args[end]=point
        return BRep.StepEntity(entity.id,entity.kind,args)
    end
    return entity
end
function _occ_step_geometry(entities,factors,id)
    factor,angle=get(factors,id,(1.0,1.0))
    return factor==1.0 && angle==1.0 ? entities : _OCCStepGeometry(entities,factor,angle)
end

# Solid-level dedupe state: vertex positions → point tags, unordered
# vertex-tag pairs → (line id, stored stop tag).
struct _OCCImportDedupe
    ppos::Vector{NTuple{3,Float64}}
    ptag::Vector{Int}
    edge::Dict{NTuple{2,Int},Tuple{UInt64,Int}}
end
_OCCImportDedupe()=_OCCImportDedupe(NTuple{3,Float64}[],Int[],
                                   Dict{NTuple{2,Int},Tuple{UInt64,Int}}())

function _occ_import_point!(m,d:: _OCCImportDedupe,p)
    for i in eachindex(d.ppos)
        _model_occ_vertices_coincide(d.ppos[i],p) && return d.ptag[i]
    end
    t=_model_occ_add_point!(m,p[1],p[2],p[3])
    push!(d.ppos,p); push!(d.ptag,t)
    return t
end

# One ring (ordered positions, no duplicated closing point) → wire tag.
# `flip` winds the loop backwards (hole wires are consumed CW relative
# to the face normal by `add_plane_surface` convention checks — STEP
# bounds already carry the correct orientation so `flip` stays false).
function _occ_import_wire!(m,d,kernel,ring,flip,caller)
    verts=[_occ_import_point!(m,d,p) for p in ring]
    uses=Tuple{UInt64,Bool}[]
    K=length(verts)
    for j in 1:K
        a,b=verts[j],verts[mod1(j+1,K)]
        key=a<b ? (a,b) : (b,a)
        eu=get(d.edge,key,nothing)
        if eu===nothing
            et=_model_occ_add_line!(m,a,b)
            eu=(kernel.bindings[(1,et)],b)
            d.edge[key]=eu
        end
        rev=eu[2]!=b
        push!(uses,flip ? (eu[1],!rev) : (eu[1],rev))
    end
    flip && (uses=reverse(uses))
    return _occ_wire_from_uses!(m,uses,caller)
end

# ── structural STEP→OCC conversion ──────────────────────────────────────────
#
# Per-solid state for the structural path. STEP topology identities map
# straight onto OCC entities — `vert_map`/`edge_map` hold the shared
# shape ids the shell validator's two-use rule needs; `d.edge` is the
# ring path's line-edge dedupe keyed by vertex tags so a straight edge
# shared between a ring-routed face and a structural face still binds
# once.
# `pieces` has the edges into which the seam of a face parted an edge.
struct _OCCImportStructural
    vert_map::Dict{Int,UInt64}
    edge_map::Dict{Int,Tuple{UInt64,Bool}}
    pieces::Dict{UInt64,Vector{UInt64}}
end
_OCCImportStructural()=_OCCImportStructural(Dict{Int,UInt64}(),
    Dict{Int,Tuple{UInt64,Bool}}(),Dict{UInt64,Vector{UInt64}}())

# STEP VERTEX_POINT → OCC vertex shape id. Dedupe by entity id first,
# then by position against the ring path's table so unwelded-but-
# coincident files still share topology.
function _occ_import_vertex_id!(m,d,st,entities,ref,caller)
    ent=BRep._deref_entity(entities,ref)
    (ent!==nothing &&
     (ent.kind=="VERTEX_POINT" || ent.kind=="CARTESIAN_POINT")) ||
        throw(ArgumentError(
            "$caller: $(ref) does not resolve to a STEP vertex"))
    hit=get(st.vert_map,ent.id,nothing)
    hit!==nothing && return hit
    p=BRep._step_vertex_point(entities,ref)
    p===nothing && throw(ArgumentError(
        "$caller: VERTEX_POINT #$(ent.id) has unresolvable geometry"))
    tag=_occ_import_point!(m,d,p)
    id=_occ_import_bound_vertex!(m,tag,caller)
    st.vert_map[ent.id]=id
    return id
end

# Tag → bound OCC vertex id (points may already exist in the kernel).
function _occ_import_bound_vertex!(m,tag,caller)
    id=get(m.occ_kernel.bindings,(0,tag),nothing)
    id===nothing && throw(ArgumentError(
        "$caller: internal — OCC Point[$tag] missing after add_point"))
    return id
end

# AXIS2_PLACEMENT_3D → (location, axis, X, Y). Without a second direction, or with one
# along the axis, the frame is the one that OpenCASCADE gives the axis.
function _occ_import_placement(entities,ent,caller)
    refs=BRep._step_axis2_refs(ent)
    loc=BRep._deref_point(entities,refs[1])
    loc===nothing && throw(ArgumentError("$caller: invalid STEP placement location"))
    z=BRep._deref_direction(entities,refs[2])
    z===nothing && (z=(0.0,0.0,1.0))
    n=BRep._brep_vunit(z,caller)
    x=BRep._deref_direction(entities,refs[3])
    (x===nothing || _occ_modulus(BRep._brep_vcross(n,x))<=1e-12*_occ_modulus(x)) &&
        return loc,n,_occ_ax2_frame(n)...
    X=BRep._brep_ortho(x,n,caller)
    return loc,n,X,BRep._brep_vcross(n,X)
end

# Reverse a NURBSCurve (a TRIMMED_CURVE against its basis curve): knot mirror
# and poles and weights in the other order, as `_occ_reversed_pcurve` does.
function _occ_import_reverse_nurbs(curve)
    T=curve.knots[1]+curve.knots[end]
    return NURBS.NURBSCurve(curve.degree,
        T .- reverse(curve.knots),reverse(curve.controls),
        reverse(curve.weights))
end

# Azimuth of `p` about the conic frame — used to seed circle/ellipse
# edge ranges from their endpoint vertices. `rx`/`ry` scale the frame
# for the ellipse's eccentric angle (circles pass 1.0).
function _occ_import_theta(g,p;rx=1.0,ry=1.0)
    d=BRep._brep_vsub(p,g.center)
    return _gm_atan2(BRep._brep_vdot(d,g.Y)/ry,
                     BRep._brep_vdot(d,g.X)/rx)
end

# EDGE_CURVE → (edge shape id, align). `st.edge_map` dedupes shared
# STEP entities; `align` reports whether the bound edge's stored
# direction agrees with STEP's `vertex_start → vertex_end`. An edge runs
# along its curve, as in OpenCASCADE: with `same_sense` `.F.` from the end
# vertex to the start vertex. A line edge reused from the ring path runs as
# it was stored there.
function _occ_import_step_edge!(m,d,st,entities,eref,curvekinds,caller)
    kernel=m.occ_kernel
    ec=BRep._deref_entity(entities,eref)
    (ec!==nothing && ec.kind=="EDGE_CURVE") || throw(ArgumentError(
        "$caller: $(eref) does not resolve to an EDGE_CURVE"))
    hit=get(st.edge_map,ec.id,nothing)
    hit!==nothing && return hit
    length(ec.args)>=4 || throw(ArgumentError(
        "$caller: EDGE_CURVE #$(ec.id) is truncated"))
    sense=length(ec.args)>=5 ? BRep._brep_enum(ec.args[5]) : nothing
    sense===nothing && (sense=true)
    first_ref,last_ref=sense ? (ec.args[2],ec.args[3]) : (ec.args[3],ec.args[2])
    pa=BRep._step_vertex_point(entities,first_ref)
    pb=BRep._step_vertex_point(entities,last_ref)
    (pa===nothing || pb===nothing) && throw(ArgumentError(
        "$caller: EDGE_CURVE #$(ec.id) has unresolvable vertex geometry"))
    va=_occ_import_vertex_id!(m,d,st,entities,first_ref,caller)
    vb=_occ_import_vertex_id!(m,d,st,entities,last_ref,caller)
    closed=_model_occ_vertices_coincide(pa,pb)
    curve=BRep._step_curve_base(entities,
        BRep._deref_entity(entities,ec.args[4]),0)
    curve===nothing && throw(ArgumentError(
        "$caller: EDGE_CURVE #$(ec.id) has unresolvable geometry"))
    geometry=kind=nothing
    if closed && curve.kind=="LINE"
        # A LINE cannot be a closed edge — this is a degenerate (pole)
        # edge; the uv connector lands at face-bind time.
        geometry=(occ=:degenerate,t0=0.0,t1=_OCC_TWO_PI)
        kind=:degenerate
    elseif curve.kind=="LINE"
        atag=_occ_import_point!(m,d,pa); btag=_occ_import_point!(m,d,pb)
        key=atag<btag ? (atag,btag) : (btag,atag)
        prev=get(d.edge,key,nothing)
        if prev!==nothing
            # A straight edge shared with a ring-routed face — reuse it
            # so the shell validator sees one edge, two faces. The ring
            # path's stored stop vertex decides `align`.
            entry=(prev[1],(prev[2]==btag)==sense)
            st.edge_map[ec.id]=entry
            return entry
        end
        delta=BRep._brep_vsub(pb,pa); len=BRep._brep_vdot(delta,delta)
        len>0 || throw(ArgumentError(
            "$caller: EDGE_CURVE #$(ec.id) has coincident endpoints"))
        len=sqrt(len)
        geometry=(occ=:line,origin=pa,
                  dir=BRep._brep_vunit(delta,caller),
                  t0=0.0,t1=len)
        kind=:line
    elseif curve.kind=="CIRCLE"
        C,n,X,Y,r=_occ_import_conic(entities,curve,caller)
        g=(center=C,X=X,Y=Y)
        ta=_occ_import_theta(g,pa); tb=_occ_import_theta(g,pb)
        if closed
            tb=ta+_OCC_TWO_PI
        else
            dth=mod(tb-ta,_OCC_TWO_PI)
            dth<1e-9 && (dth=_OCC_TWO_PI)
            tb=ta+dth
        end
        geometry=(occ=:circle,center=C,X=X,Y=Y,n=n,r=r,t0=ta,t1=tb)
        kind=:circle
    elseif curve.kind=="ELLIPSE"
        C,n,X,Y,r1r2=_occ_import_conic(entities,curve,caller;r2=true)
        rx,ry=r1r2
        g=(center=C,X=X,Y=Y)
        ta=_occ_import_theta(g,pa;rx=rx,ry=ry)
        tb=_occ_import_theta(g,pb;rx=rx,ry=ry)
        if closed
            tb=ta+_OCC_TWO_PI
        else
            dth=mod(tb-ta,_OCC_TWO_PI)
            dth<1e-9 && (dth=_OCC_TWO_PI)
            tb=ta+dth
        end
        geometry=(occ=:ellipse,center=C,X=X,Y=Y,n=n,rx=rx,ry=ry,
                  t0=ta,t1=tb)
        kind=:ellipse
    else
        nc=BRep._step_nurbs_curve(curve,entities)
        nc===nothing && throw(ArgumentError(
            "$caller: EDGE_CURVE #$(ec.id) uses $(curve.kind) — only " *
            "LINE/CIRCLE/ELLIPSE/B_SPLINE curves import currently"))
        cv=_ModelOCCNURBSCurve(:bspline,nc)
        # The curve's domain is [u_(p+1), u_(m-p)]: an unclamped (closed or
        # periodic) knot vector extends past it on both sides.
        lo,hi=_model_occ_curve_bounds(cv)
        if closed
            t0,t1=lo,hi
        else
            t0=_model_occ_curve_project(cv,pa,lo,hi)[1]
            t1=_model_occ_curve_project(cv,pb,lo,hi)[1]
            t1>t0 || throw(ArgumentError(
                "$caller: EDGE_CURVE #$(ec.id) vertex parameters do not " *
                "order along its B-spline"))
        end
        geometry=(occ=:copied_curve,curve=cv,t0=t0,t1=t1)
        kind=:copied_curve
    end
    allocated=_model_occ_next_tag(kernel,1,-1,caller)
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,1,allocated,id,
        _ModelOCCShape(1,(kind=kind,geometry=geometry),UInt64[va,vb]))
    kernel.next_shape=id+UInt64(1)
    st.edge_map[ec.id]=(id,sense)
    if kind===:line
        atag=_model_occ_shape_tag(kernel,va,caller)
        btag=_model_occ_shape_tag(kernel,vb,caller)
        key=atag<btag ? (atag,btag) : (btag,atag)
        d.edge[key]=(id,btag)
    end
    return (id,sense)
end

# CIRCLE/ELLIPSE record → (center, axis, X, Y, radius(es)). `r2=true`
# reads the ellipse's two radii.
function _occ_import_conic(entities,curve,caller;r2=false)
    refs=[a for a in curve.args if a isa Tuple && a[1]===:ref]
    plc=isempty(refs) ? nothing : BRep._deref_entity(entities,refs[1])
    (plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D") || throw(
        ArgumentError(
            "$caller: $(curve.kind) #$(curve.id) lacks an " *
            "AXIS2_PLACEMENT_3D"))
    C,n,X,Y=_occ_import_placement(entities,plc,caller)
    nums=[Float64(a) for a in curve.args if a isa Real]
    length(nums)>=(r2 ? 2 : 1) || throw(ArgumentError(
        "$caller: $(curve.kind) #$(curve.id) is missing its radii"))
    if entities isa _OCCStepGeometry
        nums[1]*=entities.factor
        # A cone's second parameter is its semi-angle.
        r2 && (nums[2]*=curve.kind=="CONICAL_SURFACE" ? entities.angle : entities.factor)
        all(isfinite,nums) || throw(ArgumentError(
            "$caller: STEP unit conversion produced nonfinite radii"))
    end
    r2 && return (C,n,X,Y,(nums[1],nums[2]))
    return C,n,X,Y,nums[1]
end

# STEP EDGE_LOOP → `uses` in traversal order. `flip` inverts the whole
# bound (`.F.` bound flag — traversed backwards with each use flipped),
# matching `_step_loop_ring`'s `reverse!(ring)` on the vertex path.
function _occ_import_loop_uses(m,d,st,entities,loop,sense,curvekinds,
                               caller)
    kernel=m.occ_kernel
    loop.kind=="EDGE_LOOP" || throw(ArgumentError(
        "$caller: $(loop.kind) #$(loop.id) — only EDGE_LOOP bounds " *
        "import on curved faces"))
    i=BRep._skip_name(loop.args)
    length(loop.args)>=i || throw(ArgumentError(
        "$caller: EDGE_LOOP #$(loop.id) is truncated"))
    refs=loop.args[i]
    refs isa Vector || throw(ArgumentError(
        "$caller: EDGE_LOOP #$(loop.id) member list is malformed"))
    uses=Tuple{UInt64,Bool}[]
    allstraight=true
    for r in refs
        oe=BRep._deref_entity(entities,r)
        (oe!==nothing && oe.kind=="ORIENTED_EDGE") || throw(ArgumentError(
            "$caller: EDGE_LOOP #$(loop.id) member is not an ORIENTED_EDGE"))
        ecref=nothing; eflag=true
        for a in oe.args
            a isa Tuple && a[1]===:ref && (ecref=a)
            flag=BRep._brep_enum(a); flag===nothing || (eflag=flag)
        end
        ecref===nothing && throw(ArgumentError(
            "$caller: ORIENTED_EDGE #$(oe.id) has no edge reference"))
        eid,align=_occ_import_step_edge!(m,d,st,entities,ecref,
                                         curvekinds,caller)
        ec=BRep._deref_entity(entities,ecref)
        cv=BRep._deref_entity(entities,ec.args[4])
        allstraight &= BRep._step_straight_edge(entities,cv,0,curvekinds)
        rev=eflag!=align
        pieces=_occ_import_pieces(st,eid)
        append!(uses,[(piece,rev) for piece in (rev ? Iterators.reverse(pieces) : pieces)])
    end
    sense || (uses=reverse([(eid,!rev) for (eid,rev) in uses]))
    # The vertex-ring certificate, kept verbatim for straight loops: a
    # boundary of fewer than three straight, open edges is invalid. A
    # curved loop of one or two edges is legal STEP topology — the
    # loop-closure check below still applies.
    if length(uses)<3
        allself=all(uses) do (eid,_)
            a,b=kernel.shapes[eid].children; a==b
        end
        (allstraight && !allself) && throw(ArgumentError(
            "$caller: face boundary loop has fewer than three edges"))
    end
    return uses
end

# Endpoint-continuity check on one wired `uses` list: each traversal
# must end where the next begins, within the confusion tolerance.
function _occ_import_check_chain(kernel,uses,caller)
    pos(id)=kernel.shapes[id].geometry.point
    n=length(uses)
    n>0 || return
    for i in 1:n
        eid,rev=uses[i]; a,b=kernel.shapes[eid].children
        stop=rev ? a : b
        eid2,rev2=uses[mod1(i+1,n)]; a2,b2=kernel.shapes[eid2].children
        start=rev2 ? b2 : a2
        _occ_modulus(_occ3_sub(pos(stop),pos(start)))<=_OCC_CONFUSION*10 ||
            throw(ArgumentError(
                "$caller: face boundary edges do not form an ordered " *
                "closed chain"))
    end
    return nothing
end

# Whether every trace of a face runs along a side of the box from `lo` to `hi`.
# Only then the face has the whole box: a disk inside it touches all sides too.
function _occ_traces_on_box(pcurves,ranges,lo,hi)
    on(pc,(t0,t1))=any(((1,lo[1]),(1,hi[1]),(2,lo[2]),(2,hi[2]))) do (axis,side)
        near=1e-9*max(hi[axis]-lo[axis],abs(side))
        all(i->abs(_occ_pcurve_d0(pc,t0+(t1-t0)*i/8)[axis]-side)<=near,0:8)
    end
    return all(((tag,entry),)->all(pc->pc===nothing || on(pc,ranges[abs(tag)]),(entry.fwd,entry.rev)),pcurves)
end

# On which side of its range of v a sphere or a cone runs together in the point
# `P`: -1 at the lower end, 1 at the upper end, 0 when it does not.
function _occ_pole_side(face_g,P)
    get(face_g,:occ,nothing) in (:sphere,:cone) || return 0
    rel=P.-face_g.center;h=_dot3(rel,face_g.axis)
    size=face_g.occ===:sphere ? face_g.radius : max(face_g.r1,face_g.r2)
    hypot(_dot3(rel,face_g.X),_dot3(rel,face_g.Y))<=1e-7size || return 0
    face_g.occ===:sphere && return h<0 ? -1 : 1
    return face_g.r1<=1e-7size ? -1 : face_g.r2<=1e-7size ? 1 : 0
end
# The angle at which an edge leaves a pole at its parameter `t`, in the
# direction of its parameter or, with `away=-1.0`, against it.
function _occ_pole_angle(face_g,edge,t,away)
    direction=away.*_occ_brep_edge_d2(edge,t)[2]
    return atan(_dot3(direction,face_g.Y),_dot3(direction,face_g.X))
end

# STEP leaves out the edge into which the parameters of a surface stretch a pole.
# This puts one between the edges that meet there, and notes the side of the pole,
# also of an edge that the file has there.
function _occ_import_pole_edges!(m,kernel,face_g,uses,sides,caller)
    get(face_g,:occ,nothing) in (:sphere,:cone) || return uses
    out=Tuple{UInt64,Bool}[]
    for (i,(eid,rev)) in enumerate(uses)
        push!(out,(eid,rev))
        next,turned=uses[mod1(i+1,length(uses))]
        g,h=(kernel.shapes[id].geometry.geometry for id in (eid,next))
        vertex=kernel.shapes[eid].children[rev ? 1 : 2]
        side=_occ_pole_side(face_g,_occ_import_vertex_pos(kernel,vertex))
        g.occ===:degenerate && (sides[eid]=side)
        (side==0 || g.occ===:degenerate || h.occ===:degenerate) && continue
        came=_occ_pole_angle(face_g,g,rev ? g.t0 : g.t1,rev ? 1.0 : -1.0)
        goes=_occ_pole_angle(face_g,h,turned ? h.t1 : h.t0,turned ? -1.0 : 1.0)
        next==eid || abs(rem2pi(goes-came,RoundNearest))>1e-9 || continue
        tag=_model_occ_next_tag(kernel,1,-1,caller)
        id=only(_model_occ_reserve_shapes(kernel,1,caller))
        _model_occ_bind_shape!(kernel,1,tag,id,_ModelOCCShape(1,(kind=:degenerate,
            geometry=(occ=:degenerate,t0=0.0,t1=_OCC_TWO_PI)),UInt64[vertex,vertex]))
        kernel.next_shape=id+UInt64(1)
        push!(out,(id,false));sides[id]=side
    end
    return out
end

# Shift a pcurve record by (du,dv) — the seam-side copies of an edge
# used twice on a periodic face are the same trace translated by one
# period.
function _occ_import_pc_shift(pc,du::Float64,dv::Float64)
    (du==0.0 && dv==0.0) && return pc
    if hasproperty(pc,:neg2d)
        return (neg2d=(_occ_import_pc_shift(pc.neg2d[1],du,dv),),)
    elseif hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        return (lin2d=((o[1]+du,o[2]+dv),d),)
    elseif hasproperty(pc,:circ2d)
        o,x,r=pc.circ2d
        return (circ2d=((o[1]+du,o[2]+dv),x,r),)
    elseif hasproperty(pc,:ellips2d)
        o,x,a,b=pc.ellips2d
        return (ellips2d=((o[1]+du,o[2]+dv),x,a,b),)
    elseif hasproperty(pc,:spl2d)
        knots,p,cps=pc.spl2d
        return (spl2d=(knots,p,[(c[1]+du,c[2]+dv) for c in cps]),)
    end
    throw(ArgumentError(
        "_occ_import_pc_shift: unsupported pcurve kind"))
end

# Reverse a pcurve onto an oppositely directed edge: `pc'(s)=pc(T−s)` with `T=t0+t1`.
function _occ_reversed_pcurve(pc,T::Float64,caller)
    # pc(t)=inner(−t) reverses to pc'(s)=inner(s−T), an advance of the inner parameter
    hasproperty(pc,:neg2d) && return _occ_import_pc_paramshift(pc.neg2d[1],-T,caller)
    if hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        return (lin2d=((o[1]+T*d[1],o[2]+T*d[2]),(-d[1],-d[2])),)
    elseif hasproperty(pc,:spl2d)
        knots,p,cps=pc.spl2d
        return (spl2d=(T .- reverse(knots),p,reverse(cps)),)
    end
    throw(ArgumentError("$caller: cannot reverse this kind of pcurve"))
end

# Advance a pcurve's parameter: `pc'(t)=pc(t+s)`. Circles/ellipses roll
# their phase frame; splines shift their knots back so `pc'` evaluates
# over the same `[t0,t1]` domain.
function _occ_import_pc_paramshift(pc,s::Float64,caller)
    if hasproperty(pc,:neg2d)
        inner=_occ_import_pc_paramshift(pc.neg2d[1],-s,caller)
        return (neg2d=(inner,),)
    elseif hasproperty(pc,:lin2d)
        o,d=pc.lin2d
        return (lin2d=((o[1]+s*d[1],o[2]+s*d[2]),d),)
    elseif hasproperty(pc,:circ2d) || hasproperty(pc,:ellips2d)
        o,x,rest=if hasproperty(pc,:circ2d)
            pc.circ2d[1],pc.circ2d[2],pc.circ2d[3:end]
        else
            pc.ellips2d[1],pc.ellips2d[2],pc.ellips2d[3:end]
        end
        y=(-x[2],x[1])
        co,si=cos(s),sin(s)
        x2=(co*x[1]+si*y[1],co*x[2]+si*y[2])
        return hasproperty(pc,:circ2d) ?
            (circ2d=(o,x2,rest[1])) : (ellips2d=(o,x2,rest[1],rest[2]))
    elseif hasproperty(pc,:spl2d)
        knots,p,cps=pc.spl2d
        return (spl2d=(knots.-s,p,cps),)
    end
    throw(ArgumentError(
        "_occ_import_pc_paramshift: unsupported pcurve kind"))
end

# ---- hint-chained NURBS projection --------------------------------------
#
# `_model_nurbs_projection_cached` returns every converged normal-equation
# root. On a periodic or symmetric tensor patch several roots are
# geometrically equivalent (same 3D point at uvs a symmetry step apart)
# and the global pick lands in an arbitrary copy — exactly what broke
# wire continuity on t20's closed B-spline faces. The importer instead
# picks, among the near-best-3D candidates, the root whose uv sits
# nearest a continuity hint (the previous wire sample's uv).
function _occ_import_project_hinted(face_g,P,hint)
    result=_model_nurbs_projection_cached(face_g.patch,P)
    states=result.states
    isempty(states) && return nothing
    dmin=minimum(_model_nurbs_root_distance(s[2],P) for s in states)
    tol=dmin+max(1e-12,dmin*1e-6)
    best=nothing; bd=Inf
    for s in states
        _model_nurbs_root_distance(s[2],P)<=tol || continue
        d=hint===nothing ? 0.0 : _model_nurbs_root_distance(s[1],hint)
        (best===nothing || d<bd) && (best=s; bd=d)
    end
    best===nothing && return nothing
    u,v=best[1][1],best[1][2]
    if hasproperty(face_g,:reparam) && face_g.reparam!==nothing
        ru,rv=face_g.reparam.u,face_g.reparam.v
        u=ru===nothing ? u : _occ_conic_reparam_inv(ru,u)
        v=rv===nothing ? v : _occ_conic_reparam_inv(rv,v)
    end
    return u,v
end

# `_trim_project_pcurve`'s NURBS twin: the projection order follows the
# wire traversal (param t0→t1 forward, t1→t0 reversed) and each sample
# hints the next, so the spl2d stays on one uv copy even when the
# surface's geometric period makes copies indistinguishable.
#
# With `periods` the trace goes on beyond the ends of a closed patch.
function _occ_import_project_pcurve(m,kernel,face_g,eid,hint,rev,caller;periods=(0.0,0.0))
    g=kernel.shapes[eid].geometry.geometry
    etag=_model_occ_shape_tag(kernel,eid,caller)
    t0,t1=g.t0,g.t1
    ns=17
    uvs=Vector{NTuple{2,Float64}}(undef,ns)
    prev=hint
    lo=any(>(0.0),periods) ? _model_nurbs_patch_bounds(face_g)[1] : [0.0,0.0]
    inside(q)=ntuple(i->periods[i]>0 ? q[i]-periods[i]*floor((q[i]-lo[i])/periods[i]) : q[i],2)
    for k in 0:ns-1
        i=rev ? ns-k : k+1
        t=rev ? t1-(t1-t0)*k/(ns-1) : t0+(t1-t0)*k/(ns-1)
        P=_model_occ_edge_point(m,g,etag,t,caller)
        uv=_occ_import_project_hinted(face_g,P,prev===nothing ? nothing : inside(prev))
        uv===nothing && throw(ArgumentError(
            "$caller: Curve[$etag] does not project onto the surface"))
        prev=prev===nothing ? uv : _occ_uv_beside(uv,prev,periods)
        uvs[i]=prev
    end
    a0,aN=uvs[1],uvs[end]
    du=(aN[1]-a0[1])/(t1-t0),(aN[2]-a0[2])/(t1-t0)
    scale=max(maximum(abs(u[1]-a0[1]) for u in uvs),
              maximum(abs(u[2]-a0[2]) for u in uvs))
    lin=true
    for i in 2:ns-1
        t=t0+(t1-t0)*(i-1)/(ns-1)
        pu=a0[1]+du[1]*(t-t0); pv=a0[2]+du[2]*(t-t0)
        (abs(uvs[i][1]-pu)>1e-9*scale || abs(uvs[i][2]-pv)>1e-9*scale) &&
            (lin=false; break)
    end
    # `lin2d` evaluates `o+d·t` at the ABSOLUTE edge parameter — store
    # the uv at t=0, not at t0 (edges like #282 start at t0<0).
    lin && return (lin2d=((a0[1]-du[1]*t0,a0[2]-du[2]*t0),du),)
    return (spl2d=_pchip_bspline_2d(
        Float64[t0+(t1-t0)*i/(ns-1) for i in 0:ns-1],uvs),)
end

# `uv` on the turn of a periodic chart that is nearest to `near`.
_occ_uv_beside(uv,near,periods)=ntuple(i->periods[i]>0 ?
    uv[i]+periods[i]*round((near[i]-uv[i])/periods[i]) : uv[i],2)

# The uv trace of a degenerate (pole/slit) edge in edge-param order:
# the straight connector between its predecessor's end and successor's
# start uv positions (spanning one period across a periodic cut). `rev`
# flips the traversal direction.
function _occ_import_degenerate_pcurve(start_uv,end_uv,rev)
    delta=(end_uv[1]-start_uv[1],end_uv[2]-start_uv[2])
    L=sqrt(delta[1]*delta[1]+delta[2]*delta[2])
    if L<1e-12
        L=1e-12; dir=(1.0,0.0)
    else
        dir=(delta[1]/L,delta[2]/L)
    end
    o=rev ? end_uv : start_uv
    d=rev ? (-dir[1],-dir[2]) : dir
    return (lin2d=(o,d),),L
end

# The provisional face geometry for one STEP surface entity, evaluated
# per face — `height`/`r1`-style extent fields are fitted to this face's
# own boundary vertices. `ring` is the outer wire's ordered traversal
# positions (untyped `FACE` records fit their frame to it). Returns the
# record plus the surface kind tag.
function _occ_import_surface_base(entities,surf,sense,verts,ring,caller)
    if surf===nothing
        # Untyped `FACE` — the traversal's own Newell normal is the
        # stored frame (the structural path only sees untyped faces
        # inside curved solids; a straight-edged one routes to rings).
        n=BRep._brep_vunit(BRep._newell_normal(ring),caller)
        X=BRep._brep_default_x(n,caller); Y=BRep._brep_vcross(n,X)
        return ((occ=:plane,center=ring[1],axis=n,X=X,Y=Y,
                 reversed=false),:plane)
    end
    if surf.kind=="PLANE"
        refs=[a for a in surf.args if a isa Tuple && a[1]===:ref]
        plc=isempty(refs) ? nothing : BRep._deref_entity(entities,refs[1])
        (plc!==nothing && plc.kind=="AXIS2_PLACEMENT_3D") || throw(
            ArgumentError(
                "$caller: PLANE #$(surf.id) lacks an AXIS2_PLACEMENT_3D"))
        loc,n,X,Y=_occ_import_placement(entities,plc,caller)
        return ((occ=:plane,center=loc,axis=n,X=X,Y=Y,
                 reversed=!sense),:plane)
    elseif surf.kind=="CYLINDRICAL_SURFACE"
        loc,n,X,Y,R=_occ_import_conic(entities,surf,caller)
        hs=[BRep._brep_vdot(BRep._brep_vsub(v,loc),n) for v in verts]
        v0,v1=extrema(hs)
        return ((occ=:cylinder,center=_occ3_add(loc,_occ3_scale(n,v0)),
                 axis=n,X=X,Y=Y,radius=R,height=v1-v0,
                 reversed=!sense),:cylinder)
    elseif surf.kind=="CONICAL_SURFACE"
        loc,n,X,Y,(R,alpha)=_occ_import_conic(entities,surf,caller;r2=true)
        tana=tan(alpha)
        abs(tana)<1e-12 && throw(ArgumentError(
            "$caller: CONICAL_SURFACE #$(surf.id) has ~zero semi-angle"))
        hs=[BRep._brep_vdot(BRep._brep_vsub(v,loc),n) for v in verts]
        h0,h1=extrema(hs)
        # with one loop only the face goes on to the tip
        h1>h0+_OCC_CONFUSION || ((h0,h1)=extrema((h0,h1,-R/tana)))
        r1=R+h0*tana; r2=R+h1*tana
        (r1>=-_OCC_CONFUSION && r2>=-_OCC_CONFUSION &&
         h1>h0+_OCC_CONFUSION) || throw(ArgumentError(
            "$caller: CONICAL_SURFACE #$(surf.id) does not bound a " *
            "finite slant segment"))
        return ((occ=:cone,
                 center=_occ3_add(loc,_occ3_scale(n,h0)),axis=n,X=X,Y=Y,
                 r1=max(r1,0.0),r2=r2,height=h1-h0,
                 reversed=!sense),:cone)
    elseif surf.kind=="SPHERICAL_SURFACE"
        loc,n,X,Y,R=_occ_import_conic(entities,surf,caller)
        return ((occ=:sphere,center=loc,radius=R,axis=n,X=X,Y=Y,
                 reversed=!sense),:sphere)
    elseif surf.kind=="TOROIDAL_SURFACE"
        loc,n,X,Y,(r1,r2)=_occ_import_conic(entities,surf,caller;r2=true)
        return ((occ=:torus,center=loc,axis=n,X=X,Y=Y,r1=r1,r2=r2,
                 angle=_OCC_TWO_PI,reversed=!sense),:torus)
    else
        ns=BRep._step_nurbs_surface(surf,entities)
        ns===nothing && throw(ArgumentError(
            "$caller: $(surf.kind) #$(surf.id) — only PLANE/" *
            "CYLINDRICAL_SURFACE/CONICAL_SURFACE/SPHERICAL_SURFACE/" *
            "TOROIDAL_SURFACE/B-spline surfaces import currently"))
        return ((occ=:tensor_bspline,
                 patch=_ModelNURBSSurface(:bspline,ns),
                 reversed=!sense),:tensor_bspline)
    end
end

# The surface that a curve sweeps along a direction (u along the curve, v a length)
# or around an axis (u the angle, v along the curve): the exact spline patch and the
# parameters that a BREP file gets. A STEP file gives no ranges. Those of the length
# and of a conic's angle come from points on the edges of the face.
function _occ_import_swept_surface(m,kernel,entities,surf,sense,wire_uses,caller)
    refs=[a for a in surf.args if a isa Tuple && a[1]===:ref]
    curve=isempty(refs) ? nothing :
        BRep._step_curve_base(entities,BRep._deref_entity(entities,refs[1]),0)
    along=length(refs)<2 ? nothing : BRep._deref_entity(entities,refs[2])
    (curve===nothing || along===nothing) && throw(ArgumentError(
        "$caller: $(surf.kind) #$(surf.id) is truncated"))
    points=NTuple{3,Float64}[]
    seam=nothing
    for uses in wire_uses
        for (i,(eid,_)) in enumerate(uses)
            g=kernel.shapes[eid].geometry.geometry
            g.occ===:degenerate && continue
            tag=_model_occ_shape_tag(kernel,eid,caller)
            append!(points,(_model_occ_edge_point(m,g,tag,g.t0+k*(g.t1-g.t0)/64,caller) for k in 0:64))
            # an edge used twice is the seam of a closed face
            any(use->use[1]==eid,view(uses,1:i-1)) &&
                (seam=_model_occ_edge_point(m,g,tag,g.t0,caller))
        end
    end
    if surf.kind=="SURFACE_OF_LINEAR_EXTRUSION"
        vector=BRep._deref_direction(entities,isempty(along.args) ? nothing :
            get(filter(a->a isa Tuple && a[1]===:ref,along.args),1,nothing))
        vector===nothing && throw(ArgumentError(
            "$caller: $(surf.kind) #$(surf.id) has no direction"))
        d=BRep._brep_vunit(vector,caller)
        height(p)=BRep._brep_vdot(p,d)
        if curve.kind=="LINE"
            origin=BRep._deref_point(entities,get(filter(a->a isa Tuple && a[1]===:ref,curve.args),1,nothing))
            along_line=BRep._deref_entity(entities,get(filter(a->a isa Tuple && a[1]===:ref,curve.args),2,nothing))
            direction=along_line===nothing ? nothing : BRep._deref_direction(entities,
                get(filter(a->a isa Tuple && a[1]===:ref,along_line.args),1,nothing))
            (origin===nothing || direction===nothing) && throw(ArgumentError(
                "$caller: LINE #$(curve.id) is truncated"))
            X=BRep._brep_vunit(direction,caller)
            n=BRep._brep_vunit(BRep._brep_vcross(X,d),caller)
            return (occ=:plane,center=origin,axis=n,X=X,Y=BRep._brep_vcross(n,X),reversed=!sense),:plane
        end
        profile,angle,hull=_occ_import_sweep_profile(entities,curve,points,seam,caller) do C,X,Y,rx,ry,p
            # the point of the conic below `p`: solve X and Y parts along `d`
            r=BRep._brep_vsub(p,C);n=BRep._brep_vcross(X,Y)
            down=BRep._brep_vdot(d,n)
            abs(down)>1e-12 || throw(ArgumentError(
                "$caller: $(surf.kind) #$(surf.id) runs along the plane of its curve"))
            r=_occ3_sub(r,_occ3_scale(d,BRep._brep_vdot(r,n)/down))
            return atan(BRep._brep_vdot(r,Y)/ry,BRep._brep_vdot(r,X)/rx)
        end
        lo,hi=extrema(height,points);below,above=extrema(height,hull)
        # A curve across the direction is at one height, and the face ends where its edges do.
        above-below<=1e-9*(hi-lo) && (below=above=(below+above)/2)
        v0,v1=lo-above,hi-below
        v1>v0 || throw(ArgumentError("$caller: $(surf.kind) #$(surf.id) has no length"))
        n=length(profile.controls)
        controls=[profile.controls[i].+v.*d for i in 1:n,v in (v0,v1)]
        patch=NURBS.NURBSSurface(profile.degree,1,profile.knots,[v0,v0,v1,v1],
            controls,repeat(profile.weights,1,2))
        return (occ=:tensor_bspline,patch=_ModelNURBSSurface(:bspline,patch),
            reparam=angle===nothing ? nothing : (u=angle,v=nothing),
            reversed=!sense,native_type="Unknown"),:tensor_bspline
    end
    at=along.kind=="AXIS1_PLACEMENT" ? filter(a->a isa Tuple && a[1]===:ref,along.args) : Any[]
    origin=isempty(at) ? nothing : BRep._deref_point(entities,at[1])
    origin===nothing && throw(ArgumentError(
        "$caller: $(surf.kind) #$(surf.id) has no axis placement"))
    axis=length(at)<2 ? (0.0,0.0,1.0) : BRep._brep_vunit(BRep._deref_direction(entities,at[2]),caller)
    profile,angle,_=_occ_import_sweep_profile(entities,curve,points,seam,caller) do C,X,Y,rx,ry,p
        # the points at which `p` meets the plane of the conic on its way around the axis
        n=BRep._brep_vcross(X,Y);r=BRep._brep_vsub(p,origin)
        foot=_occ3_add(origin,_occ3_scale(axis,BRep._brep_vdot(r,axis)))
        a=BRep._brep_vsub(p,foot);b=BRep._brep_vcross(axis,a)
        A,B,D=BRep._brep_vdot(a,n),BRep._brep_vdot(b,n),BRep._brep_vdot(BRep._brep_vsub(C,foot),n)
        size=hypot(A,B);turn=size>0 ? acos(clamp(D/size,-1.0,1.0)) : 0.0
        places=map((-turn,turn)) do s
            q=_occ3_sub(_occ3_add(foot,_occ3_add(_occ3_scale(a,cos(atan(B,A)+s)),_occ3_scale(b,sin(atan(B,A)+s)))),C)
            (BRep._brep_vdot(q,X)/rx,BRep._brep_vdot(q,Y)/ry)
        end
        x,y=argmin(q->abs(hypot(q...)-1),places)
        return atan(y,x)
    end
    _,_,_,_,turn=_occ_nurbs_conic_axis(0.0,_OCC_TWO_PI)
    patch=_occ_iges_revolve_surface(profile,origin,axis,0.0,_OCC_TWO_PI,caller)
    return (occ=:tensor_bspline,patch=_ModelNURBSSurface(:bspline,patch),reparam=(u=turn,v=angle),
        reversed=!sense,native_type="Surface of Revolution"),:tensor_bspline
end

# The profile of a swept STEP surface: its rational curve, the map from a conic's angle
# to the curve's parameter, and points around it. A conic takes the part of its turn that
# lies at the edges of the face, or a whole turn from `seam`. `angle_of` gives the angle
# of a point of the face.
function _occ_import_sweep_profile(angle_of,entities,curve,points,seam,caller)
    if !(curve.kind in ("CIRCLE","ELLIPSE"))
        nc=BRep._step_nurbs_curve(curve,entities)
        nc===nothing && throw(ArgumentError(
            "$caller: a surface swept by a $(curve.kind) (#$(curve.id)) is not read"))
        return nc,nothing,nc.controls
    end
    C,_,X,Y,radii=_occ_import_conic(entities,curve,caller;r2=curve.kind=="ELLIPSE")
    rx,ry=radii isa Tuple ? radii : (radii,radii)
    (isfinite(rx) && isfinite(ry) && rx>0 && ry>0) || throw(ArgumentError(
        "$caller: $(curve.kind) #$(curve.id) has no positive radius"))
    angles=sort!([mod(angle_of(C,X,Y,rx,ry,p),_OCC_TWO_PI) for p in points])
    # the widest gap between the points is what the face leaves out of the turn
    gaps=[(i<length(angles) ? angles[i+1] : angles[1]+_OCC_TWO_PI)-angles[i] for i in eachindex(angles)]
    widest,at=isempty(gaps) ? (0.0,0) : findmax(gaps)
    if seam!==nothing || widest<=0.2
        start=seam===nothing ? 0.0 : angle_of(C,X,Y,rx,ry,seam)
        t0=abs(start)<=1e-9 ? 0.0 : start
        t1=t0+_OCC_TWO_PI
    else
        t0=angles[mod1(at+1,length(angles))]
        t1=t0+_OCC_TWO_PI-widest
    end
    values,scales,weights,knots,reparam=_occ_nurbs_conic_axis(t0,t1)
    poles=NTuple{3,Float64}[ntuple(i->C[i]+q*(rx*_gm_cos(t)*X[i]+ry*_gm_sin(t)*Y[i]),3)
        for (t,q) in zip(values,scales)]
    return NURBS.NURBSCurve(2,knots,poles,weights),reparam,poles
end

# Position of a bound vertex shape id.
_occ_import_vertex_pos(kernel,vid)=kernel.shapes[vid].geometry.point

# The structural face: STEP bounds → wires → provisional surface →
# pcurves/vertex_uv → bound face shape. Returns (ftag, shell_rev) where
# `shell_rev` is the use sign the solid's shells must carry (`true` when
# the STEP `same_sense` flips the face normal off the surface's).
function _occ_import_step_face_structural(m,d,st,entities,fe,bounds,surf,
                                          sense,curvekinds,caller)
    kernel=m.occ_kernel
    maxima=copy(kernel.maxima)
    wire_uses=Vector{Tuple{UInt64,Bool}}[]
    outers=Int[]
    for bref in bounds
        be=BRep._deref_entity(entities,bref)
        (be!==nothing && be.kind in BRep._STEP_BREP_BOUND_KINDS) || throw(
            ArgumentError("$caller: $(fe.kind) #$(fe.id) boundary is " *
                          "not a FACE_BOUND/FACE_OUTER_BOUND"))
        length(be.args)>=3 || throw(ArgumentError(
            "$caller: $(be.kind) #$(be.id) is truncated"))
        loop=BRep._deref_entity(entities,be.args[2])
        loop===nothing && throw(ArgumentError(
            "$caller: $(be.kind) #$(be.id) references a missing loop"))
        # a point bounds nothing: it is the tip of a cone, or stands for the whole surface
        if loop.kind=="VERTEX_LOOP"
            i=BRep._skip_name(loop.args)
            (length(loop.args)==i && BRep._step_vertex_point(entities,loop.args[i])!==nothing) || throw(
                ArgumentError("$caller: VERTEX_LOOP #$(loop.id) is malformed"))
            continue
        end
        flag=BRep._brep_enum(be.args[3]); flag===nothing && (flag=true)
        uses=_occ_import_loop_uses(m,d,st,entities,loop,flag,curvekinds,
                                   caller)
        _occ_import_check_chain(kernel,uses,caller)
        push!(wire_uses,uses)
        be.kind=="FACE_OUTER_BOUND" && push!(outers,length(wire_uses))
    end
    isempty(wire_uses) && (length(bounds)>1 || surf===nothing || !(surf.kind in _OCC_IMPORT_CLOSED_SURFACES)) &&
        throw(ArgumentError("$caller: $(fe.kind) #$(fe.id) has no loop of edges"))
    if length(wire_uses)>1
        length(outers)<=1 || throw(ArgumentError(
            "$caller: holed face #$(fe.id) declares multiple " *
            "FACE_OUTER_BOUND wires"))
        isempty(outers) || (wire_uses=vcat(wire_uses[outers[1]:outers[1]],
            wire_uses[1:outers[1]-1],wire_uses[outers[1]+1:end]))
    end
    # Boundary vertices feed the analytic surface extent fit and the
    # vertex_uv record; the outer wire's ordered traversal ring frames
    # untyped `FACE` records.
    vpos=NTuple{3,Float64}[]
    vids=UInt64[]
    ring=NTuple{3,Float64}[]
    for uses in wire_uses,(eid,rev) in uses
        a,b=kernel.shapes[eid].children
        first_vid,last_vid=rev ? (b,a) : (a,b)
        for vid in (first_vid,last_vid)
            vid in vids && continue
            push!(vids,vid)
            push!(vpos,_occ_import_vertex_pos(kernel,vid))
        end
    end
    for (eid,rev) in (isempty(wire_uses) ? Tuple{UInt64,Bool}[] : wire_uses[1])
        a,b=kernel.shapes[eid].children
        push!(ring,_occ_import_vertex_pos(kernel,rev ? b : a))
    end
    swept=surf!==nothing && surf.kind in ("SURFACE_OF_LINEAR_EXTRUSION","SURFACE_OF_REVOLUTION")
    base_g,fkind=swept ? _occ_import_swept_surface(m,kernel,entities,surf,sense,wire_uses,caller) :
        _occ_import_surface_base(entities,surf,sense,vpos,ring,caller)
    # Plane records carry `uvb` — `_occ_surface_closest` reads it during
    # pcurve projection, so seed it from the boundary vertices now; the
    # pcurve-derived bounds overwrite it below.
    if fkind===:plane
        umin=vmin=Inf; umax=vmax=-Inf
        for p in vpos
            u=BRep._brep_vdot(BRep._brep_vsub(p,base_g.center),base_g.X)
            v=BRep._brep_vdot(BRep._brep_vsub(p,base_g.center),base_g.Y)
            umin=min(umin,u); umax=max(umax,u)
            vmin=min(vmin,v); vmax=max(vmax,v)
        end
        pad=1e-6*max(umax-umin,vmax-vmin)
        base_g=merge(base_g,(uvb=([umin-pad,vmin-pad],
                                  [umax+pad,vmax+pad]),))
    end
    poles=Dict{UInt64,Int}()
    wire_uses=Vector{Tuple{UInt64,Bool}}[_occ_import_pole_edges!(m,kernel,base_g,uses,poles,caller) for uses in wire_uses]
    # pcurves — each non-degenerate edge projects once (canonical uv);
    # the chain pass then shifts every use's copy into the wire's
    # unwrapped window, and degenerate edges become straight connectors.
    period_u=_brep_uperiod(base_g)
    period_v=_occ_surface_isvperiodic(base_g) ? _OCC_TWO_PI : 0.0
    nurbs=_model_nurbs_surface(base_g)
    base_pc=Dict{UInt64,NamedTuple}()
    nurbs || for uses in wire_uses,(eid,_) in uses
        haskey(base_pc,eid) && continue
        eg=kernel.shapes[eid].geometry.geometry
        eg.occ===:degenerate && continue
        # On a plane the exact pcurve of a line, a conic or a B-spline (its
        # projected poles) is known; a fitted projection of a B-spline hole
        # put a plate's area off by 1.3e-4. A conic wound against the plane
        # axis traces its 2-D image clockwise — the same circle with its
        # parameter reversed, `neg2d` as the BREP reader writes it: Gmsh
        # 4.15.2 writes every hole of an IGES box that way, and the fitted
        # projection measured its holed faces 3.4979419 for 4-0.16π.
        side=eg.occ in (:circle,:ellipse) ? BRep._brep_vdot(eg.n,base_g.axis) : 0.0
        base_pc[eid]=if fkind===:plane &&
            (eg.occ===:line || side!=0.0 || _model_occ_plane_nurbs_edge(eg))
            pc=_model_occ_plane_pcurve(eg,base_g.center,base_g.X,base_g.Y)
            side<0.0 ? (neg2d=(pc,),) : pc
        else
            _trim_project_pcurve(m,kernel,base_g,eid,caller)
        end
    end
    laid=_occ_import_lay_out!(m,d,st,kernel,base_g,wire_uses,sense,base_pc,maxima,caller)
    laid===nothing || ((base_g,wire_uses)=(laid.g,laid.wires))
    pcurves=Dict{Int,NamedTuple}()
    trange=Dict{Int,Tuple{Float64,Float64}}()
    deg_spans=Dict{UInt64,Float64}()
    use_pc=Dict{Tuple{UInt64,Bool},NamedTuple}()
    # Slot bookkeeping: both-direction uses split into fwd/rev;
    # single-direction uses always publish `fwd` so the shared
    # wire-polygon passes see the trace.
    function publish!(uses,slot)
        for eid in unique(first.(uses))
            etag=_model_occ_shape_tag(kernel,eid,caller)
            fwd_use=get(slot,(eid,false),nothing)
            rev_use=get(slot,(eid,true),nothing)
            pcurves[etag]=fwd_use===nothing ? (fwd=rev_use,rev=nothing) : (fwd=fwd_use,rev=rev_use)
        end
    end
    for (k,uses) in enumerate(wire_uses)
        if laid!==nothing
            for (eid,_) in uses
                eg=kernel.shapes[eid].geometry.geometry
                trange[_model_occ_shape_tag(kernel,eid,caller)]=(eg.t0,eg.t1)
                eg.occ===:degenerate && (deg_spans[eid]=eg.t1)
            end
            merge!(use_pc,laid.slots[k])
            publish!(uses,laid.slots[k])
            continue
        end
        # The trace of a pole edge lies between those of its neighbours, so begin with
        # another edge.
        begins=something(findfirst(use->kernel.shapes[use[1]].geometry.geometry.occ!==:degenerate,uses),1)
        uses=circshift(uses,1-begins)
        slot=Dict{Tuple{UInt64,Bool},NamedTuple}()
        uprev=nothing
        pending=Int[]          # degenerate-use indices awaiting a successor
        pending_start=nothing  # uv where the pending run began
        function flush_pending!(estart)
            prev=pending_start===nothing ? estart : pending_start
            for di in pending
                did,drev=uses[di]
                dpc,span=_occ_import_degenerate_pcurve(prev,estart,drev)
                slot[(did,drev)]=dpc
                use_pc[(did,drev)]=dpc
                deg_spans[did]=span
                trange[_model_occ_shape_tag(kernel,did,caller)]=(0.0,span)
                prev=estart
            end
            empty!(pending)
            return nothing
        end
        # One wire pass. For NURBS faces each use's pcurve is projected
        # hint-chained in traversal order; for analytic bases the
        # canonical projection is period-shifted into the running window.
        # `shift_extra` adds a fixed uv offset to one use's copy — the
        # seam-pair repair below uses it to move a retraversed seam copy
        # a full period.
        # Returns (wire-start uv, wire-end uv).
        function chain_pass!(anchor;shift_extra=Dict{Int,Float64}())
            empty!(slot); empty!(pending); pending_start=nothing
            uprev=anchor; first_start=nothing
            for (ui,(eid,rev)) in enumerate(uses)
                eg=kernel.shapes[eid].geometry.geometry
                if eg.occ===:degenerate
                    isempty(pending) && (pending_start=uprev)
                    push!(pending,ui)
                    continue
                end
                pc=if nurbs
                    _occ_import_project_pcurve(m,kernel,base_g,eid,
                                               uprev,rev,caller)
                else
                    pc0=base_pc[eid]
                    s0=rev ? _occ_pcurve_d0(pc0,eg.t1) :
                        _occ_pcurve_d0(pc0,eg.t0)
                    side=isempty(pending) ? 0 : get(poles,uses[pending[end]][1],0)
                    du=if period_u>0.0 && uprev!==nothing && side!=0
                        # Along a pole the wire turns so that the face stays on
                        # its left, by a whole turn if it goes back on the seam.
                        turn=(side<0)==sense ? 1.0 : -1.0
                        angle=mod(turn*(s0[1]-uprev[1]),period_u)
                        uprev[1]+turn*(angle<1e-9 ? period_u : angle)-s0[1]
                    elseif period_u>0.0 && uprev!==nothing
                        period_u*round((uprev[1]-s0[1])/period_u)
                    else
                        0.0
                    end
                    dv=period_v>0.0 && uprev!==nothing ?
                        period_v*round((uprev[2]-s0[2])/period_v) : 0.0
                    _occ_import_pc_shift(pc0,du,dv)
                end
                extra=get(shift_extra,ui,0.0)
                extra!=0.0 && (pc=_occ_import_pc_shift(pc,extra,0.0))
                st0=rev ? _occ_pcurve_d0(pc,eg.t1) :
                    _occ_pcurve_d0(pc,eg.t0)
                slot[(eid,rev)]=pc
                use_pc[(eid,rev)]=pc
                isempty(pending) ||
                    (flush_pending!(st0); pending_start=nothing)
                first_start===nothing && (first_start=st0)
                eend=rev ? _occ_pcurve_d0(pc,eg.t0) :
                    _occ_pcurve_d0(pc,eg.t1)
                uprev=eend
                trange[_model_occ_shape_tag(kernel,eid,caller)]=
                    (eg.t0,eg.t1)
            end
            # A degenerate run reaching the wire end closes onto the
            # first use's trace start.
            if !isempty(pending)
                eid,rev=uses[1]
                eg=kernel.shapes[eid].geometry.geometry
                estart=if haskey(slot,(eid,rev))
                    pc=slot[(eid,rev)]
                    rev ? _occ_pcurve_d0(pc,eg.t1) :
                        _occ_pcurve_d0(pc,eg.t0)
                else
                    uprev
                end
                estart===nothing && throw(ArgumentError(
                    "$caller: cannot anchor a degenerate edge's uv " *
                    "trace"))
                flush_pending!(estart)
            end
            return first_start,uprev
        end
        chain_anchor=nothing
        if nurbs
            first_start,uprev=chain_pass!(nothing)
            # Wire-closure re-anchor: when the first use's canonical
            # projection picked a different symmetry copy than the
            # chain-end, re-project it anchored at the wire's end uv —
            # the closing vertex's copy — and re-chain the wire. (A
            # degenerate last use legitimately leaves `uprev` short of
            # the start — its connector bridges the pole gap.)
            last_deg=kernel.shapes[uses[end][1]].
                geometry.geometry.occ===:degenerate
            if !last_deg && first_start!==nothing && uprev!==nothing
                sc=max(1.0,abs(first_start[1]),abs(first_start[2]),
                       abs(uprev[1]),abs(uprev[2]))
                gap=max(abs(uprev[1]-first_start[1]),
                        abs(uprev[2]-first_start[2]))
                if gap>1e-5*sc
                    first_start,uprev=chain_pass!(uprev)
                    chain_anchor=uprev
                    gap=max(abs(uprev[1]-first_start[1]),
                            abs(uprev[2]-first_start[2]))
                    gap>1e-4*sc && throw(ArgumentError(
                        "$caller: face #$(fe.id) wire pcurves do not " *
                        "close on the NURBS surface (start=" *
                        "$(first_start) end=$(uprev) gap=$(gap))"))
                end
            end
        else
            chain_pass!(nothing)
        end
        # Periodic-seam repair — an edge used in both orientations in one
        # wire is the face's seam: its two use copies bound the face's uv
        # window at opposite period ends. The greedy nearest-copy anchor
        # above can collapse both uses onto the same window (the copies
        # then retrace one another and the sampled wire self-overlaps —
        # a slit wire like a full-cone lateral reports duplicate CDT
        # constraints, a sphere's seam-meridian pair crosses them).
        # Re-chain with the second use shifted one u-period, keeping the
        # sign that leaves the smallest closure gap.
        if period_u>0.0
            first_use=Dict{UInt64,Int}()
            shift_extra=Dict{Int,Float64}()
            for (ui,(eid,rev)) in enumerate(uses)
                eg=kernel.shapes[eid].geometry.geometry
                eg.occ===:degenerate && continue
                prev=get(first_use,eid,nothing)
                prev===nothing && (first_use[eid]=ui; continue)
                uses[prev][2]==rev && continue
                pc_a=get(slot,(eid,!rev),nothing)
                pc_b=get(slot,(eid,rev),nothing)
                (pc_a===nothing || pc_b===nothing) && continue
                qa=_occ_pcurve_d0(pc_a,eg.t0); qb=_occ_pcurve_d0(pc_b,eg.t0)
                ra=_occ_pcurve_d0(pc_a,eg.t1); rb=_occ_pcurve_d0(pc_b,eg.t1)
                vs=max(1.0,abs(qa[2]),abs(ra[2]),abs(qb[2]),abs(rb[2]))
                (abs(qb[1]-qa[1])<0.5*period_u &&
                 abs(rb[1]-ra[1])<0.5*period_u &&
                 abs(qb[2]-qa[2])<=1e-6*vs &&
                 abs(rb[2]-ra[2])<=1e-6*vs) || continue
                best=0.0;bestgap=Inf
                for sgn in (1.0,-1.0)
                    shift_extra[ui]=sgn*period_u
                    wstart,wend=chain_pass!(chain_anchor;shift_extra)
                    if wstart!==nothing && wend!==nothing
                        sc=max(1.0,abs(wstart[1]),abs(wstart[2]),
                               abs(wend[1]),abs(wend[2]))
                        gap=max(abs(wend[1]-wstart[1]),
                                abs(wend[2]-wstart[2]))/sc
                        gap<bestgap && (best=sgn*period_u;bestgap=gap)
                    end
                end
                best==0.0 ? delete!(shift_extra,ui) : (shift_extra[ui]=best)
            end
            isempty(shift_extra) ||
                chain_pass!(chain_anchor;shift_extra)
            # Wrapped-window repair — a file can run a closed edge (both
            # ends the same vertex, like a rim circle) the wrong way. On a
            # periodic face the wire then does not close: with both rims of
            # a frustum in the same direction it goes around twice. While
            # the wire's u-extent exceeds one period, use the closed edge
            # that shrinks it most in the other direction.
            function wire_uspan()
                lo=Inf; hi=-Inf
                for (eid2,rev2) in uses
                    pc=get(slot,(eid2,rev2),nothing)
                    pc===nothing && continue
                    eg2=kernel.shapes[eid2].geometry.geometry
                    for i in 0:8
                        u=_occ_pcurve_d0(pc,
                            eg2.t0+(eg2.t1-eg2.t0)*i/8)[1]
                        u<lo && (lo=u); u>hi && (hi=u)
                    end
                end
                return hi-lo
            end
            uspan=wire_uspan()
            if uspan>1.5*period_u
                turn!(ui)=(uses[ui]=(uses[ui][1],!uses[ui][2]))
                closed=[ui for (ui,(eid,rev)) in enumerate(uses)
                        if kernel.shapes[eid].geometry.geometry.occ!==
                           :degenerate &&
                           length(kernel.shapes[eid].children)>=2 &&
                           kernel.shapes[eid].children[1]==
                           kernel.shapes[eid].children[2] &&
                           count(use->use[1]==eid,uses)==1]
                while uspan>1.5*period_u && !isempty(closed)
                    best_ui=0; best=uspan
                    for ui in closed
                        turn!(ui); chain_pass!(chain_anchor;shift_extra)
                        s2=wire_uspan(); turn!(ui)
                        s2<best && (best=s2;best_ui=ui)
                    end
                    best_ui==0 && break
                    turn!(best_ui); uspan=best
                    filter!(!=(best_ui),closed)
                end
                chain_pass!(chain_anchor;shift_extra)
            end
        end
        publish!(uses,slot)
        wire_uses[k]=circshift(uses,begins-1)
    end
    # vertex_uv for the patch path (`_occ_vertex_reparam_on_face` reads
    # it only on `_model_nurbs_surface` records).
    extra=NamedTuple()
    if _model_nurbs_surface(base_g)
        # Vertex uvs come from the use copies so they sit in the wire's
        # own uv window — a fresh closest-point solve could return an
        # equivalent point in another symmetry copy.
        vuv=Dict{Int,NTuple{2,Float64}}()
        for uses in wire_uses,(eid,rev) in uses
            pc=get(use_pc,(eid,rev),nothing)
            pc===nothing && continue
            eg=kernel.shapes[eid].geometry.geometry
            a,b=kernel.shapes[eid].children
            for (vid,tp) in ((a,eg.t0),(b,eg.t1))
                vtag=_model_occ_shape_tag(kernel,vid,caller)
                haskey(vuv,vtag) && continue
                vuv[vtag]=_occ_pcurve_d0(pc,tp)
            end
        end
        for vid in vids
            vtag=_model_occ_shape_tag(kernel,vid,caller)
            haskey(vuv,vtag) && continue
            pt=kernel.shapes[vid].geometry.point
            pr=_occ_surface_closest(base_g,pt,1.0)
            pr===nothing && throw(ArgumentError(
                "$caller: wire vertex does not project onto the surface"))
            vuv[vtag]=(pr[1],pr[2])
        end
        extra=(vertex_uv=vuv,)
    end
    # Plane records carry `uvb` (their canonical sampling domain); other
    # kinds pull bounds from `_occ_surface_bounds`.
    if fkind===:plane
        extra=merge(extra,(uvb=_model_occ_prim_uvb(pcurves,trange),))
    elseif fkind!==:plane
        umin=vmin=Inf; umax=vmax=-Inf
        for (etag,e) in pcurves,(pc) in (e.fwd,e.rev)
            pc===nothing && continue
            t0,t1=trange[abs(etag)]
            lo,hi=_occ_pcurve_fillbndbox(pc,t0,t1)
            umin=min(umin,lo[1]); vmin=min(vmin,lo[2])
            umax=max(umax,hi[1]); vmax=max(vmax,hi[2])
        end
        lo_b,hi_b=_occ_surface_bounds(base_g)
        covers=umin<=lo_b[1]+1e-9 && umax>=hi_b[1]-1e-9 &&
               vmin<=lo_b[2]+1e-9 && vmax>=hi_b[2]-1e-9
        # Periodic faces whose wire only touches a period end still
        # cover the domain — compare modulo the period.
        if !covers && period_u>0.0 && umax-umin>=period_u-1e-9
            covers=vmin<=lo_b[2]+1e-9 && vmax>=hi_b[2]-1e-9
        end
        trimmed=length(wire_uses)>1 || !covers ||
            !_occ_traces_on_box(pcurves,trange,(umin,vmin),(umax,vmax))
        trimmed && (extra=merge(extra,(trimmed=true,)))
        # OCCFace reports the box of a face's pcurves (ShapeAnalysis::
        # GetFaceUVBounds) as its parameter bounds and projects onto it: a
        # B-spline face trimmed by its wire keeps that box, as on the BREP
        # and trim paths. (The square [1,2]^2 trimming the flat patch x=3u,
        # y=3v reported [0,1]^2 and projected (0.5,0.5,1) off the face.)
        (trimmed && nurbs) && (extra=merge(extra,(uvb=([umin,vmin],[umax,vmax]),)))
    end
    if !sense && laid===nothing
        # OpenCASCADE runs a wire around the surface, not around the face: the wires
        # turn over, and the two curves of a seam change places.
        wire_uses=[[(eid,!rev) for (eid,rev) in Iterators.reverse(uses)] for uses in wire_uses]
        for (etag,entry) in pcurves
            entry.rev===nothing || (pcurves[etag]=merge(entry,(fwd=entry.rev,rev=entry.fwd)))
        end
    end
    # Without a FACE_OUTER_BOUND, which OpenCASCADE does not write, the outer loop is the one
    # around the others.
    if laid===nothing && isempty(outers) && length(wire_uses)>1
        areas=[_model_occ_wire_uv_area(kernel,merge(base_g,(pcurves=pcurves,)),uses) for uses in wire_uses]
        any(isnothing,areas) || (k=argmax(abs.(areas));wire_uses=vcat(wire_uses[k:k],wire_uses[1:k-1],wire_uses[k+1:end]))
    end
    # OpenCASCADE also turns a loop that a file runs the wrong way: the outer one
    # goes counterclockwise in the parameters of the surface, a hole clockwise.
    for (k,uses) in enumerate(wire_uses)
        area=_model_occ_wire_uv_area(kernel,merge(base_g,(pcurves=pcurves,)),uses)
        (area===nothing || (k==1 ? area>=0.0 : area<=0.0)) && continue
        wire_uses[k]=[(eid,!rev) for (eid,rev) in Iterators.reverse(uses)]
        for etag in unique(_model_occ_shape_tag(kernel,eid,caller) for (eid,_) in uses)
            entry=pcurves[etag]
            entry.rev===nothing || (pcurves[etag]=merge(entry,(fwd=entry.rev,rev=entry.fwd)))
        end
    end
    geometry=merge(base_g,(pcurves=pcurves,),extra)
    # `_occ_degenerate_point` reads the edge's `face` record for its
    # connector pcurve — point it at this face's final geometry.
    for (did,span) in deg_spans
        _occ_import_patch_degenerate!(kernel,did,span,geometry,caller)
    end
    wire_tags=[_occ_wire_from_uses!(m,uses,caller) for uses in wire_uses]
    wire_ids=map(wire_tags) do t
        id=get(kernel.bindings,(-1,t),nothing)
        id===nothing && throw(ArgumentError(
            "$caller: internal — OCC Wire[$t] unbound"))
        id
    end
    ftag=_model_occ_next_tag(kernel,2,-1,caller)
    fid=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,2,ftag,fid,
        _ModelOCCShape(2,(kind=fkind,geometry=geometry),wire_ids))
    kernel.next_shape=fid+UInt64(1)
    return ftag,!sense
end

# Give a degenerate edge its uv span and the face record it lives on —
# `_occ_degenerate_point` reads `g.face.pcurves[tag].fwd` and evaluates
# the connector at the edge parameter.
function _occ_import_patch_degenerate!(kernel,eid,span,face_g,caller)
    sh=kernel.shapes[eid]
    eg=sh.geometry.geometry
    kernel.shapes[eid]=_ModelOCCShape(1,
        merge(sh.geometry,(geometry=merge(eg,(t1=span,face=face_g)),)),
        sh.children)
    return nothing
end

# Face routing preamble — the ring path's `BRep._step_face_parts`
# cannot be probed first: its `_chain_ring` certificate throws on a
# legal two-edge curved loop. Resolve (bounds, surf, sense) and whether
# every bound is poly/straight here, without walking the chain.
function _occ_import_face_bounds(entities,fe,caller)
    i=BRep._skip_name(fe.args)
    length(fe.args)>=i || throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) has no boundary list"))
    bounds=fe.args[i]
    bounds isa Vector || throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) boundary list is malformed"))
    surf=nothing; sense=true
    if fe.kind!="FACE"
        length(fe.args)>=i+2 || throw(ArgumentError(
            "$caller: $(fe.kind) #$(fe.id) is missing its surface or " *
            "sense flag"))
        surf=BRep._deref_entity(entities,fe.args[i+1])
        surf===nothing && throw(ArgumentError(
            "$caller: $(fe.kind) #$(fe.id) references a missing surface"))
        flag=BRep._brep_enum(fe.args[i+2])
        flag===nothing || (sense=flag)
    end
    isempty(bounds) && (surf===nothing || !(surf.kind in _OCC_IMPORT_CLOSED_SURFACES)) && throw(ArgumentError(
        "$caller: $(fe.kind) #$(fe.id) has no face boundaries"))
    return bounds,surf,sense
end

# Whether a bound is a POLY_LOOP, which has points and no edges.
function _occ_import_polygon_face(entities,bounds,caller)
    return any(bounds) do bref
        be=BRep._deref_entity(entities,bref)
        (be!==nothing && be.kind in BRep._STEP_BREP_BOUND_KINDS) || throw(
            ArgumentError("$caller: face boundary is not a " *
                          "FACE_BOUND/FACE_OUTER_BOUND"))
        length(be.args)>=3 || throw(ArgumentError(
            "$caller: $(be.kind) #$(be.id) is truncated"))
        loop=BRep._deref_entity(entities,be.args[2])
        loop===nothing && throw(ArgumentError(
            "$caller: $(be.kind) #$(be.id) references a missing loop"))
        return loop.kind=="POLY_LOOP"
    end
end

# One STEP face → (ftag, shell_rev). A face of polygons gets lines between its
# points. Any other face has the edges of the file, in their order and direction,
# so that curves and points are numbered as in Gmsh.
function _occ_import_step_face(m,d,st,kernel,entities,fe,curvekinds,caller)
    bounds,surf,sense=_occ_import_face_bounds(entities,fe,caller)
    if (surf===nothing || surf.kind=="PLANE") &&
        _occ_import_polygon_face(entities,bounds,caller)
        rings,_,_,_=BRep._step_face_parts(entities,fe,curvekinds,caller)
        rings===nothing && throw(ArgumentError(
            "$caller: $(fe.kind) #$(fe.id) uses an unsupported loop kind"))
        wires=[_occ_import_wire!(m,d,kernel,r,false,caller) for r in rings]
        return _model_occ_add_plane_surface!(m,wires),false
    end
    return _occ_import_step_face_structural(m,d,st,entities,fe,bounds,
                                            surf,sense,curvekinds,caller)
end

# Bind one shell with explicit per-face use signs — `rev` carries the
# STEP `same_sense` flip the divergence/Green paths fold into the face
# normal. A file can hold faces that look the other way than their neighbours:
# OpenCASCADE turns them on reading STEP (ShapeFix_Shell), so that an edge
# between two faces runs once each way. It leaves the faces of BREP files alone.
function _occ_import_bind_shell!(m,uses,caller)
    kernel=m.occ_kernel
    _model_occ_shell_oriented(kernel,uses) || (uses=_model_occ_fix_shell_orientation(kernel,uses))
    allocated=_model_occ_next_tag(kernel,-2,-1,caller)
    face_ids=UInt64[fid for (fid,_) in uses]
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,-2,allocated,id,
        _ModelOCCShape(-2,(uses=uses,),face_ids))
    kernel.next_shape=id+UInt64(1)
    return allocated
end

# ORIENTED_CLOSED_SHELL / ORIENTED_OPEN_SHELL (name, *, element,
# orientation) → (the underlying shell entity, whether its faces are used
# reversed): ISO 10303-42 derives the faces as `conditional_reverse(
# orientation, element.faces)`. OpenCASCADE's STEP writer emits every cavity
# of a BREP_WITH_VOIDS this way (orientation .F.). Plain shells pass through.
function _occ_import_resolve_shell(entities,se,caller)
    flip=false
    for _ in 1:64
        se.kind in ("ORIENTED_CLOSED_SHELL","ORIENTED_OPEN_SHELL") ||
            return se,flip
        length(se.args)==4 || throw(ArgumentError(
            "$caller: $(se.kind) #$(se.id) is truncated"))
        orientation=BRep._brep_enum(se.args[4])
        orientation===nothing && throw(ArgumentError(
            "$caller: $(se.kind) #$(se.id) has no orientation flag"))
        element=BRep._deref_entity(entities,se.args[3])
        element===nothing && throw(ArgumentError(
            "$caller: $(se.kind) #$(se.id) references a missing shell"))
        closed=se.kind=="ORIENTED_CLOSED_SHELL"
        element.kind in (closed ? ("CLOSED_SHELL","ORIENTED_CLOSED_SHELL") :
                                  ("OPEN_SHELL","ORIENTED_OPEN_SHELL")) ||
            throw(ArgumentError("$caller: $(se.kind) #$(se.id) references " *
                                "$(element.kind) #$(element.id)"))
        flip=xor(flip,!orientation)
        se=element
    end
    throw(ArgumentError("$caller: oriented STEP shell nesting exceeds 64"))
end

# One solid root → [(3, tag)]. Each CLOSED_SHELL becomes a surface loop;
# `BREP_WITH_VOIDS` cavities (ORIENTED_CLOSED_SHELL voids) become later
# shells whose face uses carry the void's orientation.
# `parts` gets the STEP numbers of the faces and curves with their tags.
function _occ_import_step_solid(m,brep,entities,caller;parts=Tuple{Int,Tuple{Int,Int}}[],colors=Dict{Int,Any}())
    kernel=m.occ_kernel
    # The unit view scales positions on access. Scale the analytic radius
    # separately, then restore the placement of the sphere's seam and poles.
    scale=entities isa _OCCStepGeometry ? entities.factor : 1.0
    sphere=BRep._step_vertex_loop_sphere(entities,brep,caller;radius_scale=scale)
    if sphere!==nothing
        center,frame,r=sphere
        if frame==BRep._STEP_OCCURRENCE_IDENTITY[1]
            return [(3,_model_occ_add_sphere!(m,center...,r))]
        end
        solids=[(3,_model_occ_add_sphere!(m,0.,0.,0.,r))]
        linear=ntuple(i->frame[mod1(i,3)][cld(i,3)],9)
        t=_AffineTransform(linear,center,NTuple{16,Float64}[],(linear=linear,loc=center))
        _model_occ_transform!(m,solids,t,caller)
        return solids
    end
    length(brep.args)>=2 || throw(ArgumentError(
        "$caller: $(brep.kind) #$(brep.id) has no shell"))
    d=_OCCImportDedupe(); st=_OCCImportStructural()
    curvekinds=Set{String}()
    shell_tags=Int[]
    # A face bounds a solid once: a shell listing it twice (or two shells
    # sharing it) describes no solid — each copy would be a separate face.
    faces_seen=Set{Int}()
    for (si,sarg) in enumerate(brep.args[2:end])
        items=sarg isa Vector ? sarg : Any[sarg]
        for item in items
            se=BRep._deref_entity(entities,item)
            se===nothing && throw(ArgumentError(
                "$caller: $(brep.kind) #$(brep.id) references a missing shell"))
            se.kind in ("CLOSED_SHELL","ORIENTED_CLOSED_SHELL") || throw(
                ArgumentError(
                "$caller: $(brep.kind) #$(brep.id) references $(se.kind) " *
                "#$(se.id) where a CLOSED_SHELL was expected"))
            se,flip=_occ_import_resolve_shell(entities,se,caller)
            i=BRep._skip_name(se.args)
            i<=length(se.args) || throw(ArgumentError(
                "$caller: CLOSED_SHELL #$(se.id) has no face list"))
            flist=se.args[i]
            flist isa Vector || throw(ArgumentError(
                "$caller: CLOSED_SHELL #$(se.id) face list is malformed"))
            uses=Tuple{UInt64,Bool}[]
            for fref in flist
                fe=BRep._deref_entity(entities,fref)
                (fe!==nothing &&
                 fe.kind in BRep._STEP_BREP_FACE_KINDS) || throw(
                    ArgumentError(
                        "$caller: CLOSED_SHELL #$(se.id) member is not a face"))
                fe.id in faces_seen && throw(ArgumentError(
                    "$caller: $(brep.kind) #$(brep.id) uses $(fe.kind) " *
                    "#$(fe.id) more than once"))
                push!(faces_seen,fe.id)
                ftag,rev=_occ_import_step_face(m,d,st,kernel,entities,fe,
                                               curvekinds,caller)
                fid=get(kernel.bindings,(2,ftag),nothing)
                fid===nothing && throw(ArgumentError(
                    "$caller: internal — face tag $ftag unbound"))
                push!(uses,(fid,xor(rev,flip)))
                push!(parts,(fe.id,(2,ftag)))
            end
            isempty(uses) && throw(ArgumentError(
                "$caller: CLOSED_SHELL #$(se.id) is empty"))
            push!(shell_tags,_occ_import_bind_shell!(m,uses,caller))
        end
    end
    isempty(shell_tags) && throw(ArgumentError(
        "$caller: $(brep.kind) #$(brep.id) has no shells"))
    _occ_step_curve_parts!(parts,entities,d,st,kernel,colors)
    solid=_model_occ_add_volume!(m,shell_tags)
    # The normal of a face looks out of its solid.
    for shell in kernel.shapes[kernel.bindings[(3,solid)]].children, (fid,rev) in kernel.shapes[shell].geometry.uses
        shape=kernel.shapes[fid];record=shape.geometry.geometry
        get(record,:reversed,false)==rev || (kernel.shapes[fid]=_ModelOCCShape(2,
            merge(shape.geometry,(geometry=merge(record,(reversed=rev,)),)),shape.children))
    end
    return [(3,solid)]
end

# One shell entity (`OPEN_SHELL`/`CLOSED_SHELL`) of a surface root → the
# `(2, tag)` of every member face. Upstream `importShapes` binds each
# FACE of a surface-only compound as its own dim-2 entity — the shell
# itself is not a boundable gmsh entity, and the STEP `same_sense` use
# sign lives in the shell topology, which a free surface does not carry.
function _occ_import_step_shell_faces(m,d,st,kernel,entities,se,
                                      curvekinds,caller,parts)
    i=BRep._skip_name(se.args)
    i>length(se.args) && throw(ArgumentError(
        "$caller: $(se.kind) #$(se.id) has no face list"))
    flist=se.args[i]
    flist isa Vector || throw(ArgumentError(
        "$caller: $(se.kind) #$(se.id) face list is malformed"))
    out=Tuple{Int,Int}[]
    for fref in flist
        fe=BRep._deref_entity(entities,fref)
        (fe!==nothing &&
         fe.kind in BRep._STEP_BREP_FACE_KINDS) || throw(ArgumentError(
            "$caller: $(se.kind) #$(se.id) member is not a face"))
        ftag,_=_occ_import_step_face(m,d,st,kernel,entities,fe,
                                     curvekinds,caller)
        push!(out,(2,ftag));push!(parts,(fe.id,(2,ftag)))
    end
    isempty(out) && throw(ArgumentError(
        "$caller: $(se.kind) #$(se.id) is empty"))
    return out
end

# Surface-root pass: `SHELL_BASED_SURFACE_MODEL` models, orphaned
# `OPEN_SHELL`/`CLOSED_SHELL` entities, and stray faces not consumed by
# any shell or solid each bind their member faces as dim-2 entities —
# the `importShapes`/`_multiBind` surface-tier behavior when a STEP file
# holds no transferable solids. `d`/`st`/`curvekinds` are shared across
# roots so faces meeting at a common edge dedupe to one result curve.
function _occ_import_step_surfaces!(m,entities,out,caller,factors,parts,sheets)
    kernel=m.occ_kernel
    # every number that stands for the faces from place `from` on
    note!(from,numbers...)=for face in @view(out[from:end]), number in numbers; push!(parts,(number,face)); end
    d=_OCCImportDedupe(); st=_OCCImportStructural()
    curvekinds=Set{String}()
    consumed=Set{Int}()      # face ids already owned by some shell
    shells=Set{Int}()        # shell ids owned by a surface model
    for e in values(entities)
        if e.kind in BRep._STEP_BREP_SOLID_KINDS ||
           e.kind=="SHELL_BASED_SURFACE_MODEL"
            for a in e.args[2:end]
                items=a isa Vector ? a : Any[a]
                for item in items
                    se=BRep._deref_entity(entities,item)
                    se===nothing && continue
                    # a cavity's ORIENTED_CLOSED_SHELL owns its element
                    # shell: that shell is no orphan surface root
                    se.kind in ("ORIENTED_OPEN_SHELL","ORIENTED_CLOSED_SHELL") &&
                        (se=first(_occ_import_resolve_shell(entities,se,caller)))
                    se.kind in ("OPEN_SHELL","CLOSED_SHELL") ||
                        continue
                    push!(shells,se.id)
                end
            end
        end
    end
    for e in values(entities)
        e.kind in ("OPEN_SHELL","CLOSED_SHELL") || continue
        i=BRep._skip_name(e.args)
        i>length(e.args) && continue
        flist=e.args[i]
        flist isa Vector || continue
        for fref in flist
            fe=BRep._deref_entity(entities,fref)
            fe===nothing || push!(consumed,fe.id)
        end
    end
    done_shells=Set{Int}()
    for e in sort!([e for e in values(entities)
                    if e.kind=="SHELL_BASED_SURFACE_MODEL"];by=e->e.id)
        geometry=_occ_step_geometry(entities,factors,e.id)
        for place in get(sheets,e.id,(nothing,)), a in e.args[2:end]
            items=a isa Vector ? a : Any[a]
            # a placed model has edges of its own
            start=length(out)+1
            place===nothing || ((d,st)=(_OCCImportDedupe(),_OCCImportStructural()))
            for item in items
                se=BRep._deref_entity(entities,item)
                se===nothing && throw(ArgumentError(
                    "$caller: SHELL_BASED_SURFACE_MODEL #$(e.id) " *
                    "references a missing shell"))
                se=first(_occ_import_resolve_shell(entities,se,caller))
                se.kind in ("OPEN_SHELL","CLOSED_SHELL") ||
                    throw(ArgumentError(
                        "$caller: SHELL_BASED_SURFACE_MODEL #$(e.id) " *
                        "references $(se.kind) #$(se.id) where a shell " *
                        "was expected"))
                place===nothing && se.id in done_shells && continue
                push!(done_shells,se.id);from=length(out)+1
                append!(out,_occ_import_step_shell_faces(
                    m,d,st,kernel,geometry,se,curvekinds,caller,parts))
                note!(from,e.id,se.id)
            end
            place===nothing || _occ_step_place_roots!(m,out[start:end],place,caller)
        end
    end
    # orphan shells (not owned by any solid or surface model)
    for e in sort!([e for e in values(entities)
                    if e.kind in ("OPEN_SHELL","CLOSED_SHELL") &&
                       !(e.id in shells)];by=e->e.id)
        from=length(out)+1
        append!(out,_occ_import_step_shell_faces(
            m,d,st,kernel,_occ_step_geometry(entities,factors,e.id),e,curvekinds,caller,parts))
        note!(from,e.id)
    end
    # stray faces outside every shell
    for e in sort!([e for e in values(entities)
                    if e.kind in BRep._STEP_BREP_FACE_KINDS &&
                       !(e.id in consumed)];by=e->e.id)
        ftag,_=_occ_import_step_face(m,d,st,kernel,_occ_step_geometry(entities,factors,e.id),e,
                                     curvekinds,caller)
        push!(out,(2,ftag));note!(length(out),e.id)
    end
    return out
end

# ── free curves and points (GEOMETRIC_CURVE_SET) ────────────────────────────
#
# A wireframe representation's GEOMETRIC_CURVE_SET / GEOMETRIC_SET lists free
# curves and points (Gmsh 4.15.2 writes its free curves so, one TRIMMED_CURVE
# per curve). OpenCASCADE's reader makes every curve one edge with its own end
# vertices and every point a vertex; `_multiBind` binds them after the solids
# and faces, curves before points.

_occ_step_curve_set(kind)=kind=="GEOMETRIC_CURVE_SET" || kind=="GEOMETRIC_SET"

# Move imported roots by an assembly occurrence's placement.
function _occ_step_place_roots!(m,roots,occ,caller)
    if occ.rotation!=BRep._STEP_OCCURRENCE_IDENTITY[1] ||
            occ.translation!=BRep._STEP_OCCURRENCE_IDENTITY[2]
        R=occ.rotation
        linear=(R[1][1],R[1][2],R[1][3],R[2][1],R[2][2],R[2][3],
                R[3][1],R[3][2],R[3][3])
        t=_AffineTransform(linear,occ.translation,
            NTuple{16,Float64}[],(linear=linear,loc=occ.translation))
        _model_occ_transform!(m,roots,t,caller)
    end
    return roots
end

# A trim value of a TRIMMED_CURVE in the basis curve's parameter: the
# PARAMETER_VALUE or the projection of the CARTESIAN_POINT, the master
# representation's kind first (`StepToGeom::MakeTrimmedCurve`).
function _occ_import_trim_parameter(entities,trim,cartesian,project,caller)
    items=trim isa Vector ? trim : Any[trim]
    for pass in (cartesian ? (:point,:parameter) : (:parameter,:point)), item in items
        if pass===:parameter
            item isa BRep.StepEntity && item.kind=="PARAMETER_VALUE" &&
                length(item.args)==1 && item.args[1] isa Real &&
                !(item.args[1] isa Bool) && isfinite(item.args[1]) &&
                return Float64(item.args[1])
        else
            item isa BRep.StepEntity && continue
            p=BRep._deref_point(entities,item)
            p===nothing || return project(p)
        end
    end
    throw(ArgumentError("$caller: TRIMMED_CURVE trim has no parameter or point"))
end

# One free curve entity → its bound edge tag. The edge follows OpenCASCADE's
# Geom_TrimmedCurve: on a line or a B-spline it runs from the first trim to
# the second, whatever the sense flag (U1 > U2 reverses the basis); on a
# circle or an ellipse it runs from the first trim to the second with the
# basis' direction (sense .T.) or against it (.F.), the start brought into
# [0, 2π) and the span into (0, 2π] (ElCLib::AdjustPeriodic).
function _occ_import_free_curve!(m,entities,curve,caller)
    kernel=m.occ_kernel
    trims=nothing; sense=true; cartesian=false
    if curve.kind=="TRIMMED_CURVE"
        length(curve.args)==6 || throw(ArgumentError(
            "$caller: TRIMMED_CURVE #$(curve.id) is truncated"))
        basis=BRep._deref_entity(entities,curve.args[2])
        basis===nothing && throw(ArgumentError(
            "$caller: TRIMMED_CURVE #$(curve.id) references a missing basis curve"))
        flag=BRep._brep_enum(curve.args[5])
        flag===nothing && throw(ArgumentError(
            "$caller: TRIMMED_CURVE #$(curve.id) has no sense flag"))
        trims=(curve.args[3],curve.args[4]); sense=flag
        cartesian=curve.args[6]==".CARTESIAN."
        curve=basis
    end
    geometry=kind=nothing; ends=nothing
    if curve.kind=="LINE"
        trims===nothing && throw(ArgumentError(
            "$caller: LINE #$(curve.id) of a curve set is unbounded"))
        length(curve.args)>=3 || throw(ArgumentError("$caller: LINE #$(curve.id) is truncated"))
        o=BRep._deref_point(entities,curve.args[2])
        vec=BRep._deref_entity(entities,curve.args[3])
        (o!==nothing && vec!==nothing && vec.kind=="VECTOR" && length(vec.args)>=3 &&
         vec.args[3] isa Real) ||
            throw(ArgumentError("$caller: LINE #$(curve.id) is malformed"))
        dir=BRep._brep_vunit(BRep._deref_direction(entities,vec.args[2]),caller)
        # Geom_Line's parameter is the distance along the unit direction;
        # the STEP parameter counts the vector's magnitude (a length)
        scale=Float64(vec.args[3])*(entities isa _OCCStepGeometry ? entities.factor : 1.0)
        (isfinite(scale) && scale>0) || throw(ArgumentError(
            "$caller: LINE #$(curve.id) has a non-positive vector magnitude"))
        onto_line=p->BRep._brep_vdot(BRep._brep_vsub(p,o),dir)/scale
        ta=scale*_occ_import_trim_parameter(entities,trims[1],cartesian,onto_line,caller)
        tb=scale*_occ_import_trim_parameter(entities,trims[2],cartesian,onto_line,caller)
        abs(tb-ta)>_OCC_CONFUSION || throw(ArgumentError(
            "$caller: TRIMMED_CURVE over LINE #$(curve.id) is empty"))
        if ta>tb
            dir=(-dir[1],-dir[2],-dir[3]); ta,tb=-ta,-tb
        end
        geometry=(occ=:line,origin=o,dir=dir,t0=ta,t1=tb)
        kind=:line
        ends=(ntuple(i->o[i]+ta*dir[i],3),ntuple(i->o[i]+tb*dir[i],3))
    elseif curve.kind in ("CIRCLE","ELLIPSE")
        ellipse=curve.kind=="ELLIPSE"
        C,n,X,Y,r=_occ_import_conic(entities,curve,caller;r2=ellipse)
        rx,ry=ellipse ? r : (r,r)
        (isfinite(rx) && isfinite(ry) && rx>0 && ry>0) || throw(ArgumentError(
            "$caller: $(curve.kind) #$(curve.id) radii must be finite and positive"))
        unit=entities isa _OCCStepGeometry ? entities.angle : 1.0
        g=(center=C,X=X,Y=Y)
        onto_conic=p->_occ_import_theta(g,p;rx=rx,ry=ry)/unit
        ta,tb=0.0,_OCC_TWO_PI
        if trims!==nothing
            a=unit*_occ_import_trim_parameter(entities,trims[1],cartesian,onto_conic,caller)
            b=unit*_occ_import_trim_parameter(entities,trims[2],cartesian,onto_conic,caller)
            if !sense
                # the reversed conic (Z and Y negated) runs s = 2π − t
                n=(-n[1],-n[2],-n[3]); Y=(-Y[1],-Y[2],-Y[3])
                a,b=_OCC_TWO_PI-a,_OCC_TWO_PI-b
            end
            ta=mod(a,_OCC_TWO_PI)
            _OCC_TWO_PI-ta<1e-9 && (ta-=_OCC_TWO_PI)
            span=mod(b-ta,_OCC_TWO_PI)
            span<1e-9 && (span=_OCC_TWO_PI)
            tb=ta+span
        end
        geometry=ellipse ?
            (occ=:ellipse,center=C,X=X,Y=Y,n=n,rx=rx,ry=ry,t0=ta,t1=tb) :
            (occ=:circle,center=C,X=X,Y=Y,n=n,r=rx,t0=ta,t1=tb)
        kind=ellipse ? :ellipse : :circle
        point=t->(sc=sincos(t); ntuple(i->C[i]+rx*sc[2]*X[i]+ry*sc[1]*Y[i],3))
        ends=tb-ta==_OCC_TWO_PI ? (point(ta),) : (point(ta),point(tb))
    else
        nc=if curve.kind=="POLYLINE"
            refs=length(curve.args)>=2 ? curve.args[2] : nothing
            pts=refs isa Vector ? [BRep._deref_point(entities,r) for r in refs] : nothing
            (pts===nothing || length(pts)<2 || any(isnothing,pts)) && throw(ArgumentError(
                "$caller: POLYLINE #$(curve.id) needs two or more points"))
            k=length(pts)
            NURBS.NURBSCurve(1,Float64[0.0;0.0:Float64(k-1);Float64(k-1)],
                             NTuple{3,Float64}[p for p in pts],ones(k))
        else
            BRep._step_nurbs_curve(curve,entities)
        end
        nc===nothing && throw(ArgumentError(
            "$caller: free curve #$(curve.id) is a $(curve.kind); only LINE, " *
            "CIRCLE, ELLIPSE, POLYLINE and B-spline curves import"))
        cv=_ModelOCCNURBSCurve(:bspline,nc)
        lo,hi=_model_occ_curve_bounds(cv)
        closed=_model_occ_vertices_coincide(first(_model_occ_curve_d2(cv,lo)),
                                            first(_model_occ_curve_d2(cv,hi)))
        ta,tb=lo,hi
        if trims!==nothing
            onto_curve=p->_model_occ_curve_project(cv,p,lo,hi)[1]
            # out-of-range trims are clamped to the domain, as OpenCASCADE does
            ta=clamp(_occ_import_trim_parameter(entities,trims[1],cartesian,onto_curve,caller),lo,hi)
            tb=clamp(_occ_import_trim_parameter(entities,trims[2],cartesian,onto_curve,caller),lo,hi)
            # on a closed curve the other order (or the other sense) crosses
            # its seam; a full trim with equal ends is the whole curve
            if closed && abs(tb-ta)<=1e-9*max(1.0,hi-lo)
                ta,tb=lo,hi
            elseif closed && (ta<tb)!=sense
                throw(ArgumentError("$caller: TRIMMED_CURVE over the closed " *
                    "$(curve.kind) #$(curve.id) runs across its seam; only trims " *
                    "within its parameter domain import"))
            end
            abs(tb-ta)>1e-9*max(1.0,hi-lo) || throw(ArgumentError(
                "$caller: TRIMMED_CURVE over $(curve.kind) #$(curve.id) is empty"))
            if ta>tb
                T=nc.knots[1]+nc.knots[end]
                cv=_ModelOCCNURBSCurve(:bspline,_occ_import_reverse_nurbs(nc))
                ta,tb=T-ta,T-tb
            end
        end
        geometry=(occ=:copied_curve,curve=cv,t0=ta,t1=tb)
        kind=:copied_curve
        pa=first(_model_occ_curve_d2(cv,ta)); pb=first(_model_occ_curve_d2(cv,tb))
        ends=_model_occ_vertices_coincide(pa,pb) ? (pa,) : (pa,pb)
    end
    tags=[_model_occ_add_point!(m,p[1],p[2],p[3]) for p in ends]
    ids=UInt64[kernel.bindings[(0,t)] for t in tags]
    length(ids)==1 && push!(ids,ids[1])
    allocated=_model_occ_next_tag(kernel,1,-1,caller)
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    _model_occ_bind_shape!(kernel,1,allocated,id,
        _ModelOCCShape(1,(kind=kind,geometry=geometry),ids))
    kernel.next_shape=id+UInt64(1)
    return allocated
end

# The free curves (`points=false`) or points (`true`) of one curve set.
function _occ_import_curve_set!(m,entities,set,points,caller)
    i=BRep._skip_name(set.args)
    elements=i<=length(set.args) ? set.args[i] : nothing
    elements isa Vector || throw(ArgumentError(
        "$caller: $(set.kind) #$(set.id) element list is malformed"))
    out=Tuple{Int,Int}[]
    for ref in elements
        item=BRep._deref_entity(entities,ref)
        item===nothing && throw(ArgumentError(
            "$caller: $(set.kind) #$(set.id) references a missing element"))
        if item.kind=="CARTESIAN_POINT"
            points || continue
            p=BRep._deref_point(entities,ref)
            p===nothing && throw(ArgumentError("$caller: malformed STEP point #$(item.id)"))
            push!(out,(0,_model_occ_add_point!(m,p[1],p[2],p[3])))
        elseif !points
            push!(out,(1,_occ_import_free_curve!(m,entities,item,caller)))
        end
    end
    return out
end

# `highestDimOnly=false` returns every lower-dimensional occurrence in the
# imported topology, including repeated shared edges and their endpoints.
# Existing entities outside these roots do not belong to this call's result.
function _occ_import_results(m,roots,highest_dim_only,caller)
    isempty(roots) && return roots
    if highest_dim_only
        top=maximum(first,roots)
        return Tuple{Int,Int}[root for root in roots if first(root)==top]
    end
    kernel=m.occ_kernel
    tiers=ntuple(_->Tuple{Int,Int}[],4)
    stack=UInt64[kernel.bindings[root] for root in reverse(roots)]
    while !isempty(stack)
        id=pop!(stack)
        shape=kernel.shapes[id]
        shape.dimension>=0 && push!(tiers[shape.dimension+1],kernel.shape_tags[id])
        append!(stack,reverse!(collect(_model_occ_parts(shape))))
    end
    return reduce(vcat,reverse(tiers))
end

# One placed instance of an assembly part: its solid, the rigid map from the
# part's coordinates to the root's (p -> rotation*p + translation, rotation
# as rows) and its product path name.
struct _OCCStepOccurrence
    brep::Any
    rotation::NTuple{3,NTuple{3,Float64}}
    translation::NTuple{3,Float64}
    name::String
end

# The placement of its own that each representation has among its items, by the numbers of the
# other items: OpenCASCADE moves by it what a part shows that stands in no assembly. A
# placement to which an assembly refers does not count, and the last one does.
function _occ_step_own_placements(entities,factors,caller)
    referred=Set{Int}()
    for e in values(entities)
        e.kind=="ITEM_DEFINED_TRANSFORMATION" && length(e.args)==4 || continue
        for item in (BRep._deref_entity(entities,e.args[3]),BRep._deref_entity(entities,e.args[4]))
            item===nothing || push!(referred,item.id)
        end
    end
    placed=Dict{Int,_OCCStepOccurrence}()
    for rep in values(entities)
        endswith(rep.kind,"SHAPE_REPRESENTATION") && length(rep.args)>=2 && rep.args[2] isa Vector || continue
        items=filter(!isnothing,[BRep._deref_entity(entities,ref) for ref in rep.args[2]])
        own=nothing
        for item in items
            item.kind=="AXIS2_PLACEMENT_3D" && !(item.id in referred) || continue
            a,z,x,y=_occ_import_placement(_occ_step_geometry(entities,factors,rep.id),item,caller)
            R=ntuple(i->(x[i],y[i],z[i]),3)
            (R,a)==BRep._STEP_OCCURRENCE_IDENTITY || (own=_OCCStepOccurrence(rep,R,a,""))
        end
        own===nothing || foreach(item->placed[item.id]=own,items)
    end
    return placed
end

# The rigid placement of a child representation in its parent's coordinates
# from two frames, `item1` in the child and `item2` in the parent, as OpenCASCADE's
# reader computes it (gp_Trsf::SetTransformation from item 2 to item 1):
# p -> A*(B'*p + b - a), with the frames' axes as the rows of A and B. It carries the
# child frame onto the parent frame unless both are turned.
function _occ_step_item_transform(entities,item1,item2,factors,child,parent)
    a,A=BRep._step_occurrence_frame(_occ_step_geometry(entities,factors,child),item1)
    b,B=BRep._step_occurrence_frame(_occ_step_geometry(entities,factors,parent),item2)
    R=ntuple(i->ntuple(j->sum(A[i][k]*B[j][k] for k in 1:3),3),3)
    return R,ntuple(i->sum(A[i][k]*(b[k]-a[k]) for k in 1:3),3)
end

function _occ_step_compose(P,p,C,c)
    R=ntuple(i->ntuple(j->P[i][1]*C[1][j]+P[i][2]*C[2][j]+P[i][3]*C[3][j],3),3)
    t=ntuple(i->p[i]+P[i][1]*c[1]+P[i][2]*c[2]+P[i][3]*c[3],3)
    return R,t
end

# STEP product assemblies (`CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` binding a
# transformed representation relationship to a `NEXT_ASSEMBLY_USAGE_
# OCCURRENCE`): every root-to-part path places one instance, children in the
# order of their usages, as OpenCASCADE's STEP reader lays them out. A MAPPED_ITEM
# places the solids of another representation in the same way. `nothing`
# when the file has no such placements (plain parts import as they are).
function _occ_step_assembly_occurrences(entities,representation_factors,own)
    placements=BRep.StepEntity[]
    for e in values(entities)
        e.kind=="CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" && push!(placements,e)
    end
    isempty(placements) && !any(e->e.kind=="MAPPED_ITEM",values(entities)) && return nothing
    # parent representation id => [(usage id, child representation id,
    # rotation, translation, usage name)]
    children=Dict{Int,Vector{Tuple{Int,Int,NTuple{3,NTuple{3,Float64}},
                                   NTuple{3,Float64},String}}}()
    indegree=Dict{Int,Int}()
    parent_names=Dict{Int,String}()
    for c in placements
        length(c.args)==2 || return nothing
        relation=BRep._deref_entity(entities,c.args[1])
        shape=BRep._deref_entity(entities,c.args[2])
        (relation===nothing || shape===nothing) && return nothing
        parts=BRep._step_relationship_parts(relation)
        (haskey(parts,"REPRESENTATION_RELATIONSHIP") &&
         haskey(parts,"REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")) ||
            return nothing
        rr=parts["REPRESENTATION_RELATIONSHIP"].args
        length(rr)==4 || return nothing
        child_rep=BRep._deref_entity(entities,rr[3])
        parent_rep=BRep._deref_entity(entities,rr[4])
        (child_rep===nothing || parent_rep===nothing) && throw(ArgumentError(
            "OCC.importShapes: STEP assembly relationship lacks a representation"))
        child=child_rep.id; parent=parent_rep.id
        isempty(parts["REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"].args) &&
            throw(ArgumentError("OCC.importShapes: missing STEP assembly transformation"))
        idt=BRep._deref_entity(entities,
            parts["REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"].args[1])
        (idt!==nothing && idt.kind=="ITEM_DEFINED_TRANSFORMATION" &&
         length(idt.args)==4) || return nothing
        R,t=_occ_step_item_transform(entities,idt.args[3],idt.args[4],
                                     representation_factors,child,parent)
        usage=length(shape.args)>=3 ? BRep._deref_entity(entities,shape.args[3]) :
            nothing
        uid=usage===nothing ? c.id : usage.id
        name=""
        if usage!==nothing && length(usage.args)>=5
            # the usage's id ("NUT::1"; its name field is often empty)
            usage.args[1] isa AbstractString && (name=String(usage.args[1]))
            pname=_occ_step_product_name(entities,usage.args[5])
            isempty(pname) || (name*="/"*pname)
            root_name=_occ_step_product_name(entities,usage.args[4])
            isempty(root_name) || (parent_names[parent]=root_name)
        end
        list=get(children,parent,nothing)
        if list===nothing
            list=Tuple{Int,Int,NTuple{3,NTuple{3,Float64}},NTuple{3,Float64},
                       String}[]
            children[parent]=list
        end
        push!(list,(uid,child,R,t,name))
        get!(indegree,parent,0)
        indegree[child]=get(indegree,child,0)+1
    end
    # A part outside the assemblies, or a file of mapped items only, begins at its product.
    # Its representation can hold the axes alone and be related to the one with the solids.
    # A representation that belongs to a property of a shape ("Shape for Validation
    # Properties") shows the same solids again and is no part.
    related=Dict{Int,Vector{Int}}()
    for e in values(entities)
        e.kind=="SHAPE_REPRESENTATION_RELATIONSHIP" && length(e.args)==4 || continue
        pair=(BRep._deref_entity(entities,e.args[3]),BRep._deref_entity(entities,e.args[4]))
        any(isnothing,pair) && continue
        push!(get!(related,pair[1].id,Int[]),pair[2].id);push!(get!(related,pair[2].id,Int[]),pair[1].id)
    end
    for e in values(entities)
        e.kind=="SHAPE_DEFINITION_REPRESENTATION" && length(e.args)==2 || continue
        shape=BRep._deref_entity(entities,e.args[1])
        shape!==nothing && shape.kind=="PRODUCT_DEFINITION_SHAPE" && length(shape.args)>=3 || continue
        product=BRep._deref_entity(entities,shape.args[3])
        product!==nothing && startswith(product.kind,"PRODUCT_DEFINITION") || continue
        rep=BRep._deref_entity(entities,e.args[2])
        rep===nothing || any(id->haskey(indegree,id),get(related,rep.id,Int[])) || get!(indegree,rep.id,0)
    end
    occurrences=_OCCStepOccurrence[]
    roots=sort!([p for (p,n) in indegree if n==0])
    # Check the graph before expansion. A rootless component would
    # otherwise silently lose its placements and import unplaced parts.
    # A repeated subassembly can also double the number of instances at
    # every level even when the input is only a few kilobytes.
    queue=copy(roots)
    paths=Dict(root=>1 for root in roots)
    visits=0
    while !isempty(queue)
        parent=pop!(queue)
        visits+=paths[parent]
        visits<=BRep._BREP_MAX_SURFACE_NODES || throw(ArgumentError(
            "OCC.importShapes: STEP assembly expansion exceeds the import limit"))
        haskey(children,parent) || continue
        for (_,child,_,_,_) in children[parent]
            paths[child]=get(paths,child,0)+paths[parent]
            (indegree[child]-=1)==0 && push!(queue,child)
        end
    end
    all(iszero,values(indegree)) || throw(ArgumentError(
        "OCC.importShapes: cyclic STEP assembly"))
    identity=BRep._STEP_OCCURRENCE_IDENTITY
    for root in roots
        # Gmsh names a part instance by its XCAF label path:
        # Shapes/<root product>/<usage>/<product>/...
        _occ_step_place!(occurrences,entities,children,related,representation_factors,root,
                         identity[1],identity[2],"Shapes/"*get(parent_names,root,""),0,own)
    end
    isempty(occurrences) && return nothing
    return occurrences
end

# PRODUCT_DEFINITION -> formation -> PRODUCT name ("" when not resolvable)
function _occ_step_product_name(entities,reference)
    pd=BRep._deref_entity(entities,reference)
    (pd===nothing || length(pd.args)<3) && return ""
    formation=BRep._deref_entity(entities,pd.args[3])
    (formation===nothing || length(formation.args)<3) && return ""
    product=BRep._deref_entity(entities,formation.args[3])
    (product===nothing || length(product.args)<2) && return ""
    name=product.args[2]
    return name isa AbstractString ? String(name) : ""
end

function _occ_step_place!(occurrences,entities,children,related,factors,rep,R,t,path,depth,own=nothing)
    depth>64 && throw(ArgumentError("OCC.importShapes: STEP assembly nesting exceeds 64"))
    for id in (rep,get(related,rep,Int[])...)
        entity=get(entities,id,nothing)
        entity!==nothing && length(entity.args)>=2 && entity.args[2] isa Vector || continue
        # solids and free curve/point sets alike are placed by the path
        for ref in entity.args[2]
            item=BRep._deref_entity(entities,ref)
            item===nothing && continue
            moved=own===nothing ? nothing : get(own,item.id,nothing)
            Ri,ti=moved===nothing ? (R,t) : _occ_step_compose(R,t,moved.rotation,moved.translation)
            if item.kind=="MAPPED_ITEM"
                source,Rm,tm=_occ_step_mapped_item(entities,item,id,factors)
                _occ_step_place!(occurrences,entities,children,related,factors,source,
                    _occ_step_compose(Ri,ti,Rm,tm)...,path,depth+1)
            elseif item.kind in BRep._STEP_BREP_SOLID_KINDS || _occ_step_curve_set(item.kind) ||
                    item.kind=="SHELL_BASED_SURFACE_MODEL"
                length(occurrences)<BRep._BREP_MAX_SURFACE_NODES || throw(ArgumentError(
                    "OCC.importShapes: STEP assembly expansion exceeds the import limit"))
                push!(occurrences,_OCCStepOccurrence(item,Ri,ti,path))
            end
        end
    end
    list=get(children,rep,nothing)
    list===nothing && return nothing
    for (_,child,Rc,tc,name) in sort(list;by=first)
        Rn,tn=_occ_step_compose(R,t,Rc,tc)
        _occ_step_place!(occurrences,entities,children,related,factors,child,Rn,tn,
                         path*"/"*name,depth+1)
    end
    return nothing
end

# The representation that a MAPPED_ITEM shows, and its placement in the representation
# `parent`: between two axis placements as OpenCASCADE computes it, or by an operator
# with its own axes and scale.
function _occ_step_mapped_item(entities,item,parent,factors)
    map=length(item.args)==3 ? BRep._deref_entity(entities,item.args[2]) : nothing
    source=map!==nothing && map.kind=="REPRESENTATION_MAP" && length(map.args)==2 ?
        BRep._deref_entity(entities,map.args[2]) : nothing
    source===nothing && throw(ArgumentError(
        "OCC.importShapes: MAPPED_ITEM #$(item.id) lacks its representation"))
    target=BRep._deref_entity(entities,item.args[3])
    if target!==nothing && target.kind=="CARTESIAN_TRANSFORMATION_OPERATOR_3D"
        R,t=BRep._step_occurrence_cartesian_transform(_occ_step_geometry(entities,factors,parent),target)
        return source.id,R,t
    end
    return source.id,_occ_step_item_transform(entities,map.args[1],item.args[3],factors,source.id,parent)...
end

# A missing member of a late root must not publish any of the earlier
# roots, advance public tag counters or overwrite assembly labels.
function _occ_import_staging(m::GeoModel)
    scratch=GeoModel()
    scratch.occ_kernel=deepcopy(m.occ_kernel)
    kernel=scratch.occ_kernel
    # The GEO OCC route runs mid-script. Imported tags must start above
    # native entities that are already present in the public model.
    for d in 0:3
        kernel.maxima[d+3]=max(kernel.maxima[d+3],m.next_tag[d+1])
    end
    isempty(m.loops) || (kernel.maxima[2]=max(kernel.maxima[2],maximum(keys(m.loops))))
    isempty(m.surface_loops) ||
        (kernel.maxima[1]=max(kernel.maxima[1],maximum(keys(m.surface_loops))))
    return scratch
end

function _model_occ_import_shapes(m::GeoModel,path;highest_dim_only=true,
                                  format="",caller="OCC.importShapes",
                                  labels=m.meshing.rules.import_labels)
    format isa AbstractString || throw(ArgumentError(
        "$caller: format must be a string"))
    format in ("","step","iges","brep") || throw(ArgumentError(
        "$caller: unknown CAD format $(repr(format)); expected step, iges or brep"))
    isfile(path) || throw(ArgumentError("$caller: missing file $path"))
    ext=lowercase(splitext(path)[2])
    selected=isempty(format) ? (ext in (".igs",".iges") ? "iges" :
        ext==".brep" ? "brep" : "step") : format
    if selected=="brep"
        return _model_occ_import_brep(m,path;
            highest_dim_only=highest_dim_only,caller=caller)
    end
    scratch=_occ_import_staging(m)
    roots=selected=="iges" ?
        _model_occ_import_iges(scratch,path;highest_dim_only,caller) :
        _model_occ_import_step(scratch,path,caller;highest_dim_only,labels)
    result=_occ_import_results(scratch,roots,highest_dim_only,caller)
    m.occ_kernel=scratch.occ_kernel
    return result
end

# Shapes that `StepExport.repaired_shapes` has written, with the labels of the original
# file and, if asked, a solid for every closed shell of free faces.
function _model_occ_import_repaired(m::GeoModel,path,solids;labels,caller,highest_dim_only=true)
    listed=_model_occ_import_shapes(m,path;format="step",caller,highest_dim_only=false,labels=false)
    kernel=m.occ_kernel;append!(kernel.labels,labels)
    made=solids ? _model_occ_loose_solids!(m,UInt64[kernel.bindings[entry] for entry in listed if entry[1]==2]) :
        Tuple{Int,Int}[]
    result=[made;listed]
    highest_dim_only || return result
    top=maximum(first,result)
    return Tuple{Int,Int}[entry for entry in result if entry[1]==top]
end

function _model_occ_import_step(m::GeoModel,path,caller;highest_dim_only=false,labels=true)
    source=read(path,String)
    occursin("ISO-10303-21",source) || throw(ArgumentError(
        "$caller: $path is not an ISO-10303-21 STEP file"))
    entities=BRep.parse_step_entities(source)
    breps=sort!([e for e in values(entities)
                 if e.kind in BRep._STEP_BREP_SOLID_KINDS]; by=e->e.id)
    out=Tuple{Int,Int}[]
    representations=(BRep._STEP_OCCURRENCE_REPRESENTATIONS...,
                     "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
                     "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION")
    factors,representation_factors=BRep._step_representation_units(
            entities,representations,NTuple{2,Float64}) do units
        (units["LENGTH_UNIT"].factor,get(units,"PLANE_ANGLE_UNIT",(factor=1.0,)).factor)
    end
    own=_occ_step_own_placements(entities,representation_factors,caller)
    occurrences=_occ_step_assembly_occurrences(entities,representation_factors,own)
    colors=labels ? _occ_step_colors(entities) : Dict{Int,NTuple{2,Union{Nothing,NTuple{4,Int}}}}()
    names,together=labels ? _occ_step_part_names(entities) : (Dict{Int,String}(),Set{Int}())
    # free curve and point sets with their placement (`nothing`: unplaced)
    curve_sets=Tuple{BRep.StepEntity,Union{Nothing,_OCCStepOccurrence}}[]
    # the placements of a surface model
    sheets=Dict{Int,Vector{_OCCStepOccurrence}}()
    if occurrences===nothing
        for brep in breps
            geometry=_occ_step_geometry(entities,factors,brep.id)
            parts=Tuple{Int,Tuple{Int,Int}}[]
            solids=_occ_import_step_solid(m,brep,geometry,caller;parts,colors)
            haskey(own,brep.id) && _occ_step_place_roots!(m,solids,own[brep.id],caller)
            append!(out,solids)
            labels && _occ_step_label!(m,only(solids),brep.id,get(names,brep.id,""),colors,parts)
        end
        for e in sort!([e for e in values(entities) if _occ_step_curve_set(e.kind)];
                       by=e->e.id)
            push!(curve_sets,(e,get(own,e.id,nothing)))
        end
    else
        # an assembly: every placed instance of a part is a solid of its own,
        # moved by the transforms along its product path, in the order of
        # the usages (examples/boolean/as1-tu-203.stp: 5 parts, 18 solids)
        for occ in occurrences
            if _occ_step_curve_set(occ.brep.kind)
                push!(curve_sets,(occ.brep,occ)); continue
            elseif occ.brep.kind=="SHELL_BASED_SURFACE_MODEL"
                push!(get!(sheets,occ.brep.id,_OCCStepOccurrence[]),occ); continue
            end
            geometry=_occ_step_geometry(entities,factors,occ.brep.id)
            parts=Tuple{Int,Tuple{Int,Int}}[]
            solids=_occ_import_step_solid(m,occ.brep,geometry,caller;parts,colors)
            _occ_step_place_roots!(m,solids,occ,caller)
            labels && _occ_step_label!(m,only(solids),occ.brep.id,
                occ.brep.id in together ? "" : occ.name,colors,parts)
            append!(out,solids)
        end
    end
    # `SHELL_BASED_SURFACE_MODEL`/`OPEN_SHELL`/loose-face roots bind their
    # member faces as dim-2 entities — upstream `_multiBind` reaches the
    # surface tier when no transferable solid is present, and the same
    # faces stay usable as Boolean operands. With `highestDimOnly` it stops
    # after the solids: a free face next to a solid is never bound (Gmsh
    # 4.15.2 imports a box and a free rectangle as the box alone), so no tag
    # is consumed for it either.
    if !(highest_dim_only && !isempty(out))
        parts=Tuple{Int,Tuple{Int,Int}}[]
        for (id,place) in own
            occurrences===nothing && (sheets[id]=[place])
        end
        _occ_import_step_surfaces!(m,entities,out,caller,factors,parts,sheets)
        labels && _occ_step_label_faces!(m,names,colors,parts)
    end
    # Free curves, then free points: `_multiBind`'s edge and vertex tiers,
    # each reached only below an empty higher tier when highestDimOnly is set.
    for points in (false,true)
        (highest_dim_only && !isempty(out)) && break
        for (set,occ) in curve_sets
            got=_occ_import_curve_set!(m,_occ_step_geometry(entities,factors,set.id),
                                       set,points,caller)
            isempty(got) && continue
            occ===nothing || _occ_step_place_roots!(m,got,occ,caller)
            append!(out,got)
        end
    end
    isempty(out) && throw(ArgumentError(
        "$caller: no MANIFOLD_SOLID_BREP/FACETED_BREP/BREP_WITH_VOIDS " *
        "or SHELL_BASED_SURFACE_MODEL/OPEN_SHELL/face roots or free " *
        "curves and points (GEOMETRIC_CURVE_SET) found in $path"))
    return out
end

include("ModelOCCImportSeams.jl")
include("ModelOCCBREP.jl")

# ── `healShapes` ──────────────────────────────────────────────────────────────
#
# `OCC_Internals::healShapes`: vertices within `tolerance` of each other
# (`Precision::Confusion` default) become one, and so do edges with the same ends that
# run within `tolerance` of each other. Then, with `sewFaces` and `makeSolids`, every
# closed shell of loose faces becomes a solid. Returns the healed entities, highest
# dimension first. Of the shapes that become one the lowest tag stays. Entities keep
# their tags, where Gmsh numbers the whole model again, and solids that are already
# there stay, where Gmsh 4.15.2 leaves two boxes as twelve faces. As in Gmsh, sewing the
# whole model drops the points and curves that no face uses. Faces and curves are not
# fitted again: healing moves topology, not geometry.
function _model_occ_heal_shapes(m::GeoModel,dim_tags;tolerance=-1.0,
                                fixDegenerated=true,fixSmallEdges=true,
                                fixSmallFaces=true,sewFaces=true,
                                makeSolids=true,
                                caller="OCC.healShapes")
    kernel=m.occ_kernel
    tol=tolerance>0.0 ? Float64(tolerance) : _OCC_CONFUSION
    roots=Tuple{Int,Int}[]
    if isempty(dim_tags)
        for (d,t) in keys(kernel.bindings)
            d>=0 && push!(roots,(d,t))
        end
    else
        for (d,t) in dim_tags
            d=Int(d); t=abs(Int(t))
            haskey(kernel.bindings,(d,t)) || throw(ArgumentError(
                "$caller: unknown OCC entity ($d,$t)"))
            push!(roots,(d,t))
        end
    end
    seen=_model_occ_closure(kernel,UInt64[kernel.bindings[r] for r in roots])
    # those of one dimension, by their tags
    order(d)=sort!(UInt64[id for id in seen if kernel.shapes[id].dimension==d];
                   by=id->(get(kernel.shape_tags,id,(d,typemax(Int))),id))
    # vertices
    canon=Dict{UInt64,UInt64}();ids=order(0)
    if !isempty(ids)
        at(id)=kernel.shapes[id].geometry.point
        near=_PointIndex{UInt64}(max(tol,_point_index_cell(maximum(id->maximum(abs,at(id)),ids;init=1.0))))
        for id in ids
            rep=Ref(UInt64(0))
            _point_index_near((_,k)->rep[]==0 && (rep[]=k),near,at(id),tol)
            rep[]==0 ? _point_index_add!(near,at(id),id) : (canon[id]=rep[])
        end
    end
    for id in seen
        sh=kernel.shapes[id]
        sh.dimension==1 && any(c->haskey(canon,c),sh.children) &&
            (kernel.shapes[id]=_ModelOCCShape(1,sh.geometry,UInt64[get(canon,c,c) for c in sh.children]))
    end
    # edges, with the map from the parameter of the one that stays
    ecanon=Dict{UInt64,UInt64}()
    if fixSmallEdges || sewFaces
        turned=_occ_weld_edges!(ecanon,kernel,order(1),tol)
        # wires and shells take the edge that stays, and faces its trace
        for id in seen
            sh=kernel.shapes[id]
            sh.dimension==2 && _occ_move_traces!(kernel,id,ecanon,turned,caller)
        end
        for id in seen
            sh=kernel.shapes[id]
            hasproperty(sh.geometry,:uses) && any(((u,_),)->haskey(ecanon,u),sh.geometry.uses) || continue
            uses=Tuple{UInt64,Bool}[(get(ecanon,u,u),r⊻get(turned,u,false)) for (u,r) in sh.geometry.uses]
            kernel.shapes[id]=_ModelOCCShape(sh.dimension,merge(sh.geometry,(uses=uses,)),first.(uses))
        end
    end
    points=Dict{Int,Int}(last(kernel.shape_tags[id])=>last(kernel.shape_tags[rep]) for (id,rep) in canon
                         if haskey(kernel.shape_tags,id) && haskey(kernel.shape_tags,rep))
    isempty(points) || _model_occ_rekey_pcurves!(kernel,Dict(id=>kernel.shapes[id] for id in seen
        if kernel.shapes[id].dimension==2),Dict{Int,Int}();tagmap0=points)
    # what is welded away loses its tag, and in a sewn model what no face uses
    gone=collect(UInt64,Iterators.flatten((keys(canon),keys(ecanon))))
    if isempty(dim_tags) && sewFaces && any(id->kernel.shapes[id].dimension==2,seen)
        used=Set(_model_occ_closure(kernel,UInt64[id for id in seen if kernel.shapes[id].dimension>=2]))
        append!(gone,id for id in seen if !(id in used) && kernel.shapes[id].dimension in (0,1))
    end
    for id in gone
        entry=get(kernel.shape_tags,id,nothing)
        entry===nothing && continue
        _model_occ_entity_map_unbind!(kernel.entity_maps[first(entry)+3],last(entry))
        delete!(kernel.bindings,entry);delete!(kernel.shape_tags,id)
        push!(kernel.removed,entry);kernel.changed=true
    end
    sewFaces && makeSolids && append!(roots,_model_occ_loose_solids!(m,
        UInt64[id for id in seen if kernel.shapes[id].dimension==2]))
    healed=Set{Tuple{Int,Int}}()
    for root in roots
        haskey(kernel.bindings,root) || continue
        for id in _model_occ_closure(kernel,UInt64[kernel.bindings[root]])
            entry=get(kernel.shape_tags,id,nothing)
            entry===nothing || entry[1]<0 || push!(healed,entry)
        end
    end
    return sort!(collect(healed);by=entry->(-entry[1],entry[2]))
end

# Edges with the same ends that run within `tol` of each other: `ecanon` gets the one that
# stays for each of the others. Returns whether they run against it.
function _occ_weld_edges!(ecanon,kernel,ids,tol)
    turned=Dict{UInt64,Bool}();between=Dict{NTuple{2,UInt64},Vector{UInt64}}()
    record(id)=kernel.shapes[id].geometry.geometry
    for id in ids
        get(record(id),:occ,nothing) in (nothing,:degenerate) && continue
        a,b=first(kernel.shapes[id].children),last(kernel.shapes[id].children)
        others=get!(Vector{UInt64},between,minmax(a,b))
        c2,lo2,hi2=_brep_record_curve(record(id))
        for other in others
            c1,lo1,hi1=_brep_record_curve(record(other))
            on(s)=(P=_brep_curve_eval(c2,lo2+(hi2-lo2)*s);_brep_curve_distance(c1,P,lo1,hi1)<=tol)
            all(on,(0.13,0.31,0.5,0.72,0.89)) || continue
            ecanon[id]=other
            turned[id]=a!=b ? a!=first(kernel.shapes[other].children) :
                _b3dot(last(_brep_curve_d1(c1,lo1)),last(_brep_curve_d1(c2,lo2)))<0
            break
        end
        haskey(ecanon,id) || push!(others,id)
    end
    return turned
end

# The face `id` takes over the traces of its welded edges for those that stay.
function _occ_move_traces!(kernel,id,ecanon,turned,caller)
    sh=kernel.shapes[id];rec=sh.geometry.geometry
    rec isa NamedTuple && hasproperty(rec,:pcurves) || return nothing
    traces=copy(rec.pcurves);tag(e)=last(kernel.shape_tags[e])
    moved=unique(u for w in sh.children for (u,_) in kernel.shapes[w].geometry.uses if haskey(ecanon,u))
    isempty(moved) && return nothing
    for u in moved
        entry=pop!(traces,tag(u),nothing);entry===nothing && continue
        old=kernel.shapes[u].geometry.geometry;new=kernel.shapes[ecanon[u]].geometry.geometry
        c1,lo,hi=_brep_record_curve(new);c2,start,stop=_brep_record_curve(old)
        t0,t1=turned[u] ? (stop,start) : (start,stop)
        # one curve over other parameters, or another curve of the same course
        α=(t1-t0)/(hi-lo);β=t0-α*lo
        same=all(s->_b3dist(_brep_curve_eval(c1,s),_brep_curve_eval(c2,α*s+β))<=1e-9*max(1.0,_b3norm(_brep_curve_eval(c1,s))),
                 (lo+0.21(hi-lo),lo+0.5(hi-lo),lo+0.83(hi-lo)))
        function trace(pc)
            pc===nothing && return nothing
            plain,against=if same && _brep_pc_reparamable(pc,α,_BREP_TOL)
                _brep_pc_reparam(pc,α,β,_BREP_TOL,caller)
            else
                p,neg=_brep_pc_on_surface(rec,c1,lo,hi,_BREP_TOL,caller)
                at=_brep_pc_eval(p,neg ? -lo : lo);want=_brep_pc_eval(pc,t0)
                pu,pv=_brep_uperiod(rec),_brep_vperiod(rec)
                pu>0 && (p=_brep_shift_pc(p,pu*round((at[1]-want[1])/pu)))
                pv>0 && (p=_brep_shift_pc_v(p,pv*round((at[2]-want[2])/pv)))
                p,neg
            end
            return against ? (neg2d=(plain,),) : plain
        end
        traces[tag(ecanon[u])]=(fwd=trace(entry.fwd),rev=trace(entry.rev))
    end
    kernel.shapes[id]=_ModelOCCShape(2,merge(sh.geometry,(geometry=merge(rec,(pcurves=traces,)),)),sh.children)
    return nothing
end

# A solid for every closed shell among `faces` that no solid uses yet: faces
# joined by common edges, where each edge bounds exactly two of them.
function _model_occ_loose_solids!(m::GeoModel,faces::Vector{UInt64})
    kernel=m.occ_kernel
    used=Set{UInt64}(face for shape in values(kernel.shapes) if shape.dimension==-2
        for (face,_) in shape.geometry.uses)
    loose=sort!([kernel.shape_tags[id][2]=>id for id in faces
        if !(id in used) && haskey(kernel.shape_tags,id)])
    edges=Dict{UInt64,Vector{Int}}()
    senses=[first.(_model_occ_face_edge_senses(kernel,id)) for (_,id) in loose]
    for (index,list) in enumerate(senses),edge in list
        push!(get!(()->Int[],edges,edge),index)
    end
    solids=Tuple{Int,Int}[];placed=falses(length(loose))
    for start in eachindex(loose)
        placed[start] && continue
        shell=[start];placed[start]=true
        for index in shell,edge in senses[index],other in edges[edge]
            placed[other] || (placed[other]=true;push!(shell,other))
        end
        # a face without a free edge (a sphere) is closed by itself
        all(index->all(edge->length(edges[edge])==2,senses[index]),shell) || continue
        loop=_model_occ_add_surface_loop!(m,[loose[index][1] for index in sort!(shell)])
        push!(solids,(3,_model_occ_add_volume!(m,[loop])))
    end
    return solids
end
