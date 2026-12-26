# `gmsh.model.occ` wire and planar-face producers (`addWire`, `addCurveLoop`,
# `addPlaneSurface`, `addRectangle`). Every producer is failure-atomic: all
# input validation and tag/shape reservations precede the publication loop,
# so a rejected call leaves the registry unchanged. `shape_of`/`tag_of`
# resolvers let the same plane-fit logic run against bound kernel shapes
# (`addPlaneSurface`) and pending pre-publication shapes (`addRectangle`).

# Vertices coincide within OCCT's sewing tolerance (`Precision::Confusion`) —
# `BRepBuilderAPI_MakeWire` chains edges on vertex coincidence.
@inline _model_occ_vertices_coincide(p,q)=
    _occ_modulus(_arc_sub(p,q))<=_OCC_CONFUSION

# MakeWire looks up every curve end it does not share among the wire's
# vertices (closer than the vertex tolerance, first in insertion order),
# which scans: building an n-curve wire is O(n^2) in OpenCASCADE (Gmsh:
# 463 ms for a 10000-gon). For large wires the same answer comes from a
# grid of cells four times the tolerance: the tolerance ball around a point
# lies in the 2x2x2 cells nearest it, a quarter cell clear of the others.
# While every |coordinate| < 1e6 the cell coordinates round by less than
# 1e-3 of a cell; beyond that, and below `grid_min` curves, where the scan
# is cheaper, the vertices are scanned.
@inline _model_occ_wire_cell(p)=(floor(Int,p[1]/(4*_OCC_CONFUSION)),
                                 floor(Int,p[2]/(4*_OCC_CONFUSION)),
                                 floor(Int,p[3]/(4*_OCC_CONFUSION)))

# A vertex joins the wire under construction (`myVertices`, an indexed map:
# insertion order, `IsSame` lookup) and, unless `grid===nothing`, its cell
# (`grid` holds a cell's last vertex, `chain` each vertex's predecessor).
function _model_occ_wire_vertex!(order,known,points,grid,chain,kernel,v)
    haskey(known,v) && return nothing
    p=kernel.shapes[v].geometry.point
    push!(order,v); push!(points,p)
    k=length(order); known[v]=k
    if grid!==nothing
        key=_model_occ_wire_cell(p)
        push!(chain,get(grid,key,0)); grid[key]=k
    end
    return nothing
end

# `l < BRep_Tool::Tolerance(V)`, l the `gp_Pnt::Distance`.
@inline function _model_occ_wire_close(p,q)
    dx=p[1]-q[1]; dy=p[2]-q[2]; dz=p[3]-q[3]
    d2=dx*dx+dy*dy+dz*dz
    return d2<4*_OCC_CONFUSION^2 && sqrt(d2)<_OCC_CONFUSION
end

# The first wire vertex, in insertion order, within the vertex tolerance of
# `p`, or 0.
function _model_occ_wire_nearby(points,grid,chain,p)
    if grid===nothing
        for k in eachindex(points)
            _model_occ_wire_close(p,points[k]) && return k
        end
        return 0
    end
    h=4*_OCC_CONFUSION
    fx=p[1]/h; fy=p[2]/h; fz=p[3]/h
    cx=floor(Int,fx); cy=floor(Int,fy); cz=floor(Int,fz)
    sx=fx-cx<0.5 ? -1 : 1; sy=fy-cy<0.5 ? -1 : 1; sz=fz-cz<0.5 ? -1 : 1
    best=0
    for ix in (cx,cx+sx), iy in (cy,cy+sy), iz in (cz,cz+sz)
        k=get(grid,(ix,iy,iz),0)
        while k!=0
            (best==0 || k<best) && _model_occ_wire_close(p,points[k]) && (best=k)
            k=chain[k]
        end
    end
    return best
end

# `TopExp::Vertices` of a wire: the vertices met an odd number of times, the
# one met as a curve start first and the one met as a curve end last; a
# closed wire answers the last curve's end twice, anything other than two
# open ends answers none (0).
function _model_occ_wire_ends(stored)
    odd=Dict{UInt64,Bool}()
    final=UInt64(0)
    for s in stored
        v1,v2=s.rev ? (s.b,s.a) : (s.a,s.b)
        haskey(odd,v1) ? delete!(odd,v1) : (odd[v1]=true)
        haskey(odd,v2) ? delete!(odd,v2) : (odd[v2]=false)
        final=v2
    end
    isempty(odd) && return final,final
    length(odd)==2 || return UInt64(0),UInt64(0)
    head=tail=UInt64(0)
    for (v,starts) in odd
        starts ? (head==0 && (head=v)) : (tail==0 && (tail=v))
    end
    return head,tail
end

# `BRepLib_MakeWire::Add(E)` (OpenCASCADE 7.8.1), one curve at a time, as
# `OCC_Internals::addWire` feeds them. The wire keeps its open ends VF/VL.
# A curve that shares a vertex with the wire, or ends within the vertex
# tolerance of one, joins it: oriented to lead into VF or to continue VL
# (the first curve keeps its own direction); a curve that only comes close
# is copied onto the wire's vertex. A curve touching nothing yet is dropped
# (`DisconnectedWire`, which also keeps the next curve from moving VF/VL).
# A curve met at an inner vertex, or added while an end is unknown, keeps
# its direction and clears both ends (`NonManifoldWire`); a curve added to a
# closed wire recomputes the ends from the whole wire. The tolerance growth
# MakeWire gives a vertex that a copy lands on (`UpdateVertex`, distances
# below 1e-7) is not reproduced. Returns the stored curves `(edge, rev, a,
# b, copied)` — `a`/`b` the curve's start and end vertex after substitution
# — whether the last `Add` succeeded (`IsDone`) and the wire's `Closed` flag.
function _model_occ_make_wire(kernel,edge_ids;grid_min::Int=2048)
    n=length(edge_ids)
    stored=@NamedTuple{edge::UInt64,rev::Bool,a::UInt64,b::UInt64,copied::Bool}[]
    order=UInt64[]; known=Dict{UInt64,Int}(); points=NTuple{3,Float64}[]
    sizehint!(stored,n); sizehint!(order,n+1); sizehint!(known,n+1)
    sizehint!(points,n+1)
    use_grid=n>=grid_min && all(edge_ids) do id
        all(kernel.shapes[id].children) do v
            all(x->abs(x)<1e6,kernel.shapes[v].geometry.point)
        end
    end
    grid=use_grid ? sizehint!(Dict{NTuple{3,Int},Int}(),n+1) : nothing
    chain=sizehint!(Int[],use_grid ? n+1 : 0)
    VF=VL=UInt64(0); state=:done; done=false; closed=false
    for id in edge_ids
        a,b=kernel.shapes[id].children
        if isempty(stored)
            push!(stored,(edge=id,rev=false,a=a,b=b,copied=false))
            _model_occ_wire_vertex!(order,known,points,grid,chain,kernel,a)
            _model_occ_wire_vertex!(order,known,points,grid,chain,kernel,b)
            VF,VL=_model_occ_wire_ends(stored)
            closed=VF!=0 && VF==VL; state=:done; done=true
            continue
        end
        init=closed
        connected=copied=forward=reverse=false
        vertex=UInt64(0)
        if state!==:nonmanifold && (VF==0 || VL==0)
            state=:nonmanifold
        end
        for (VE,leading) in ((a,true),(b,false))
            W=UInt64(0)
            if haskey(known,VE)
                connected=true; vertex=VE; W=VE
            else
                k=_model_occ_wire_nearby(points,grid,chain,
                                         kernel.shapes[VE].geometry.point)
                k==0 || (copied=true; W=order[k])
                copied && (connected=true)
            end
            (W==0 || state===:nonmanifold) && continue
            if VF==VL
                VF==W || (state=:nonmanifold)
            elseif VF==W
                leading ? (reverse=true) : (forward=true)
            elseif VL==W
                leading ? (forward=true) : (reverse=true)
            else
                state=:nonmanifold
            end
        end
        if !connected
            state=:disconnected; done=false
            continue
        end
        ea,eb=a,b
        if !copied
            _model_occ_wire_vertex!(order,known,points,grid,chain,kernel,a)
            _model_occ_wire_vertex!(order,known,points,grid,chain,kernel,b)
        else
            # the copy takes the wire's vertex at each end that has one
            k=_model_occ_wire_nearby(points,grid,chain,kernel.shapes[a].geometry.point)
            if k==0
                _model_occ_wire_vertex!(order,known,points,grid,chain,kernel,a)
            else
                ea=vertex=order[k]
            end
            k=_model_occ_wire_nearby(points,grid,chain,kernel.shapes[b].geometry.point)
            if k==0
                _model_occ_wire_vertex!(order,known,points,grid,chain,kernel,b)
            else
                eb=vertex=order[k]
            end
        end
        push!(stored,(edge=id,rev=reverse && !forward,a=ea,b=eb,copied=copied))
        closed=false
        if init
            VF,VL=_model_occ_wire_ends(stored)
        else
            if state===:done
                ref=UInt64(0)
                if ea==vertex
                    ref=eb
                elseif eb==vertex
                    ref=ea
                else
                    state=:nonmanifold
                end
                if VF!=VL
                    if VF==vertex
                        VF=ref
                    elseif VL==vertex
                        VL=ref
                    else
                        state=:nonmanifold
                    end
                end
            end
            state===:nonmanifold && (VF=VL=UInt64(0))
        end
        closed=VF!=0 && VF==VL
        state=:done; done=true
    end
    return stored,done,closed
end

# `BRepTools_WireExplorer` without a face: indices into `stored` in
# traversal order. An open wire starts at the first vertex its odd-count map
# keeps as a curve start (`TopTools_IndexedMapOfShape`, where a removal moves
# the last key into the gap), a closed one at its first stored curve; each
# step takes the first unused curve starting where the last one ended. A
# branching wire comes back short.
function _model_occ_wire_traversal(stored)
    n=length(stored)
    slot=Dict{UInt64,Int}(); odd=UInt64[]; starts=Bool[]
    # the curves starting at each vertex, in stored order: `first_out[v]`,
    # then `next[i]` (0 ends a list)
    first_out=sizehint!(Dict{UInt64,Int}(),n); next=zeros(Int,n)
    for i in n:-1:1
        s=stored[i]; v=s.rev ? s.b : s.a
        next[i]=get(first_out,v,0); first_out[v]=i
    end
    for s in stored
        v1,v2=s.rev ? (s.b,s.a) : (s.a,s.b)
        for (v,leading) in ((v1,true),(v2,false))
            k=get(slot,v,0)
            if k==0
                push!(odd,v); push!(starts,leading); slot[v]=length(odd)
            else
                last_key=length(odd)
                if k!=last_key
                    odd[k]=odd[last_key]; starts[k]=starts[last_key]
                    slot[odd[k]]=k
                end
                pop!(odd); pop!(starts); delete!(slot,v)
            end
        end
    end
    seq=sizehint!(Int[],n)
    v=UInt64(0)
    if isempty(odd)
        s=stored[1]; v=s.rev ? s.b : s.a
    else
        k=findfirst(starts)
        k===nothing || (v=odd[k])
    end
    while v!=0
        i=get(first_out,v,0)
        i==0 && break
        first_out[v]=next[i]; push!(seq,i)
        s=stored[i]; v=s.rev ? s.a : s.b
    end
    return seq
end

# `OCC_Internals::addWire`: `addCurveLoop` is the same call with
# `checkClosed=true` (MakeWire's `Closed` flag). A negative first curve tag
# binds the reversed wire (`ShapeExtend_WireData::Reverse`: reversed order
# AND orientation, closure re-flagged from its ends); the signs of the other
# tags are ignored. The bound wire's `uses` hold the traversal; the curves
# MakeWire copied are bound in stored order under new curve tags, as the
# recursive `_bind` does. A closed wire whose stored order does not chain
# records it (`stored`: the stored position of each traversal entry) for
# `addPlaneSurface`, and one MakeWire never flagged closed records
# `closed=false`. A curve listed twice, or a wire the explorer cannot walk
# through, is refused: OpenCASCADE builds such non-manifold wires, but the
# faces it then makes drop curves or enclose nothing.
function _model_occ_add_wire!(m::GeoModel,curve_tags;tag=-1,check_closed=false)
    caller="OCC.add_wire"
    kernel=m.occ_kernel
    check_closed=_flag(check_closed,caller,"checkClosed")
    allocated=_model_occ_next_tag(kernel,-1,
        _model_occ_requested_tag(tag,caller),caller)
    haskey(kernel.bindings,(-1,allocated)) && throw(ArgumentError(
        "$caller: OCC wire or curve loop with tag $allocated already exists"))
    isempty(curve_tags) && throw(ArgumentError("$caller: Could not create wire"))
    ids=sizehint!(UInt64[],length(curve_tags)); reversed=false
    for (i,raw) in enumerate(curve_tags)
        signed=_model_occ_requested_tag(raw,caller)
        i==1 && (reversed=signed<0)
        t=abs(signed)
        id=get(kernel.bindings,(1,t),nothing)
        id===nothing && throw(ArgumentError("$caller: unknown OCC Curve[$t]"))
        push!(ids,id)
    end
    stored,done,closed=_model_occ_make_wire(kernel,ids)
    done || throw(ArgumentError("$caller: Could not create wire"))
    check_closed && !closed && throw(ArgumentError(
        "$caller: Curve loop is not closed"))
    if reversed
        reverse!(stored)
        for i in eachindex(stored)
            stored[i]=merge(stored[i],(rev=!stored[i].rev,))
        end
        head,tail=_model_occ_wire_ends(stored)
        closed=head!=0 && head==tail
    end
    seen=sizehint!(Set{UInt64}(),length(stored))
    for s in stored
        s.edge in seen && throw(ArgumentError(
            "$caller: Curve[$(_model_occ_shape_tag(kernel,s.edge,caller))] " *
            "appears twice in the wire (non-manifold wire)"))
        push!(seen,s.edge)
    end
    seq=_model_occ_wire_traversal(stored)
    if length(seq)!=length(stored)
        lost=findfirst(i->!(i in seq),eachindex(stored))
        throw(ArgumentError("$caller: BRepTools_WireExplorer does not reach " *
            "Curve[$(_model_occ_shape_tag(kernel,stored[lost].edge,caller))]: " *
            "the curves branch (non-manifold wire)"))
    end
    ncopy=count(s->s.copied,stored)
    kernel.maxima[4]<=typemax(Int32)-ncopy || throw(ArgumentError(
        "$caller: OCC curve tag allocation exceeds Int32"))
    reserved=_model_occ_reserve_shapes(kernel,ncopy+1,caller)
    final=UInt64[s.edge for s in stored]
    copies=Tuple{Int,UInt64,_ModelOCCShape}[]
    for (i,s) in enumerate(stored)
        s.copied || continue
        source=kernel.shapes[s.edge]
        final[i]=reserved[length(copies)+1]
        push!(copies,(kernel.maxima[4]+length(copies)+1,final[i],
                      _ModelOCCShape(1,source.geometry,UInt64[s.a,s.b])))
    end
    uses=Tuple{UInt64,Bool}[(final[i],stored[i].rev) for i in seq]
    first_use=stored[first(seq)]; last_use=stored[last(seq)]
    head=first_use.rev ? first_use.b : first_use.a
    tail=last_use.rev ? last_use.a : last_use.b
    loop=_model_occ_vertices_coincide(kernel.shapes[head].geometry.point,
                                      kernel.shapes[tail].geometry.point)
    record=(uses=uses,)
    if loop && seq!=eachindex(stored)
        position=zeros(Int,length(seq))
        for (k,i) in enumerate(seq)
            position[i]=k
        end
        record=merge(record,(stored=position,))
    end
    loop && !closed && (record=merge(record,(closed=false,)))
    shape=_ModelOCCShape(-1,record,UInt64[id for (id,_) in uses])
    for (k,s) in enumerate(stored)
        s.copied || continue
        order=get(kernel.explorer,s.edge,nothing)
        order===nothing && continue
        a0=first(kernel.shapes[s.edge].children)
        kernel.explorer[final[k]]=UInt64[v==a0 ? s.a : s.b for v in order]
    end
    for (t,id,edge) in copies
        _model_occ_bind_shape!(kernel,1,t,id,edge)
    end
    id=last(reserved)
    _model_occ_bind_shape!(kernel,-1,allocated,id,shape)
    kernel.next_shape=id+UInt64(1)
    return allocated
end

_model_occ_add_curve_loop!(m,curve_tags;tag=-1)=
    _model_occ_add_wire!(m,curve_tags;tag=tag,check_closed=true)

# `OCC_Internals::addCurveLoops`: closed wires are searched among the given
# curves — endpoints connect on `Precision::Confusion` coincidence
# (`ShapeAnalysis_FreeBounds` sewing semantics), not only shared vertex
# entities. Each closed walk publishes one curve loop under a fresh tag;
# curves that no closed walk consumes come back unused. Returns
# `(loop_tags, leftover_tags)`.
function _model_occ_curve_loops(m::GeoModel,curve_tags)
    caller="OCC.add_curve_loops"
    kernel=m.occ_kernel
    edges=UInt64[]; labels=Int[]; seen=Set{Int}()
    for raw in curve_tags
        t=abs(_model_occ_requested_tag(raw,caller))
        id=get(kernel.bindings,(1,t),nothing)
        id===nothing && throw(ArgumentError("$caller: unknown OCC Curve[$t]"))
        t in seen && continue
        push!(seen,t); push!(edges,id); push!(labels,t)
    end
    isempty(edges) && return Int[],Int[]
    n=length(edges)
    # Cluster coincident endpoints: port 2(e-1)+s of edge e → cluster index.
    coords=NTuple{3,Float64}[]; port=fill(0,2n)
    for e in 1:n, s in 1:2
        vid=kernel.shapes[edges[e]].children[s]
        p=kernel.shapes[vid].geometry.point
        c=findfirst(q->_model_occ_vertices_coincide(p,q),coords)
        c===nothing && (push!(coords,p); c=length(coords))
        port[2(e-1)+s]=c
    end
    incident=[Int[] for _ in coords]
    for e in 1:n, s in 1:2
        push!(incident[port[2(e-1)+s]],e)
    end
    used=falses(n); loops=Vector{Int}[]
    for e0 in 1:n
        used[e0] && continue
        pa,pb=port[2*e0-1],port[2*e0]
        if pa==pb
            used[e0]=true; push!(loops,[labels[e0]]); continue
        end
        # Greedy walk: `pos_of` maps each entered cluster to the chain index
        # just before it, so re-entering any cluster closes the sub-chain
        # (handles lollipop stems and figure-8 shared vertices, not only
        # plain cycles that close at the start).
        chain=[e0]; cur=pb; used[e0]=true
        pos_of=Dict(pa=>0); closed=false
        while true
            if haskey(pos_of,cur)
                k=pos_of[cur]
                used[chain[1:k]].=false
                push!(loops,[labels[e] for e in chain[k+1:end]])
                closed=true; break
            end
            pos_of[cur]=length(chain)
            nxt=0
            for f in incident[cur]
                used[f] || (nxt=f; break)
            end
            nxt==0 && break
            used[nxt]=true; push!(chain,nxt)
            cur= port[2nxt-1]==cur ? port[2nxt] : port[2nxt-1]
        end
        closed || (used[chain].=false)   # open chain — edges stay reusable
    end
    loop_tags=[_model_occ_add_wire!(m,chain;tag=-1,check_closed=true)
               for chain in loops]
    consumed=Set{Int}(Iterators.flatten(loops))
    return loop_tags,[t for t in labels if !(t in consumed)]
end

# Traversal-ordered boundary samples of a wire: vertex positions chained by
# `uses` orientation, with quarter-arc interior points on circle/ellipse
# edges so a curved boundary contributes to the plane fit. Only `:line`,
# `:circle`, and `:ellipse` OCC edges have the analytic pcurves planar
# faces require.
function _model_occ_wire_samples(shape_of,uses,caller)
    pts=NTuple{3,Float64}[]
    for (id,rev) in uses
        edge=shape_of(id); g=edge.geometry.geometry
        nurbs=_model_occ_plane_nurbs_edge(g)
        g.occ in (:line,:circle,:ellipse) || nurbs || throw(ArgumentError(
            "$caller: only line, circle, ellipse and B-spline OCC curves " *
            "are supported on plane surfaces"))
        a,b=edge.children
        pa=shape_of(a).geometry.point; pb=shape_of(b).geometry.point
        start=rev ? pb : pa; stop=rev ? pa : pb
        # Chained edges repeat the junction vertex, and closed wires repeat
        # the head: dedupe so symmetric boundaries keep a centered mean.
        (isempty(pts) || !_model_occ_vertices_coincide(last(pts),start)) &&
            push!(pts,start)
        if g.occ===:circle
            for k in 1:3
                fraction=rev ? (4-k)/4 : k/4
                push!(pts,_occ_circle_point(g,g.t0+(g.t1-g.t0)*fraction))
            end
        elseif g.occ===:ellipse
            for k in 1:3
                fraction=rev ? (4-k)/4 : k/4
                push!(pts,_occ_ellipse_point(g,g.t0+(g.t1-g.t0)*fraction))
            end
        elseif nurbs
            for k in 1:15
                fraction=rev ? (16-k)/16 : k/16
                push!(pts,first(_model_occ_curve_d2(g.curve,
                    g.t0+(g.t1-g.t0)*fraction)))
            end
        end
        _model_occ_vertices_coincide(last(pts),stop) || push!(pts,stop)
    end
    length(pts)>1 && _model_occ_vertices_coincide(pts[1],last(pts)) && pop!(pts)
    return pts
end

# Newell's vector has units of area. Scale the length tolerance by the
# wire extent so a small, well-resolved face can be imported and swept.
# `nothing` for points on a line.
function _model_occ_wire_axis(pts)
    length(pts)>=3 || return nothing
    origin=first(pts)
    extent=maximum(p->_occ_modulus(_arc_sub(p,origin)),pts)
    normal=BRep._newell_normal(pts)
    magnitude=_occ_modulus(normal)
    isfinite(magnitude) && magnitude>_OCC_CONFUSION*extent || return nothing
    return _occ_dir(normal)
end

# The 2-D image of a line/circle/ellipse OCC edge on the fitted plane: the
# `lin2d`/`circ2d`/`ellips2d` records `_occ_pcurve_d0` evaluates. The 3-D
# curve's stored `X`/`Y` may be transformed out of the Y=n×X orientation,
# so the 2-D frame is projected (never re-crossed) and must stay
# counterclockwise — the face axis is chosen so every boundary conic
# agrees.
# A B-spline or Bezier edge (`addSpline`, `addBezier`, `addBSpline`) whose
# parameter is its knot parameter.
_model_occ_plane_nurbs_edge(g)=get(g,:occ,nothing)===:copied_curve &&
    hasproperty(g,:curve) && g.curve isa _ModelOCCNURBSCurve

function _model_occ_plane_pcurve(g,center,X,Y)
    if _model_occ_plane_nurbs_edge(g)
        nc=g.curve.curve
        uv(p)=(o=_arc_sub(p,center); (_dot3(o,X),_dot3(o,Y)))
        if all(==(1.0),nc.weights)
            # the plane's orthonormal projection acts on the poles: the
            # trace is the B-spline of the projected poles, same knots
            return (spl2d=(nc.knots,nc.degree,
                           NTuple{2,Float64}[uv(c) for c in nc.controls]),)
        end
        # and of a rational one, with its weights
        return (brep_nurbs2d=_ModelOCCNURBSCurve(:bspline,NURBS.NURBSCurve(nc.degree,nc.knots,
            NTuple{3,Float64}[(uv(c)...,0.0) for c in nc.controls],nc.weights)),)
    end
    # `ProjLib_Plane` projects the 3-D directions and hands them to
    # `gp_Dir2d`, which divides by their norm: a unit 3-D direction off the
    # plane's axes comes out a few ulps longer (the slanted edge of a wedge
    # projects to ±0.7071067811865476, not ±0.7071067811865475).
    if g.occ===:line
        o=_arc_sub(g.origin,center)
        # the direction of a dilated line is as long as its parameter needs
        return (lin2d=((_dot3(o,X),_dot3(o,Y)),
                       _occ_dir2d(_dot3(g.dir,X),_dot3(g.dir,Y)).*_occ_stretch(g.dir)),)
    end
    o=_arc_sub(g.center,center)
    g.occ===:ellipse && return (ellips2d=(
        (_dot3(o,X),_dot3(o,Y)),_occ_dir2d(_dot3(g.X,X),_dot3(g.X,Y)),g.rx,g.ry),)
    return (circ2d=((_dot3(o,X),_dot3(o,Y)),
                    _occ_dir2d(_dot3(g.X,X),_dot3(g.X,Y)),g.r),)
end

# `gp_Dir2d(Xv, Yv)`: the components over `sqrt(Xv*Xv + Yv*Yv)`.
function _occ_dir2d(x::Float64,y::Float64)
    norm=sqrt(x*x+y*y)
    return (x/norm,y/norm)
end

# `fillParams` of BRepLib_FindSurface: `degree` equal steps across every knot
# span inside [t0,t1] (a circle or ellipse: one span of 3), both ends kept, a
# parameter within `Precision::PConfusion` of the previous one skipped.
function _model_occ_find_surface_params!(params,knots,degree,t0,t1)
    eps=1e-9
    empty!(params); push!(params,t0); prev=t0
    steps=max(degree,1)
    for i in 1:length(knots)-1
        knots[i]<t1-eps || break
        knots[i+1]<t0+eps && continue
        step=(knots[i+1]-knots[i])/steps
        for k in 1:steps
            t=knots[i]+k*step
            t>t1-eps && break
            if t>prev+eps
                push!(params,t); prev=t
            end
        end
    end
    push!(params,t1)
    return params
end

# A point of a plane-face boundary edge, as `BRepAdaptor_Curve::Value`.
_model_occ_find_surface_point(g,t)=
    g.occ===:line ? (g.origin[1]+t*g.dir[1],g.origin[2]+t*g.dir[2],
                     g.origin[3]+t*g.dir[3]) :
    g.occ===:circle ? _occ_circle_point(g,t) :
    g.occ===:ellipse ? _occ_ellipse_point(g,t) :
    first(_model_occ_curve_d2(g.curve,t))

# The location BRepLib_FindSurface gives the plane of a wire: each edge, in
# the wire's stored order, contributes points of its curve — the ends of a
# line, 4 equally spaced parameters of a circle or ellipse, `degree` per
# knot span of a B-spline or Bezier curve — each weighted by the chords to
# its neighbours on that edge (`fillPoints`), and the location is the
# weighted mean (`aBaryCenter += dfW*P`, then `/= dfSumWeight`). A rectangle
# at x = -0.2 of width 0.3 is located at x = -0.05000000000000001, a quarter
# disk of radius 1 at 0.4125981418727756, not at the mean of boundary
# samples. `nothing` when an edge is of another kind.
function _model_occ_find_surface_center(shape_of,uses)
    bx=by=bz=0.0;sw=0.0
    params=Float64[]
    for (id,_) in uses
        g=shape_of(id).geometry.geometry
        kind=get(g,:occ,nothing)
        if kind===:line
            empty!(params); push!(params,g.t0,g.t1)
        elseif kind===:circle || kind===:ellipse
            _model_occ_find_surface_params!(params,(g.t0,g.t1),3,g.t0,g.t1)
        elseif _model_occ_plane_nurbs_edge(g)
            nc=g.curve.curve
            _model_occ_find_surface_params!(params,nc.knots,nc.degree,g.t0,g.t1)
        else
            return nothing
        end
        g.t0==g.t1 && continue
        prev=_model_occ_find_surface_point(g,params[1]); dprev=0.0
        for k in eachindex(params)
            if k<length(params)
                next=_model_occ_find_surface_point(g,params[k+1])
                dx=prev[1]-next[1]; dy=prev[2]-next[2]; dz=prev[3]-next[3]
                dnext=sqrt(dx*dx+dy*dy+dz*dz)
            else
                next=prev; dnext=0.0
            end
            w=dprev+dnext
            bx+=w*prev[1]; by+=w*prev[2]; bz+=w*prev[3]; sw+=w
            dprev=dnext; prev=next
        end
    end
    sw>0.0 || return nothing
    return (bx/sw,by/sw,bz/sw)
end

# `BRepBuilderAPI_MakeFace` on the outer wire, `BRepBuilderAPI_FindPlane`
# semantics: the fitted plane must contain every wire's boundary within
# `Precision::Confusion`. The face axis is the traversal normal, flipped when
# every boundary circle is oppositely wound so their `circ2d` projections
# stay counterclockwise — unless `by_wire`: `addPlaneSurface`, whose
# BRepLib_FindSurface orients the plane by the closed wire's winding alone.
function _model_occ_plane_face_geometry(shape_of,tag_of,uses_per_wire,caller;
                                        find_surface::Bool=false,
                                        orient=nothing,center_uses=nothing,
                                        by_wire::Bool=false)
    geometry=_model_occ_wire_plane_geometry(shape_of,tag_of,uses_per_wire,caller;
        find_surface,orient,center_uses,by_wire)
    geometry===nothing && throw(ArgumentError("$caller: Could not create surface"))
    return geometry
end

# The same, or `nothing` when the wires do not lie in one plane.
function _model_occ_wire_plane_geometry(shape_of,tag_of,uses_per_wire,caller;
        find_surface=false,orient=nothing,center_uses=nothing,by_wire=false)
    # BRepBuilderAPI_MakeFace requires each wire closed on its sewn ends.
    for uses in uses_per_wire
        first_edge=shape_of(first(uses)[1]); last_edge=shape_of(last(uses)[1])
        a0,b0=first_edge.children; aN,bN=last_edge.children
        head=first(uses)[2] ? shape_of(b0).geometry.point :
                              shape_of(a0).geometry.point
        tail=last(uses)[2] ? shape_of(aN).geometry.point :
                             shape_of(bN).geometry.point
        _model_occ_vertices_coincide(head,tail) || throw(ArgumentError(
            "$caller: Could not create surface"))
    end
    outer=_model_occ_wire_samples(shape_of,first(uses_per_wire),caller)
    axis=_model_occ_wire_axis(outer)
    axis===nothing && return nothing
    # `find_surface`: the face of a wire (addPlaneSurface, addRectangle),
    # whose plane BRepLib_FindSurface fits; it meets the edges in the wire's
    # stored order (`center_uses`), which need not be the traversal
    center=find_surface ? _model_occ_find_surface_center(shape_of,
        center_uses===nothing ? first(uses_per_wire) : center_uses) : nothing
    center===nothing && (center=(sum(p[1] for p in outer)/length(outer),
                                 sum(p[2] for p in outer)/length(outer),
                                 sum(p[3] for p in outer)/length(outer)))
    samples=copy(outer)
    for uses in uses_per_wire[2:end]
        append!(samples,_model_occ_wire_samples(shape_of,uses,caller))
    end
    scale=0.0
    for p in samples
        scale=max(scale,_occ_modulus(_arc_sub(p,center)))
    end
    tolerance=max(_OCC_CONFUSION,1e-11*scale)
    for p in samples
        abs(_dot3(_arc_sub(p,center),axis))<=tolerance || return nothing
    end
    # Conic normals must agree with the face axis; a unanimous disagreement
    # flips the fit, a mixed set cannot be projected into a `circ2d`/
    # `ellips2d`.
    signs=Int[]
    for uses in uses_per_wire,(id,_) in uses
        g=shape_of(id).geometry.geometry
        g.occ in (:circle,:ellipse) || continue
        s=_dot3(g.n,axis)
        abs(s)>_OCC_CONFUSION || throw(ArgumentError(
            "$caller: boundary conic is not in the face plane"))
        push!(signs,s>0.0 ? 1 : -1)
    end
    # A unanimous disagreement flips the fit; a conic wound against the
    # face axis among others (the ellipse arcs of examples/boolean/
    # twist.geo) traces its projection backwards: a `neg2d` pcurve. A face
    # whose normal is prescribed (`orient`: a prism's translated cap faces
    # the sweep, as BRepSweep_Prism's does) keeps the traversal's axis, its
    # conics wound against it.
    if orient!==nothing
        _dot3(axis,orient)<0 && (axis=(.-axis))
    elseif !by_wire
        !isempty(signs) && all(==(-1),signs) && (axis=(.-axis))
    end
    X,Y=_occ_ax2_frame(axis)
    pcurves=Dict{Int,NamedTuple}()
    umin=vmin=Inf; umax=vmax=-Inf
    for uses in uses_per_wire,(id,_) in uses
        g=shape_of(id).geometry.geometry
        pc=_model_occ_plane_pcurve(g,center,X,Y)
        g.occ in (:circle,:ellipse) && _dot3(g.n,axis)<0 && (pc=(neg2d=(pc,),))
        pcurves[tag_of(id)]=(fwd=pc,rev=nothing)
        lo,hi=_occ_pcurve_fillbndbox(pc,g.t0,g.t1)
        umin=min(umin,lo[1]); vmin=min(vmin,lo[2])
        umax=max(umax,hi[1]); vmax=max(vmax,hi[2])
    end
    return (occ=:plane,center=center,axis=axis,X=X,Y=Y,reversed=false,
            pcurves=pcurves,uvb=([umin,vmin],[umax,vmax]))
end

# The same plane face record in another frame of its plane (origin `center`,
# axes `X`, `Y`): pcurves and parameter box follow; the normal is kept.
function _occ_plane_reframe(geo,shape_of,tag_of,uses_per_wire,center,X,Y)
    pcurves=Dict{Int,NamedTuple}()
    umin=vmin=Inf; umax=vmax=-Inf
    for uses in uses_per_wire, (id,_) in uses
        g=shape_of(id).geometry.geometry
        pc=_model_occ_plane_pcurve(g,center,X,Y)
        g.occ in (:circle,:ellipse) && _dot3(g.n,geo.axis)<0 &&
            (pc=(neg2d=(pc,),))
        pcurves[tag_of(id)]=(fwd=pc,rev=nothing)
        lo,hi=_occ_pcurve_fillbndbox(pc,g.t0,g.t1)
        umin=min(umin,lo[1]); vmin=min(vmin,lo[2])
        umax=max(umax,hi[1]); vmax=max(vmax,hi[2])
    end
    return merge(geo,(center=center,X=X,Y=Y,pcurves=pcurves,
                      uvb=([umin,vmin],[umax,vmax])))
end

_model_occ_add_plane_surface!(m::GeoModel,wire_tags;tag=-1)=
    _model_occ_with_wires(()->_model_occ_plane_surface_build!(m,wire_tags;tag),m,wire_tags)

function _model_occ_plane_surface_build!(m::GeoModel,wire_tags;tag=-1)
    caller="OCC.add_plane_surface"
    kernel=m.occ_kernel
    allocated=_model_occ_next_tag(kernel,2,
        _model_occ_requested_tag(tag,caller),caller)
    haskey(kernel.bindings,(2,allocated)) && throw(ArgumentError(
        "$caller: OCC Surface[$allocated] already exists"))
    isempty(wire_tags) && throw(ArgumentError(
        "$caller: Plane surface requires at least one curve loop"))
    wire_ids=UInt64[]
    for raw in wire_tags
        # All wire tags are > 0 for OCC; upstream takes `abs` for
        # compatibility with the GEO factory's signed loops.
        t=abs(_model_occ_requested_tag(raw,caller))
        id=get(kernel.bindings,(-1,t),nothing)
        id===nothing && throw(ArgumentError("$caller: unknown OCC Wire[$t]"))
        push!(wire_ids,id)
    end
    records=[kernel.shapes[id].geometry for id in wire_ids]
    # BRepLib_FindSurface orients the plane by the outer wire only when
    # MakeWire flagged it closed; otherwise by its least-squares plane.
    get(first(records),:closed,true) || throw(ArgumentError(
        "$caller: Wire[$(abs(first(wire_tags)))] is not closed by " *
        "BRepBuilderAPI_MakeWire (a curve was dropped or met at a branch " *
        "while it was built), so OpenCASCADE would orient the face by its " *
        "least-squares plane instead of the wire; this is not supported"))
    # ShapeFix_Face rebuilds a wire whose stored order does not chain, in
    # traversal order from its first stored curve; a hole, held reversed,
    # from its last stored curve. The rebuilt wire is bound under the next
    # wire tag (the recursive `_bind`), so later curve loops number as in
    # Gmsh.
    rebuilt=[hasproperty(g,:stored) for g in records]
    uses_per_wire=[rebuilt[k] && k>1 ?
                   (j=last(g.stored); vcat(g.uses[j+1:end],g.uses[1:j])) : g.uses
                   for (k,g) in enumerate(records)]
    outer=first(records)
    center_uses=hasproperty(outer,:stored) ? outer.uses[outer.stored] : nothing
    shape_of=id->kernel.shapes[id]
    tag_of=id->_model_occ_shape_tag(kernel,id,caller)
    geometry=_model_occ_plane_face_geometry(shape_of,tag_of,uses_per_wire,caller;
        find_surface=true,center_uses=center_uses,by_wire=true)
    nrebuilt=count(rebuilt)
    kernel.maxima[2]<=typemax(Int32)-nrebuilt || throw(ArgumentError(
        "$caller: OCC wire tag allocation exceeds Int32"))
    ids=_model_occ_reserve_shapes(kernel,nrebuilt+1,caller)
    children=copy(wire_ids)
    wires=Tuple{Int,UInt64,_ModelOCCShape}[]
    # A rebuilt hole is held FORWARD, its curves in hole direction
    # (`hole_forward`); the other holes BRepBuilderAPI_MakeFace holds
    # REVERSED (`holes_reversed`): getCurveLoops walks them so.
    for k in eachindex(records)
        rebuilt[k] || continue
        u=uses_per_wire[k]
        wid=ids[length(wires)+1]
        record=k>1 ? (uses=u,hole_forward=true) : (uses=u,)
        push!(wires,(kernel.maxima[2]+length(wires)+1,wid,
                     _ModelOCCShape(-1,record,UInt64[e for (e,_) in u])))
        children[k]=wid
    end
    id=last(ids)
    shape=_ModelOCCShape(2,length(children)>1 ?
        (kind=:plane,geometry=geometry,holes_reversed=true) :
        (kind=:plane,geometry=geometry),children)
    for (t,wid,wire) in wires
        _model_occ_bind_shape!(kernel,-1,t,wid,wire)
    end
    _model_occ_bind_shape!(kernel,2,allocated,id,shape)
    # TopExp_Explorer meets a rebuilt hole's curves in its hole direction.
    if any(k->rebuilt[k] && k>1,eachindex(records))
        order=UInt64[]
        for k in eachindex(records)
            edges=UInt64[e for (e,_) in uses_per_wire[k]]
            rebuilt[k] && k>1 && reverse!(edges)
            for e in edges
                e in order || push!(order,e)
            end
        end
        kernel.explorer[id]=order
    end
    kernel.next_shape=id+UInt64(1)
    return allocated
end

# `OCC_Internals::makeRectangle`: an axis-parallel four-line face, or eight
# edges with quarter-circle corners when `rounded_radius>0`. Sub-entities
# (vertices, edges, the wire) publish alongside the face — the recursive
# upstream `_bind` exposes them too. Corner arcs use the center-form
# geometry `_model_occ_circle_arc_geometry` produces for `addCircleArc`.
function _model_occ_add_rectangle!(m::GeoModel,x,y,z,dx,dy;
                                   tag=-1,rounded_radius=0.0)
    caller="OCC.add_rectangle"
    kernel=m.occ_kernel
    allocated=_model_occ_next_tag(kernel,2,
        _model_occ_requested_tag(tag,caller),caller)
    haskey(kernel.bindings,(2,allocated)) && throw(ArgumentError(
        "$caller: OCC Surface[$allocated] already exists"))
    ox=_finite_scalar(x,caller,"x"); oy=_finite_scalar(y,caller,"y")
    oz=_finite_scalar(z,caller,"z")
    w=_finite_scalar(dx,caller,"dx"); h=_finite_scalar(dy,caller,"dy")
    (w!=0.0 && h!=0.0) || throw(ArgumentError(
        "$caller: Rectangle with zero width or height"))
    rr=_finite_scalar(rounded_radius,caller,"roundedRadius")
    rounded=rr>0.0
    # OpenCASCADE makes no edge that is shorter than its tolerance.
    rounded && (rr<=_OCC_CONFUSION || min(abs(w),abs(h))-2.0*rr<=_OCC_CONFUSION) && throw(ArgumentError(
        "$caller: corners of radius $rr leave no straight sides on a rectangle of $(abs(w)) by $(abs(h))"))
    # `makeRectangle` sorts the corners only for the rounded outline. The
    # sharp one starts at (x,y) and runs through (x+dx,y), so a negative dx
    # or dy (not both) winds it clockwise and the face normal is -z.
    x1=!rounded || w>0.0 ? ox : ox+w; x2=!rounded || w>0.0 ? ox+w : ox
    y1=!rounded || h>0.0 ? oy : oy+h; y2=!rounded || h>0.0 ? oy+h : oy
    n_edges=rounded ? 8 : 4
    kernel.maxima[3]<=typemax(Int32)-n_edges || throw(ArgumentError(
        "$caller: OCC vertex tag allocation exceeds Int32"))
    kernel.maxima[4]<=typemax(Int32)-n_edges || throw(ArgumentError(
        "$caller: OCC curve tag allocation exceeds Int32"))
    kernel.maxima[2]<typemax(Int32) || throw(ArgumentError(
        "$caller: OCC wire tag allocation exceeds Int32"))
    vertex_tags=[kernel.maxima[3]+i for i in 1:n_edges]
    edge_tags=[kernel.maxima[4]+i for i in 1:n_edges]
    wire_tag=kernel.maxima[2]+1
    points=NTuple{3,Float64}[]
    if rounded
        r=rr
        append!(points,((x1+r,y1,oz),(x2-r,y1,oz),(x2,y1+r,oz),(x2,y2-r,oz),
                        (x2-r,y2,oz),(x1+r,y2,oz),(x1,y2-r,oz),(x1,y1+r,oz)))
    else
        append!(points,((x1,y1,oz),(x2,y1,oz),(x2,y2,oz),(x1,y2,oz)))
    end
    edge_shapes=_ModelOCCShape[]
    edge_children=Tuple{Int,Int}[]
    if rounded
        r=rr
        centers=NTuple{3,Float64}[(x2-r,y1+r,oz),(x2-r,y2-r,oz),
                                  (x1+r,y2-r,oz),(x1+r,y1+r,oz)]
        for i in 1:4
            a=2i-1; b=2i; nxt=b==8 ? 1 : b+1
            pa=points[a]; pb=points[b]
            difference=_arc_sub(pb,pa); length=_occ_modulus(difference)
            length>_OCC_CONFUSION || throw(ArgumentError(
                "$caller: cannot construct a coincident edge"))
            push!(edge_shapes,_ModelOCCShape(1,
                (kind=:line,geometry=(occ=:line,origin=pa,
                 dir=_occ_dir(difference),t0=0.0,t1=length)),
                UInt64[]))
            push!(edge_children,(a,b))
            # `Geom_TrimmedCurve` on a circle about +z from +x on
            start=(1.5,0.0,0.5,1.0)[i]*Float64(π)
            push!(edge_shapes,_ModelOCCShape(1,
                (kind=:circle,geometry=(occ=:circle,center=centers[i],
                 n=(0.0,0.0,1.0),X=(1.0,0.0,0.0),Y=(0.0,1.0,0.0),r=r,
                 t0=start,t1=start+Float64(π)/2)),UInt64[]))
            push!(edge_children,(b,nxt))
        end
    else
        for i in 1:4
            a=i; b=i==4 ? 1 : i+1
            pa=points[a]; pb=points[b]
            difference=_arc_sub(pb,pa); length=_occ_modulus(difference)
            length>_OCC_CONFUSION || throw(ArgumentError(
                "$caller: cannot construct a coincident edge"))
            push!(edge_shapes,_ModelOCCShape(1,
                (kind=:line,geometry=(occ=:line,origin=pa,
                 dir=_occ_dir(difference),t0=0.0,t1=length)),
                UInt64[]))
            push!(edge_children,(a,b))
        end
    end
    ids=_model_occ_reserve_shapes(kernel,2n_edges+2,caller)
    pending_shapes=Dict{UInt64,_ModelOCCShape}()
    pending_tags=Dict{UInt64,Int}()
    pending=Tuple{Int,Int,UInt64,_ModelOCCShape}[]
    for (i,point) in enumerate(points)
        id=ids[i]
        shape=_ModelOCCShape(0,(point=point,mesh_size=0.0),UInt64[])
        pending_shapes[id]=shape
        push!(pending,(0,vertex_tags[i],id,shape))
    end
    for i in 1:n_edges
        a,b=edge_children[i]
        id=ids[n_edges+i]
        shape=_ModelOCCShape(1,edge_shapes[i].geometry,
                             UInt64[ids[a],ids[b]])
        pending_shapes[id]=shape; pending_tags[id]=edge_tags[i]
        push!(pending,(1,edge_tags[i],id,shape))
    end
    uses=Tuple{UInt64,Bool}[(ids[n_edges+i],false) for i in 1:n_edges]
    wire_id=ids[2n_edges+1]; face_id=ids[2n_edges+2]
    shape_of=id->pending_shapes[id]
    tag_of=id->pending_tags[id]
    geometry=_model_occ_plane_face_geometry(shape_of,tag_of,(uses,),caller;
        find_surface=true)
    wire=_ModelOCCShape(-1,(uses=uses,),UInt64[first(use) for use in uses])
    face=_ModelOCCShape(2,(kind=:plane,geometry=geometry),UInt64[wire_id])
    pending_shapes[wire_id]=wire; pending_shapes[face_id]=face
    push!(pending,(-1,wire_tag,wire_id,wire),(2,allocated,face_id,face))
    for (dimension,current,id,shape) in pending
        _model_occ_bind_shape!(kernel,dimension,current,id,shape)
    end
    kernel.next_shape=face_id+UInt64(1)
    return allocated
end
