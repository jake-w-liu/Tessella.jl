# Native Delaunay/Frontal-Delaunay ordering for Gmsh algorithm ids 5 and 6.
# Coordinates are physical orthonormal plane coordinates supplied by Model.
# The existing Ruppert/legacy insertion path remains a separate refine! mode.
const _GMSH_SURFACE_RADIUS_LIMIT=sqrt(2.0)/2.0
# `:frontalquad` measures a cell by its width along the cross field.
@inline _gmsh_radius_limit(algorithm::Symbol)=
    algorithm===:frontalquad ? sqrt(2.0)*0.99 : _GMSH_SURFACE_RADIUS_LIMIT

include("Mesh2DGmshNumeric.jl")
include("Mesh2DGmshSurfaceTrace.jl")
include("Mesh2DGmshBDS.jl")
include("Mesh2DGmshDivideAndConquer.jl")
include("Mesh2DGmshPeriodic.jl")

# The MTriangle overload of inCircumCircleAniso used by insertAPoint and
# recurFindCavityAniso compares UV metric squared distances strictly. A
# cocircular point is outside; symbolic tie breaking belongs to the generic
# CDT constructor and cannot enlarge this native insertion cavity.
@inline function _gmsh_in_circumcircle(T,t,vid,trace=nothing,seed=nothing)
    _is_ghost_tri(T,t) && return false
    first,second,third=_gmsh_surface_triangle_nodes(T,t,trace)
    a=_pt(T,first);b=_pt(T,second);c=_pt(T,third)
    metric=seed===nothing ? _gmsh_surface_metric(trace,a,b,c) : seed
    center,radius=_gmsh_circumcenter_metric(a,b,c,metric)
    point=_pt(T,vid)
    distance=_gmsh_metric_distance2(center,point,metric)
    return distance<radius
end

# Exact depth-first incoming-edge traversal of recurFindCavityAniso.
# Each explicit frame stores the next incoming edge; visiting a neighbour
# finishes its traversal before the current triangle continues. The generic
# CDT constructor retains its own cavity traversal.
# The lists one cavity search fills, reused from one insertion to the next
# by the native insertion loop (the cavity and shell are consumed before the
# next candidate is placed).
struct _GmshCavityWorkspace
    cavity::Vector{Int32}
    boundary::Vector{Tuple{Int32,Int32,Int32}}
    stack::Vector{Tuple{Int32,Int8}}
end
_GmshCavityWorkspace()=_GmshCavityWorkspace(Int32[],Tuple{Int32,Int32,Int32}[],
    Tuple{Int32,Int8}[])

function _gmsh_delaunay_cavity(T::Triangulation,t0,vid,trace=nothing,seed=nothing;
                               workspace::Union{Nothing,_GmshCavityWorkspace}=nothing)
    root=Int32(t0)
    # The cavity is its own visited list: every visited cell is a member, and
    # a cavity has a handful of cells, so a hash set per insertion cost more
    # than the search it saved.
    if workspace===nothing
        cavity=Int32[root]
        boundary=Tuple{Int32,Int32,Int32}[]
        stack=Tuple{Int32,Int8}[(root,Int8(1))]
    else
        cavity=push!(empty!(workspace.cavity),root)
        boundary=empty!(workspace.boundary)
        stack=push!(empty!(workspace.stack),(root,Int8(1)))
    end
    while !isempty(stack)
        triangle,next=last(stack)
        if next>3
            pop!(stack)
            continue
        end
        stack[end]=(triangle,next+Int8(1))
        slot=_gmsh_surface_incoming_slots(T,triangle,trace)[next]
        neighbour=_nbr(T,triangle,slot)
        a,b=_edge(T,triangle,slot)
        if neighbour==0 || _constrained_edge(T,_skey(a,b))
            push!(boundary,(a,b,neighbour))
        elseif !(neighbour in cavity)
            if _gmsh_in_circumcircle(T,neighbour,vid,trace,seed)
                push!(cavity,neighbour)
                push!(stack,(neighbour,Int8(1)))
            else
                push!(boundary,(a,b,neighbour))
            end
        end
    end
    return cavity,boundary
end

@inline function _gmsh_surface_area2(a,b,c)
    return 0.5*abs((b[1]-a[1])*(c[2]-a[2])-
                   (c[1]-a[1])*(b[2]-a[2]))
end

struct _GmshTriangleEntry
    radius::Float64
    key::NTuple{3,Int32}
    priority::NTuple{3,UInt64}
    triangle::Int32
end

mutable struct _GmshTriangleQueue
    heap::Vector{_GmshTriangleEntry}
    pending::Set{NTuple{3,Int32}}
    vertex_numbers::Vector{UInt64}
    vertex_high_water::UInt64
    # `:frontalquad` advances in layers: the edges of the present front, and
    # the active cells that touch none of them and wait for the next one.
    front::Set{NTuple{2,Int32}}
    waiting::Vector{_GmshTriangleEntry}
end

struct _GmshSurfaceInsertionProduct
    interior::Vector{Bool}
    vertex_numbers::Vector{UInt64}
    vertex_high_water::UInt64
end

@inline function _gmsh_surface_insertion_result(interior,queue,return_numbers)
    return_numbers || return interior
    return _GmshSurfaceInsertionProduct(
        interior,queue.vertex_numbers,queue.vertex_high_water)
end

@inline function _gmsh_mean_size3(a,b,c)
    total=a+b+c
    return isfinite(total) || isinf(a) || isinf(b) || isinf(c) ?
        total*(1.0/3.0) : a*(1.0/3.0)+b*(1.0/3.0)+c*(1.0/3.0)
end

struct _GmshShellLL{S}
    sizes::S
    propagated::Float64
    background::Float64
end

@inline function (shell::_GmshShellLL)(u::Integer,v::Integer)
    return min(_gmsh_mean_size3(shell.sizes.vsize[u],shell.sizes.vsize[v],shell.propagated),
               _gmsh_mean_size3(shell.sizes.vbgm[u],shell.sizes.vbgm[v],shell.background))
end

function _gmsh_vertex_numbers(T,numbers,high_water)
    values=if numbers===nothing
        UInt64.(1:T.nreal)
    else
        numbers isa AbstractVector{<:Integer} &&
            length(numbers)==T.nreal || throw(ArgumentError(
            "refine!: gmsh_vertex_numbers must contain one integer label per initial vertex"))
        Base.require_one_based_indexing(numbers)
        all(number->!(number isa Bool) && 0<number<=typemax(UInt64),numbers) ||
            throw(ArgumentError("refine!: initial vertex numbers must be positive UInt64 labels"))
        UInt64.(numbers)
    end
    allunique(values) || throw(ArgumentError(
        "refine!: initial vertex numbers must be unique"))
    largest=maximum(values;init=UInt64(0))
    limit=if high_water===nothing
        largest
    else
        high_water isa Integer && !(high_water isa Bool) &&
            largest<=high_water<=typemax(UInt64) || throw(ArgumentError(
            "refine!: gmsh_vertex_high_water must include all initial labels and fit UInt64"))
        UInt64(high_water)
    end
    return values,limit
end

function _gmsh_next_vertex_number!(queue::_GmshTriangleQueue)
    queue.vertex_high_water<typemax(UInt64) || throw(ArgumentError(
        "refine!: native vertex labels overflow UInt64"))
    queue.vertex_high_water+=UInt64(1)
    return queue.vertex_high_water
end

@inline _gmsh_triangle_priority(queue,T,t)=_gmsh_triangle_priority_numbers(queue.vertex_numbers,T,t)
@inline function _gmsh_triangle_priority_numbers(numbers,T,t)
    a=numbers[_vert(T,t,1)]
    b=numbers[_vert(T,t,2)]
    c=numbers[_vert(T,t,3)]
    a>b && ((a,b)=(b,a))
    b>c && ((b,c)=(c,b))
    a>b && ((a,b)=(b,a))
    return (a,b,c)
end

@inline function _gmsh_triangle_key(T,t)
    a=_vert(T,t,1);b=_vert(T,t,2);c=_vert(T,t,3)
    a>b && ((a,b)=(b,a))
    b>c && ((b,c)=(c,b))
    a>b && ((a,b)=(b,a))
    return (a,b,c)
end

@inline _gmsh_entry_before(a::_GmshTriangleEntry,b::_GmshTriangleEntry)=
    a.radius>b.radius || (a.radius==b.radius && isless(a.priority,b.priority))

function _gmsh_heap_push!(queue::_GmshTriangleQueue,entry::_GmshTriangleEntry)
    heap=queue.heap
    push!(heap,entry)
    slot=length(heap)
    @inbounds while slot>1
        parent=slot>>1
        _gmsh_entry_before(entry,heap[parent]) || break
        heap[slot]=heap[parent]
        slot=parent
    end
    @inbounds heap[slot]=entry
    return nothing
end

function _gmsh_heap_pop!(queue::_GmshTriangleQueue)
    heap=queue.heap
    isempty(heap) && return nothing
    first=heap[1]
    last=pop!(heap)
    if !isempty(heap)
        slot=1
        @inbounds while 2slot<=length(heap)
            child=2slot
            child<length(heap) && _gmsh_entry_before(heap[child+1],heap[child]) &&
                (child+=1)
            _gmsh_entry_before(heap[child],last) || break
            heap[slot]=heap[child]
            slot=child
        end
        @inbounds heap[slot]=last
    end
    delete!(queue.pending,first.key)
    return first
end

@inline function _gmsh_triangle_radius(T,t,gsizes,extend_boundary)
    gsizes.trace isa _GmshSurfaceTrace &&
        return gsizes.trace.radii[t]
    a=_vert(T,t,1);b=_vert(T,t,2);c=_vert(T,t,3)
    background=_gmsh_mean_size3(gsizes.vbgm[a],gsizes.vbgm[b],gsizes.vbgm[c])
    lc=extend_boundary ? min(background,
        _gmsh_mean_size3(gsizes.vsize[a],gsizes.vsize[b],gsizes.vsize[c])) : background
    first=_gmsh_flat_xyz(_pt(T,a))
    center=_gmsh_circumcenter_xyz(first,_gmsh_flat_xyz(_pt(T,b)),
                                _gmsh_flat_xyz(_pt(T,c)))
    return _gmsh_norm3(_gmsh_sub3(first,center))/lc
end

# Gmsh scans the incoming edges (c,a), (a,b), (b,c). Tessella neighbours
# are stored opposite local vertices, so this is the slot order 2,3,1.
function _gmsh_active_edge(T,t,interior,skipped,gsizes,extend_boundary,
                           limit=_GMSH_SURFACE_RADIUS_LIMIT,front=nothing)
    for slot in _gmsh_surface_incoming_slots(T,t,gsizes.trace)
        _gmsh_edge_active(T,t,slot,interior,skipped,gsizes,extend_boundary,limit) &&
            (front===nothing || minmax(_edge(T,t,slot)...) in front) && return slot
    end
    return 0
end
# Whether the cell behind an edge is missing or already small enough.
@inline function _gmsh_edge_active(T,t,slot,interior,skipped,gsizes,extend_boundary,limit)
    neighbour=_nbr(T,t,slot)
    (neighbour==0 || !T.alive[neighbour] || neighbour>length(interior) ||
        !interior[neighbour] || _is_ghost_tri(T,neighbour)) && return true
    _gmsh_triangle_key(T,neighbour) in skipped && return false
    return 0<_gmsh_triangle_radius(T,neighbour,gsizes,extend_boundary)<limit
end

# `updateActiveEdges`: the active edges of a cell join the front.
function _gmsh_front_add!(queue,T,t,interior,skipped,gsizes,extend_boundary,limit)
    for slot in 1:3
        _gmsh_edge_active(T,t,slot,interior,skipped,gsizes,extend_boundary,limit) &&
            push!(queue.front,minmax(_edge(T,t,slot)...))
    end
    return nothing
end

# The first front of `bowyerWatsonFrontalLayers`: every active cell in the
# order of decreasing radius, up to the first small one that is not active.
function _gmsh_front_init!(queue,T,interior,skipped,gsizes,extend_boundary,limit)
    entries=_GmshTriangleEntry[]
    for t in eachindex(T.alive)
        (T.alive[t] && t<=length(interior) && interior[t] && !_is_ghost_tri(T,t)) || continue
        push!(entries,_GmshTriangleEntry(
            _gmsh_triangle_radius(T,t,gsizes,extend_boundary),_gmsh_triangle_key(T,t),
            _gmsh_triangle_priority(queue,T,t),Int32(t)))
    end
    for entry in sort!(entries;lt=_gmsh_entry_before)
        if _gmsh_active_edge(T,entry.triangle,interior,skipped,gsizes,extend_boundary,limit)!=0
            _gmsh_front_add!(queue,T,entry.triangle,interior,skipped,gsizes,extend_boundary,limit)
        elseif entry.radius<limit
            break
        end
    end
    return nothing
end

# The front has been used up: the waiting cells that are still active form the
# next one. False if there are none, the end of the refinement.
function _gmsh_front_advance!(queue,T,interior,skipped,gsizes,extend_boundary,limit)
    empty!(queue.front)
    waiting=copy(queue.waiting);empty!(queue.waiting)
    for entry in waiting
        t=entry.triangle
        (T.alive[t] && _gmsh_triangle_key(T,t)==entry.key &&
         !(entry.key in skipped) && !(entry.key in queue.pending)) || continue
        _gmsh_active_edge(T,t,interior,skipped,gsizes,extend_boundary,limit)==0 && continue
        push!(queue.pending,entry.key)
        _gmsh_heap_push!(queue,entry)
        _gmsh_front_add!(queue,T,t,interior,skipped,gsizes,extend_boundary,limit)
    end
    return !isempty(queue.heap)
end

function _gmsh_queue_triangle!(queue,T,t,interior,skipped,gsizes,
                               algorithm,extend_boundary)
    (t!=0 && t<=length(T.alive) && T.alive[t] &&
     t<=length(interior) && interior[t] && !_is_ghost_tri(T,t)) || return nothing
    key=_gmsh_triangle_key(T,t)
    (key in skipped || key in queue.pending) && return nothing
    radius=_gmsh_triangle_radius(T,t,gsizes,extend_boundary)
    isnan(radius) && throw(ErrorException(
        "refine!: native normalized triangle radius is NaN"))
    if algorithm!==:delaunay
        limit=_gmsh_radius_limit(algorithm)
        radius>limit || return nothing
        _gmsh_active_edge(T,t,interior,skipped,gsizes,extend_boundary,limit)!=0 ||
            return nothing
    else
        radius>=_GMSH_SURFACE_RADIUS_LIMIT || return nothing
    end
    push!(queue.pending,key)
    _gmsh_heap_push!(queue,_GmshTriangleEntry(
        radius,key,_gmsh_triangle_priority(queue,T,t),Int32(t)))
    return nothing
end

function _gmsh_queue_init(T,interior,skipped,gsizes,algorithm,extend_boundary,
                          numbers,high_water)
    queue=_GmshTriangleQueue(_GmshTriangleEntry[],Set{NTuple{3,Int32}}(),
                             numbers,high_water,Set{NTuple{2,Int32}}(),
                             _GmshTriangleEntry[])
    sizehint!(queue.heap,length(T.alive))
    sizehint!(queue.pending,length(T.alive))
    for t in eachindex(T.alive)
        _gmsh_queue_triangle!(queue,T,t,interior,skipped,gsizes,
                              algorithm,extend_boundary)
    end
    algorithm===:frontalquad && _gmsh_front_init!(queue,T,interior,skipped,gsizes,
        extend_boundary,_gmsh_radius_limit(algorithm))
    return queue
end

function _gmsh_queue_select!(queue,T,interior,skipped,gsizes,
                             algorithm,extend_boundary)
    while true
        entry=_gmsh_heap_pop!(queue)
        if entry===nothing
            algorithm===:frontalquad && _gmsh_front_advance!(queue,T,interior,skipped,
                gsizes,extend_boundary,_gmsh_radius_limit(algorithm)) && continue
            return (Int32(0),0)
        end
        t=entry.triangle
        (T.alive[t] && t<=length(interior) && interior[t] &&
         !_is_ghost_tri(T,t) && _gmsh_triangle_key(T,t)==entry.key &&
         !(entry.key in skipped)) || continue
        if algorithm===:frontal
            slot=_gmsh_active_edge(T,t,interior,skipped,gsizes,extend_boundary)
            slot==0 && continue
            return (t,slot)
        elseif algorithm===:frontalquad
            slot=_gmsh_active_edge(T,t,interior,skipped,gsizes,extend_boundary,
                _gmsh_radius_limit(algorithm),queue.front)
            slot==0 && (push!(queue.waiting,entry);continue)
            return (t,slot)
        end
        return (t,0)
    end
end

# optimalPointFrontal supplies the distance along the Voronoi edge. The B
# variant then intersects the normal circle with the CAD plane from angle
# zero, placing the result toward the triangle's opposite vertex. These
# directions differ for an obtuse triangle whose circumcenter is outside.
function _gmsh_frontal_point(T,t,slot,gsizes,extend_boundary)
    a,b,c=_gmsh_surface_triangle_nodes(T,t,gsizes.trace)
    metric=_gmsh_surface_metric(gsizes.trace,_pt(T,a),_pt(T,b),_pt(T,c))
    u,v=_edge(T,t,slot)
    center,_=_gmsh_circumcenter_metric(_pt(T,a),_pt(T,b),_pt(T,c),
                                     metric)
    pu=_pt(T,u);pv=_pt(T,v)
    midpoint=(0.5*(pu[1]+pv[1]),0.5*(pu[2]+pv[2]))
    dx=center[1]-midpoint[1];dy=center[2]-midpoint[2]
    direction_norm=sqrt(dx*dx+dy*dy)
    q=sqrt(dx*metric[1]*dx+2.0*dx*metric[2]*dy+dy*metric[3]*dy)
    (isfinite(q) && q>0) || return nothing
    dirx=dx/direction_norm;diry=dy/direction_norm
    ratio=sqrt(dirx*dirx*metric[1]+2.0*diry*dirx*metric[2]+diry*diry*metric[3])
    background=0.5*(gsizes.vbgm[u]+gsizes.vbgm[v])
    lc=extend_boundary ? min(background,
        0.5*(gsizes.vsize[u]+gsizes.vsize[v])) : background
    distance=min(lc*sqrt(3.0)*0.5,q)
    fast=(midpoint[1]+distance*dirx/ratio,
          midpoint[2]+distance*diry/ratio)
    opposite=_pt(T,_vert(T,t,slot))
    if _gmsh_trace_curved(gsizes.trace)
        # optimalPointFrontalB takes v1 = vertex(active_edge-1), v2 =
        # vertex(active_edge) in the MTriangle's own order; the sense of
        # v1v2 orients the circle the Newton solve starts on.
        o=_vert(T,t,slot)
        logical=_gmsh_surface_triangle_nodes(T,t,gsizes.trace)
        k=logical[1]==o ? 1 : logical[2]==o ? 2 : 3
        v1=logical[mod1(k+1,3)];v2=logical[mod1(k+2,3)]
        return _gmsh_frontal_surface_point(fast,gsizes.trace.lift,
            _gmsh_surface_world(gsizes.trace,T,v1),
            _gmsh_surface_world(gsizes.trace,T,v2),
            _gmsh_surface_world(gsizes.trace,T,o),distance,
            gsizes.trace.newton)
    end
    ex=pv[1]-pu[1];ey=pv[2]-pu[2]
    cross=ex*(opposite[2]-midpoint[2])-ey*(opposite[1]-midpoint[1])
    # optimalPointFrontalB retains its fast point when the cross-product
    # normal is below the pinned physical 1e-12 threshold.
    if abs(cross)>=1e-12
        tangent=_gmsh_normalize3((-cross*ey,cross*ex,0.0))
        return _gmsh_plane_circle_intersection(fast,midpoint,tangent,distance)
    end
    return fast
end

@inline function _gmsh_contains_surface_point(T,t,point)
    a=_pt(T,_vert(T,t,1));b=_pt(T,_vert(T,t,2));c=_pt(T,_vert(T,t,3))
    w=_gmsh_barycentric2(a,b,c,point)
    tolerance=1e-8
    return w[2]>=-tolerance && w[3]>=-tolerance &&
           w[2]<=1.0+tolerance && w[3]<=1.0+tolerance && w[1]>-tolerance
end

@inline function _gmsh_intersect_segments(a,b,c,d)
    orient2(a,b,c)*orient2(a,b,d)>0 && return false
    orient2(c,d,a)*orient2(c,d,b)>0 && return false
    return true
end

# search4Triangle uses invMapUV's parametric tolerance before walking from
# the selected triangle. Near-boundary attempts can therefore allocate a
# native birth label before insertVertexB rejects them. The generic exact
# CDT locator cannot decide this operation's allocation order.
function _gmsh_locate_surface(T,point,interior,start)
    triangle=Int32(start)
    iterations=0
    maximum=length(T.alive)
    while triangle!=0 && triangle<=length(interior) && interior[triangle] &&
          T.alive[triangle] && !_is_ghost_tri(T,triangle)
        _gmsh_contains_surface_point(T,triangle,point) && return triangle
        a=_pt(T,_vert(T,triangle,1))
        b=_pt(T,_vert(T,triangle,2))
        c=_pt(T,_vert(T,triangle,3))
        center=((a[1]+b[1]+c[1])*(1.0/3.0),
                (a[2]+b[2]+c[2])*(1.0/3.0))
        next=Int32(0)
        for slot in (2,3,1)
            u,v=_edge(T,triangle,slot)
            if _gmsh_intersect_segments(_pt(T,u),_pt(T,v),point,center)
                next=_nbr(T,triangle,slot)
                break
            end
        end
        triangle=next
        iterations>maximum && return Int32(0)
        iterations+=1
    end
    return Int32(0)
end

# Updating only the replacement cavity and its outside neighbours gives
# the same active-front admission as the reference set insertion. Heap
# entries carry immutable vertex triples so reused triangle slots are safe.
function _gmsh_queue_update!(queue,T,newtris,interior,skipped,gsizes,
                             algorithm,extend_boundary)
    for t in newtris
        _gmsh_queue_triangle!(queue,T,t,interior,skipped,gsizes,
                              algorithm,extend_boundary)
        algorithm===:delaunay && continue
        for slot in 1:3
            _gmsh_queue_triangle!(queue,T,_nbr(T,t,slot),interior,skipped,
                                  gsizes,algorithm,extend_boundary)
        end
    end
    return nothing
end
