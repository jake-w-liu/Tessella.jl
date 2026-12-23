# The public native producer retains the literal MTriangle slots, Cartesian
# radius arithmetic and every MElement construction, including rejected cells.
# Generic/raw refinement keeps its existing storage and arithmetic contract.
mutable struct _GmshSurfaceTrace{F,G,C}
    world::Vector{NTuple{3,Float64}}
    lift::F
    metric::G
    # Per triangulation slot: the literal MTriangle node order, the element
    # label and the queue radius of the cell stored there. (These were three
    # dictionaries keyed by the sorted node triple, hashed on every read.)
    triangles::Vector{NTuple{3,Int32}}
    elements::Vector{UInt64}
    radii::Vector{Float64}
    element_high_water::UInt64
    extend_boundary::Bool
    # The cells of the candidate under evaluation, one per shell edge in
    # shell order. They are constructed (and numbered) before the insertion
    # is accepted; `_gmsh_surface_trace_bind!` moves them to their slots once
    # the kernel has created the cells.
    child_triangles::Vector{NTuple{3,Int32}}
    child_elements::Vector{UInt64}
    child_radii::Vector{Float64}
    # `true_boundary` of `meshGeneratorPeriodic` (pairs of sampled boundary
    # points) and its FAR point: a frontal point outside is not inserted.
    domain::Vector{NTuple{2,Float64}}
    far::NTuple{2,Float64}
    # The arrays of `optimalPointFrontalB`'s Newton solve, reused per point.
    newton::_GmshNewtonWorkspace
    # The directions of Mesh.Algorithm 8 (`_GmshCrossField`), or `nothing`.
    cross::C
end

# `bowyerWatsonFrontal`'s `pointInsideParametricDomain` test.
@inline _gmsh_surface_candidate_inside(trace,point)=true
@inline _gmsh_surface_candidate_inside(trace::_GmshSurfaceTrace,point)=
    isempty(trace.domain) ||
    _gmsh_point_inside_parametric_domain(trace.domain,(point[1],point[2]),trace.far)

@inline _gmsh_surface_triangle_nodes(T,t,::Nothing)=
    (_vert(T,t,1),_vert(T,t,2),_vert(T,t,3))
@inline _gmsh_surface_triangle_nodes(T,t,trace::_GmshSurfaceTrace)=
    trace.triangles[t]
@inline _gmsh_surface_incoming_slots(T,t,::Nothing)=(2,3,1)
@inline function _gmsh_surface_incoming_slots(T,t,trace::_GmshSurfaceTrace)
    logical=_gmsh_surface_triangle_nodes(T,t,trace)
    storage=(_vert(T,t,1),_vert(T,t,2),_vert(T,t,3))
    return ntuple(i->something(findfirst(==(logical[(2,3,1)[i]]),storage)),3)
end
@inline function _gmsh_surface_world(trace,T,row)
    row<=length(trace.world) && return trace.world[row]
    return trace.lift(T.x[row],T.y[row])
end
function _gmsh_surface_trace_next_element!(trace)
    trace.element_high_water<typemax(UInt64) || throw(ArgumentError(
        "native Surface element construction exhausts UInt64 public labels"))
    trace.element_high_water+=UInt64(1)
    return trace.element_high_water
end
function _gmsh_surface_trace_radius(trace,T,nodes,lc)
    trace.cross===nothing || return _gmsh_cross_radius(trace,T,nodes,lc)
    a,b,c=nodes
    first=_gmsh_surface_world(trace,T,a)
    center=_gmsh_circumcenter_xyz(first,_gmsh_surface_world(trace,T,b),
                                 _gmsh_surface_world(trace,T,c))
    return _gmsh_norm3(_gmsh_sub3(first,center))/lc
end
function _gmsh_surface_trace(T,inside,world,lift,high_water,sizes,background,extend;
                             temporary_cells=0,metric=(1.0,0.0,1.0),initial=nothing,
                             domain=NTuple{2,Float64}[],far=(0.0,0.0),cross=nothing)
    0<=high_water<=typemax(UInt64) || throw(ArgumentError(
        "native Surface element high water must be UInt64 representable"))
    length(world)==T.nreal || throw(ArgumentError(
        "native Surface Cartesian birth rows must align with initial vertices"))
    slots=length(T.alive)
    trace=_GmshSurfaceTrace(copy(world),lift,metric,
        fill((Int32(0),Int32(0),Int32(0)),slots),zeros(UInt64,slots),zeros(slots),
        UInt64(high_water),extend,NTuple{3,Int32}[],UInt64[],Float64[],
        domain,(Float64(far[1]),Float64(far[2])),_GmshNewtonWorkspace(),cross)
    temporary_cells isa Integer && !(temporary_cells isa Bool) && temporary_cells>=0 ||
        throw(ArgumentError("native temporary Surface cell count must be a nonnegative integer"))
    # meshGenerator constructs the recovered initial faces, delaunayizes BDS,
    # deletes the temporary GFace mesh, then BDS2GMSH constructs the queue input.
    for _ in 1:temporary_cells
        _gmsh_surface_trace_next_element!(trace)
    end
    # `initial` lists the cells as BDS2GMSH constructs them after
    # `delaunayizeBDS` — (slot, MTriangle node order) — when that pass may have
    # swapped edges; otherwise the slots are the recovered PolyMesh faces.
    cells=initial===nothing ?
        ((triangle,(_vert(T,triangle,1),_vert(T,triangle,3),_vert(T,triangle,2)))
         for triangle in eachindex(T.alive) if inside[triangle]) : initial
    for (triangle,nodes) in cells
        trace.triangles[triangle]=nodes
        trace.elements[triangle]=_gmsh_surface_trace_next_element!(trace)
        a,b,c=nodes
        # buildMeshGenerationDataStructures uses this decimal literal for the
        # initial queue; inserted MTri3 cells use ONE_THIRD instead.
        lc=0.3333333333*(sizes[a]+sizes[b]+sizes[c])
        bg=0.3333333333*(background[a]+background[b]+background[c])
        trace.radii[triangle]=_gmsh_surface_trace_radius(trace,T,nodes,extend ? min(lc,bg) : bg)
    end
    return trace
end
@inline _gmsh_surface_metric(::Nothing)=(1.0,0.0,1.0)
@inline _gmsh_surface_metric(trace::_GmshSurfaceTrace)=trace.metric
# Per-triangle tensor arm: a constant (a,b,d) pullback stays constant, while a
# callable metric source evaluates at the cell's parameter centroid so the
# cavity in-circle test and circumcenter use the local background tensor.
@inline _gmsh_surface_metric(::Nothing,pu,pv,pw)=(1.0,0.0,1.0)
@inline _gmsh_surface_metric(trace::_GmshSurfaceTrace,pu,pv,pw)=
    _gmsh_trace_metric(trace.metric,pu,pv,pw)
@inline _gmsh_trace_metric(metric::NTuple{3,Float64},pu,pv,pw)=metric
@inline _gmsh_trace_metric(metric,pu,pv,pw)=metric(
    (pu[1]+pv[1]+pw[1])/3.0,(pu[2]+pv[2]+pw[2])/3.0)

# `buildMetric(gf, uv)` of a curved chart: the first fundamental form
# `(E,F,G)` of `form(u,v)`. Its cells read it at the centroid exactly as
# `optimalPointFrontal` and `inCircumCircleAniso` form it, `* ONE_THIRD`; the
# frontal point then lies on the surface (`optimalPointFrontalB`) and every
# test of one insertion uses the seed cell's tensor (`metricb`).
struct _GmshFirstFundamental{F}
    form::F
end
(metric::_GmshFirstFundamental)(u,v)=metric.form(u,v)
const _GMSH_ONE_THIRD=1.0/3.0
@inline _gmsh_trace_metric(metric::_GmshFirstFundamental,pu,pv,pw)=metric.form(
    (pu[1]+pv[1]+pw[1])*_GMSH_ONE_THIRD,(pu[2]+pv[2]+pw[2])*_GMSH_ONE_THIRD)
include("Mesh2DGmshCrossField.jl")
@inline _gmsh_trace_curved(trace)=false
@inline _gmsh_trace_curved(trace::_GmshSurfaceTrace)=trace.metric isa _GmshFirstFundamental
# The tensor every cavity test of one insertion uses on a curved chart, or
# `nothing` where each cell reads its own (a constant tensor makes both equal).
@inline _gmsh_seed_metric(trace,T,a,b,c)=_gmsh_trace_curved(trace) ?
    _gmsh_surface_metric(trace,_pt(T,a),_pt(T,b),_pt(T,c)) : nothing
@inline _gmsh_surface_delaunay_point(T,a,b,c,::Nothing)=
    _gmsh_circumcenter_xy(_pt(T,a),_pt(T,b),_pt(T,c))
@inline function _gmsh_surface_delaunay_point(T,a,b,c,trace::_GmshSurfaceTrace)
    # bowyerWatson recomputes circumCenterMetric after circUV. The earlier
    # Euclidean XY construction is overwritten and must not decide a birth.
    pa=_pt(T,a);pb=_pt(T,b);pc=_pt(T,c)
    metric=_gmsh_surface_metric(trace,pa,pb,pc)
    center,_=_gmsh_circumcenter_metric(pa,pb,pc,metric)
    return center
end
# The three node rows in ascending order: the key of `_gmsh_triangle_key`
# for a cell that is not stored yet, without sorting a temporary vector.
@inline function _gmsh_sorted_key(a::Int32,b::Int32,c::Int32)
    a>b && ((a,b)=(b,a))
    b>c && ((b,c)=(c,b))
    a>b && ((a,b)=(b,a))
    return (a,b,c)
end
@inline _gmsh_sorted_key(a,b,c)=_gmsh_sorted_key(Int32(a),Int32(b),Int32(c))
function _gmsh_surface_trace_children!(trace,T,cavity,boundary,vid,vsize,vbgm,lc1,bg)
    trace===nothing && return nothing
    empty!(trace.child_triangles);empty!(trace.child_elements)
    empty!(trace.child_radii)
    length(cavity)>1 && length(boundary)==length(cavity)+2 || return nothing
    for (a,b,_) in boundary
        nodes=(b,a,vid)
        push!(trace.child_triangles,nodes)
        push!(trace.child_elements,_gmsh_surface_trace_next_element!(trace))
        lc=(vsize[b]+vsize[a]+lc1)*(1.0/3.0)
        background=(vbgm[b]+vbgm[a]+bg)*(1.0/3.0)
        push!(trace.child_radii,_gmsh_surface_trace_radius(trace,T,nodes,
            trace.extend_boundary ? min(lc,background) : background))
    end
    return nothing
end

# The kernel created one cell per shell edge of the accepted candidate, in
# shell order: `slots[i]` holds the i-th child registered above.
_gmsh_surface_trace_bind!(trace,slots)=nothing
function _gmsh_surface_trace_bind!(trace::_GmshSurfaceTrace,slots::Vector{Int32})
    length(slots)==length(trace.child_triangles) || throw(ErrorException(
        "native Surface trace: new cells do not match the accepted shell"))
    highest=maximum(slots;init=Int32(0))
    if highest>length(trace.triangles)
        resize!(trace.triangles,highest);resize!(trace.elements,highest)
        resize!(trace.radii,highest)
    end
    @inbounds for (index,slot) in enumerate(slots)
        trace.triangles[slot]=trace.child_triangles[index]
        trace.elements[slot]=trace.child_elements[index]
        trace.radii[slot]=trace.child_radii[index]
    end
    return nothing
end

# `GPoint::succeeded` of `GFace::point(u,v)`; a chart that can fail to
# evaluate (a discreteFace outside its parameter triangles) overrides it.
_gmsh_surface_point_succeeded(lift,u,v)=true

# insertVertexB evaluates the retained MTriangle slots in UV, but all close
# point distances use the actual Cartesian MVertex coordinates. The raw
# insertion path retains its separate existing admission contract.
function _gmsh_native_trace_cavity_accept(T,cavity,boundary,parameter,onmodel,
                                         length_scale,trace,verify_star)
    # insertAPoint calls insertVertexB only when `gf->point` succeeded.
    _gmsh_surface_point_succeeded(trace.lift,parameter[1],parameter[2]) || return false
    length(cavity)==1 && return false
    length(boundary)==length(cavity)+2 || return false
    old_volume=0.0
    for triangle in cavity
        _is_ghost_tri(T,triangle) && return false
        a,b,c=_gmsh_surface_triangle_nodes(T,triangle,trace)
        old_volume+=_gmsh_surface_area2(_pt(T,a),_pt(T,b),_pt(T,c))
    end
    point=trace.lift(parameter...)
    new_volume=0.0;too_close=false
    for (a,b,_) in boundary
        first=_gmsh_surface_world(trace,T,b)
        second=_gmsh_surface_world(trace,T,a)
        d1=_gmsh_norm3(_gmsh_sub3(first,point))
        d2=_gmsh_norm3(_gmsh_sub3(second,point))
        d3=_gmsh_norm3(_gmsh_sub3(first,second))
        limit=length_scale(b,a)
        cosine=(d1*d1+d2*d2-d3*d3)/(2.0*d1*d2)
        perpendicular=1e22
        if b in onmodel && a in onmodel
            cross=_gmsh_cross3(_gmsh_sub3(second,first),_gmsh_sub3(point,first))
            perpendicular=_gmsh_norm3(cross)/d3
        end
        (d1<limit*.5 || d2<limit*.5 || perpendicular<limit*.4 ||
         cosine<-.9999) && (too_close=true)
        area=_gmsh_surface_area2(_pt(T,b),_pt(T,a),parameter)
        area<1e-25 && (area=1e22)
        new_volume+=area
    end
    epsilon=verify_star ? 1e-12 : 1e12
    return abs(old_volume-new_volume)<epsilon*old_volume && !too_close
end
# The `metricb` overload of inCircumCircleAniso evaluates every cavity
# member against the candidate's metric — the tensor `buildMetric` returns
# for the seed triangle's centroid in `insertAPoint`'s caller — not a fresh
# per-member tensor. `metric[]` is armed per candidate by `refine!`; a
# `nothing` payload keeps the per-member evaluation for other callers.
mutable struct _GmshSurfaceCircleTest{S}
    trace::S
    metric::Base.RefValue{Union{Nothing,NTuple{3,Float64}}}
end
_GmshSurfaceCircleTest(trace)=_GmshSurfaceCircleTest{typeof(trace)}(trace,
    Ref{Union{Nothing,NTuple{3,Float64}}}(nothing))
function (test::_GmshSurfaceCircleTest)(T,t,vid)
    metric=test.metric[]
    metric===nothing && return _gmsh_in_circumcircle(T,t,vid,test.trace)
    _is_ghost_tri(T,t) && return false
    first,second,third=_gmsh_surface_triangle_nodes(T,t,test.trace)
    a=_pt(T,first);b=_pt(T,second);c=_pt(T,third)
    center,radius=_gmsh_circumcenter_metric(a,b,c,metric)
    point=_pt(T,vid)
    return _gmsh_metric_distance2(center,point,metric)<radius
end

