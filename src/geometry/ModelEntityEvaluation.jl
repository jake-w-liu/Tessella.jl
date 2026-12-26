include("ModelSurfaceClosestPoint.jl")

function _model_evaluation_values(
    values,stride::Int,caller::AbstractString,what::AbstractString)
    (values isa AbstractVector || values isa Tuple) || throw(ArgumentError(
        "$caller: $what must be a vector or tuple"))
    length(values)%stride==0 || throw(ArgumentError(
        "$caller: $what length must be a multiple of $stride"))
    output=Vector{Float64}(undef,length(values))
    for (index,value) in enumerate(values)
        output[index]=_finite_scalar(value,caller,what)
    end
    return output
end

function _model_evaluation_entity(
    m::GeoModel,dim,tag,allowed,caller::AbstractString)
    dimension,entity_tag=_model_metadata_entity(m,dim,tag,caller)
    dimension in allowed || throw(ArgumentError(
        "$caller: dimension $dimension is unsupported; expected " *
        join(allowed," or ")))
    return dimension,entity_tag
end

@inline function _model_rational_float(
    value::Rational{BigInt},caller::AbstractString,what::AbstractString)
    converted=Float64(value)
    isfinite(converted) || throw(ArgumentError(
        "$caller: $what is not Float64-representable"))
    return converted
end

function _model_line_geometry(
    m::GeoModel,tag::Int,caller::AbstractString)
    _model_require_line_curve(m,tag,caller,"curve evaluation")
    first_point,last_point=m.curves[tag]
    haskey(m.points,first_point) || throw(ArgumentError(
        "$caller: Line[$tag] references unknown Point[$first_point]"))
    haskey(m.points,last_point) || throw(ArgumentError(
        "$caller: Line[$tag] references unknown Point[$last_point]"))
    first_coordinate=m.points[first_point]
    last_coordinate=m.points[last_point]
    R=Rational{BigInt}
    delta=ntuple(
        axis->R(last_coordinate[axis])-R(first_coordinate[axis]),3)
    squared=sum(component->component^2,delta)
    squared>0 || throw(ArgumentError(
        "$caller: Line[$tag] has coincident endpoints"))
    return (
        first=first_coordinate,
        last=last_coordinate,
        delta=delta,
        squared=squared,
    )
end

function _model_line_derivative(line,tag::Int,caller::AbstractString)
    return ntuple(axis->_model_rational_float(
        line.delta[axis],caller,"Line[$tag] derivative"),3)
end

# The exact sum of five doubles rounded to nearest even: the partial sums are
# kept as a non-overlapping expansion and rounded once, as in CPython's
# `math.fsum`. `nothing` when a partial sum overflows.
function _model_exact_sum5(x1::Float64,x2::Float64,x3::Float64,x4::Float64,x5::Float64)
    partials=(0.0,0.0,0.0,0.0,0.0);n=0
    for term in (x1,x2,x3,x4,x5)
        x=term;kept=0
        for k in 1:n
            y=partials[k]
            abs(x)<abs(y) && ((x,y)=(y,x))
            hi=x+y
            lo=y-(hi-x)
            if lo!=0.0
                kept+=1
                partials=Base.setindex(partials,lo,kept)
            end
            x=hi
        end
        isfinite(x) || return nothing
        n=kept
        if x!=0.0
            n+=1
            partials=Base.setindex(partials,x,n)
        end
    end
    n==0 && return 0.0
    hi=partials[n];rest=n-1;lo=0.0
    while rest>0
        x=hi;y=partials[rest];rest-=1
        hi=x+y
        lo=y-(hi-x)
        lo!=0.0 && break
    end
    if rest>0 && ((lo<0.0 && partials[rest]<0.0) || (lo>0.0 && partials[rest]>0.0))
        y=2.0lo;x=hi+y
        y==x-hi && (hi=x)
    end
    return hi
end

# `a + t(b - a)` rounded once, the value the rational evaluation below
# returns, from two error-free products and an exact sum. `nothing` outside
# the range where the products' errors are representable, and when the terms
# are more than 100 binades apart: the rational path converts through a
# 256-bit quotient, which holds every bit only of terms that close.
function _model_exact_lerp(a::Float64,b::Float64,t::Float64)
    p=t*b;q=t*a
    (isfinite(p) && isfinite(q)) || return nothing
    (t==0.0 || b==0.0 || abs(p)>=0x1p-960) || return nothing
    (t==0.0 || a==0.0 || abs(q)>=0x1p-960) || return nothing
    largest=max(abs(a),abs(p),abs(q))
    floor=largest*0x1p-100
    ((a==0.0 || abs(a)>=floor) && (p==0.0 || abs(p)>=floor) && (q==0.0 || abs(q)>=floor)) ||
        return nothing
    return _model_exact_sum5(a,p,fma(t,b,-p),-q,-fma(t,a,-q))
end

# A straight Line of the built-in kernel at `parameter`, without the rational
# arithmetic: curve length and size integration evaluate hundreds of points
# per Line. `nothing` leaves the evaluation, and every diagnostic, to the
# rational path.
function _model_line_point_fast(m::GeoModel,tag::Int,parameter::Float64)
    curve=get(m.curves,tag,nothing)
    curve===nothing && return nothing
    first_point,last_point=curve
    first=get(m.points,first_point,nothing);last=get(m.points,last_point,nothing)
    (first===nothing || last===nothing) && return nothing
    (first[1]==last[1] && first[2]==last[2] && first[3]==last[3]) && return nothing
    x=_model_exact_lerp(first[1],last[1],parameter)
    y=_model_exact_lerp(first[2],last[2],parameter)
    z=_model_exact_lerp(first[3],last[3],parameter)
    (x===nothing || y===nothing || z===nothing) && return nothing
    (isfinite(x) && isfinite(y) && isfinite(z)) || return nothing
    return (x,y,z)
end

function _model_line_point(
    line,parameter,caller::AbstractString,point_index::Int)
    R=Rational{BigInt}
    t=R(parameter)
    return ntuple(3) do axis
        _model_rational_float(
            R(line.first[axis])+t*line.delta[axis],caller,
            "Line value for point $point_index")
    end
end

function _model_line_parameter_exact(line,coordinate::NTuple{3,Float64})
    R=Rational{BigInt}
    offset=ntuple(axis->R(coordinate[axis])-R(line.first[axis]),3)
    numerator=sum(axis->offset[axis]*line.delta[axis],1:3)
    return numerator/line.squared,offset
end

# Within `tolerance` of the segment: a point evaluated on a slanted Line is
# off it by rounding, so an exact test rejects most of the Line's own points.
function _model_line_contains(line,coordinate::NTuple{3,Float64},tolerance::Float64)
    parameter,offset=_model_line_parameter_exact(line,coordinate)
    nearest=clamp(parameter,0,1)
    distance=ntuple(axis->Float64(offset[axis]-nearest*line.delta[axis]),3)
    return hypot(distance...)<=tolerance
end

@inline function _model_cross3(first,second)
    return (
        first[2]*second[3]-first[3]*second[2],
        first[3]*second[1]-first[1]*second[3],
        first[1]*second[2]-first[2]*second[1],
    )
end

function _model_normalize3(vector,caller::AbstractString,what::AbstractString)
    magnitude=hypot(vector...)
    (isfinite(magnitude) && magnitude>0) || throw(ArgumentError(
        "$caller: $what is degenerate"))
    normalized=ntuple(axis->vector[axis]/magnitude,3)
    all(isfinite,normalized) || throw(ArgumentError(
        "$caller: $what is not Float64-representable"))
    return normalized
end

# A Plane's frame is a function of the model alone, but rebuilding it is not
# cheap: a native Plane without its constructor's frame refits from curve
# samples and the model's bounding box (every curve sampled). Operations that
# evaluate thousands of points of an unchanged model (set_order, refine,
# Laplace2D/Relocate2D) run inside `_model_frame_scope`, where each
# (model, Plane) frame is built once.
function _model_frame_scope(f)
    haskey(task_local_storage(),:_model_plane_frame_cache) && return f()
    return task_local_storage(f,:_model_plane_frame_cache,
                              Dict{Tuple{GeoModel,Int},Any}())
end

function _model_plane_frame(
    m::GeoModel,tag::Int,caller::AbstractString)
    kept=_model_kept(m)
    kept===nothing || return get!(()->_model_plane_frame_built(m,tag,caller),kept.frames,tag)
    cache=get(task_local_storage(),:_model_plane_frame_cache,nothing)
    cache===nothing && return _model_plane_frame_built(m,tag,caller)
    return get!(()->_model_plane_frame_built(m,tag,caller),
                cache::Dict{Tuple{GeoModel,Int},Any},(m,tag))
end

function _model_plane_frame_built(
    m::GeoModel,tag::Int,caller::AbstractString)
    native=_gmsh_native_surface_evaluation_frame(m,tag,caller)
    native===nothing || return native
    geometry=_model_plane_geometry(m,tag,caller)
    normal=(geometry.properties[1],geometry.properties[2],
            geometry.properties[3])
    rhs=geometry.properties[4]
    dominant=if abs(normal[1])>=abs(normal[2]) &&
                abs(normal[1])>=abs(normal[3])
        1
    elseif abs(normal[2])>=abs(normal[1]) &&
            abs(normal[2])>=abs(normal[3])
        2
    else
        3
    end
    R=Rational{BigInt}
    intercept=_model_rational_float(
        R(rhs)/R(normal[dominant]),caller,"Plane[$tag] frame origin")
    origin=ntuple(axis->axis==dominant ? intercept : 0.0,3)
    reference=normal[1]==0 ? (1.0,0.0,0.0) :
              normal[2]==0 ? (0.0,1.0,0.0) : (0.0,0.0,1.0)
    first_direction=_model_normalize3(
        _model_cross3(normal,reference),caller,"Plane[$tag] first direction")
    second_direction=_model_normalize3(
        _model_cross3(first_direction,normal),caller,
        "Plane[$tag] second direction")
    return merge(geometry,(
        normal=normal,
        origin=origin,
        first_direction=first_direction,
        second_direction=second_direction,
    ))
end

function _model_plane_point(
    plane,first_parameter,second_parameter,caller::AbstractString,
    point_index::Int)
    hasproperty(plane,:native_frame) && return _surface_metric_lift(
        plane.native_frame,first_parameter,second_parameter)
    R=Rational{BigInt}
    u=R(first_parameter);v=R(second_parameter)
    return ntuple(3) do axis
        _model_rational_float(
            R(plane.origin[axis])+R(plane.first_direction[axis])*u+
            R(plane.second_direction[axis])*v,caller,
            "Plane value for point $point_index")
    end
end

function _model_plane_parameters_exact(
    plane,coordinate::NTuple{3,Float64})
    R=Rational{BigInt}
    offset=ntuple(axis->R(coordinate[axis])-R(plane.origin[axis]),3)
    first=ntuple(axis->R(plane.first_direction[axis]),3)
    second=ntuple(axis->R(plane.second_direction[axis]),3)
    g11=sum(component->component^2,first)
    g12=sum(axis->first[axis]*second[axis],1:3)
    g22=sum(component->component^2,second)
    b1=sum(axis->offset[axis]*first[axis],1:3)
    b2=sum(axis->offset[axis]*second[axis],1:3)
    determinant=g11*g22-g12^2
    determinant>0 || throw(ErrorException(
        "internal Plane frame is singular"))
    return ((b1*g22-b2*g12)/determinant,
            (b2*g11-b1*g12)/determinant)
end

function _model_plane_parameters(
    plane,coordinate::NTuple{3,Float64},caller::AbstractString,
    point_index::Int)
    hasproperty(plane,:native_frame) && return _gmsh_native_surface_parameters(
        plane.native_frame,coordinate)
    exact=_model_plane_parameters_exact(plane,coordinate)
    return ntuple(axis->_model_rational_float(
        exact[axis],caller,"Plane parameter for point $point_index"),2)
end

function _model_plane_polygons(m::GeoModel,tag::Int,plane)
    first_axis,second_axis=plane.projection
    return [NTuple{2,Float64}[
        (m.points[point][first_axis],m.points[point][second_axis])
        for point in _loop_points(m,loop)] for loop in m.surfaces[tag]]
end

# A contains/projection query flattens the boundary to a polygon; non-`Line`
# boundary curves contribute their evaluated interior chain so the bulge is
# not silently lost.
function _model_plane_boundary_polygons(m::GeoModel,tag::Int,plane,
                                        caller::AbstractString)
    if all(curve->_curve_type(m,curve)===:line,
           _model_surface_curves(m,tag))
        return _model_plane_polygons(m,tag,plane)
    end
    first_axis,second_axis=plane.projection
    return [NTuple{2,Float64}[
        (coordinate[first_axis],coordinate[second_axis])
        for coordinate in first(_surface_loop_vertex_chain(m,loop,caller))]
        for loop in m.surfaces[tag]]
end

# Within `tolerance` of the Plane, as for a Line: only axis-parallel Planes
# contain the exact values of their own points.
function _model_plane_contains(
    polygons,plane,coordinate::NTuple{3,Float64},tolerance::Float64)
    normal=plane.normal
    offset=ntuple(axis->coordinate[axis]-plane.origin[axis],3)
    distance=(offset[1]*normal[1]+offset[2]*normal[2]+offset[3]*normal[3])/hypot(normal...)
    abs(distance)<=tolerance || return false
    first_axis,second_axis=plane.projection
    projected=(coordinate[first_axis],coordinate[second_axis])
    _model_loop_position2(projected,first(polygons))==1 || return false
    return all(polygon->_model_loop_position2(projected,polygon)==0,
               Iterators.drop(polygons,1))
end

function _model_plane_parameter_bounds(plane,caller::AbstractString)
    hasproperty(plane,:native_bounds) && return plane.native_bounds
    parameters=NTuple{2,Float64}[
        _model_plane_parameters(plane,coordinate,caller,index)
        for (index,coordinate) in pairs(plane.coordinates)]
    return (
        minimum(parameter->parameter[1],parameters),
        minimum(parameter->parameter[2],parameters),
    ),(
        maximum(parameter->parameter[1],parameters),
        maximum(parameter->parameter[2],parameters),
    )
end

# What queries have worked out about a model and what holds as long as nobody
# changes it: its size, the entities above each entity, boxes and the frames of
# its planes. The API sets
# it under the lock of the session and drops it when the session may change.
# Without it every query works out what it needs.
mutable struct _ModelKept
    const model::GeoModel
    lc::Float64
    const upward::Dict{Int,Dict{Int,Vector{Int}}}
    const boxes::Dict{Tuple{Int,Int},NTuple{6,Float64}}
    const frames::Dict{Int,Any}
end
const _MODEL_KEPT=Ref{Union{Nothing,_ModelKept}}(nothing)
function _model_kept(m::GeoModel)
    kept=_MODEL_KEPT[]
    return kept!==nothing && kept.model===m ? kept : nothing
end
function _model_keep!(m::GeoModel)
    _model_kept(m)===nothing && (_MODEL_KEPT[]=_ModelKept(m,NaN,Dict{Int,Dict{Int,Vector{Int}}}(),
        Dict{Tuple{Int,Int},NTuple{6,Float64}}(),Dict{Int,Any}()))
    return m
end

# `CTX::instance()->lc` — the diagonal of the model's point bounding box after
# `FinishUpBoundingBox`'s degenerate-axis padding (`tol = max(1e-6,
# Geometry.Tolerance)`). Feeds the `tol·lc` convergence bound of `XYZToU`.
function _model_lc(m::GeoModel)
    kept=_model_kept(m)
    kept===nothing && return _model_lc_built(m)
    isnan(kept.lc) && (kept.lc=_model_lc_built(m))
    return kept.lc
end
function _model_lc_built(m::GeoModel)
    isempty(m.points) && return 1.0
    lo=reduce((a,b)->min.(a,b),values(m.points))
    hi=reduce((a,b)->max.(a,b),values(m.points))
    range=(hi[1]-lo[1],hi[2]-lo[2],hi[3]-lo[3])
    tol=1e-6
    pad=(0.0,0.0,0.0)
    if range[1]<tol && range[2]<tol && range[3]<tol
        pad=(1.0,1.0,0.0)
    elseif range[1]<tol && range[2]<tol
        pad=(range[3],range[3],0.0)
    elseif range[1]<tol && range[3]<tol
        pad=(range[2],0.0,0.0)
    elseif range[2]<tol && range[3]<tol
        pad=(0.0,range[1],0.0)
    elseif range[1]<tol
        pad=(sqrt(fma(range[2],range[2],range[3]*range[3])),0.0,0.0)
    elseif range[2]<tol
        pad=(0.0,sqrt(fma(range[1],range[1],range[3]*range[3])),0.0)
    end
    return sqrt(fma(range[1]+2.0*pad[1],range[1]+2.0*pad[1],
        fma(range[2]+2.0*pad[2],range[2]+2.0*pad[2],
            (range[3]+2.0*pad[3])*(range[3]+2.0*pad[3]))))
end

# `append!` of a tuple looks for its place in all of `output` when Julia runs with -O1
# or less: 200,000 points took 40 s.
function _model_append_point!(output::Vector{Float64},point)
    x,y,z=point
    push!(output,x);push!(output,y);push!(output,z)
    return output
end

# ── Ruled-surface evaluation ─────────────────────────────────────────────
#
# `InterpolateRuledSurface` (GeoInterpolation.cpp): the first boundary loop's
# signed curves are the generatrices — a negative tag evaluates the forward
# curve at `1-t` — blended by `TransfiniteQua` (4 borders), `TransfiniteTriB`
# (3 borders, the default) or `TransfiniteTri` (3 borders, `Geometry.
# OldRuledSurface`). A shared `In Sphere` center — or circle-arc generatrices
# sharing a center with at least two distinct arc-plane normals — marks a
# sphere patch, whose blend is reprojected by `TransfiniteSph`.

# Signed generatrix evaluation: `InterpolateCurve` on a reversed `Curve`
# delegates to the forward record at `1-u` (built-in `[0,1]` parameter range).
# `MSH_SEGM_LINE` evaluates `v1 + t*(v2-v1)` in plain doubles — the exact-
# rational `_model_line_point` path would shift these evals by an ulp.
@inline function _ruled_curve_point(m::GeoModel,signed::Int,t::Float64,
                                    caller::AbstractString)
    tag=abs(signed)
    parameter=signed>0 ? t : 1.0-t
    if _curve_type(m,tag)===:line
        endpoints=m.curves[tag]
        first=m.points[endpoints[1]];last=m.points[endpoints[2]]
        return (first[1]+parameter*(last[1]-first[1]),
                first[2]+parameter*(last[2]-first[2]),
                first[3]+parameter*(last[3]-first[3]))
    end
    _curve_type(m,tag)===:boundary_layer &&
        # `TRAN_QUA` can't interpolate a discrete generatrix upstream; the
        # emitted top row IS the chapeau's boundary — evaluate the producer.
        return _ruled_point3(_model_curve_part_point(m,tag,parameter,caller))
    adapter=_ruled_cached(()->_model_high_order_curve_geometry(m,tag,caller),
                          :curve,tag)
    if adapter!==nothing && adapter.kind in (:arc,:spline)
        return _ruled_point3(_model_high_order_curve_point(adapter,parameter,caller))
    end
    return _ruled_point3(_model_curve_point(m,tag,parameter,caller))
end

# A point of whatever container an evaluator returns, as the concrete tuple
# the blends and sweeps take (same values).
@inline _ruled_point3(x)=(Float64(x[1])::Float64,Float64(x[2])::Float64,
                          Float64(x[3])::Float64)

# The arc frame (`EndCurve`) of a signed generatrix — negative tags rebuild the
# frame on the reversed control list (`List_Invert`; ellipse arcs keep their
# center/major pair interior: `[e4,e2,e3,e1]`).
function _ruled_arc_frame(m::GeoModel,signed::Int,caller::AbstractString)
    tag=abs(signed)
    cps=m.curve_control_points[tag]
    kind=_curve_type(m,tag)
    ordered=signed>0 ? cps :
        kind===:ellipse ? [cps[4],cps[2],cps[3],cps[1]] : reverse(cps)
    stored=get(m.curve_geometry,tag,nothing)
    n=stored===nothing || !hasproperty(stored,:n) ? (0.0,0.0,1.0) : stored.n
    coords=NTuple{3,Float64}[]
    for p in ordered
        haskey(m.points,p) || throw(ArgumentError(
            "$caller: Curve[$tag] references unknown Point[$p]"))
        push!(coords,m.points[p])
    end
    return _arc_geometry(coords,kind,n,signed,caller,m.meshing.rules)
end

# Sphere-patch detection: `s->InSphereCenter` wins outright; otherwise every
# generatrix (up to four) must be a circle arc sharing the same center
# position (`CompareVertex` compares coordinates), and the arcs must not all
# share a single plane normal — coplanar circles bound a flat patch.
function _ruled_sphere_center(m::GeoModel,tag::Int,gens::Vector{Int},
                              caller::AbstractString)
    geometry=get(m.surface_geometry,tag,nothing)
    if geometry!==nothing && hasproperty(geometry,:sphere_center)
        sc=geometry.sphere_center
        haskey(m.points,sc) || throw(ArgumentError(
            "$caller: Surface[$tag] references unknown sphere center " *
            "Point[$sc]"))
        return m.points[sc]
    end
    O=nothing; normals=NTuple{3,Float64}[]
    for (index,signed) in enumerate(Iterators.take(gens,4))
        # Only an arc of the built-in kernel has control points; a circle of
        # OpenCASCADE is not one, and a layer may be extruded from it.
        _curve_type(m,abs(signed))===:circle &&
            haskey(m.curve_control_points,abs(signed)) || return nothing
        frame=_ruled_arc_frame(m,signed,caller)
        if index==1
            O=frame.center
        elseif frame.center!=O
            return nothing
        end
        push!(normals,frame.n)
    end
    O===nothing && return nothing
    all(normal->normal==first(normals),normals) && return nothing
    return O
end

# `TransfiniteSph` — reproject the blend onto the sphere through `center`
# whose radius is `|S0 - O|` (the first corner vertex).
function _ruled_sphere_project(corner,center,point)
    r=sqrt((corner[1]-center[1])*(corner[1]-center[1])+
           (corner[2]-center[2])*(corner[2]-center[2])+
           (corner[3]-center[3])*(corner[3]-center[3]))
    s=sqrt((point[1]-center[1])*(point[1]-center[1])+
           (point[2]-center[2])*(point[2]-center[2])+
           (point[3]-center[3])*(point[3]-center[3]))
    return (center[1]+r*(point[1]-center[1])/s,
            center[2]+r*(point[2]-center[2])/s,
            center[3]+r*(point[3]-center[3])/s)
end

# `TransfiniteQua` — bilinear blend of the four generatrices minus the
# bilinear corner patch (the TRAN_QUA macro, evaluated axis-wise).
function _ruled_qua_blend(u::Float64,v::Float64,c1,c2,c3,c4,S)
    return ntuple(3) do axis
        (1.0-u)*c4[axis]+u*c2[axis]+(1.0-v)*c1[axis]+v*c3[axis]-
        ((1.0-u)*(1.0-v)*S[1][axis]+u*(1.0-v)*S[2][axis]+
         u*v*S[3][axis]+(1.0-u)*v*S[4][axis])
    end
end

# `TransfiniteTri` (the `!` old flag form) — the TRAN_TRI macro.
function _ruled_tri_blend_old(u::Float64,v::Float64,c1,c2,c3,S)
    return ntuple(3) do axis
        u*c2[axis]+(1.0-v)*c1[axis]+v*c3[axis]-
        (u*(1.0-v)*S[2][axis]+u*v*S[3][axis])
    end
end

# `TransfiniteTriB` (default) — the TRAN_TRIB macro: opposite-vertex
# extrapolation along each edge (`C0@u-v`, `C2@1-u+v`, `C1@1-v`).
function _ruled_trib_blend(u::Float64,v::Float64,c1,c1b,c2,c2b,c3,c3b,S)
    return ntuple(3) do axis
        (1.0-u)*(c1[axis]+c3b[axis]-S[1][axis])+
        (u-v)*(c2[axis]+c1b[axis]-S[2][axis])+
        v*(c3[axis]+c2b[axis]-S[3][axis])
    end
end

# `point(u,v)` on a four-generatrix ruled surface with pre-resolved corner
# vertices `S` — `TransfiniteQua` plus the optional `TransfiniteSph`
# projection — without re-reading the loop or re-detecting the sphere.
# Transfinite `In Sphere` patches evaluate this continuously per interior
# node.
function _ruled_qua_point(m::GeoModel,gens,S,u::Float64,v::Float64,
                          center,caller::AbstractString)
    point=_ruled_qua_blend(u,v,
        _ruled_curve_point(m,gens[1],u,caller),
        _ruled_curve_point(m,gens[2],v,caller),
        _ruled_curve_point(m,gens[3],1.0-u,caller),
        _ruled_curve_point(m,gens[4],1.0-v,caller),S)
    center===nothing || (point=_ruled_sphere_project(S[1],center,point))
    return point
end

# `InterpolateExtrudedSurface` (`Geometry.ExactExtrusion`, on by default):
# a surface swept by a rigid `Extrude` evaluates its source curve and applies
# `ExtrudeParams::Extrude(t)` instead of blending its four generatrices,
# before any ruled or sphere-patch logic. The slot of the source among the
# generatrices picks the `(u,v)` roles. Upstream applies the formula even to
# a surface moved after its extrusion ("this WILL fail"); here a surface whose
# corners no longer sit where the formula puts them keeps the blend.
function _ruled_exact_extrusion(m::GeoModel,tag::Int,gens::Vector{Int},
                                caller::AbstractString)
    3<=length(gens)<=4 || return nothing
    spec=get(m.meshing.extrude_specs,(2,tag),nothing)
    spec===nothing && return nothing
    link=get(m.meshing.extrude_sources,(2,tag),nothing)
    (link===nothing || link[1]!=1) && return nothing
    return _ruled_exact_extrusion(m,spec,link[2],tag,gens,caller)
end

# Past the lookups, specialized on the concrete sweep record.
function _ruled_exact_extrusion(m::GeoModel,spec,source::Int,tag::Int,
                                gens::Vector{Int},caller::AbstractString)
    slot=_ruled_exact_slot(m,spec,source,tag,gens,caller)
    return slot==0 ? nothing : (spec=spec,source=source,slot=slot)
end

# The source's slot among the generatrices, or 0 when the formula does not
# apply.
function _ruled_exact_slot(m::GeoModel,spec,source::Int,tag::Int,
                           gens::Vector{Int},caller::AbstractString)
    m.meshing.rules.exact_extrusion || return 0
    spec.type in (:translate,:rotate,:translate_rotate) || return 0
    _occ_surface_entity(m,tag) && return 0
    slot=findfirst(==(source),gens)
    slot===nothing && return 0
    _ruled_exact_corners_match(m,spec,source,slot,gens,caller) || return 0
    return slot
end

# The formula puts each corner of the generatrix loop where it is.
function _ruled_exact_corners_match(m::GeoModel,spec,source::Int,slot::Int,
                                    gens::Vector{Int},caller::AbstractString)
    corner(signed)=m.points[signed>0 ? m.curves[signed][1] : m.curves[-signed][2]]
    tolerance=1e-9*maximum(signed->maximum(abs,corner(signed)),gens)
    for (i,signed) in enumerate(gens)
        q=corner(signed)
        u,v=i==1 ? (0.0,0.0) : i==2 ? (1.0,0.0) : i==3 ? (1.0,1.0) : (0.0,1.0)
        p=_ruled_exact_extrusion_point(m,spec,source,slot,u,v,caller)
        max(abs(p[1]-q[1]),abs(p[2]-q[2]),abs(p[3]-q[3]))<=tolerance || return false
    end
    return true
end

# `point(u,v)` through the sweep, or `nothing` when the surface is not a
# rigid sweep: what `_ruled_surface_point` asks at every evaluation, so it
# allocates nothing.
function _ruled_exact_surface_point(m::GeoModel,tag::Int,gens::Vector{Int},
                                    u::Float64,v::Float64,caller::AbstractString)
    3<=length(gens)<=4 || return nothing
    spec=get(m.meshing.extrude_specs,(2,tag),nothing)
    spec===nothing && return nothing
    link=get(m.meshing.extrude_sources,(2,tag),nothing)
    (link===nothing || link[1]!=1) && return nothing
    # The three rigid sweep records, dispatched statically: a dynamic call
    # would box its arguments and result at every evaluation.
    T3=NTuple{3,Float64}
    spec isa NamedTuple{(:type,:T),Tuple{Symbol,T3}} &&
        return _ruled_exact_surface_point(m,spec,link[2],tag,gens,u,v,caller)
    spec isa NamedTuple{(:type,:rot,:axis,:origin,:angle),
                        Tuple{Symbol,_AffineTransform,T3,T3,Float64}} &&
        return _ruled_exact_surface_point(m,spec,link[2],tag,gens,u,v,caller)
    spec isa NamedTuple{(:type,:rot,:T,:axis,:origin,:angle,:spline_points),
                        Tuple{Symbol,_AffineTransform,T3,T3,T3,Float64,Int}} &&
        return _ruled_exact_surface_point(m,spec,link[2],tag,gens,u,v,caller)
    return _ruled_exact_surface_point(m,spec,link[2],tag,gens,u,v,caller)::
        Union{Nothing,NTuple{3,Float64}}
end

function _ruled_exact_surface_point(m::GeoModel,spec,source::Int,tag::Int,
                                    gens::Vector{Int},u::Float64,v::Float64,
                                    caller::AbstractString)
    slot=_ruled_exact_slot(m,spec,source,tag,gens,caller)
    slot==0 && return nothing
    return _ruled_exact_extrusion_point(m,spec,source,slot,u,v,caller)
end

function _ruled_exact_extrusion_point(m::GeoModel,spec,source::Int,slot::Int,
                                      u::Float64,v::Float64,
                                      caller::AbstractString)
    t,s=slot==1 ? (u,v) : slot==2 ? (v,1.0-u) : slot==3 ? (1.0-u,1.0-v) :
        (1.0-v,u)
    return _ruled_point3(_extrude_at(spec,_ruled_curve_point(m,source,t,caller),s,caller))
end

function _ruled_surface_point(m::GeoModel,tag::Int,u::Float64,v::Float64,
                              caller::AbstractString,old_ruled::Bool=false)
    geometry=_surface_on_geometry(m,tag)
    geometry===nothing || return geometry(u,v)
    gens=m.loops[first(m.surfaces[tag])]
    isempty(gens) && throw(ArgumentError(
        "$caller: no curves on boundary of ruled surface $tag"))
    corner(i)=begin
        signed=gens[i]
        endpoints=m.curves[abs(signed)]
        m.points[signed>0 ? endpoints[1] : endpoints[2]]
    end
    exact=_ruled_exact_surface_point(m,tag,gens,u,v,caller)
    exact===nothing || return exact
    return _ruled_blend_surface_point(m,tag,gens,u,v,caller,old_ruled)
end

# The transfinite blend of the generatrices: `_ruled_surface_point` for a
# surface that is not a rigid sweep.
function _ruled_blend_surface_point(m::GeoModel,tag::Int,gens::Vector{Int},
                                    u::Float64,v::Float64,
                                    caller::AbstractString,old_ruled::Bool)
    corner(i)=begin
        signed=gens[i]
        endpoints=m.curves[abs(signed)]
        m.points[signed>0 ? endpoints[1] : endpoints[2]]
    end
    center=_ruled_cached(()->_ruled_sphere_center(m,tag,gens,caller),:sphere,tag)
    if length(gens)>=4
        S=(corner(1),corner(2),corner(3),corner(4))
        return _ruled_point3(_ruled_qua_point(m,gens,S,u,v,center,caller))
    end
    S=(corner(1),corner(2),corner(3))
    point=if old_ruled
        _ruled_tri_blend_old(u,v,
            _ruled_curve_point(m,gens[1],u,caller),
            _ruled_curve_point(m,gens[2],v,caller),
            _ruled_curve_point(m,gens[3],1.0-u,caller),S)
    else
        _ruled_trib_blend(u,v,
            _ruled_curve_point(m,gens[1],u-v,caller),
            _ruled_curve_point(m,gens[1],u,caller),
            _ruled_curve_point(m,gens[2],v,caller),
            _ruled_curve_point(m,gens[2],1.0-u+v,caller),
            _ruled_curve_point(m,gens[3],1.0-u,caller),
            _ruled_curve_point(m,gens[3],1.0-v,caller),S)
    end
    center!==nothing && (point=_ruled_sphere_project(S[1],center,point))
    return _ruled_point3(point)
end

const _RU_SURF_FD_EPS=1.0e-8
# `inv_fd_eps` — upstream multiplies by the precomputed reciprocal
# (`1/1e-8` rounds to `1e8` exactly); `x/1e-8` differs by an ulp.
const _RU_SURF_INV_FD_EPS=1.0/1.0e-8

# `InterpolateSurface(der=1)` — forward difference at the lower boundary
# (`u-eps < 0`), backward difference elsewhere, hardcoded `fd_eps = 1e-8`.
function _ruled_surface_d1(m::GeoModel,tag::Int,u::Float64,v::Float64,
                           dir::Int,caller::AbstractString,
                           old_ruled::Bool=false)
    eps=_RU_SURF_FD_EPS
    if dir==1
        if u-eps<0.0
            a=_ruled_surface_point(m,tag,u,v,caller,old_ruled)
            b=_ruled_surface_point(m,tag,u+eps,v,caller,old_ruled)
        else
            a=_ruled_surface_point(m,tag,u-eps,v,caller,old_ruled)
            b=_ruled_surface_point(m,tag,u,v,caller,old_ruled)
        end
    else
        if v-eps<0.0
            a=_ruled_surface_point(m,tag,u,v,caller,old_ruled)
            b=_ruled_surface_point(m,tag,u,v+eps,caller,old_ruled)
        else
            a=_ruled_surface_point(m,tag,u,v-eps,caller,old_ruled)
            b=_ruled_surface_point(m,tag,u,v,caller,old_ruled)
        end
    end
    return ((b[1]-a[1])*_RU_SURF_INV_FD_EPS,
            (b[2]-a[2])*_RU_SURF_INV_FD_EPS,
            (b[3]-a[3])*_RU_SURF_INV_FD_EPS)
end

# `InterpolateSurface(der=2)` — a finite difference of the der=1 finite
# difference; the lower-boundary stencils mix a der=0 and a der=1 sample
# exactly as upstream (`dudv` differences the du-derivative along v).
function _ruled_surface_d2(m::GeoModel,tag::Int,u::Float64,v::Float64,
                           which::Int,caller::AbstractString,
                           old_ruled::Bool=false)
    eps=_RU_SURF_FD_EPS
    if which==1
        if u-eps<0.0
            a=_ruled_surface_d1(m,tag,u,v,1,caller,old_ruled)
            b=_ruled_surface_d1(m,tag,u+eps,v,1,caller,old_ruled)
        else
            a=_ruled_surface_d1(m,tag,u-eps,v,1,caller,old_ruled)
            b=_ruled_surface_d1(m,tag,u,v,1,caller,old_ruled)
        end
    elseif which==2
        if v-eps<0.0
            a=_ruled_surface_d1(m,tag,u,v,2,caller,old_ruled)
            b=_ruled_surface_d1(m,tag,u,v+eps,2,caller,old_ruled)
        else
            a=_ruled_surface_d1(m,tag,u,v-eps,2,caller,old_ruled)
            b=_ruled_surface_d1(m,tag,u,v,2,caller,old_ruled)
        end
    else
        if v-eps<0.0
            a=_ruled_surface_d1(m,tag,u,v,1,caller,old_ruled)
            b=_ruled_surface_d1(m,tag,u,v+eps,1,caller,old_ruled)
        else
            a=_ruled_surface_d1(m,tag,u,v-eps,1,caller,old_ruled)
            b=_ruled_surface_d1(m,tag,u,v,1,caller,old_ruled)
        end
    end
    return ((b[1]-a[1])*_RU_SURF_INV_FD_EPS,
            (b[2]-a[2])*_RU_SURF_INV_FD_EPS,
            (b[3]-a[3])*_RU_SURF_INV_FD_EPS)
end

# `gmshFace::normal` on `MSH_SURF_REGL`/`MSH_SURF_TRIC` — the `Vertex % Vertex`
# cross of the fd tangents normalized by `Vertex::norme` (plain ops, a zero
# cross stays zero).
function _ruled_surface_normal(m::GeoModel,tag::Int,u::Float64,v::Float64,
                               caller::AbstractString,old_ruled::Bool=false)
    vu=_ruled_surface_d1(m,tag,u,v,1,caller,old_ruled)
    vv=_ruled_surface_d1(m,tag,u,v,2,caller,old_ruled)
    n=(vu[2]*vv[3]-vu[3]*vv[2],
       -(vu[1]*vv[3]-vu[3]*vv[1]),
       vu[1]*vv[2]-vu[2]*vv[1])
    d=sqrt(n[1]*n[1]+n[2]*n[2]+n[3]*n[3])
    d==0.0 && return n
    return (n[1]/d,n[2]/d,n[3]/d)
end

# Principal curvatures of a built-in patch at (u,v), from central differences
# of its point function `surface`: (defined, |κ₁|≥|κ₂|, their directions).
# Gmsh 4.15.2 differentiates its 1e-8 one-sided differences once more, which
# leaves rounding noise (0.06 to 4.7 on a unit sphere's octant); the step here
# keeps seven digits. The stencil stays inside the patch, whose generatrices
# need not continue past their ends: the unit square, or its triangle v<=u. A
# geometry (`_OpenDomain`) has no end.
const _RU_CURVATURE_STEP=1.0e-3
function _ruled_principal_curvatures(surface::F,u::Float64,v::Float64,
                                     triangle::Union{Bool,_OpenDomain}) where {F}
    h=_RU_CURVATURE_STEP
    if triangle isa Bool
        u=clamp(u,h,1.0-h);v=clamp(v,h,1.0-h)
    end
    if triangle===true && u-v<2h
        middle=clamp(0.5*(u+v),2h,1.0-2h)
        u=middle+h;v=middle-h
    end
    p00=surface(u,v)
    pu=surface(u+h,v);mu=surface(u-h,v);pv=surface(u,v+h);mv=surface(u,v-h)
    pp=surface(u+h,v+h);pm=surface(u+h,v-h);mp=surface(u-h,v+h);mm=surface(u-h,v-h)
    du=ntuple(i->(pu[i]-mu[i])/(2h),3);dv=ntuple(i->(pv[i]-mv[i])/(2h),3)
    duu=ntuple(i->((pu[i]-p00[i])-(p00[i]-mu[i]))/(h*h),3)
    dvv=ntuple(i->((pv[i]-p00[i])-(p00[i]-mv[i]))/(h*h),3)
    duv=ntuple(i->((pp[i]-pm[i])-(mp[i]-mm[i]))/(4h*h),3)
    zero3=(0.0,0.0,0.0)
    normal=_b3cross(du,dv);area=hypot(normal...)
    E=_b3dot(du,du);G=_b3dot(dv,dv);M=_b3dot(du,dv)
    # No tangent plane: the collapsed side of a cone or a degenerate patch.
    area>1e-9*(E+G) || return false,0.0,0.0,zero3,zero3
    L=_b3dot(normal,duu)/area;N=_b3dot(normal,dvv)/area;K=_b3dot(normal,duv)/area
    determinant=area*area
    # The shape operator in an orthonormal tangent basis (du/√E, its normal).
    a=sqrt(E);b=M/a;c=area/a
    s11=L/E;s12=(K-b*L/a)/(a*c);s22=(N-2b*K/a+b*b*L/E)/(c*c)
    mean=0.5*(s11+s22);radius=hypot(0.5*(s11-s22),s12)
    first=mean>=0.0 ? mean+radius : mean-radius
    second=mean>=0.0 ? mean-radius : mean+radius
    e1=ntuple(i->du[i]/a,3)
    e2=ntuple(i->(dv[i]-b*e1[i])/c,3)
    # The better conditioned row of S - first I gives the direction.
    x,y=abs(first-s22)>=abs(first-s11) ? (first-s22,s12) : (s12,first-s11)
    length2=hypot(x,y)
    x,y=length2>0.0 ? (x/length2,y/length2) : (1.0,0.0)
    return isfinite(first) && isfinite(second),abs(first),abs(second),
        ntuple(i->x*e1[i]+y*e2[i],3),ntuple(i->-y*e1[i]+x*e2[i],3)
end

# Whether a built-in patch is evaluated over the triangle v<=u: three
# generatrices blended by `TransfiniteTriB`. A swept triangle covers the
# square.
function _ruled_triangle_domain(m::GeoModel,tag::Int,caller::AbstractString)
    _surface_on_geometry(m,tag)===nothing || return _OpenDomain()
    gens=m.loops[first(m.surfaces[tag])]
    return length(gens)==3 && _ruled_exact_extrusion(m,tag,gens,caller)===nothing
end

# `invert_singular_matrix3x3` — the SVD pseudo-inverse `V·W⁻¹·Uᵀ` with the
# 1e-16 singular-value cutoff.
# Independent two-sided Jacobi factorization for a square 3x3 matrix. A square
# matrix needs no rectangular QR reduction. Track both orthogonal factors and
# divide each left singular vector before the final ordered scalar product.
# The buffers of one inversion; a Newton loop reuses them for every step.
struct _RuledInverseWork
    mat::Matrix{Float64}
    work::Matrix{Float64}
    left::Matrix{Float64}
    right::Matrix{Float64}
    divided::Matrix{Float64}
    inverse::Matrix{Float64}
    values::Vector{Float64}
    order::Vector{Int}
end
_RuledInverseWork()=_RuledInverseWork((zeros(3,3) for _ in 1:6)...,zeros(3),zeros(Int,3))

function _invert_singular3x3(mat::Matrix{Float64})
    ws=_RuledInverseWork()
    copyto!(ws.mat,mat)
    return copy(_invert_singular3x3!(ws))
end

# In place on `ws.mat`; returns `ws.inverse`, valid until the next call.
function _invert_singular3x3!(ws::_RuledInverseWork)
    mat=ws.mat
    size(mat)==(3,3) && all(isfinite,mat) || throw(ArgumentError("ruled inverse requires a finite 3x3 matrix"))
    inverse=ws.inverse
    scale=maximum(abs,mat);scale==0.0 && return fill!(inverse,0.0)
    work=ws.work;left=ws.left;right=ws.right
    for j in 1:3,i in 1:3
        work[i,j]=mat[i,j]/scale
        left[i,j]=right[i,j]=i==j ? 1.0 : 0.0
    end
    maximum_diagonal=maximum(abs(work[i,i]) for i in 1:3)
    converged=false
    for sweep in 1:100
        changed=false
        for (first,second) in ((2,1),(3,1),(3,2))
            threshold=max(floatmin(Float64),2.0*eps(Float64)*maximum_diagonal)
            max(abs(work[first,second]),abs(work[second,first]))>threshold || continue
            changed=true
            a=work[first,first];b=work[first,second]
            c=work[second,first];d=work[second,second]
            skew=c-b
            if abs(skew)<floatmin(Float64)
                polar_cosine=1.0;polar_sine=0.0
            else
                ratio=(a+d)/skew
                denominator=sqrt(1.0+ratio*ratio)
                polar_cosine=ratio/denominator;polar_sine=1.0/denominator
            end
            left_diagonal=polar_cosine*a+polar_sine*c
            right_diagonal=-polar_sine*b+polar_cosine*d
            symmetric=polar_cosine*b+polar_sine*d
            if abs(symmetric)<floatmin(Float64)
                cosine=1.0;sine=0.0
            else
                difference=(left_diagonal-right_diagonal)/(2.0*abs(symmetric))
                magnitude=1.0/(abs(difference)+sqrt(1.0+difference*difference))
                tangent=difference>0.0 ? magnitude : -magnitude
                cosine=1.0/sqrt(1.0+tangent*tangent)
                sine=-copysign(1.0,symmetric)*tangent*cosine
            end
            left_cosine=polar_cosine*cosine+polar_sine*sine
            left_sine=polar_sine*cosine-polar_cosine*sine
            for column in 1:3
                x=work[first,column];y=work[second,column]
                work[first,column]=left_cosine*x+left_sine*y
                work[second,column]=-left_sine*x+left_cosine*y
            end
            for row in 1:3
                x=work[row,first];y=work[row,second]
                work[row,first]=cosine*x-sine*y
                work[row,second]=sine*x+cosine*y
                x=right[row,first];y=right[row,second]
                right[row,first]=cosine*x-sine*y
                right[row,second]=sine*x+cosine*y
                x=left[row,first];y=left[row,second]
                left[row,first]=left_cosine*x+left_sine*y
                left[row,second]=-left_sine*x+left_cosine*y
            end
            maximum_diagonal=max(maximum_diagonal,abs(work[first,first]),abs(work[second,second]))
        end
        if !changed;converged=true;break;end
    end
    converged || throw(ArgumentError("ruled square Jacobi iteration did not converge"))
    values=ws.values;order=ws.order
    for i in 1:3
        values[i]=abs(work[i,i])*scale
        order[i]=i
    end
    for col in 1:3
        if work[col,col]<0.0
            for row in 1:3;left[row,col]=-left[row,col];end
        end
    end
    # A stable descending sort of the three singular values (the merge sort
    # of `sortperm(...; rev=true)`: ties keep their column order).
    for i in 2:3
        j=i
        while j>1 && values[order[j-1]]<values[order[j]]
            order[j-1],order[j]=order[j],order[j-1]
            j-=1
        end
    end
    divided=fill!(ws.divided,0.0)
    for i in 1:3,j in 1:3
        value=values[order[i]]
        abs(value)>1.e-16 && (divided[i,j]+=left[j,order[i]]/value)
    end
    fill!(inverse,0.0)
    for i in 1:3,j in 1:3,k in 1:3
        inverse[i,j]+=right[i,order[k]]*divided[k,j]
    end
    return inverse
end

# `GFace::XYZtoUV` — damped Newton (SVD pseudo-inverse step) restarted over a
# fixed 9×9 initial-guess grid. `on_surface=false` selects the loose
# off-surface variant the transfinite mesher calls (`XYZtoUV(..., 1.0, false)`:
# `Precision = 1e-3`, `MaxIter = 10`, no XYZ convergence test, and an
# unconverged pass returns the last iterate instead of recursing). The
# on-surface variant recurses at `relax *= 0.75` until `relax < 1e-3`.
# `warn`/`info` receive the upstream `Msg::Warning`/`Msg::Info` texts
# ("Converged at iter. ...", "Point ...: Relaxation factor = ...",
# "Inverse surface mapping could not converge") — unreachable when
# `on_surface=false`.
function _ruled_xyz_to_uv(m::GeoModel,tag::Int,target::NTuple{3,Float64},
                          relax::Float64,lc::Float64,test_xyz::Bool,warn,info,
                          caller::AbstractString,old_ruled::Bool=false;
                          on_surface::Bool=true)
    return _ruled_inverter(m,tag,caller,old_ruled)(target,relax,lc,test_xyz,
                                                   warn,info;on_surface)
end

# `_ruled_xyz_to_uv` with the surface resolved once: a function of
# `(target, relax, lc, test_xyz, warn, info; on_surface)` for any number of
# inversions on an unchanged model.
function _ruled_inverter(m::GeoModel,tag::Int,caller::AbstractString,
                         old_ruled::Bool=false)
    geometry=_surface_on_geometry(m,tag)
    if geometry!==nothing
        low,high=_geometry_parameter_bounds(m,tag,caller)
        return (target,relax,lc,test_xyz,warn,info;on_surface::Bool=true)->_geometry_parameters(
            geometry,target,low,high,relax,lc,test_xyz,warn,info,tag;on_surface)
    end
    gens=m.loops[first(m.surfaces[tag])]
    exact=_ruled_exact_extrusion(m,tag,gens,caller)
    ws=_RuledInverseWork()
    if exact!==nothing
        # The swept surface's point is the source curve's point moved by the
        # sweep: resolve both once, so the Newton loop specializes on them
        # instead of looking them up at every evaluation.
        curve=_ruled_curve_evaluator(m,exact.source,caller)
        spec=exact.spec;slot=exact.slot
        surface=(u,v)->begin
            t,s=slot==1 ? (u,v) : slot==2 ? (v,1.0-u) :
                slot==3 ? (1.0-u,1.0-v) : (1.0-v,u)
            _extrude_at(spec,curve(t),s,caller)
        end
        return (target,relax,lc,test_xyz,warn,info;on_surface::Bool=true)->
            _ruled_newton(surface,ws,tag,target,relax,lc,test_xyz,warn,info,
                          on_surface)
    end
    # One inversion evaluates the surface thousands of times on an unchanged
    # model: keep each generatrix's geometry adapter and the sphere-patch
    # test while the inverter lives (same objects, same results).
    blend=(u,v)->_ruled_surface_point(m,tag,u,v,caller,old_ruled)
    cache=Dict{Tuple{Symbol,Int},Any}()
    return (target,relax,lc,test_xyz,warn,info;on_surface::Bool=true)->begin
        haskey(task_local_storage(),:_ruled_eval_cache) &&
            return _ruled_newton(blend,ws,tag,target,relax,lc,test_xyz,warn,
                                 info,on_surface)
        task_local_storage(:_ruled_eval_cache,cache) do
            _ruled_newton(blend,ws,tag,target,relax,lc,test_xyz,warn,info,
                          on_surface)
        end
    end
end

# The `_ruled_curve_point`/`_ruled_surface_point` lookups served by that
# scope; outside it they rebuild on every call.
function _ruled_cached(builder,kind::Symbol,tag::Int)
    cache=get(task_local_storage(),:_ruled_eval_cache,nothing)
    cache===nothing && return builder()
    return get!(builder,cache::Dict{Tuple{Symbol,Int},Any},(kind,tag))
end

# `f()` with one such scope; the model must stay as it is.
_with_ruled_cache(f)=haskey(task_local_storage(),:_ruled_eval_cache) ? f() :
    task_local_storage(f,:_ruled_eval_cache,Dict{Tuple{Symbol,Int},Any}())

# `_ruled_surface_point` with the surface resolved once, for any number of
# evaluations on an unchanged model: the same values.
#
# Asked point by point, a swept surface looks up its sweep record, finds its
# source among the generatrices and puts the four corners through the sweep
# to see that the formula still applies (four more curve evaluations), and
# each curve evaluation rebuilds the arc's frame. A mesher asks thousands of
# points of one surface; on Gmsh's examples/simple_geo/indheat.geo (a coil
# of 23 screw extrusions) that was 87% of generate(2).
function _ruled_surface_evaluator(m::GeoModel,tag::Int,caller::AbstractString,
                                  old_ruled::Bool=false)
    geometry=_surface_on_geometry(m,tag)
    geometry===nothing || return geometry
    gens=m.loops[first(m.surfaces[tag])]
    isempty(gens) && throw(ArgumentError(
        "$caller: no curves on boundary of ruled surface $tag"))
    exact=_ruled_exact_extrusion(m,tag,gens,caller)
    exact===nothing && return _ruled_blend_evaluator(m,tag,gens,caller,old_ruled)
    return _ruled_swept_evaluator(_ruled_curve_evaluator(m,exact.source,caller),
                                  exact.spec,exact.slot,String(caller))
end

# `_ruled_blend_surface_point` with the corners, the sphere-patch test and
# each generatrix's geometry resolved once: the same values. Point by point,
# a sphere octant (Gmsh's t5) re-reads six curve records per evaluation.
function _ruled_blend_evaluator(m::GeoModel,tag::Int,gens::Vector{Int},
                                caller::AbstractString,old_ruled::Bool)
    (old_ruled || !(3<=length(gens)<=4)) && return (u::Float64,v::Float64)->
        _ruled_blend_surface_point(m,tag,gens,u,v,caller,old_ruled)
    corner(i)=begin
        signed=gens[i]
        endpoints=m.curves[abs(signed)]
        m.points[signed>0 ? endpoints[1] : endpoints[2]]
    end
    center=_ruled_cached(()->_ruled_sphere_center(m,tag,gens,caller),:sphere,tag)
    curve(i)=_ruled_curve_evaluator(m,gens[i],caller)
    length(gens)==4 && return _ruled_qua_evaluator(curve(1),curve(2),curve(3),curve(4),
        (corner(1),corner(2),corner(3),corner(4)),center)
    return _ruled_trib_evaluator(curve(1),curve(2),curve(3),
        (corner(1),corner(2),corner(3)),center)
end

function _ruled_trib_evaluator(c1::A,c2::B,c3::C,S,center) where {A,B,C}
    return (u::Float64,v::Float64)->begin
        point=_ruled_trib_blend(u,v,
            _ruled_point3(c1(u-v)),_ruled_point3(c1(u)),
            _ruled_point3(c2(v)),_ruled_point3(c2(1.0-u+v)),
            _ruled_point3(c3(1.0-u)),_ruled_point3(c3(1.0-v)),S)
        center!==nothing && (point=_ruled_sphere_project(S[1],center,point))
        _ruled_point3(point)
    end
end

function _ruled_qua_evaluator(c1::A,c2::B,c3::C,c4::D,S,center) where {A,B,C,D}
    return (u::Float64,v::Float64)->begin
        point=_ruled_qua_blend(u,v,_ruled_point3(c1(u)),_ruled_point3(c2(v)),
            _ruled_point3(c3(1.0-u)),_ruled_point3(c4(1.0-v)),S)
        center===nothing || (point=_ruled_sphere_project(S[1],center,point))
        _ruled_point3(point)
    end
end

# Past the lookups, specialized on the curve and the sweep record.
function _ruled_swept_evaluator(curve::C,spec::S,slot::Int,caller::String) where {C,S}
    return (u::Float64,v::Float64)->begin
        t,s=slot==1 ? (u,v) : slot==2 ? (v,1.0-u) : slot==3 ? (1.0-u,1.0-v) :
            (1.0-v,u)
        _ruled_point3(_extrude_at(spec,curve(t),s,caller))
    end
end

# `_ruled_curve_point` for one signed generatrix with its type and geometry
# looked up once.
function _ruled_curve_evaluator(m::GeoModel,signed::Int,caller::AbstractString)
    tag=abs(signed)
    kind=_curve_type(m,tag)
    if kind===:line
        endpoints=m.curves[tag]
        first=m.points[endpoints[1]];last=m.points[endpoints[2]]
        return t->begin
            parameter=signed>0 ? t : 1.0-t
            (first[1]+parameter*(last[1]-first[1]),
             first[2]+parameter*(last[2]-first[2]),
             first[3]+parameter*(last[3]-first[3]))
        end
    elseif kind!==:boundary_layer
        adapter=_model_high_order_curve_geometry(m,tag,caller)
        if adapter!==nothing && adapter.kind in (:arc,:spline)
            return t->_model_high_order_curve_point(adapter,
                                                    signed>0 ? t : 1.0-t,caller)
        end
    end
    return t->_ruled_curve_point(m,signed,t,caller)
end

# `InterpolateSurface(der=1)` on a point function `surface(u,v)`, given the
# value `here` at `(u,v)`: the one-sided difference `_ruled_surface_d1` takes.
@inline function _ruled_fd_d1(surface,here,u::Float64,v::Float64,dir::Int)
    eps=_RU_SURF_FD_EPS
    if dir==1
        a,b=u-eps<0.0 ? (here,surface(u+eps,v)) : (surface(u-eps,v),here)
    else
        a,b=v-eps<0.0 ? (here,surface(u,v+eps)) : (surface(u,v-eps),here)
    end
    return ((b[1]-a[1])*_RU_SURF_INV_FD_EPS,
            (b[2]-a[2])*_RU_SURF_INV_FD_EPS,
            (b[3]-a[3])*_RU_SURF_INV_FD_EPS)
end

function _ruled_newton(surface::F,ws::_RuledInverseWork,tag::Int,
                       target::NTuple{3,Float64},relax::Float64,lc::Float64,
                       test_xyz::Bool,warn,info,on_surface::Bool) where {F}
    guesses=(0.5,0.6,0.4,0.7,0.3,0.8,0.2,1.0,0.0)
    umin=vmin=0.0;umax=vmax=1.0
    tol=(on_surface ? 1e-8 : 1e-3)*((umax-umin)^2+(vmax-vmin)^2)
    max_iter=on_surface ? 25 : 10
    U=V=Unew=Vnew=0.0
    mat=ws.mat
    for (i,initu) in pairs(guesses), (j,initv) in pairs(guesses)
        U=umin+initu*(umax-umin);V=vmin+initv*(vmax-vmin)
        err=1.0;iter=1
        point=surface(U,V)
        err2=sqrt((target[1]-point[1])^2+(target[2]-point[2])^2+
                  (target[3]-point[3])^2)
        err2<1e-8*lc && return (U,V)
        while err>tol && iter<max_iter
            # The point at (U,V) is the one the previous step ended on, or
            # the guess just evaluated: the surface is a pure function.
            du=_ruled_fd_d1(surface,point,U,V,1)
            dv=_ruled_fd_d1(surface,point,U,V,2)
            for axis in 1:3
                mat[1,axis]=du[axis];mat[2,axis]=dv[axis];mat[3,axis]=0.0
            end
            jac=_invert_singular3x3!(ws)
            rx=target[1]-point[1];ry=target[2]-point[2];rz=target[3]-point[3]
            Unew=U+relax*(jac[1,1]*rx+jac[2,1]*ry+jac[3,1]*rz)
            Vnew=V+relax*(jac[1,2]*rx+jac[2,2]*ry+jac[3,2]*rz)
            ((Unew>umax+tol || Unew<umin-tol) &&
             (Vnew>vmax+tol || Vnew<vmin-tol)) && break
            err=(Unew-U)^2+(Vnew-V)^2
            err2=sqrt((target[1]-point[1])^2+(target[2]-point[2])^2+
                      (target[3]-point[3])^2)
            iter+=1;U=Unew;V=Vnew
            point=surface(U,V)
        end
        if iter<max_iter && err<=tol &&
            umin<=Unew<=umax && vmin<=Vnew<=vmax
            on_surface || return (Unew,Vnew)
            if err2>1e-4*lc && test_xyz
                continue
            end
            err2>1e-4*lc && warn(
                "Converged at iter. $(iter) for initial guess " *
                "($(i-1),$(j-1)) with uv error = $(@sprintf("%g",err)), " *
                "but xyz error = $(@sprintf("%g",err2)) in point " *
                "($(@sprintf("%e",target[1])), $(@sprintf("%e",target[2])), " *
                "$(@sprintf("%e",target[3]))) on surface $tag")
            return (Unew,Vnew)
        end
    end
    on_surface || return (U,V)
    if relax<1e-3
        warn("Inverse surface mapping could not converge")
        return (U,V)
    end
    info(@sprintf("Point %g %g %g: Relaxation factor = %g",
                  target[1],target[2],target[3],0.75*relax))
    return _ruled_newton(surface,ws,tag,target,0.75*relax,lc,test_xyz,warn,
                         info,on_surface)
end

# `gmshVertex::reparamOnFace` — the generatrix-corner map for ruled surfaces;
# non-corner vertices project through `XYZtoUV` (`GVertex::reparamOnFace` →
# `parFromPoint`), announced by `Msg::Info`.
function _ruled_vertex_parameters(m::GeoModel,tag::Int,point_tag::Int,
                                  lc::Float64,test_xyz::Bool,warn,info,
                                  caller::AbstractString,old_ruled::Bool)
    geometry=_surface_on_geometry(m,tag)
    if geometry!==nothing
        # `gmshVertex::reparamOnFace`: the only Point of a closed curve is where the
        # curve starts, which a closed B-spline does beside its first control point.
        incident=[curve for (curve,ends) in m.curves if point_tag in ends]
        if length(incident)==1 && allequal(m.curves[only(incident)])
            return _ruled_curve_parameters(m,tag,only(incident),0.0,lc,test_xyz,warn,info,caller,old_ruled)
        end
        kernel=m.meshing.native_geo_kernel
        place=get(kernel.point_geometry,get(kernel.point_aliases,point_tag,point_tag),nothing)
        place!==nothing && place.geometry==geometry && return place.uv
    end
    gens=m.loops[first(m.surfaces[tag])]
    geometry===nothing || (gens=Int[])
    touches(i)=begin
        endpoints=m.curves[abs(gens[i])]
        point_tag==endpoints[1] || point_tag==endpoints[2]
    end
    if length(gens)>=4
        if touches(1)&&touches(4)
            return (0.0,0.0)
        elseif touches(1)&&touches(2)
            return (1.0,0.0)
        elseif touches(2)&&touches(3)
            return (1.0,1.0)
        elseif touches(3)&&touches(4)
            return (0.0,1.0)
        end
    elseif geometry===nothing
        if touches(1)&&touches(3)
            return (0.0,0.0)
        elseif touches(1)&&touches(2)
            return (1.0,0.0)
        elseif touches(2)&&touches(3)
            return (1.0,1.0)
        end
    end
    coordinate=get(m.points,point_tag,nothing)
    if coordinate===nothing
        record=get(m.discrete,(0,point_tag),nothing)
        record===nothing && throw(ArgumentError("$caller: unknown Point[$point_tag]"))
        coordinate=_discrete_place(record)
    end
    info("Reparameterizing point $point_tag on face $tag")
    return _ruled_xyz_to_uv(m,tag,coordinate,1.0,lc,test_xyz,
                            warn,info,caller,old_ruled)
end

# `gmshEdge::reparamOnFace` — boundary generatrices map directly onto the
# patch edges (`ubeg=uend=[0,1]` for built-in curves); curves off the
# boundary project their evaluated point through `XYZtoUV`
# (`GEdge::reparamOnFace` → `parFromPoint(point(epar))`).
function _ruled_curve_parameters(m::GeoModel,tag::Int,curve_tag::Int,
                                 parameter::Float64,lc::Float64,
                                 test_xyz::Bool,warn,info,
                                 caller::AbstractString,old_ruled::Bool)
    geometry=_surface_on_geometry(m,tag)
    if geometry!==nothing && haskey(m.curves,curve_tag) && _curve_type(m,curve_tag)===:on_geometry &&
            m.curve_geometry[curve_tag].geometry==geometry
        return _geometry_curve_uv(m,curve_tag,parameter,caller)
    end
    gens=m.loops[first(m.surfaces[tag])]
    if geometry!==nothing
        # an embedded curve that is not on the geometry itself: projected below
    elseif length(gens)>=4
        if gens[1]==curve_tag
            return (parameter,0.0)
        elseif gens[1]==-curve_tag
            return (1.0-parameter,0.0)
        elseif gens[2]==curve_tag
            return (1.0,parameter)
        elseif gens[2]==-curve_tag
            return (1.0,1.0-parameter)
        elseif gens[3]==curve_tag
            return (1.0-parameter,1.0)
        elseif gens[3]==-curve_tag
            return (parameter,1.0)
        elseif gens[4]==curve_tag
            return (0.0,1.0-parameter)
        elseif gens[4]==-curve_tag
            return (0.0,parameter)
        end
    else
        if gens[1]==curve_tag
            return (parameter,0.0)
        elseif gens[1]==-curve_tag
            return (1.0-parameter,0.0)
        elseif gens[2]==curve_tag
            return (1.0,parameter)
        elseif gens[2]==-curve_tag
            return (1.0,1.0-parameter)
        elseif abs(gens[3])==curve_tag
            u=gens[3]>0 ? 1.0-parameter : parameter
            # `gmshEdge::reparamOnFace`: `V = hack ? 1 : U`, where `hack` is
            # `Geometry.ExactExtrusion` on a surface swept from a curve — the
            # surface `_ruled_surface_point` lifts through the extrusion
            # formula over the whole unit square, whose u=0 side is the
            # collapsed one (a cone's apex). OldRuledSurface always takes V=1.
            hack=old_ruled || _ruled_exact_extrusion(m,tag,gens,caller)!==nothing
            return (u,hack ? 1.0 : u)
        end
    end
    coordinate=_model_curve_point(m,curve_tag,parameter,caller)
    info("Reparameterizing curve $curve_tag on surface $tag")
    return _ruled_xyz_to_uv(m,tag,coordinate,1.0,lc,test_xyz,warn,
                            info,caller,old_ruled)
end

# `_model_curve_point` for one built-in curve with its geometry read once, for
# any number of evaluations on an unchanged model: the same values.
#
# Asked point by point, a spline collects its control points into a new list
# and an arc rebuilds its frame at every evaluation. The 1-D mesher asks
# hundreds of points of each curve (the length pre-pass alone takes 129
# samples, each a difference of two points): on the helices of Gmsh's
# examples/simple_geo/indheat.geo, splines of up to 23 control points, the
# list was 30% of generate(1).
function _model_curve_point_evaluator(m::GeoModel,tag::Int,
                                      caller::AbstractString)
    generic=(u::Float64)->_model_curve_point(m,tag,u,caller)
    # In `_model_curve_point`'s own order: whatever is not a built-in spline
    # or arc keeps the general path.
    haskey(m.discrete,(1,tag)) && return generic
    kind=_curve_type(m,tag)
    kind===:boundary_layer && return generic
    _occ_geometry_checked(m,tag,caller)===nothing || return generic
    kind==:line && return generic
    kind in _SPLINE_CURVE_TYPES && return _model_curve_point_resolved(
        _spline_point,_spline_geometry(m,tag,caller))
    return _model_curve_point_resolved(_arc_point,_arc_geometry(m,tag,caller))
end

# Past the lookups, specialized on the geometry record.
_model_curve_point_resolved(point::P,geometry::G) where {P,G}=
    (u::Float64)->point(geometry,u)

# Single-parameter curve evaluation shared by `model_value` and
# `model_reparametrize_on_surface`: OCC records evaluate on their own
# parameter range (`:circle`/`:degenerate`/`:line`), built-in lines on the
# chord ratio, arcs on the `InterpolateCurve` sweep.
function _model_curve_point(
    m::GeoModel,
    tag::Int,
    parameter::Float64,
    caller::AbstractString,
    index::Int=1
)
    haskey(m.discrete,(1,tag)) && return _discrete_curve_point(
        _model_discrete_curve_table(m,tag,caller).frames,parameter,caller)
    _curve_type(m,tag)===:boundary_layer &&
        # Upstream's `GEdge::point` is empty for a `BoundaryLayerCurve` —
        # the copy has no CAD; evaluate the extrude spec (the displaced
        # top row, or the coincident generatrix before resolution), the
        # same producer `_dim1` uses at line ~297.
        return _model_curve_part_point(m,tag,parameter,caller)
    occ=_occ_geometry_checked(m,tag,caller)
    if occ!==nothing && occ.occ===:surface_iso
        return _model_surface_iso_point(occ,parameter)
    elseif occ!==nothing && occ.occ===:copied_curve
        return first(_model_occ_curve_d2(occ.curve,parameter))
    elseif occ!==nothing && occ.occ===:circle
        return _occ_circle_point(occ,parameter)
    elseif occ!==nothing && occ.occ===:ellipse
        return _occ_ellipse_point(occ,parameter)
    elseif occ!==nothing && occ.occ===:degenerate
        # `_trimmed->point(_curve2d->Value(par))` — the pcurve-backed pole
        # eval, not the collapsed vertex.
        return _occ_degenerate_point(occ,tag,parameter)
    elseif occ!==nothing && occ.occ===:line
        return _occ_line_point(occ,parameter)
    elseif _curve_type(m,tag)==:line
        fast=_model_line_point_fast(m,tag,parameter)
        fast===nothing || return fast
        line=_model_line_geometry(m,tag,caller)
        return _model_line_point(line,parameter,caller,index)
    elseif _curve_type(m,tag) in _SPLINE_CURVE_TYPES
        return _spline_point(_spline_geometry(m,tag,caller),parameter)
    end
    return _arc_point(_arc_geometry(m,tag,caller),parameter)
end

"""
    model_value(model, dim, tag, parametric_coordinates) -> Vector{Float64}

Evaluate an explicit Point, Line, arc, spline-family curve, or Plane
parametrization. Curve parameters use `[0,1]` — an explicit `Nurbs` uses its
stored knot interval `[ubeg,uend]` instead; Plane parameters use the
deterministic native orthonormal frame returned by
[`model_parametrization_bounds`](@ref). `Circle`/`Ellipse` arcs evaluate with
Gmsh's angle parametrization; `Spline`/`BSpline`/`Bezier`/`Nurbs` evaluate
with Gmsh's `InterpolateCurve` ports.
"""
function model_value(m::GeoModel,dim,tag,parametric_coordinates;
                     old_ruled_surface::Bool=false)::Vector{Float64}
    caller="model_value"
    dimension,entity_tag=_model_evaluation_entity(
        m,dim,tag,(0,1,2),caller)
    # Compile the selected dimension's evaluator only when it is consumed.
    # A Point query must not infer every Curve and Surface CAD kernel.
    return Base.inferencebarrier(_model_value_evaluated)(m,Val(dimension),
        entity_tag,parametric_coordinates,old_ruled_surface,caller)
end

function _model_value_evaluated(m,::Val{dimension},entity_tag,
        parametric_coordinates,old_ruled_surface,caller) where {dimension}
    if dimension==0
        if haskey(m.discrete,(0,entity_tag))
            values=_model_evaluation_values(
                parametric_coordinates,1,caller,"parametric coordinates")
            isempty(values) || throw(ArgumentError(
                "$caller: Point parametric coordinates must be empty"))
            return collect(_discrete_place(m.discrete[(0,entity_tag)]))
        end
        values=_model_evaluation_values(
            parametric_coordinates,1,caller,"parametric coordinates")
        isempty(values) || throw(ArgumentError(
            "$caller: Point parametric coordinates must be empty"))
        return collect(m.points[entity_tag])
    end
    if haskey(m.discrete,(dimension,entity_tag))
        values=_model_evaluation_values(
            parametric_coordinates,dimension,caller,"parametric coordinates")
        param=dimension==2 ? _discrete_face_param(m,entity_tag) : nothing
        param===nothing || return _discrete_face_values(param,values,
            (u,v)->_discrete_face_point(param,u,v)[1])
        _,frames=_discrete_eval_setup(m,dimension,entity_tag,caller)
        output=Float64[]
        sizehint!(output,3*(length(values)÷dimension))
        if dimension==1
            for parameter in values
                _model_append_point!(output,
                    _discrete_curve_point(frames,parameter,caller))
            end
        else
            for index in 1:2:length(values)
                weights,points=_discrete_surface_locate(
                    frames,values[index],values[index+1],caller)
                _model_append_point!(output,ntuple(axis->sum(
                    k->weights[k]*points[k][axis],1:3),3))
            end
        end
        return output
    end
    stride=dimension
    values=_model_evaluation_values(
        parametric_coordinates,stride,caller,"parametric coordinates")
    output=Float64[]
    sizehint!(output,3*(length(values)÷stride))
    if dimension==1
        for (index,parameter) in pairs(values)
            _model_append_point!(output,_model_curve_point(
                m,entity_tag,parameter,caller,index))
        end
    else
        surface_geometry=get(m.surface_geometry,entity_tag,nothing)
        if surface_geometry!==nothing && hasproperty(surface_geometry,:occ)
            for index in 1:2:length(values)
                _model_append_point!(output,_occ_surface_point(
                    surface_geometry,values[index],values[index+1]))
            end
            return output
        end
        if _surface_type(m,entity_tag) in (:ruled,:tric)
            for index in 1:2:length(values)
                _model_append_point!(output,_ruled_surface_point(
                    m,entity_tag,values[index],values[index+1],caller,
                    old_ruled_surface))
            end
            return output
        end
        plane=_model_plane_frame(m,entity_tag,caller)
        for index in 1:2:length(values)
            _model_append_point!(output,_model_plane_point(
                plane,values[index],values[index+1],caller,(index+1)÷2))
        end
    end
    return output
end

"""
Evaluate first derivatives for an explicit Line, arc, or Plane. Arc derivatives
are analytic; Gmsh's `getDerivative` uses a finite difference of the same
evaluation, so values agree within that error.
"""
function model_derivative(m::GeoModel,dim,tag,parametric_coordinates;
                          old_ruled_surface::Bool=false)
    caller="model_derivative"
    dimension,entity_tag=_model_evaluation_entity(
        m,dim,tag,(1,2),caller)
    values=_model_evaluation_values(
        parametric_coordinates,dimension,caller,"parametric coordinates")
    output=Float64[]
    if haskey(m.discrete,(dimension,entity_tag))
        param=dimension==2 ? _discrete_face_param(m,entity_tag) : nothing
        param===nothing || return _discrete_face_values(param,values,
            (u,v)->_discrete_face_first_derivatives(param,u,v))
        _,frames=_discrete_eval_setup(m,dimension,entity_tag,caller)
        if dimension==1
            for parameter in values
                derivative=_discrete_curve_derivative(
                    frames,parameter,caller)
                append!(output,derivative)
            end
        else
            for index in 1:2:length(values)
                du,dv=_discrete_surface_derivative(
                    frames,values[index],values[index+1],caller)
                append!(output,du);append!(output,dv)
            end
        end
        return output
    end
    if dimension==1
        occ=_occ_geometry_checked(m,entity_tag,caller)
        if occ!==nothing && occ.occ===:surface_iso
            for parameter in values
                append!(output,_model_surface_iso_d1(occ,parameter))
            end
        elseif occ!==nothing && occ.occ===:copied_curve
            for parameter in values
                append!(output,_model_occ_curve_d2(occ.curve,parameter)[2])
            end
        elseif occ!==nothing && occ.occ===:circle
            sizehint!(output,3length(values))
            for parameter in values
                append!(output,_occ_circle_derivative(occ,parameter))
            end
        elseif occ!==nothing && occ.occ===:ellipse
            sizehint!(output,3length(values))
            for parameter in values
                append!(output,_occ_ellipse_derivative(occ,parameter))
            end
        elseif occ!==nothing && occ.occ===:degenerate
            sizehint!(output,3length(values))
            for parameter in values
                append!(output,_occ_degenerate_d1(occ,entity_tag,parameter))
            end
        elseif occ!==nothing && occ.occ===:line
            sizehint!(output,3length(values))
            for _ in values
                append!(output,occ.dir)
            end
        elseif _curve_type(m,entity_tag)==:line
            line=_model_line_geometry(m,entity_tag,caller)
            derivative=_model_line_derivative(line,entity_tag,caller)
            sizehint!(output,3length(values))
            for _ in values
                append!(output,derivative)
            end
        elseif _curve_type(m,entity_tag) in _SPLINE_CURVE_TYPES
            spline=_spline_geometry(m,entity_tag,caller)
            sizehint!(output,3length(values))
            for parameter in values
                append!(output,_spline_first_derivative_fd(spline,parameter))
            end
        else
            arc=_arc_geometry(m,entity_tag,caller)
            sizehint!(output,3length(values))
            for parameter in values
                append!(output,_arc_first_derivative_fd(arc,parameter))
            end
        end
    else
        surface_geometry=get(m.surface_geometry,entity_tag,nothing)
        if surface_geometry!==nothing && hasproperty(surface_geometry,:occ)
            sizehint!(output,3length(values))
            for index in 1:2:length(values)
                _,du,dv=_occ_surface_d1(
                    surface_geometry,values[index],values[index+1])
                append!(output,du);append!(output,dv)
            end
            return output
        end
        if _surface_type(m,entity_tag) in (:ruled,:tric)
            sizehint!(output,3length(values))
            for index in 1:2:length(values)
                append!(output,_ruled_surface_d1(
                    m,entity_tag,values[index],values[index+1],1,caller,
                    old_ruled_surface))
                append!(output,_ruled_surface_d1(
                    m,entity_tag,values[index],values[index+1],2,caller,
                    old_ruled_surface))
            end
            return output
        end
        plane=_model_plane_frame(m,entity_tag,caller)
        sizehint!(output,3length(values))
        for _ in 1:2:length(values)
            append!(output,plane.first_direction)
            append!(output,plane.second_direction)
        end
    end
    return output
end

"""
Evaluate second derivatives for an explicit Line, arc, or Plane. Line and Plane
derivatives are zero; arc derivatives are analytic.
"""
function model_second_derivative(m::GeoModel,dim,tag,parametric_coordinates;
                                 old_ruled_surface::Bool=false)
    caller="model_second_derivative"
    dimension,entity_tag=_model_evaluation_entity(
        m,dim,tag,(1,2),caller)
    values=_model_evaluation_values(
        parametric_coordinates,dimension,caller,"parametric coordinates")
    if haskey(m.discrete,(dimension,entity_tag))
        multiplier=dimension==1 ? 3 : 9
        geometry=dimension==1 ? _model_discrete_curve_geometry(m,entity_tag) : nothing
        if geometry!==nothing
            output=Float64[]
            for parameter in values
                append!(output,_model_discrete_curve_second_derivative(geometry,parameter,caller))
            end
            return output
        end
        return zeros(Float64,multiplier*(length(values)÷dimension))
    end
    if dimension==1
        occ=_occ_geometry_checked(m,entity_tag,caller)
        if occ!==nothing
            output=Float64[]
            sizehint!(output,3*length(values))
            for parameter in values
                append!(output,_occ_curve_second_der(
                    m,occ,entity_tag,parameter,caller))
            end
            return output
        end
        _curve_type(m,entity_tag) in _SPLINE_CURVE_TYPES && begin
            spline=_spline_geometry(m,entity_tag,caller)
            output=Float64[]
            sizehint!(output,3*length(values))
            for parameter in values
                append!(output,_spline_second_derivative_fd(spline,parameter))
            end
            return output
        end
        _curve_type(m,entity_tag)!=:line && begin
            arc=_arc_geometry(m,entity_tag,caller)
            output=Float64[]
            sizehint!(output,3*length(values))
            for parameter in values
                append!(output,_arc_second_derivative_fd(arc,parameter))
            end
            return output
        end
    end
    if dimension==2
        surface_geometry=get(m.surface_geometry,entity_tag,nothing)
        if surface_geometry!==nothing && hasproperty(surface_geometry,:occ)
            output=Float64[]
            sizehint!(output,9*(length(values)÷2))
            for index in 1:2:length(values)
                _,_,_,duu,dvv,duv=_occ_surface_d2(
                    surface_geometry,values[index],values[index+1])
                append!(output,duu);append!(output,dvv);append!(output,duv)
            end
            return output
        end
        if _surface_type(m,entity_tag) in (:ruled,:tric)
            output=Float64[]
            sizehint!(output,9*(length(values)÷2))
            for index in 1:2:length(values)
                append!(output,_ruled_surface_d2(
                    m,entity_tag,values[index],values[index+1],1,caller,
                    old_ruled_surface))
                append!(output,_ruled_surface_d2(
                    m,entity_tag,values[index],values[index+1],2,caller,
                    old_ruled_surface))
                append!(output,_ruled_surface_d2(
                    m,entity_tag,values[index],values[index+1],3,caller,
                    old_ruled_surface))
            end
            return output
        end
    end
    dimension==1 ? _model_line_geometry(m,entity_tag,caller) :
                   _model_plane_frame(m,entity_tag,caller)
    multiplier=dimension==1 ? 3 : 9
    return zeros(Float64,multiplier*(length(values)÷dimension))
end

"""
Return the curvature of an explicit Line (zero) or arc (`|P' × P''| / |P'|³`,
matching Gmsh's `getCurvature` formula).
"""
function model_curvature(m::GeoModel,dim,tag,parametric_coordinates)
    caller="model_curvature"
    dimension,entity_tag=_model_evaluation_entity(
        m,dim,tag,(1,2),caller)
    values=_model_evaluation_values(
        parametric_coordinates,dimension,caller,"parametric coordinates")
    if haskey(m.discrete,(dimension,entity_tag))
        if dimension==1
            geometry=_model_discrete_curve_geometry(m,entity_tag)
            if geometry!==nothing
                boundary=m.discrete[(1,entity_tag)].boundary
                closed=!isempty(boundary) && first(boundary)[1]==last(boundary)[1] &&
                    abs(first(boundary)[2])==abs(last(boundary)[2])
                return Float64[_model_discrete_curve_curvature(
                    geometry,parameter,closed,caller) for parameter in values]
            end
        elseif (param=_discrete_face_param(m,entity_tag))!==nothing
            return Float64[maximum(_discrete_face_curvatures(
                param,values[index],values[index+1])[1:2]) for index in 1:2:length(values)]
        end
        return zeros(Float64,length(values)÷dimension)
    end
    if dimension==1
        occ=_occ_geometry_checked(m,entity_tag,caller)
        if occ!==nothing
            return Float64[
                _occ_curve_curvature(m,occ,entity_tag,parameter,caller)
                for parameter in values]
        end
        _curve_type(m,entity_tag) in _SPLINE_CURVE_TYPES &&
            return Float64[
                _spline_curvature(_spline_geometry(m,entity_tag,caller),parameter)
                for parameter in values]
        _curve_type(m,entity_tag)!=:line &&
            return Float64[
                _arc_curvature(_arc_geometry(m,entity_tag,caller),parameter)
                for parameter in values]
    end
    if dimension==2
        surface_geometry=get(m.surface_geometry,entity_tag,nothing)
        if surface_geometry!==nothing && hasproperty(surface_geometry,:occ)
            # `OCCFace::curvatureMax` — `BRepLProp_SLProps` max absolute
            # principal curvature, `1e-12` when undefined (singular points).
            output=Float64[]
            sizehint!(output,length(values)÷2)
            for index in 1:2:length(values)
                defined,cmax,cmin,_,_=_occ_surface_curvatures(
                    surface_geometry,values[index],values[index+1])
                push!(output,defined ? max(abs(cmax),abs(cmin)) : 1e-12)
            end
            return output
        end
        if _surface_type(m,entity_tag) in (:ruled,:tric)
            surface=_ruled_surface_evaluator(m,entity_tag,caller)
            triangle=_ruled_triangle_domain(m,entity_tag,caller)
            return Float64[_ruled_principal_curvatures(surface,
                values[index],values[index+1],triangle)[2]
                for index in 1:2:length(values)]
        end
    end
    dimension==1 ? _model_line_geometry(m,entity_tag,caller) :
                   _model_plane_frame(m,entity_tag,caller)
    return zeros(Float64,length(values)÷dimension)
end

"""
Return the principal curvatures of an explicit surface and their directions:
zero for a Plane, the magnitudes in decreasing order for a built-in curved
patch, and the signed maximum and minimum for an OpenCASCADE face.
"""
function model_principal_curvatures(m::GeoModel,tag,parametric_coordinates)
    caller="model_principal_curvatures"
    _,entity_tag=_model_metadata_entity(m,2,tag,caller)
    values=_model_evaluation_values(
        parametric_coordinates,2,caller,"parametric coordinates")
    count=length(values)÷2
    surface_geometry=get(m.surface_geometry,entity_tag,nothing)
    if surface_geometry!==nothing && hasproperty(surface_geometry,:occ)
        curvatures_max=Float64[];curvatures_min=Float64[]
        directions_max=Float64[];directions_min=Float64[]
        sizehint!(curvatures_max,count);sizehint!(curvatures_min,count)
        sizehint!(directions_max,3count);sizehint!(directions_min,3count)
        for index in 1:2:length(values)
            # `OCCFace::curvatures` — Gmsh discards the `IsCurvatureDefined`
            # result and pushes uninitialized outputs at singular points;
            # Tessella returns zeros instead.
            defined,cmax,cmin,dirmax,dirmin=_occ_surface_curvatures(
                surface_geometry,values[index],values[index+1])
            push!(curvatures_max,defined ? cmax : 0.0)
            push!(curvatures_min,defined ? cmin : 0.0)
            append!(directions_max,defined ? dirmax : (0.0,0.0,0.0))
            append!(directions_min,defined ? dirmin : (0.0,0.0,0.0))
        end
        return curvatures_max,curvatures_min,directions_max,directions_min
    end
    param=_discrete_face_param(m,entity_tag)
    if param!==nothing
        found=[_discrete_face_curvatures(param,values[index],values[index+1])
               for index in 1:2:length(values)]
        return Float64[value[1] for value in found],Float64[value[2] for value in found],
            Float64[x for value in found for x in value[3]],
            Float64[x for value in found for x in value[4]]
    end
    if !haskey(m.discrete,(2,entity_tag)) && _surface_type(m,entity_tag) in (:ruled,:tric)
        surface=_ruled_surface_evaluator(m,entity_tag,caller)
        triangle=_ruled_triangle_domain(m,entity_tag,caller)
        curvatures_max=Float64[];curvatures_min=Float64[]
        directions_max=Float64[];directions_min=Float64[]
        for index in 1:2:length(values)
            _,cmax,cmin,dirmax,dirmin=_ruled_principal_curvatures(surface,
                values[index],values[index+1],triangle)
            push!(curvatures_max,cmax);push!(curvatures_min,cmin)
            append!(directions_max,dirmax);append!(directions_min,dirmin)
        end
        return curvatures_max,curvatures_min,directions_max,directions_min
    end
    plane=_model_plane_frame(m,entity_tag,caller)
    first_directions=Float64[];second_directions=Float64[]
    sizehint!(first_directions,3count);sizehint!(second_directions,3count)
    for _ in 1:count
        append!(first_directions,plane.first_direction)
        append!(second_directions,plane.second_direction)
    end
    return zeros(Float64,count),zeros(Float64,count),
           first_directions,second_directions
end


# gmshFace::normal deliberately orients the normal separately from the
# mean Plane used by point()/firstDer(). Keep every UV/frame/lift byte intact.
# Numeric::angle_plan uses a zero-preserving normalization and signed atan2.
function _model_native_plane_angle(point,first,last,normal)
    a=Mesh2D._gmsh_normalize3(Mesh2D._gmsh_sub3(first,point))
    b=Mesh2D._gmsh_normalize3(Mesh2D._gmsh_sub3(last,point))
    return _myatan2(Mesh2D._gmsh_dot3(Mesh2D._gmsh_cross3(a,b),normal),
                    Mesh2D._gmsh_dot3(a,b))
end

function _model_native_plane_query_normal(m::GeoModel,tag::Int,plane,u,v,
                                         caller,warn)
    normal=plane.normal
    point=_model_plane_point(plane,u,v,caller,1)
    samples=10
    # The Lines of a discrete Curve count as they are.
    lines=0.0
    for loop in m.surfaces[tag],signed_curve in m.loops[loop]
        haskey(m.discrete,(1,abs(signed_curve))) || continue
        places=_model_discrete_curve_places(m,abs(signed_curve),caller)
        for index in 1:length(places)-1
            step=_model_native_plane_angle(point,places[index],places[index+1],normal)
            lines+=signed_curve>0 ? step : -step
        end
    end
    for attempt in 1:11
        angle=lines
        for loop in m.surfaces[tag],signed_curve in m.loops[loop]
            curve=abs(signed_curve)
            haskey(m.discrete,(1,curve)) && continue
            segments=_curve_type(m,curve)===:line &&
                length(get(m.curve_control_points,curve,Int[])) in (0,2) ? 1 : samples
            # InterpolateCurve's negative record maps 1-u onto the original
            # ubeg/uend interval. Positive records receive the literal u.
            low,high=_model_curve_param_bounds(m,curve,caller)
            for segment in 0:segments-1
                first=Float64(segment)/Float64(segments)
                last=Float64(segment+1)/Float64(segments)
                if signed_curve<0
                    first=low+(high-low)*(1.0-first)
                    last=low+(high-low)*(1.0-last)
                end
                a=_gmsh_native_curve_sample(m,curve,first,caller)
                b=_gmsh_native_curve_sample(m,curve,last,caller)
                angle+=_model_native_plane_angle(point,a,b,normal)
            end
        end
        if abs(angle)>=0.5
            return angle>0.0 ? normal : (-normal[1],-normal[2],-normal[3])
        end
        samples*=2
        if attempt==11
            warn===nothing || warn("Could not orient normal of surface $tag")
            return normal
        end
    end
    return normal
end

"""
Return the unit normal of an explicit surface: exterior-loop-oriented for an
explicit Plane, the `InterpolateSurface` fd cross for a ruled patch, the OCC
or discrete evaluator otherwise. `old_ruled_surface` selects the legacy
`Geometry.OldRuledSurface` triangular-blend algorithm.
"""
function model_normal(m::GeoModel,tag,parametric_coordinates;
                      old_ruled_surface::Bool=false,warn=nothing)
    caller="model_normal"
    _,entity_tag=_model_metadata_entity(m,2,tag,caller)
    values=_model_evaluation_values(
        parametric_coordinates,2,caller,"parametric coordinates")
    if haskey(m.discrete,(2,entity_tag))
        param=_discrete_face_param(m,entity_tag)
        param===nothing || return _discrete_face_values(param,values,
            (u,v)->_discrete_face_normal(param,u,v))
        _,frames=_discrete_eval_setup(m,2,entity_tag,caller)
        output=Float64[]
        sizehint!(output,3*(length(values)÷2))
        for index in 1:2:length(values)
            _,points=_discrete_surface_locate(
                frames,values[index],values[index+1],caller)
            a,b,c=points
            normal=_model_normalize3(_model_cross3(
                (b[1]-a[1],b[2]-a[2],b[3]-a[3]),
                (c[1]-a[1],c[2]-a[2],c[3]-a[3])),caller,
                "discrete surface normal")
            append!(output,normal)
        end
        return output
    end
    surface_geometry=get(m.surface_geometry,entity_tag,nothing)
    if surface_geometry!==nothing && hasproperty(surface_geometry,:occ)
        # `OCCFace::normal` — the normalized `SVector3` cross of the D1
        # tangents (zero stays zero at singular parameters).
        output=Float64[]
        sizehint!(output,3*(length(values)÷2))
        for index in 1:2:length(values)
            append!(output,_occ_surface_normal(
                surface_geometry,values[index],values[index+1]))
        end
        return output
    end
    if _surface_type(m,entity_tag) in (:ruled,:tric)
        # `gmshFace::normal` — the `Vertex % Vertex` cross of the
        # `InterpolateSurface` fd tangents, `Vertex::norme` normalized.
        output=Float64[]
        sizehint!(output,3*(length(values)÷2))
        for index in 1:2:length(values)
            append!(output,_ruled_surface_normal(
                m,entity_tag,values[index],values[index+1],caller,
                old_ruled_surface))
        end
        return output
    end
    plane=_model_plane_frame(m,entity_tag,caller)
    output=Float64[]
    sizehint!(output,3*(length(values)÷2))
    for index in 1:2:length(values)
        normal=hasproperty(plane,:native_frame) ?
            _model_native_plane_query_normal(m,entity_tag,plane,
                values[index],values[index+1],caller,warn) : plane.normal
        append!(output,normal)
    end
    return output
end

"""
    model_parametrization(model, dim, tag, coordinates;
                          old_ruled_surface=false) -> Vector{Float64}

Return native entity parameters for concatenated 3-D coordinates. Lines and
Planes use orthogonal parameters; ruled patches use their existing damped
Newton inverse. `old_ruled_surface` selects the legacy triangular blend.
Coordinates need not lie inside the trimmed entity.
"""
function model_parametrization(m::GeoModel,dim,tag,coordinates;
                               old_ruled_surface::Bool=false)
    caller="model_parametrization"
    dimension,entity_tag=_model_evaluation_entity(
        m,dim,tag,(0,1,2),caller)
    values=_model_evaluation_values(coordinates,3,caller,"coordinates")
    if dimension==0
        length(values)==3 || throw(ArgumentError(
            "$caller: Point parametrization requires exactly one coordinate"))
        return Float64[]
    end
    if haskey(m.discrete,(dimension,entity_tag))
        param=dimension==2 ? _discrete_face_param(m,entity_tag) : nothing
        param===nothing || return [coordinate for index in 1:3:length(values) for coordinate in
            _discrete_face_par_from_point(param,@view values[index:index+2])]
        _,frames=_discrete_eval_setup(m,dimension,entity_tag,caller)
        output=Float64[]
        sizehint!(output,dimension*(length(values)÷3))
        for index in 1:3:length(values)
            point=(values[index],values[index+1],values[index+2])
            if dimension==1
                geometry=_model_discrete_curve_geometry(m,entity_tag)
                _,parameter=_model_discrete_curve_xyz_to_u(geometry,point,_model_lc(m),caller)
                push!(output,parameter)
            else
                push!(output,_discrete_surface_param(frames,point)...)
            end
        end
        return output
    end
    output=Float64[]
    sizehint!(output,dimension*(length(values)÷3))
    parametrize=_model_parametrizer(m,dimension,entity_tag,old_ruled_surface,caller)
    for index in 1:3:length(values)
        parametrize(output,(values[index],values[index+1],values[index+2]),
                    (index+2)÷3)
    end
    return output
end

# The per-entity part of `model_parametrization`, done once: the returned
# `(output, coordinate, point_index)` function appends one point's parameters.
function _model_parametrizer(m::GeoModel,dimension::Int,entity_tag::Int,
                             old_ruled_surface::Bool,caller::AbstractString)
    occ=dimension==1 ? _occ_geometry_checked(m,entity_tag,caller) : nothing
    kind=dimension==1 && occ===nothing ? _curve_type(m,entity_tag) : nothing
    line=kind===:line ? _model_line_geometry(m,entity_tag,caller) : nothing
    spline=kind!==nothing && kind in _SPLINE_CURVE_TYPES ?
        _spline_geometry(m,entity_tag,caller) : nothing
    # `GEdge::parFromPoint` declines `BoundaryLayerCurve` upstream — the
    # mesh-only chapeau's only geometry is its emitted top row.
    bl_row=kind===:boundary_layer ? _bl_curve_polyline(m,entity_tag,caller) : nothing
    arc=kind===nothing || kind===:line || kind===:boundary_layer ||
        kind in _SPLINE_CURVE_TYPES ? nothing : _arc_geometry(m,entity_tag,caller)
    surface_geometry=dimension==2 ?
        get(m.surface_geometry,entity_tag,nothing) : nothing
    occ_surface=surface_geometry!==nothing &&
        hasproperty(surface_geometry,:occ)
    bl_spec=dimension==2 && !occ_surface ?
        get(m.meshing.extrude_specs,(2,entity_tag),nothing) : nothing
    bl_surface=bl_spec isa NamedTuple &&
        get(bl_spec,:type,nothing)===:boundary_layer &&
        haskey(bl_spec,:tops) && Int(get(bl_spec,:src,0))!=0 ?
        bl_spec : nothing
    # Upstream `boundaryLayerSurface` keys its vertex map on source-face
    # (u,v): a query on the emitted top row delegates to the source
    # surface's parametrization at the stored source position rather than
    # inverting the generated ruled boundary.
    bl_sources=bl_surface===nothing ? nothing :
        Dict{NTuple{3,Float64},NTuple{3,Float64}}(
            top=>pos for (pos,top) in bl_surface.tops)
    ruled_surface=dimension==2 && !occ_surface &&
        _surface_type(m,entity_tag) in (:ruled,:tric)
    plane=dimension==2 && !occ_surface && !ruled_surface ?
        _model_plane_frame(m,entity_tag,caller) : nothing
    lc=(arc!==nothing || spline!==nothing || occ!==nothing || occ_surface ||
        ruled_surface) ?
        _model_lc(m) : 0.0
    ruled_inverse=ruled_surface ?
        _ruled_inverter(m,entity_tag,caller,old_ruled_surface) : nothing
    return (output,coordinate,point)->begin
        bl_source=bl_sources===nothing ? nothing :
            _bl_surface_source_point(bl_sources,coordinate)
        if dimension==1
            if occ!==nothing
                # `OCCEdge::parFromPoint` — the OCC projector's unclamped
                # parameter, or `GEdge::parFromPoint`'s `XYZToU` when the
                # projector finds no in-bounds extremum.
                proj=_occ_curve_project(
                    m,occ,entity_tag,coordinate,caller)
                proj===nothing ? push!(output,_occ_curve_xyz_to_u(
                    m,occ,entity_tag,coordinate,lc,caller)[2]) :
                    push!(output,proj[1])
            elseif line!==nothing
                parameter,_=_model_line_parameter_exact(line,coordinate)
                push!(output,_model_rational_float(
                    parameter,caller,"Line parameter for point $point"))
            elseif spline!==nothing
                # `GEdge::parFromPoint` → `XYZToU` — multi-seed damped
                # Newton on the `InterpolateCurve` finite difference over
                # `parBounds`.
                _,u=_spline_xyz_to_u(spline,coordinate,lc)
                push!(output,u)
            elseif bl_row!==nothing
                # Emitted-row projection: nearest segment of the chapeau's
                # top row names the carried parameter — same binding the
                # classifier uses for the emitted chain.
                push!(output,_bl_polyline_param(bl_row,coordinate))
            else
                # `GEdge::parFromPoint` → `XYZToU` — multi-seed damped
                # Newton on the `InterpolateCurve` finite difference.
                _,u=_arc_xyz_to_u(arc,coordinate,lc)
                push!(output,u)
            end
        elseif bl_source!==nothing
            # `boundaryLayerSurface::parFromPoint` — the copy's parametric
            # domain is the source face's; the stored top-row inverse names
            # the source position, which the source surface parametrizes.
            append!(output,model_parametrization(
                m,2,abs(Int(bl_surface.src)),collect(bl_source);
                old_ruled_surface=old_ruled_surface))
        elseif occ_surface
            # `OCCFace::parFromPoint` — the OCC surface projector's (u,v),
            # or `GFace::XYZtoUV`'s multi-seed Newton on failure.
            append!(output,_occ_surface_parameter_on_face(
                surface_geometry,coordinate,lc))
        elseif ruled_surface
            # `gmshFace::parFromPoint` delegates non-plane patches to
            # `GFace::XYZtoUV`. `model::getParametrization` requires both
            # on-surface and XYZ convergence tests, independent of the
            # transfinite mesher's looser inverse variant.
            append!(output,ruled_inverse(coordinate,1.0,lc,true,
                _model_evaluation_silent,_model_evaluation_silent))
        else
            append!(output,_model_plane_parameters(
                plane,coordinate,caller,point))
        end
        output
    end
end

"""
    _model_point_parametrizer(model, dim, tag; old_ruled_surface=false)

A function of one 3-D coordinate returning what
`model_parametrization(model, dim, tag, coordinate)` returns, with the
entity's geometry resolved once for all the points a caller asks about. The
model must not change while the function is in use.
"""
function _model_point_parametrizer(m::GeoModel,dim,tag;old_ruled_surface::Bool=false)
    caller="model_parametrization"
    dimension,entity_tag=_model_evaluation_entity(m,dim,tag,(0,1,2),caller)
    (dimension==0 || haskey(m.discrete,(dimension,entity_tag))) &&
        return coordinate->model_parametrization(m,dimension,entity_tag,
            collect(coordinate);old_ruled_surface)
    parametrize=_model_parametrizer(m,dimension,entity_tag,old_ruled_surface,caller)
    return coordinate->begin
        length(coordinate)==3 && all(isfinite,coordinate) ||
            return model_parametrization(m,dimension,entity_tag,
                collect(coordinate);old_ruled_surface)
        output=Float64[]
        sizehint!(output,dimension)
        parametrize(output,(Float64(coordinate[1]),Float64(coordinate[2]),
                            Float64(coordinate[3])),1)
    end
end

_model_evaluation_silent(::AbstractString)=nothing

"""Return detached parametric lower and upper bounds for a Point, Line, or Plane."""
function model_parametrization_bounds(m::GeoModel,dim,tag)
    caller="model_parametrization_bounds"
    dimension,entity_tag=_model_evaluation_entity(
        m,dim,tag,(0,1,2),caller)
    dimension==0 && return Float64[],Float64[]
    if haskey(m.discrete,(dimension,entity_tag))
        record=m.discrete[(dimension,entity_tag)]
        if dimension==1
            geometry=_model_discrete_curve_geometry(m,entity_tag)
            geometry===nothing && throw(ArgumentError(
                "$caller: discrete Curve[$entity_tag] has no geometry; run mesh.create_geometry first"))
            return [geometry.t0],[geometry.t1]
        end
        # `discreteFace::parBounds`.
        param=_discrete_face_param(m,entity_tag)
        param===nothing ||
            return [param.bounds[1],param.bounds[3]],[param.bounds[2],param.bounds[4]]
        coords=_model_record_node_coords(m)
        frames=_discrete_element_frames(
            m,record,dimension,coords,caller)
        isempty(frames) && throw(ArgumentError(
            "$caller: discrete entity ($dimension,$entity_tag) has no elements"))
        lower=fill(Inf,dimension);upper=fill(-Inf,dimension)
        for (params,_) in frames
            for parameter in params
                for axis in 1:dimension
                    lower[axis]=min(lower[axis],parameter[axis])
                    upper[axis]=max(upper[axis],parameter[axis])
                end
            end
        end
        return lower,upper
    end
    dimension==1 && begin
        # Gmsh reports the stored parameter interval: [0,1] for built-in lines
        # and arcs, the OCC range (arc-length, angle, or degenerate) for
        # materialized primitive edges.
        occ=_occ_geometry_checked(m,entity_tag,caller)
        occ===nothing || return [occ.t0],[occ.t1]
        kind=_curve_type(m,entity_tag)
        if kind in _SPLINE_CURVE_TYPES
            spline=_spline_geometry(m,entity_tag,caller)
            return [spline.ubeg],[spline.uend]
        end
        kind==:line && _model_line_geometry(m,entity_tag,caller)
        return [0.0],[1.0]
    end
    surface_geometry=get(m.surface_geometry,entity_tag,nothing)
    if surface_geometry!==nothing && hasproperty(surface_geometry,:occ)
        # OCC faces report their analytic parameter intervals — azimuth and
        # profile (axis/slant length, latitude, or tube angle) — or the part
        # of them the face covers.
        return _occ_surface_bounds(_occ_trimmed_record(m,surface_geometry))
    end
    # Gmsh takes the box of a Surface on a geometry in the frame of its mean plane,
    # which has nothing to do with the parameters.
    if _surface_on_geometry(m,entity_tag)!==nothing
        lower,upper=_geometry_parameter_bounds(m,entity_tag,caller)
        return collect(lower),collect(upper)
    end
    # `gmshFace` sets `[0,1]²` bounds on every non-plane patch.
    _surface_type(m,entity_tag) in (:ruled,:tric) &&
        return [0.0,0.0],[1.0,1.0]
    plane=_model_plane_frame(m,entity_tag,caller)
    lower,upper=_model_plane_parameter_bounds(plane,caller)
    return collect(lower),collect(upper)
end

"""
Count concatenated physical or parametric points inside an explicit native entity.
Line endpoints count as inside. Physical Plane coordinates use the trimmed interior,
excluding boundary loops; parameters of built-in surfaces use the rectangular
parameter bounds. A physical point is on a built-in Line or Plane when it is within
1e-8 times the model size of it. The boundary of a Volume counts as inside; Gmsh
finds no point inside a built-in Volume.
"""
function model_is_inside(m::GeoModel,dim,tag,coordinates,parametric=false)
    caller="model_is_inside"
    parametric=_flag(parametric,caller,"parametric")
    dimension,entity_tag=_model_evaluation_entity(
        m,dim,tag,(0,1,2,3),caller)
    if dimension==3
        # A Volume has no parameters, so that Gmsh finds none inside.
        parametric && return 0
        return _model_volume_count_inside(m,entity_tag,
            _model_evaluation_values(coordinates,3,caller,"coordinates"),caller)
    end
    if dimension==0
        if parametric
            point_values=_model_evaluation_values(
                coordinates,1,caller,"parametric coordinates")
            isempty(point_values) || throw(ArgumentError(
                "$caller: Point parametric coordinates must be empty"))
            return 0
        end
        _model_evaluation_values(coordinates,3,caller,"coordinates")
        return 0
    end
    stride=parametric ? dimension : 3
    values=_model_evaluation_values(coordinates,stride,caller,
                                    parametric ? "parametric coordinates" :
                                                 "coordinates")
    if dimension==1
        occ=_occ_geometry_checked(m,entity_tag,caller)
        if parametric
            occ!==nothing &&
                return count(p->occ.t0<=p<=occ.t1,values)
            _curve_type(m,entity_tag)===:nurbs && begin
                # `containsParam` — the stored `[ubeg,uend]` knot interval.
                bounds=get(m.curve_geometry,entity_tag,nothing)
                (bounds===nothing || !hasproperty(bounds,:ubeg)) && throw(
                    ErrorException(
                        "$caller: Curve[$entity_tag] has no Nurbs knot " *
                        "record; rebuild the model"))
                return count(
                    p->bounds.ubeg<=p<=bounds.uend,values)
            end
            return count(parameter->0<=parameter<=1,values)
        end
        if occ!==nothing
            # `OCCEdge::containsPoint` — the OCC projector must accept an
            # extremum and land within the edge tolerance
            # (`BRep_Tool::Tolerance` = `Precision::Confusion` = 1e-7);
            # projector failure reports outside.
            return count(1:3:length(values)) do index
                q=(values[index],values[index+1],values[index+2])
                proj=_occ_curve_project(m,occ,entity_tag,q,caller)
                proj!==nothing && sqrt(_sqdist(q,proj[2]))<=1e-7
            end
        end
        _curve_type(m,entity_tag) in _SPLINE_CURVE_TYPES && begin
            # `GEdge::containsPoint` — `XYZToU(relax=1)` convergence plus the
            # `parBounds` parameter check.
            spline=_spline_geometry(m,entity_tag,caller)
            spline_lc=_model_lc(m)
            return count(1:3:length(values)) do index
                ok,u=_spline_xyz_to_u(spline,
                    (values[index],values[index+1],values[index+2]),spline_lc)
                ok && spline.ubeg<=u<=spline.uend
            end
        end
        _curve_type(m,entity_tag)===:boundary_layer && return 0
        _curve_type(m,entity_tag)!=:line && begin
            # `GEdge::containsPoint` — `XYZToU(relax=1)` convergence plus the
            # `[0,1]` parameter check.
            arc=_arc_geometry(m,entity_tag,caller)
            arc_lc=_model_lc(m)
            return count(1:3:length(values)) do index
                ok,u=_arc_xyz_to_u(arc,
                    (values[index],values[index+1],values[index+2]),arc_lc)
                ok && 0.0<=u<=1.0
            end
        end
        line=_model_line_geometry(m,entity_tag,caller)
        tolerance=1e-8*_model_lc(m)
        return count(index->_model_line_contains(
            line,(values[index],values[index+1],values[index+2]),tolerance),
            1:3:length(values))
    end
    surface_geometry=get(m.surface_geometry,entity_tag,nothing)
    if surface_geometry!==nothing && hasproperty(surface_geometry,:occ)
        # `OCCFace::containsParam`/`containsPoint` — the
        # `BRepClass_FaceClassifier` wire classifier at
        # `BRep_Tool::Tolerance` (= `Precision::Confusion()`); IN and ON both
        # report inside.
        if parametric
            return count(index->_occ_surface_contains_param(m,
                entity_tag,surface_geometry,
                (values[index],values[index+1])),1:2:length(values))
        end
        return count(index->_occ_surface_contains(m,entity_tag,
            surface_geometry,
            (values[index],values[index+1],values[index+2])),
            1:3:length(values))
    end
    if _surface_on_geometry(m,entity_tag)!==nothing
        polygons=_geometry_boundary_polygons(m,entity_tag,caller)
        parametric && return count(index->_geometry_contains(polygons,values[index],values[index+1]),
            1:2:length(values))
        tolerance=1e-8*_model_lc(m)
        return count(1:3:length(values)) do index
            point=(values[index],values[index+1],values[index+2])
            closest,uv,_=_model_closest_ruled_native(m,entity_tag,point,caller)
            hypot((closest.-point)...)<=tolerance && _geometry_contains(polygons,uv...)
        end
    end
    if parametric && _surface_type(m,entity_tag) in (:ruled,:tric)
        # `gmshFace::parBounds` of a non-plane patch is the unit square.
        return count(index->0<=values[index]<=1 && 0<=values[index+1]<=1,
                     1:2:length(values))
    end
    if _surface_type(m,entity_tag) in (:ruled,:tric)
        # A physical point: within the same distance of its projection.
        tolerance=1e-8*_model_lc(m)
        return count(1:3:length(values)) do index
            point=(values[index],values[index+1],values[index+2])
            closest,uv,_=_model_closest_ruled_native(m,entity_tag,point,caller)
            hypot((closest.-point)...)<=tolerance && all(t->-1e-6<=t<=1+1e-6,uv)
        end
    end
    plane=_model_plane_frame(m,entity_tag,caller)
    if parametric
        lower,upper=_model_plane_parameter_bounds(plane,caller)
        return count(index->
            lower[1]<=values[index]<=upper[1] &&
            lower[2]<=values[index+1]<=upper[2],1:2:length(values))
    end
    polygons=_model_plane_boundary_polygons(m,entity_tag,plane,caller)
    tolerance=1e-8*_model_lc(m)
    return count(index->_model_plane_contains(
        polygons,plane,
        (values[index],values[index+1],values[index+2]),tolerance),
        1:3:length(values))
end

"""
    model_closest_point(model, dim, tag, coordinates)

Project concatenated 3-D coordinates onto a supported Curve or Surface. Built-in
ruled patches use their signed curve evaluators and parameter search. Plane
projections can lie outside their boundary loops.
"""
function model_closest_point(m::GeoModel,dim,tag,coordinates)
    caller="model_closest_point"
    dimension,entity_tag=_model_evaluation_entity(
        m,dim,tag,(1,2),caller)
    values=_model_evaluation_values(coordinates,3,caller,"coordinates")
    closest=Float64[];parameters=Float64[]
    sizehint!(closest,length(values))
    sizehint!(parameters,dimension*(length(values)÷3))
    if haskey(m.discrete,(dimension,entity_tag))
        param=dimension==2 ? _discrete_face_param(m,entity_tag) : nothing
        if param!==nothing
            for index in 1:3:length(values)
                # `discreteFace::closestPoint` searches from this distance on.
                point,uv,_=_discrete_face_closest_point(param,
                    (values[index],values[index+1],values[index+2]),1e-1)
                append!(closest,point);append!(parameters,uv)
            end
            return closest,parameters
        end
        _,frames=_discrete_eval_setup(m,dimension,entity_tag,caller)
        for index in 1:3:length(values)
            point=(values[index],values[index+1],values[index+2])
            if dimension==1
                geometry=_model_discrete_curve_geometry(m,entity_tag)
                closest_point,parameter=_model_discrete_curve_closest_point(geometry,point,caller)
                push!(parameters,parameter)
                _model_append_point!(closest,closest_point)
            else
                uv=_discrete_surface_param(frames,point)
                append!(parameters,uv)
                weights,points=_discrete_surface_locate(
                    frames,uv[1],uv[2],caller)
                _model_append_point!(closest,ntuple(axis->sum(
                    k->weights[k]*points[k][axis],1:3),3))
            end
        end
        return closest,parameters
    end
    occ=dimension==1 ? _occ_geometry_checked(m,entity_tag,caller) : nothing
    line=nothing;arc=nothing;spline=nothing;bl_row=nothing
    if dimension==1 && occ===nothing
        kind=_curve_type(m,entity_tag)
        if kind==:line
            line=_model_line_geometry(m,entity_tag,caller)
        elseif kind in _SPLINE_CURVE_TYPES
            spline=_spline_geometry(m,entity_tag,caller)
        elseif kind===:boundary_layer
            # `GEdge::closestPoint` declines `BoundaryLayerCurve` upstream —
            # project on the emitted top-row polyline instead.
            bl_row=_bl_curve_polyline(m,entity_tag,caller)
        else
            arc=_arc_geometry(m,entity_tag,caller)
        end
    end
    surface_geometry=dimension==2 ?
        get(m.surface_geometry,entity_tag,nothing) : nothing
    occ_surface=surface_geometry!==nothing &&
        hasproperty(surface_geometry,:occ)
    occ_surface && (surface_geometry=_occ_trimmed_record(m,surface_geometry))
    ruled_surface=dimension==2 && !occ_surface &&
        _model_high_order_ruled_surface(m,entity_tag,caller)
    plane=dimension==2 && !occ_surface && !ruled_surface ?
        _model_plane_frame(m,entity_tag,caller) : nothing
    native_bounds=plane!==nothing && hasproperty(plane,:native_frame) ?
        _model_plane_parameter_bounds(plane,caller) : nothing
    lc=occ_surface ? _model_lc(m) : 0.0
    for index in 1:3:length(values)
        point_index=(index+2)÷3
        coordinate=(values[index],values[index+1],values[index+2])
        if dimension==1
            if occ!==nothing
                # `OCCEdge::closestPoint` — the OCC projector's extremum, or
                # `GEdge::closestPoint`'s scan + golden-section search when
                # the projector finds no in-bounds extremum.
                proj=_occ_curve_project(
                    m,occ,entity_tag,coordinate,caller)
                t,pt=proj===nothing ?
                    _occ_curve_closest(m,occ,entity_tag,coordinate,caller) :
                    proj
                push!(parameters,t)
                _model_append_point!(closest,pt)
            elseif line!==nothing
                exact,_=_model_line_parameter_exact(line,coordinate)
                exact=clamp(exact,zero(exact),one(exact))
                parameter=_model_rational_float(
                    exact,caller,"Line parameter for point $point_index")
                push!(parameters,parameter)
                _model_append_point!(closest,
                    _model_line_point(line,exact,caller,point_index))
            elseif spline!==nothing
                # `GEdge::closestPoint` — 100-sample scan plus the recursive
                # golden-section search over `parBounds`.
                t,pt=_spline_closest(spline,coordinate)
                push!(parameters,t)
                _model_append_point!(closest,pt)
            elseif bl_row!==nothing
                us,row=bl_row
                best=Inf;best_point=row[1];bestu=us[1]
                for i in 1:length(row)-1
                    t,dist=_segment_closest(coordinate,row[i],row[i+1])
                    if dist<best
                        best=dist;bestu=us[i]+t*(us[i+1]-us[i])
                        a,b=row[i],row[i+1]
                        best_point=(a[1]+t*(b[1]-a[1]),a[2]+t*(b[2]-a[2]),
                                    a[3]+t*(b[3]-a[3]))
                    end
                end
                push!(parameters,bestu)
                _model_append_point!(closest,best_point)
            else
                # `GEdge::closestPoint` — 100-sample scan plus the recursive
                # golden-section search.
                t,pt=_arc_closest(arc,coordinate)
                push!(parameters,t)
                _model_append_point!(closest,pt)
            end
        elseif occ_surface
            # `OCCFace::closestPoint` — the OCC surface projector's
            # extremum, or the unrestricted-surface minimization fallback.
            u,v,xyz=_occ_surface_closest(surface_geometry,coordinate,lc)
            append!(parameters,(u,v))
            _model_append_point!(closest,xyz)
        elseif ruled_surface
            xyz,uv,_=_model_closest_ruled_native(m,entity_tag,coordinate,caller)
            append!(parameters,uv)
            _model_append_point!(closest,xyz)
        elseif native_bounds!==nothing
            xyz,uv,_=_model_closest_plane_native(plane,coordinate,native_bounds...)
            append!(parameters,uv)
            _model_append_point!(closest,xyz)
        else
            exact=_model_plane_parameters_exact(plane,coordinate)
            parameter=ntuple(axis->_model_rational_float(
                exact[axis],caller,"Plane parameter for point $point_index"),2)
            append!(parameters,parameter)
            _model_append_point!(closest,_model_plane_point(
                plane,exact[1],exact[2],caller,point_index))
        end
    end
    return closest,parameters
end

function _model_reparametrization_selector(which,caller::AbstractString)
    which isa Integer || throw(ArgumentError(
        "$caller: which must be an integer"))
    which isa Bool && throw(ArgumentError(
        "$caller: which must not be Bool"))
    typemin(Int32)<=which<=typemax(Int32) || throw(ArgumentError(
        "$caller: which exceeds the Int32 range"))
    return Int(which)
end

"""
    model_reparametrize_on_surface(
        model, dim, tag, parametric_coordinates, surface_tag, which=0)

Map an explicit Point or straight-Line parametrization into the deterministic
parameters of an explicit Plane. The source need not belong to the Plane and is
orthogonally projected when it is not coplanar. `which` is validated but has no
effect because native Planes are not periodic.
"""
function model_reparametrize_on_surface(
    m::GeoModel,dim,tag,parametric_coordinates,surface_tag,which=0;
    old_ruled_surface::Bool=false,newton_convergence_xyz::Bool=false,
    warn=nothing,info=nothing,
    lc::Union{Nothing,Float64}=nothing)
    caller="model_reparametrize_on_surface"
    dimension,entity_tag=_model_evaluation_entity(
        m,dim,tag,(0,1),caller)
    _,plane_tag=_model_metadata_entity(m,2,surface_tag,caller)
    which_dir=_model_reparametrization_selector(which,caller)
    values=_model_evaluation_values(
        parametric_coordinates,1,caller,"parametric coordinates")
    surface_geometry=get(m.surface_geometry,plane_tag,nothing)
    occ_surface=surface_geometry!==nothing &&
        hasproperty(surface_geometry,:occ)
    surface_kind=occ_surface ? :occ : _surface_type(m,plane_tag)
    if surface_kind in (:ruled,:tric)
        # `gmshVertex`/`gmshEdge` `reparamOnFace` — the generatrix boundary
        # map with `XYZtoUV` (`GFace::parFromPoint`) for off-boundary input.
        # `lc` overrides `CTX::instance()->lc` (the parse-time temporary
        # bounding box diagonal); the default is the post-load padded value.
        lc=something(lc,_model_lc(m))
        warn===nothing && (warn=_->nothing)
        info===nothing && (info=_->nothing)
        if dimension==0
            isempty(values) || throw(ArgumentError(
                "$caller: Point parametric coordinates must be empty"))
            return collect(_ruled_vertex_parameters(
                m,plane_tag,entity_tag,lc,newton_convergence_xyz,warn,
                info,caller,old_ruled_surface))
        end
        output=Float64[]
        sizehint!(output,2length(values))
        for (index,parameter) in pairs(values)
            append!(output,_ruled_curve_parameters(
                m,plane_tag,entity_tag,parameter,lc,newton_convergence_xyz,
                warn,info,caller,old_ruled_surface))
        end
        return output
    end
    plane=occ_surface ? nothing : _model_plane_frame(m,plane_tag,caller)
    lc=occ_surface ? something(lc,_model_lc(m)) : 0.0
    if occ_surface
        if dimension==0
            isempty(values) || throw(ArgumentError(
                "$caller: Point parametric coordinates must be empty"))
            return collect(_occ_vertex_reparam_on_face(
                m,plane_tag,surface_geometry,entity_tag,which_dir,lc))
        end
        output=Float64[]
        sizehint!(output,2length(values))
        for parameter in values
            append!(output,_occ_edge_reparam_on_face(
                m,surface_geometry,entity_tag,parameter,which_dir,lc,caller))
        end
        return output
    end
    if dimension==0
        isempty(values) || throw(ArgumentError(
            "$caller: Point parametric coordinates must be empty"))
        coordinate=m.points[entity_tag]
        return collect(_model_plane_parameters(plane,coordinate,caller,1))
    end

    output=Float64[]
    sizehint!(output,2length(values))
    for (index,parameter) in pairs(values)
        coordinate=_model_curve_point(m,entity_tag,parameter,caller,index)
        append!(output,_model_plane_parameters(plane,coordinate,caller,index))
    end
    return output
end

# ---- discrete entity evaluation ------------------------------------------
#
# Parametrized discrete entities (see `create_geometry!`) evaluate through
# piecewise-linear interpolation: curves interpolate along their segments'
# stored parameters, surfaces interpolate inside the element whose parametric
# footprint contains the query point. Every helper resolves a node's
# parameters from the entity record's `node_params` (owned nodes) or
# `aux_params` (nodes owned by boundary entities).

# Parametric coordinates of `node` with respect to `record`'s entity.
function _record_param_of(record::DiscreteEntity,node::UInt64,dim::Int)
    column=findfirst(==(node),record.node_tags)
    if column!==nothing
        size(record.node_params,1)>=dim || return nothing
        return Vector{Float64}(record.node_params[1:dim,column])
    end
    value=get(record.aux_params,node,nothing)
    value===nothing && return nothing
    length(value)>=dim || return nothing
    return value[1:dim]
end

# (corner tags, corner params, corner coords) for one element of `record`.
function _discrete_element_frame(m::GeoModel,record::DiscreteEntity,
                                 msh_type::Int,nodes::AbstractVector{UInt64},
                                 coords::Dict{UInt64,NTuple{3,Float64}},
                                 caller::AbstractString)
    count=msh_family(msh_type)===:qua ? 4 :
          msh_family(msh_type)===:lin ? 2 : 3
    corners=nodes[1:min(count,length(nodes))]
    params=Vector{Vector{Float64}}(undef,length(corners))
    points=Vector{NTuple{3,Float64}}(undef,length(corners))
    dim=msh_dimension(msh_type)
    for (i,node) in enumerate(corners)
        value=_record_param_of(record,node,dim)
        value===nothing && throw(ArgumentError(
            "$caller: discrete entity has no parametrization; " *
            "run mesh.create_geometry first"))
        params[i]=value
        points[i]=get(coords,node,nothing)===nothing ? throw(ArgumentError(
            "$caller: node $node has no coordinates")) : coords[node]
    end
    return corners,params,points
end

# All (params, coords) corner frames of `record`'s dim-`dim` elements. Quads
# split into two corner triangles so parametric location is uniform.
function _discrete_element_frames(m::GeoModel,record::DiscreteEntity,dim::Int,
                                  coords::Dict{UInt64,NTuple{3,Float64}},
                                  caller::AbstractString)
    frames=Tuple{Vector{Vector{Float64}},Vector{NTuple{3,Float64}}}[]
    for (index,msh_type) in enumerate(record.element_types)
        msh_dimension(msh_type)!=dim && continue
        _,params,points=_discrete_element_frame(
            m,record,Int(msh_type),record.element_nodes[index],coords,caller)
        if msh_family(msh_type)===:qua
            push!(frames,([params[1],params[2],params[3]],
                          [points[1],points[2],points[3]]))
            push!(frames,([params[1],params[3],params[4]],
                          [points[1],points[3],points[4]]))
        else
            push!(frames,(params,points))
        end
    end
    return frames
end

# Barycentric coordinates of `p` in triangle (a,b,c) — degenerate triangles
# return nothing.
function _barycentric3(p,a,b,c)
    v0=(b[1]-a[1],b[2]-a[2]);v1=(c[1]-a[1],c[2]-a[2])
    v2=(p[1]-a[1],p[2]-a[2])
    d00=v0[1]*v0[1]+v0[2]*v0[2];d01=v0[1]*v1[1]+v0[2]*v1[2]
    d11=v1[1]*v1[1]+v1[2]*v1[2]
    d20=v2[1]*v0[1]+v2[2]*v0[2];d21=v2[1]*v1[1]+v2[2]*v1[2]
    denom=d00*d11-d01*d01
    denom==0 && return nothing
    v=(d11*d20-d01*d21)/denom
    w=(d00*d21-d01*d20)/denom
    return (1-v-w,v,w)
end

# Closest point of `p` on segment (a,b) → (clamped t, squared distance).
# The mesh-only `BoundaryLayerCurve` chapeau carries no interpolable curve
# upstream (`Cannot interpolate boundary layer curve`) — its geometry is the
# emitted top row stored in `curve_params`, evaluated through
# `_model_curve_part_point` (the producer path, tops included). These helpers
# rebuild that row as a polyline for parametric/projection queries.
function _bl_curve_polyline(m::GeoModel,tag::Int,caller::AbstractString)
    params=get(m.curve_params,tag,nothing)
    (params===nothing || length(params)<2) && throw(ArgumentError(
        "$caller: Curve[$tag] is a BoundaryLayerCurve without an emitted " *
        "row; the top-row producer has not run"))
    us=Float64.(params)
    row=NTuple{3,Float64}[
        _model_curve_part_point(m,tag,u,caller) for u in us]
    return us,row
end

# Nearest-point parameter on the emitted-row polyline.
function _bl_polyline_param(bl_row,q)
    us,row=bl_row
    best=Inf;bestu=us[1]
    for i in 1:length(row)-1
        t,dist=_segment_closest(q,row[i],row[i+1])
        if dist<best
            best=dist
            bestu=us[i]+t*(us[i+1]-us[i])
        end
    end
    return bestu
end

# `boundaryLayerSurface`'s vertex-keyed inverse: `bl_sources` maps each
# emitted top-row position to its source position (the inverted `tops`
# map of a resolved `:boundary_layer` Surface spec). An exact hit returns
# the stored source position; a within-tolerance nearest key that clearly
# dominates the runner-up is accepted for solver-evaluated drift, and a
# genuinely foreign point returns nothing so the caller keeps its generic
# surface inverse. Same key-tolerance contract as `_extrude_bl_row_lookup`.
function _bl_surface_source_point(bl_sources::AbstractDict{
        NTuple{3,Float64},NTuple{3,Float64}},p::NTuple{3,Float64})
    source=get(bl_sources,p,nothing)
    source===nothing || return source
    isempty(bl_sources) && return nothing
    scale=1.0
    for pos in keys(bl_sources)
        scale=max(scale,abs(pos[1]),abs(pos[2]),abs(pos[3]))
    end
    best=nothing;bd=Inf;bd2=Inf
    for (pos,src) in bl_sources
        d=hypot(p[1]-pos[1],p[2]-pos[2],p[3]-pos[3])
        if d<bd
            bd2=bd;bd=d;best=src
        elseif d<bd2
            bd2=d
        end
    end
    bd<=1e-9*scale && return best
    bd<=1e-7*scale && bd<=0.1*bd2 && return best
    return nothing
end

function _segment_closest(p,a,b)
    d=(b[1]-a[1],b[2]-a[2],b[3]-a[3])
    l2=d[1]^2+d[2]^2+d[3]^2
    if l2==0
        return 0.0,(p[1]-a[1])^2+(p[2]-a[2])^2+(p[3]-a[3])^2
    end
    t=((p[1]-a[1])*d[1]+(p[2]-a[2])*d[2]+(p[3]-a[3])*d[3])/l2
    t=clamp(t,0.0,1.0)
    q=(a[1]+t*d[1],a[2]+t*d[2],a[3]+t*d[3])
    return t,(p[1]-q[1])^2+(p[2]-q[2])^2+(p[3]-q[3])^2
end

# Closest point of `p` on triangle (a,b,c) → (barycentric, squared distance).
function _triangle_closest(p,a,b,c)
    ab=(b[1]-a[1],b[2]-a[2],b[3]-a[3])
    ac=(c[1]-a[1],c[2]-a[2],c[3]-a[3])
    ap=(p[1]-a[1],p[2]-a[2],p[3]-a[3])
    d1=ab[1]*ap[1]+ab[2]*ap[2]+ab[3]*ap[3]
    d2=ac[1]*ap[1]+ac[2]*ap[2]+ac[3]*ap[3]
    if d1<=0 && d2<=0
        return (1.0,0.0,0.0),ap[1]^2+ap[2]^2+ap[3]^2
    end
    bp=(p[1]-b[1],p[2]-b[2],p[3]-b[3])
    d3=ab[1]*bp[1]+ab[2]*bp[2]+ab[3]*bp[3]
    d4=ac[1]*bp[1]+ac[2]*bp[2]+ac[3]*bp[3]
    if d3>=0 && d4<=d3
        return (0.0,1.0,0.0),bp[1]^2+bp[2]^2+bp[3]^2
    end
    vc=d1*d4-d3*d2
    if vc<=0 && d1>=0 && d3<=0
        v=d1/(d1-d3)
        q=(a[1]+v*ab[1],a[2]+v*ab[2],a[3]+v*ab[3])
        return (1-v,v,0.0),(p[1]-q[1])^2+(p[2]-q[2])^2+(p[3]-q[3])^2
    end
    cp=(p[1]-c[1],p[2]-c[2],p[3]-c[3])
    d5=ab[1]*cp[1]+ab[2]*cp[2]+ab[3]*cp[3]
    d6=ac[1]*cp[1]+ac[2]*cp[2]+ac[3]*cp[3]
    if d6>=0 && d5<=d6
        return (0.0,0.0,1.0),cp[1]^2+cp[2]^2+cp[3]^2
    end
    vb=d5*d2-d1*d6
    if vb<=0 && d2>=0 && d6<=0
        w=d2/(d2-d6)
        q=(a[1]+w*ac[1],a[2]+w*ac[2],a[3]+w*ac[3])
        return (1-w,0.0,w),(p[1]-q[1])^2+(p[2]-q[2])^2+(p[3]-q[3])^2
    end
    va=d3*d6-d5*d4
    if va<=0 && (d4-d3)>=0 && (d5-d6)>=0
        w=(d4-d3)/((d4-d3)+(d5-d6))
        q=(b[1]+w*(c[1]-b[1]),b[2]+w*(c[2]-b[2]),b[3]+w*(c[3]-b[3]))
        return (0.0,1-w,w),(p[1]-q[1])^2+(p[2]-q[2])^2+(p[3]-q[3])^2
    end
    denom=1/(va+vb+vc)
    v=vb*denom;w=vc*denom
    q=(a[1]+ab[1]*v+ac[1]*w,a[2]+ab[2]*v+ac[2]*w,a[3]+ab[3]*v+ac[3]*w)
    return (1-v-w,v,w),(p[1]-q[1])^2+(p[2]-q[2])^2+(p[3]-q[3])^2
end

# Locate the param-space footprint containing (u,v); falls back to the
# barycentric-clamped nearest triangle when the query lies outside.
function _discrete_surface_locate(frames,u::Float64,v::Float64,
                                  caller::AbstractString)
    isempty(frames) && throw(ArgumentError(
        "$caller: discrete surface has no elements"))
    best=nothing;best_distance=Inf
    for (params,points) in frames
        weights=_barycentric3((u,v),params[1],params[2],params[3])
        weights===nothing && continue
        if all(w->w>=-1e-12,weights)
            return weights,points
        end
        positive=(max(weights[1],0.0),max(weights[2],0.0),max(weights[3],0.0))
        total=positive[1]+positive[2]+positive[3]
        total>0 || continue
        # single assignment (a reassigned `clamped` captured below would be boxed)
        clamped=(positive[1]/total,positive[2]/total,positive[3]/total)
        pu=clamped[1]*params[1][1]+clamped[2]*params[2][1]+clamped[3]*params[3][1]
        pv=clamped[1]*params[1][2]+clamped[2]*params[2][2]+clamped[3]*params[3][2]
        distance=(pu-u)^2+(pv-v)^2
        if distance<best_distance
            best_distance=distance
            best=(clamped,points)
        end
    end
    best===nothing && throw(ArgumentError(
        "$caller: could not locate ($u, $v) on the discrete surface"))
    return best
end

# The elements of a discrete entity with the parameters of their nodes. A Surface
# with a geometry answers from its own tables (`_DiscreteFaceParam`) instead.
function _discrete_eval_setup(m::GeoModel,dimension::Int,tag::Int,
                              caller::AbstractString)
    record=get(m.discrete,(dimension,tag),nothing)
    record===nothing && throw(ArgumentError(
        "$caller: entity ($dimension,$tag) is not discrete"))
    if dimension==1
        geometry=_model_discrete_curve_geometry(m,tag)
        geometry===nothing && throw(ArgumentError(
            "$caller: discrete Curve[$tag] has no geometry; run mesh.create_geometry first"))
        return record,geometry.frames
    end
    coords=_model_record_node_coords(m)
    frames=_discrete_element_frames(m,record,dimension,coords,caller)
    isempty(frames) && throw(ArgumentError(
        "$caller: discrete entity ($dimension,$tag) has no elements"))
    return record,frames
end

# Evaluate the geometry table; inclusive knot ties use its first segment.
function _discrete_curve_frame_index(frames,t)
    0.0<=t<=length(frames) || return 0
    return max(1,ceil(Int,t))
end

function _discrete_curve_point(frames,t::Float64,caller::AbstractString)
    index=_discrete_curve_frame_index(frames,t)
    index==0 && return (0.0,0.0,0.0)
    params,points=frames[index]
    local_t=(t-params[1][1])/(params[2][1]-params[1][1])
    a,b=points[1],points[2]
    return (a[1]+local_t*(b[1]-a[1]),a[2]+local_t*(b[2]-a[2]),a[3]+local_t*(b[3]-a[3]))
end

# Segment direction d(xyz)/dt of the discrete-curve frame containing `t`.
function _discrete_curve_derivative(frames,t::Float64,caller::AbstractString)
    index=_discrete_curve_frame_index(frames,t)
    index==0 && return (0.0,0.0,0.0)
    params,points=frames[index]
    a,b=points[1],points[2];scale=params[2][1]-params[1][1]
    return ((b[1]-a[1])/scale,(b[2]-a[2])/scale,(b[3]-a[3])/scale)
end

# d(xyz)/d(u,v) of the discrete-surface element containing (u,v).
function _discrete_surface_derivative(frames,u::Float64,v::Float64,
                                      caller::AbstractString)
    isempty(frames) && throw(ArgumentError(
        "$caller: discrete surface has no elements"))
    best=nothing;best_distance=Inf
    for (params,points) in frames
        weights=_barycentric3((u,v),params[1],params[2],params[3])
        weights===nothing && continue
        distance=weights[1]<0||weights[2]<0||weights[3]<0 ?
            min(abs.(weights)...) : 0.0
        pu=params[1];pv=params[2];pw=params[3]
        du=(pv[1]-pu[1],pw[1]-pu[1]);dv=(pv[2]-pu[2],pw[2]-pu[2])
        determinant=du[1]*dv[2]-du[2]*dv[1]
        determinant==0 && continue
        pa,pb,pc=points
        ex=(pb[1]-pa[1],pb[2]-pa[2],pb[3]-pa[3])
        ey=(pc[1]-pa[1],pc[2]-pa[2],pc[3]-pa[3])
        # Solve [du; dv] * J = [ex; ey] for J rows (dxyz/du, dxyz/dv).
        det=determinant
        d_du=ntuple(axis->( dv[2]*ex[axis]-dv[1]*ey[axis])/det,3)
        d_dv=ntuple(axis->(-du[2]*ex[axis]+du[1]*ey[axis])/det,3)
        if distance<=best_distance
            best_distance=distance
            best=(d_du,d_dv)
            distance==0 && break
        end
    end
    best===nothing && throw(ArgumentError(
        "$caller: could not differentiate at ($u, $v)"))
    return best
end

# Inverse map on a discrete surface: closest xyz point → stored parameters.
function _discrete_surface_param(frames,point)
    best=(0.0,0.0);best_distance=Inf
    for (params,points) in frames
        weights,dist=_triangle_closest(point,points[1],points[2],points[3])
        if dist<best_distance
            best_distance=dist
            best=(sum(k->weights[k]*params[k][1],1:3),
                  sum(k->weights[k]*params[k][2],1:3))
        end
    end
    return best
end
