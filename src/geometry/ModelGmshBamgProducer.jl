# Mesh.Algorithm=7 on the faces of a model, and Surfaces meshed under a tensor
# field with a bound on the metric length of every edge. The remesher is
# `Mesh2D._bamg_remesh`; here are the metric it reads and what surrounds it.
using ..SizeField: AbstractAnisoField, metric_edge_length,
                   isotropic_metric, GMSH_MAX_SIZE
import ..SizeField: metric_at, field_value, metric_size,
                    _gmsh_metric_intersection, _metric_scale, Metric3
using ..PipelineSupport: pipeline_float, pipeline_limit, PIPELINE_DEFAULT_MAX_NODES

# The point of a chart at (u,v) with the derivatives along u and v.
function _surface_tangents(form::_GmshOCCFirstForm,u::Float64,v::Float64)
    return _occ_surface_d1(form.geometry,u,v)
end
function _surface_tangents(form::_GmshRuledFirstForm,u::Float64,v::Float64)
    point=form.lift(u,v)
    return (point,_ruled_jacobian(form.lift,point,u,v)...)
end
_surface_tangents(form::_DiscreteFaceForm,u::Float64,v::Float64)=
    (_discrete_face_point(form.param,u,v)[1],_discrete_face_first_derivatives(form.param,u,v)...)
_surface_tangents(frame::_GmshNativePlaneFrame,u::Float64,v::Float64)=
    (_surface_metric_lift(frame,u,v),frame.first,frame.second)

# The principal curvatures there: (defined, largest, smallest, directions).
struct _BamgCurvatures{F}
    form::F
    triangle::Bool # the domain of a built-in patch, see `_ruled_principal_curvatures`
end
(curvatures::_BamgCurvatures{<:_GmshOCCFirstForm})(u,v)=
    _occ_surface_curvatures(curvatures.form.geometry,u,v)
(curvatures::_BamgCurvatures{<:_GmshRuledFirstForm})(u,v)=
    _ruled_principal_curvatures(curvatures.form.lift,u,v,curvatures.triangle)
_bamg_curvatures(m,tag,form,caller)=_BamgCurvatures(form,
    form isa _GmshRuledFirstForm && _ruled_triangle_domain(m,tag,caller))
_bamg_curvatures(m,tag,::_GmshNativePlaneFrame,caller)=nothing
_bamg_curvatures(m,tag,form::_DiscreteFaceForm,caller)=
    isempty(form.param.curvatures) ? nothing : _BamgCurvatures(form,false)
(curvatures::_BamgCurvatures{_DiscreteFaceForm})(u,v)=
    (true,_discrete_face_curvatures(curvatures.form.param,Float64(u),Float64(v))...)

# `BGM_MeshMetric` on a face, read in its parameter plane: CTX::lc within Min/Max,
# bounded by the size field, by the curvature of the face and by the callback,
# then scaled by the size factor. Only the first of these is clamped to Min/Max:
# with a field of 0.02 on the unit square Gmsh 4.15.2 makes 5,732 triangles, with
# and without Mesh.MeshSizeMin=0.05.
struct _BamgSurfaceMetric{F,C}
    background::_ModelAlgorithmBackgroundSize
    form::F
    curvatures::C
end
function (metric::_BamgSurfaceMetric)(start,u::Float64,v::Float64)
    background=metric.background;options=background.options
    dimension=background.dimension;tag=background.tag
    point,du,dv=_surface_tangents(metric.form,u,v)
    x,y,z=point
    scale=1/options.lc_factor^2
    field=options.inner_field===nothing ? background.field : options.inner_field
    size::Float64=GMSH_MAX_SIZE
    if field isa AbstractAnisoField
        tensor=metric_at(field,x,y,z,(dimension,tag))
        tensor isa Metric3 || throw(ArgumentError(
            "$(background.caller): metric_at returned $(typeof(tensor)), not Metric3"))
        start=Mesh2D._bamg_bound(start,(scale.*_ruled_metric_pullback(tensor,du,dv))...,u,v)
    elseif options.inner_field!==nothing
        size=_model_field_value(background.query,field,x,y,z,dimension,tag)
    elseif field!==nothing
        size=size_at(field,x,y,z,(dimension,tag))
    end
    if options.from_curvature>0 && metric.curvatures!==nothing
        defined,largest,smallest,first,last=metric.curvatures(u,v)
        if defined
            sizes=(_model_curvature_size(largest,options,dimension,tag),
                _model_curvature_size(smallest,options,dimension,tag))
            options.curvature_isotropic && (sizes=(minimum(sizes),minimum(sizes)))
            weights=scale./sizes.^2
            along=(_b3dot(first,du),_b3dot(last,du));across=(_b3dot(first,dv),_b3dot(last,dv))
            start=Mesh2D._bamg_bound(start,sum(weights.*along.*along),
                sum(weights.*along.*across),sum(weights.*across.*across),u,v)
        end
    end
    options.callback===nothing || (size=_model_algorithm_callback(
        options.callback,dimension,tag,x,y,z,size,background.caller))
    size>0 || (_model_mesh_error(options,
        "Wrong mesh element size lc = $size on entity ($dimension,$tag)");size=GMSH_MAX_SIZE)
    h=min(size*options.lc_factor,_model_algorithm_bounded_size(background,GMSH_MAX_SIZE))
    return Mesh2D._bamg_bound(start,_b3dot(du,du)/h^2,_b3dot(du,dv)/h^2,_b3dot(dv,dv)/h^2,u,v)
end

# How far a tensor Surface may go: the longest edge, and the most nodes and cells.
struct _BamgEdgeBound{F<:AbstractAnisoField}
    field::F
    length::Float64
    nodes::Int
    cells::Int
end

# meshGFaceBamg: replace the interior of the triangulation `T`, whose first rows
# are the nodes of the lines, by the mesh BAMG makes of it, and `trace` with it.
# New vertices are numbered after `limit`.
function _gmsh_bamg_remesh!(m,tag,T,trace,numbers,limit,fixed,form,options,size_field,caller;
                            bound=nothing)
    boundary=sort!(collect(T.seg));internal=sort!(collect(T.internal))
    online=falses(fixed)
    for lines in (boundary,internal),line in lines,row in line
        online[row]=true
    end
    metric=_BamgSurfaceMetric(_ModelAlgorithmBackgroundSize(m,2,tag,options,size_field,caller),
        form,_bamg_curvatures(m,tag,form,caller))
    mesh=Mesh2D._bamg_remesh(T.x,T.y,fixed,boundary,internal,online,metric;
        ratio=options.smooth_ratio,aniso_max=options.aniso_max,
        max_nodes=bound===nothing ? typemax(Int32) : bound.nodes)
    world=resize!(trace.world,fixed)
    place(row)=row<=fixed ? world[row] : trace.lift(mesh.x[row],mesh.y[row])
    if bound!==nothing
        length(mesh.x)<=bound.nodes && count(mesh.inside)<=bound.cells || throw(ArgumentError(
            "$caller: Surface[$tag] needs more than max_nodes or max_triangles"))
        Mesh2D._bamg_shorten!(mesh,(p,q)->metric_edge_length(bound.field,place(p),place(q);
            entity=(2,tag)),bound.length,bound.nodes,bound.cells)
    end
    T,inside=Mesh2D._bamg_triangulation(mesh,boundary,internal)
    born=T.nreal-fixed;cells=count(inside)
    UInt64(born)<=typemax(UInt64)-limit || throw(ArgumentError(
        "$caller: Surface node births exhaust UInt64 labels"))
    UInt64(cells)<=typemax(UInt64)-trace.element_high_water || throw(ArgumentError(
        "$caller: Surface element births exhaust UInt64 labels"))
    append!(world,NTuple{3,Float64}[place(row) for row in fixed+1:T.nreal])
    numbers=vcat(numbers[1:fixed],UInt64[limit+UInt64(k) for k in 1:born])
    slots=length(T.alive)
    trace.triangles=NTuple{3,Int32}[ntuple(k->Mesh2D._vert(T,t,k),3) for t in 1:slots]
    trace.elements=zeros(UInt64,slots)
    for t in 1:slots
        inside[t] && (trace.elements[t]=Mesh2D._gmsh_surface_trace_next_element!(trace))
    end
    # the cells leave the queue in this order
    trace.radii=Float64[slots-t for t in 1:slots]
    return T,(interior=inside,vertex_numbers=numbers,vertex_high_water=limit+UInt64(born))
end

# What every Surface under a tensor field must be.
function _metric_surface_admit(m,tag,caller)
    haskey(m.surfaces,tag) || throw(ArgumentError("$caller: unknown Surface[$tag]"))
    _surface_type(m,tag)===:plane || throw(ArgumentError("$caller: requires a planar Surface"))
    haskey(m.meshing.transfinite_surfaces,tag) && throw(ArgumentError(
        "$caller: transfinite Surface construction is not supported"))
    _extrude_gate(m,2,tag)===nothing || throw(ArgumentError(
        "$caller: extruded Surface construction is not supported"))
    curves=_metric_surface_lower_curves(m,tag,caller)
    any(curve->_curve_type(m,curve) in (:degenerate,:boundary_layer),curves) && throw(
        ArgumentError("$caller: requires geometric boundary Curves"))
    any(constraint->constraint.dim==2 && abs(Int(constraint.slave_entity))==tag ||
        constraint.dim==1 && abs(Int(constraint.slave_entity)) in curves,
        model_periodic_constraints(m)) && throw(ArgumentError(
        "$caller: a periodic slave requires the ordinary owned copy producer"))
    _model_surface_plane(m,tag,caller)
    return nothing
end
function _metric_surface_lower_curves(m,tag,caller)
    _,embedded=_model_surface_embedding_tags(m,tag,caller)
    return union(_gmsh_native_surface_curves(m,tag),embedded)
end

# `field` with every length multiplied by √factor.
struct _MetricScaledAniso{F<:AbstractAnisoField} <: AbstractAnisoField
    input::F
    factor::Float64
end
metric_at(field::_MetricScaledAniso,x,y,z)=
    _metric_scale(metric_at(field.input,x,y,z),field.factor)
metric_at(field::_MetricScaledAniso,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=
    _metric_scale(metric_at(field.input,x,y,z,entity),field.factor)
field_value(field::_MetricScaledAniso,x,y,z)=metric_size(metric_at(field,x,y,z))
field_value(field::_MetricScaledAniso,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=metric_size(metric_at(field,x,y,z,entity))

# Mesh the Curves of the Surface and halve their cells longer than `target`.
# A transfinite Curve keeps its cells.
function _metric_surface_curves!(m,tag,field,target,options,high_water,caller)
    input,limit=_gmsh_native_surface_lower_input(m,options,nothing,high_water,caller)
    changed=false
    for curve in _metric_surface_lower_curves(m,tag,caller)
        haskey(m.meshing.transfinite_curves,curve) && continue
        parameters=m.curve_params[curve]
        at(t)=_model_curve_point(m,curve,t,caller)
        refined=[first(parameters)]
        todo=reverse(parameters[2:end])
        while !isempty(todo)
            a=last(refined);b=last(todo);middle=a+(b-a)/2
            if metric_edge_length(field,at(a),at(b);entity=(2,tag))>target
                a<middle<b || throw(ArgumentError("$caller: max_metric_edge is below " *
                    "the resolution of Curve[$curve]"))
                push!(todo,middle)
            else
                push!(refined,pop!(todo))
            end
        end
        length(refined)==length(parameters) || (m.curve_params[curve]=refined;changed=true)
    end
    return changed ? _gmsh_native_surface_lower_input(m,options,nothing,high_water,caller) :
        (input,limit)
end

"""
    mesh_model_surface(model, tag, field::AbstractAnisoField;
                       max_metric_edge=1.0, max_nodes=10_000_000,
                       max_triangles=20_000_000) -> Mesh

Mesh a planar Surface under a tensor field, so that every edge satisfies
`metric_edge_length(field,a,b)<=max_metric_edge`: the metric length read at both
ends and at the middle. The mesh is made by the method of `Mesh.Algorithm=7`,
BAMG, with the field scaled to that length; edges still too long are then halved.

The field is used as it is given; the size factor and the size limits of the model
do not apply to it. Curves without a mesh are meshed under the field. Curves that
have one, or are transfinite, keep it and must satisfy the bound. Holes, embedded
Points and Curves, curved boundaries and recombination are supported (with
recombination, the bound holds for the triangles before it). Transfinite and
extruded Surfaces and periodic slaves are refused. The model is not changed.
"""
function mesh_model_surface(m::GeoModel,tag::Integer,field::AbstractAnisoField;
        max_metric_edge=1.0,max_nodes=PIPELINE_DEFAULT_MAX_NODES,max_triangles=20_000_000,
        _mesh_input=nothing,_mesh1d_options=nothing,_mesh_node_high_water=nothing,
        _mesh_element_high_water=UInt64(0),_return_surface_production=false)
    caller="mesh_model_surface tensor metric"
    target=pipeline_float(max_metric_edge,caller,"max_metric_edge")
    target>0 || throw(ArgumentError("$caller: max_metric_edge must be positive"))
    nodes=pipeline_limit(max_nodes,caller,"max_nodes",typemax(Int32))
    cells=pipeline_limit(max_triangles,caller,"max_triangles",typemax(Int32)÷2)
    t=_tag(tag,caller,2);_metric_surface_admit(m,t,caller)
    working=_model_mesh_transaction_copy(m)
    working.meshing.algorithm_2d=7
    opaque=opaque_field(field)
    # BAMG leaves edges up to the length 1.5
    options=_mesh1d_options_with(_model_algorithm_size_options(working,_mesh1d_options,caller);
        inner_field=_MetricScaledAniso(opaque,(1.5/target)^2),lc_factor=1.0,lc_min=0.0,
        lc_max=GMSH_MAX_SIZE,from_curvature=0.0,callback=nothing)
    input,limit=_mesh_input===nothing ?
        _metric_surface_curves!(working,t,opaque,target,options,_mesh_node_high_water,caller) :
        (_mesh_input,_mesh_node_high_water)
    product=_gmsh_native_initial_surface(working,t,options,input,limit,caller;algorithm=7,
        element_high_water=_mesh_element_high_water,
        edge_bound=_BamgEdgeBound(opaque,target,nodes,cells))
    length(product.node_tags)<=nodes && length(product.element_tags)<=cells || throw(
        ArgumentError("$caller: Surface[$t] needs more than max_nodes or max_triangles"))
    product=_gmsh_native_builtin_plane_orientation(working,t,product,caller)
    return _return_surface_production ? product : product.mesh
end
