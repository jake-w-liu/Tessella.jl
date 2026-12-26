# CTX::lc is owned by the API session, independently of any model or mesh.
const NATIVE_CONTEXT_LC=Ref{Float64}(1.0)
const NATIVE_CONTEXT_FORCED_BBOX=Ref{Bool}(false)

import ..Model

# The geometries that Points can lie on, by tag. All models share them, and removing
# one model forgets them all, as in Gmsh.
const SESSION_GEOMETRIES=Dict{Int,Model._ModelGeometry}()

function _reset_native_context_locked!()
    empty!(SESSION_GEOMETRIES)
    NATIVE_CONTEXT_LC[]=1.0
    NATIVE_CONTEXT_FORCED_BBOX[]=false
    return nothing
end

function _synchronize_native_context_locked!(m::GeoModel)
    NATIVE_CONTEXT_FORCED_BBOX[] && return nothing
    NATIVE_CONTEXT_LC[]=Model._model_mesh_lc(
        m,OPTIONS["Geometry.Tolerance"],"API.model.synchronize")
    return nothing
end

function _synchronize_native_context()
    return lock(STATE_LOCK) do
        model=_model_locked()
        before=LAST_MESH[]===nothing ? nothing : _geometry_state(model)
        Model._native_geo_kernel_synchronize!(model;
            context_lc=NATIVE_CONTEXT_LC[],geometry_tolerance=OPTIONS["Geometry.Tolerance"])
        _synchronize_native_context_locked!(model)
        delete!(GEO_UNSYNCHRONIZED,model)
        # A mesh of an unchanged geometry stays. The groups that were waiting
        # for this call are now part of the model.
        before===nothing || isequal(before,_geometry_state(model)) ? _renew_mesh_groups_locked!() :
            _replace_mesh_cache_locked!(nothing;preserve_source_inputs=true)
        nothing
    end
end

# Whether the built-in kernel has no such entity. Gmsh passes over it, and its
# tutorial t6 names such a Curve. Here a warning says so.
function _native_geo_absent_locked(m::GeoModel,dim,tag)
    d=_whole(dim);t=_whole(tag)
    d isa Integer && t isa Integer && 0<=d<=3 && t!=0 || return false
    kernel=m.meshing.native_geo_kernel;entity=abs(Int(t))
    known=d==0 ? haskey(kernel.points,entity) : d==1 ? haskey(kernel.curves,entity) :
        Model._native_geo_known(m,kernel,Int(d),entity)
    known && return false
    _native_diagnostic_emit_locked(:warning,
        "The built-in kernel has no $(("Point","Curve","Surface","Volume")[d+1]) $t to set a mesh constraint on")
    return true
end

function _set_native_geo_transfinite_curve(tag,num_nodes,mesh_type="Progression",coef=1.0)
    return lock(STATE_LOCK) do
        _native_geo_absent_locked(_model_locked(),1,tag) && return nothing
        Model._native_geo_kernel_set_transfinite_curve!(
            _model_locked(),tag,num_nodes,mesh_type,coef)
    end
end

function _add_native_geo_point(x,y,z;meshSize=0.0,tag=-1)
    return lock(STATE_LOCK) do
        scale=OPTIONS["Geometry.ScalingFactor"]
        scale==1 || ((x,y,z,meshSize)=scale .* (x,y,z,meshSize))
        Model._native_geo_kernel_add_point!(_model_locked(),x,y,z,meshSize,tag)
    end
end
function _add_native_geometry(kind,numbers,strings,tag)
    caller="API.model.geo.add_geometry"
    requested=Model._mesh_attr_positive_int(tag,caller,"tag")
    sphere=kind in ("Sphere","PolarSphere")
    sphere || kind=="ParametricSurface" || throw(ArgumentError("$caller: unknown geometry '$kind'"))
    sphere && length(numbers)!=4 && throw(ArgumentError(
        "$caller: a $kind needs 4 numbers, its center and its radius"))
    sphere || length(strings)==3 || throw(ArgumentError(
        "$caller: a ParametricSurface needs 3 strings, the coordinates as expressions of u and v"))
    geometry=if sphere
        values=ntuple(i->Model._finite_scalar(numbers[i],caller,"number $i"),4)
        (kind=="Sphere" ? Model._geometry_sphere : Model._geometry_polar_sphere)(values[1:3],values[4])
    else
        Model._geometry_parametric(ntuple(i->String(strings[i]),3),caller)
    end
    return lock(STATE_LOCK) do
        _model_locked()
        assigned=requested<0 ? maximum(keys(SESSION_GEOMETRIES);init=0)+1 : requested
        haskey(SESSION_GEOMETRIES,assigned) && throw(ArgumentError(
            "$caller: geometry $assigned already exists"))
        SESSION_GEOMETRIES[assigned]=geometry
        assigned
    end
end

# `z` is there for the signature only: a place on a geometry has two coordinates.
function _add_native_geo_point_on_geometry(geometry,x,y,z,size,tag)
    caller="API.model.geo.add_point_on_geometry"
    return lock(STATE_LOCK) do
        surface=get(SESSION_GEOMETRIES,geometry,nothing)
        surface===nothing && throw(ArgumentError("$caller: geometry $geometry does not exist"))
        scale=OPTIONS["Geometry.ScalingFactor"]
        Model._native_geo_kernel_add_point_on_geometry!(_model_locked(),surface,
            scale*x,scale*y,scale*size,tag)
    end
end

function _add_native_geo_line(first,last;tag=-1)
    return lock(STATE_LOCK) do
        Model._native_geo_kernel_add_line!(_model_locked(),first,last,tag)
    end
end
function _add_native_geo_circle_arc(first,center,last;tag=-1,normal=nothing)
    return lock(STATE_LOCK) do
        Model._native_geo_kernel_add_circle_arc!(_model_locked(),first,center,last,tag,normal)
    end
end
function _add_native_geo_curve_loop(curves;tag=-1,reorient=false)
    return lock(STATE_LOCK) do
        Model._native_geo_kernel_add_curve_loop!(_model_locked(),curves,tag,reorient)
    end
end
function _add_native_geo_plane_surface(loops;tag=-1)
    return lock(STATE_LOCK) do
        Model._native_geo_kernel_add_surface!(_model_locked(),loops,tag)
    end
end

# Built-in GEO sweeps (`geo.extrude`/`revolve`/`twist`/`extrudeBoundaryLayer`)
# act on GEO internals. The buffered kernel is published to the model first,
# the sweep runs on the model exactly like the `.geo` `Extrude` statement, and
# the kernel takes over the result. Returns Gmsh's `outDimTags`.
function _native_geo_dim_tags(dim_tags,caller)
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dimTags must be a vector of (dim, tag) pairs"))
    out=NTuple{2,Int}[]
    for entry in dim_tags
        pair=entry isa Pair ? (first(entry),last(entry)) :
            ((entry isa Tuple || entry isa AbstractVector) && length(entry)==2) ?
            (entry[1],entry[2]) : throw(ArgumentError(
                "$caller: each dimTags entry must be a (dim, tag) pair"))
        all(value->value isa Integer && !(value isa Bool),pair) || throw(ArgumentError(
            "$caller: dimTags entries must be integers"))
        push!(out,(Int(pair[1]),Int(pair[2])))
    end
    return out
end

# A boundary query returns signed Points and Curves. The sign of a Curve is its
# direction, which matters to copies and sweeps only.
_native_geo_unsigned(entities,highest=1)=
    NTuple{2,Int}[(dim,dim<=highest ? abs(tag) : tag) for (dim,tag) in entities]

function _native_geo_copy_settings_locked!(m::GeoModel)
    m.old_newreg=!iszero(OPTIONS["Geometry.OldNewReg"])
    m.meshing.copy_method=!iszero(OPTIONS["Geometry.CopyMeshingMethod"])
    return nothing
end

# Sweeps, copies and other edits work on the model itself. The entities that they or the
# declarations before them bring into it are listed only after the next synchronize.
const GEO_UNSYNCHRONIZED=WeakKeyDict{GeoModel,Set{Tuple{Int,Int}}}()
const _GEO_LISTED_BEFORE=Ref(Set{Tuple{Int,Int}}())

_native_geo_hide_new!(m::GeoModel)=union!(get!(()->Set{Tuple{Int,Int}}(),GEO_UNSYNCHRONIZED,m),
    setdiff(Model.model_entities(m),_GEO_LISTED_BEFORE[]))
function _native_geo_listed(m::GeoModel,entities)
    hidden=get(GEO_UNSYNCHRONIZED,m,nothing)
    return hidden===nothing || isempty(hidden) ? entities : filter(!in(hidden),entities)
end

function _native_geo_publish_locked!(m::GeoModel;attributes::Bool=true)
    _GEO_LISTED_BEFORE[]=Set{Tuple{Int,Int}}(Model.model_entities(m))
    _native_geo_copy_settings_locked!(m)
    Model._native_geo_kernel_synchronize!(m;attributes,
        context_lc=NATIVE_CONTEXT_LC[],geometry_tolerance=OPTIONS["Geometry.Tolerance"])
    # An edit numbers its results after the kernel's counters, `setMaxTag` included.
    k=m.meshing.native_geo_kernel
    m.next_tag .= max.(m.next_tag,(k.point_max,k.curve_max,k.surface_max,k.volume_max))
    _native_geo_hide_new!(m)
    return nothing
end

function _native_geo_copy(dim_tags)
    caller="API.model.geo.copy"
    entities=_native_geo_unsigned(_native_geo_dim_tags(dim_tags,caller),0)
    return _session_call() do
        m=_model_locked()
        _native_geo_copy_settings_locked!(m)
        Model._native_geo_kernel_stages_copy(m,entities) ?
            Model._native_geo_kernel_copy!(m,entities,caller) :
            _native_geo_edit(m->Model.duplicate_entities!(m,entities;caller))
    end
end

function _native_geo_edited_locked!(m::GeoModel)
    _native_geo_hide_new!(m)
    Model._native_geo_kernel_adopt!(m)
    _synchronize_native_context_locked!(m)
    _replace_mesh_cache_locked!(nothing;preserve_source_inputs=true)
    return nothing
end

# An edit of the declared entities, done on the model as the `.geo` statement of
# the same name does it.
function _native_geo_edit(edit)
    return _session_call() do
        m=_model_locked()
        _native_geo_publish_locked!(m)
        result=edit(m)
        _native_geo_edited_locked!(m)
        result
    end
end

_native_geo_auto_coherence()=Int(OPTIONS["Geometry.AutoCoherence"])

function _native_geo_transform(dim_tags,transform,caller)
    entities=_native_geo_unsigned(_native_geo_dim_tags(dim_tags,caller))
    _native_geo_edit(m->Model.transform_entities!(m,transform,entities;caller,
        auto_coherence=_native_geo_auto_coherence()))
    return nothing
end

function _native_geo_split_curve(curve,points)
    caller="API.model.geo.split_curve"
    tag=Model._mesh_attr_positive_int(curve,caller,"curve tag")
    breaks=Int[Model._mesh_attr_positive_int(point,caller,"point tag") for point in points]
    return _native_geo_edit(m->Model.split_curve!(m,tag,breaks;caller))
end

function _native_geo_compound_curve(curves,intervals,kind,tag,caller)
    members=Int[Model._mesh_attr_positive_int(curve,caller,"curve tag") for curve in curves]
    count=Model._mesh_attr_positive_int(intervals,caller,"numIntervals")
    requested=Model._mesh_attr_positive_int(tag,caller,"tag")
    return _native_geo_edit() do m
        kernel=m.meshing.native_geo_kernel
        requested>=0 && haskey(kernel.curves,requested) && throw(ArgumentError(
            "$caller: built-in GEO Curve[$requested] already exists"))
        Model.compound_curve!(m,members,count,kind,
            requested<0 ? kernel.curve_max+1 : requested;caller)
    end
end

function _native_geo_remove(dim_tags,recursive=false)
    caller="API.model.geo.remove"
    recursive=_flag(recursive,caller,"recursive")
    entities=_native_geo_dim_tags(dim_tags,caller)
    all(entity->0<=entity[1]<=3,entities) || throw(ArgumentError(
        "$caller: dimensions must be 0, 1, 2 or 3"))
    _native_geo_edit(m->Model._geo_delete_entities!(m,entities;recursive))
    return nothing
end

function _native_geo_sweep(kind::Symbol,dim_tags,arguments;numElements=Int[],
                           heights=Float64[],recombine=false,caller)
    entities=_native_geo_dim_tags(dim_tags,caller)
    return _session_call() do
        m=_model_locked()
        _native_geo_publish_locked!(m)
        # Without layers the record of the sweep is still what evaluates the swept
        # Surfaces, so it goes along with empty ones.
        params=something(Model._model_occ_sweep_mesh_params(numElements,heights,recombine,caller),
            GeoExec._GEO_EXTRUDE_PARAMS)
        dims=Int[]
        settings=(;params,caller,out_dims=dims,
            return_lateral=!iszero(OPTIONS["Geometry.ExtrudeReturnLateralEntities"]),
            auto_coherence=_native_geo_auto_coherence())
        tags=if kind===:translate
            Model.extrude_entities!(m,entities,Float64.(Tuple(arguments));settings...)
        elseif kind===:rotate
            x,y,z,ax,ay,az,angle=arguments
            Model.revolve_entities!(m,entities,(ax,ay,az),(x,y,z),angle;settings...)
        else
            x,y,z,dx,dy,dz,ax,ay,az,angle=arguments
            Model.twist_entities!(m,entities,(ax,ay,az),(x,y,z),(dx,dy,dz),angle;
                spline_points=Int(OPTIONS["Geometry.ExtrudeSplinePoints"]),settings...)
        end
        _native_geo_edited_locked!(m)
        NTuple{2,Int}[(dims[k],Int(tags[k])) for k in eachindex(tags)]
    end
end

function _native_geo_extrude_boundary_layer(dim_tags,numElements=[1],heights=Float64[],
                                            recombine=false,second=false,viewIndex=-1)
    caller="API.model.geo.extrude_boundary_layer"
    entities=_native_geo_dim_tags(dim_tags,caller)
    recombine=_flag(recombine,caller,"recombine")
    second=_flag(second,caller,"second")
    viewIndex isa Integer || throw(ArgumentError("$caller: viewIndex must be an integer"))
    layers=Int[]
    for value in numElements
        e=_whole(value)
        (e isa Integer && !(e isa Bool) && e>0) || throw(ArgumentError(
            "$caller: numElements entries must be positive integers"))
        push!(layers,Int(e))
    end
    isempty(layers) && throw(ArgumentError("$caller: numElements must not be empty"))
    # Boundary-layer heights are absolute layer thicknesses (upstream keeps
    # them verbatim, unlike the normalized sweep heights).
    hs=isempty(heights) ? Float64[j/length(layers) for j in 1:length(layers)] :
        Float64[Model._finite_scalar(h,caller,"heights entry") for h in heights]
    length(hs)==length(layers) || throw(ArgumentError(
        "$caller: heights must have one entry per numElements layer"))
    params=(layers=layers,heights=hs,scale_last=false,recombine=recombine,
            quad_to_tri=:none,recomb_laterals=false)
    return _session_call() do
        m=_model_locked()
        _native_geo_publish_locked!(m)
        context=GeoExec._GeoNumericContext()
        context.native_context_lc=NATIVE_CONTEXT_LC[]
        IO._geo_set_options!(context,OPTIONS)
        blmeta=(boundary_layer_index=second ? 1 : 0,view_index=Int(viewIndex))
        dims=Int[]
        tags=GeoExec._geo_boundary_layer_extrude!(m,entities,params,blmeta,context,caller;
            out_dims=dims)
        out=NTuple{2,Int}[(dims[k],Int(tags[k])) for k in eachindex(tags)]
        _native_geo_edited_locked!(m)
        out
    end
end

# `geo.mesh.*` attributes. The call checks its arguments on the model, for which the
# kernel is published first. The attribute itself is the kernel's, and the model gets it
# when it is synchronized.
function _native_geo_mesh_attribute(set,name::Symbol,dim,tag)
    return lock(STATE_LOCK) do
        m=_model_locked()
        _native_geo_absent_locked(m,dim,tag) && return nothing
        _native_geo_publish_locked!(m;attributes=false)
        if dim isa Integer && tag isa Integer && dim in 1:3 && name in Model._GEO_ATTRIBUTES[dim]
            Model._geo_declare_attribute!(set,m,name,Int(dim),Int(tag))
        else
            set(m)
        end
        _synchronize_native_context_locked!(m)
        nothing
    end
end

function _native_geo_set_size(dim_tags,size)
    caller="API.model.geo.mesh.set_size"
    entities=_native_geo_dim_tags(dim_tags,caller)
    value=Model._mesh_attr_finite(size,caller,"size")
    all(entity->entity[1]==0,entities) || throw(ArgumentError(
        "$caller: only Points of the built-in kernel take a mesh size"))
    lock(STATE_LOCK) do
        kernel=_model_locked().meshing.native_geo_kernel
        for (_,tag) in entities
            _native_geo_absent_locked(_model_locked(),0,tag) && continue
            record=get(kernel.points,tag,nothing)
            record===nothing && throw(ArgumentError(
                "$caller: unknown built-in GEO Point[$tag]"))
            kernel.points[tag]=(record[1],record[2],record[3],value)
        end
    end
    return nothing
end
