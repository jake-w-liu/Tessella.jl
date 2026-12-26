# Built-in GEO owns CAD identities and declared Curve constraints independently
# of the synchronized GModel. API retags and live mesh setters do not rewrite them.
function _native_geo_kernel_admit_point!(m::GeoModel,tag::Int)
    coordinate=m.points[tag]
    m.meshing.native_geo_kernel.points[tag]=(
        coordinate[1],coordinate[2],coordinate[3],get(m.point_size,tag,0.0))
    m.meshing.native_geo_kernel.point_max=max(m.meshing.native_geo_kernel.point_max,tag)
    delete!(m.meshing.native_geo_kernel.point_aliases,tag)
    return nothing
end

function _native_geo_kernel_admit_curve!(m::GeoModel,tag::Int)
    kernel=m.meshing.native_geo_kernel
    endpoints=m.curves[tag]
    controls=get(m.curve_control_points,tag,nothing)
    ids=controls===nothing ? collect(endpoints) : controls
    # A Curve in another kernel has no built-in Vertex records.
    all(point->haskey(kernel.points,get(kernel.point_aliases,point,point)),ids) ||
        return nothing
    geometry=get(m.curve_geometry,tag,nothing)
    if geometry!==nothing && haskey(geometry,:occ)
        # The copy of a Curve of OpenCASCADE on a layer is a Curve of this kernel. It has
        # no geometry of its own.
        get(m.curve_types,tag,:line)===:boundary_layer || return nothing
        geometry=nothing
    end
    ends=ntuple(axis->get(kernel.point_aliases,endpoints[axis],endpoints[axis]),2)
    bound_controls=controls===nothing ? nothing :
        Int[get(kernel.point_aliases,point,point) for point in controls]
    kernel.curves[tag]=_ModelNativeGeoCurve(
        ends,bound_controls,get(m.curve_types,tag,:line),deepcopy(geometry))
    kernel.curve_max=max(kernel.curve_max,tag)
    delete!(kernel.curve_aliases,tag)
    return nothing
end

# Whether an entity of the model is a built-in one: neither OpenCASCADE's nor a
# discrete one.
function _native_geo_owns(m::GeoModel,dim::Int,tag::Int)
    occ=m.occ_kernel;key=(dim,tag)
    (haskey(occ.bindings,key) || key in occ.unbound || key in occ.removed ||
        haskey(m.discrete,key)) && return false
    dim==0 && return !haskey(occ.mirrored_points,tag)
    dim==1 && return !haskey(get(m.curve_geometry,tag,(;)),:occ) ||
        get(m.curve_types,tag,:line)===:boundary_layer
    if dim==2
        geometry=get(m.surface_geometry,tag,nothing)
        return geometry===nothing || haskey(geometry,:sphere_center) || haskey(geometry,:geometry)
    end
    return true
end

# The tables of meshing attributes that a built-in Curve, Surface or Volume takes back
# from its declaration. Transfinite Curves have their own table in the kernel.
const _GEO_ATTRIBUTES=((:reverse,),
    (:transfinite_surfaces,:recombine,:smoothing,:reverse,:algorithm,:size_from_boundary),
    (:transfinite_volumes,:recombine))

_geo_attribute_key(name::Symbol,dim::Int,tag::Int)=
    name===:transfinite_surfaces || name===:transfinite_volumes ? tag : (dim,tag)
_geo_attribute(m::GeoModel,name::Symbol,dim::Int,tag::Int)=
    get(getfield(m.meshing,name),_geo_attribute_key(name,dim,tag),nothing)
function _geo_attribute!(m::GeoModel,name::Symbol,dim::Int,tag::Int,value)
    values=getfield(m.meshing,name);key=_geo_attribute_key(name,dim,tag)
    value===nothing ? delete!(values,key) : (values[key]=value)
    return nothing
end

# `gmshEdge`, `gmshFace` and `gmshRegion::resetMeshAttributes`. The number of smoothing
# steps comes back only with a transfinite declaration.
function _geo_reset_attributes!(m::GeoModel,dim::Int,tag::Int)
    dim==0 && return nothing
    k=m.meshing.native_geo_kernel
    aliases=dim==1 ? k.curve_aliases : k.surface_aliases
    origin=dim==3 ? tag : get(aliases,tag,tag)
    for name in _GEO_ATTRIBUTES[dim]
        name===:smoothing && !haskey(k.attributes,(:transfinite_surfaces,dim,origin)) && continue
        _geo_attribute!(m,name,dim,tag,get(k.attributes,(name,dim,origin),nothing))
    end
    if dim==1
        law=get(k.transfinite_curves,origin,nothing)
        law===nothing ? delete!(m.meshing.transfinite_curves,tag) :
            (m.meshing.transfinite_curves[tag]=law)
    end
    return nothing
end

# The entities with an attribute in the model or a declared one. `setTag` leaves the
# declaration at the first tag.
function _geo_attributed(m::GeoModel)
    k=m.meshing.native_geo_kernel
    now=Dict((dim,origin)=>(dim,tag) for (dim,aliases) in ((1,k.curve_aliases),(2,k.surface_aliases))
        for (tag,origin) in aliases)
    result=Set(get(now,(dim,tag),(dim,tag)) for (_,dim,tag) in keys(k.attributes))
    for dim in 1:3,name in _GEO_ATTRIBUTES[dim],key in keys(getfield(m.meshing,name))
        entity=key isa Tuple ? key : (dim,key)
        entity[1]==dim && push!(result,entity)
    end
    return filter!(((dim,tag),)->_model_entity_known(m,dim,tag) && _native_geo_owns(m,dim,tag),result)
end

# What scripts and edits left on the built-in entities is declared.
function _geo_declare_attributes!(m::GeoModel)
    declared=m.meshing.native_geo_kernel.attributes
    entities=_geo_attributed(m)
    empty!(declared)
    for (dim,tag) in entities,name in _GEO_ATTRIBUTES[dim]
        value=_geo_attribute(m,name,dim,tag)
        value===nothing || (declared[(name,dim,tag)]=value)
    end
    return nothing
end

# One attribute of the kernel by the call `set` that gives it to the model, which keeps
# what it had.
function _geo_declare_attribute!(set,m::GeoModel,name::Symbol,dim::Int,tag::Int)
    before=_geo_attribute(m,name,dim,tag)
    set(m)
    value=_geo_attribute(m,name,dim,tag)
    declared=m.meshing.native_geo_kernel.attributes
    value===nothing ? delete!(declared,(name,dim,tag)) : (declared[(name,dim,tag)]=value)
    _geo_attribute!(m,name,dim,tag,before)
    return nothing
end

# Declarations that the next synchronization would still bring into the model.
function _native_geo_kernel_pending(m::GeoModel)
    k=m.meshing.native_geo_kernel
    return !isempty(k.surface_loops) || !isempty(k.volumes) || !isempty(k.pending_physicals) ||
        !isempty(k.cleared_physicals) || !isempty(k.point_aliases) || !isempty(k.curve_aliases) ||
        !isempty(k.surface_aliases) || any(t->!haskey(m.points,t),keys(k.points)) ||
        any(t->!haskey(m.curves,t),keys(k.curves)) || any(t->!haskey(m.loops,t),keys(k.curve_loops)) ||
        any(t->!haskey(m.surfaces,t),keys(k.surface_wires)) ||
        any(t->!haskey(m.surfaces,t),keys(k.copied_surfaces))
end

# Scripts, sweeps, transformations and merges change the built-in entities of the
# model itself. Afterwards the kernel declares what the model has, so that later
# declarations number and connect to it and the next synchronization keeps it.
function _native_geo_kernel_adopt!(m::GeoModel)
    k=m.meshing.native_geo_kernel
    removed=Tuple{Int,Int}[]
    for tag in keys(k.points); haskey(m.points,tag) || push!(removed,(0,tag)); end
    for tag in keys(k.curves); haskey(m.curves,tag) || push!(removed,(1,tag)); end
    for tag in Iterators.flatten((keys(k.surface_wires),keys(k.copied_surfaces)))
        haskey(m.surfaces,tag) || push!(removed,(2,tag))
    end
    # The largest first: each counter falls to the largest tag that is left.
    isempty(removed) || _native_geo_kernel_forget!(m,sort!(removed;rev=true))
    filter!(((tag,_),)->haskey(m.loops,tag) && !(tag in m.derived_loops),k.curve_loops)
    largest=zeros(Int,4)
    for (tag,p) in m.points
        _native_geo_owns(m,0,tag) || continue
        largest[1]=max(largest[1],tag)
        record=(p[1],p[2],p[3],get(m.point_size,tag,0.0))
        get(k.points,tag,nothing)===record || _native_geo_kernel_admit_point!(m,tag)
    end
    for (tag,ends) in m.curves
        _native_geo_owns(m,1,tag) || continue
        largest[2]=max(largest[2],tag)
        record=get(k.curves,tag,nothing)
        if record===nothing || record.endpoints!=ends ||
                record.controls!=get(m.curve_control_points,tag,nothing) ||
                record.kind!==get(m.curve_types,tag,:line) ||
                record.kind===:on_geometry && record.geometry!=m.curve_geometry[tag]
            _native_geo_kernel_admit_curve!(m,tag)
            law=record===nothing ? get(m.meshing.transfinite_curves,tag,nothing) : nothing
            law===nothing || _native_geo_kernel_declare_transfinite!(m,tag,law)
        end
    end
    for (tag,curves) in m.loops
        (tag in m.derived_loops || tag in m.occ_kernel.face_loops ||
            haskey(m.occ_kernel.bindings,(-1,tag)) ||
            !all(c->haskey(k.curves,abs(c)) || haskey(m.discrete,(1,abs(c))),curves)) && continue
        get(k.curve_loops,tag,nothing)==curves || (k.curve_loops[tag]=copy(curves))
        k.loop_max=max(k.loop_max,tag)
    end
    for (tag,loops) in m.surfaces
        _native_geo_owns(m,2,tag) || continue
        largest[3]=max(largest[3],tag)
        haskey(k.surface_wires,tag) && continue
        # A statement with an unknown loop leaves a Surface without it.
        boundary=[m.loops[loop] for loop in loops if haskey(m.loops,loop)]
        get(k.copied_surfaces,tag,nothing)==boundary ||
            (k.copied_surfaces[tag]=copy.(boundary))
        record=get(m.surface_geometry,tag,(;))
        get(record,:declared,_surface_type(m,tag))===:plane ||
            (k.filling_centers[tag]=get(record,:sphere_center,-1))
    end
    for tag in keys(m.volumes)
        _native_geo_owns(m,3,tag) && (largest[4]=max(largest[4],tag))
    end
    # The model counted along, and back after a merge. Its counters are the kernel's
    # unless OpenCASCADE or discrete entities have a share in them.
    alone=isempty(m.occ_kernel.bindings) && isempty(m.occ_kernel.unbound) && isempty(m.discrete)
    counter(d,current)=max(largest[d],alone ? m.next_tag[d] : current)
    k.point_max=counter(1,k.point_max)
    k.curve_max=counter(2,k.curve_max)
    k.surface_max=counter(3,k.surface_max)
    k.volume_max=counter(4,k.volume_max)
    imported=Set(values(m.occ_kernel.shell_loops))
    for tag in keys(m.surface_loops)
        tag in m.derived_surface_loops || tag in imported || (k.shell_max=max(k.shell_max,tag))
    end
    _geo_declare_attributes!(m)
    return nothing
end

function _native_geo_kernel_declare_transfinite!(m::GeoModel,tag::Int,spec)
    kernel=m.meshing.native_geo_kernel
    haskey(kernel.curves,tag) || return nothing
    kernel.transfinite_curves[tag]=spec
    return nothing
end

function _native_geo_kernel_set_transfinite_curve!(
    m::GeoModel,tag,num_nodes,mesh_type="Progression",coef=1.0)
    caller="API.model.geo.mesh.set_transfinite_curve"
    requested=_mesh_attr_positive_int(tag,caller,"tag")
    count=max(2,_mesh_attr_positive_int(num_nodes,caller,"num_nodes"))
    mesh_type isa AbstractString || throw(ArgumentError(
        "$caller: mesh_type must be a string"))
    kind=mesh_type=="Bump" ? :bump : mesh_type=="Beta" ? :beta : :progression
    coefficient=_mesh_attr_finite(coef,caller,"coef")
    spec=(num_nodes=count,kind=kind,coef=abs(coefficient),reversed=coefficient<0)
    kernel=m.meshing.native_geo_kernel
    if requested==0
        for curve in keys(kernel.curves)
            kernel.transfinite_curves[curve]=spec
        end
    else
        curve=abs(requested)
        haskey(kernel.curves,curve) || throw(ArgumentError(
            "$caller: unknown built-in GEO Curve[$curve]"))
        kernel.transfinite_curves[curve]=spec
    end
    return nothing
end

function _native_geo_kernel_retag!(kernel,dimension::Int,old_tag::Int,new_tag::Int)
    records=dimension==0 ? kernel.points : dimension==1 ? kernel.curves :
        dimension==2 ? (haskey(kernel.copied_surfaces,old_tag) ?
            kernel.copied_surfaces : kernel.surface_wires) : nothing
    records===nothing && return nothing
    aliases=dimension==0 ? kernel.point_aliases : dimension==1 ? kernel.curve_aliases : kernel.surface_aliases
    origin=get(aliases,old_tag,old_tag)
    haskey(records,origin) || return nothing
    delete!(aliases,old_tag)
    origin==new_tag || (aliases[new_tag]=origin)
    if dimension==2 && haskey(kernel.plane_frames,old_tag)
        kernel.plane_frames[new_tag]=pop!(kernel.plane_frames,old_tag)
    end
    if dimension==1 && haskey(kernel.retired_point_curves,old_tag)
        kernel.retired_point_curves[new_tag]=pop!(kernel.retired_point_curves,old_tag)
    end
    return nothing
end

function _native_geo_kernel_update_point!(m::GeoModel,tag::Int)
    kernel=m.meshing.native_geo_kernel
    origin=get(kernel.point_aliases,tag,tag)
    haskey(kernel.points,origin) || return nothing
    coordinate=m.points[tag]
    kernel.points[origin]=(
        coordinate[1],coordinate[2],coordinate[3],get(m.point_size,tag,0.0))
    haskey(kernel.point_geometry,origin) && _geometry_left!(m,tag,origin)
    return nothing
end

# `attributes=false` leaves the meshing attributes as they are.
function _native_geo_kernel_synchronize!(m::GeoModel;context_lc=nothing,geometry_tolerance=1.0e-8,
                                         attributes::Bool=true)
    kernel=m.meshing.native_geo_kernel
    isempty(kernel.points) && isempty(kernel.curves) && isempty(kernel.surface_wires) &&
        isempty(kernel.copied_surfaces) && isempty(kernel.surface_loops) &&
        isempty(kernel.volumes) && isempty(kernel.pending_physicals) &&
        isempty(kernel.cleared_physicals) && return nothing
    # A name stays with its tag, and returns with an entity that gets its first tag back.
    names=copy(m.entity_names)
    for (dim,aliases) in ((1,kernel.curve_aliases),(2,kernel.surface_aliases)),(tag,origin) in aliases
        tag!=origin && haskey(names,(dim,tag)) && (names[(dim,origin)]=pop!(names,(dim,tag)))
    end
    surface_removals=Tuple{Int,Int}[(2,tag) for (tag,origin) in kernel.surface_aliases
        if tag!=origin && haskey(m.surfaces,tag)]
    isempty(surface_removals) || remove_entities!(m,surface_removals,false)
    # A retagged Curve is absent from GEO's tree, so native synchronization
    # removes it and creates a fresh GEdge under the original Curve tag.
    curve_removals=Tuple{Int,Int}[(1,tag) for (tag,origin) in kernel.curve_aliases
        if tag!=origin && haskey(m.curves,tag)]
    isempty(curve_removals) || remove_entities!(m,curve_removals,false)
    for (tag,record) in kernel.points
        # GEO and OCC have independent tag counters. A GEO Vertex cannot
        # replace a GModel vertex already imported by OCC, even after a
        # public set_coordinates edit. Its incident OCC edges still use it.
        haskey(m.points,tag) && haskey(m.occ_kernel.mirrored_points,tag) && continue
        m.points[tag]=(record[1],record[2],record[3])
        m.point_size[tag]=record[4]
        m.next_tag[1]=max(m.next_tag[1],tag)
    end
    # Rebind CAD dependencies before the second removal pass. Existing Curve
    # discretizations remain attached when their GEdge identity survives.
    for (tag,record) in kernel.curves
        haskey(m.curves,tag) && haskey(get(m.curve_geometry,tag,(;)),:occ) && continue
        for point in (record.controls===nothing ? record.endpoints : record.controls)
            haskey(kernel.points,point) || _use_discrete_point!(m,point)
        end
        m.curves[tag]=record.endpoints
        m.next_tag[2]=max(m.next_tag[2],tag)
        if record.controls===nothing
            delete!(m.curve_control_points,tag)
        else
            m.curve_control_points[tag]=copy(record.controls)
        end
        record.kind===:line ? delete!(m.curve_types,tag) :
            (m.curve_types[tag]=record.kind)
        record.geometry===nothing ? delete!(m.curve_geometry,tag) :
            (m.curve_geometry[tag]=deepcopy(record.geometry))
    end
    for tag in sort!(collect(keys(kernel.curve_loops)))
        definition=kernel.curve_loops[tag]
        for curve in definition
            haskey(m.discrete,(1,abs(curve))) || continue
            foreach(point->point==0 || _use_discrete_point!(m,point),_model_curve_ends(m,abs(curve)))
        end
        _yield_derived_loop!(m,tag)
        if haskey(m.loops,tag)
            # A wire of OpenCASCADE can have the same number. The Surfaces then get the
            # loop under another one (`_native_geo_surface_loops!`).
            m.loops[tag]==definition || tag in m.occ_kernel.face_loops ||
                haskey(m.occ_kernel.bindings,(-1,tag)) || throw(ArgumentError(
                "native GEO synchronize: conflicting Curve Loop[$tag] declaration"))
        else
            add_curve_loop!(m,definition;tag,_zero_literal=true)
        end
    end
    for tag in sort!(union(collect(keys(kernel.surface_wires)),keys(kernel.copied_surfaces)))
        center=get(kernel.filling_centers,tag,nothing)
        copied=haskey(kernel.copied_surfaces,tag)
        if !haskey(m.surfaces,tag)
            if copied
                loops=Int[]
                for curves in kernel.copied_surfaces[tag]
                    loop=maximum(keys(m.loops);init=0)+1
                    m.loops[loop]=copy(curves)
                    push!(m.derived_loops,loop)
                    push!(loops,loop)
                end
            else
                loops=_native_geo_surface_loops!(m,kernel,tag)
            end
            if center===nothing
                add_plane_surface!(m,loops;tag,_zero_literal=true)
            else
                add_ruled_surface!(m,loops;tag,_zero_literal=true,
                    sphere_center=center<0 ? nothing : center)
            end
            _geometry_bind_surface!(m,tag)
        elseif !copied
            # A negative reference was published as a derived wire. Its
            # slot can have moved if a later Curve Loop claimed its tag.
            published=m.surfaces[tag]
            wires=kernel.surface_wires[tag]
            length(published)==length(wires) && all(eachindex(wires)) do i
                published[i]==wires[i]>=0 || published[i] in m.derived_loops &&
                    m.loops[published[i]] == _native_geo_wire(kernel,wires[i])
            end || throw(ArgumentError("native GEO synchronize: conflicting Surface[$tag] declaration"))
        end
        center===nothing && _surface_on_geometry(m,tag)===nothing &&
            !_model_boundary_layer_entity(m,2,tag) || continue
        # The copies of a layer move when they are meshed, and the plane between them too.
        if any(curve->_curve_type(m,curve)===:boundary_layer,_gmsh_native_surface_curves(m,tag))
            delete!(kernel.plane_frames,tag)
            continue
        end
        # Every explicit GEO synchronization resets its native CAD frame.
        # This happens before the session bounding-box update, including
        # repeat synchronization of an already published Plane.
        lc=context_lc===nothing ? _model_mesh_lc(m,Float64(geometry_tolerance),"native GEO synchronize") : Float64(context_lc)
        frame=_gmsh_native_plane_birth_frame(m,tag,Float64(geometry_tolerance),lc)
        bounds=_gmsh_native_plane_boundary_bounds(m,tag,frame)
        kernel.plane_frames[tag]=(origin=frame.origin,first=frame.first,
            second=frame.second,normal=frame.normal,bounds=bounds)
    end
    for tag in sort!(collect(keys(kernel.surface_loops)))
        surfaces=kernel.surface_loops[tag]
        if haskey(m.surface_loops,tag) && !(tag in m.derived_surface_loops)
            m.surface_loops[tag]==surfaces || throw(ArgumentError(
                "native GEO synchronize: conflicting Surface Loop[$tag] declaration"))
        else
            add_surface_loop!(m,surfaces;tag,_skip_validation=true,_zero_literal=true)
        end
    end
    for tag in sort!(collect(keys(kernel.volumes)))
        shells=kernel.volumes[tag]
        if haskey(m.volumes,tag)
            m.volumes[tag]==shells || throw(ArgumentError(
                "native GEO synchronize: conflicting Volume[$tag] declaration"))
        else
            add_volume!(m,_geo_oriented_shells(m,shells);tag,_skip_validation=true,_zero_literal=true)
        end
    end
    empty!(kernel.surface_loops)
    empty!(kernel.volumes)
    _native_geo_publish_physicals!(m,kernel)
    point_removals=Tuple{Int,Int}[(0,tag) for (tag,origin) in kernel.point_aliases
        if tag!=origin && haskey(m.points,tag)]
    # Capture exact retained MLine incidence before the second removal pass
    # destroys the retagged Point's MVertex. Public Curve records survive sync;
    # only a later detached remeshing transaction can discard those old cells.
    retired=Tuple{Int,Dict{Int,Set{UInt64}}}[]
    for (_,point) in point_removals
        vertex=get(m.discrete,(0,point),get(m.meshing.attached,(0,point),nothing))
        vertex===nothing && continue
        labels=Set(vertex.node_tags)
        affected=Dict{Int,Set{UInt64}}()
        for curve in keys(kernel.curves)
            record=get(m.discrete,(1,curve),get(m.meshing.attached,(1,curve),nothing))
            record===nothing && continue
            bound=Set{UInt64}()
            for nodes in record.element_nodes
                for label in nodes
                    label in labels && push!(bound,UInt64(label))
                end
            end
            isempty(bound) || (affected[curve]=bound)
        end
        push!(retired,(point,affected))
    end
    isempty(point_removals) || remove_entities!(m,point_removals,false)
    m.entity_names=names
    for (point,curves) in retired
        haskey(m.points,point) && continue
        for (curve,labels) in curves
            union!(get!(()->Set{UInt64}(),kernel.retired_point_curves,curve),labels)
        end
    end
    empty!(kernel.point_aliases)
    empty!(kernel.curve_aliases)
    empty!(kernel.surface_aliases)
    attributes || return nothing
    foreach(tag->_geo_reset_attributes!(m,1,tag),keys(kernel.curves))
    for (dim,tag) in _geo_attributed(m)
        dim==1 || _geo_reset_attributes!(m,dim,tag)
    end
    return nothing
end

function _native_geo_known(m,k,d,t)
    _has_entity(m,d,t) && return true
    d==0 && return haskey(k.points,t)
    d==1 && return haskey(k.curves,t)
    d==2 && return (haskey(k.surface_wires,t) || haskey(k.copied_surfaces,t))
    return haskey(k.volumes,t)
end

const _GEO_COUNTER_FIELDS=(:shell_max,:loop_max,:point_max,:curve_max,:surface_max,:volume_max)

function _native_geo_counter(m::GeoModel,dim,value=nothing)
    caller="API.model.geo"
    d=_mesh_attr_positive_int(dim,caller,"dim")
    -2<=d<=3 || throw(ArgumentError("$caller: expected a dimension in -2:3"))
    k=m.meshing.native_geo_kernel
    field=_GEO_COUNTER_FIELDS[d+3]
    value===nothing && return getfield(k,field)
    requested=_tag(value,caller,d)
    setfield!(k,field,requested)
    return nothing
end

function _native_geo_reserve_tag!(k,d,t)
    field=_GEO_COUNTER_FIELDS[d+3]
    setfield!(k,field,max(getfield(k,field),t))
    return nothing
end

# Surface loops have a separate tag namespace. As in the GEO file reader,
# retain signed surfaces and defer the shell closure check until meshing.
function _native_geo_kernel_add_surface_loop!(m::GeoModel,surfaces,tag)
    caller="API.model.geo.add_surface_loop"
    k=m.meshing.native_geo_kernel
    ids=Int[_signed_surface_tag(s,caller) for s in surfaces]
    isempty(ids) && throw(ArgumentError("$caller: expected at least one Surface"))
    all(t->_native_geo_known(m,k,2,abs(t)),ids) ||
        throw(ArgumentError("$caller: unknown Surface"))
    requested=_mesh_attr_positive_int(tag,caller,"tag")
    id=_tag(requested<0 ? Base.checked_add(k.shell_max,1) : requested,caller,2)
    (haskey(k.surface_loops,id) ||
        (haskey(m.surface_loops,id) && !(id in m.derived_surface_loops))) &&
        throw(ArgumentError("$caller: Surface Loop[$id] already exists"))
    k.surface_loops[id]=ids
    k.shell_max=max(k.shell_max,id)
    return id
end

function _native_geo_kernel_add_volume!(m::GeoModel,shells,tag)
    caller="API.model.geo.add_volume"
    k=m.meshing.native_geo_kernel
    ids=Int[_signed_surface_tag(t,caller) for t in shells]
    isempty(ids) && throw(ArgumentError("$caller: expected an exterior Surface Loop"))
    all(t->haskey(k.surface_loops,abs(t)) ||
        (haskey(m.surface_loops,abs(t)) && !(abs(t) in m.derived_surface_loops)),ids) ||
        throw(ArgumentError("$caller: unknown Surface Loop"))
    requested=_mesh_attr_positive_int(tag,caller,"tag")
    id=_tag(requested<0 ? Base.checked_add(k.volume_max,1) : requested,caller,3)
    _native_geo_known(m,k,3,id) && throw(ArgumentError("$caller: Volume[$id] already exists"))
    k.volumes[id]=ids
    k.volume_max=max(k.volume_max,id)
    return id
end

# Gmsh keeps every group in its built-in kernel and gives it to the entities that exist
# when that kernel is synchronized, whichever kernel made them. With `live` the entities
# that exist now have the group at once.
function _native_geo_kernel_add_physical!(m::GeoModel,dim,tags,tag,name;live::Bool=false,
                                          caller="API.model.geo.add_physical_group")
    k=m.meshing.native_geo_kernel
    d=_dimension(dim,caller)
    name isa AbstractString || throw(ArgumentError("$caller: name must be a string"))
    members=unique!(abs,Int[_signed_member_tag(t,caller,d) for t in tags])
    requested=_mesh_attr_positive_int(tag,caller,"tag")
    id=requested<0 ? _alloc_physical_tag(m,0,caller;dimension=d) : _tag(requested,caller,d)
    (haskey(k.pending_physicals,(d,id)) ||
        (haskey(m.physical,(d,id)) && !((d,id) in k.cleared_physicals))) &&
        throw(ArgumentError("$caller: Physical($d,$id) already exists"))
    m.physical_tag_max=max(m.physical_tag_max,id)
    known=live ? filter(t->_model_entity_known(m,d,abs(t)),members) : Int[]
    isempty(known) || add_physical_group!(m,d,known;tag=id,_literal_tag=true)
    # Gmsh binds the display name immediately, then the entities at synchronize.
    isempty(name) || set_physical_name!(m,d,id,name)
    (live && !isempty(members) && length(known)==length(members)) ||
        (k.pending_physicals[(d,id)]=members)
    live && for t in setdiff(members,known)
        @warn "Unknown entity of dimension $d and tag $t in physical group $id"
    end
    return id
end

function _native_geo_publish_physicals!(m,k)
    # Clearing all GEO declarations leaves the live memberships visible
    # until another declaration triggers a rebuild. Names survive a bulk clear.
    if !isempty(k.cleared_physicals) && (!isempty(k.pending_physicals) ||
            any(key->!(key in k.cleared_physicals),keys(m.physical)))
        names=copy(m.physical_names)
        remove_physical_groups!(m,collect(k.cleared_physicals))
        m.physical_names=names
        empty!(k.cleared_physicals)
    end
    isempty(k.pending_physicals) && return nothing
    for (d,t) in sort!(collect(keys(k.pending_physicals)))
        members=k.pending_physicals[(d,t)]
        known=filter(member->_model_entity_known(m,d,abs(member)),members)
        present=abs.(get(m.physical,(d,t),Int[]))
        if isempty(present)
            isempty(known) || add_physical_group!(m,d,known;tag=t,_literal_tag=true)
        else
            for member in known
                abs(member) in present && continue
                push!(m.physical[(d,t)],abs(member))
                push!(get!(() -> Int[],m.entity_physicals,(d,abs(member))),sign(member)*t)
            end
        end
        # A group keeps waiting for entities that are still missing.
        length(known)==length(members) && !isempty(members) && delete!(k.pending_physicals,(d,t))
    end
    return nothing
end

# Native geo.addPoint/addLine buffer internal records until synchronization.
# Keep the existing model.add_* convenience factories separate.
function _native_geo_kernel_add_point!(m::GeoModel,x,y,z,mesh_size,tag;
                                       caller="API.model.geo.add_point")
    coordinate=_finite3(x,y,z,caller)
    size=_mesh_attr_finite(mesh_size,caller,"mesh_size")
    requested=_mesh_attr_positive_int(tag,caller,"tag")
    kernel=m.meshing.native_geo_kernel
    assigned=requested<0 ? kernel.point_max+1 : requested
    haskey(kernel.points,assigned) && throw(ArgumentError(
        "$caller: built-in GEO Point[$assigned] already exists"))
    kernel.points[assigned]=(coordinate[1],coordinate[2],coordinate[3],size)
    kernel.point_max=max(kernel.point_max,assigned)
    return assigned
end

# A Point at (u,v) of a geometry.
function _native_geo_kernel_add_point_on_geometry!(m::GeoModel,geometry,u,v,mesh_size,tag)
    caller="API.model.geo.add_point_on_geometry"
    uv=(_finite_scalar(u,caller,"x"),_finite_scalar(v,caller,"y"))
    place=try geometry(uv...) catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("$caller: "*err.msg))
    end
    assigned=_native_geo_kernel_add_point!(m,place...,mesh_size,tag;caller)
    m.meshing.native_geo_kernel.point_geometry[assigned]=(geometry=geometry,uv=uv)
    return assigned
end

# The place and size of a Point that a new Curve can use: one of the kernel or a
# discrete one.
function _native_geo_point(m::GeoModel,tag::Int)
    point=get(m.meshing.native_geo_kernel.points,tag,nothing)
    point===nothing || return point
    record=get(m.discrete,(0,tag),nothing)
    return record===nothing ? nothing : (_discrete_place(record)...,get(m.point_size,tag,0.0))
end

function _native_geo_kernel_add_line!(m::GeoModel,first,last,tag)
    caller="API.model.geo.add_line"
    first_tag=_mesh_attr_positive_int(first,caller,"start tag")
    last_tag=_mesh_attr_positive_int(last,caller,"end tag")
    requested=_mesh_attr_positive_int(tag,caller,"tag")
    kernel=m.meshing.native_geo_kernel
    assigned=requested<0 ? kernel.curve_max+1 : requested
    haskey(kernel.curves,assigned) && throw(ArgumentError(
        "$caller: built-in GEO Curve[$assigned] already exists"))
    for point in (first_tag,last_tag)
        _native_geo_point(m,point)===nothing &&
            throw(ArgumentError("$caller: unknown built-in GEO Point[$point]"))
    end
    ends=Int[first_tag,last_tag];place=_geometry_curve_record(kernel,ends,:line)
    kernel.curves[assigned]=place===nothing ?
        _ModelNativeGeoCurve((first_tag,last_tag),nothing,:line,nothing) :
        _ModelNativeGeoCurve((first_tag,last_tag),ends,:on_geometry,place)
    kernel.curve_max=max(kernel.curve_max,assigned)
    return assigned
end

# Keep the same control-point records as the built-in .geo constructors.
# Validate against pending GEO points before reserving the curve tag.
function _native_geo_kernel_add_control_curve!(m::GeoModel,controls,kind::Symbol,
                                               tag,caller;normal=nothing)
    (controls isa AbstractVector || controls isa Tuple) && length(controls)>=2 ||
        throw(ArgumentError("$caller: expected at least two control points"))
    ids=Int[_mesh_attr_positive_int(p,caller,"point tag") for p in controls]
    requested=_mesh_attr_positive_int(tag,caller,"tag")
    kernel=m.meshing.native_geo_kernel
    for point in ids
        _native_geo_point(m,point)===nothing &&
            throw(ArgumentError("$caller: unknown built-in GEO Point[$point]"))
    end
    assigned=requested<0 ? kernel.curve_max+1 : requested
    haskey(kernel.curves,assigned) && throw(ArgumentError(
        "$caller: built-in GEO Curve[$assigned] already exists"))
    geometry=nothing
    if kind===:circle || kind===:ellipse
        n=_arc_stored_normal(normal,caller)
        points=NTuple{3,Float64}[_native_geo_point(m,id)[1:3] for id in ids]
        _arc_geometry(points,kind,n,assigned,caller,m.meshing.rules)
        geometry=(n=n,)
    end
    place=_geometry_curve_record(kernel,ids,kind)
    place===nothing || ((kind,geometry)=(:on_geometry,place))
    kernel.curves[assigned]=_ModelNativeGeoCurve((first(ids),last(ids)),ids,kind,geometry)
    kernel.curve_max=max(kernel.curve_max,assigned)
    return assigned
end

_native_geo_kernel_add_circle_arc!(m::GeoModel,first,center,last,tag,normal)=
    _native_geo_kernel_add_control_curve!(m,(first,center,last),:circle,tag,
        "API.model.geo.add_circle_arc";normal)

function _native_geo_kernel_add_curve_loop!(m::GeoModel,curves,tag,reorient=false)
    caller="API.model.geo.add_curve_loop"
    requested=_mesh_attr_positive_int(tag,caller,"tag")
    (curves isa AbstractVector || curves isa Tuple) && !isempty(curves) ||
        throw(ArgumentError("$caller: curves must be a nonempty vector or tuple"))
    definition=Int[_mesh_attr_positive_int(value,caller,"curve tag") for value in curves]
    kernel=m.meshing.native_geo_kernel
    for curve in definition
        curve!=0 && (haskey(kernel.curves,abs(curve)) || _curve_known(m,abs(curve))) ||
            throw(ArgumentError("$caller: unknown Curve[$(abs(curve))]"))
    end
    reorient=_flag(reorient,caller,"reorient")
    assigned=requested<0 ? kernel.loop_max+1 : requested
    haskey(kernel.curve_loops,assigned) && throw(ArgumentError(
        "$caller: built-in GEO Curve Loop[$assigned] already exists"))
    all(curve->haskey(kernel.curves,abs(curve)),definition) &&
        _native_geo_sort_loop!(kernel,definition,reorient,caller)
    kernel.curve_loops[assigned]=definition;kernel.loop_max=max(kernel.loop_max,assigned)
    return assigned
end

# Follow connected endpoints even when the input tags are shuffled. A loop with a
# Curve that the kernel does not have, a discrete one or one of OpenCASCADE, stays as
# it is given (`SortEdgesInLoop`).
function _native_geo_sort_loop!(kernel,definition::Vector{Int},reorient::Bool,caller)
    ends(c)=c>0 ? kernel.curves[c].endpoints : reverse(kernel.curves[-c].endpoints)
    for i in 2:length(definition)
        tail=ends(definition[i-1])[2]
        j=findnext(c->ends(c)[1]==tail,definition,i)
        if j===nothing && reorient
            j=findnext(c->ends(c)[2]==tail,definition,i)
            j===nothing || (definition[j] = -definition[j])
        end
        j===nothing && throw(ArgumentError("$caller: Curve Loop is not an ordered closed wire"))
        definition[i],definition[j]=definition[j],definition[i]
    end
    ends(last(definition))[2]==ends(first(definition))[1] ||
        throw(ArgumentError("$caller: Curve Loop is not an ordered closed wire"))
    return definition
end

# The signed Curves of a loop in a Surface, where a negative tag reverses it.
function _native_geo_wire(kernel,wire::Int)
    curves=kernel.curve_loops[abs(wire)]
    return wire<0 ? Int[-curve for curve in Iterators.reverse(curves)] : curves
end

# The loops of the model for a new Surface: those of the kernel or, where the model has
# another loop under that number or the Surface runs it backwards, a loop of its own.
function _native_geo_surface_loops!(m::GeoModel,kernel,tag::Int)
    return map(kernel.surface_wires[tag]) do wire
        curves=_native_geo_wire(kernel,wire)
        wire>=0 && m.loops[wire]==curves && return wire
        loop=_geo_derived_loop_tag(m,tag)
        m.loops[loop]=copy(curves)
        push!(m.derived_loops,loop)
        return loop
    end
end

# Gmsh publishes periodic curves first, then closed components starting at
# their smallest point tag. Incident curve order breaks the orientation tie.
# Keep each occurrence separate so [c, -c] is a valid two-edge loop.
function _native_geo_kernel_add_curve_loops!(m::GeoModel,curves)
    caller="API.model.geo.add_curve_loops"
    (curves isa AbstractVector || curves isa Tuple) ||
        throw(ArgumentError("$caller: curves must be a vector or tuple"))
    k=m.meshing.native_geo_kernel
    definitions=Vector{Int}[]
    edges=Int[]
    incident=Dict{Int,Vector{Int}}()
    for value in curves
        raw=_mesh_attr_positive_int(value,caller,"curve tag")
        id=abs(raw)
        # As in Gmsh, a Curve needs ends to be joined to others.
        ends=haskey(k.curves,id) ? k.curves[id].endpoints :
            id>0 && haskey(m.discrete,(1,id)) ? _model_curve_ends(m,id) :
            throw(ArgumentError("$caller: unknown GEO Curve[$id]"))
        0 in ends && throw(ArgumentError("$caller: Curve[$id] has no end Points"))
        a,b=ends
        if a==b
            push!(definitions,[raw])
            continue
        end
        push!(edges,id)
        for point in (a,b)
            entries=get!(Vector{Int},incident,point)
            length(entries)<2 || throw(ArgumentError("$caller: branch at Point[$point]"))
            push!(entries,length(edges))
        end
    end
    used=falses(length(edges))
    for start in sort!(collect(keys(incident))),edge in incident[start]
        used[edge] && continue
        chain=Int[]
        point=start
        while true
            candidates=incident[point]
            next=findfirst(i->!used[i],candidates)
            next===nothing && break
            i=candidates[next]
            used[i]=true
            curve=edges[i]
            a,b=haskey(k.curves,curve) ? k.curves[curve].endpoints : _model_curve_ends(m,curve)
            push!(chain,a==point ? curve : -curve)
            point=a==point ? b : a
            if point==start
                push!(definitions,chain)
                break
            end
        end
    end
    isempty(definitions) && return Int[]
    k.loop_max<=typemax(Int32)-length(definitions) ||
        throw(ArgumentError("$caller: curve loop tags exceed Int32"))
    tags=collect(k.loop_max+1:k.loop_max+length(definitions))
    any(t->haskey(k.curve_loops,t),tags) &&
        throw(ArgumentError("$caller: curve loop tag already exists"))
    for (tag,chain) in zip(tags,definitions)
        k.curve_loops[tag]=chain
    end
    k.loop_max=last(tags)
    return tags
end

function _native_geo_kernel_add_surface!(m::GeoModel,loops,tag;filling=false,sphere_center=-1)
    caller=filling ? "API.model.geo.add_surface_filling" : "API.model.geo.add_plane_surface"
    requested=_mesh_attr_positive_int(tag,caller,"tag")
    (loops isa AbstractVector || loops isa Tuple) && !isempty(loops) ||
        throw(ArgumentError("$caller: loops must be a nonempty vector or tuple"))
    definition=Int[_mesh_attr_positive_int(value,caller,"loop tag") for value in loops]
    kernel=m.meshing.native_geo_kernel
    all(value->value!=0 && haskey(kernel.curve_loops,abs(value)),definition) ||
        throw(ArgumentError("$caller: unknown built-in GEO Curve Loop"))
    assigned=requested<0 ? kernel.surface_max+1 : requested
    (haskey(kernel.surface_wires,assigned) || haskey(kernel.copied_surfaces,assigned)) &&
        throw(ArgumentError("$caller: built-in GEO Surface[$assigned] already exists"))
    if filling
        length(kernel.curve_loops[abs(first(definition))]) in (3,4) ||
            throw(ArgumentError("$caller: expected three or four border curves"))
        center=_mesh_attr_positive_int(sphere_center,caller,"sphere center tag")
        center<0 || haskey(kernel.points,center) ||
            throw(ArgumentError("$caller: unknown sphere center Point[$center]"))
        kernel.filling_centers[assigned]=max(center,-1)
    end
    kernel.surface_wires[assigned]=definition;kernel.surface_max=max(kernel.surface_max,assigned)
    return assigned
end

# Whether `_native_geo_kernel_copy!` can copy the entities: Points, Curves and
# Surfaces of which the kernel's record says all.
_native_geo_kernel_stages_copy(m::GeoModel,entities)=all(entities) do (dim,tag)
    dim<2 || dim==2 && !haskey(m.surface_types,tag) && !haskey(m.surface_geometry,tag)
end

# Stage just the requested topology in a detached model. Reuse Duplicata's
# shared tag allocator and endpoint/control-point rules without synchronizing
# unrelated pending declarations, or consuming tags on a failed copy.
function _native_geo_kernel_copy!(m::GeoModel,entities,caller)
    k=m.meshing.native_geo_kernel
    stage=GeoModel()
    stage.old_newreg=m.old_newreg
    stage.physical_tag_max=max(m.physical_tag_max,k.loop_max,k.shell_max,k.volume_max,
        _surface_loop_tag_max(m))
    stage.next_tag .= (k.point_max,k.curve_max,max(k.surface_max,m.next_tag[3]),m.next_tag[4])
    # With `Geometry.CopyMeshingMethod` the copies take what is declared.
    stage.meshing.copy_method=m.meshing.copy_method
    stage.meshing.rules=m.meshing.rules
    stage.meshing.transfinite_curves=k.transfinite_curves
    for (dim,tag) in entities,name in (dim==2 ? _GEO_ATTRIBUTES[2] : ())
        _geo_attribute!(stage,name,2,tag,get(k.attributes,(name,2,tag),nothing))
    end
    function point!(tag)
        p=get(k.points,tag,nothing)
        p===nothing && throw(ArgumentError("$caller: unknown built-in GEO Point[$tag]"))
        stage.points[tag]=(p[1],p[2],p[3])
        stage.point_size[tag]=p[4]
    end
    function curve!(tag)
        record=get(k.curves,tag,nothing)
        record===nothing && throw(ArgumentError("$caller: unknown built-in GEO Curve[$tag]"))
        stage.curves[tag]=record.endpoints
        foreach(point!,record.endpoints)
        if record.controls!==nothing
            stage.curve_control_points[tag]=record.controls
            foreach(point!,record.controls)
        end
        record.kind===:line || (stage.curve_types[tag]=record.kind)
        record.geometry===nothing || (stage.curve_geometry[tag]=record.geometry)
    end
    for (dim,tag) in entities
        if dim==0
            point!(tag)
        elseif dim==1
            curve!(abs(tag))
        elseif dim==2
            wires=if haskey(k.surface_wires,tag)
                [l<0 ? -reverse(k.curve_loops[-l]) : k.curve_loops[l] for l in k.surface_wires[tag]]
            elseif haskey(k.copied_surfaces,tag)
                k.copied_surfaces[tag]
            else
                throw(ArgumentError("$caller: unknown built-in GEO Surface[$tag]"))
            end
            loops=Int[]
            for wire in wires
                foreach(c->curve!(abs(c)),wire)
                l=length(stage.loops)+1
                stage.loops[l]=wire
                push!(stage.derived_loops,l)
                push!(loops,l)
            end
            stage.surfaces[tag]=loops
        else
            throw(ArgumentError("$caller: expected a Point, Curve or Surface"))
        end
    end
    stage.meshing.native_geo_kernel.point_geometry=k.point_geometry
    result=duplicate_entities!(stage,entities;caller)
    stage.meshing.native_geo_kernel=k
    for tag in k.point_max+1:stage.next_tag[1]
        _native_geo_kernel_admit_point!(stage,tag)
    end
    for tag in keys(stage.curves)
        haskey(k.curves,tag) || _native_geo_kernel_admit_curve!(stage,tag)
    end
    for ((_,source),(dim,tag)) in zip(entities,result)
        dim==2 || continue
        k.copied_surfaces[tag]=[stage.loops[l] for l in stage.surfaces[tag]]
        haskey(k.filling_centers,source) && (k.filling_centers[tag]=k.filling_centers[source])
        for name in _GEO_ATTRIBUTES[2]
            value=_geo_attribute(stage,name,2,tag)
            value===nothing || (k.attributes[(name,2,tag)]=value)
        end
        k.surface_max=max(k.surface_max,tag)
    end
    return result
end

function _native_geo_kernel_forget!(m::GeoModel,removed)
    kernel=m.meshing.native_geo_kernel
    gone=Set(removed)
    filter!(((key,_),)->!((key[2],key[3]) in gone),kernel.attributes)
    for (dimension,tag) in removed
        if dimension==0
            delete!(kernel.points,tag)
            delete!(kernel.point_geometry,tag)
            delete!(kernel.point_aliases,tag)
            tag==kernel.point_max && (kernel.point_max-=1)
        elseif dimension==1
            delete!(kernel.curves,tag)
            delete!(kernel.transfinite_curves,tag)
            delete!(kernel.retired_point_curves,tag)
            delete!(kernel.curve_aliases,tag)
            tag==kernel.curve_max && (kernel.curve_max-=1)
        elseif dimension==2
            delete!(kernel.surface_wires,tag)
            delete!(kernel.filling_centers,tag)
            delete!(kernel.copied_surfaces,tag)
            delete!(kernel.plane_frames,tag)
            delete!(kernel.surface_aliases,tag)
            tag==kernel.surface_max && (kernel.surface_max-=1)
        elseif dimension==3
            delete!(kernel.volumes,tag)
            tag==kernel.volume_max && (kernel.volume_max-=1)
        end
    end
    return nothing
end
