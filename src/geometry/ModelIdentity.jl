@inline function _model_identity_tag(value,dimension::Int,caller::AbstractString,
                                     what::AbstractString)
    tag=_tag(value,caller,dimension)
    tag>0 || throw(ArgumentError("$caller: $what must be positive"))
    return tag
end

@inline function _model_identity_source_tag(m::GeoModel,value,dimension::Int,
                                            caller::AbstractString)
    tag=_tag(value,caller,dimension)
    tag==0 && _model_entity_known(m,dimension,tag) && return tag
    return _model_identity_tag(tag,dimension,caller,"source entity tag")
end

"""
    set_entity_name!(model, dim, tag, name) -> String

Set or replace the name of the entity with a positive tag. Names need not be
unique. An empty name removes the current name. An entity can be named before it
is synchronized. Return the resulting name.
"""
function set_entity_name!(m::GeoModel,dim,tag,name)
    caller="set_entity_name!"
    dimension=_dimension(dim,caller)
    entity_tag=_model_identity_tag(tag,dimension,caller,"entity tag")
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    entity_name=String(name)
    key=(dimension,entity_tag)
    if isempty(entity_name)
        delete!(m.entity_names,key)
    else
        m.entity_names[key]=entity_name
    end
    return entity_name
end

"""
    model_entity_name(model, dim, tag) -> String

Return the name given to a positive tag, or an empty string when it has none.
"""
function model_entity_name(m::GeoModel,dim,tag)
    caller="model_entity_name"
    dimension=_dimension(dim,caller)
    entity_tag=_model_identity_tag(tag,dimension,caller,"entity tag")
    return get(m.entity_names,(dimension,entity_tag),"")
end

"""
    remove_entity_name!(model, name) -> Int

Remove `name` from every model entity carrying it and return the number removed.
A missing or empty name is a no-op.
"""
function remove_entity_name!(m::GeoModel,name)
    caller="remove_entity_name!"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    entity_name=String(name)
    isempty(entity_name) && return 0
    keys_to_remove=Tuple{Int,Int}[
        key for (key,existing) in m.entity_names if existing==entity_name]
    for key in keys_to_remove
        delete!(m.entity_names,key)
    end
    return length(keys_to_remove)
end

function _model_identity_rekey(
    dictionary::Dict{Int,T},old_tag::Int,new_tag::Int,
    caller::AbstractString,what::AbstractString;required::Bool=false) where T
    haskey(dictionary,new_tag) && throw(ArgumentError(
        "$caller: $what already contains target tag $new_tag without a model entity"))
    if !haskey(dictionary,old_tag)
        required && throw(ErrorException(
            "$caller: $what is missing source tag $old_tag; rebuild the model"))
        return copy(dictionary)
    end
    result=copy(dictionary)
    value=pop!(result,old_tag)
    result[new_tag]=value
    return result
end

@inline function _model_identity_signed_tag(value::Int,old_tag::Int,new_tag::Int)
    abs(value)==old_tag || return value
    return value<0 ? -new_tag : new_tag
end

function _model_identity_names(
    m::GeoModel,dimension::Int,old_tag::Int,new_tag::Int,
    caller::AbstractString)
    result=copy(m.entity_names)
    old_key=(dimension,old_tag);new_key=(dimension,new_tag)
    if haskey(result,old_key)
        result[new_key]=pop!(result,old_key)
    end
    return result
end

function _model_identity_entity_state(
    dictionary::Dict{Tuple{Int,Int},T},dimension::Int,
    old_tag::Int,new_tag::Int,caller::AbstractString,what::AbstractString) where T
    result=copy(dictionary)
    old_key=(dimension,old_tag);new_key=(dimension,new_tag)
    haskey(result,new_key) && throw(ArgumentError(
        "$caller: the target $what slot $(new_key) is already occupied"))
    if haskey(result,old_key)
        result[new_key]=pop!(result,old_key)
    end
    return result
end

function _model_identity_physical(
    m::GeoModel,dimension::Int,old_tag::Int,new_tag::Int,
    caller::AbstractString)
    result=copy(m.physical)
    for (key,members) in m.physical
        key[1]==dimension || continue
        new_tag in members && throw(ArgumentError(
            "$caller: Physical$(key) already references target entity $new_tag"))
        old_tag in members || continue
        result[key]=Int[member==old_tag ? new_tag : member for member in members]
    end
    return result
end

function _model_identity_embeds(
    m::GeoModel,dimension::Int,old_tag::Int,new_tag::Int,
    caller::AbstractString)
    result=Dict{Tuple{Int,Int},Vector{NTuple{2,Int}}}()
    for (key,entities) in m.embeds
        key==(dimension,new_tag) && throw(ArgumentError(
            "$caller: an embedding already targets missing entity $(key)"))
        (dimension,new_tag) in entities && throw(ArgumentError(
            "$caller: an embedding already references missing entity " *
            "($dimension,$new_tag)"))
        new_key=key==(dimension,old_tag) ? (dimension,new_tag) : key
        new_entities=NTuple{2,Int}[
            entity==(dimension,old_tag) ? (dimension,new_tag) : entity
            for entity in entities]
        haskey(result,new_key) && throw(ArgumentError(
            "$caller: retagging would merge embedding targets at $(new_key)"))
        result[new_key]=new_entities
    end
    return result
end

function _model_identity_periodic(
    m::GeoModel,dimension::Int,old_tag::Int,new_tag::Int,
    caller::AbstractString)
    result=Dict{Tuple{Int,Int},ModelPeriodicConstraint}()
    for (key,constraint) in m.periodic
        slave=Int(constraint.slave_entity)
        master=Int(constraint.master_entity)
        key==(constraint.dim,slave) || throw(ErrorException(
            "$caller: periodic key $key disagrees with its slave entity; " *
            "rebuild the model"))
        if constraint.dim==dimension
            (slave==new_tag || master==new_tag) && throw(ArgumentError(
                "$caller: a periodic relation already references missing target " *
                "$(_model_periodic_entity_label(dimension))[$new_tag]"))
            slave=slave==old_tag ? new_tag : slave
            master=master==old_tag ? new_tag : master
        end
        new_key=(constraint.dim,slave)
        haskey(result,new_key) && throw(ArgumentError(
            "$caller: retagging would merge periodic slave relations at $new_key"))
        result[new_key]=ModelPeriodicConstraint(
            constraint.dim,Int32(slave),Int32(master),constraint.affine,
            constraint.reversed,constraint.atol,constraint.derived)
    end
    return result
end

# A table of a record by tag, with the tags of `names` renamed.
function _model_identity_table(table,names)
    any(tag->haskey(names,tag),keys(table)) || return table
    result=filter(pair->!haskey(names,first(pair)),table)
    for (tag,entry) in table
        haskey(names,tag) && (result[names[tag]]=entry)
    end
    return result
end

# The record of a face or an edge after renaming curves and points: its tables of
# parameter curves and vertex parameters, also those of the plane that a patch was
# made from and of the face that a degenerate edge lies on.
function _model_identity_record(record,curves,points)
    record isa NamedTuple || return record
    haskey(record,:pcurves) && (record=merge(record,
        (pcurves=_model_identity_table(record.pcurves,curves),)))
    haskey(record,:vertex_uv) && (record=merge(record,
        (vertex_uv=_model_identity_table(record.vertex_uv,points),)))
    for name in (:plane_rec,:face)
        haskey(record,name) && (record=merge(record,NamedTuple{(name,)}(
            (_model_identity_record(record[name],curves,points),))))
    end
    return record
end

# The records by tag after renaming one curve or point in their tables.
function _model_identity_records(records,dimension::Int,old_tag::Int,new_tag::Int)
    names=Dict(old_tag=>new_tag);none=Dict{Int,Int}()
    result=copy(records)
    for (tag,record) in records
        renamed=dimension==0 ? _model_identity_record(record,none,names) :
            _model_identity_record(record,names,none)
        renamed===record || (result[tag]=renamed)
    end
    return result
end

function _model_identity_point_state(
    m::GeoModel,old_tag::Int,new_tag::Int,caller::AbstractString)
    points=_model_identity_rekey(
        m.points,old_tag,new_tag,caller,"Point";required=true)
    # Point sizes are optional: materialized primitive corners carry none.
    point_size=_model_identity_rekey(
        m.point_size,old_tag,new_tag,caller,"Point size")
    # So is the hidden homogeneous coordinate (`Vertex::w` → `point_w`):
    # it rides along to the retagged vertex like the coordinate itself.
    point_w=_model_identity_rekey(
        m.point_w,old_tag,new_tag,caller,"Point homogeneous coordinate")
    curves=copy(m.curves)
    for (curve,(first_point,last_point)) in m.curves
        (first_point==new_tag || last_point==new_tag) && throw(ArgumentError(
            "$caller: Curve[$curve] already references missing target Point[$new_tag]"))
        if first_point==old_tag || last_point==old_tag
            curves[curve]=(first_point==old_tag ? new_tag : first_point,
                           last_point==old_tag ? new_tag : last_point)
        end
    end
    # Arc control points are point references too — a center or major-axis
    # point follows the retag exactly like an endpoint does.
    curve_control_points=copy(m.curve_control_points)
    for (curve,cps) in m.curve_control_points
        any(p->p==new_tag,cps) && throw(ArgumentError(
            "$caller: Curve[$curve] already references missing target " *
            "Point[$new_tag] in its control points"))
        any(p->p==old_tag,cps) || continue
        curve_control_points[curve]=
            Int[p==old_tag ? new_tag : p for p in cps]
    end
    # The `In Sphere`/`Using Point` surface constraint references a Point.
    surface_geometry=_model_identity_records(m.surface_geometry,0,old_tag,new_tag)
    for (surf,geom) in m.surface_geometry
        hasproperty(geom,:sphere_center) || continue
        geom.sphere_center==new_tag && throw(ArgumentError(
            "$caller: Surface[$surf] already references missing target " *
            "Point[$new_tag] as its sphere center"))
        geom.sphere_center==old_tag || continue
        surface_geometry[surf]=(sphere_center=new_tag,)
    end
    curve_geometry=_model_identity_records(m.curve_geometry,0,old_tag,new_tag)
    return (points=points,point_size=point_size,point_w=point_w,
            curves=curves,curve_control_points=curve_control_points,
            curve_geometry=curve_geometry,surface_geometry=surface_geometry)
end

function _model_identity_curve_state(
    m::GeoModel,old_tag::Int,new_tag::Int,caller::AbstractString)
    curves=_model_identity_rekey(
        m.curves,old_tag,new_tag,caller,"Curve";required=true)
    curve_control_points=_model_identity_rekey(
        m.curve_control_points,old_tag,new_tag,caller,"Curve control points")
    curve_types=_model_identity_rekey(
        m.curve_types,old_tag,new_tag,caller,"Curve type")
    curve_geometry=_model_identity_records(_model_identity_rekey(
        m.curve_geometry,old_tag,new_tag,caller,"Curve geometry"),1,old_tag,new_tag)
    surface_geometry=_model_identity_records(m.surface_geometry,1,old_tag,new_tag)
    curve_params=_model_identity_rekey(
        m.curve_params,old_tag,new_tag,caller,"Curve mesh parameters")
    loops=copy(m.loops)
    for (loop,signed_curves) in m.loops
        any(value->abs(value)==new_tag,signed_curves) && throw(ArgumentError(
            "$caller: Loop[$loop] already references missing target Curve[$new_tag]"))
        any(value->abs(value)==old_tag,signed_curves) || continue
        loops[loop]=Int[
            _model_identity_signed_tag(value,old_tag,new_tag)
            for value in signed_curves]
    end
    return (curves=curves,loops=loops,
            curve_control_points=curve_control_points,
            curve_types=curve_types,curve_geometry=curve_geometry,
            curve_params=curve_params,surface_geometry=surface_geometry)
end

function _model_identity_surface_state(
    m::GeoModel,old_tag::Int,new_tag::Int,caller::AbstractString)
    surfaces=_model_identity_rekey(
        m.surfaces,old_tag,new_tag,caller,"Surface";required=true)
    surface_types=_model_identity_rekey(
        m.surface_types,old_tag,new_tag,caller,"Surface type")
    surface_geometry=_model_identity_rekey(
        m.surface_geometry,old_tag,new_tag,caller,"Surface geometry")
    surface_loops=copy(m.surface_loops)
    for (loop,signed_surfaces) in m.surface_loops
        any(value->abs(value)==new_tag,signed_surfaces) && throw(ArgumentError(
            "$caller: Surface Loop[$loop] already references missing target " *
            "Surface[$new_tag]"))
        any(value->abs(value)==old_tag,signed_surfaces) || continue
        surface_loops[loop]=Int[
            _model_identity_signed_tag(value,old_tag,new_tag)
            for value in signed_surfaces]
    end
    return (surfaces=surfaces,surface_loops=surface_loops,
            surface_types=surface_types,surface_geometry=surface_geometry)
end

function _model_identity_volume_state(
    m::GeoModel,old_tag::Int,new_tag::Int,caller::AbstractString)
    volumes=_model_identity_rekey(
        m.volumes,old_tag,new_tag,caller,"Volume";required=true)
    box_extents=_model_identity_rekey(
        m.box_extents,old_tag,new_tag,caller,"Box encoding")
    cylinders=_model_identity_rekey(
        m.cylinders,old_tag,new_tag,caller,"Cylinder encoding")
    spheres=_model_identity_rekey(
        m.spheres,old_tag,new_tag,caller,"Sphere encoding")
    cones=_model_identity_rekey(
        m.cones,old_tag,new_tag,caller,"Cone encoding")
    # Boolean operand tags are historical operation-time provenance, not live refs.
    booleans=_model_identity_rekey(
        m.booleans,old_tag,new_tag,caller,"Boolean encoding")
    return (volumes=volumes,box_extents=box_extents,cylinders=cylinders,
            spheres=spheres,cones=cones,booleans=booleans)
end

"""
    model_set_tag!(model, dim, tag, new_tag) -> Int

Atomically move an existing entity tag to an unused positive tag in the
same dimension. Topology, Physical memberships, embeddings, periodic relations,
entity names, visibility, colors, native solid encodings, and owned Boolean-result
snapshots follow the entity. Automatic tag allocation remains monotonic. Boolean
operand provenance retains the tags recorded when the operation was created.
"""
function model_set_tag!(m::GeoModel,dim,tag,new_tag)
    caller="model_set_tag!"
    dimension=_dimension(dim,caller)
    old_entity_tag=_model_identity_source_tag(m,tag,dimension,caller)
    new_entity_tag=_model_identity_tag(
        new_tag,dimension,caller,"target entity tag")
    entities=_model_entity_dictionary(m,dimension)
    _model_entity_known(m,dimension,old_entity_tag) || throw(ArgumentError(
        "$caller: unknown entity ($dimension,$old_entity_tag)"))
    (haskey(entities,new_entity_tag) ||
     haskey(m.discrete,(dimension,new_entity_tag))) && throw(ArgumentError(
        "$caller: entity ($dimension,$new_entity_tag) already exists"))
    old_is_discrete=haskey(m.discrete,(dimension,old_entity_tag))

    entity_names=_model_identity_names(
        m,dimension,old_entity_tag,new_entity_tag,caller)
    entity_visibility=_model_identity_entity_state(
        m.entity_visibility,dimension,old_entity_tag,new_entity_tag,
        caller,"visibility")
    entity_colors=_model_identity_entity_state(
        m.entity_colors,dimension,old_entity_tag,new_entity_tag,
        caller,"color")
    physical=_model_identity_physical(
        m,dimension,old_entity_tag,new_entity_tag,caller)
    entity_physicals=_model_identity_entity_state(
        m.entity_physicals,dimension,old_entity_tag,new_entity_tag,
        caller,"Physical memberships")
    embeds=_model_identity_embeds(
        m,dimension,old_entity_tag,new_entity_tag,caller)
    periodic=_model_identity_periodic(
        m,dimension,old_entity_tag,new_entity_tag,caller)
    # The relation installed last on a Point names its master.
    periodic_order=Dict{Tuple{Int,Int},Int}(
        (key==(dimension,old_entity_tag) ? (dimension,new_entity_tag) : key)=>order
        for (key,order) in m.periodic_order)
    meshing=_model_identity_meshing(
        m,dimension,old_entity_tag,new_entity_tag)
    discrete=_model_identity_discrete(
        m,dimension,old_entity_tag,new_entity_tag)
    next_tag=copy(m.next_tag)
    next_tag[dimension+1]=max(next_tag[dimension+1],new_entity_tag)

    if old_is_discrete
        curve_geometry=dimension==1 ? _model_identity_rekey(
            m.curve_geometry,old_entity_tag,new_entity_tag,caller,"Curve geometry") : m.curve_geometry
        m.entity_names=entity_names
        m.entity_visibility=entity_visibility
        m.entity_colors=entity_colors
        m.physical=physical
        m.entity_physicals=entity_physicals
        m.embeds=embeds
        m.periodic=periodic
        m.periodic_order=periodic_order
        m.meshing=meshing
        m.discrete=discrete
        m.curve_geometry=curve_geometry
        m.next_tag=next_tag
        return new_entity_tag
    end

    dimension_state=if dimension==0
        _model_identity_point_state(
            m,old_entity_tag,new_entity_tag,caller)
    elseif dimension==1
        _model_identity_curve_state(
            m,old_entity_tag,new_entity_tag,caller)
    elseif dimension==2
        _model_identity_surface_state(
            m,old_entity_tag,new_entity_tag,caller)
    else
        _model_identity_volume_state(
            m,old_entity_tag,new_entity_tag,caller)
    end
    if dimension==0
        moved=m.occ_kernel.moved_points
        old_entity_tag in moved && push!(delete!(moved,old_entity_tag),new_entity_tag)
        m.points=dimension_state.points
        m.point_size=dimension_state.point_size
        m.point_w=dimension_state.point_w
        m.curves=dimension_state.curves
        m.curve_control_points=dimension_state.curve_control_points
        m.curve_geometry=dimension_state.curve_geometry
        m.surface_geometry=dimension_state.surface_geometry
    elseif dimension==1
        m.curves=dimension_state.curves
        m.loops=dimension_state.loops
        m.curve_control_points=dimension_state.curve_control_points
        m.curve_types=dimension_state.curve_types
        m.curve_geometry=dimension_state.curve_geometry
        m.curve_params=dimension_state.curve_params
        m.surface_geometry=dimension_state.surface_geometry
    elseif dimension==2
        m.surfaces=dimension_state.surfaces
        m.surface_loops=dimension_state.surface_loops
        m.surface_types=dimension_state.surface_types
        m.surface_geometry=dimension_state.surface_geometry
    else
        m.volumes=dimension_state.volumes
        m.box_extents=dimension_state.box_extents
        m.cylinders=dimension_state.cylinders
        m.spheres=dimension_state.spheres
        m.cones=dimension_state.cones
        m.booleans=dimension_state.booleans
    end
    m.entity_names=entity_names
    m.entity_visibility=entity_visibility
    m.entity_colors=entity_colors
    m.physical=physical
    m.entity_physicals=entity_physicals
    m.embeds=embeds
    m.periodic=periodic
    m.periodic_order=periodic_order
    m.meshing=meshing
    m.discrete=discrete
    m.next_tag=next_tag
    return new_entity_tag
end

# Entity metadata changes preserve every actual birth binding. Retagging
# changes explicit owners and references, never vertex/cell IDs or coordinates.
function _model_identity_mesh_record(record,dimension,old_tag,new_tag;
                                     retag_record=true,public_curve_endpoints=nothing)
    tag=retag_record && record.dim==dimension && record.tag==old_tag ?
        new_tag : Int(record.tag)
    # Only a separately bound geometry carrier supplies public endpoint roles.
    # Native actual records and direct MSH descriptors retain their signed roles.
    public_endpoints=retag_record && dimension==0 && record.dim==1 &&
        public_curve_endpoints!==nothing ?
        get(public_curve_endpoints,Int(record.tag),nothing) : nothing
    boundaries=if public_endpoints!==nothing &&
            record.boundaries==Int32[public_endpoints...]
        Int32[value==old_tag ? new_tag : value for value in public_endpoints]
    elseif retag_record && record.dim==dimension+1
        if dimension==0 && old_tag==0 && length(record.boundaries)==2
            Int32[value==0 ? (ordinal==1 ? new_tag : -new_tag) : value
                  for (ordinal,value) in enumerate(record.boundaries)]
        else
            Int32[_model_identity_signed_tag(Int(value),old_tag,new_tag)
                  for value in record.boundaries]
        end
    else
        record.boundaries
    end
    embedded=retag_record && dimension==1 ?
        Int32[value==old_tag ? new_tag : value for value in record.embedded_curves] :
        record.embedded_curves
    parent=record.parent==(dimension,old_tag) ? (dimension,Int32(new_tag)) : record.parent
    return _native_mixed_entity(record.dim,tag,record.bbox;
        physical_tags=record.physical_tags,boundaries,embedded_curves=embedded,
        partitions=record.partitions,parent)
end

_model_identity_mesh_metadata(mesh::Union{Nothing,Mesh},dimension,old_tag,new_tag;
    public_curve_endpoints=nothing)=mesh
function _model_identity_mesh_metadata(mesh::MixedMesh,dimension,old_tag,new_tag;
                                       public_curve_endpoints=nothing)
    data=mesh.entity_data
    data===nothing && return mesh
    entities=Dict{Tuple{Int,Int},MixedEntity}()
    for record in values(data.entities)
        migrated=_model_identity_mesh_record(record,dimension,old_tag,new_tag;
                                             public_curve_endpoints)
        entities[(migrated.dim,Int(migrated.tag))]=migrated
    end
    node_entities=Tuple{Int,Int32}[(dim,dim==dimension && tag==old_tag ?
        Int32(new_tag) : tag) for (dim,tag) in data.node_entities]
    block_entities=[msh_dimension(block.msh)==dimension ?
        Int32[value==old_tag ? new_tag : value for value in owners] : owners
        for (block,owners) in zip(mesh.blocks,data.block_entities)]
    metadata=Elements._native_mixed_entity_data(entities;node_entities,node_parametric=data.node_parametric,
        external_node_tags=data.external_node_tags,block_entities,
        external_element_tags=data.external_element_tags)
    elementary=mesh.elementary_entities===nothing ? nothing :
        [msh_dimension(block.msh)==dimension ?
            Int32[value==old_tag ? new_tag : value for value in owners] : owners
            for (block,owners) in zip(mesh.blocks,mesh.elementary_entities)]
    periodic=MixedPeriodicLink[MixedPeriodicLink(link.dim,
        link.dim==dimension && link.slave_entity==old_tag ? new_tag : link.slave_entity,
        link.dim==dimension && link.master_entity==old_tag ? new_tag : link.master_entity,
        link.slave_nodes,link.master_nodes;affine=link.affine) for link in mesh.periodic_links]
    original_partition=mesh.partition_data
    partition=if original_partition===nothing
        nothing
    else
        MixedPartitionData(original_partition.num_partitions;
            entities=Dict(key=>_model_identity_mesh_record(record,dimension,old_tag,new_tag;
                retag_record=false) for (key,record) in original_partition.entities),
            ghost_entities=original_partition.ghost_entities,
            ghost_elements=original_partition.ghost_elements)
    end
    return MixedMesh(mesh.coords,mesh.blocks;physical_names=mesh.physical_names,
        entity_data=metadata,elementary_entities=elementary,periodic_links=periodic,
        ancillary_sections=mesh.ancillary_sections,data_sections=mesh.data_sections,
        partition_data=partition)
end

_model_identity_mesh_authority(::Nothing,dimension,old_tag,new_tag;
    carrier_curve_endpoints=nothing)=nothing
function _model_identity_mesh_authority(previous::_ModelMeshAuthority,dimension,old_tag,new_tag;
                                       carrier_curve_endpoints=nothing)
    old_owner=(dimension,Int32(old_tag));new_owner=(dimension,Int32(new_tag))
    rekey(owner)=owner==old_owner ? new_owner : owner
    products=Dict{Tuple{Int,Int32},_ModelMeshProduct}()
    for (owner,product) in previous.products
        moved=rekey(owner)
        products[moved]=_ModelMeshProduct(moved,product.rows,product.blocks,product.element_tags)
    end
    native_inputs=Dict{Tuple{Int,Int32},Union{Mesh,MixedMesh}}(
        rekey(owner)=>_model_identity_mesh_metadata(mesh,dimension,old_tag,new_tag)
        for (owner,mesh) in previous.native_inputs)
    produced=Dict{Tuple{Int,Int32},Vector{Int32}}(
        rekey(owner)=>rows for (owner,rows) in previous.producer_rows)
    actual=_model_identity_mesh_metadata(previous.mesh,dimension,old_tag,new_tag)
    carrier=previous.carrier===previous.mesh ? actual :
        _model_identity_mesh_metadata(previous.carrier,dimension,old_tag,new_tag;
                                      public_curve_endpoints=carrier_curve_endpoints)
    # Retagging preserves the mesh's node/element UID space, so a Surface
    # constructor receipt stays bound to the same product it was emitted
    # against; only its key and internal owner references move. Mirror
    # `native_inputs` — dropping the field here broke a second generate(3)
    # on retagged hybrid/recombined volumes (same signature as the
    # `_higher_rebind_plan_authority!` order-elevation drop).
    constructors=Dict{Tuple{Int,Int32},MixedMesh}(
        rekey(owner)=>_model_identity_mesh_metadata(mesh,dimension,old_tag,new_tag)
        for (owner,mesh) in previous.surface_constructor_inputs)
    return _ModelMeshAuthority(actual,products,
        Set{Tuple{Int,Int32}}(rekey(owner) for owner in previous.done),
        previous.private_rank,native_inputs,carrier,previous.carrier_rows,
        produced,previous.carrier_cells,constructors)
end

# Rekey every per-entity meshing attribute owned by `(dimension, old_tag)` —
# tag-keyed transfinite dicts first, then the `(dim, tag)`-keyed dicts — and
# retarget compound tag lists and outward-orientation volume entries.
function _model_identity_meshing(
    m::GeoModel,dimension::Int,old_tag::Int,new_tag::Int)
    attributes=m.meshing
    transfinite_curves=copy(attributes.transfinite_curves)
    transfinite_surfaces=copy(attributes.transfinite_surfaces)
    transfinite_volumes=copy(attributes.transfinite_volumes)
    if dimension==1 && haskey(transfinite_curves,old_tag)
        transfinite_curves[new_tag]=pop!(transfinite_curves,old_tag)
    end
    if dimension==2 && haskey(transfinite_surfaces,old_tag)
        transfinite_surfaces[new_tag]=pop!(transfinite_surfaces,old_tag)
    end
    if dimension==3 && haskey(transfinite_volumes,old_tag)
        transfinite_volumes[new_tag]=pop!(transfinite_volumes,old_tag)
    end
    recombine=Dict{Tuple{Int,Int},Float64}()
    extrude=Dict{Tuple{Int,Int},_GeoExtrudeParams}()
    extrude_sources=Dict{Tuple{Int,Int},NTuple{2,Int}}()
    extrude_specs=Dict{Tuple{Int,Int},Any}()
    smoothing=Dict{Tuple{Int,Int},Int}()
    reverse=Dict{Tuple{Int,Int},Bool}()
    algorithm=Dict{Tuple{Int,Int},Int}()
    size_at_params=
        Dict{Tuple{Int,Int},Vector{Tuple{Vector{Float64},Float64}}}()
    size_from_boundary=Dict{Tuple{Int,Int},Int}()
    for (key,value) in attributes.recombine
        recombine[key==(dimension,old_tag) ? (dimension,new_tag) : key]=value
    end
    for (key,value) in attributes.extrude
        extrude[key==(dimension,old_tag) ? (dimension,new_tag) : key]=value
    end
    for (key,(sdim,stag)) in attributes.extrude_sources
        # Rekey the generated entity and retarget a source that itself moved.
        new_key=key==(dimension,old_tag) ? (dimension,new_tag) : key
        extrude_sources[new_key]=(sdim,sdim==dimension ?
            _model_identity_signed_tag(stag,old_tag,new_tag) : stag)
    end
    for (key,value) in attributes.extrude_specs
        extrude_specs[key==(dimension,old_tag) ? (dimension,new_tag) : key]=
            value
    end
    for (key,value) in attributes.smoothing
        smoothing[key==(dimension,old_tag) ? (dimension,new_tag) : key]=value
    end
    for (key,value) in attributes.reverse
        reverse[key==(dimension,old_tag) ? (dimension,new_tag) : key]=value
    end
    for (key,value) in attributes.algorithm
        algorithm[key==(dimension,old_tag) ? (dimension,new_tag) : key]=value
    end
    for (key,value) in attributes.size_at_params
        size_at_params[key==(dimension,old_tag) ?
                       (dimension,new_tag) : key]=value
    end
    for (key,value) in attributes.size_from_boundary
        size_from_boundary[key==(dimension,old_tag) ?
                           (dimension,new_tag) : key]=value
    end
    outward=Set{Int}(dimension==3 ?
        (tag==old_tag ? new_tag : tag for tag in attributes.outward_orientation) :
        attributes.outward_orientation)
    degenerated=Set{Int}(dimension==1 ?
        (tag==old_tag ? new_tag : tag for tag in attributes.degenerated) :
        attributes.degenerated)
    quad_tri=Set{Int}(dimension==3 ?
        (tag==old_tag ? new_tag : tag for tag in attributes.quad_tri) :
        attributes.quad_tri)
    compounds=Pair{Int,Vector{Int}}[
        cdim==dimension ? cdim=>[t==old_tag ? new_tag : t for t in ctags] :
                          cdim=>copy(ctags)
        for (cdim,ctags) in attributes.compounds]
    migrated=ModelMeshingAttributes()
    migrated.transfinite_curves=transfinite_curves
    migrated.transfinite_surfaces=transfinite_surfaces
    migrated.transfinite_volumes=transfinite_volumes
    migrated.recombine=recombine
    migrated.extrude=extrude
    migrated.extrude_sources=extrude_sources
    migrated.extrude_specs=extrude_specs
    migrated.smoothing=smoothing
    migrated.reverse=reverse
    migrated.algorithm=algorithm
    migrated.size_at_params=size_at_params
    migrated.rules=attributes.rules
    migrated.size_from_boundary=size_from_boundary
    migrated.size_callback=attributes.size_callback
    migrated.compounds=compounds
    migrated.outward_orientation=outward
    migrated.orientation_stl=Dict(
        (dimension==2 && tag==old_tag ? new_tag : tag)=>copy(triangles)
        for (tag,triangles) in attributes.orientation_stl)
    migrated.orientation_geo_reverse=Dict(
        (dimension==2 && tag==old_tag ? new_tag : tag)=>flag
        for (tag,flag) in attributes.orientation_geo_reverse)
    migrated.applied_surface_reverse=Set{Int}(
        dimension==2 && tag==old_tag ? new_tag : tag
        for tag in attributes.applied_surface_reverse)
    migrated.layer_nodes=Dict(
        (dimension==2 && tag==old_tag ? new_tag : tag)=>nodes
        for (tag,nodes) in attributes.layer_nodes)
    migrated.discrete_curvatures=attributes.discrete_curvatures
    migrated.degenerated=degenerated
    migrated.quad_tri=quad_tri
    migrated.order=attributes.order
    migrated.transfinite_tri=attributes.transfinite_tri
    migrated.flexible_transfinite=attributes.flexible_transfinite
    migrated.lc_factor=attributes.lc_factor
    migrated.aniso_max=attributes.aniso_max
    migrated.recombine_all=attributes.recombine_all
    migrated.recombine_algo=attributes.recombine_algo
    migrated.recombine_3d_all=attributes.recombine_3d_all
    migrated.recombine_3d_level=attributes.recombine_3d_level
    migrated.recombine_3d_conformity=attributes.recombine_3d_conformity
    migrated.recombine_topology_passes=attributes.recombine_topology_passes
    migrated.recombine_node_repositioning=attributes.recombine_node_repositioning
    migrated.recombine_minimum_quality=attributes.recombine_minimum_quality
    migrated.native_smoothing=attributes.native_smoothing
    migrated.native_max_iter_delaunay3d=attributes.native_max_iter_delaunay3d
    migrated.second_order_linear=attributes.second_order_linear
    migrated.lc_extend_from_boundary=attributes.lc_extend_from_boundary
    migrated.algorithm_switch_on_failure=attributes.algorithm_switch_on_failure
    migrated.refine_steps=attributes.refine_steps
    migrated.allow_swap_angle=attributes.allow_swap_angle
    migrated.first_node_tag=attributes.first_node_tag
    migrated.first_element_tag=attributes.first_element_tag
    migrated.save_without_orphans=attributes.save_without_orphans
    migrated.check_surface_normal_validity=attributes.check_surface_normal_validity
    migrated.cross_field_closest_point=attributes.cross_field_closest_point
    migrated.compound_lc_factor=attributes.compound_lc_factor
    migrated.compound_classify=attributes.compound_classify
    migrated.algorithm_2d=attributes.algorithm_2d
    migrated.algorithm_3d=attributes.algorithm_3d
    migrated.attached=_model_identity_discrete_map(
        attributes.attached,m,dimension,old_tag,new_tag)
    migrated.native_geo_kernel=deepcopy(attributes.native_geo_kernel)
    _native_geo_kernel_retag!(migrated.native_geo_kernel,dimension,old_tag,new_tag)
    migrated.mesh_authority=_model_identity_mesh_authority(
        attributes.mesh_authority,dimension,old_tag,new_tag;carrier_curve_endpoints=m.curves)
    migrated.homology_requests=copy(attributes.homology_requests)
    migrated.imported_num_partitions=attributes.imported_num_partitions
    for (key,members) in attributes.imported_ghost_elements
        moved=key==(dimension,old_tag) ? (dimension,new_tag) : key
        migrated.imported_ghost_elements[moved]=copy(members)
    end
    for (key,receipt) in attributes.imported_entities
        moved=key==(dimension,old_tag) ? (dimension,new_tag) : key
        parent=receipt.parent==(dimension,old_tag) ? (dimension,new_tag) : receipt.parent
        migrated.imported_entities[moved]=(kind=receipt.kind,parent=parent,
            partitions=copy(receipt.partitions))
    end
    migrated.periodic_uid_history=_model_periodic_uid_retag(
        attributes.periodic_uid_history,dimension,old_tag,new_tag)
    migrated.chain_entities=Set{Tuple{Int,Int}}(
        key==(dimension,old_tag) ? (dimension,new_tag) : key
        for key in attributes.chain_entities)
    for (point,birth) in attributes.native_curve_endpoints
        new_point=dimension==0 && point==old_tag ? new_tag : point
        curve=dimension==1 && birth.curve==old_tag ? new_tag : birth.curve
        migrated.native_curve_endpoints[new_point]=
            _ModelNativeCurveEndpoint(curve,birth.node,birth.point)
    end
    # Boundary-layer point classes follow the Point retag (`CompareTwoPoints`
    # metadata keys on vertex tags); the post-view list is global, not
    # entity-keyed, so it crosses the retag unchanged.
    for (tag,cls) in attributes.point_bl
        moved=dimension==0 && tag==old_tag ? new_tag : tag
        migrated.point_bl[moved]=cls
    end
    migrated.post_views=copy(attributes.post_views)
    # `BoundaryLayer Field =` records carry entity tags in their option
    # lists — retag them like every other attribute.
    for (tag,bl) in attributes.boundary_layer_fields
        migrated.boundary_layer_fields[tag]=
            _model_identity_bl_field(bl,dimension,old_tag,new_tag)
    end
    return migrated
end

# Rekey a `(dim, tag) => DiscreteEntity` store and retarget declared boundary
# references to the retagged entity — shared by `m.discrete` and the
# meshing-attribute `attached` store.
function _model_identity_discrete_map(
    source::Dict{Tuple{Int,Int},DiscreteEntity},
    m::GeoModel,dimension::Int,old_tag::Int,new_tag::Int)
    result=Dict{Tuple{Int,Int},DiscreteEntity}()
    for (key,entity) in source
        new_key=key==(dimension,old_tag) ? (dimension,new_tag) : key
        migrated=DiscreteEntity(
            NTuple{2,Int}[
                b[1]==dimension && abs(b[2])==old_tag ?
                    (dimension,sign(b[2])*new_tag) : b
                for b in entity.boundary],
            copy(entity.node_tags),copy(entity.node_coords),
            copy(entity.node_params),copy(entity.element_types),
            copy(entity.element_tags),
            Vector{UInt64}[copy(nodes) for nodes in entity.element_nodes],
            Dict{UInt64,Vector{Float64}}(k=>copy(v) for (k,v) in
                                        entity.aux_params),
            copy(entity.node_native_params),
            entity.geometry_parametrized,entity.place)
        result[new_key]=migrated
    end
    return result
end

# Rekey the discrete-entity store and retarget declared boundary references to
# the retagged entity, matching how native topology references migrate.
function _model_identity_discrete(
    m::GeoModel,dimension::Int,old_tag::Int,new_tag::Int)
    return _model_identity_discrete_map(
        m.discrete,m,dimension,old_tag,new_tag)
end
