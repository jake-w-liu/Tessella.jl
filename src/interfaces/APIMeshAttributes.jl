# The mesh keeps copies of what the model says about the physical groups: the
# first group of the entity on each cell, the groups in the record of each
# entity, and the group names. A change of groups or names leaves the nodes and
# cells alone, so these copies are renewed and the mesh stays, as in Gmsh.
# They are written in place: the classification, the locator, the partition and
# the visibility flags are bound to the mesh object. The API only gives out
# copies of it.

# The groups of every entity that has one, in increasing order. The mesh uses
# zero for "no group", so group zero is only known to the model.
function _mesh_groups(m::GeoModel)
    groups=Dict{Tuple{Int,Int32},Vector{Int32}}()
    for ((dim,group),members) in m.physical
        group==0 && continue
        for member in members
            push!(get!(()->Int32[],groups,(dim,Int32(member))),Int32(group))
        end
    end
    foreach(list->unique!(sort!(list)),values(groups))
    return groups
end

# Cells come in runs of one owner, so the table is asked once per run.
function _renew_cell_groups!(tags::Vector{Int32},dim::Int,owners,groups)
    length(tags)==length(owners) || return tags
    last=nothing;group=Int32(0)
    for (cell,owner) in enumerate(owners)
        if owner!==last
            last=owner
            list=get(groups,(dim,Int32(owner)),nothing)
            group=list===nothing ? Int32(0) : first(list)
        end
        tags[cell]=group
    end
    return tags
end

function _renew_entity_groups!(entities,groups)
    for ((dim,tag),entity) in entities
        list=get(groups,(dim,Int32(tag)),nothing)
        empty!(entity.physical_tags)
        list===nothing || append!(entity.physical_tags,list)
    end
    return entities
end

# `owners` lists, block by block, the entity of every cell.
function _renew_mesh_groups!(mesh::MixedMesh,owners,groups,names)
    for (block,list) in zip(mesh.blocks,owners)
        _renew_cell_groups!(block.tags,msh_dimension(block.msh),list,groups)
    end
    mesh.entity_data===nothing || _renew_entity_groups!(mesh.entity_data.entities,groups)
    mesh.partition_data===nothing || _renew_entity_groups!(mesh.partition_data.entities,groups)
    if mesh.physical_names!==names
        empty!(mesh.physical_names)
        merge!(mesh.physical_names,names)
    end
    return mesh
end
function _renew_mesh_groups!(mesh::Mesh,owners,groups,names)
    for (dim,(tags,list)) in enumerate(zip((mesh.seg_tag,mesh.tri_tag,mesh.tet_tag),owners))
        _renew_cell_groups!(tags,dim,list,groups)
    end
    return mesh
end

_mesh_block_owners(mesh::Mesh,class)=
    class===nothing ? nothing : (class.seg_entities,class.tri_entities,class.tet_entities)
function _mesh_block_owners(mesh::MixedMesh,class)
    mesh.entity_data===nothing || return mesh.entity_data.block_entities
    mesh.elementary_entities===nothing || return mesh.elementary_entities
    return class===nothing ? nothing : [owners for (_,_,_,_,owners) in _cache_catalog(mesh,class)]
end

function _renew_mesh_groups_locked!()
    m=_model_locked()
    mesh=LAST_MESH[];authority=m.meshing.mesh_authority
    mesh===nothing && (authority===nothing || authority.mesh===nothing) && return nothing
    groups=_mesh_groups(m);names=Model._model_projection_physical_names(m)
    function renew(part,class=nothing)
        owners=_mesh_block_owners(part,class)
        owners===nothing || _renew_mesh_groups!(part,owners,groups,names)
        return nothing
    end
    if mesh!==nothing
        class=_cached_classification_locked(mesh)
        renew(mesh,class)
        overlay=_high_order_overlay(mesh)
        overlay===nothing || overlay isa P2TriMesh && copyto!(overlay.tri_tag,mesh.tri_tag)
        overlay isa P2Mesh && copyto!(overlay.tet_tag,mesh.tet_tag)
    end
    authority===nothing && return nothing
    actual=authority.mesh
    actual===nothing || actual===mesh || renew(actual)
    # These two are compared with the mesh. The other parts of the authority,
    # the geometry carrier and the native inputs, hold no groups.
    foreach(renew,values(authority.surface_constructor_inputs))
    for ((dim,tag),product) in authority.products,block in product.blocks
        msh_dimension(block.msh)==dim &&
            _renew_cell_groups!(block.tags,dim,Iterators.repeated(tag,length(block.tags)),groups)
    end
    return nothing
end

# `set_tag` gives one entity another tag. Its nodes and cells stay as they are;
# only the entity they are classified on is renamed. `before` is the mesh
# authority of the model before the renaming, which the model has renamed itself.
function _rename_mesh_entity_locked!(before,dim::Int,old::Int,new::Int)
    mesh=LAST_MESH[]
    mesh===nothing && return nothing
    class=_cached_classification_locked(mesh)
    authority=_model_locked().meshing.mesh_authority
    renamed=before!==nothing && before.mesh===mesh ? authority.mesh :
        Model._model_identity_mesh_metadata(mesh,dim,old,new)
    LAST_MESH[]=renamed
    LAST_MESH_CLASS[]=class===nothing ? nothing : _renamed_classification(class,renamed,dim,old,new)
    LAST_MESH_LOCATOR[]=nothing
    LAST_MIXED_MESH_LOCATOR[]=nothing
    LAST_MESH_HIGH_ORDER_MIDS[]=Tuple{Int,Int32}[owner==(dim,Int32(old)) ? (dim,Int32(new)) : owner
        for owner in LAST_MESH_HIGH_ORDER_MIDS[]]
    partition=LAST_MESH_PARTITION[]
    partition===nothing || (LAST_MESH_PARTITION[]=_MeshPartition(renamed,
        partition.num_partitions,partition.element_partitions))
    _native_lookup_invalidate_locked!()
    return nothing
end

function _renamed_classification(class,mesh,dim::Int,old::Int,new::Int)
    source=(dim,Int32(old));target=(dim,Int32(new))
    rename(owner)=owner==source ? target : owner
    tags(at::Int,list)=at==dim ? Int32[tag==old ? new : tag for tag in list] : list
    supports(table)=Dict(key=>rename(owner) for (key,owner) in table)
    public=class.public_tags
    return _MeshClassification(mesh,rename(class.entity),
        Tuple{Int,Int32}[rename(owner) for owner in class.entities],
        Tuple{Int,Int32}[rename(owner) for owner in class.node_entities],
        Dict{Tuple{Int,Int32},Vector{Int32}}(rename(owner)=>tags(owner[1]-1,list)
            for (owner,list) in class.boundaries),
        tags(1,class.seg_entities),tags(2,class.tri_entities),tags(3,class.tet_entities),
        Dict{Int,Vector{Int32}}(msh=>tags(msh_dimension(msh),list) for (msh,list) in class.cell_entities),
        public===nothing ? nothing : _CachePublicTags(mesh,public.node_tags,public.element_tags,
            public.node_indices,public.element_indices,
            Set{Tuple{Int,Int32}}(rename(owner) for owner in public.authority)),
        supports(class.edge_entities),supports(class.face_entities),supports(class.quad_entities),
        class.node_parametric,class.mid_parametric,class.mid_keys)
end

# The mesh of a script after `Delete`, `Coherence` or a Boolean operation: the
# nodes and cells of the `removed` entities go, those of the others stay.
function _drop_removed_entities_plan(source,actual,class,removed,caller;node_max,element_max)
    gone=Set{Tuple{Int,Int32}}((dim,Int32(tag)) for (dim,tag) in removed)
    links=filter(link->!((Int(link.dim),link.slave_entity) in gone ||
        (Int(link.dim),link.master_entity) in gone),actual.periodic_links)
    if length(links)<length(actual.periodic_links)
        actual=_mixed_rebuild_metadata(actual,actual.blocks;periodic_links=links)
        class=_mixed_rebind_class(class,actual)
    end
    node_max=max(node_max,maximum(actual.entity_data.external_node_tags;init=UInt64(0)))
    for tags in actual.entity_data.external_element_tags
        element_max=max(element_max,maximum(tags;init=UInt64(0)))
    end
    mesh,class=_clear_classified_mesh(actual,class,gone)
    # Entities as the model has them now: `Coherence` gives a Curve other end Points.
    assembly=_Dim01Assembly(_Dim01Node[],_Dim01Cell[],Dict{UInt64,Int32}(),
        node_max,element_max,Int(typemax(Int32)),Int(typemax(Int32)),String(caller))
    _dim01_ingest!(assembly,source,mesh,class)
    entities,_=_dim01_entities(source,model_entities(source),assembly,eachindex(assembly.nodes))
    data=mesh.entity_data
    mesh=MixedMesh(mesh.coords,mesh.blocks;physical_names=mesh.physical_names,
        entity_data=Elements._native_mixed_entity_data(entities;node_entities=data.node_entities,
            node_parametric=data.node_parametric,external_node_tags=data.external_node_tags,
            block_entities=data.block_entities,external_element_tags=data.external_element_tags),
        elementary_entities=data.block_entities,periodic_links=mesh.periodic_links,
        ancillary_sections=mesh.ancillary_sections,data_sections=mesh.data_sections,
        partition_data=mesh.partition_data)
    return (model=source,mesh=mesh,class=_mixed_rebind_class(class,mesh),
        node_tag_map=Dict(tag=>tag for tag in data.external_node_tags),
        max_node_tag=node_max,max_element_tag=element_max)
end

# After entities left the model, or got a new shape (`rebound`): their nodes and
# cells go, those of the other entities stay.
function _drop_removed_entities_locked!(rebound=())
    mesh=LAST_MESH[]
    mesh===nothing && return nothing
    class=_cached_classification_locked(mesh)
    # Without a classification no node or cell can be told from another.
    class===nothing && return _replace_mesh_cache_locked!(nothing)
    owners=Set(class.node_entities)
    for (_,dim,_,_,list) in _cache_catalog(mesh,class),tag in list
        push!(owners,(dim,tag))
    end
    m=_model_locked()
    gone(dim,tag)=(Int(dim),Int(tag)) in rebound || !_model_entity_known(m,Int(dim),Int(tag))
    removed=sort!([(dim,Int(tag)) for (dim,tag) in owners if gone(dim,tag)];rev=true)
    isempty(removed) && return nothing
    length(removed)==length(owners) && return _replace_mesh_cache_locked!(nothing)
    if mesh isa MixedMesh
        links=filter(link->!gone(link.dim,link.slave_entity) && !gone(link.dim,link.master_entity),
            mesh.periodic_links)
        if length(links)<length(mesh.periodic_links)
            mesh=_mixed_rebuild_metadata(mesh,mesh.blocks;periodic_links=links)
            _replace_mesh_cache_locked!(mesh,_mixed_rebind_class(class,mesh);
                preserve_visibility=true,reconcile_records=false)
        end
    end
    _clear_mesh_native_lookup_live(removed)
    return nothing
end

# What the nodes and cells of a mesh depend on.
_geometry_state(m::GeoModel)=map(deepcopy,(m.points,m.curves,m.curve_control_points,m.curve_types,
    m.curve_geometry,m.loops,m.surfaces,m.surface_types,m.surface_geometry,m.surface_loops,m.volumes))

# `set_periodic` on a meshed model. A mesh whose nodes already fit the relations
# stays and gets their links, as in Gmsh. Any other mesh has to be made again
# before it can be periodic. (Gmsh pairs each of its nodes with the nearest one
# instead, which is no correspondence.) `parameters` are those of the Curves
# before the call: the model forgets the ones of a new slave, but they still
# describe the nodes of a mesh that stays.
function _link_periodic_mesh_locked!(parameters,caller)
    mesh=LAST_MESH[]
    mesh===nothing && return nothing
    m=_model_locked()
    actual,class=_dim01_actual_cache(mesh,_cached_classification_locked(mesh);
        physical_names=Model._model_projection_physical_names(m))
    links=actual isa MixedMesh && class!==nothing && class.public_tags!==nothing ?
        _declared_periodic_links(m,actual,class,caller) : nothing
    links===nothing && return _replace_mesh_cache_locked!(nothing)
    foreach(((curve,values),)->get!(m.curve_params,curve,values),parameters)
    linked=_mixed_rebuild_metadata(actual,actual.blocks;periodic_links=links)
    class=_mixed_rebind_class(class,linked)
    linked,class=_periodic_uid_history_source(m,linked,class,caller)
    _replace_mesh_cache_locked!(linked,class;preserve_visibility=true,reconcile_records=false)
    return nothing
end

# The links of the mesh for the relations of the model, or nothing if some nodes
# do not fit.
function _declared_periodic_links(m,mesh,class,caller)
    types=Dict{Tuple{Int,Int32},Vector{Int32}}()
    for (msh,dim,_,_,owners) in _cache_catalog(mesh,class),owner in owners
        push!(get!(()->Int32[],types,(dim,owner)),msh)
    end
    links=Elements.MixedPeriodicLink[link for link in mesh.periodic_links
        if link.dim!=0 && !haskey(m.periodic,(Int(link.dim),Int(link.slave_entity)))]
    curves=Model.ModelPeriodicConstraint[]
    for ((dim,slave),constraint) in sort!(collect(m.periodic);by=first)
        dim==3 && continue
        master=abs(Int(constraint.master_entity))
        cells=get(types,(dim,Int32(slave)),nothing)
        cells==get(types,(dim,Int32(master)),nothing) || return nothing
        cells===nothing && continue
        if dim==1
            pairs=_dim01_periodic_uid_nodes(m,mesh,class,slave,caller;include_high_order=true)
            pairs===nothing && return nothing
            slaves,masters=pairs.slave_nodes,pairs.master_nodes
            push!(curves,constraint)
            push!(links,Elements.MixedPeriodicLink(1,slave,master,slaves,masters;affine=constraint.affine))
        else
            history=get(m.meshing.periodic_uid_history,(2,slave),nothing)
            history===nothing && return nothing
            row(tag)=get(class.public_tags.node_indices,tag,0)
            slaves=[row(pair.slave) for pair in history.primary]
            masters=[row(pair.master) for pair in history.primary]
            all(>(0),slaves) && all(>(0),masters) && allunique(masters) || return nothing
        end
        _periodic_nodes_fit(mesh,constraint,slaves,masters,caller) || return nothing
    end
    points=Dict(tag=>Int32(row) for (row,(dim,tag)) in enumerate(class.node_entities) if dim==0)
    parents=Model._model_periodic_endpoint_forest(m,curves,caller)
    for link in mesh.periodic_links
        link.dim==0 && !haskey(parents,Int(link.slave_entity)) && push!(links,link)
    end
    for (slave,(master,affine)) in sort!(collect(parents);by=first)
        (slave==master || !haskey(points,slave) || !haskey(points,master)) && continue
        push!(links,Elements.MixedPeriodicLink(0,slave,master,
            Int32[points[slave]],Int32[points[master]];affine))
    end
    return links
end

function _periodic_nodes_fit(mesh,constraint,slaves,masters,caller)
    constraint.affine===nothing && return true
    coefficients,translation=_periodic_affine_3x4(constraint.affine)
    return all(zip(slaves,masters)) do (slave,master)
        image=Model._model_affine_point(coefficients,translation,
            _node_xyz(mesh.coords,master),caller,Int(master))
        Model._model_point_distance(image,_node_xyz(mesh.coords,slave))<=constraint.atol
    end
end
