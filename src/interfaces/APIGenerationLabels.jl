# A retained Point record can own its cell while its mesh vertex is cache-owned.
# Read-only Point query products use a detached geometric view; the published
# native cache and its support rows are never converted or replaced.
function _public_point_query_mesh(model,cached,entity,caller;selected_tags=nothing)
    # Cache-only Point queries already have a geometric adapter and require no
    # owner classification. This detached view adds retained raw Point cells.
    public=_mesh_public_tags(LAST_MESH[]);complete=_query_rows_cached(cached)
    raw(key,record)=if !_cache_covers_record(public,key...)
        15 in record.element_types
    else
        # A query that reads the cached mesh has found all elements in it.
        !complete && 15 in record.element_types &&
            (rest=_record_rest_locked(public,record);rest!==nothing && 15 in rest.element_types)
    end
    any(raw(key,record) for records in (model.discrete,model.meshing.attached) for (key,record) in records) ||
        return nothing
    _settle_session_locked()
    tags,nodes=_get_elements_by_type(15,entity)
    selected=selected_tags===nothing ? collect(eachindex(tags)) :
        [index for index in eachindex(tags) if tags[index] in selected_tags]
    node_positions=Dict{UInt64,Int32}()
    external_nodes=UInt64[];coordinates=NTuple{3,Float64}[]
    node_owners=Tuple{Int,Int32}[];cell_owners=Int32[]
    cells=zeros(Int32,1,length(selected));entities=Dict{Tuple{Int,Int},Elements.MixedEntity}()
    for (column,index) in enumerate(selected)
        external=nodes[index]
        coordinate=_mesh_public_node_coords(model,cached,external)
        coordinate===nothing && throw(ArgumentError("$caller: Point node tag $external has no coordinates"))
        _,_,_,point=_get_element_native_lookup_live(tags[index])
        position=get(node_positions,external,Int32(0))
        if position==0
            position=Int32(length(external_nodes)+1)
            node_positions[external]=position
            push!(external_nodes,external);push!(coordinates,coordinate)
            push!(node_owners,(0,Int32(point)))
        end
        cells[1,column]=position;push!(cell_owners,Int32(point))
        get!(entities,(0,point),Elements.MixedEntity(0,point,coordinate))
    end
    isempty(selected) && return nothing
    data=Elements._native_mixed_entity_data(entities;node_entities=node_owners,
        node_parametric=fill(nothing,length(external_nodes)),external_node_tags=external_nodes,
        block_entities=[cell_owners],external_element_tags=[tags[selected]])
    coords=zeros(3,length(coordinates))
    for (index,coordinate) in enumerate(coordinates),axis in 1:3
        coords[axis,index]=coordinate[axis]
    end
    return MixedMesh(coords,[ElementBlock(15,cells)];entity_data=data)
end

function _public_point_locations(model,cached,p,strict,caller)
    mesh=_public_point_query_mesh(model,cached,-1,caller)
    mesh===nothing && return nothing,Int[]
    tags=_locate_elements(_MixedMeshLocator(mesh),p,0,strict,caller)
    return mesh,sort!(Int.(tags);by=tag->_cache_element_tag(mesh,tag))
end
