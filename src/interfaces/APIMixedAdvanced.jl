# Native mixed cache operations. Connectivity keeps its actual MSH family.

# `cached` with each group of nodes within `tol` of each other merged into the
# first one in Gmsh's order, among the `admitted` nodes. `replacement` gives the
# row of the node that takes the place of each, `remap` its row in the result.
function _mixed_merge_coincident_nodes(cached,class,tol,caller;pairs=(),admitted=_->true)
    count=nnodes(cached)
    replacement=collect(Int32,1:count)
    groups=_NodeCoincidences(Int32,tol)
    public_tags=class===nothing ? nothing : class.public_tags
    # Gmsh visits classified entities in dimension/tag order. Public tag order
    # does not select the survivor of two coincident sparse-tag vertices.
    candidates=_duplicate_node_rows(class,pairs,count;classified_order=public_tags!==nothing)
    for node in candidates
        admitted(node) || continue
        point=(cached.coords[1,node],cached.coords[2,node],cached.coords[3,node])
        replacement[node]=_node_representative!(groups,point,Int32(node))
    end
    keep=BitVector([replacement[node]==node for node in 1:count])
    remap=zeros(Int32,count)
    next=Int32(0)
    for node in 1:count
        keep[node] && (next+=1;remap[node]=next)
    end
    for node in 1:count
        remap[node]=remap[replacement[node]]
    end
    all(keep) && return (;mesh=cached,new_class=class,replacement,remap,keep,candidates)
    blocks=ElementBlock[ElementBlock(block.msh,remap[block.nodes],block.tags)
                        for block in cached.blocks]
    links=_mixed_remap_periodic_nodes(cached,remap,caller)
    mesh=_mixed_rebuild_metadata(cached,blocks;node_order=findall(keep),
                                 merged_nodes=remap,periodic_links=links)
    new_class=class===nothing ? nothing : _mixed_rebind_class(class,mesh;
        node_entities=class.node_entities[keep],primary_map=remap,
        public_node_tags=public_tags===nothing ? nothing : public_tags.node_tags[keep])
    return (;mesh,new_class,replacement,remap,keep,candidates)
end

# `Coherence Mesh` in a script (`GModel::removeDuplicateMeshVertices`).
function _mixed_remove_duplicate_nodes_plan(source,actual,class,caller;node_max,element_max)
    tol=_duplicate_node_tolerance(source,actual,_discrete_mesh_records(source;include_authoritative=true))
    merged=_mixed_merge_coincident_nodes(actual,class,tol,caller)
    tags=actual.entity_data.external_node_tags
    _dim01_reconcile_records!(source,model_entities(source),merged.mesh,
        Dict(tags[row]=>tags[merged.replacement[row]] for row in eachindex(tags)))
    return (model=source,mesh=merged.mesh,class=merged.new_class,
        node_tag_map=Dict(tag=>tag for tag in tags[merged.keep]),
        max_node_tag=max(node_max,maximum(tags;init=UInt64(0))),
        max_element_tag=max(element_max,maximum((maximum(row;init=UInt64(0))
            for row in actual.entity_data.external_element_tags);init=UInt64(0))))
end

function _mixed_remove_duplicate_nodes!(model,cached,pairs,records,caller,tol)
    class=_cached_classification_locked(cached)
    (isempty(pairs) || class!==nothing ||
     all(pair->haskey(model.discrete,pair) || haskey(model.meshing.attached,pair),pairs)) ||
        throw(ArgumentError("$caller: selective duplicate removal requires classification metadata"))
    selected=(isempty(pairs) || class===nothing) ? nothing :
             _mesh_selected_entities(model,class,pairs,caller)
    scan_cache=class!==nothing || isempty(pairs)
    record_pairs=isempty(pairs) ? nothing : collect(Tuple{Int,Int},pairs)
    count=nnodes(cached)
    public_tags=class===nothing ? nothing : class.public_tags
    merged=_mixed_merge_coincident_nodes(cached,class,tol,caller;pairs,
        admitted=node->scan_cache && (selected===nothing || class.node_entities[node] in selected))
    (;mesh,new_class,replacement,remap,keep,candidates)=merged
    if !all(keep)
        for (_,_,record) in records,connectivity in record.element_nodes,i in eachindex(connectivity)
            tag=connectivity[i]
            dense=public_tags===nothing ? (1<=tag<=count ? Int(tag) : 0) :
                                          get(public_tags.node_indices,UInt64(tag),0)
            dense!=0 && (connectivity[i]=public_tags===nothing ? UInt64(remap[dense]) :
                         _cache_node_tag(public_tags,replacement[dense]))
        end
        _replace_mesh_cache_locked!(mesh,new_class;preserve_visibility=public_tags!==nothing)
        cached=mesh
    end
    isempty(records) && return _finish_duplicate_nodes!(!all(keep))
    keepers=_NodeCoincidences(UInt64,tol)
    for node in candidates
        keep[node] || continue
        (scan_cache && (selected===nothing || class.node_entities[node] in selected)) || continue
        point=(cached.coords[1,remap[node]],cached.coords[2,remap[node]],cached.coords[3,remap[node]])
        _node_representative!(keepers,point,public_tags===nothing ? UInt64(remap[node]) :
                             _cache_node_tag(public_tags,node))
    end
    changed=_record_dedup_nodes!(records,record_pairs,keepers)
    return _finish_duplicate_nodes!(changed || !all(keep))
end

function _mixed_remove_duplicate_elements!(model,cached,pairs,records,caller)
    class=_cached_classification_locked(cached)
    class===nothing && throw(ArgumentError("$caller: duplicate-element removal requires classification metadata"))
    selected=isempty(pairs) ? nothing : _mesh_selected_entities(model,class,pairs,caller)
    record_selected=isempty(pairs) ? nothing : Set{Tuple{Int,Int}}(pairs)
    seen=Set{Tuple{Int32,Int32,Tuple}}()
    selections=Vector{Int}[]
    changed=false
    for (bi,(msh,dim,_,cells,cell_owners)) in enumerate(_cache_catalog(cached,class))
        keep=trues(size(cells,2))
        for column in axes(cells,2)
            (selected===nothing || (dim,cell_owners[column]) in selected) || continue
            key=(msh,cell_owners[column],Tuple(sort!(collect(@view cells[:,column]))))
            if key in seen
                keep[column]=false;changed=true
            else
                push!(seen,key)
            end
        end
        push!(selections,findall(keep))
    end
    if changed
        mesh,class=_mixed_select_columns(cached,class,selections)
        _replace_mesh_cache_locked!(mesh,class;preserve_visibility=class.public_tags!==nothing)
        cached=mesh
    end
    for (dim,tag,record) in records
        (record_selected===nothing || (dim,tag) in record_selected) || continue
        seed=nothing
        if !haskey(model.discrete,(dim,tag))
            seed=Vector{UInt64}[]
            for (_,dimension,_,cells,cell_owners) in _cache_catalog(cached,class)
                dimension==dim || continue
                for column in axes(cells,2)
                    cell_owners[column]==tag && push!(seed,sort!(
                        _cache_node_tags(class.public_tags,@view cells[:,column])))
                end
            end
        end
        changed |= _record_dedup_elements!(record,seed)
    end
    changed && _native_lookup_invalidate_locked!()
    return nothing
end

function _partition_elements_simple(mesh::MixedMesh,num_partitions::Int)
    blocks=_cache_native_blocks(mesh)
    total=last(_mesh_element_offsets(mesh))
    incidence=[Int[] for _ in 1:nnodes(mesh)]
    block_ids=Vector{Int}(undef,total);columns=Vector{Int}(undef,total)
    tag=0
    for (bi,(_,cells,_)) in enumerate(blocks),column in axes(cells,2)
        tag+=1;block_ids[tag]=bi;columns[tag]=column
        for row in axes(cells,1)
            push!(incidence[cells[row,column]],tag)
        end
    end
    assignment=zeros(Int32,total)
    quota=cld(total,num_partitions)
    assigned=0;seed=1;part=0
    queue=Int[];neighbors=Int[]
    while assigned<total
        part=min(part+1,num_partitions)
        target=part==num_partitions ? total : min(assigned+quota,total)
        while assigned<target
            empty!(queue)
            while seed<=total && assignment[seed]!=0;seed+=1;end
            seed>total && break
            push!(queue,seed);assignment[seed]=Int32(part);assigned+=1
            head=1
            while head<=length(queue) && assigned<target
                element=queue[head];head+=1
                cells=blocks[block_ids[element]][2];column=columns[element]
                empty!(neighbors)
                for row in axes(cells,1)
                    append!(neighbors,incidence[cells[row,column]])
                end
                sort!(unique!(neighbors))
                for neighbor in neighbors
                    assignment[neighbor]==0 || continue
                    assignment[neighbor]=Int32(part);assigned+=1
                    push!(queue,neighbor)
                    assigned<target || break
                end
            end
        end
    end
    return assignment
end

function _mesh_entity_element_tags(class,model,dimension::Int,entity::Int,cached::MixedMesh)
    result=Int[]
    for (_,dim,offset,_,owners) in _cache_catalog(cached,class)
        dim==dimension || continue
        for (column,owner) in enumerate(owners)
            owner==entity && push!(result,offset+column)
        end
    end
    return result
end
