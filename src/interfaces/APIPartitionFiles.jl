# The MSH files of a model. A partitioned mesh can have one file
# `<name>_<part>.msh` for each part (`Mesh.PartitionSplitMeshFiles`, the
# command-line flag `-part_split`). An MSH 4.1 file of a part declares all
# entities and parts. It has the cells of its part, the cells between this part
# and others, and as cells of its ghost entity copies of the ghost cells, whose
# owners `$GhostElements` names. MSH 2.2 has no partition entities: its files
# have the cells of their part only.

_partition_nodes(block::ElementBlock,cell::Int)=Base.view(block.nodes,:,cell)
_partition_nodes(block::Elements.SpecialElementBlock,cell::Int)=
    Base.view(block.connectivity,Int(block.offsets[cell]):Int(block.offsets[cell+1])-1)

# The part of each cell of `mesh`, for a mesh that `mesh.partition` gave
# numbers but no partition entities.
function _model_export_labels(state,mesh::MixedMesh)
    record=LAST_MESH_PARTITION[]
    mesh.partition_data===nothing && record!==nothing && record.mesh===state.mesh ||
        return nothing
    public=_mesh_public_tags(record.mesh)
    parts=Dict{UInt64,Int32}(_cache_element_tag(public,index)=>part
        for (index,part) in enumerate(record.element_partitions))
    part(tag)=get(()->throw(ArgumentError("partition files: element $tag has no partition")),
                  parts,tag)
    return (count=Int(record.num_partitions),
        owners=[Int32[part(tag) for tag in tags]
                for tags in mesh.entity_data.external_element_tags])
end

# The cells of the MSH 4.1 file of a part and the ghost cells that it needs as
# copies, by block and column. A cell of its ghost entity is such a copy already.
function _partition_file_cells(mesh::MixedMesh,part::Int,starts)
    data=mesh.entity_data;partition=mesh.partition_data
    top=maximum(Elements._block_dim,mesh.blocks;init=0)
    placed=Set(Int32(tag) for (tag,receiver) in partition.ghost_entities if receiver==part)
    selected=map(mesh.blocks,data.block_entities) do block,entities
        dim=Elements._block_dim(block)
        chosen=falses(length(entities));previous=nothing;own=false
        for (column,tag) in enumerate(entities)
            if tag!==previous
                previous=tag;entity=get(partition.entities,(dim,Int(tag)),nothing)
                own=entity===nothing ? dim==top && tag in placed : Int32(part) in entity.partitions
            end
            chosen[column]=own
        end
        chosen
    end
    copies=Tuple{Int,Int}[]
    for record in partition.ghost_elements
        Int32(part) in record.ghost_partitions || continue
        bi=searchsortedlast(starts,Int(record.element));column=Int(record.element)-starts[bi]+1
        selected[bi][column] || push!(copies,(bi,column))
    end
    return selected,copies
end

# The mesh of the MSH 4.1 file of a part (`nothing`: of all parts): the
# `selected` cells and the `copies` of ghost cells, their nodes and the ones
# that are `used` besides, and the entities. The rows of kept views are not
# divided among the files.
function _partition_file_mesh(mesh::MixedMesh,part,starts,selected,copies;
        used=falses(nnodes(mesh)),entities=mesh.entity_data.entities,
        parted=mesh.partition_data===nothing ? nothing : mesh.partition_data.entities)
    data=mesh.entity_data;partition=mesh.partition_data
    for (block,columns) in zip(mesh.blocks,selected),column in findall(columns)
        used[_partition_nodes(block,column)].=true
    end
    for (bi,column) in copies
        used[_partition_nodes(mesh.blocks[bi],column)].=true
    end
    rows=findall(used)
    inverse=zeros(Int32,nnodes(mesh));inverse[rows]=Int32.(eachindex(rows))
    # Where each cell of the mesh is in the file: for links of special cells by
    # block and column, for ghost records by number.
    place=Dict{Tuple{Int,Int},Elements.ElementRef}();number=Dict{Int,Int}();total=0
    owners=Vector{Int32}[];tags=Vector{UInt64}[]
    for bi in eachindex(mesh.blocks)
        columns=findall(selected[bi])
        isempty(columns) && continue
        push!(owners,data.block_entities[bi][columns])
        push!(tags,data.external_element_tags[bi][columns])
        for (i,column) in enumerate(columns)
            place[(bi,column)]=Elements.ElementRef(length(owners),i)
            number[starts[bi]+column-1]=total+i
        end
        total+=length(columns)
    end
    linked(ref)=get(place,(Int(ref.block),Int(ref.cell)),Elements.ElementRef())
    blocks=Elements.MixedElementBlock[]
    for (bi,block) in enumerate(mesh.blocks)
        columns=findall(selected[bi])
        isempty(columns) && continue
        push!(blocks,block isa ElementBlock ?
            ElementBlock(block.msh,inverse[block.nodes[:,columns]],block.tags[columns]) :
            Elements.SpecialElementBlock(block.msh,
                [inverse[_partition_nodes(block,column)] for column in columns],block.tags[columns];
                parent_refs=linked.(block.parent_refs[columns]),
                domain_refs=linked.(block.domain_refs[:,columns])))
    end
    if !isempty(copies)
        entry=findfirst(entry->entry[2]==part,partition.ghost_entities)
        entry===nothing && throw(ArgumentError(
            "partition files: part $part receives ghost cells but has no ghost entity"))
        tag=Int32(partition.ghost_entities[entry][1])
        for msh in unique!([Int(mesh.blocks[bi].msh) for (bi,_) in copies])
            cells=filter(cell->mesh.blocks[cell[1]].msh==msh,copies)
            nodes=[inverse[_partition_nodes(mesh.blocks[bi],column)] for (bi,column) in cells]
            push!(blocks,mesh.blocks[first(cells)[1]] isa ElementBlock ?
                ElementBlock(msh,reduce(hcat,nodes)) : Elements.SpecialElementBlock(msh,nodes))
            push!(owners,fill(tag,length(cells)))
            push!(tags,[data.external_element_tags[bi][column] for (bi,column) in cells])
            for (i,(bi,column)) in enumerate(cells);number[starts[bi]+column-1]=total+i;end
            total+=length(cells)
        end
        # A mesh read from a file has no record of its ghost entities.
        key=(Elements._block_dim(last(blocks)),Int(tag))
        if !haskey(entities,key)
            corners=unique!(reduce(vcat,[_partition_nodes(mesh.blocks[bi],column)
                                         for (bi,column) in copies]))
            entities=merge(entities,Dict(key=>
                Elements.MixedEntity(key[1],tag,_partition_bounds(mesh.coords,corners))))
        end
    end
    metadata=Elements.MixedEntityData(entities;node_entities=data.node_entities[rows],
        node_parametric=data.node_parametric[rows],
        external_node_tags=data.external_node_tags[rows],block_entities=owners,
        external_element_tags=tags,_native_mesh_tags=data.native_mesh_tags)
    # The file has a record for each of its copies, with this part as receiver.
    parts=partition===nothing ? nothing : Elements.MixedPartitionData(partition.num_partitions;
        entities=parted,ghost_entities=partition.ghost_entities,
        ghost_elements=Elements.MixedGhostElement[Elements.MixedGhostElement(
            number[Int(record.element)],record.partition,
            part===nothing ? record.ghost_partitions : Int32[part])
            for record in partition.ghost_elements if part===nothing ?
                haskey(number,Int(record.element)) : Int32(part) in record.ghost_partitions])
    links=Elements.MixedPeriodicLink[Elements.MixedPeriodicLink(link.dim,link.slave_entity,
            link.master_entity,inverse[link.slave_nodes],inverse[link.master_nodes];affine=link.affine)
        for link in mesh.periodic_links
        if all(node->used[node],link.slave_nodes) && all(node->used[node],link.master_nodes)]
    return MixedMesh(mesh.coords[:,rows],blocks;entity_data=metadata,
        elementary_entities=owners,physical_names=mesh.physical_names,periodic_links=links,
        ancillary_sections=mesh.ancillary_sections,partition_data=parts)
end

# The mesh of an MSH 4.1 file without the entities that belong to none of the
# highest dimension (`Mesh.SaveWithoutOrphans`). It has the nodes on the other
# entities and all nodes of their cells. Surfaces do not name embedded Curves
# that are left out: Gmsh does, and warns when it reads its file.
function _without_orphans(mesh::MixedMesh,ungrouped::Bool)
    data=mesh.entity_data;partition=mesh.partition_data
    declared=partition===nothing ? data.entities : merge(data.entities,partition.entities)
    orphans=_orphan_entities(key->declared[key].boundaries,keys(declared))
    isempty(orphans) && return mesh
    grouped=!ungrouped && any(entity->!isempty(entity.physical_tags),values(declared))
    saved(key)=!(key in orphans) && (!grouped || !isempty(declared[key].physical_tags))
    kept(table)=typeof(table)(key=>Elements.MixedEntity(Elements._TRUSTED_MIXED_STORAGE,
            entity.dim,entity.tag,entity.bbox,entity.signed_physical_tags,entity.boundaries,
            filter(curve->!((1,curve) in orphans),entity.embedded_curves),
            entity.partitions,entity.parent)
        for (key,entity) in table if !(key in orphans))
    selected=[BitVector(!((Elements._block_dim(block),tag) in orphans) for tag in owners)
              for (block,owners) in zip(mesh.blocks,data.block_entities)]
    return _partition_file_mesh(mesh,nothing,Elements._block_cell_starts(mesh),selected,
        Tuple{Int,Int}[];used=BitVector(saved(owner) for owner in data.node_entities),
        entities=kept(data.entities),
        parted=partition===nothing ? nothing : kept(partition.entities))
end

# Writes a mesh as one MSH file or, with `split`, as one file for each part.
# `model` has the options that number the file and leave out entities, `labels`
# the parts of a mesh without partition entities. The other arguments are
# those of `Elements._write_mixed_msh`.
function _write_model_msh(path,mesh::MixedMesh,model,group_lists;version,split::Bool=false,
                          labels=nothing,ungrouped::Bool=false,options...)
    settings=model.meshing
    count=labels!==nothing ? labels.count :
        mesh.partition_data===nothing ? 0 : Int(mesh.partition_data.num_partitions)
    if version<3
        mesh.partition_data===nothing || @warn "MSH 2.2 has no partition entities: the file names " *
            "the partitions of each element and leaves out the elements between partitions"
        partitions=labels===nothing ? nothing : Elements._Msh2Partitions(
            mesh.entity_data.block_entities,labels.owners,Dict{UInt64,Vector{Int32}}())
        return Elements._write_mixed_msh(path,mesh,group_lists;version,partitions,ungrouped,repeated_cells=true,
            parts=split ? count : 0,
            first_tags=(settings.first_node_tag,settings.first_element_tag),options...)
    end
    publish(path,mesh)=Elements._write_mixed_msh(path,settings.save_without_orphans ?
        _without_orphans(mesh,ungrouped) : mesh,group_lists;version,repeated_cells=true,options...)
    split && count>0 || return publish(path,mesh)
    starts=Elements._block_cell_starts(mesh)
    for part in 1:count
        selected,copies=labels===nothing ? _partition_file_cells(mesh,part,starts) :
            ([owners.==part for owners in labels.owners],Tuple{Int,Int}[])
        publish(splitext(path)[1]*"_$part.msh",
            _partition_file_mesh(mesh,part,starts,selected,copies))
    end
    return path
end
