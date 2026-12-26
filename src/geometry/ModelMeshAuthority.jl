# Actual entity products retain storage rank independently of public labels.
# The authority is replaced with its mesh; geometry and connectivity edits must
# rebuild it before a subsequent generation consumes it.
using ..Elements: _msh_primary_nodes,msh_spec
struct _ModelMeshProduct
    owner::Tuple{Int,Int32}
    rows::Vector{Int32}
    blocks::Vector{ElementBlock}
    element_tags::Vector{Vector{UInt64}}
end

include("ModelMeshEmittedProjection.jl")

# Tables derived from an authority's mesh, built when first asked for and kept
# with the authority, so that the producers of a pass share one instead of each
# building its own from every node. They are no part of what an authority
# means: two authorities of one mesh differ at most in what is cached here.
mutable struct _ModelMeshDerived
    label_rows::Union{Nothing,Dict{UInt64,Int}}
    label_max::Union{Nothing,UInt64}
    # Curve chains read from the products (`_model_mesh_curve_births`), for
    # the products and producer rows they were read from; see there.
    births::Any
    # Detached Surface and Region producers read the same authority.
    lock::ReentrantLock
end
_ModelMeshDerived()=_ModelMeshDerived(nothing,nothing)
_ModelMeshDerived(label_rows,label_max)=_ModelMeshDerived(label_rows,label_max,nothing,ReentrantLock())

# The Curve chains of one authority's products and producer rows. Authorities
# that share a mesh share their derived tables, but not always their products
# or producer rows, so the cache names the ones it was read from.
struct _ModelMeshBirthCache
    mesh::Any
    products::Any
    producer_rows::Any
    table::Dict{Int,Any}
end
Base.show(io::IO,::_ModelMeshDerived)=print(io,"_ModelMeshDerived()")

struct _ModelMeshAuthority
    mesh::Union{Nothing,MixedMesh}
    products::Dict{Tuple{Int,Int32},_ModelMeshProduct}
    done::Set{Tuple{Int,Int32}}
    private_rank::Vector{UInt64}
    native_inputs::Dict{Tuple{Int,Int32},Union{Mesh,MixedMesh}}
    carrier::Union{Nothing,Mesh,MixedMesh}
    carrier_rows::Vector{Int32}
    producer_rows::Dict{Tuple{Int,Int32},Vector{Int32}}
    carrier_cells::Vector{Vector{Union{Nothing,UInt64}}}
    surface_constructor_inputs::Dict{Tuple{Int,Int32},MixedMesh}
    emitted_geometry::Union{Nothing,_ModelMeshEmittedReceipt}
    derived::_ModelMeshDerived
end

# A reconstruction over another mesh starts without derived tables.
_ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows,
        producer_rows,carrier_cells,surface_constructor_inputs,emitted_geometry)=
    _ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows,
        producer_rows,carrier_cells,surface_constructor_inputs,emitted_geometry,
        _ModelMeshDerived())

# The row of every node label of the actual mesh. Read-only: it is shared by
# everything that holds this authority.
function _model_mesh_label_rows(authority::_ModelMeshAuthority)
    derived=authority.derived
    @lock derived.lock begin
        if derived.label_rows===nothing
            derived.label_rows=Dict(tag=>row for (row,tag) in
                enumerate(authority.mesh.entity_data.external_node_tags))
        end
        return derived.label_rows
    end
end

# The largest node label of the actual mesh, zero for an empty one.
function _model_mesh_label_max(authority::_ModelMeshAuthority)
    derived=authority.derived
    @lock derived.lock begin
        if derived.label_max===nothing
            derived.label_max=maximum(authority.mesh.entity_data.external_node_tags;init=UInt64(0))
        end
        return derived.label_max
    end
end

# Every authority reconstruction invalidates the old emitted constructor receipt.
_ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows,
        producer_rows,carrier_cells,surface_constructor_inputs)=
    _ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows,
        producer_rows,carrier_cells,surface_constructor_inputs,nothing)

_ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows,
        producer_rows,carrier_cells::Vector{Vector{Union{Nothing,UInt64}}})=
    _ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows,
        producer_rows,carrier_cells,Dict{Tuple{Int,Int32},MixedMesh}())

_ModelMeshAuthority(mesh,products,done,private_rank)=_ModelMeshAuthority(
    mesh,products,done,private_rank,Dict{Tuple{Int,Int32},Union{Mesh,MixedMesh}}())
_ModelMeshAuthority(mesh,products,done,private_rank,native_inputs)=_ModelMeshAuthority(
    mesh,products,done,private_rank,native_inputs,mesh,
    mesh===nothing ? Int32[] : collect(Int32,1:nnodes(mesh)))
_ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows)=
    _ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows,
        Dict{Tuple{Int,Int32},Vector{Int32}}())
_ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows,producer_rows)=
    _ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,carrier_rows,
        producer_rows,Vector{Union{Nothing,UInt64}}[])

# Old UInt64 carriers used zero for missing provenance. A native live-zero
# binding is explicit in the Union vector, or comes from the actual mesh itself.
_model_mesh_cell_binding_type(bindings)=bindings===nothing ? UInt64 :
    any(part->any(block->eltype(block)===Union{Nothing,UInt64},part),bindings) ?
        Union{Nothing,UInt64} : UInt64
_model_mesh_missing_cell_binding(tag,::Type{UInt64})=iszero(tag)
_model_mesh_missing_cell_binding(tag,::Type{Union{Nothing,UInt64}})=isnothing(tag)
_model_mesh_live_cell_tags(tags)=[Union{Nothing,UInt64}[tag for tag in block] for block in tags]
function _ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,
        carrier_rows,producer_rows,carrier_cells::Vector{Vector{UInt64}},
        surface_constructor_inputs=Dict{Tuple{Int,Int32},MixedMesh}())
    bindings=carrier===mesh ? _model_mesh_live_cell_tags(carrier_cells) :
        [Union{Nothing,UInt64}[tag==0 ? nothing : tag for tag in block] for block in carrier_cells]
    return _ModelMeshAuthority(mesh,products,done,private_rank,native_inputs,carrier,
        carrier_rows,producer_rows,bindings,surface_constructor_inputs)
end

function _model_mesh_carrier_blocks(carrier)
    carrier isa Mesh && return ((1,carrier.segs),(2,carrier.tris),(4,carrier.tets))
    carrier isa MixedMesh && return [(block.msh,block.nodes) for block in carrier.blocks]
    return Tuple{Int,Matrix{Int32}}[]
end

function _model_mesh_carrier_cell_tags(mesh,carrier,bindings,caller)
    if bindings===nothing
        return carrier===mesh ? _model_mesh_live_cell_tags(mesh.entity_data.external_element_tags) :
               Vector{Union{Nothing,UInt64}}[]
    end
    isempty(bindings) && return Vector{Union{Nothing,UInt64}}[] # Older carriers have no cell provenance.
    bindings=[Union{Nothing,UInt64}[tag===nothing ? nothing :
        tag==0 && carrier!==mesh && eltype(block)!==Union{Nothing,UInt64} ? nothing : UInt64(tag) for tag in block] for block in bindings]
    blocks=_model_mesh_carrier_blocks(carrier)
    length(bindings)==length(blocks) || throw(ArgumentError(
        "$caller: geometry carrier cell bindings do not align with its blocks"))
    table,sparse,dense=_model_mesh_label_dimensions(mesh)
    for ((msh,cells),tags) in zip(blocks,bindings)
        length(tags)==size(cells,2) || throw(ArgumentError(
            "$caller: geometry carrier cell bindings do not align with its columns"))
        dimension=msh_dimension(msh)
        for tag in tags
            tag===nothing && continue
            actual=dense ? (0<tag<=length(table) ? Int(table[tag]) : -1) : Int(get(sparse,tag,Int8(-1)))
            actual==dimension || throw(ArgumentError(
                "$caller: geometry carrier cell binding loses its actual identity"))
        end
    end
    return bindings
end

# The dimension of the actual cell with each label (the last cell of a
# repeated label; -1 for an absent label): `table[label]` when the labels
# are dense, as after a renumbering (`dense`), `sparse[label]` otherwise. The
# dictionary of every cell this replaces was the largest cost of binding an
# imported carrier.
function _model_mesh_label_dimensions(mesh::MixedMesh)
    labels=mesh.entity_data.external_element_tags
    highest=UInt64(0);lowest=typemax(UInt64);total=0
    for block_labels in labels,label in block_labels
        highest=max(highest,label);lowest=min(lowest,label);total+=1
    end
    dense=total>0 && lowest>0 && highest<=UInt64(4)*UInt64(total)+UInt64(1024)
    table=fill(Int8(-1),dense ? Int(highest) : 0)
    sparse=Dict{UInt64,Int8}()
    for (block,block_labels) in zip(mesh.blocks,labels)
        dimension=Int8(msh_dimension(block.msh))
        for label in block_labels
            dense ? (table[label]=dimension) : (sparse[label]=dimension)
        end
    end
    return table,sparse,dense
end

function _model_mesh_rebound_cell_tags(previous,element_tag_map=nothing)
    return [Union{Nothing,UInt64}[tag===nothing ? nothing :
        element_tag_map===nothing ? tag : get(element_tag_map,tag,nothing)
        for tag in tags] for tags in previous.carrier_cells]
end

# Where the cell with each label sits in `mesh`, as block<<32|column, over the
# blocks `_model_mesh_primary_catalog` lists (a repeated label keeps its last
# cell, as that catalog does). Labels are dense after a renumbering, so the
# table is a vector unless they are sparse; no key and no node vector is made
# per cell.
function _model_mesh_cell_positions(mesh::MixedMesh)
    data=mesh.entity_data
    highest=UInt64(0);lowest=typemax(UInt64);total=0
    for (bi,block) in enumerate(mesh.blocks)
        block isa ElementBlock && _msh_primary_nodes(msh_family(block.msh))!=0 || continue
        labels=data.external_element_tags[bi]
        for column in axes(block.nodes,2)
            highest=max(highest,labels[column]);lowest=min(lowest,labels[column])
        end
        total+=size(block.nodes,2)
    end
    dense=total>0 && lowest>0 && highest<=UInt64(4)*UInt64(total)+UInt64(1024)
    table=zeros(UInt64,dense ? Int(highest) : 0)
    sparse=Dict{UInt64,UInt64}()
    for (bi,block) in enumerate(mesh.blocks)
        block isa ElementBlock && _msh_primary_nodes(msh_family(block.msh))!=0 || continue
        labels=data.external_element_tags[bi]
        for column in axes(block.nodes,2)
            packed=(UInt64(bi)<<32)|UInt64(column)
            if dense
                table[labels[column]]=packed
            else
                sparse[labels[column]]=packed
            end
        end
    end
    return table,sparse,dense
end

# One carrier block of `_model_mesh_refined_cell_tags`: `false` when a parent
# is not the actual cell of its label on the same rows in the same order.
function _model_mesh_refined_block_tags!(tags::Vector{Union{Nothing,UInt64}},
        sources::AbstractVector,cells::AbstractMatrix{<:Integer},rows::AbstractVector{<:Integer},
        mesh::MixedMesh,table::Vector{UInt64},sparse::Dict{UInt64,UInt64},dense::Bool,
        produced_by,children::Int,caller)
    for parent in axes(cells,2)
        source=sources[parent]
        source===nothing && return false
        packed=dense ? (0<source<=length(table) ? table[source] : UInt64(0)) :
            get(sparse,source,UInt64(0))
        packed==0 && return false
        block=mesh.blocks[Int(packed>>32)]::ElementBlock
        column=Int(packed&0xffffffff)
        width=_msh_primary_nodes(msh_family(block.msh))
        nodes=block.nodes
        width==size(cells,1) || return false
        for slot in 1:width
            nodes[slot,column]==rows[cells[slot,parent]] || return false
        end
        produced=get(produced_by,source,nothing)
        produced!==nothing && length(produced)==children || throw(ArgumentError(
            "$caller: refined carrier parent lacks its actual child events"))
        append!(tags,produced)
    end
    return true
end

# The labels of a refined carrier's cells: each parent's child labels, parent
# after parent, when every parent is the actual cell of its label. A parent is
# found through a table from label to cell position and compared in place;
# the catalog of the whole previous mesh this used to build (a key, three
# vectors and two table entries per cell) cost more than the labels.
function _model_mesh_refined_cell_tags(plan,previous;caller="mesh refinement")
    isempty(previous.carrier_cells) && return Vector{Union{Nothing,UInt64}}[]
    previous.carrier isa Mesh && hasproperty(plan,:refine_cell_tags) || return Vector{Union{Nothing,UInt64}}[]
    # Subdivision into quadrangles or hexahedra leaves no simplex carrier.
    get(plan,:refine_split,0)==0 || return Vector{Union{Nothing,UInt64}}[]
    table,sparse,dense=_model_mesh_cell_positions(previous.mesh)
    output=Vector{Union{Nothing,UInt64}}[]
    for (bi,(msh,cells)) in enumerate(_model_mesh_carrier_blocks(previous.carrier))
        children=msh==1 ? 2 : msh==2 ? 4 : 8
        tags=Union{Nothing,UInt64}[];sizehint!(tags,Base.checked_mul(children,size(cells,2)))
        # A proxy/permuted parent needs its own child trace.
        _model_mesh_refined_block_tags!(tags,previous.carrier_cells[bi],cells,previous.carrier_rows,
            previous.mesh,table,sparse,dense,plan.refine_cell_tags,children,caller) ||
            return Vector{Union{Nothing,UInt64}}[]
        push!(output,tags)
    end
    return output
end

# API supplies the detached identity allocator after both frontends are loaded.
# The operation receives its model, products, options and historical maxima;
# no live API session is consulted by this adapter.
const _MODEL_HIGHER_GENERATOR=Ref{Union{Nothing,Function}}(nothing)
const _MODEL_NATIVE_RECOMBINE_DIAGNOSTICS=Ref{Union{Nothing,NamedTuple}}(nothing)

function _model_mesh_projected_parameter(owner,parameter)
    parameter===nothing && return nothing
    dimension=owner[1]
    length(parameter)>=dimension || return nothing
    length(parameter)==dimension && return NodeParameter(parameter)
    return NodeParameter(view(parameter,1:dimension))
end

# Strict mesh metadata projects parameters onto the current owner dimension.
# Original vertex parameters live in the entity records and follow the exact
# public identity when element-based reclassification changes that owner.
function _model_mesh_runtime_parameters(m,mesh::MixedMesh)
    data=mesh.entity_data
    data===nothing && throw(ArgumentError(
        "mesh parameters: actual mesh requires owned entity metadata"))
    parameters=copy(data.node_parametric)
    positions=Dict(tag=>row for (row,tag) in enumerate(data.external_node_tags))
    for ((dimension,tag),record) in _discrete_mesh_records_model(m)
        for (index,node) in enumerate(record.node_tags)
            haskey(record.node_native_params,node) || continue
            row=get(positions,UInt64(node),0)
            row>0 && data.node_entities[row]==(dimension,Int32(tag)) || continue
            stored=_model_mesh_node_parameters(record,index)
            parameters[row]=stored===nothing ? nothing : copy(stored)
        end
    end
    return parameters
end

function _model_mesh_generate_higher(args...;kwargs...)
    generator=_MODEL_HIGHER_GENERATOR[]
    generator===nothing && throw(ArgumentError("higher mesh identity allocator is unavailable"))
    return generator(args...;kwargs...)
end

# Detached GEO and direct Model callers carry their own options and view
# store. The higher-dimensional generator must not read a live API session.
function _model_generation_settings(settings,order;optimize_pyramids=0.0)
    return (;algorithm_switch_on_failure=settings.algorithm_switch_on_failure,
        refine_steps=settings.refine_steps,allow_swap_angle=settings.allow_swap_angle,
        check_surface_normal_validity=settings.check_surface_normal_validity,
        cross_field_closest_point=settings.cross_field_closest_point,
        compound_lc_factor=settings.compound_lc_factor,
        compound_classify=settings.compound_classify,
        algorithm_2d=settings.algorithm_2d,algorithm_3d=settings.algorithm_3d,
        flexible_transfinite=settings.flexible_transfinite,
        lc_factor=settings.lc_factor,recombine_all=settings.recombine_all,
        recombine_algo=settings.recombine_algo,recombine_3d_all=settings.recombine_3d_all,
        recombine_3d_level=settings.recombine_3d_level,
        recombine_3d_conformity=settings.recombine_3d_conformity,
        recombine_topology_passes=settings.recombine_topology_passes,
        recombine_node_repositioning=settings.recombine_node_repositioning,
        recombine_minimum_quality=settings.recombine_minimum_quality,
        native_smoothing=settings.native_smoothing,optimize_pyramids,
        native_max_iter_delaunay3d=settings.native_max_iter_delaunay3d,
        second_order_linear=settings.second_order_linear,
        transfinite_tri=settings.transfinite_tri,
        lc_extend_from_boundary=settings.lc_extend_from_boundary,
        aniso_max=settings.aniso_max,order,post_views=settings.post_views)
end

function _model_mesh_has_native_sources(m)
    for ((dimension,tag),record) in _discrete_mesh_records_model(m)
        haskey(m.discrete,(dimension,tag)) && continue
        dictionary=_model_entity_dictionary(m,dimension)
        haskey(dictionary,tag) || continue
        (!isempty(record.node_tags) || !isempty(record.element_tags)) && return true
    end
    return false
end

# One entity's product: the rows it owns or references, in private-rank order,
# and its cells per block. `selected` lists (block, columns) in block order.
#
# `work` is a zeroed table of one entry per mesh row, lent by a caller that
# builds every product of a mesh: rows are then marked and numbered in it
# instead of in a set and a dictionary, and it is zeroed again on return. A
# large product (a Region of half a million cells) spends its time in those
# hashes otherwise. Without `work`, a product costs only its own size, which
# an append to one entity among many needs.
function _model_mesh_owner_product(mesh::MixedMesh,owner,owned,selected,private_rank,caller;
                                   work::Union{Nothing,Vector{Int32}}=nothing)
    data=mesh.entity_data
    if work!==nothing
        rows=Int32[]
        for row in owned
            work[row]==0 || continue
            work[row]=Int32(-1);push!(rows,row)
        end
        for (bi,columns) in selected
            nodes=mesh.blocks[bi].nodes
            for column in columns,slot in axes(nodes,1)
                node=nodes[slot,column]
                0<node<=nnodes(mesh) || throw(ArgumentError(
                    "$caller: entity $owner references an invalid actual node row"))
                work[node]==0 || continue
                work[node]=Int32(-1);push!(rows,node)
            end
        end
        sort!(rows;by=row->private_rank[row])
        for (index,row) in enumerate(rows)
            work[row]=Int32(index)
        end
        blocks=ElementBlock[];tags=Vector{UInt64}[]
        for (bi,columns) in selected
            block=mesh.blocks[bi];nodes=block.nodes
            local_nodes=Matrix{Int32}(undef,size(nodes,1),length(columns))
            for (position,column) in enumerate(columns),slot in axes(nodes,1)
                local_nodes[slot,position]=work[nodes[slot,column]]
            end
            push!(blocks,ElementBlock(Elements._TRUSTED_MIXED_STORAGE,block.msh,local_nodes,
                block.tags[columns]))
            push!(tags,data.external_element_tags[bi][columns])
        end
        for row in rows
            work[row]=Int32(0)
        end
        return _ModelMeshProduct(owner,rows,blocks,tags)
    end
    referenced=Set(owned)
    for (bi,columns) in selected,node in mesh.blocks[bi].nodes[:,columns]
        0<node<=nnodes(mesh) || throw(ArgumentError(
            "$caller: entity $owner references an invalid actual node row"))
        push!(referenced,node)
    end
    # Each product touches its own rows/connectivity. Allocating a global
    # mask and map per entity makes sparse many-entity imports quadratic.
    rows=sort!(collect(referenced);by=row->private_rank[row])
    mapping=Dict(row=>Int32(index) for (index,row) in enumerate(rows))
    blocks=ElementBlock[];tags=Vector{UInt64}[]
    for (bi,columns) in selected
        block=mesh.blocks[bi]
        local_nodes=map(row->mapping[row],block.nodes[:,columns])
        push!(blocks,ElementBlock(block.msh,local_nodes,block.tags[columns]))
        push!(tags,copy(data.external_element_tags[bi][columns]))
    end
    return _ModelMeshProduct(owner,rows,blocks,tags)
end

function _model_mesh_authority(mesh::MixedMesh,done=();caller="mesh authority",
                               private_rank=collect(UInt64,1:nnodes(mesh)),
                               carrier=mesh,carrier_rows=collect(Int32,1:nnodes(mesh)),
                               carrier_cells=nothing,remeshed=())
    # `remeshed` names entities whose nodes without a cell are those of their old mesh.
    data=mesh.entity_data
    data===nothing && throw(ArgumentError("$caller: actual mesh needs entity metadata"))
    length(data.node_entities)==nnodes(mesh) &&
        length(data.external_node_tags)==nnodes(mesh) &&
        length(data.block_entities)==length(mesh.blocks) &&
        length(data.external_element_tags)==length(mesh.blocks) ||
        throw(ArgumentError("$caller: actual mesh metadata does not align with storage"))
    allunique(data.external_node_tags) || throw(ArgumentError(
        "$caller: actual node labels must be unique"))
    length(private_rank)==nnodes(mesh) && all(>(0),private_rank) &&
        allunique(private_rank) || throw(ArgumentError(
        "$caller: private vertex ranks must be positive, unique and align with actual rows"))
    carrier===nothing ? isempty(carrier_rows) || throw(ArgumentError(
        "$caller: absent geometry carrier has nonempty row bindings")) :
        length(carrier_rows)==nnodes(carrier) && all(row->0<row<=nnodes(mesh),carrier_rows) &&
        allunique(carrier_rows) || throw(ArgumentError(
            "$caller: geometry carrier rows do not align with actual identities"))
    selections=Dict{Tuple{Int,Int32},Vector{Tuple{Int,Vector{Int}}}}()
    owned_rows=Dict{Tuple{Int,Int32},Vector{Int32}}()
    # Nodes and cells arrive entity by entity: the table entry of a run of one
    # owner is looked up once.
    run_owner=(-1,Int32(-1));run_rows=Int32[]
    for (row,owner) in enumerate(data.node_entities)
        if owner!=run_owner
            run_owner=owner
            run_rows=get!(()->Int32[],owned_rows,owner)
            get!(()->Tuple{Int,Vector{Int}}[],selections,owner)
        end
        push!(run_rows,Int32(row))
    end
    seen_tags=Elements._SeenTags(data.external_element_tags)
    for (bi,block) in enumerate(mesh.blocks)
        block isa ElementBlock || throw(ArgumentError("$caller: unsupported mesh block"))
        owners=data.block_entities[bi];tags=data.external_element_tags[bi]
        length(owners)==size(block.nodes,2)==length(tags) || throw(ArgumentError(
            "$caller: actual cell metadata does not align with connectivity"))
        for tag in tags
            Elements._seen_tag!(seen_tags,tag) && throw(ArgumentError(
                "$caller: actual element labels must be positive, unique and Int32 representable"))
        end
        by_owner=Dict{Int32,Vector{Int}}()
        cell_owner=Int32(-1);cell_columns=Int[]
        for (column,owner) in enumerate(owners)
            if owner!=cell_owner || column==1
                cell_owner=owner
                cell_columns=get!(()->Int[],by_owner,owner)
            end
            push!(cell_columns,column)
        end
        for (owner,columns) in by_owner
            key=(msh_dimension(block.msh),owner)
            push!(get!(()->Tuple{Int,Vector{Int}}[],selections,key),(bi,columns))
        end
    end
    products=Dict{Tuple{Int,Int32},_ModelMeshProduct}()
    work=zeros(Int32,nnodes(mesh))
    for (owner,selected) in selections
        products[owner]=_model_mesh_owner_product(mesh,owner,
            owner in remeshed ? Int32[] : get(owned_rows,owner,Int32[]),
            selected,private_rank,caller;work)
    end
    completed=Set{Tuple{Int,Int32}}((Int(dim),Int32(tag)) for (dim,tag) in done)
    bindings=_model_mesh_carrier_cell_tags(mesh,carrier,carrier_cells,caller)
    return _ModelMeshAuthority(mesh,products,completed,UInt64.(private_rank),
        Dict{Tuple{Int,Int32},Union{Mesh,MixedMesh}}(),carrier,Int32.(carrier_rows),
        Dict{Tuple{Int,Int32},Vector{Int32}}(),bindings)
end

include("ModelMeshAuthorityLog.jl")

# Product metadata retains the declarations it uses and their boundary,
# embedding and parent closure. Copying every declaration for every sparse
# product otherwise dominates import allocation quadratically.
function _model_mesh_product_entities(source,owner,rows)
    data=source.entity_data
    selected=Dict{Tuple{Int,Int},Elements.MixedEntity}()
    queue=Tuple{Int,Int}[(owner[1],Int(owner[2]))]
    append!(queue,[(key[1],Int(key[2])) for key in data.node_entities[rows]])
    visited=Set{Tuple{Int,Int}}();cursor=1
    while cursor<=length(queue)
        key=queue[cursor];cursor+=1
        key in visited && continue
        push!(visited,key)
        entity=get(data.entities,key,nothing)
        if entity===nothing && source.partition_data!==nothing
            entity=get(source.partition_data.entities,key,nothing)
        end
        entity===nothing && continue
        selected[key]=entity
        for tag in entity.boundaries
            push!(queue,(entity.dim-1,abs(Int(tag))))
        end
        for tag in entity.embedded_curves
            push!(queue,(1,Int(tag)))
        end
        entity.parent[1]<0 || push!(queue,(entity.parent[1],Int(entity.parent[2])))
    end
    return selected
end

# A retained Surface constructor receipt is a first-order record. An order
# pass elevates the actual product in place, but the receipt still binds its
# first-order skeleton — every elevated cell reduced to its family's corner
# support. Rows an elevated cell references only through a non-corner slot
# (midnodes) leave the skeleton; rows no cell references (owned orphan
# vertices) stay bound.
function _model_mesh_first_order_layout(nrows::Integer,blocks)
    any(block->msh_spec(block.msh).order>1,blocks) || return nothing,blocks
    primary=falses(nrows);incident=falses(nrows);elevated=ElementBlock[]
    for block in blocks
        spec=msh_spec(block.msh)
        for node in block.nodes
            incident[node]=true
        end
        if spec.order>1
            lin=Elements.msh_type(spec.family,1)
            width=msh_num_nodes(lin)
            for node in @view block.nodes[1:width,:]
                primary[node]=true
            end
            push!(elevated,ElementBlock(lin,block.nodes[1:width,:],block.tags))
        else
            for node in block.nodes
                primary[node]=true
            end
            push!(elevated,block)
        end
    end
    keep=findall(primary .| .!incident)
    remap=zeros(Int32,nrows)
    for (position,row) in enumerate(keep)
        remap[row]=Int32(position)
    end
    return keep,ElementBlock[ElementBlock(block.msh,remap[block.nodes],block.tags)
                             for block in elevated]
end

function _model_mesh_first_order_skeleton(actual::MixedMesh,caller)
    data=actual.entity_data
    data===nothing && return actual
    keep,blocks=_model_mesh_first_order_layout(nnodes(actual),actual.blocks)
    keep===nothing && return actual
    rows=keep
    metadata=Elements._native_mixed_entity_data(data.entities;
        node_entities=data.node_entities[rows],
        node_parametric=data.node_parametric[rows],
        external_node_tags=data.external_node_tags[rows],
        block_entities=data.block_entities,
        external_element_tags=data.external_element_tags)
    return MixedMesh(actual.coords[:,rows],blocks;
        physical_names=actual.physical_names,entity_data=metadata,
        elementary_entities=actual.elementary_entities)
end

# The actual mesh of one entity, cut from the authority's mesh.
#
# The default cut is detached: every array, the entity records and the entity
# table are its own, and its structure is checked. A caller may keep it, hand
# it on or edit it.
#
# `shared=true` is for a caller that reads the cut and drops it. The rows of
# the entity are still sliced into arrays of the cut's own (they are the size
# of the entity's mesh), but everything that does not depend on the rows'
# positions is the authority's own storage: the entity records, each node's
# parameter vector, the cell labels, the physical names, and the blocks when
# the cut keeps the product's order. Its entity table is the one table built
# to select the records, and nothing is checked again: the rows come from a
# mesh that was validated when the authority was built.
#
# What the caller of a shared cut must not do:
#   - edit it in place: not its coordinates and not any of its tables or
#     arrays. Stored meshes ARE edited in place elsewhere
#     (`set_point_coordinates!` writes the coordinates of every mesh in
#     `native_inputs` and `surface_constructor_inputs`, the coordinate
#     publishers write `context.mesh_parts`), so a shared cut must never
#     become a stored one;
#   - keep it beyond the generation that produced the authority: not in a
#     struct field, a plan, `native_inputs`, `surface_constructor_inputs` or
#     `mesh_parts`, and not as a return value. Stored cuts are compared with
#     `===` and used as identity keys, and they are expected to stay as they
#     were while the authority's mesh is edited in place;
#   - hand it to anything that does either.
# A caller that needs any of that takes the default cut. For a Curve or a
# Point read row by row, `_model_mesh_product_rows` builds nothing at all.
function _model_mesh_product(authority::_ModelMeshAuthority,dim::Int,tag::Int;
                             caller="mesh authority",producer_order=false,
                             first_order=false,shared::Bool=false)
    product=get(authority.products,(dim,Int32(tag)),nothing)
    product===nothing && return nothing
    source=authority.mesh;data=source.entity_data;rows=product.rows
    blocks=product.blocks
    if first_order
        keep,blocks=_model_mesh_first_order_layout(length(rows),blocks)
        keep===nothing || (rows=rows[keep])
    end
    produced=producer_order ? get(authority.producer_rows,product.owner,nothing) : nothing
    if produced!==nothing
        # Normal PLC input follows the actual face producer vector. NoNew
        # consumers keep the separate private-rank order above.
        # The inverse covers the producer rows only: a mesh-sized table per
        # product makes a pass over many entities quadratic.
        checkbounds(source.coords,1,produced)
        inverse=Dict{Int32,Int32}();sizehint!(inverse,length(produced))
        for (index,row) in enumerate(produced)
            inverse[row]=Int32(index)
        end
        # Product rows also list owned vertices with no cell incidence (an
        # AddNodes orphan or a retained predecessor row). They have no
        # connectivity to reorder and drop out through rows=produced below;
        # only a used corner missing its producer binding invalidates the
        # source. The middle nodes of a raised order follow the corners.
        middle=Int32[]
        for block in blocks
            corners=_msh_primary_nodes(msh_family(block.msh))
            for column in axes(block.nodes,2),slot in axes(block.nodes,1)
                row=rows[block.nodes[slot,column]]
                get(inverse,row,Int32(0))>0 && continue
                slot>corners || throw(ArgumentError(
                    "$caller: actual entity $(product.owner) changed without a complete producer row binding"))
                push!(middle,row);inverse[row]=Int32(length(produced)+length(middle))
            end
        end
        isempty(middle) || (produced=[produced;middle])
        mapping=Int32[get(inverse,row,Int32(0)) for row in rows]
        blocks=ElementBlock[ElementBlock(block.msh,mapping[block.nodes],block.tags)
                            for block in blocks]
        rows=produced
    end
    entities=_model_mesh_product_entities(source,product.owner,rows)
    if shared
        cut=Elements.MixedEntityData(Elements._OWNED_MIXED_ENTITY_DATA,entities,
            data.node_entities[rows],data.node_parametric[rows],data.external_node_tags[rows],
            Vector{Int32}[fill(Int32(tag),size(block.nodes,2)) for block in blocks],
            product.element_tags,true)
        return MixedMesh(Elements._TRUSTED_MIXED_STORAGE,source.coords[:,rows],
            MixedElementBlock[block for block in blocks],source.physical_names,cut,
            Vector{Int32}[fill(Int32(tag),size(block.nodes,2)) for block in blocks],
            Elements.MixedPeriodicLink[],Elements.MshAncillarySection[],
            Elements.MshDataSection[],nothing)
    end
    # Every part is cut from the validated actual mesh: copy each once and
    # check the result once, instead of the public constructors' three copies.
    return Elements._detached_mixed_mesh(source.coords[:,rows],
        MixedElementBlock[ElementBlock(Elements._TRUSTED_MIXED_STORAGE,block.msh,
            copy(block.nodes),copy(block.tags)) for block in blocks],
        source.physical_names,entities,data.node_entities[rows],
        Elements._detached_mixed_parameters(@view data.node_parametric[rows]),
        data.external_node_tags[rows],
        Vector{Int32}[fill(Int32(tag),size(block.nodes,2)) for block in blocks],
        Vector{UInt64}[copy(tags) for tags in product.element_tags],
        Vector{Int32}[fill(Int32(tag),size(block.nodes,2)) for block in blocks],true)
end

# An entity's actual product read in place: no mesh is built and nothing is
# checked again, because the pass that produced the entity validated it.
#
#     view=_model_mesh_product_rows(authority,dim,tag)   # `nothing` when absent
#     view.mesh           the authority's mesh; `view.mesh.entity_data` holds
#                         each row's label, owner and parameters
#     view.rows[i]        the row of `view.mesh` that is the product's node i
#     view.blocks         the product's cells; a node index is a position in
#                         `view.rows`
#     view.element_tags   the cells' labels, one vector per block
#
# Node i here is node i of `_model_mesh_product(authority,dim,tag)` in its
# default order, and the blocks and labels are that cut's too. Everything
# returned is the authority's own storage: read it, do not edit or keep it
# beyond the authority.
function _model_mesh_product_rows(authority::_ModelMeshAuthority,dim::Int,tag::Int)
    product=get(authority.products,(dim,Int32(tag)),nothing)
    product===nothing && return nothing
    return (mesh=authority.mesh::MixedMesh,rows=product.rows,blocks=product.blocks,
        element_tags=product.element_tags)
end

# The node labels of one linear triangle or quadrangle in increasing order,
# padded to four: the cell's support without a vector per cell.
@inline function _model_surface_cell_support(tags::Vector{UInt64},nodes::Matrix{Int32},column::Int)
    a=tags[nodes[1,column]];b=tags[nodes[2,column]];c=tags[nodes[3,column]]
    a,b=minmax(a,b);b,c=minmax(b,c);a,b=minmax(a,b)
    size(nodes,1)==3 && return (a,b,c,UInt64(0))
    d=tags[nodes[4,column]]
    c,d=minmax(c,d);b,c=minmax(b,c);a,b=minmax(a,b)
    return (a,b,c,d)
end

# The two halves of the binding check for the usual case, in which the input
# lists the actual product's nodes and cells in the same order: row against
# row and column against column, with no table from label to position. Each
# returns `true` only when the general check below would pass. `false` decides
# nothing: the general check then runs and reports what is wrong.
function _model_surface_nodes_aligned(actual::MixedMesh,constructor::MixedMesh)
    data=actual.entity_data;receipt=constructor.entity_data
    labels=data.external_node_tags
    count=length(labels)
    count==nnodes(actual)==nnodes(constructor) && labels==receipt.external_node_tags || return false
    (issorted(labels;lt=<=) || allunique(labels)) || return false
    for row in 1:count
        all(axis->isequal(constructor.coords[axis,row],actual.coords[axis,row]),1:3) &&
            receipt.node_entities[row]==data.node_entities[row] &&
            isequal(receipt.node_parametric[row],data.node_parametric[row]) || return false
    end
    return true
end

function _model_surface_cells_aligned(actual::MixedMesh,constructor::MixedMesh)
    data=actual.entity_data;receipt=constructor.entity_data
    count=length(actual.blocks)
    count==length(data.external_element_tags)==length(data.block_entities)==
        length(constructor.blocks)==length(receipt.external_element_tags)==
        length(receipt.block_entities) || return false
    previous=UInt64(0);started=false;increasing=true;total=0
    for index in 1:count
        block=actual.blocks[index];other=constructor.blocks[index]
        labels=data.external_element_tags[index];owners=data.block_entities[index]
        other_labels=receipt.external_element_tags[index];other_owners=receipt.block_entities[index]
        block isa ElementBlock && other isa ElementBlock || return false
        block.msh in (2,3) && block.msh==other.msh || return false
        cells=size(block.nodes,2)
        cells==size(other.nodes,2)==length(labels)==length(other_labels)==
            length(owners)==length(other_owners) || return false
        for column in 1:cells
            label=labels[column]
            label==other_labels[column] || return false
            started && label<=previous && (increasing=false)
            started=true;previous=label
            owners[column]==other_owners[column] && block.tags[column]==other.tags[column] &&
                _model_surface_cell_support(data.external_node_tags,block.nodes,column)==
                _model_surface_cell_support(receipt.external_node_tags,other.nodes,column) ||
                return false
        end
        total+=cells
    end
    # Both meshes carry the same labels at the same positions. Increasing
    # labels cannot repeat; birth labels in another order are checked for it.
    increasing && return true
    seen=Set{UInt64}();sizehint!(seen,total)
    for labels in data.external_element_tags,label in labels
        label in seen && return false
        push!(seen,label)
    end
    return true
end

# Whether Surface receipt `constructor` is bound to `actual`, its Surface's
# product: the same node UIDs with the same coordinates, owners and
# parameters, and the same cell UIDs with the same family, owner, physical tag
# and support (sorted node UIDs). Winding is not compared. A reversed cell
# (`reverse_elements`, `reverse`) keeps its UID, support and place in the
# receipt, as Gmsh's reverseElements reverses the MElement in place in its
# face vector, and the hybrid Volume input reads each cell's winding from the
# actual mesh: a reversed recombined box Face meshes as Gmsh meshes it.
# Throws an ArgumentError naming the first difference.
function _model_surface_constructor_binding(actual::MixedMesh,constructor::MixedMesh,
                                             caller::AbstractString)
    actual=_model_mesh_first_order_skeleton(actual,caller)
    actual.entity_data!==nothing && constructor.entity_data!==nothing ||
        throw(ArgumentError("$caller: Surface constructor input lacks actual identity metadata"))
    data=actual.entity_data;receipt=constructor.entity_data
    length(data.node_entities)==length(data.node_parametric)==nnodes(actual) &&
        length(receipt.node_entities)==length(receipt.node_parametric)==nnodes(constructor) ||
        throw(ArgumentError("$caller: Surface constructor node metadata does not align"))
    _model_surface_nodes_aligned(actual,constructor) &&
        _model_surface_cells_aligned(actual,constructor) && return nothing
    actual_rows=Dict(uid=>row for (row,uid) in enumerate(data.external_node_tags))
    # The Surface can have got nodes that no element uses.
    if !(length(actual_rows)==nnodes(actual)>=nnodes(constructor) &&
        allunique(receipt.external_node_tags) &&
        all(uid->haskey(actual_rows,uid),receipt.external_node_tags))
        throw(ArgumentError(
            "$caller: Surface constructor input changes the actual node UID set"))
    end
    for (row,uid) in enumerate(receipt.external_node_tags)
        actual_row=actual_rows[uid]
        all(axis->isequal(constructor.coords[axis,row],actual.coords[axis,actual_row]),1:3) &&
            receipt.node_entities[row]==data.node_entities[actual_row] &&
            isequal(receipt.node_parametric[row],data.node_parametric[actual_row]) ||
            throw(ArgumentError("$caller: Surface constructor input changes bound node $uid"))
    end
    cells=Dict{UInt64,Tuple{Int,Int32,Int32,NTuple{4,UInt64}}}()
    sizehint!(cells,sum(length,data.external_element_tags;init=0))
    length(actual.blocks)==length(data.external_element_tags)==length(data.block_entities) ||
        throw(ArgumentError("$caller: actual Surface cell metadata does not align"))
    for (block,labels,owners) in zip(actual.blocks,data.external_element_tags,data.block_entities)
        block.msh in (2,3) && length(labels)==length(owners)==size(block.nodes,2) || throw(ArgumentError(
            "$caller: Surface constructor input requires actual linear Surface cells"))
        for (column,label) in enumerate(labels)
            haskey(cells,label) && throw(ArgumentError(
                "$caller: actual Surface cells repeat constructor UID $label"))
            support=_model_surface_cell_support(data.external_node_tags,block.nodes,column)
            cells[label]=(Int(block.msh),owners[column],block.tags[column],support)
        end
    end
    seen=Set{UInt64}();sizehint!(seen,length(cells))
    length(constructor.blocks)==length(receipt.external_element_tags)==length(receipt.block_entities) ||
        throw(ArgumentError("$caller: Surface constructor cell labels do not align"))
    for (block,labels,owners) in zip(constructor.blocks,receipt.external_element_tags,receipt.block_entities)
        length(labels)==length(owners)==size(block.nodes,2) || throw(ArgumentError(
            "$caller: Surface constructor cell labels do not align"))
        for (column,label) in enumerate(labels)
            label in seen && throw(ArgumentError(
                "$caller: Surface constructor input repeats cell UID $label"))
            push!(seen,label)
            # Actual cells are linear triangles and quadrangles; any other
            # constructor cell has no equal among them.
            block.msh in (2,3) && get(cells,label,nothing)==(Int(block.msh),owners[column],
                block.tags[column],_model_surface_cell_support(receipt.external_node_tags,
                    block.nodes,column)) || throw(ArgumentError(
                "$caller: Surface constructor input changes cell $label owner or support"))
        end
    end
    length(seen)==length(cells) || throw(ArgumentError(
        "$caller: Surface constructor input omits actual cells"))
    return nothing
end

# A receipt binds its producer's node and cell order to the actual product
# through node and cell UIDs, and holds the producer's winding; the coordinates
# and parameters it holds are those of its nodes when it was made. An edit that
# moves nodes and keeps every identity (API `set_node`, like Gmsh's setNode on
# the MVertex its GFace vectors hold) leaves that binding as it was: the
# receipt follows its nodes, as `set_point_coordinates!` and a GEO coordinate
# rebuild move the receipts they reach. The result is the receipt with the
# `actual` coordinates and parameters of its moved nodes, in arrays of its own,
# and everything else shared. `nothing` when no node moved or a node identity
# (UID set, owner) differs; the caller's binding check of the result decides
# the cells.
function _model_surface_constructor_moved(actual::MixedMesh,constructor::MixedMesh,
                                          caller::AbstractString)
    actual=_model_mesh_first_order_skeleton(actual,caller)
    data=actual.entity_data;receipt=constructor.entity_data
    data!==nothing && receipt!==nothing || return nothing
    count=nnodes(constructor)
    count==nnodes(actual)==length(data.external_node_tags)==length(data.node_entities)==
        length(data.node_parametric)==length(receipt.external_node_tags)==
        length(receipt.node_entities)==length(receipt.node_parametric) || return nothing
    rows=Dict{UInt64,Int32}();sizehint!(rows,count)
    for (row,uid) in enumerate(data.external_node_tags)
        rows[uid]=Int32(row)
    end
    length(rows)==count || return nothing
    coords=copy(constructor.coords)
    parameters=Elements._detached_mixed_parameters(receipt.node_parametric)
    moved=false
    for (row,uid) in enumerate(receipt.external_node_tags)
        bound=get(rows,uid,Int32(0))
        bound>0 && receipt.node_entities[row]==data.node_entities[bound] || return nothing
        for axis in 1:3
            value=actual.coords[axis,bound]
            isequal(coords[axis,row],value) && continue
            coords[axis,row]=value;moved=true
        end
        value=data.node_parametric[bound]
        isequal(parameters[row],value) && continue
        parameters[row]=value;moved=true
    end
    moved || return nothing
    metadata=Elements.MixedEntityData(Elements._OWNED_MIXED_ENTITY_DATA,receipt.entities,
        receipt.node_entities,parameters,receipt.external_node_tags,receipt.block_entities,
        receipt.external_element_tags,receipt.native_mesh_tags)
    return MixedMesh(Elements._OWNED_MIXED_MESH,coords,constructor.blocks,
        constructor.physical_names,metadata,constructor.elementary_entities,
        constructor.periodic_links,constructor.ancillary_sections,constructor.data_sections,
        constructor.partition_data)
end

# `adopt=true`: `actual` is a shared cut made for this call and dropped after
# it. The input then keeps the cut's own arrays (coordinates, node owners and
# labels, cell owners) instead of copying them, shares the authority's entity
# records through the cut's table, and copies only what the cut itself shares
# with the authority and an input must own (the parameter vectors). Its
# structure is not checked separately: the binding check that ends this
# function compares every node and every cell with the validated product.
function _model_surface_constructor_input(production,actual::MixedMesh,
                                           caller::AbstractString;
                                           constructor=production.constructor_mesh,
                                           adopt::Bool=false)
    constructor===nothing && return nothing
    data=actual.entity_data
    data!==nothing || throw(ArgumentError(
        "$caller: Surface constructor input lacks the authoritative product"))
    length(production.node_tags)==nnodes(constructor) &&
        allunique(production.node_tags) || throw(ArgumentError(
        "$caller: Surface constructor rows do not bind unique actual UIDs"))
    # The producer's rows usually are the product's rows, in order: then the
    # row of each (unique) label is its own position.
    mapping=if production.node_tags==data.external_node_tags
        collect(Int32(1):Int32(length(production.node_tags)))
    else
        actual_rows=Dict(uid=>Int32(row) for (row,uid) in enumerate(data.external_node_tags))
        all(uid->haskey(actual_rows,uid),production.node_tags) || throw(ArgumentError(
            "$caller: Surface constructor row UID is absent from its actual product"))
        Int32[actual_rows[uid] for uid in production.node_tags]
    end
    for row in eachindex(mapping)
        bound=mapping[row]
        all(axis->isequal(constructor.coords[axis,row],actual.coords[axis,bound]),1:3) &&
            production.node_owners[row]==data.node_entities[bound] &&
            isequal(production.node_parameters[row],data.node_parametric[bound]) ||
            throw(ArgumentError("$caller: Surface constructor row loses its actual node binding"))
    end
    # Physical tag and owner by cell label. A constructor block that carries the
    # labels of the product block at its position takes those of that block as
    # they are; the table from label to both is built only for a block that does
    # not, such as triangles and quadrangles in the other order. (Labels
    # repeated in the product fail the binding check below under either
    # reading.)
    cell_data=nothing
    blocks=ElementBlock[];labels=Vector{UInt64}[];owners=Vector{Int32}[];cursor=1
    for (msh,nodes) in _surface_dim2_blocks(constructor)
        count=size(nodes,2)
        cursor+count-1<=length(production.element_tags) || throw(ArgumentError(
            "$caller: Surface constructor cells lack actual birth labels"))
        cell_labels=production.element_tags[cursor:cursor+count-1]
        position=length(blocks)+1
        tags,cell_owners=if cell_data===nothing && position<=length(actual.blocks) &&
                position<=length(data.external_element_tags) &&
                length(actual.blocks[position].tags)==count &&
                data.external_element_tags[position]==cell_labels
            Int32[tag for tag in actual.blocks[position].tags],copy(data.block_entities[position])
        else
            cell_data===nothing && (cell_data=Dict(uid=>(block.tags[column],uid_owners[column])
                for (block,uids,uid_owners) in
                    zip(actual.blocks,data.external_element_tags,data.block_entities)
                for (column,uid) in enumerate(uids)))
            all(uid->haskey(cell_data,uid),cell_labels) || throw(ArgumentError(
                "$caller: Surface constructor cell UID is absent from its actual product"))
            Int32[first(cell_data[uid]) for uid in cell_labels],
                Int32[last(cell_data[uid]) for uid in cell_labels]
        end
        push!(blocks,ElementBlock(msh,mapping[nodes],tags))
        push!(labels,cell_labels);push!(owners,cell_owners)
        cursor+=count
    end
    cursor==length(production.element_tags)+1 || throw(ArgumentError(
        "$caller: Surface constructor cells do not cover their birth labels"))
    result=if actual.elementary_entities===nothing
        metadata=Elements._native_mixed_entity_data(data.entities;
            node_entities=copy(data.node_entities),node_parametric=copy(data.node_parametric),
            external_node_tags=copy(data.external_node_tags),
            block_entities=owners,external_element_tags=labels)
        MixedMesh(copy(actual.coords),blocks;physical_names=copy(actual.physical_names),
            entity_data=metadata)
    elseif adopt
        MixedMesh(Elements._TRUSTED_MIXED_STORAGE,actual.coords,
            MixedElementBlock[block for block in blocks],
            Elements._copy_physical_names(actual.physical_names,"MixedMesh"),
            Elements.MixedEntityData(Elements._OWNED_MIXED_ENTITY_DATA,data.entities,
                data.node_entities,Elements._detached_mixed_parameters(data.node_parametric),
                data.external_node_tags,owners,labels,true),
            owners,Elements.MixedPeriodicLink[],Elements.MshAncillarySection[],
            Elements.MshDataSection[],nothing)
    else
        # The same mesh from one copy of each part: `actual` is a validated
        # product and the blocks above passed their own constructor.
        Elements._detached_mixed_mesh(copy(actual.coords),
            MixedElementBlock[block for block in blocks],actual.physical_names,data.entities,
            copy(data.node_entities),Elements._detached_mixed_parameters(data.node_parametric),
            copy(data.external_node_tags),
            owners,labels,map(copy,owners),true)
    end
    _model_surface_constructor_binding(actual,result,caller)
    return result
end

function _model_mesh_with_surface_constructor_inputs(authority::_ModelMeshAuthority,inputs;
        caller="Surface constructor input",only=nothing,shared::Bool=false,known::Bool=false,
        validated=nothing,certified::Bool=false,trusted=nothing)
    if shared
        # An authority taken from a log already shares its entity tables across
        # appends, so the pass's own table is bound as it is instead of being
        # copied per Surface. `known` says the other owners were checked
        # against this log before; its products only grow, so they still hold.
        only!==nothing && inputs isa Dict{Tuple{Int,Int32},MixedMesh} || throw(ArgumentError(
            "$caller: a shared Surface constructor table needs the one new owner"))
        for (owner,constructor) in (known ? (haskey(inputs,only) ? (only=>inputs[only],) : ()) : inputs)
            owner[1]==2 && haskey(authority.products,owner) || throw(ArgumentError(
                "$caller: Surface constructor input refers to absent actual entity $owner"))
            # `certified`: the caller built this input from the same product
            # view a moment ago, and that construction ends with this check.
            if owner==only && !certified
                actual=_model_mesh_product(authority,2,Int(owner[2]);caller,
                    producer_order=true,first_order=true,shared=true)
                _model_surface_constructor_binding(actual,constructor,caller)
            end
        end
        return _ModelMeshAuthority(authority.mesh,authority.products,authority.done,
            authority.private_rank,authority.native_inputs,authority.carrier,authority.carrier_rows,
            authority.producer_rows,authority.carrier_cells,inputs,nothing,authority.derived)
    end
    bound=Dict{Tuple{Int,Int32},MixedMesh}()
    for (owner,constructor) in inputs
        owner[1]==2 && haskey(authority.products,owner) || throw(ArgumentError(
            "$caller: Surface constructor input refers to absent actual entity $owner"))
        # Constructor inputs are bound against the producer-order product at
        # creation time; re-validate against the same producer view so unused
        # owned rows cannot change the actual node set comparison. The
        # first-order view keeps an order-elevated product boundable through
        # its retained corner skeleton. With `only`, just that owner's input
        # is validated: a caller that binds one Surface at a time validates
        # all of them once it is done, rather than all of them every time.
        # `validated` names, per owner, the product, producer rows and input a
        # log authority was already checked with. While they are the very same
        # objects the log has only been appended to since, so the product view
        # and the check's answer are the same too.
        record=validated===nothing ? nothing : get(validated,owner,nothing)
        # `trusted` names owners whose binding the caller carries over from
        # an earlier check of the same cells under a one-to-one relabelling.
        if (only===nothing || owner==only) && !(trusted!==nothing && owner in trusted) &&
                !(record!==nothing && record[1]===authority.products[owner] &&
                record[2]===get(authority.producer_rows,owner,nothing) && record[3]===constructor)
            actual=_model_mesh_product(authority,2,Int(owner[2]);caller,
                producer_order=true,first_order=true,shared=true)
            _model_surface_constructor_binding(actual,constructor,caller)
        end
        bound[owner]=constructor
    end
    return _ModelMeshAuthority(authority.mesh,authority.products,authority.done,
        authority.private_rank,authority.native_inputs,authority.carrier,authority.carrier_rows,
        authority.producer_rows,authority.carrier_cells,bound,nothing,authority.derived)
end

function _model_mesh_with_empty_surface_product(authority::_ModelMeshAuthority,owner,rows;
                                                caller="mesh authority")
    owner[1]==2 && owner in authority.done &&
        haskey(authority.mesh.entity_data.entities,(2,Int(owner[2]))) || throw(ArgumentError(
            "$caller: empty Surface producer lacks its completed actual declaration"))
    haskey(authority.products,owner) && throw(ArgumentError(
        "$caller: empty Surface producer cannot replace an existing actual product"))
    all(row->0<row<=nnodes(authority.mesh),rows) && allunique(rows) &&
        all(row->authority.mesh.entity_data.node_entities[row][1]<2,rows) ||
        throw(ArgumentError("$caller: empty Surface producer must bind only retained lower vertices"))
    products=copy(authority.products)
    products[owner]=_ModelMeshProduct(owner,Int32.(rows),ElementBlock[],Vector{UInt64}[])
    return _ModelMeshAuthority(authority.mesh,products,authority.done,authority.private_rank,
        authority.native_inputs,authority.carrier,authority.carrier_rows,authority.producer_rows,
        authority.carrier_cells,authority.surface_constructor_inputs,nothing,authority.derived)
end

function _model_mesh_with_producer_rows(authority::_ModelMeshAuthority,producer_rows;
                                        caller="mesh authority")
    rows=Dict{Tuple{Int,Int32},Vector{Int32}}()
    for (owner,positions) in producer_rows
        haskey(authority.products,owner) || throw(ArgumentError(
            "$caller: producer row binding refers to absent actual entity $owner"))
        all(row->0<row<=nnodes(authority.mesh),positions) && allunique(positions) ||
            throw(ArgumentError("$caller: producer rows for $owner do not bind unique actual vertices"))
        rows[owner]=Int32.(positions)
    end
    # The mesh and its products are unchanged, so retained Surface constructor
    # inputs stay bound to the same actual products.
    return _ModelMeshAuthority(authority.mesh,authority.products,authority.done,
        authority.private_rank,authority.native_inputs,authority.carrier,authority.carrier_rows,rows,
        authority.carrier_cells,authority.surface_constructor_inputs,nothing,authority.derived)
end

function _model_mesh_with_curve_births(authority::_ModelMeshAuthority,births;
                                      node_tag_map=nothing,caller="mesh authority")
    produced=copy(authority.producer_rows)
    positions=Dict(tag=>Int32(row) for (row,tag) in
                   enumerate(authority.mesh.entity_data.external_node_tags))
    for (owner,tags) in births
        owner[1]==1 && length(tags)>=2 || throw(ArgumentError(
            "$caller: native Curve birth vector must contain its two endpoints"))
        haskey(authority.products,owner) || throw(ArgumentError(
            "$caller: Curve birth vector refers to an absent actual product"))
        rows=Int32[get(positions,node_tag_map===nothing ? tag :
            get(node_tag_map,tag,nothing),Int32(0)) for tag in tags]
        # A closed emitter repeats its initial endpoint as the last incidence.
        # The authority stores each actual vertex once; the Line cells retain
        # the closing incidence, independently of this producer row vector.
        if length(rows)>1 && rows[begin]==rows[end]
            rows=rows[begin:end-1]
        end
        all(>(0),rows) && allunique(rows) || throw(ArgumentError(
            "$caller: native Curve $owner birth vector loses unique actual identities ($tags -> $rows)"))
        produced[owner]=rows
    end
    return _model_mesh_with_producer_rows(authority,produced;caller)
end

# A primary cell's identity: its family and its sorted node labels, padded
# to eight with typemax (a hexahedron has the most primary nodes). Fixed-size
# keys hash without a per-cell vector, tuple or box: the catalogs below are
# rebuilt at every committed mesh operation (on a 200k-tet box they were half
# of optimize()).
const _ModelMeshPrimaryKey=Tuple{Symbol,NTuple{8,UInt64}}

# Odd-even transposition: eight phases sort eight entries. Each phase is a
# function of its own: a closure that captured the tuple the loop reassigns
# boxed it, at tens of heap objects a key.
@inline function _model_mesh_sort8(t::NTuple{8,UInt64})
    for phase in 1:8
        t=_model_mesh_sort8_phase(t,isodd(phase))
    end
    return t
end

@inline _model_mesh_sort8_phase(t::NTuple{8,UInt64},odd::Bool)=ntuple(Val(8)) do i
    j=odd ? (isodd(i) ? i+1 : i-1) : (i==1 || i==8 ? i : (iseven(i) ? i+1 : i-1))
    i==j ? t[i] : (i<j ? min(t[i],t[j]) : max(t[i],t[j]))
end

function _model_mesh_primary_key(family,tags)::_ModelMeshPrimaryKey
    count=length(tags)
    count<=8 || throw(ArgumentError("primary cell with $count nodes"))
    first_index=firstindex(tags)
    return (family,_model_mesh_sort8(ntuple(i->i<=count ?
        UInt64(tags[first_index+i-1]) : typemax(UInt64),8)))
end

# Element label -> (family, node rows) of every primary cell (with its
# support nodes when asked); the rows are views of the blocks.
function _model_mesh_primary_cells(mesh::MixedMesh;include_supports=false)
    data=mesh.entity_data
    catalog=Dict{UInt64,Tuple{Symbol,SubArray{Int32,1,Matrix{Int32},Tuple{UnitRange{Int},Int},true}}}()
    sizehint!(catalog,sum(block->block isa ElementBlock ? size(block.nodes,2) : 0,mesh.blocks;init=0))
    for (bi,block) in enumerate(mesh.blocks)
        block isa ElementBlock || continue
        family=msh_family(block.msh)
        width=_msh_primary_nodes(family)
        width==0 && continue
        rows=1:(include_supports ? size(block.nodes,1) : width)
        tags=data.external_element_tags[bi]
        for column in axes(block.nodes,2)
            catalog[tags[column]]=(family,view(block.nodes,rows,column))
        end
    end
    return catalog
end

# Primary identity -> element label, or nothing when two cells share it.
function _model_mesh_primary_identities(mesh::MixedMesh)
    data=mesh.entity_data
    labels=data.external_node_tags
    identities=Dict{_ModelMeshPrimaryKey,Union{Nothing,UInt64}}()
    for (bi,block) in enumerate(mesh.blocks)
        block isa ElementBlock || continue
        family=msh_family(block.msh)
        width=_msh_primary_nodes(family)
        width==0 && continue
        width<=8 || throw(ArgumentError("primary cell with $width nodes"))
        tags=data.external_element_tags[bi]
        nodes=block.nodes
        for column in axes(nodes,2)
            key=(family,_model_mesh_sort8(ntuple(i->i<=width ?
                UInt64(labels[nodes[i,column]]) : typemax(UInt64),8)))
            identities[key]=haskey(identities,key) ? nothing : tags[column]
        end
    end
    return identities
end

_model_mesh_primary_catalog(mesh::MixedMesh;include_supports=false)=
    (_model_mesh_primary_cells(mesh;include_supports),_model_mesh_primary_identities(mesh))

# Whether row `old_row` of `previous` and row `new_row` of `mesh` hold the
# same node: the same owner, coordinates and parameters, compared as
# `isequal` compares them. Nothing is sliced.
@inline function _model_mesh_unchanged_node(previous::MixedMesh,old_row::Integer,
        mesh::MixedMesh,new_row::Integer)
    previous.entity_data.node_entities[old_row]==mesh.entity_data.node_entities[new_row] ||
        return false
    for axis in 1:3
        isequal(previous.coords[axis,old_row],mesh.coords[axis,new_row]) || return false
    end
    return isequal(previous.entity_data.node_parametric[old_row],
        mesh.entity_data.node_parametric[new_row])
end

# One carrier block of `_model_mesh_rebound_carrier`: its cells over the
# carrier's rebound rows, or `nothing` when a cell loses its actual identity.
# The cell of each label is found through a table from label to cell position
# (`_model_mesh_cell_positions`) and read in place.
function _model_mesh_rebound_carrier_block(previous::_ModelMeshAuthority,mesh::MixedMesh,
        bi::Int,msh,cells::Matrix{Int32},old_cells,element_tag_map,table::Vector{UInt64},
        sparse::Dict{UInt64,UInt64},dense::Bool,inverse::Vector{Int32},include_supports::Bool)
    family=msh_family(msh);width=size(cells,1)
    old_tags=previous.mesh.entity_data.external_node_tags
    rebound=similar(cells)
    for column in axes(cells,2)
        old_tag=if old_cells!==nothing
            width<=8 || throw(ArgumentError("primary cell with $width nodes"))
            key=(family,_model_mesh_sort8(ntuple(i->i<=width ?
                UInt64(old_tags[previous.carrier_rows[cells[i,column]]]) : typemax(UInt64),8)))
            get(old_cells,key,nothing)
        else
            previous.carrier_cells[bi][column]
        end
        old_tag!==nothing || return nothing
        tag=element_tag_map===nothing ? old_tag : get(element_tag_map,old_tag,nothing)
        tag===nothing && return nothing
        packed=dense ? (0<tag<=length(table) ? table[tag] : UInt64(0)) : get(sparse,tag,UInt64(0))
        packed==0 && return nothing
        block=mesh.blocks[Int(packed>>32)]::ElementBlock
        msh_family(block.msh)===family || return nothing
        current=Int(packed&0xffffffff)
        (include_supports ? size(block.nodes,1) : _msh_primary_nodes(family))==width ||
            return nothing
        for slot in 1:width
            node=inverse[block.nodes[slot,current]]
            node>0 || return nothing
            rebound[slot,column]=node
        end
    end
    return rebound
end

function _model_mesh_rebound_carrier(previous::_ModelMeshAuthority,mesh::MixedMesh;
        node_tag_map=nothing,element_tag_map=nothing)
    carrier=previous.carrier
    carrier!==nothing && previous.mesh!==nothing || return nothing,Int32[]
    carrier isa MixedMesh && isempty(previous.carrier_cells) && return nothing,Int32[]
    old_tags=previous.mesh.entity_data.external_node_tags
    positions=Dict(tag=>Int32(row) for (row,tag) in enumerate(mesh.entity_data.external_node_tags))
    rows=Int32[get(positions,node_tag_map===nothing ? old_tags[row] :
        get(node_tag_map,old_tags[row],nothing),Int32(0)) for row in previous.carrier_rows]
    all(>(0),rows) && allunique(rows) || return nothing,Int32[]
    inverse=zeros(Int32,nnodes(mesh));inverse[rows]=Int32.(1:length(rows))
    # Only what is read: the old identities when the carrier has no cell
    # labels, where each new label's cell sits always. A new cell is read in
    # place: the table of every cell with a view of its nodes this used to
    # build, and a node vector per cell, were most of a rebind's allocations.
    old_cells=isempty(previous.carrier_cells) ? _model_mesh_primary_identities(previous.mesh) : nothing
    include_supports=carrier isa MixedMesh && any(block->msh_spec(block.msh).order>1,carrier.blocks)
    table,sparse,dense=_model_mesh_cell_positions(mesh)
    output=Matrix{Int32}[]
    for (bi,(msh,cells)) in enumerate(_model_mesh_carrier_blocks(carrier))
        rebound=_model_mesh_rebound_carrier_block(previous,mesh,bi,msh,cells,old_cells,
            element_tag_map,table,sparse,dense,inverse,include_supports)
        rebound===nothing && return nothing,Int32[]
        push!(output,rebound)
    end
    # A node the edit left as it was keeps the carrier's own coordinates (and
    # parameters); any other takes the actual mesh's.
    coords=mesh.coords[:,rows]
    rebound=if carrier isa Mesh
        for (slot,(old_row,new_row)) in enumerate(zip(previous.carrier_rows,rows))
            _model_mesh_unchanged_node(previous.mesh,old_row,mesh,new_row) || continue
            for axis in axes(coords,1)
                coords[axis,slot]=carrier.coords[axis,slot]
            end
        end
        Mesh(coords;segs=output[1],tris=output[2],tets=output[3],
             seg_tag=carrier.seg_tag,tri_tag=carrier.tri_tag,tet_tag=carrier.tet_tag)
    else
        blocks=ElementBlock[ElementBlock(block.msh,nodes,block.tags) for
            (block,nodes) in zip(carrier.blocks,output)]
        old_data=carrier.entity_data
        data=nothing
        if old_data!==nothing
            parameters=deepcopy(mesh.entity_data.node_parametric[rows])
            for (slot,(old_row,new_row)) in enumerate(zip(previous.carrier_rows,rows))
                _model_mesh_unchanged_node(previous.mesh,old_row,mesh,new_row) || continue
                for axis in axes(coords,1)
                    coords[axis,slot]=carrier.coords[axis,slot]
                end
                parameters[slot]=old_data.node_parametric[slot]
            end
            data=Elements._native_mixed_entity_data(mesh.entity_data.entities;
                node_entities=mesh.entity_data.node_entities[rows],node_parametric=parameters,
                external_node_tags=mesh.entity_data.external_node_tags[rows],
                block_entities=old_data.block_entities,
                external_element_tags=[UInt64[tag for tag in block] for block in
                    _model_mesh_rebound_cell_tags(previous,element_tag_map)])
        end
        MixedMesh(coords,blocks;physical_names=carrier.physical_names,entity_data=data,
            elementary_entities=carrier.elementary_entities,periodic_links=carrier.periodic_links,
            ancillary_sections=carrier.ancillary_sections,data_sections=carrier.data_sections,
            partition_data=carrier.partition_data)
    end
    return rebound,rows
end

function _model_mesh_refined_carrier(plan,carrier::Mesh,tags;caller="mesh refinement")
    # The carrier was validated when its authority was built, and every child
    # below must be one actual cell of the refined mesh in an even
    # permutation, which no invalid child can be. The trace is run for its
    # node and cell order alone, so it validates neither its input nor its
    # result (1.7 s of 2.2 s on 497,124 tetrahedra).
    trace=Refine._refine_uniform_traced(carrier;require_positive_tets=false,trusted=true)
    length(tags)==nnodes(carrier) || throw(ArgumentError(
        "$caller: original carrier identities do not align with refinement input"))
    rows=Vector{Int32}(undef,nnodes(trace.mesh))
    old_rows=zeros(Int32,count(!iszero,trace.primary_map))
    for (old,compact) in enumerate(trace.primary_map)
        compact==0 && continue
        old_rows[compact]=Int32(old)
        rows[compact]=plan.refine_primary_rows[tags[old]]
    end
    for ((a,b),midpoint) in trace.midpoint_ids
        key=minmax(tags[old_rows[a]],tags[old_rows[b]])
        rows[midpoint]=plan.refine_edge_rows[key]
    end
    allunique(rows) && all(row->0<row<=nnodes(plan.mesh),rows) || throw(ArgumentError(
        "$caller: refined carrier identities do not form a valid injection"))
    # Node provenance alone does not certify a carrier's new cells: each must be
    # the only cell of the refined mesh on its primary nodes, and an even
    # permutation of it. Node labels name the rows one to one, so two cells
    # have the same labels exactly when they have the same rows. A cell is
    # looked up among the cells that share its largest row (a refined cell's
    # largest row is a midpoint, which few cells share) and that have the same
    # row sum: nothing is hashed and nothing is allocated per cell.
    labels=plan.mesh.entity_data.external_node_tags
    if allunique(labels)
        function by_largest_row(tables::Vector{Matrix{Int32}},width::Int,node_count::Int)
            starts=zeros(Int32,node_count+2);total=0
            @inbounds for nodes in tables,column in axes(nodes,2)
                high=nodes[1,column]
                for row in 2:width
                    high=max(high,nodes[row,column])
                end
                starts[high+2]+=Int32(1);total+=1
            end
            @inbounds for node in 3:node_count+2
                starts[node]+=starts[node-1]
            end
            table_of=Vector{Int32}(undef,total);column_of=Vector{Int32}(undef,total)
            sum_of=Vector{Int64}(undef,total)
            @inbounds for (table,nodes) in enumerate(tables),column in axes(nodes,2)
                high=nodes[1,column];sum=Int64(high)
                for row in 2:width
                    high=max(high,nodes[row,column]);sum+=nodes[row,column]
                end
                position=starts[high+1]+Int32(1);starts[high+1]=position
                table_of[position]=table;column_of[position]=column;sum_of[position]=sum
            end
            # Afterwards the cells whose largest row is `r` are starts[r]+1:starts[r+1].
            return starts,table_of,column_of,sum_of
        end
        function certified(tables::Vector{Matrix{Int32}},starts::Vector{Int32},
                table_of::Vector{Int32},column_of::Vector{Int32},sum_of::Vector{Int64},
                rows::Vector{Int32},cells::Matrix{Int32},width::Int)
            @inbounds for column in axes(cells,2)
                high=rows[cells[1,column]];sum=Int64(high)
                for row in 2:width
                    node=rows[cells[row,column]]
                    high=max(high,node);sum+=node
                end
                found=0;inversions=0
                for position in starts[high]+1:starts[high+1]
                    sum_of[position]==sum || continue
                    target=tables[table_of[position]];target_column=column_of[position]
                    # Where each carrier node sits in the candidate cell (0: nowhere).
                    p1=0;p2=0;p3=0;p4=0
                    for row in 1:width
                        node=rows[cells[row,column]];spot=0
                        for slot in 1:width
                            if target[slot,target_column]==node
                                spot=slot
                                break
                            end
                        end
                        row==1 ? (p1=spot) : row==2 ? (p2=spot) : row==3 ? (p3=spot) : (p4=spot)
                    end
                    (p1==0 || p2==0 || (width>=3 && p3==0) || (width>=4 && p4==0)) && continue
                    found+=1
                    inversions=(p1>p2)+(width>=3 ? (p1>p3)+(p2>p3) : 0)+
                        (width>=4 ? (p1>p4)+(p2>p4)+(p3>p4) : 0)
                end
                (found==1 && iseven(inversions)) || return false
            end
            return true
        end
        for (family,cells) in ((:lin,trace.mesh.segs),(:tri,trace.mesh.tris),(:tet,trace.mesh.tets))
            isempty(cells) && continue
            width=size(cells,1)
            tables=Matrix{Int32}[block.nodes for block in plan.mesh.blocks
                if block isa ElementBlock && msh_family(block.msh)===family]
            starts,table_of,column_of,sum_of=by_largest_row(tables,width,nnodes(plan.mesh))
            certified(tables,starts,table_of,column_of,sum_of,rows,cells,width) ||
                return nothing,Int32[]
        end
        refined=trace.mesh
        output=Mesh(plan.mesh.coords[:,rows];segs=refined.segs,tris=refined.tris,tets=refined.tets,
            seg_tag=refined.seg_tag,tri_tag=refined.tri_tag,tet_tag=refined.tet_tag)
        return output,rows
    end
    catalog,actual=_model_mesh_primary_catalog(plan.mesh)
    for (family,cells) in ((:lin,trace.mesh.segs),(:tri,trace.mesh.tris),(:tet,trace.mesh.tets))
        for column in axes(cells,2)
            key=_model_mesh_primary_key(family,labels[rows[cells[:,column]]])
            tag=get(actual,key,nothing)
            tag!==nothing || return nothing,Int32[]
            source=rows[cells[:,column]];target=catalog[tag][2]
            permutation=Int[findfirst(==(node),target) for node in source]
            inversions=sum(permutation[i]>permutation[j] for i in eachindex(permutation)
                for j in i+1:length(permutation);init=0)
            iseven(inversions) || return nothing,Int32[]
        end
    end
    refined=trace.mesh
    output=Mesh(plan.mesh.coords[:,rows];segs=refined.segs,tris=refined.tris,tets=refined.tets,
        seg_tag=refined.seg_tag,tri_tag=refined.tri_tag,tet_tag=refined.tet_tag)
    return output,rows
end

# After entities left the model. Their products go here; the owner of the mesh
# drops their nodes and cells, and until then an owner without a product marks
# them, also when a new entity has taken the tag.
function _model_mesh_without_entities(previous,removed)
    previous===nothing && return nothing
    kept(owner)=!((Int(owner[1]),Int(owner[2])) in removed)
    select(table)=filter(entry->kept(first(entry)),table)
    return _ModelMeshAuthority(previous.mesh,select(previous.products),filter(kept,previous.done),
        previous.private_rank,select(previous.native_inputs),previous.carrier,previous.carrier_rows,
        select(previous.producer_rows),previous.carrier_cells,
        select(previous.surface_constructor_inputs),previous.emitted_geometry)
end

# The authority of a mesh that differs from the previous one only in the places
# of its nodes. Rows, products and ranks hold for it; the geometry carrier and
# the constructor receipts follow the nodes.
function _model_mesh_moved_authority(previous::_ModelMeshAuthority,mesh::MixedMesh)
    previous.mesh===nothing && return previous
    carrier=previous.carrier===previous.mesh ? mesh : _model_mesh_moved_carrier(previous,previous.carrier,mesh)
    result=_ModelMeshAuthority(mesh,previous.products,previous.done,previous.private_rank,
        Dict{Tuple{Int,Int32},Union{Mesh,MixedMesh}}(),carrier,previous.carrier_rows,
        previous.producer_rows,previous.carrier_cells)
    return _model_mesh_retained_constructors(result,previous)
end

_model_mesh_moved_carrier(previous,::Nothing,mesh)=nothing
function _model_mesh_moved_carrier(previous,carrier::Union{Mesh,MixedMesh},mesh)
    coords=copy(carrier.coords)
    data=carrier isa MixedMesh ? carrier.entity_data : nothing
    parameters=data===nothing ? nothing : copy(data.node_parametric)
    # As in `_model_mesh_rebound_carrier`, a node that stays keeps what the carrier has.
    for (slot,row) in enumerate(previous.carrier_rows)
        _model_mesh_unchanged_node(previous.mesh,row,mesh,row) && continue
        for axis in 1:3
            coords[axis,slot]=mesh.coords[axis,row]
        end
        parameters===nothing || (parameters[slot]=mesh.entity_data.node_parametric[row])
    end
    carrier isa Mesh && return Mesh(coords;segs=carrier.segs,tris=carrier.tris,tets=carrier.tets,
        seg_tag=carrier.seg_tag,tri_tag=carrier.tri_tag,tet_tag=carrier.tet_tag)
    data===nothing || (data=Elements.MixedEntityData(Elements._OWNED_MIXED_ENTITY_DATA,data.entities,
        data.node_entities,parameters,data.external_node_tags,data.block_entities,data.external_element_tags,
        data.native_mesh_tags))
    return MixedMesh(Elements._TRUSTED_MIXED_STORAGE,coords,carrier.blocks,carrier.physical_names,data,
        carrier.elementary_entities,carrier.periodic_links,carrier.ancillary_sections,
        carrier.data_sections,carrier.partition_data)
end

function _model_mesh_rebind_authority(previous::_ModelMeshAuthority,mesh::MixedMesh)
    previous.mesh===nothing && return previous
    old=previous.mesh.entity_data
    by_tag=Dict(tag=>previous.private_rank[row] for (row,tag) in enumerate(old.external_node_tags))
    rank=Vector{UInt64}(undef,nnodes(mesh));next=maximum(previous.private_rank;init=UInt64(0))
    for (row,tag) in enumerate(mesh.entity_data.external_node_tags)
        value=get(by_tag,tag,UInt64(0))
        if value==0
            next<typemax(UInt64) || throw(ArgumentError("mesh authority: private vertex rank overflows UInt64"))
            next+=UInt64(1);value=next
        end
        rank[row]=value
    end
    carrier,rows=_model_mesh_rebound_carrier(previous,mesh)
    authority=carrier===nothing ? _model_mesh_authority(mesh,previous.done;private_rank=rank) :
        _model_mesh_authority(mesh,previous.done;private_rank=rank,carrier,carrier_rows=rows,
            carrier_cells=_model_mesh_rebound_cell_tags(previous))
    positions=Dict(tag=>Int32(row) for (row,tag) in enumerate(mesh.entity_data.external_node_tags))
    produced=Dict{Tuple{Int,Int32},Vector{Int32}}()
    for (owner,old_rows) in previous.producer_rows
        haskey(authority.products,owner) || continue
        rebound=Int32[get(positions,old.external_node_tags[row],Int32(0)) for row in old_rows]
        all(>(0),rebound) || continue
        produced[owner]=rebound
    end
    return _model_mesh_retained_constructors(_model_mesh_with_producer_rows(authority,produced),previous)
end

function _model_mesh_retained_constructors(result::_ModelMeshAuthority,previous::_ModelMeshAuthority)
    # Constructor receipts stay bound only while the rebound product keeps the
    # same node/cell identities; retain each receipt that still validates,
    # move the ones whose bound nodes only moved, and drop the ones the new
    # mesh genuinely invalidated. Each receipt is checked on its own, and the
    # table is bound once: binding replaces the whole receipt table, so
    # binding them one after the other kept only the last.
    retained=Dict{Tuple{Int,Int32},MixedMesh}()
    for (owner,receipt) in previous.surface_constructor_inputs
        bound=_model_mesh_rebound_surface_constructor(result,owner,receipt)
        bound===nothing || (retained[owner]=bound)
    end
    isempty(retained) && return result
    return _model_mesh_with_surface_constructor_inputs(result,retained;trusted=keys(retained))
end

# The receipt of `owner` over a rebound authority: the receipt itself while
# it still validates; else, when only bound node coordinates and parameters
# changed, the receipt moved with its nodes (`_model_surface_constructor_moved`)
# once it validates; else `nothing`.
function _model_mesh_rebound_surface_constructor(authority::_ModelMeshAuthority,owner,receipt)
    caller="Surface constructor input"
    try
        _model_mesh_with_surface_constructor_inputs(authority,Dict(owner=>receipt);caller)
        return receipt
    catch err
        err isa ArgumentError || rethrow()
    end
    owner[1]==2 && haskey(authority.products,owner) || return nothing
    try
        # The view `_model_mesh_with_surface_constructor_inputs` validates
        # against, read and dropped here: the moved receipt copies its values.
        actual=_model_mesh_product(authority,2,Int(owner[2]);caller,
            producer_order=true,first_order=true,shared=true)
        moved=_model_surface_constructor_moved(actual,receipt,caller)
        moved===nothing && return nothing
        _model_surface_constructor_binding(actual,moved,caller)
        return moved
    catch err
        err isa ArgumentError || rethrow()
        return nothing
    end
end

# Attached cells can survive a geometry edit or a merge. A single meshed
# volume must not skip the curve and surface passes for a newly added one.
# As in Gmsh, a Volume counts by its cells alone, whoever made them (a merged
# mesh does not mark its entities as done); Curves and Surfaces count when
# generate has made their meshes. `have` lists the owners of cells outside
# the discrete entities.
function _model_completed_dimension(m,entities,have,done,only_visible)
    for dim in (3,2,1)
        any(owner->owner[1]==dim,have) || continue
        complete=true
        for (edim,tag) in entities
            edim==dim || continue
            dim==3 && haskey(m.discrete,(dim,tag)) && continue
            only_visible && model_entity_visibility(m,dim,tag)==0 && continue
            owner=(dim,Int32(tag))
            if !(owner in done || dim==3 && owner in have)
                complete=false
                break
            end
        end
        complete && return dim
    end
    return -1
end

# The completed entities after PartitionMesh: its new Surfaces start as done
# (`discreteFace` in Gmsh), its new Curves do not.
function _model_partition_done(previous,part_entities)
    done=previous===nothing ? Set{Tuple{Int,Int32}}() : copy(previous.done)
    for (dim,tag) in keys(part_entities)
        dim==2 && push!(done,(2,Int32(tag)))
    end
    return done
end

@inline function _model_mesh_generation_phases(dimension::Int,status::Int)
    dimension in (2,3) || throw(ArgumentError("higher generation requires dimension two or three"))
    status in -1:3 || throw(ArgumentError("invalid actual mesh status"))
    return (one=status<1,two=dimension==2 || status<2,three=dimension==3)
end

function _model_mesh_curve_births(authority,model,curve::Int,caller;used_only=false,
                                  producer_order=true)
    authority===nothing && return nothing
    # A transfinite face asks for each of its sides several times, and a
    # Region again for every face: the chain is read once per authority. The
    # result is read-only for every caller. A hit is checked against the
    # coordinates and parameters the authority's mesh holds now, which a
    # coordinate edit changes in place.
    derived=authority.derived
    key=4*curve+(used_only ? 2 : 0)+(producer_order ? 1 : 0)
    # Hold the lock only for table access. Building or checking a chain can
    # run concurrently with other reads of this immutable mesh snapshot.
    cache,hit=@lock derived.lock begin
        current=derived.births
        if !(current isa _ModelMeshBirthCache && current.mesh===authority.mesh &&
                current.products===authority.products && current.producer_rows===authority.producer_rows)
            current=_ModelMeshBirthCache(authority.mesh,authority.products,authority.producer_rows,
                Dict{Int,Any}())
            derived.births=current
        end
        (current,get(current.table,key,missing))
    end
    if hit!==missing
        result,rows=hit
        (result===nothing || _model_mesh_births_current(authority,result.mesh,rows)) && return result
    end
    result=_model_mesh_curve_births_read(authority,model,curve,caller;used_only,producer_order)
    # The rows of the actual mesh the product cut was read from, as
    # `_model_mesh_product` takes them.
    product=get(authority.products,(1,Int32(curve)),nothing)
    produced=producer_order ? get(authority.producer_rows,(1,Int32(curve)),nothing) : nothing
    rows=product===nothing ? Int32[] : produced===nothing ? product.rows : produced
    @lock derived.lock cache.table[key]=(result,rows)
    return result
end

# Whether a cached chain still has the coordinates and parameters of the
# authority's mesh at its product's rows.
function _model_mesh_births_current(authority,mesh,rows)
    source=authority.mesh;data=mesh.entity_data
    length(rows)==size(mesh.coords,2) || return false
    for (column,row) in enumerate(rows)
        for axis in 1:3
            isequal(mesh.coords[axis,column],source.coords[axis,row]) || return false
        end
        isequal(data.node_parametric[column],source.entity_data.node_parametric[row]) || return false
    end
    return true
end

function _model_mesh_curve_births_read(authority,model,curve::Int,caller;used_only=false,
                                       producer_order=true)
    # A re-generated Curve leaves its superseded owned vertices in the actual
    # mesh until `_dim01_finish!` drops them. The bound producer rows name the
    # emitted chain, so read the emitted product view — owned orphans must not
    # join the open-chain check. Sweep consumers request the full product and
    # validate its unused owned rows separately.
    mesh=_model_mesh_product(authority,1,curve;caller,producer_order)
    mesh===nothing && return nothing
    all(block->isempty(block.nodes),mesh.blocks) && return nothing
    all(block->block.msh==1,mesh.blocks) || throw(ArgumentError(
        "$caller: actual Curve[$curve] input must contain linear Line cells"))
    _curve_known(model,curve) || throw(ArgumentError("$caller: actual Curve[$curve] is unknown"))
    endpoints=_model_curve_ends(model,curve)
    endpoints[1]!=endpoints[2] || throw(ArgumentError(
        "$caller: actual Curve[$curve] chain must be open"))
    data=mesh.entity_data
    active=used_only ? falses(nnodes(mesh)) : trues(nnodes(mesh))
    if used_only
        for block in mesh.blocks,row in block.nodes
            active[row]=true
        end
    end
    function endpoint_rows(point_tag)
        # Mesh0D chooses its first owned vertex for the Curve endpoint, while
        # an absent Point cell is constructed from the last owned vertex.
        # Bind the Point-owned row already incident to this actual Line chain
        # before consulting Point-cell incidence retained after order pruning.
        owned=findall(row->active[row] && data.node_entities[row]==(0,Int32(point_tag)),eachindex(active))
        isempty(owned) || return owned
        product=_model_mesh_product(authority,0,point_tag;caller,shared=true)
        point_tags=Set{UInt64}()
        if product!==nothing
            for block in product.blocks,column in axes(block.nodes,2)
                block.msh==15 || continue
                push!(point_tags,product.entity_data.external_node_tags[block.nodes[1,column]])
            end
        end
        return findall(row->active[row] && data.external_node_tags[row] in point_tags,eachindex(active))
    end
    born=get(authority.producer_rows,(1,Int32(curve)),nothing)
    starts,ends=if born===nothing
        endpoint_rows(endpoints[1]),endpoint_rows(endpoints[2])
    else
        # These are actual Curve emitter endpoints, retained through explicit
        # node-tag maps. A Point cell can use a different coincident vertex.
        tags=authority.mesh.entity_data.external_node_tags
        findall(row->active[row] && data.external_node_tags[row]==tags[born[begin]],eachindex(active)),
            findall(row->active[row] && data.external_node_tags[row]==tags[born[end]],eachindex(active))
    end
    length(starts)==length(ends)==1 || throw(ArgumentError(
        "$caller: actual Curve[$curve] chain has ambiguous endpoint identities"))
    neighbors=[Int32[] for _ in 1:nnodes(mesh)]
    for block in mesh.blocks,column in axes(block.nodes,2)
        a,b=block.nodes[:,column]
        a!=b || throw(ArgumentError("$caller: actual Curve[$curve] repeats a Line node"))
        push!(neighbors[a],b);push!(neighbors[b],a)
    end
    first=Int32(only(starts));last=Int32(only(ends))
    all(row->!active[row] || length(neighbors[row])==(row in (first,last) ? 1 : 2),eachindex(neighbors)) ||
        throw(ArgumentError("$caller: actual Curve[$curve] cells do not form one open chain"))
    rows=Int32[first];visited=falses(nnodes(mesh));visited[first]=true
    previous=Int32(0);current=first
    while current!=last
        adjacent=neighbors[current]
        next=adjacent[1]==previous ? adjacent[2] : adjacent[1]
        visited[next] && throw(ArgumentError("$caller: actual Curve[$curve] contains a cycle"))
        push!(rows,next);visited[next]=true;previous=current;current=next
    end
    length(rows)==count(active) || throw(ArgumentError(
        "$caller: actual Curve[$curve] contains disconnected Line cells"))
    return (mesh=mesh,rows=rows)
end

function _model_mesh_curve_input(authority,model,curve::Int,caller)
    source=_model_mesh_curve_births(authority,model,curve,caller)
    source===nothing && return nothing
    return NTuple{3,Float64}[ntuple(axis->source.mesh.coords[axis,row],3) for row in source.rows]
end

function _model_mesh_top_states(top_states,cells::Int,caller)
    top_states===nothing && return nothing
    top_states isa AbstractVector && length(top_states)==cells &&
        all(state->state isa Integer && !(state isa Bool) && state in (1,2),top_states) ||
        throw(ArgumentError("$caller: retained actual cap states do not align with source Quads"))
    Base.require_one_based_indexing(top_states)
    return top_states
end

struct _ModelMeshCapInput
    top_states::Vector{UInt8}
    mesh::MixedMesh
    upper_rows::Vector{Int32}
end

function _model_mesh_cap_input(authority,source_mesh,top::Int,columns,caller)
    authority===nothing && return nothing
    cap=_model_mesh_product(authority,2,top;caller)
    cap===nothing && return nothing
    all(block->isempty(block.nodes),cap.blocks) && return nothing
    source_mesh isa MixedMesh && length(source_mesh.blocks)==1 &&
        only(source_mesh.blocks).msh==3 || throw(ArgumentError(
        "$caller: retained cap requires the actual linear Quad source"))
    length(cap.blocks)==1 && only(cap.blocks).msh==2 || throw(ArgumentError(
        "$caller: retained cap requires one ordered linear Triangle product"))
    source=only(source_mesh.blocks).nodes;triangles=only(cap.blocks).nodes
    size(triangles,2)==Base.checked_mul(2,size(source,2)) || throw(ArgumentError(
        "$caller: retained cap must contain two actual triangles per source Quad"))
    size(columns,2)==nnodes(source_mesh) || throw(ArgumentError(
        "$caller: retained cap source columns do not align with actual source rows"))
    targets=Dict{NTuple{3,Float64},Int32}()
    for row in axes(columns,2)
        point=columns[end,row]
        haskey(targets,point) && throw(ArgumentError(
            "$caller: actual source top columns are coincident"))
        targets[point]=Int32(row)
    end
    spans=ntuple(axis->begin
        bounds=extrema(columns[end,row][axis] for row in axes(columns,2))
        bounds[2]-bounds[1]
    end,3)
    search_axis=argmax(spans)
    column_order=sortperm(collect(axes(columns,2));
        by=row->columns[end,row][search_axis],alg=Base.Sort.MergeSort)
    ordered_values=Float64[columns[end,row][search_axis] for row in column_order]
    projection=zeros(Int32,nnodes(cap));upper=zeros(Int32,nnodes(source_mesh))
    tolerance=64eps(Float64)*max(maximum(abs,cap.coords),maximum(abs,source_mesh.coords))
    for row in axes(cap.coords,2)
        point=ntuple(axis->cap.coords[axis,row],3)
        target=get(targets,point,Int32(0))
        if target==0
            # This verifies a known analytical column, without deriving the
            # cap vector or a source cell order from a volume's faces.
            lower=searchsortedfirst(ordered_values,point[search_axis]-tolerance)
            upper_bound=searchsortedlast(ordered_values,point[search_axis]+tolerance)
            for position in lower:upper_bound
                candidate=column_order[position]
                maximum(abs(columns[end,candidate][axis]-point[axis]) for axis in 1:3)<=tolerance || continue
                target==0 || throw(ArgumentError(
                    "$caller: retained cap node has ambiguous source columns"))
                target=Int32(candidate)
            end
        end
        target>0 || throw(ArgumentError("$caller: retained cap node has no actual source column"))
        upper[target]==0 || throw(ArgumentError(
            "$caller: distinct retained cap nodes share a source column"))
        projection[row]=target;upper[target]=Int32(row)
    end
    all(>(0),upper) || throw(ArgumentError("$caller: retained cap omits an actual source column"))
    states=Vector{UInt8}(undef,size(source,2))
    for cell in axes(source,2)
        quad=@view source[:,cell]
        first=projection[triangles[:,2cell-1]];second=projection[triangles[:,2cell]]
        allunique(first) && allunique(second) && Set(vcat(first,second))==Set(quad) ||
            throw(ArgumentError("$caller: actual source/cap vector pairs do not correspond at Quad $cell"))
        diagonal=intersect(Set(first),Set(second))
        state=diagonal==Set((quad[1],quad[3])) ? UInt8(1) :
              diagonal==Set((quad[2],quad[4])) ? UInt8(2) : UInt8(0)
        state>0 || throw(ArgumentError("$caller: retained cap pair has no source diagonal at Quad $cell"))
        states[cell]=state
    end
    return _ModelMeshCapInput(states,cap,upper)
end

# A retained Surface constructor is rebound only by the actual SetOrder1 cell
# events. UID order belongs to the old receipt; current corner winding belongs
# to the current actual product. Neither coordinate sorting nor label offsets
# establish this operation's identity map.
function _model_mesh_first_order_surface_constructor_inputs(previous,current,element_mapping;
        caller="SetOrder1 Surface constructor")
    previous isa _ModelMeshAuthority && current isa _ModelMeshAuthority &&
        previous.mesh!==nothing && current.mesh!==nothing || throw(ArgumentError(
            "$caller: constructor transition lacks its actual before/after authority"))
    expected=UInt64[]
    for constructor in values(previous.surface_constructor_inputs),labels in constructor.entity_data.external_element_tags
        append!(expected,labels)
    end
    allunique(expected) && Set(keys(element_mapping))==Set(expected) &&
        all(key->key isa UInt64,keys(element_mapping)) &&
        all(value->value isa UInt64,values(element_mapping)) &&
        allunique(values(element_mapping)) || throw(ArgumentError(
            "$caller: constructor transition has missing, foreign or duplicate cell events"))
    positions=Dict(uid=>Int32(row) for (row,uid) in
        enumerate(current.mesh.entity_data.external_node_tags))
    rebound=Dict{Tuple{Int,Int32},MixedMesh}()
    for (owner,constructor) in previous.surface_constructor_inputs
        before=_model_mesh_product(previous,2,Int(owner[2]);caller,
            producer_order=true,first_order=true,shared=true)
        before!==nothing || throw(ArgumentError(
            "$caller: constructor transition loses actual Surface $owner"))
        _model_surface_constructor_binding(before,constructor,caller)
        rows=Int32[get(positions,uid,Int32(0)) for uid in
            before.entity_data.external_node_tags]
        bound=_model_mesh_with_producer_rows(current,Dict(owner=>rows);caller)
        after=_model_mesh_product(bound,2,Int(owner[2]);caller,
            producer_order=true,first_order=true,shared=true)
        after!==nothing || throw(ArgumentError(
            "$caller: constructor transition loses actual Surface $owner"))
        # Only the cell labels change: the rest of the receipt is shared.
        copy_constructor=Elements._relabeled_mixed_mesh(constructor,
            constructor.entity_data.external_node_tags,
            Vector{UInt64}[UInt64[element_mapping[uid] for uid in labels]
                for labels in constructor.entity_data.external_element_tags])
        _model_surface_constructor_binding(after,copy_constructor,caller)
        rebound[owner]=copy_constructor
    end
    return rebound
end
