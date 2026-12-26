# The lock of the session, and what is kept under it: the view of the mesh that
# the queries share, and the nodes that `set_node` has moved.

# A node that has moved since the cached mesh was made: its public tag, its row
# in that mesh, its place and its parameters.
struct _NodeMove
    tag::UInt64
    row::Int
    coord::NTuple{3,Float64}
    parametric::Union{Nothing,NodeParameter}
end

# The mesh as queries see it. With `rows` its nodes and elements have the rows
# of the cached mesh. The first `moved` moves are in it; to take them it gets
# coordinates and parameters of its own (`own`).
mutable struct _QueryView
    mesh::Union{Mesh,MixedMesh}
    class::Union{Nothing,_MeshClassification}
    const rows::Bool
    own::Bool
    moved::Int
    tree::Any
    catalogs::Any
end

# Where an entry of the discrete and attached records is: its entity, its
# record and its position there. A table is made once `scanned`, the entries
# that searches have read, has cost as much.
mutable struct _RecordEntries
    scanned::Int
    table::Union{Nothing,Dict{UInt64,Tuple{Int,Int,DiscreteEntity,Int}}}
end

# Whoever takes the lock may change the session. So taking it moves the nodes
# that `set_node` holds back in all of the mesh, and drops what queries keep.
# `_read_session` takes it without that.
mutable struct _SessionLock <: Base.AbstractLock
    const inner::ReentrantLock
    writers::Int
    extending::Bool
    view::Union{Nothing,_QueryView}
    const rests::IdDict{DiscreteEntity,Union{Nothing,DiscreteEntity}}
    nodes::_RecordEntries
    elements::_RecordEntries
    max_node_tag::Union{Nothing,UInt64}
    max_element_tag::Union{Nothing,UInt64}
    const moves::Vector{_NodeMove}
    const moved::Dict{UInt64,Int}
end
const STATE_LOCK=_SessionLock(ReentrantLock(),0,false,nothing,IdDict{DiscreteEntity,Union{Nothing,DiscreteEntity}}(),_RecordEntries(0,nothing),_RecordEntries(0,nothing),
    nothing,nothing,_NodeMove[],Dict{UInt64,Int}())

Base.lock(l::_SessionLock)=(lock(l.inner);_session_changes!(l))
Base.trylock(l::_SessionLock)=trylock(l.inner) && (_session_changes!(l);true)
Base.unlock(l::_SessionLock)=(l.writers-=1;unlock(l.inner))
Base.islocked(l::_SessionLock)=islocked(l.inner)

function _session_changes!(l::_SessionLock)
    l.writers+=1
    l.view=nothing
    isempty(l.rests) || empty!(l.rests)
    l.max_node_tag=l.max_element_tag=nothing
    Model._MODEL_KEPT[]=nothing
    for entries in (l.nodes,l.elements)
        entries.scanned=0;entries.table=nothing
    end
    isempty(l.moves) && return nothing
    try
        _settle_node_moves_locked!()
    catch
        unlock(l)
        rethrow()
    end
    return nothing
end

# Run `f`, which changes nothing but to add entries to the records, and which
# lists them in the tables of `_record_entry` (`_list_record_entries_locked!`).
function _extend_session(f::F) where {F}
    lock(STATE_LOCK.inner)
    try
        STATE_LOCK.extending && return f()
        kept=STATE_LOCK.writers==0 && isempty(STATE_LOCK.moves) ?
            map(entries->(entries.scanned,entries.table),(STATE_LOCK.nodes,STATE_LOCK.elements)) : ((0,nothing),(0,nothing))
        lock(STATE_LOCK)
        STATE_LOCK.nodes.scanned,STATE_LOCK.nodes.table=kept[1]
        STATE_LOCK.elements.scanned,STATE_LOCK.elements.table=kept[2]
        STATE_LOCK.extending=STATE_LOCK.writers==1
        try
            return f()
        catch
            STATE_LOCK.nodes.table=STATE_LOCK.elements.table=nothing
            rethrow()
        finally
            STATE_LOCK.extending=false
            unlock(STATE_LOCK)
        end
    finally
        unlock(STATE_LOCK.inner)
    end
end

# Run `f`, which only reads the session. With `moves`, `f` minds the nodes that
# `set_node` holds back; they are settled before it otherwise.
function _read_session(f::F;moves::Bool=false) where {F}
    lock(STATE_LOCK.inner)
    try
        moves || _settle_session_locked()
        return f()
    finally
        unlock(STATE_LOCK.inner)
    end
end

function _settle_session_locked()
    isempty(STATE_LOCK.moves) && return nothing
    lock(STATE_LOCK);unlock(STATE_LOCK)
    return nothing
end

# Give the cached mesh new coordinates with all nodes held back, and rebuild
# what is made from them.
function _settle_node_moves_locked!()
    moves=copy(STATE_LOCK.moves);moved=copy(STATE_LOCK.moved)
    empty!(STATE_LOCK.moves);empty!(STATE_LOCK.moved)
    try
        cached=LAST_MESH[]::MixedMesh
        class=_cached_classification_locked(cached)::_MeshClassification
        coordinates=copy(cached.coords);runtime=copy(class.node_parametric)
        for move in moves
            coordinates[:,move.row].=move.coord
            runtime[move.row]=move.parametric
        end
        _move_mesh_nodes_locked!(coordinates,runtime)
    catch
        append!(empty!(STATE_LOCK.moves),moves);merge!(empty!(STATE_LOCK.moved),moved)
        rethrow()
    end
    return nothing
end

# Give the cached mesh, which has public tags, these coordinates and parameters
# of its nodes. Elements, tags and owners stay, so the new mesh shares them.
function _move_mesh_nodes_locked!(coordinates::Matrix{Float64},runtime::NodeParameterColumn)
    cached=LAST_MESH[]::MixedMesh
    class=_cached_classification_locked(cached)::_MeshClassification
    data=cached.entity_data
    if data!==nothing
        parameters=NodeParameterColumn(undef,length(runtime))
        map!((owner,value)->value!==nothing && length(value)==owner[1] ? value : nothing,
            parameters,class.node_entities,runtime)
        data=Elements.MixedEntityData(Elements._OwnedMixedEntityData(),data.entities,data.node_entities,parameters,
            data.external_node_tags,data.block_entities,data.external_element_tags,data.native_mesh_tags)
    end
    mesh=MixedMesh(Elements._TRUSTED_MIXED_STORAGE,coordinates,cached.blocks,cached.physical_names,data,
        cached.elementary_entities,cached.periodic_links,cached.ancillary_sections,cached.data_sections,
        cached.partition_data)
    moved=_moved_classification(class,mesh,runtime)
    _replace_mesh_cache_locked!(mesh,moved;preserve_visibility=true,reconcile_records=false,moved=true)
    # Records hold copies of its nodes.
    model=_model_locked();public=moved.public_tags
    for records in (model.discrete,model.meshing.attached),record in values(records)
        for (position,tag) in enumerate(record.node_tags)
            row=get(public.node_indices,tag,0)
            row==0 && continue
            record.node_coords[:,position]=@view coordinates[:,row]
            runtime[row]===class.node_parametric[row] && continue
            values=runtime[row]
            if values===nothing
                delete!(record.node_native_params,tag)
            else
                record.node_native_params[tag]=values
                size(record.node_params)==(length(values),length(record.node_tags)) &&
                    (record.node_params[:,position]=values)
            end
        end
    end
    return nothing
end

# The classification of a mesh with the same elements and tags in other places.
function _moved_classification(class::_MeshClassification,mesh::MixedMesh,parametric)
    public=class.public_tags::_CachePublicTags
    return _MeshClassification(mesh,class.entity,class.entities,class.node_entities,class.boundaries,
        class.seg_entities,class.tri_entities,class.tet_entities,class.cell_entities,
        _CachePublicTags(mesh,public.node_tags,public.element_tags,public.node_indices,
            public.element_indices,public.authority),
        class.edge_entities,class.face_entities,class.quad_entities,parametric,
        class.mid_parametric,class.mid_keys)
end

# Hold back a node of the cached mesh. Moves that a later one of the same node
# has made useless go when they are most of the list.
function _hold_node_move_locked!(move::_NodeMove)
    moves=STATE_LOCK.moves;moved=STATE_LOCK.moved
    push!(moves,move);moved[move.tag]=length(moves)
    if length(moves)>4length(moved)+1024
        view=STATE_LOCK.view
        view===nothing || _query_view_move!(view)
        last=sort!(collect(values(moved)))
        keepat!(moves,last)
        for (position,item) in enumerate(moves)
            moved[item.tag]=position
        end
        view===nothing || (view.moved=length(moves))
    end
    STATE_LOCK.writers==0 || _settle_node_moves_locked!()
    return nothing
end

function _query_view_move!(view::_QueryView)
    moves=STATE_LOCK.moves
    view.moved==length(moves) && return view
    if !view.own
        mesh=_mixed_with_coordinates(view.mesh::MixedMesh,copy(view.mesh.coords))
        class=view.class::_MeshClassification
        view.class=_moved_classification(class,mesh,copy(class.node_parametric))
        view.mesh=mesh;view.own=true
    end
    for position in view.moved+1:length(moves)
        _query_view_place!(view,moves[position].tag,moves[position].coord,moves[position].parametric)
    end
    view.moved=length(moves)
    return view
end

function _query_view_place!(view::_QueryView,tag::UInt64,coord,parametric)
    row=get(view.class.public_tags.node_indices,tag,0)
    row==0 && return nothing
    view.mesh.coords[:,row].=coord
    view.class.node_parametric[row]=parametric
    view.tree=nothing
    return nothing
end

# The mesh that queries read, and its classification, which lists its public
# tags. It is worked out once and kept until the session may have changed.
function _mesh_query_pair_locked(caller::AbstractString)
    model=_model_locked()
    STATE_LOCK.writers==0 || return _mesh_query_pair_now(model,caller)
    view=STATE_LOCK.view
    if view===nothing
        mesh,class=_mesh_query_pair_now(model,caller)
        rows=mesh===LAST_MESH[]
        view=STATE_LOCK.view=_QueryView(mesh,class,rows,!rows,0,nothing,nothing)
    end
    _query_view_move!(view)
    return view.mesh,view.class
end

# The entries of a covered record that the cached mesh lacks, or nothing.
function _record_rest_locked(public,record::DiscreteEntity)
    STATE_LOCK.writers==0 || return _record_uncovered_view(public,record)
    return get!(()->_record_uncovered_view(public,record),STATE_LOCK.rests,record)
end

# Whether a mesh that a query got has the rows of the cached mesh.
function _query_rows_cached(mesh)
    mesh===LAST_MESH[] && return true
    view=STATE_LOCK.view
    return view!==nothing && view.mesh===mesh && view.rows
end

# The entry of the records with this tag that is first by entity, a discrete
# record before an attached one. `covered(key)` leaves out records.
function _record_entry(covered::F,m::GeoModel,tag::UInt64,elements::Bool) where {F}
    entries=elements ? STATE_LOCK.elements : STATE_LOCK.nodes
    unchanged=STATE_LOCK.writers==0 || STATE_LOCK.extending
    if unchanged && entries.table!==nothing
        found=get(entries.table,tag,nothing)
        (found===nothing || !covered((found[1],found[2]))) && return found
    end
    best=nothing;scanned=0;total=0
    for records in (m.discrete,m.meshing.attached),(key,record) in records
        tags=elements ? record.element_tags : record.node_tags
        total+=length(tags)
        best!==nothing && (key[1],key[2])>=(best[1],best[2]) && continue
        covered(key) && continue
        position=findfirst(==(tag),tags)
        scanned+=length(tags)
        position===nothing || (best=(key[1],key[2],record,position))
    end
    if unchanged && entries.table===nothing && (entries.scanned+=scanned)>100total>0
        entries.table=_record_entry_table(m,elements)
    end
    return best
end

# The entries of a record from `first` on are new.
function _list_record_entries_locked!(dim::Int,entity::Int,record::DiscreteEntity,first::Integer,elements::Bool)
    table=(elements ? STATE_LOCK.elements : STATE_LOCK.nodes).table
    table===nothing && return nothing
    tags=elements ? record.element_tags : record.node_tags
    for position in first:length(tags)
        table[tags[position]]=(dim,entity,record,position)
    end
    return nothing
end

function _record_entry_table(m::GeoModel,elements::Bool)
    table=Dict{UInt64,Tuple{Int,Int,DiscreteEntity,Int}}()
    tags(record)=elements ? record.element_tags : record.node_tags
    sizehint!(table,sum(record->length(tags(record)),values(m.discrete);init=0)+
        sum(record->length(tags(record)),values(m.meshing.attached);init=0))
    for records in (m.discrete,m.meshing.attached),(key,record) in records
        for (position,tag) in enumerate(tags(record))
            best=get(table,tag,nothing)
            best===nothing || (key[1],key[2])<(best[1],best[2]) || continue
            table[tag]=(key[1],key[2],record,position)
        end
    end
    return table
end
