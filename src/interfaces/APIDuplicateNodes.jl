# Gmsh tests overlap of two boxes, each expanded in all three directions
# by Geometry.Tolerance times the model diagonal. Keep only representatives
# in the index. A chain of individually close nodes need not be one group.
struct _NodeCoincidences{T}
    tolerance::Float64
    heads::Dict{NTuple{3,Float64},Int}
    entries::Vector{Tuple{NTuple{3,Float64},T,Int}}
end

function _NodeCoincidences(::Type{T},tol,count=0) where T
    heads=Dict{NTuple{3,Float64},Int}()
    entries=Tuple{NTuple{3,Float64},T,Int}[]
    if count>0
        sizehint!(heads,count)
        sizehint!(entries,count)
    end
    return _NodeCoincidences{T}(tol,heads,entries)
end

@inline _node_xyz(coords,i)=(coords[1,i],coords[2,i],coords[3,i])

# Gmsh visits an explicit selection in the caller's order. The first
# representative matters for a chain where only the middle node overlaps
# both ends. Within an entity the stored vertex order stays unchanged.
_duplicate_entity_ranks(pairs)=Dict(pairs[i]=>i for i in reverse(eachindex(pairs)))

function _duplicate_records(records,pairs)
    (pairs===nothing || length(pairs)<=1) && return records
    ranks=_duplicate_entity_ranks(pairs)
    return sort(records;by=r->get(ranks,(r[1],r[2]),typemax(Int)),alg=Base.Sort.MergeSort)
end

function _duplicate_node_rows(class,pairs,n;classified_order=false)
    class===nothing && return 1:n
    owners=class.node_entities
    if isempty(pairs)
        return classified_order ? sortperm(owners;alg=Base.Sort.MergeSort) : (1:n)
    end
    length(pairs)==1 && return 1:n
    ranks=_duplicate_entity_ranks(pairs)
    function rank(i)
        owner=i<=length(owners) ? owners[i] : LAST_MESH_HIGH_ORDER_MIDS[][i-length(owners)]
        return get(ranks,owner,typemax(Int))
    end
    return sortperm(1:n;by=rank,alg=Base.Sort.MergeSort)
end

function _duplicate_node_tolerance(model,cached,records)
    # An unclassified cache or a discrete entity with no elements can have
    # coordinates without any geometric entity supplying a bounding box.
    bounds=Model._MODEL_EMPTY_BOUNDS
    if any(dt->!haskey(model.discrete,dt),Model.model_entities(model))
        bounds=model_bounding_box(model,-1,-1)
    else
        if cached!==nothing
            for i in axes(cached.coords,2)
                bounds=Model._model_bounds_include(bounds,_node_xyz(cached.coords,i))
            end
        end
        for (_,_,record) in records,i in eachindex(record.node_tags)
            bounds=Model._model_bounds_include(bounds,_node_xyz(record.node_coords,i))
        end
    end
    lc=bounds===Model._MODEL_EMPTY_BOUNDS ? 1.0 :
       hypot(bounds[4]-bounds[1],bounds[5]-bounds[2],bounds[6]-bounds[3])
    return OPTIONS["Geometry.Tolerance"]*lc
end

# Buckets are wider than the search interval, so only its two endpoints
# per axis need probing. Floating keys also handle large translations.
@inline _coincidence_bucket(x,width)=iszero(width) ? x+0.0 : floor(x/width)+0.0

function _node_representative!(index::_NodeCoincidences{T},p,value::T) where T
    tol=index.tolerance
    width=16tol
    lo=ntuple(i->_coincidence_bucket(p[i]-4tol,width),3)
    hi=ntuple(i->_coincidence_bucket(p[i]+4tol,width),3)
    first=typemax(Int)
    for iz in 0:Int(lo[3]!=hi[3]),iy in 0:Int(lo[2]!=hi[2]),ix in 0:Int(lo[1]!=hi[1])
        key=(ix==0 ? lo[1] : hi[1],iy==0 ? lo[2] : hi[2],iz==0 ? lo[3] : hi[3])
        row=get(index.heads,key,0)
        while row!=0
            q,_,prev=index.entries[row]
            if all(i->p[i]-tol<=q[i]+tol && q[i]-tol<=p[i]+tol,1:3)
                first=min(first,row)
            end
            row=prev
        end
    end
    first==typemax(Int) || return index.entries[first][2]
    key=ntuple(i->_coincidence_bucket(p[i],width),3)
    push!(index.entries,(p,value,get(index.heads,key,0)))
    index.heads[key]=length(index.entries)
    return value
end

function _finish_duplicate_nodes!(changed,records_only=nothing)
    changed || return nothing
    _native_lookup_invalidate_locked!()
    iszero(OPTIONS["Mesh.Renumber"]) && return nothing
    # When only appended copies disappeared the labels may already be
    # contiguous in entity order. Views and periodic histories still need
    # their normal renumbering pass, even for an identity map.
    if records_only!==nothing && isempty(SESSION_VIEWS.order) &&
            isempty(_model_locked().meshing.periodic_uid_history)
        last=UInt64(0)
        for (_,_,record) in records_only,tag in record.node_tags
            last+=UInt64(1)
            last==tag || return _renumber_nodes()
        end
        NODE_TAG_MAX[]=max(NODE_TAG_MAX[],last)
        return nothing
    end
    return _renumber_nodes()
end
