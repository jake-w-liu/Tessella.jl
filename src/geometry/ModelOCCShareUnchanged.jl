# Blends, chamfers and thick solids keep the shapes that they do not change, as in
# OpenCASCADE: the face of a box opposite a blended edge is a face of the new solid too, with
# its tag, its edges and its points, and a wall to another solid stays one wall.

# Run `edit(stage)`, which makes new volumes of the volumes `volume_tags` and returns their
# tags, on a copy of the kernel, and bind what it makes: old shapes where nothing changed, and
# new ones in the order of their tags on the copy. With `remove` the old volumes give up their
# tags first. Nothing changes if `edit` throws. Returns the dim-tags of the new volumes.
function _model_occ_share_unchanged!(edit,m::GeoModel,volume_tags,remove::Bool,caller;requested::Int=0)
    return _model_occ_transaction(m) do
        kernel=m.occ_kernel
        in_dt=Tuple{Int,Int}[(3,t) for t in unique!(Int[abs(_model_occ_requested_tag(t,caller)) for t in volume_tags])]
        for e in in_dt
            haskey(kernel.bindings,e) || throw(ArgumentError("$caller: unknown OCC Volume[$(e[2])]"))
        end
        stage=GeoModel();stage.occ_kernel=_model_occ_kernel_copy(kernel)
        made_tags=edit(stage)
        from=stage.occ_kernel;tops=UInt64[from.bindings[(3,t)] for t in made_tags]
        made,tags,orders,known,tops=_occ_staged_shapes(kernel,from,tops)
        operands=UInt64[kernel.bindings[e] for e in in_dt];n=length(in_dt)
        wanted=copy(orders)
        same=_occ_unchanged!(kernel,made,tags,orders,operands)
        now(id)=get(same,id,id);tops=UInt64[now(x) for x in tops]
        # number the shapes in the order of their tags on the copy, the old ones too
        met=Dict{UInt64,Union{Nothing,Vector{UInt64}}}()
        for (id,order) in wanted
            x=now(id)
            met[x]=x==id ? (haskey(known,id) ? now.(known[id]) : nothing) : get(kernel.explorer,x,nothing)
            x==id ? (orders[x]=now.(order)) : (kernel.explorer[x]=now.(order))
        end
        _occ_bind_result!(m,(shapes=made,explorer=orders,shape_tags=tags),tops,
            [UInt64[] for _ in 1:n],trues(n),in_dt,n,requested,(remove,remove),caller;preserve=false)
        # how the explorer meets the parts of a shape is another matter
        for (x,order) in met
            order===nothing ? delete!(kernel.explorer,x) : (kernel.explorer[x]=order)
        end
        return Tuple{Int,Int}[kernel.shape_tags[x] for x in tops]
    end
end

# The shapes of the kernel `from` below `tops` under ids that `kernel` does not have, the
# tags by which their records name them, the order of their parts by tag, the order in which
# the explorer meets them where `from` has one, and the new ids of `tops`.
function _occ_staged_shapes(kernel,from,tops)
    ids=UInt64[];seen=Set{UInt64}();stack=copy(tops)
    while !isempty(stack)
        id=pop!(stack)
        id in seen && continue
        push!(seen,id);push!(ids,id);append!(stack,_model_occ_parts(from.shapes[id]))
    end
    free=max(kernel.next_shape,from.next_shape)
    to=Dict{UInt64,UInt64}(id=>free+UInt64(k-1) for (k,id) in enumerate(sort!(ids)))
    rank(id)=last(get(from.shape_tags,id,(0,typemax(Int))))
    made=Dict{UInt64,_ModelOCCShape}();tags=copy(kernel.shape_tags)
    orders=Dict{UInt64,Vector{UInt64}}();known=Dict{UInt64,Vector{UInt64}}()
    for id in ids
        sh=from.shapes[id];new=to[id]
        geometry=_model_occ_remap_uses(sh.geometry,to);children=UInt64[to[x] for x in sh.children]
        if sh.dimension==-2                     # a shell lists its faces in the order of their tags
            order=sortperm([rank(f) for (f,_) in sh.geometry.uses])
            geometry=merge(geometry,(uses=geometry.uses[order],));children=UInt64[f for (f,_) in geometry.uses]
        elseif sh.dimension==2
            orders[new]=unique!(UInt64[to[e] for e in sort!(UInt64[e for w in sh.children
                for (e,_) in from.shapes[w].geometry.uses];by=rank)])
        elseif sh.dimension==1
            orders[new]=UInt64[to[x] for x in sort(sh.children;by=rank)]
        end
        made[new]=_ModelOCCShape(sh.dimension,geometry,children)
        haskey(from.shape_tags,id) && (tags[new]=from.shape_tags[id])
        haskey(from.explorer,id) && (known[new]=UInt64[to[x] for x in from.explorer[id]])
    end
    return made,tags,orders,known,UInt64[to[x] for x in tops]
end
