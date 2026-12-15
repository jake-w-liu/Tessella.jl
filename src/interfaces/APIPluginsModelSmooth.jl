# Model smoothing projects incident element values to their actual mesh UIDs.
# NodeData is already continuous on those identities and needs no projection.

using ..Predicates: _two_sum

# Keep two limbs per component, shared by the list and model projections.
# Promote just the exceptional component if either a partial sum overflows
# or a third nonzero limb would otherwise be discarded.
struct _SmoothSums
    sums::Vector{Tuple{Float64,Float64}}
    exact::Dict{Int,Rational{BigInt}}
end
_SmoothSums()=_SmoothSums(Tuple{Float64,Float64}[],Dict{Int,Rational{BigInt}}())

function _smooth_add!(s::_SmoothSums,i,value)
    isfinite(value) || throw(ArgumentError("Smooth: nonfinite field value"))
    hi,lo=s.sums[i]
    if isnan(hi)
        s.exact[i]+=Rational{BigInt}(value)
        return nothing
    end
    total,error=_two_sum(hi,value)
    correction,lost=_two_sum(lo,error)
    if isfinite(total) && iszero(lost) && isfinite(correction)
        s.sums[i]=(total,correction)
    else
        s.exact[i]=Rational{BigInt}(hi)+Rational{BigInt}(lo)+Rational{BigInt}(value)
        s.sums[i]=(NaN,0.)
    end
    return nothing
end

function _smooth_mean(s::_SmoothSums,i,count)
    hi,lo=s.sums[i]
    isnan(hi) && return Float64(s.exact[i]/count)
    total=hi+lo
    return isfinite(total) ? total/count : Float64((Rational{BigInt}(hi)+Rational{BigInt}(lo))/count)
end

function _smooth_slot!(slots,key,sums,nc)
    start,count=get(slots,key,(0,0))
    if iszero(count)
        start=length(sums.sums)
        for _ in 1:nc
            push!(sums.sums,(0.,0.))
        end
    end
    slots[key]=(start,Base.checked_add(count,1))
    return start
end

function _plugin_model_smooth!(view,caller)
    view.model_kind=="NodeData" && return nothing
    view.model_kind in ("ElementData","ElementNodeData") || throw(ArgumentError(
        "$caller: unsupported model data type '$(view.model_kind)'"))
    _slot_capture_locked!()
    contexts=_plugin_model_contexts()
    staged_data=empty(view.model_data)
    staged_contexts=empty(view.model_contexts)
    for key in _plugin_model_keys(view)
        context=view.model_contexts[key]
        source=_plugin_model_mesh_context(context.model_slot,contexts,caller)
        mesh=source.mesh
        tags,values,nc=view.model_data[key]
        nc>0 || throw(ArgumentError("$caller: malformed model component count"))
        widths=get(context,:counts,Int32[])
        slots=Dict{UInt64,Tuple{Int,Int}}()
        sums=_SmoothSums()
        offset=1
        for (row,tag) in enumerate(tags)
            width=row<=length(widths) ? Int(widths[row]) : length(values)÷length(tags)
            next=Base.checked_add(offset,width)
            next<=length(values)+1 || throw(ArgumentError(
                "$caller: malformed model data row extents"))
            if view.model_kind=="ElementData"
                width==nc || throw(ArgumentError(
                    "$caller: malformed model data row extents"))
            else
                width%nc==0 || throw(ArgumentError(
                    "$caller: malformed model data row extents"))
            end
            index=_plugin_element_index(mesh,source.public,tag)
            if index!=0
                record=mesh_element_record(mesh,index)
                # Short ElementNodeData rows leave trailing node positions
                # undefined; skip those positions rather than averaging a
                # fabricated zero into a real node mean.
                full_positions=view.model_kind=="ElementNodeData" ? width÷nc : 0
                for (position,node) in enumerate(record.node_tags)
                    view.model_kind=="ElementNodeData" &&
                        position>full_positions && continue
                    uid=_cache_node_tag(source.public,Int(node))
                    start=_smooth_slot!(slots,uid,sums,nc)
                    base=view.model_kind=="ElementData" ? offset : offset+(position-1)*nc
                    for component in 1:nc
                        _smooth_add!(sums,start+component,values[base+component-1])
                    end
                end
            end
            offset=next
        end
        offset==length(values)+1 || throw(ArgumentError(
            "$caller: malformed model data row extents"))
        output_tags=sort!(collect(keys(slots)))
        output=Vector{Float64}(undef,Base.checked_mul(length(output_tags),nc))
        for (row,uid) in enumerate(output_tags)
            start,count=slots[uid]
            for component in 1:nc
                output[(row-1)*nc+component]=_smooth_mean(sums,start+component,count)
            end
        end
        newkey=(key[1],"NodeData")
        # Projection must not shrink the view's logical sparse storage.
        extent=max(get(context,:extent,UInt64(0)),
            _native_model_view_extent(output_tags,nnodes(mesh)))
        staged_data[newkey]=(output_tags,output,nc)
        staged_contexts[newkey]=merge(context,(
            counts=fill(Int32(nc),length(output_tags)),extent=extent))
    end
    view.model_data=staged_data
    view.model_contexts=staged_contexts
    view.model_kind="NodeData"
    return nothing
end
