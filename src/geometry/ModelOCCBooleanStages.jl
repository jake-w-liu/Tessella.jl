# A Boolean of the OpenCASCADE kernel in one or two stages.
#
# Solids and faces go through the operation first. Points and curves, operands of a
# fragment or held by the solids and faces, then go into its result
# (`_model_occ_lowdim_embed!`). OpenCASCADE cuts what lies inside an operand along
# with it: a point or a curve in a face stays with the pieces of the face, and what
# lies directly in a solid goes to the pieces it is in
# (BOPAlgo_Builder::FillInternalShapes). A union makes the solids that take part anew
# from their faces (BOPAlgo_BOP::BuildSolid), and what lay directly in them is gone.

# What an operation makes: the new shapes, the tags their records use, the order in
# which the explorer meets their parts, the shapes of the result and what each
# operand turned into (see `_occ_finish_boolean!`).
_occ_boolean_plan(shapes,tags,explorer,tops,images;stays=Int[],itself=Int[],merged::Bool=false)=
    (;shapes,tags,explorer,tops,images,stays=collect(Int,stays),itself=collect(Int,itself),merged)

function _model_occ_boolean_plan(m::GeoModel,op::Symbol,in_dt,objects,tools,caller;
                                 msg_out=nothing,join::Union{Bool,Symbol}=op===:union)
    kernel=m.occ_kernel
    if length(in_dt)==1                                # an operand and itself
        ids=op===:difference ? UInt64[] : UInt64[kernel.bindings[in_dt[1]]]
        return _occ_boolean_plan(Dict{UInt64,_ModelOCCShape}(),Dict{UInt64,Tuple{Int,Int}}(),
            Dict{UInt64,Vector{UInt64}}(),ids,[ids])
    end
    upper=Tuple{Int,Int}[e for e in in_dt if e[1]>=2]
    alone=length(upper)==length(in_dt)
    alone && !any(id->haskey(kernel.shapes[id].geometry,:internal),
            _model_occ_closure(kernel,UInt64[kernel.bindings[e] for e in in_dt])) &&
        return _model_occ_boolean_upper(m,op,in_dt,objects,tools,caller;msg_out,join)
    # The solids and faces may be cut before a curve is found to be unsupported: on
    # a copy of the kernel.
    m.occ_kernel=_model_occ_kernel_copy(kernel)
    try
        select=op!==:fragments || isempty(upper)
        return !alone && (select || length(upper)==1) ?
            _model_occ_lowdim_embed!(m,upper,Tuple{Int,Int}[e for e in in_dt if e[1]<2],in_dt,
                Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}(e=>[e] for e in upper),caller;
                selection=select ? (;op,objects,tools,join) : nothing) :
            _model_occ_boolean_staged(m,op,in_dt,objects,tools,caller;msg_out,join)
    finally
        m.occ_kernel=kernel
    end
end

function _model_occ_boolean_staged(m::GeoModel,op::Symbol,in_dt,objects,tools,caller;
                                   msg_out=nothing,join::Union{Bool,Symbol}=op===:union)
    kernel=m.occ_kernel                                # a copy
    upper=Int[i for (i,e) in enumerate(in_dt) if e[1]>=2]
    first_dt=in_dt[upper]
    groups=[Int[k for (k,i) in enumerate(upper) if i in group] for group in (objects,tools)]
    # The operands without what they hold; the faces in a solid are operands themselves.
    whole=Dict{UInt64,_ModelOCCShape}()
    for (k,i) in enumerate(upper), id in _model_occ_closure(kernel,UInt64[kernel.bindings[in_dt[i]]])
        shape=kernel.shapes[id]
        haskey(shape.geometry,:internal) && !haskey(whole,id) || continue
        whole[id]=shape
        kernel.shapes[id]=_ModelOCCShape(shape.dimension,
            Base.structdiff(shape.geometry,(internal=nothing,)),shape.children)
        shape.dimension==3 && op!==:union || continue
        for x in shape.geometry.internal
            kernel.shapes[x].dimension==2 && !(kernel.shape_tags[x] in first_dt) || continue
            push!(first_dt,kernel.shape_tags[x])
            for group in groups
                k in group && push!(group,length(first_dt))
            end
        end
    end
    plan=_model_occ_boolean_upper(m,op,first_dt,groups...,caller;msg_out,join)
    for (id,shape) in plan.shapes
        haskey(kernel.shapes,id) && continue
        kernel.shapes[id]=shape
        d,t=entry=plan.tags[id]
        kernel.shape_tags[id]=entry;kernel.bindings[entry]=id
        kernel.maxima[d+3]=max(kernel.maxima[d+3],t)
        kernel.next_shape=max(kernel.next_shape,id+UInt64(1))
    end
    merge!(kernel.explorer,plan.explorer)
    # A face or a solid that the operation left alone still holds what it held.
    images=plan.images[eachindex(upper)]
    tops=UInt64[id for id in plan.tops if any(image->id in image,images)]
    alive=Set(_model_occ_closure(kernel,tops))
    lower=Tuple{Int,Int}[e for e in in_dt if e[1]<2]
    for (id,shape) in sort!(collect(whole);by=first)
        if id in alive
            kernel.shapes[id]=shape
        elseif shape.dimension==2 || op!==:union
            append!(lower,(kernel.shape_tags[x] for x in shape.geometry.internal
                           if kernel.shapes[x].dimension<2))
        end
    end
    entries(ids)=Tuple{Int,Int}[kernel.shape_tags[id] for id in ids]
    inside=_model_occ_lowdim_embed!(m,entries(tops),unique!(lower),in_dt,
        Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}(zip(first_dt,entries.(images))),caller)
    return merge(inside,(shapes=merge(plan.shapes,inside.shapes),
        explorer=merge(plan.explorer,inside.explorer),merged=plan.merged,
        stays=Int[upper[k] for k in plan.stays if k<=length(upper)],
        itself=union!(Int[upper[k] for k in plan.itself if k<=length(upper)],inside.itself)))
end
