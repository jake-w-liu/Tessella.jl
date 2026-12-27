# Tags for the result of a Boolean, as `OCC_Internals::booleanOperator` of Gmsh
# 4.15.2 gives them. The operation has made its shapes; here the operands give
# up their tags, an operand that became one shape hands its tag on, and the
# rest is bound in the order `TopExp_Explorer` meets it (`_multiBind`).

# What the explorer meets below a shape. Internal shapes come after the
# boundary; `kernel.explorer` holds the order of a face's edges and of an
# edge's vertices where it is not that of the wire and the edge.
_occ_inner(kernel,id,d)=UInt64[x for x in get(kernel.shapes[id].geometry,:internal,())
                               if kernel.shapes[x].dimension==d]
_occ_explored_faces(kernel,id)=kernel.shapes[id].dimension==2 ? UInt64[id] :
    kernel.shapes[id].dimension<2 ? UInt64[] :
    vcat(UInt64[f for s in kernel.shapes[id].children for (f,_) in kernel.shapes[s].geometry.uses],
         _occ_inner(kernel,id,2))
function _occ_face_edges(kernel,f)
    edges=get(kernel.explorer,f) do
        UInt64[e for w in kernel.shapes[f].children for (e,_) in kernel.shapes[w].geometry.uses]
    end
    return vcat(edges,UInt64[e for e in _occ_inner(kernel,f,1) if !(e in edges)])
end
function _occ_explored_edges(kernel,id)
    d=kernel.shapes[id].dimension
    d==1 && return UInt64[id]
    d==0 && return UInt64[]
    edges=UInt64[e for f in _occ_explored_faces(kernel,id) for e in _occ_face_edges(kernel,f)]
    return d==3 ? append!(edges,_occ_inner(kernel,id,1)) : edges
end
_occ_edge_ends(kernel,e)=get(kernel.explorer,e,kernel.shapes[e].children)
function _occ_explored_points(kernel,id)
    d=kernel.shapes[id].dimension
    d==0 && return UInt64[id]
    d==1 && return _occ_edge_ends(kernel,id)
    points=UInt64[]
    for f in _occ_explored_faces(kernel,id)
        for e in _occ_face_edges(kernel,f)
            append!(points,_occ_edge_ends(kernel,e))
        end
        append!(points,_occ_inner(kernel,f,0))
    end
    if d==3
        for e in _occ_inner(kernel,id,1)
            append!(points,_occ_edge_ends(kernel,e))
        end
        append!(points,_occ_inner(kernel,id,0))
    end
    return points
end

# A face that gets a tag as part of a solid points out of it: Gmsh binds the
# face with the orientation in which it meets it first (the wall between two
# boxes points out of the first one, one that kept its tag as before). `against`
# tells whether the solid uses the face against its sense: that of a plane is
# `axis`, its wire's winding normal, that of any other face the side of its bare
# surface. The normal that is shown is that side, or a plane's X×Y, turned by
# `reversed`.
function _occ_point_outward!(kernel,f::UInt64,against::Bool)
    shape=kernel.shapes[f];record=shape.geometry
    g=get(record,:geometry,nothing);kind=g isa NamedTuple ? get(g,:occ,nothing) : nothing
    kind===nothing && return nothing
    reversed=against
    if kind===:plane
        hasproperty(g,:axis) && hasproperty(g,:X) && hasproperty(g,:Y) || return nothing
        reversed=(_dot3(_occ_cross(g.X,g.Y),g.axis)<0)⊻against
    end
    get(g,:reversed,false)==reversed && return nothing
    kernel.shapes[f]=_ModelOCCShape(2,merge(record,(geometry=merge(g,(reversed=reversed,)),)),
                                    shape.children)
    return nothing
end

# `m.occ_kernel` is the kernel before the operation and `made` holds the new
# shapes, with the tags their records use. `result` lists the shapes of the
# result as the operation leaves them; operand `i` turned into `images[i]`
# (empty: not modified), or is gone. Returns the dim-tags `booleanOperator`
# returns: those of the result, and each operand's.
function _occ_bind_result!(m::GeoModel,made,result::Vector{UInt64},images,gone,
                           in_dt::Vector{Tuple{Int,Int}},nobj::Int,requested::Int,
                           removes::NTuple{2,Bool},caller;preserve::Bool=true,msg_out=nothing)
    kernel=m.occ_kernel
    before=copy(kernel.shape_tags);old=Set(keys(kernel.shapes))
    for (id,shape) in made.shapes
        haskey(kernel.shapes,id) && continue
        kernel.shapes[id]=shape
        haskey(made.explorer,id) && (kernel.explorer[id]=made.explorer[id])
    end
    originals=UInt64[kernel.bindings[e] for e in in_dt]
    kept=Set{Tuple{Int,Int}}()              # tags that stay
    remove(i)=removes[i<=nobj ? 1 : 2]
    unbind!(i)=remove(i) && (kernel.fast_unbind>1 ? _model_occ_unbind_all!(kernel,originals[i],UInt64[]) :
        _model_occ_unbind!(kernel,originals[i],true;preserve=kept))
    bound(id)=haskey(kernel.shape_tags,id)
    bind!(d,tag,id)=_model_occ_bind_shape!(kernel,d,tag,id,kernel.shapes[id])
    for i in eachindex(in_dt)
        d,tag=in_dt[i]
        if requested>0 || !preserve || gone[i] || length(images[i])>1
            unbind!(i)
        elseif isempty(images[i])
            push!(kept,in_dt[i])
        elseif remove(i)
            unbind!(i)
            id=only(images[i])
            bound(id) || bind!(d,tag,id)
            push!(kept,(d,last(kernel.shape_tags[id])))
        end
    end
    # the highest tags left in the kernel and in the model
    top=map((-2,-1,0,1,2,3)) do d
        t=maximum((last(e) for e in keys(kernel.bindings) if first(e)==d);init=0)
        for x in keys((m.surface_loops,m.loops,m.points,m.curves,m.surfaces,m.volumes)[d+3])
            (d,x) in kernel.removed || (t=max(t,x))
        end
        t
    end |> collect
    next(d)=(top[d+3]+=1)
    against=Dict{UInt64,Bool}()            # face => how the first solid of the result uses it
    for id in result, s in (kernel.shapes[id].dimension==3 ? kernel.shapes[id].children : ()),
            (f,r) in kernel.shapes[s].geometry.uses
        get!(against,f,r)
    end
    # a shape, and after it what is below it, each part before the next one
    function bind_all!(top,tag=0)
        todo=UInt64[top]
        while !isempty(todo)
            id=pop!(todo);bound(id) && continue
            d=kernel.shapes[id].dimension
            d==2 && haskey(against,id) && _occ_point_outward!(kernel,id,against[id])
            bind!(d,id==top && tag>0 ? tag : next(d),id)
            d>=2 && foreach(x->bound(x) || bind!(d==3 ? -2 : -1,next(d==3 ? -2 : -1),x),
                kernel.shapes[id].children)
            append!(todo,Iterators.reverse(d==3 ? _occ_explored_faces(kernel,id) :
                d==2 ? _occ_face_edges(kernel,id) : d==1 ? _occ_edge_ends(kernel,id) : ()))
        end
    end
    out=Tuple{Int,Int}[]
    for (d,below) in ((3,(k,id)->k.shapes[id].dimension==3 ? UInt64[id] : UInt64[]),
                      (2,_occ_explored_faces),(1,_occ_explored_edges),(0,_occ_explored_points))
        met=UInt64[x for id in result for x in below(kernel,id)]
        if requested>0
            isempty(met) && continue
            bind_all!(met[1],requested)
            push!(out,kernel.shape_tags[met[1]])
            length(met)>1 && msg_out!==nothing && push!(msg_out,"Cannot bind multiple " *
                "$(("points","curves","surfaces","volumes")[d+1]) to single tag $requested")
            break
        end
        for id in met
            known=bound(id)
            known || bind_all!(id)
            (!known || kernel.shape_tags[id] in kept) && push!(out,kernel.shape_tags[id])
        end
    end
    # shells and wires below a shape that got its operand's tag have none in
    # Gmsh; `synchronize` finds loops by their tags
    for (d,id) in sort!([(d,id) for ((d,_),id) in kernel.bindings if d>=2]), x in kernel.shapes[id].children
        bound(x) || bind!(d==3 ? -2 : -1,next(d==3 ? -2 : -1),x)
    end
    isempty(made.shapes) || (kernel.next_shape=max(kernel.next_shape,
        maximum(keys(made.shapes))+UInt64(1)))
    # the records name curves and points by their tags: those of the old shapes
    # by the tags before the operation, those of the new ones by `made`'s
    renamed(tags,d)=Dict{Int,Int}(t=>last(kernel.shape_tags[id]) for (id,(k,t)) in tags
                                  if k==d && bound(id) && last(kernel.shape_tags[id])!=t)
    olds=(renamed(before,1),renamed(before,0));news=(renamed(made.shape_tags,1),renamed(made.shape_tags,0))
    for (id,shape) in collect(kernel.shapes)
        shape.dimension in (1,2) || continue
        curves,points=id in old ? olds : news
        isempty(curves) && isempty(points) && continue
        _model_occ_rekey_pcurves!(kernel,Dict(id=>shape),curves;tagmap0=points)
    end
    _model_occ_collect_shapes!(kernel)
    lowest=minimum(first,in_dt)
    filter!(e->e[1]>=lowest,out)
    maps=map(eachindex(in_dt)) do i
        isempty(images[i]) ? Tuple{Int,Int}[e for e in (in_dt[i],) if haskey(kernel.bindings,e)] :
            Tuple{Int,Int}[kernel.shape_tags[id] for id in images[i] if bound(id)]
    end
    return out,collect(Vector{Tuple{Int,Int}},maps)
end
