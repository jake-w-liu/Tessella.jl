function _model_occ_dimension(value,caller)
    value=_whole(value)
    value isa Integer && !(value isa Bool) && -2<=value<=3 ||
        throw(ArgumentError("$caller: OCC dimension must be in -2:3"))
    return Int(value)
end

function _model_occ_requested_tag(value,caller)
    value=_whole(value)
    value isa Integer && !(value isa Bool) || throw(ArgumentError(
        "$caller: OCC tag must be an integer"))
    typemin(Int32)<=value<=typemax(Int32) || throw(ArgumentError(
        "$caller: OCC tag exceeds Int32"))
    return Int(value)
end

function _model_occ_next_tag(kernel,dimension,requested,caller)
    requested>=0 && return requested
    maximum=kernel.maxima[dimension+3]
    maximum<typemax(Int32) || throw(ArgumentError(
        "$caller: OCC entity tag allocation exceeds Int32"))
    return maximum+1
end

function _model_occ_reserve_shapes(kernel,count,caller)
    UInt64(count)<=typemax(UInt64)-kernel.next_shape || throw(ArgumentError(
        "$caller: OCC shape identity allocation overflow"))
    return UInt64[kernel.next_shape+UInt64(i) for i in 0:count-1]
end

function _model_occ_bind_shape!(kernel,dimension,tag,id,shape)
    _model_occ_entity_map_bind!(kernel.entity_maps[dimension+3],tag)
    kernel.bindings[dimension,tag]=id
    delete!(kernel.unbound,(dimension,tag))
    kernel.shape_tags[id]=(dimension,tag)
    kernel.maxima[dimension+3]=max(kernel.maxima[dimension+3],tag)
    kernel.changed=true
    if dimension==0 && !isequal(shape.geometry.mesh_size,0.0)
        # the size a vertex is made with goes to its place
        _point_index_add!(kernel.sizes,shape.geometry.point,(id,shape.geometry.mesh_size))
        shape=_ModelOCCShape(0,merge(shape.geometry,(mesh_size=0.0,)),shape.children)
    end
    kernel.shapes[id]=shape
    return nothing
end

# Gmsh 4.15.2 keeps the mesh sizes of OpenCASCADE vertices by place
# (`OCCAttributesRTree`): a vertex that has none of its own takes the first one
# stored where it is, also that of a vertex moved or removed since. So a corner
# keeps its size through a Boolean that makes it anew, and the corner of a box
# takes the size of a point there. Places are the same within 1e-8.
const _OCC_SIZE_REACH=1e-8
# The mesh size of a vertex, or `nothing`.
function _model_occ_vertex_size(kernel,id::UInt64)
    isempty(kernel.sizes.items) && return nothing
    own=Ref{Union{Nothing,Float64}}(nothing);first_here=Ref{Union{Nothing,Float64}}(nothing)
    _point_index_near(kernel.sizes,_model_occ_place(kernel.shapes[id]),_OCC_SIZE_REACH) do _,(vertex,size)
        first_here[]===nothing && (first_here[]=size)
        vertex==id && own[]===nothing && (own[]=size)
    end
    return something(own[],first_here[],Some(nothing))
end

# `OCC_Internals::setMeshSize`: the size replaces every one stored there, and a
# tag that is not bound is ignored.
function _model_occ_set_vertex_size!(kernel,tag::Int,size::Float64)
    id=get(kernel.bindings,(0,tag),nothing)
    id===nothing && return nothing
    p=kernel.shapes[id].geometry.point
    _point_index_delete!(kernel.sizes,p,2*_OCC_SIZE_REACH)
    # 0.0 stands for no size, -0.0 for an explicit zero
    _point_index_add!(kernel.sizes,p,(id,size==0 ? -0.0 : size))
    kernel.changed=true
    return nothing
end

function _model_occ_add_point!(m::GeoModel,x,y,z;tag=-1,mesh_size=0.0)
    caller="OCC.add_point"
    point=(_finite_scalar(x,caller,"x"),_finite_scalar(y,caller,"y"),
           _finite_scalar(z,caller,"z"))
    size=_finite_scalar(mesh_size,caller,"mesh size")
    kernel=m.occ_kernel
    allocated=_model_occ_next_tag(kernel,0,_model_occ_requested_tag(tag,caller),caller)
    haskey(kernel.bindings,(0,allocated)) && throw(ArgumentError(
        "$caller: OCC Point[$allocated] already exists"))
    id=only(_model_occ_reserve_shapes(kernel,1,caller))
    shape=_ModelOCCShape(0,(point=point,mesh_size=size),UInt64[])
    _model_occ_bind_shape!(kernel,0,allocated,id,shape)
    kernel.next_shape=id+UInt64(1)
    return allocated
end

function _model_occ_tensor_surface!(m::GeoModel,points,num_points_u,family;
    tag=-1,degree_u=3,degree_v=3,weights=Float64[],knots_u=Float64[],
    knots_v=Float64[],multiplicities_u=Int[],multiplicities_v=Int[],
    wire_tags=Int[],wire_3d=true)
    caller=family===:bezier ? "OCC.add_bezier_surface" : "OCC.add_bspline_surface"
    kernel=m.occ_kernel
    requested=_model_occ_requested_tag(tag,caller)
    allocated=_model_occ_next_tag(kernel,2,requested,caller)
    haskey(kernel.bindings,(2,allocated)) && throw(ArgumentError(
        "$caller: OCC Surface[$allocated] already exists"))
    # Resolve trim wires BEFORE the scratch build so every validator still
    # precedes publication. `wireTags[1]` is the outer boundary, the rest
    # are holes — same ordering convention as imported bounded faces.
    trim_wids=_trim_wire_ids(kernel,wire_tags,caller)
    control_tags=Int[_model_occ_requested_tag(t,caller) for t in points]
    scratch=GeoModel()
    for t in control_tags
        id=get(kernel.bindings,(0,t),nothing)
        id===nothing && throw(ArgumentError("$caller: unknown OCC Point[$t]"))
        # Read the shape's copied pole, never the public GModel Point value.
        scratch.points[t]=kernel.shapes[id].geometry.point
    end
    scratch.next_tag[1]=kernel.maxima[3]
    scratch.next_tag[2]=kernel.maxima[4]
    scratch.next_tag[3]=kernel.maxima[5]
    # The existing pure constructor validates knots/weights/control shape and
    # builds exact copied geometry in a small detached model. Zero is a literal
    # OCC tag; its scratch carrier can use one without changing the shape tag.
    build_tag=allocated==0 ? 1 : allocated
    surface=_model_tensor_surface!(scratch,control_tags,num_points_u,family,
        build_tag,degree_u,degree_v,weights,knots_u,knots_v,multiplicities_u,
        multiplicities_v,Int[],wire_3d,caller)
    geometry=scratch.surface_geometry[surface]
    if !isempty(trim_wids)
        g=Base.structdiff(geometry,(boundary_curves=nothing,))
        base=(kind=scratch.surface_types[surface],geometry=g)
        return _trim_on_surface!(m,allocated,trim_wids,base,wire_3d,caller)
    end
    curve_tags=geometry.boundary_curves
    boundary_tags=Int[]
    for c in curve_tags,p in scratch.curves[c]
        p in boundary_tags || push!(boundary_tags,p)
    end
    # Preserve the constructor's explicit corner birth order, not coordinate
    # sorting or equality. The two equal-valued corner poles remain distinct.
    corners=length(boundary_tags);edges=length(curve_tags)
    wire_tag=_model_occ_next_tag(kernel,-1,-1,caller)
    ids=_model_occ_reserve_shapes(kernel,corners+edges+2,caller)
    wire_id,face_id=ids[end-1],ids[end]
    point_ids=Dict(boundary_tags[i]=>ids[i] for i in 1:corners)
    pending=Tuple{Int,Int,UInt64,_ModelOCCShape}[]
    for (i,t) in enumerate(boundary_tags)
        push!(pending,(0,t,ids[i],_ModelOCCShape(0,
            (point=scratch.points[t],mesh_size=0.0),UInt64[])))
    end
    for (i,t) in enumerate(curve_tags)
        a,b=scratch.curves[t]
        push!(pending,(1,t,ids[corners+i],_ModelOCCShape(1,
            (kind=scratch.curve_types[t],geometry=scratch.curve_geometry[t]),
            UInt64[point_ids[a],point_ids[b]])))
    end
    signed=scratch.loops[only(scratch.surfaces[surface])]
    uses=Tuple{UInt64,Bool}[(ids[corners+findfirst(==(abs(t)),curve_tags)],t<0) for t in signed]
    wire=_ModelOCCShape(-1,(uses=uses,),UInt64[first(use) for use in uses])
    face=_ModelOCCShape(2,(kind=scratch.surface_types[surface],geometry=geometry),UInt64[wire_id])
    push!(pending,(-1,wire_tag,wire_id,wire),(2,allocated,face_id,face))
    # Every validator and birth allocation precedes this publication loop.
    for (dimension,t,id,shape) in pending
        _model_occ_bind_shape!(kernel,dimension,t,id,shape)
    end
    kernel.next_shape=ids[end]+UInt64(1)
    return allocated
end

_model_occ_add_bezier_surface!(m,points,nu;kwargs...)=
    _model_occ_tensor_surface!(m,points,nu,:bezier;kwargs...)
_model_occ_add_bspline_surface!(m,points,nu;kwargs...)=
    _model_occ_tensor_surface!(m,points,nu,:bspline;kwargs...)

function _model_occ_entities(m::GeoModel,dimension=-1)
    d=_query_dimension(dimension,"OCC.get_entities")
    result=Tuple{Int,Int}[]
    for dim in 0:3
        (d<0 || dim==d) || continue
        append!(result,_model_occ_entity_map_entities(m.occ_kernel.entity_maps[dim+3],dim))
    end
    return result
end

function _model_occ_max_tag(m::GeoModel,dimension)
    d=_model_occ_dimension(dimension,"OCC.get_max_tag")
    return m.occ_kernel.maxima[d+3]
end

function _model_occ_set_max_tag!(m::GeoModel,dimension,tag)
    d=_model_occ_dimension(dimension,"OCC.set_max_tag")
    t=_model_occ_requested_tag(tag,"OCC.set_max_tag")
    m.occ_kernel.maxima[d+3]=max(m.occ_kernel.maxima[d+3],t)
    return nothing
end

function _model_occ_shape_tag(kernel,id,caller)
    entry=get(kernel.shape_tags,id,nothing)
    entry===nothing && throw(ArgumentError("$caller: referenced OCC shape is unbound"))
    return last(entry)
end

function _model_occ_synchronize!(m::GeoModel)
    caller="OCC.synchronize"
    kernel=m.occ_kernel
    # Parts whose tags went with a moved neighbour stay in the model under those, as in Gmsh.
    # Where other shapes have the tags now, what has such parts is made again.
    # (A free point has no such say: there the model's point stays.)
    function taken((id,t))
        (haskey(kernel.shape_tags,id) || !haskey(kernel.shapes,id)) && return false
        d=kernel.shapes[id].dimension;other=get(kernel.bindings,(d,t),nothing)
        return other!==nothing && (d>0 || !isempty(_model_occ_users(kernel.shapes,other)))
    end
    kernel.parts_left && any(taken,kernel.former_tags) && _model_occ_bind_parts!(m,kernel,caller;renew=true)
    removed=sort!([(d,t) for (d,t) in kernel.removed if d>=0];by=e->(-e[1],e[2]))
    # A changed entity is made again under its tag, which keeps its name.
    names=copy(m.entity_names)
    boxes=[t=>m.box_extents[t] for (d,t) in removed if d==3 && haskey(m.box_extents,t)]
    isempty(removed) || remove_entities!(m,removed,false)
    m.entity_names=names
    empty!(kernel.removed)
    kernel.parts_left && _model_occ_bind_parts!(m,kernel,caller)
    # OCC shells are dim -2 in the shape namespace; each becomes a GModel
    # surface loop (signed member faces) consumed by the solid arm. The
    # kernel-side map keeps the binding stable across repeated syncs. A
    # shell unbound since the last import leaves with its GModel loop —
    # unless a surviving kernel shell still claims that loop tag: solid
    # rebinds (fillet, chamfer, defeature) orphan the old shell id while
    # the replacement claims the same tag until the shape GC sweeps it.
    shell_loops=kernel.shell_loops
    for (id,loop) in collect(shell_loops)
        haskey(kernel.shapes,id) && haskey(m.surface_loops,loop) &&
            all(fid->haskey(kernel.shape_tags,fid),kernel.shapes[id].children) && continue
        delete!(shell_loops,id)
        loop in values(shell_loops) || delete!(m.surface_loops,loop)
    end
    # OCC synchronizes the bound shape graph, independently of the current
    # public entity values. Existing public tags are reused without overwrite.
    # A call adds a few entities to what may be thousands: one pass finds what the
    # model does not have yet, and only that is put in order.
    points,curves,surfaces,shells,solids=ntuple(_->Tuple{Int,UInt64}[],5)
    gone=Set{Int}(t for (d,t) in removed if d==0)
    # Include public edits even for built-in boxes with no OCC bindings.
    moved=kernel.moved_points
    for ((dimension,tag),id) in kernel.bindings
        if dimension==0
            if haskey(m.points,tag)
                # A public `set_coordinates` move owns the public value — the
                # kernel record is only authoritative while the public copy
                # still equals the last value this kernel imported, i.e. the
                # divergence came from a kernel-side op such as an OCC
                # transform rewriting `g.point` in place. A record the kernel
                # never imported (a `.geo`/`gmshVertex` Point sharing the tag)
                # keeps the public API's priority, the way upstream's vertex
                # map outranks a colliding OCC vertex. Mirrors upstream
                # `model.setCoordinates` durability across `occ.synchronize`.
                last=get(kernel.mirrored_points,tag,nothing)
                if last!==nothing && m.points[tag]==last
                    place=_model_occ_place(kernel.shapes[id])
                    if last!=place
                        m.points[tag]=kernel.mirrored_points[tag]=place
                        push!(moved,tag)
                    end
                end
            elseif !haskey(m.discrete,(0,tag))
                push!(points,(tag,id))
                continue
            end
            size=_model_occ_vertex_size(kernel,id)
            size===nothing || (m.point_size[tag]=size)
        elseif dimension==1
            haskey(m.curves,tag) || haskey(m.discrete,(1,tag)) || push!(curves,(tag,id))
        elseif dimension==2
            haskey(m.surfaces,tag) || haskey(m.discrete,(2,tag)) || push!(surfaces,(tag,id))
        elseif dimension==3
            haskey(m.volumes,tag) || haskey(m.discrete,(3,tag)) || push!(solids,(tag,id))
        elseif dimension==-2
            haskey(shell_loops,id) || push!(shells,(tag,id))
        end
    end
    foreach(sort!,(points,curves,surfaces,shells,solids))
    imported=!all(isempty,(points,curves,surfaces,solids))
    for (tag,id) in points
        place=_model_occ_place(kernel.shapes[id])
        m.points[tag]=kernel.mirrored_points[tag]=place
        m.point_size[tag]=something(_model_occ_vertex_size(kernel,id),0.0)
        m.next_tag[1]=max(m.next_tag[1],tag)
        tag in gone && push!(moved,tag)
    end
    for (tag,id) in curves
        shape=kernel.shapes[id]
        a,b=shape.children
        m.curves[tag]=(_model_occ_shape_tag(kernel,a,caller),
                       _model_occ_shape_tag(kernel,b,caller))
        m.curve_types[tag]=shape.geometry.kind
        m.curve_geometry[tag]=shape.geometry.geometry
        m.next_tag[2]=max(m.next_tag[2],tag)
    end
    for (tag,id) in surfaces
        shape=kernel.shapes[id]
        loops=Int[]
        backwards=_model_occ_reversed_holes(kernel,shape)
        for (index,wire_id) in enumerate(shape.children)
            wire=kernel.shapes[wire_id]
            signed=Int[(reverse ? -1 : 1)*_model_occ_shape_tag(kernel,edge,caller)
                       for (edge,reverse) in wire.geometry.uses]
            backwards[index] && (signed=[-s for s in Iterators.reverse(signed)])
            ordered=try
                _sort_curve_loop(m,signed,caller)
            catch error
                error isa ArgumentError || rethrow()
                # OCCFace::_setup attempts to recompute the live GEdgeLoop,
                # then reports this failure after lower entities were imported.
                throw(ArgumentError("$caller: Could not fix wire in surface $tag"))
            end
            loop=_alloc_curve_loop_tag(m,0,caller)
            # The allocator skips the loops of derived (`Extrude`,
            # `Duplicata`) built-in surfaces; overwriting one would
            # hand that surface this wire's curves.
            while haskey(m.loops,loop)
                loop+=1
            end
            # This loop is the typed GModel carrier of an explicit OCC wire
            # shape. Its internal slot is not the OCC wire namespace tag.
            m.loops[loop]=ordered
            push!(loops,loop)
        end
        union!(kernel.face_loops,loops)
        m.surfaces[tag]=loops
        m.surface_types[tag]=shape.geometry.kind
        m.surface_geometry[tag]=shape.geometry.geometry
        m.next_tag[3]=max(m.next_tag[3],tag)
        # internal vertices of a Boolean result face (a point contact
        # with another shape) are embedded points of the surface
        # (and internal edges: a sheet's cut line inside the face)
        for vertex in get(shape.geometry,:internal,())
            entry=get(kernel.shape_tags,vertex,nothing)
            entry===nothing && continue
            (entry[1]==0 ? haskey(m.points,entry[2]) :
             entry[1]==1 && haskey(m.curves,entry[2])) || continue
            inner=get!(Vector{NTuple{2,Int}},m.embeds,(2,tag))
            (entry[1],entry[2]) in inner || push!(inner,(entry[1],entry[2]))
        end
    end
    for (_,id) in shells
        shape=kernel.shapes[id]
        # A shell can outlive its solid and one of its public faces. Keep
        # the OCC shape available to add_volume, but publish no broken loop.
        all(fid->haskey(kernel.shape_tags,fid),shape.children) || continue
        signed=Int[(reverse ? -1 : 1)*_model_occ_shape_tag(kernel,fid,caller)
                   for (fid,reverse) in shape.geometry.uses]
        loop=_alloc_surface_loop_tag(m,0,caller)
        m.surface_loops[loop]=signed
        shell_loops[id]=loop
        imported=true
    end
    for (tag,id) in solids
        shape=kernel.shapes[id]
        m.volumes[tag]=Int[shell_loops[sid] for sid in shape.children]
        # internal faces of a Boolean result solid (TopAbs_INTERNAL)
        # are embedded surfaces of the volume, as Gmsh's synchronize
        # embeds them
        # (and internal edges and vertices: a curve or point fragmented
        # with the solid)
        # (and the ends of those edges: the explorer meets them as internal)
        inside=get(shape.geometry,:internal,())
        ends=UInt64[x for e in inside if kernel.shapes[e].dimension==1
                      for x in kernel.shapes[e].children]
        for id in Iterators.flatten((ends,inside))
            entry=get(kernel.shape_tags,id,nothing)
            entry===nothing && continue
            (entry[1]==2 ? haskey(m.surfaces,entry[2]) :
             entry[1]==1 ? haskey(m.curves,entry[2]) :
             entry[1]==0 && haskey(m.points,entry[2])) || continue
            inner=get!(Vector{NTuple{2,Int}},m.embeds,(3,tag))
            (entry[1],entry[2]) in inner || push!(inner,(entry[1],entry[2]))
        end
        # A primitive solid carries its compact analytic encoding, like
        # the geo-pipeline `add_*!` producers.
        primitive=get(shape.geometry,:primitive,nothing)
        if primitive!==nothing
            primitive.occ===:cylinder &&
                (m.cylinders[tag]=primitive.record)
            primitive.occ===:sphere &&
                (m.spheres[tag]=primitive.record)
            primitive.occ===:cone &&
                (m.cones[tag]=primitive.record)
        end
        # GEO-bound encodings rebound through a transform restore the
        # same stores `add_*!`/native Booleans maintain.
        geo_enc=get(shape.geometry,:geo_encodings,nothing)
        if geo_enc!==nothing
            haskey(geo_enc,:cylinder) && (m.cylinders[tag]=geo_enc.cylinder)
            haskey(geo_enc,:sphere) && (m.spheres[tag]=geo_enc.sphere)
            haskey(geo_enc,:cone) && (m.cones[tag]=geo_enc.cone)
            haskey(geo_enc,:booleans) && (m.booleans[tag]=geo_enc.booleans)
            if haskey(geo_enc,:box)
                owned=sort!(collect(_model_volume_owned_points(m,tag)))
                new=_volume_box_extents(m,owned)
                new===nothing || (m.box_extents[tag]=new)
            end
        end
        m.next_tag[4]=max(m.next_tag[4],tag)
    end
    # `box_extents` tracks materialized shells, not kernel bindings — a
    # rebound or sub-entity move that leaves the corners off the per-axis
    # extrema drops the encoding (`transform_entities!` contract). A box that
    # was only made again is one still.
    foreach(entry->haskey(m.volumes,first(entry)) && get!(m.box_extents,entry...),boxes)
    filter!(entry->!isempty(get(m.volumes,first(entry),())),m.box_extents)
    again=Set{Int}(first.(solids))
    isempty(moved) || foreach(tag->_model_volume_has_point(m,tag,moved) && push!(again,tag),
                              keys(m.box_extents))
    for tag in again
        haskey(m.box_extents,tag) || continue
        owned=sort!(collect(_model_volume_owned_points(m,tag)))
        new=_volume_box_extents(m,owned)
        new===nothing ? delete!(m.box_extents,tag) : (m.box_extents[tag]=new)
    end
    empty!(moved)
    kernel.changed=false
    _model_occ_apply_labels!(m)
    return imported || !isempty(removed)
end

# Kernel edits that validate while they rebuild (fillet, chamfer, defeature,
# thick solid, pipe) bind new shapes and release old ones before a late check
# can still refuse the call. Upstream checks before it touches
# OCC_Internals, so a refused call must leave the kernel, and the model
# tables such edits invalidate, as they were. Shapes are immutable and these
# edits replace them rather than mutate them, so copying the containers is a
# complete snapshot (a deepcopy of a 400-box kernel costs 44 ms, this ~1 ms).
const _MODEL_OCC_TXN_TABLES=(:volumes,:cylinders,:spheres,:cones,:box_extents,
    :booleans,:curves,:curve_types,
    :curve_geometry,:curve_params,:surfaces,:surface_types,:surface_geometry)

_model_occ_kernel_copy(kernel)=_ModelNativeOCCKernel(copy(kernel.bindings),
    copy(kernel.shape_tags),copy(kernel.shapes),
    map(e->_ModelOCCEntityMap(copy(e.heads),copy(e.links)),kernel.entity_maps),
    copy(kernel.maxima),kernel.next_shape,copy(kernel.removed),
    kernel.changed,copy(kernel.shell_loops),copy(kernel.mirrored_points),copy(kernel.moved_points),
    copy(kernel.former_tags),copy(kernel.explorer),copy(kernel.face_loops),copy(kernel.unbound),
    copy(kernel.sizes),kernel.fast_unbind,kernel.parts_left,copy(kernel.labels))

function _model_occ_transaction(f,m::GeoModel)
    kernel=m.occ_kernel
    saved=_model_occ_kernel_copy(kernel)
    tables=map(name->copy(getfield(m,name)),_MODEL_OCC_TXN_TABLES)
    try
        return f()
    catch
        for name in fieldnames(_ModelNativeOCCKernel)
            setfield!(kernel,name,getfield(saved,name))
        end
        m.occ_kernel=kernel
        for (name,table) in zip(_MODEL_OCC_TXN_TABLES,tables)
            live=getfield(m,name)
            empty!(live);merge!(live,table)
        end
        rethrow()
    end
end

# The number of a wire; one that only its face knew (`held`) gets the next.
function _occ_wire_number!(kernel,wire,caller)
    haskey(kernel.shape_tags,wire) || _model_occ_bind_shape!(kernel,-1,
        _model_occ_next_tag(kernel,-1,-1,caller),wire,kernel.shapes[wire])
    return _model_occ_shape_tag(kernel,wire,caller)
end

# `make()`, which makes faces of wires, once every curve and point of the wires has a
# number again: one that was moved or removed after the wire was made is still a part of
# it, and Gmsh numbers it when it binds the face. Nothing stays if `make` throws.
function _model_occ_with_wires(make,m::GeoModel,wire_tags)
    kernel=m.occ_kernel
    loose=UInt64[]
    for t in wire_tags
        wire=t isa Integer ? get(kernel.bindings,(-1,abs(Int(t))),nothing) : nothing
        wire===nothing && continue
        for (edge,_) in kernel.shapes[wire].geometry.uses, id in (edge,kernel.shapes[edge].children...)
            haskey(kernel.shape_tags,id) || id in loose || push!(loose,id)
        end
    end
    isempty(loose) && return make()
    return _model_occ_transaction(m) do
        for id in loose
            shape=kernel.shapes[id];d=shape.dimension
            _model_occ_bind_shape!(kernel,d,_model_occ_next_tag(kernel,d,-1,"OCC"),id,shape)
        end
        make()
    end
end

function _model_occ_contains_shape(kernel,parent,id)
    for part in _model_occ_parts(kernel.shapes[parent])
        part==id && return true
        _model_occ_contains_shape(kernel,part,id) && return true
    end
    return false
end

# Whether a bound shape holds shape `id`: an edge its vertices, a face its edges
# and wires, a solid its faces and shells. `bindings` is the table to go by. A
# detached shell or wire protects nothing.
function _model_occ_shape_is_owned(kernel,id,bindings=kernel.bindings)
    dimension=kernel.shapes[id].dimension
    owner_dimension=dimension==0 ? 1 : dimension in (-1,1) ? 2 : 3
    return _model_occ_used_by_bound(kernel,id,owner_dimension,bindings)
end

# A shape whose tag another shape has taken keeps its entry in `shape_tags`.
_model_occ_is_bound(kernel,id,bindings=kernel.bindings)=
    get(bindings,get(kernel.shape_tags,id,(-3,0)),UInt64(0))==id

# Whether a bound entity of this dimension has the shape under it.
function _model_occ_used_by_bound(kernel,id,dimension,bindings)
    for user in _model_occ_users(kernel.shapes,id)
        entry=get(kernel.shape_tags,user,(-3,0))
        entry[1]==dimension && _model_occ_is_bound(kernel,user,bindings) && return true
        _model_occ_used_by_bound(kernel,user,dimension,bindings) && return true
    end
    return false
end

# The highest tag of a dimension: of the bound shapes, and of those that a script
# has drawn and the kernel does not hold yet.
function _model_occ_highest_tag(kernel,dimension)
    top=0
    for entities in (keys(kernel.bindings),kernel.unbound),(d,tag) in entities
        d==dimension && (top=max(top,tag))
    end
    return top
end

# `freed` gets the shapes that lose their tag. The entries in `preserve` stay, and
# so does what lies below them.
function _model_occ_unbind!(kernel,id,recursive,freed=UInt64[];preserve=())
    dimensions=Set{Int}()
    _model_occ_unbind_tree!(kernel,id,recursive,dimensions,freed,preserve)
    _model_occ_drop_maxima!(kernel,dimensions)
    return nothing
end

function _model_occ_drop_maxima!(kernel,dimensions)
    # A tag that is still bound and that no bound tag exceeds is the maximum.
    left=Int[dimension for dimension in dimensions if !(isempty(kernel.unbound) &&
        haskey(kernel.bindings,(dimension,kernel.maxima[dimension+3])))]
    isempty(left) && return nothing
    top=zeros(Int,6)
    for entities in (keys(kernel.bindings),kernel.unbound),(d,tag) in entities
        top[d+3]=max(top[d+3],tag)
    end
    foreach(dimension->kernel.maxima[dimension+3]=top[dimension+3],left)
    return nothing
end

# `OCC_Internals::_unbindWithoutChecks`: the shape and all its parts lose their
# tags, even if another bound shape uses them.
function _model_occ_unbind_all!(kernel,id,freed)
    dimensions=Set{Int}()
    for part in _model_occ_closure(kernel,UInt64[id])
        entry=get(kernel.shape_tags,part,nothing)
        entry===nothing && continue
        dimension,tag=entry
        push!(freed,part,get(kernel.bindings,entry,part))
        _model_occ_entity_map_unbind!(kernel.entity_maps[dimension+3],tag)
        delete!(kernel.bindings,entry);delete!(kernel.shape_tags,part)
        dimension==0 && delete!(kernel.mirrored_points,tag)
        dimension in (0,1,2) && (kernel.former_tags[part]=tag)
        push!(kernel.removed,entry);push!(dimensions,dimension)
    end
    _model_occ_drop_maxima!(kernel,dimensions)
    kernel.changed=true
    return nothing
end

# An operation on these shapes needs the tags of all their parts now.
function _model_occ_need_parts!(m::GeoModel,kernel,ids,caller)
    kernel.parts_left && any(id->kernel.shapes[id].dimension>=0 && !_model_occ_is_bound(kernel,id),ids) &&
        _model_occ_bind_parts!(m,kernel,caller)
    return nothing
end

# Run a query with tags for all parts and leave the kernel as it was.
function _model_occ_with_parts(query,m::GeoModel)
    kernel=m.occ_kernel;saved=_model_occ_kernel_copy(kernel)
    try
        _model_occ_bind_parts!(m,kernel,"OCC")
        return query()
    finally
        for name in fieldnames(_ModelNativeOCCKernel)
            setfield!(kernel,name,getfield(saved,name))
        end
    end
end

# The parts of bound shapes that have no tag, because a transformation took it,
# get the next free ones. Gmsh meets them on its way through all bound points,
# curves, surfaces and volumes (`_addShapeToMaps`). With `renew` the model gets
# what has such parts anew, as if it had not been synchronized before.
function _model_occ_bind_parts!(m::GeoModel,kernel,caller;renew::Bool=false)
    kernel.parts_left=false
    found=[UInt64[] for _ in 0:3];seen=Set{UInt64}()
    for dimension in 0:3,(_,tag) in _model_occ_entity_map_entities(kernel.entity_maps[dimension+3],dimension)
        rank=_model_occ_walk_rank(kernel,kernel.bindings[(dimension,tag)])
        for id in sort!(collect(keys(rank));by=id->rank[id])
            id in seen && continue
            push!(seen,id)
            part=kernel.shapes[id].dimension
            part>=0 && !_model_occ_is_bound(kernel,id) && push!(found[part+1],id)
        end
    end
    for (dimension,store) in zip(0:3,(m.points,m.curves,m.surfaces,m.volumes))
        isempty(found[dimension+1]) && continue
        tag=max(kernel.maxima[dimension+3],
            maximum((t for t in keys(store) if !((dimension,t) in kernel.removed));init=0),
            maximum((t for (d,t) in keys(m.discrete) if d==dimension);init=0))
        for id in found[dimension+1]
            tag<typemax(Int32) || throw(ArgumentError("$caller: OCC entity tag allocation exceeds Int32"))
            _model_occ_bind_shape!(kernel,dimension,tag+=1,id,kernel.shapes[id])
        end
    end
    if renew
        tagged=Set{UInt64}(Iterators.flatten(found))
        for ((dimension,tag),id) in kernel.bindings
            dimension>0 && any(in(tagged),_model_occ_closure(kernel,UInt64[id])) &&
                push!(kernel.removed,(dimension,tag))
        end
    end
    # A face keeps its curves in the plane under the tags of its edges and vertices.
    for ((dimension,tag),face) in collect(kernel.bindings)
        dimension==2 || continue
        edges=Dict{Int,Int}();points=Dict{Int,Int}();affected=Dict(face=>kernel.shapes[face])
        for id in _model_occ_closure(kernel,UInt64[face])
            shape=kernel.shapes[id]
            shape.dimension==1 && (affected[id]=shape)
            former=shape.dimension in (0,1) ? get(kernel.former_tags,id,nothing) : nothing
            former===nothing || ((shape.dimension==0 ? points : edges)[former]=_model_occ_shape_tag(kernel,id,caller))
        end
        isempty(edges) && isempty(points) && continue
        _model_occ_rekey_pcurves!(kernel,affected,edges;tagmap0=points)
    end
    filter!(pair->!haskey(kernel.shape_tags,first(pair)),kernel.former_tags)
    return nothing
end

function _model_occ_unbind_tree!(kernel,id,recursive,dimensions,freed,preserve)
    entry=get(kernel.shape_tags,id,nothing)
    (entry===nothing || entry in preserve) && return nothing
    _model_occ_shape_is_owned(kernel,id) && return nothing
    dimension,tag=entry
    _model_occ_entity_map_unbind!(kernel.entity_maps[first(entry)+3],last(entry))
    # The tag may have gone to a moved copy, which then loses it here as in Gmsh.
    push!(freed,id,get(kernel.bindings,entry,id))
    delete!(kernel.bindings,entry);delete!(kernel.shape_tags,id)
    first(entry)==0 && delete!(kernel.mirrored_points,last(entry))
    dimension in (0,1) && (kernel.former_tags[id]=tag)
    push!(kernel.removed,entry);push!(dimensions,dimension)
    kernel.changed=true
    if recursive
        for part in _model_occ_tagged_parts(kernel.shapes,kernel.shapes[id])
            _model_occ_unbind_tree!(kernel,part,true,dimensions,freed,preserve)
        end
    end
    return nothing
end

function _model_occ_remove!(m::GeoModel,dim_tags,recursive=false)
    recursive=_flag(recursive,"OCC.remove","recursive")
    entities=_model_removal_dim_tags(dim_tags,"OCC.remove")
    kernel=m.occ_kernel
    for (dimension,tag) in entities
        haskey(kernel.bindings,(dimension,tag)) || throw(ArgumentError(
            "OCC.remove: unknown OCC entity ($dimension,$tag)"))
    end
    freed=UInt64[]
    for entry in entities
        id=get(kernel.bindings,entry,nothing)
        id===nothing || _model_occ_unbind!(kernel,id,recursive,freed)
    end
    _model_occ_release_shapes!(kernel,freed)
    return nothing
end

# Forget those of the shapes `ids` that are not bound and that nothing uses,
# and then what only they used.
function _model_occ_release_shapes!(kernel,ids)
    stack=collect(UInt64,ids)
    while !isempty(stack)
        id=pop!(stack)
        shape=get(kernel.shapes,id,nothing)
        (shape===nothing || _model_occ_is_bound(kernel,id) ||
            !isempty(_model_occ_users(kernel.shapes,id))) && continue
        delete!(kernel.shapes,id);delete!(kernel.explorer,id);delete!(kernel.former_tags,id)
        append!(stack,_model_occ_parts(shape))
    end
    return nothing
end

function _model_occ_collect_shapes!(kernel)
    reachable=Set{UInt64}()
    stack=collect(values(kernel.bindings))
    while !isempty(stack)
        id=pop!(stack)
        id in reachable && continue
        push!(reachable,id)
        append!(stack,_model_occ_parts(kernel.shapes[id]))
    end
    filter!(pair->first(pair) in reachable,kernel.shapes)
    filter!(pair->first(pair) in reachable,kernel.explorer)
    filter!(pair->first(pair) in reachable,kernel.former_tags)
    return nothing
end
function _model_occ_geometry_equal(a,b)
    a===b && return true
    typeof(a)===typeof(b) || return false
    if a isa NamedTuple || a isa _ModelNURBSSurface || a isa NURBS.NURBSSurface ||
       a isa _ModelOCCNURBSCurve || a isa _ModelOCCReparamCurve ||
       a isa _ModelOCCConicReparam || a isa NURBS.NURBSCurve
        return all(name->_model_occ_geometry_equal(getfield(a,name),getfield(b,name)),
                   fieldnames(typeof(a)))
    elseif a isa Tuple
        length(a)==length(b) || return false
        return all(_model_occ_geometry_equal(x,y) for (x,y) in zip(a,b))
    elseif a isa AbstractArray
        size(a)==size(b) || return false
        return all(_model_occ_geometry_equal(x,y) for (x,y) in zip(a,b))
    elseif a isa AbstractDict
        keys(a)==keys(b) || return false
        return all(_model_occ_geometry_equal(value,b[key]) for (key,value) in a)
    end
    return a==b
end
