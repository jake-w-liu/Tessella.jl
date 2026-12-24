function _model_occ_dimension(value,caller)
    value isa Integer && !(value isa Bool) && -2<=value<=3 ||
        throw(ArgumentError("$caller: OCC dimension must be in -2:3"))
    return Int(value)
end

function _model_occ_requested_tag(value,caller)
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

# A part that waits for its tag has a provisional one, this number plus that of
# the shape, which counts for no maximum and no order.
const _MODEL_OCC_PROVISIONAL=1<<40
_model_occ_provisional(tag)=tag>_MODEL_OCC_PROVISIONAL

function _model_occ_bind_shape!(kernel,dimension,tag,id,shape)
    kernel.bindings[dimension,tag]=id
    delete!(kernel.unbound,(dimension,tag))
    kernel.shape_tags[id]=(dimension,tag)
    kernel.shapes[id]=shape
    kernel.changed=true
    _model_occ_provisional(tag) && return nothing
    _model_occ_entity_map_bind!(kernel.entity_maps[dimension+3],tag)
    kernel.maxima[dimension+3]=max(kernel.maxima[dimension+3],tag)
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
    length(boundary_tags)==4 || throw(ArgumentError(
        "$caller: tensor Surface must produce four separate boundary vertices"))
    wire_tag=_model_occ_next_tag(kernel,-1,-1,caller)
    ids=_model_occ_reserve_shapes(kernel,10,caller)
    point_ids=Dict(boundary_tags[i]=>ids[i] for i in 1:4)
    pending=Tuple{Int,Int,UInt64,_ModelOCCShape}[]
    for (i,t) in enumerate(boundary_tags)
        push!(pending,(0,t,ids[i],_ModelOCCShape(0,
            (point=scratch.points[t],mesh_size=0.0),UInt64[])))
    end
    for (i,t) in enumerate(curve_tags)
        a,b=scratch.curves[t]
        push!(pending,(1,t,ids[4+i],_ModelOCCShape(1,
            (kind=scratch.curve_types[t],geometry=scratch.curve_geometry[t]),
            UInt64[point_ids[a],point_ids[b]])))
    end
    signed=scratch.loops[only(scratch.surfaces[surface])]
    uses=Tuple{UInt64,Bool}[(ids[4+findfirst(==(abs(t)),curve_tags)],t<0) for t in signed]
    wire=_ModelOCCShape(-1,(uses=uses,),UInt64[first(use) for use in uses])
    face=_ModelOCCShape(2,(kind=scratch.surface_types[surface],geometry=geometry),UInt64[ids[9]])
    push!(pending,(-1,wire_tag,ids[9],wire),(2,allocated,ids[10],face))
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

# Whether the last synchronization has seen a shape.
_model_occ_settled(kernel,id)=id<kernel.settled || id in kernel.settled_ids

_model_occ_note_tag!(m::GeoModel,dimension,tag)=_model_occ_provisional(tag) ||
    (m.next_tag[dimension+1]=max(m.next_tag[dimension+1],tag))

# All shapes in the order in which Gmsh's synchronization meets them: under the
# curves, then the surfaces, then the volumes, each in the order of its map.
function _model_occ_synchronize_order(kernel)
    order=UInt64[];seen=Set{UInt64}()
    function walk(id)
        id in seen && return
        push!(seen,id);push!(order,id)
        dimension=kernel.shapes[id].dimension
        foreach(walk,dimension==2 ? _occ_xp_edges(kernel,id) :
                     dimension==1 ? _occ_xp_vertices(kernel,id) : kernel.shapes[id].children)
    end
    for dimension in 1:3
        for entity in _model_occ_entity_map_entities(kernel.entity_maps[dimension+3],dimension)
            walk(kernel.bindings[entity])
        end
    end
    return order
end

# Bind a shape that has a provisional tag at a true one; `renamed` collects such
# changes for the records.
function _model_occ_bind_provisional!(kernel,id,tag,renamed,caller)
    tag<=typemax(Int32) || throw(ArgumentError(
        "$caller: OCC entity tag allocation exceeds Int32"))
    dimension,provisional=kernel.shape_tags[id]
    delete!(kernel.bindings,(dimension,provisional))
    _model_occ_bind_shape!(kernel,dimension,tag,id,kernel.shapes[id])
    renamed[id]=provisional=>tag
    return tag
end

# The tag of a member of a shape. As in Gmsh, asking for it gives a part that a
# moved shape left behind the next free one.
function _model_occ_member_tag!(kernel,id,caller)
    dimension,tag=get(kernel.shape_tags,id) do
        throw(ErrorException("$caller: a member shape has no tag"))
    end
    _model_occ_provisional(tag) || return tag
    renamed=Dict{UInt64,Pair{Int,Int}}()
    tag=_model_occ_bind_provisional!(kernel,id,kernel.maxima[dimension+3]+1,renamed,caller)
    _model_occ_rekey_owners!(kernel,renamed)
    return tag
end

# Give the parts that moved shapes left behind their tags, in the order in which
# Gmsh's synchronization meets the shapes, and rename them in the model. `early`,
# before Gmsh synchronizes a script, they stay provisional; but a part that a
# former synchronization has seen can have constraints, which need a true tag.
function _model_occ_bind_loose!(m::GeoModel,order,early::Bool,caller)
    kernel=m.occ_kernel
    top=kernel.maxima[3:6]
    for (dimension,tag) in Iterators.flatten((keys(m.discrete),
            ((d,tag) for d in 0:3 for tag in keys(_model_entity_dictionary(m,d)))))
        _model_occ_provisional(tag) || (top[dimension+1]=max(top[dimension+1],tag))
    end
    renamed=Dict{UInt64,Pair{Int,Int}}()
    for id in order
        dimension=kernel.shapes[id].dimension
        if id in kernel.kept
            # Gmsh has the part twice, the second time at the next free tag
            early && continue
            tag=top[dimension+1]+=1
            kernel.maxima[dimension+3]=tag;_model_occ_note_tag!(m,dimension,tag)
        elseif haskey(kernel.loose,id)
            tag=last(kernel.shape_tags[id])
            _model_occ_provisional(tag) && (!early || _model_occ_settled(kernel,id)) &&
                (tag=_model_occ_bind_provisional!(kernel,id,top[dimension+1]+=1,renamed,caller))
            former=last(kernel.loose[id])
            if former!=tag && haskey(_model_entity_dictionary(m,dimension),former)
                _model_move_tag!(m,dimension,former,tag,caller)
                dimension==0 && (kernel.mirrored_points[tag]=kernel.shapes[id].geometry.point)
            end
            _model_occ_provisional(tag) ? (kernel.loose[id]=(dimension,tag)) : delete!(kernel.loose,id)
        end
    end
    early || empty!(kernel.kept)
    _model_occ_rekey_owners!(kernel,renamed)
    return nothing
end

# Forget the parts left behind by moved shapes that nothing in `used` holds.
function _model_occ_drop_loose!(kernel,used)
    for (id,(dimension,former)) in collect(kernel.loose)
        id in used && continue
        delete!(kernel.loose,id)
        # one that a query has given a tag is an entity of its own
        entry=get(kernel.shape_tags,id,nothing)
        entry===nothing || _model_occ_provisional(last(entry)) || continue
        if entry!==nothing
            delete!(kernel.bindings,entry);delete!(kernel.shape_tags,id)
            dimension in (0,1) && (kernel.former_tags[id]=last(entry))
        end
        push!(kernel.removed,(dimension,former))
    end
    intersect!(kernel.kept,used)
    return nothing
end

# Publish the kernel's shapes in the model. The statements of a script do it
# `early`, before Gmsh synchronizes.
function _model_occ_synchronize!(m::GeoModel;early::Bool=false)
    caller="OCC.synchronize"
    kernel=m.occ_kernel
    left=!isempty(kernel.loose) || !early && !isempty(kernel.kept)
    # what only a wire or a shell without an owner uses is not in the model
    order=left ? _model_occ_synchronize_order(kernel) : UInt64[]
    left && _model_occ_drop_loose!(kernel,Set(order))
    removed=sort!([(d,t) for (d,t) in kernel.removed if d>=0];by=e->(-e[1],e[2]))
    isempty(removed) || _model_remove_entities!(m,removed,false,caller)
    empty!(kernel.removed)
    left && _model_occ_bind_loose!(m,order,early,caller)
    imported=false
    # OCC synchronizes the bound shape graph, independently of the current
    # public entity values. Existing public tags are reused without overwrite.
    for ((dimension,tag),id) in sort!(collect(kernel.bindings);by=first)
        dimension==0 || continue
        g=kernel.shapes[id].geometry
        if !haskey(m.points,tag) && !haskey(m.discrete,(0,tag))
            m.points[tag]=g.point;m.point_size[tag]=0.0
            _model_occ_note_tag!(m,0,tag)
            kernel.mirrored_points[tag]=g.point
            imported=true
        elseif haskey(m.points,tag)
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
            if last!==nothing && m.points[tag]==last && last!=g.point
                m.points[tag]=g.point
                kernel.mirrored_points[tag]=g.point
            end
        end
        g.mesh_size>0 && (m.point_size[tag]=g.mesh_size)
    end
    for ((dimension,tag),id) in sort!(collect(kernel.bindings);by=first)
        dimension==1 || continue
        haskey(m.curves,tag) || haskey(m.discrete,(1,tag)) || begin
            shape=kernel.shapes[id]
            a,b=shape.children
            m.curves[tag]=(_model_occ_shape_tag(kernel,a,caller),
                           _model_occ_shape_tag(kernel,b,caller))
            m.curve_types[tag]=shape.geometry.kind
            m.curve_geometry[tag]=shape.geometry.geometry
            _model_occ_note_tag!(m,1,tag)
            imported=true
        end
    end
    for ((dimension,tag),id) in sort!(collect(kernel.bindings);by=first)
        dimension==2 || continue
        haskey(m.surfaces,tag) || haskey(m.discrete,(2,tag)) || begin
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
            _model_occ_note_tag!(m,2,tag)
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
            imported=true
        end
    end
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
    for ((dimension,tag),id) in sort!(collect(kernel.bindings);by=first)
        dimension==-2 || continue
        haskey(shell_loops,id) && continue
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
    for ((dimension,tag),id) in sort!(collect(kernel.bindings);by=first)
        dimension==3 || continue
        haskey(m.volumes,tag) || haskey(m.discrete,(3,tag)) || begin
            shape=kernel.shapes[id]
            m.volumes[tag]=Int[shell_loops[sid] for sid in shape.children]
            # internal faces of a Boolean result solid (TopAbs_INTERNAL)
            # are embedded surfaces of the volume, as Gmsh's synchronize
            # embeds them
            # (and internal edges and vertices: a curve or point fragmented
            # with the solid)
            for face in get(shape.geometry,:internal,())
                entry=get(kernel.shape_tags,face,nothing)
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
                    new=_volume_box_extents(m,owned,geo_enc.box)
                    new===nothing || (m.box_extents[tag]=new)
                end
            end
            _model_occ_note_tag!(m,3,tag)
            imported=true
        end
    end
    # `box_extents` tracks materialized shells, not kernel bindings — a
    # rebound or sub-entity move that leaves the corners off the per-axis
    # extrema drops the encoding (`transform_entities!` contract).
    for (tag,ext) in collect(m.box_extents)
        (haskey(m.volumes,tag) && !isempty(m.volumes[tag])) ||
            (delete!(m.box_extents,tag);continue)
        owned=sort!(collect(_model_volume_owned_points(m,tag)))
        new=_volume_box_extents(m,owned,ext)
        new===nothing ? delete!(m.box_extents,tag) : (m.box_extents[tag]=new)
    end
    kernel.changed=false
    early || _model_occ_settle!(m)
    return imported || !isempty(removed)
end

# Note what a synchronization has seen.
function _model_occ_settle!(m::GeoModel)
    kernel=m.occ_kernel
    kernel.settled=kernel.next_shape
    empty!(kernel.settled_ids)
    copyto!(kernel.settled_tags,m.next_tag)
    return nothing
end

# Gmsh's synchronization in a script, whose statements have published their
# shapes before.
function _model_occ_synchronize_script!(m::GeoModel)
    kernel=m.occ_kernel
    return kernel.changed || !isempty(kernel.loose) || !isempty(kernel.kept) ?
        _model_occ_synchronize!(m) : _model_occ_settle!(m)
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
    kernel.changed,copy(kernel.shell_loops),copy(kernel.mirrored_points),
    copy(kernel.former_tags),copy(kernel.explorer),copy(kernel.face_loops),copy(kernel.unbound),
    copy(kernel.loose),copy(kernel.kept),kernel.settled,copy(kernel.settled_ids),
    copy(kernel.settled_tags))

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

function _model_occ_contains_shape(kernel,parent,id)
    for child in kernel.shapes[parent].children
        child==id && return true
        _model_occ_contains_shape(kernel,child,id) && return true
    end
    return false
end

function _model_occ_shape_is_owned(kernel,id,bindings=kernel.bindings)
    dimension=kernel.shapes[id].dimension
    # A face is protected by a solid using it. A detached shell alone
    # does not own a public face, just as a detached wire owns no edges.
    owner_dimension=dimension==0 ? 1 : dimension in (-1,1) ? 2 : 3
    for ((d,_),parent) in bindings
        d==owner_dimension || continue
        _model_occ_contains_shape(kernel,parent,id) && return true
    end
    return false
end

# The highest tag of a dimension: of the bound shapes, and of those that a script
# has drawn and the kernel does not hold yet.
function _model_occ_highest_tag(kernel,dimension)
    top=0
    for entities in (keys(kernel.bindings),kernel.unbound),(d,tag) in entities
        d==dimension && !_model_occ_provisional(tag) && (top=max(top,tag))
    end
    return top
end

function _model_occ_unbind!(kernel,id,recursive)
    entry=get(kernel.shape_tags,id,nothing)
    entry===nothing && return nothing
    _model_occ_shape_is_owned(kernel,id) && return nothing
    dimension,tag=entry
    _model_occ_entity_map_unbind!(kernel.entity_maps[first(entry)+3],last(entry))
    delete!(kernel.bindings,entry);delete!(kernel.shape_tags,id)
    first(entry)==0 && delete!(kernel.mirrored_points,last(entry))
    dimension in (0,1) && (kernel.former_tags[id]=tag)
    push!(kernel.removed,entry)
    kernel.maxima[dimension+3]=_model_occ_highest_tag(kernel,dimension)
    kernel.changed=true
    if recursive
        for child in kernel.shapes[id].children
            _model_occ_unbind!(kernel,child,true)
        end
    end
    return nothing
end

function _model_occ_remove!(m::GeoModel,dim_tags,recursive=false)
    recursive isa Bool || throw(ArgumentError("OCC.remove: recursive must be Bool"))
    entities=_model_removal_dim_tags(dim_tags,"OCC.remove")
    kernel=m.occ_kernel
    for (dimension,tag) in entities
        haskey(kernel.bindings,(dimension,tag)) || throw(ArgumentError(
            "OCC.remove: unknown OCC entity ($dimension,$tag)"))
    end
    for entry in entities
        id=get(kernel.bindings,entry,nothing)
        id===nothing || _model_occ_unbind!(kernel,id,recursive)
    end
    _model_occ_collect_shapes!(kernel)
    return nothing
end

# Drop the shapes that no bound shape uses. A provisional tag keeps none.
function _model_occ_collect_shapes!(kernel)
    reachable=Set{UInt64}()
    stack=UInt64[id for ((_,tag),id) in kernel.bindings if !_model_occ_provisional(tag)]
    while !isempty(stack)
        id=pop!(stack)
        id in reachable && continue
        push!(reachable,id)
        append!(stack,kernel.shapes[id].children)
    end
    filter!(pair->first(pair) in reachable,kernel.shapes)
    filter!(pair->first(pair) in reachable,kernel.explorer)
    filter!(pair->first(pair) in reachable,kernel.former_tags)
    isempty(kernel.loose) && isempty(kernel.kept) ||
        _model_occ_drop_loose!(kernel,reachable)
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
