function _model_removal_dim_tags(dim_tags,caller::AbstractString)
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dim_tags must be a vector or tuple of (dimension, tag) pairs"))
    result=Tuple{Int,Int}[]
    sizehint!(result,length(dim_tags))
    for entry in dim_tags
        pair=if entry isa Pair
            (first(entry),last(entry))
        elseif entry isa Tuple && length(entry)==2
            entry
        else
            throw(ArgumentError(
                "$caller: each dim_tags entry must be a (dimension, tag) pair"))
        end
        dimension=_dimension(pair[1],caller)
        entity_tag=_tag(pair[2],caller,dimension)
        entity_tag>0 || throw(ArgumentError(
            "$caller: entity tags must be positive"))
        push!(result,(dimension,entity_tag))
    end
    return result
end

@inline function _model_removal_exists(
    m::GeoModel,removed::Set{Tuple{Int,Int}},dimension::Int,tag::Int)
    return _model_entity_known(m,dimension,tag) &&
           !((dimension,tag) in removed)
end

function _model_removal_surface_curves(
    m::GeoModel,surface::Int,caller::AbstractString)
    curves=Int[]
    _model_removal_visit_curves(curve->push!(curves,curve),m,surface,caller)
    return curves
end

function _model_removal_visit_curves(
    visit::V,m::GeoModel,surface::Int,caller::AbstractString) where {V}
    loops=get(m.surfaces,surface,nothing)
    loops===nothing && throw(ErrorException(
        "$caller: Surface[$surface] disappeared during removal planning"))
    for loop in loops
        signed_curves=get(m.loops,loop,nothing)
        signed_curves===nothing && throw(ErrorException(
            "$caller: Surface[$surface] references missing Loop[$loop]; " *
            "rebuild the model"))
        for signed_curve in signed_curves
            curve=abs(signed_curve)
            haskey(m.curves,curve) || throw(ErrorException(
                "$caller: Loop[$loop] references missing Curve[$curve]; " *
                "rebuild the model"))
            visit(curve)
        end
    end
    return nothing
end

function _model_removal_volume_surfaces(
    m::GeoModel,volume::Int,caller::AbstractString)
    surfaces=Int[]
    _model_removal_visit_surfaces(surface->push!(surfaces,surface),m,volume,caller)
    return surfaces
end

function _model_removal_visit_surfaces(
    visit::V,m::GeoModel,volume::Int,caller::AbstractString) where {V}
    shells=get(m.volumes,volume,nothing)
    shells===nothing && throw(ErrorException(
        "$caller: Volume[$volume] disappeared during removal planning"))
    for shell in shells
        signed_surfaces=get(m.surface_loops,shell,nothing)
        signed_surfaces===nothing && throw(ErrorException(
            "$caller: Volume[$volume] references missing Surface Loop[$shell]; " *
            "rebuild the model"))
        for signed_surface in signed_surfaces
            surface=abs(signed_surface)
            haskey(m.surfaces,surface) || throw(ErrorException(
                "$caller: Surface Loop[$shell] references missing " *
                "Surface[$surface]; rebuild the model"))
            visit(surface)
        end
    end
    return nothing
end

# The entities whose boundary holds an entity of dimension `dimension`, by its
# tag, before anything is removed; of all tags, or of those in `wanted`.
function _model_removal_owners(m::GeoModel,dimension::Int,caller::AbstractString,
                               wanted::W=nothing) where {W}
    owners=Dict{Int,Vector{Tuple{Int,Int}}}()
    own!(tag,owner)=(wanted===nothing || tag in wanted) &&
        push!(get!(Vector{Tuple{Int,Int}},owners,tag),owner)
    # A discrete entity's declared boundary keeps its boundary entities owned.
    for (owner,entity) in m.discrete, (d,tag) in entity.boundary
        d==dimension && own!(abs(tag),owner)
    end
    if dimension==0
        # A point is owned by every live curve that wires it — as an endpoint
        # or as an arc control point (center, major-axis point) — and by every
        # surviving `In Sphere`/`Using Point` surface constraint.
        for (curve,endpoints) in m.curves
            foreach(tag->own!(tag,(1,curve)),endpoints)
            foreach(tag->own!(tag,(1,curve)),get(m.curve_control_points,curve,()))
        end
        for (surface,geometry) in m.surface_geometry
            geometry isa @NamedTuple{sphere_center::Int} &&
                own!(geometry.sphere_center,(2,surface))
        end
    elseif dimension==1
        for surface in keys(m.surfaces)
            _model_removal_visit_curves(tag->own!(tag,(2,surface)),m,surface,caller)
        end
    elseif dimension==2
        for volume in keys(m.volumes)
            _model_removal_visit_surfaces(tag->own!(tag,(3,volume)),m,volume,caller)
        end
    end
    return owners
end

# The entities each entity is embedded in.
function _model_removal_embedding_owners(m::GeoModel,caller::AbstractString)
    owners=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}()
    for (target,sources) in m.embeds
        _model_entity_known(m,target...) || throw(ErrorException(
            "$caller: embedding target $target does not exist; rebuild the model"))
        foreach(source->push!(get!(Vector{Tuple{Int,Int}},owners,source),target),sources)
    end
    return owners
end

function _model_removal_boundary(
    m::GeoModel,dimension::Int,tag::Int,caller::AbstractString)
    discrete=get(m.discrete,(dimension,tag),nothing)
    discrete!==nothing && return Tuple{Int,Int}[
        (bdim,abs(btag)) for (bdim,btag) in discrete.boundary]
    if dimension==0
        return Tuple{Int,Int}[]
    elseif dimension==1
        endpoints=get(m.curves,tag,nothing)
        endpoints===nothing && throw(ErrorException(
            "$caller: Curve[$tag] disappeared during removal planning"))
        # The centre of an arc and the inner points of a spline stay in the model.
        owned=unique!(Int[endpoints...])
        for point in owned
            haskey(m.points,point) || throw(ErrorException(
                "$caller: Curve[$tag] references missing Point[$point]; " *
                "rebuild the model"))
        end
        return Tuple{Int,Int}[(0,point) for point in owned]
    elseif dimension==2
        return Tuple{Int,Int}[
            (1,curve) for curve in
            _model_removal_surface_curves(m,tag,caller)]
    end
    return Tuple{Int,Int}[
        (2,surface) for surface in
        _model_removal_volume_surfaces(m,tag,caller)]
end

function _model_removal_plan(
    m::GeoModel,requested::Vector{Tuple{Int,Int}},recursive::Bool,
    caller::AbstractString)
    removed=Set{Tuple{Int,Int}}()
    owners=Dict{Int,Dict{Int,Vector{Tuple{Int,Int}}}}()
    embedding=_model_removal_embedding_owners(m,caller)
    function attempt!(dimension::Int,tag::Int,recurse::Bool)
        _model_removal_exists(m,removed,dimension,tag) || return nothing
        table=get!(owners,dimension) do
            # without recursion only the requested entities can go
            _model_removal_owners(m,dimension,caller,recursive ? nothing :
                Set{Int}(t for (d,t) in requested if d==dimension))
        end
        live(owner)=_model_removal_exists(m,removed,owner...)
        (any(live,get(table,tag,())) || any(live,get(embedding,(dimension,tag),()))) &&
            return nothing
        boundary=recurse ?
            _model_removal_boundary(m,dimension,tag,caller) :
            Tuple{Int,Int}[]
        push!(removed,(dimension,tag))
        for (boundary_dimension,boundary_tag) in boundary
            attempt!(boundary_dimension,boundary_tag,true)
        end
        return nothing
    end
    for (dimension,tag) in requested
        attempt!(dimension,tag,recursive)
    end
    return removed
end

# The loops that have a removed member. No surviving owner may have one of them.
function _model_removal_dangling(loops,members,owners,removed_owners,owner,loop)
    gone=Set{Int}()
    isempty(members) && return gone
    for (tag,list) in loops
        any(member->abs(member) in members,list) && push!(gone,tag)
    end
    isempty(gone) && return gone
    for (tag,list) in owners
        tag in removed_owners || !any(in(gone),list) || throw(ErrorException(
            "remove_entities!: surviving $owner[$tag] lost a $loop; " *
            "rebuild the model"))
    end
    return gone
end

_model_forget!(keys,stores...)=foreach(stores) do store
    isempty(store) || foreach(key->delete!(store,key),keys)
end

# Take the removed entities out of the model. Records that none of them concerns are
# not touched, and lists that lose a member are replaced: others may hold them.
function _model_remove_records!(
    m::GeoModel,removed::Set{Tuple{Int,Int}};
    keep_dangling_loops::Bool=false,
    keep_stale_physical::Bool=false)
    removed_tags=ntuple(dimension->Set{Int}(
        tag for (entity_dimension,tag) in removed
        if entity_dimension==dimension-1),4)
    curve_loops=surface_loops=Set{Int}()
    if !keep_dangling_loops
        curve_loops=_model_removal_dangling(m.loops,removed_tags[2],
            m.surfaces,removed_tags[3],"Surface","Curve Loop")
        surface_loops=_model_removal_dangling(m.surface_loops,removed_tags[3],
            m.volumes,removed_tags[4],"Volume","Surface Loop")
    end
    removed_uids=Set{UInt64}(uid for (owner,record) in
        _discrete_mesh_records_model(m) if owner in removed for uid in record.node_tags)

    _model_forget!(removed_tags[1],m.points,m.point_size,m.point_w)
    setdiff!(m.occ_kernel.moved_points,removed_tags[1])
    _model_forget!(removed_tags[2],m.curves,m.curve_control_points,m.curve_types,
        m.curve_geometry,m.curve_params)
    _model_forget!(removed_tags[3],m.surfaces,m.surface_types,m.surface_geometry)
    _model_forget!(removed_tags[4],m.volumes,m.box_extents,m.cylinders,m.spheres,m.cones,
        m.booleans)
    _model_forget!(curve_loops,m.loops)
    _model_forget!(surface_loops,m.surface_loops)
    # The destroyed entities' signed physical tags die with them; surviving
    # entities keep theirs (`.geo` resurrects membership only at a resync of
    # the raw records, which `m.raw_physicals` retains).
    _model_forget!(removed,m.entity_names,m.entity_visibility,m.entity_colors,
        m.entity_physicals,m.embeds,m.discrete)
    # `.geo` Delete keeps the physical-group records verbatim: Gmsh's
    # internals retain the stale member integers, so a member tag that is
    # deleted and later re-created resurrects its membership. Query paths
    # filter to live entities; emptied groups stay (with their names).
    keep_stale_physical || for (key,members) in collect(m.physical)
        isempty(members) || any(member->(key[1],member) in removed,members) || continue
        retained=Int[member for member in members if !((key[1],member) in removed)]
        if isempty(retained)
            delete!(m.physical,key);delete!(m.physical_names,key)
        else
            m.physical[key]=retained
        end
    end
    for (target,sources) in collect(m.embeds)
        isempty(sources) || any(in(removed),sources) || continue
        retained=NTuple{2,Int}[source for source in sources if !(source in removed)]
        isempty(retained) ? delete!(m.embeds,target) : (m.embeds[target]=retained)
    end
    filter!(m.periodic) do (_,constraint)
        !((constraint.dim,Int(constraint.slave_entity)) in removed ||
          (constraint.dim,Int(constraint.master_entity)) in removed)
    end
    for (key,entity) in collect(m.discrete)
        any(b->(b[1],abs(b[2])) in removed,entity.boundary) || continue
        m.discrete[key]=DiscreteEntity(
            NTuple{2,Int}[b for b in entity.boundary
                          if !((b[1],abs(b[2])) in removed)],
            entity.node_tags,entity.node_coords,entity.node_params,
            entity.element_types,entity.element_tags,entity.element_nodes,
            entity.aux_params,entity.node_native_params,
            entity.geometry_parametrized,entity.place)
    end

    meshing=m.meshing
    meshing.periodic_uid_history=_model_periodic_uid_retire(
        meshing.periodic_uid_history,removed_uids,removed)
    meshing.mesh_authority=_model_mesh_without_entities(meshing.mesh_authority,removed)
    _model_forget!(removed_tags[1],meshing.native_curve_endpoints)
    _model_forget!(removed_tags[2],meshing.native_geo_kernel.retired_point_curves,
        meshing.transfinite_curves,meshing.degenerated)
    _model_forget!(removed_tags[3],meshing.transfinite_surfaces,meshing.orientation_stl,
        meshing.orientation_geo_reverse,meshing.applied_surface_reverse,meshing.layer_nodes)
    _model_forget!(removed_tags[4],meshing.transfinite_volumes,meshing.outward_orientation,
        meshing.quad_tri)
    _model_forget!(removed,meshing.chain_entities,meshing.recombine,meshing.smoothing,
        meshing.reverse,meshing.algorithm,meshing.size_at_params,meshing.size_from_boundary,
        meshing.attached,meshing.extrude,meshing.extrude_sources,meshing.extrude_specs,
        meshing.imported_entities,meshing.imported_ghost_elements)
    filter!(compound->!any(member->(compound.first,member) in removed,
                           compound.second),meshing.compounds)

    return nothing
end

"""
    remove_entities!(model, dim_tags, recursive=false) -> Int

Atomically process ordered positive `(dimension, entity_tag)` removals and return
the number removed. Missing entities and entities still used as an explicit boundary
or embedding source are skipped. With `recursive=true`, each removed entity's
explicit boundary is processed down to Points; embedded entities are not boundaries.

Entity names, visibility, colors, Physical memberships, embedding targets, periodic
relations, and native solid encodings owned by removed
entities are cleaned up. Empty Physical groups and their names are removed,
construction loops that would dangle are discarded, and automatic tag counters
remain monotonic. Materialized Volumes — `add_box!` shells and OCC Boolean
results alike — carry their boundary entities like any explicit shell Volume,
so recursive removal descends through them; unmaterialized primitives have no
boundary entities, so recursive removal stops at the Volume.
"""
function remove_entities!(m::GeoModel,dim_tags,recursive=false)
    caller="remove_entities!"
    recursive isa Bool || throw(ArgumentError(
        "$caller: recursive must be Bool"))
    requested=_model_removal_dim_tags(dim_tags,caller)
    removed=_model_removal_plan(m,requested,recursive,caller)
    isempty(removed) && return 0
    _model_remove_records!(m,removed)
    setdiff!(m.occ_kernel.unbound,removed)
    filter!(loop->haskey(m.loops,loop),m.derived_loops)
    filter!(loop->haskey(m.loops,loop),m.occ_kernel.face_loops)
    filter!(loop->haskey(m.surface_loops,loop),m.derived_surface_loops)
    return length(removed)
end

# Volume removal for consumed operands (Boolean `Delete`, API cut/fuse/common):
# recursive so a materialized primitive's boundary entities go with it, while
# the ownership guards keep children still referenced by surviving parents.
_remove_volume_entity!(m::GeoModel,tag::Int)=_remove_volume_entities!(m,[tag])
_remove_volume_entities!(m::GeoModel,tags)=
    !isempty(tags) && remove_entities!(m,Tuple{Int,Int}[(3,t) for t in tags],true)>0

# ---------------------------------------------------------------------------
# `.geo` `Delete { ListOfShapes }` / `Recursive Delete { ... }` — the Gmsh
# `GEO_Internals::remove` semantics, which differ from `remove_entities!`:
#
#  * sign handling — vertices compare by `abs(tag)` (`CompareVertex`) and a
#    curve deletion always tries both signs (`DeleteCurve(tag)` +
#    `DeleteCurve(-tag)` for the stored reversed mirror), so `Point{-7}` and
#    `Curve{-9}` still delete their entities; surfaces and volumes compare
#    signed, so `Surface{-1}`/`Volume{-1}` silently match nothing.
#  * refusal is boundary ownership only — a point wired into a live curve
#    (endpoint or arc control point), a curve on a live surface's loops, a
#    surface on a live volume's shells. Embedding sources and sphere-center
#    references do NOT block deletion (the embed record dies with the point;
#    a sphere keeps its resolved center coordinates).
#  * `Recursive` pre-collects the whole transitive boundary into sorted sets
#    per dimension and then deletes top-down (surfaces, curves, points), each
#    child still subject to the ownership refusal against remaining entities.
#  * each successful deletion decrements that dimension's tag counter by one
#    when the deleted tag was the counter (`if(tag == max) max--`), applied in
#    deletion order — it never recomputes the counter from live entities.
#  * curve/surface loop records survive dangling (there is no `Delete Loop`
#    syntax; a later `Plane Surface` on such a loop errors), and physical
#    groups keep their stale member integers, so a re-created tag resurrects
#    its membership. Physical names are never dropped by entity deletion.
#
# Each requested entry is attempted independently in list order; there is no
# atomicity and no error for missing or refused entities.

@inline function _geo_removal_lookup(
    m::GeoModel,removed::Set{Tuple{Int,Int}},dimension::Int,tag::Int)
    if dimension<=1
        tag=abs(tag)
    elseif tag<=0
        return false
    end
    tag==0 && return false
    (dimension,tag) in removed && return false
    return haskey(_model_entity_dictionary(m,dimension),tag)
end

# The control points that a script's deletion takes for parts of a curve: those of a
# built-in one. The centre of an arc is a point of its own to OpenCASCADE.
_geo_removal_controls(m::GeoModel,curve::Int)=
    haskey(m.occ_kernel.bindings,(1,curve)) || (1,curve) in m.occ_kernel.unbound ? Int[] :
        get(m.curve_control_points,curve,Int[])

function _geo_removal_owned(m::GeoModel,removed::Set{Tuple{Int,Int}},
                            dimension::Int,tag::Int)
    if dimension==0
        for (curve,endpoints) in m.curves
            _geo_removal_lookup(m,removed,1,curve) || continue
            tag in endpoints && return true
            tag in _geo_removal_controls(m,curve) && return true
        end
    elseif dimension==1
        for (surface,loops) in m.surfaces
            _geo_removal_lookup(m,removed,2,surface) || continue
            for loop in loops
                signed_curves=get(m.loops,loop,nothing)
                signed_curves===nothing && continue
                any(curve->abs(curve)==tag,signed_curves) && return true
            end
        end
    elseif dimension==2
        for (volume,shells) in m.volumes
            _geo_removal_lookup(m,removed,3,volume) || continue
            for shell in shells
                signed_surfaces=get(m.surface_loops,shell,nothing)
                signed_surfaces===nothing && continue
                any(surface->abs(surface)==tag,signed_surfaces) && return true
            end
        end
    end
    return false
end

function _geo_cascade_collect_surface!(m::GeoModel,surface_tag::Int,
                                       curves::Vector{Int},points::Vector{Int})
    loops=get(m.surfaces,surface_tag,nothing)
    loops===nothing && return nothing
    for loop in loops
        signed_curves=get(m.loops,loop,nothing)
        signed_curves===nothing && continue
        for signed_curve in signed_curves
            curve=abs(signed_curve)
            push!(curves,curve)
            endpoints=get(m.curves,curve,nothing)
            endpoints===nothing && continue
            append!(points,endpoints)
            append!(points,_geo_removal_controls(m,curve))
        end
    end
    return nothing
end

# Pre-collected recursive boundary, matching Gmsh's `DeleteCurve`/
# `DeleteSurface`/`DeleteVolume`: all boundary entities of the removed entity,
# gathered transitively into per-dimension sorted sets and attempted
# descending-dimension first (surfaces, then curves, then points).
function _geo_removal_cascade(m::GeoModel,dimension::Int,tag::Int)
    dimension==0 && return Tuple{Int,Int}[]
    if dimension==1
        endpoints=get(m.curves,tag,nothing)
        endpoints===nothing && return Tuple{Int,Int}[]
        points=unique!(Int[endpoints...,
                           _geo_removal_controls(m,tag)...])
        sort!(points)
        return Tuple{Int,Int}[(0,point) for point in points]
    end
    surfaces=Int[];curves=Int[];points=Int[]
    if dimension==2
        _geo_cascade_collect_surface!(m,tag,curves,points)
    else
        shells=get(m.volumes,tag,nothing)
        shells===nothing && return Tuple{Int,Int}[]
        for shell in shells
            signed_surfaces=get(m.surface_loops,shell,nothing)
            signed_surfaces===nothing && continue
            for signed_surface in signed_surfaces
                surface=abs(signed_surface)
                push!(surfaces,surface)
                _geo_cascade_collect_surface!(m,surface,curves,points)
            end
        end
        sort!(unique!(surfaces))
    end
    sort!(unique!(curves));sort!(unique!(points))
    result=Tuple{Int,Int}[]
    for surface in surfaces
        push!(result,(2,surface))
    end
    for curve in curves
        push!(result,(1,curve))
    end
    for point in points
        push!(result,(0,point))
    end
    return result
end

"""
    _geo_delete_entities!(model, dim_tags; recursive=false) -> removed

`.geo` `Delete`/`Recursive Delete` — per-entity best-effort removal under
Gmsh's `GEO_Internals::remove` contract (see the module notes above).
`dim_tags` may carry signed tags. Returns the removed `(dim, tag)` pairs in
deletion order so the caller can update tag-allocator counters.
"""
function _geo_delete_entities!(m::GeoModel,dim_tags;recursive::Bool=false)
    removed=Tuple{Int,Int}[]
    inset=Set{Tuple{Int,Int}}()
    function attempt!(dimension::Int,tag::Int)
        _geo_removal_lookup(m,inset,dimension,tag) || return nothing
        key=(dimension,abs(tag))
        _geo_removal_owned(m,inset,dimension,key[2]) && return nothing
        push!(removed,key);push!(inset,key)
        if recursive
            # Gmsh calls the non-recursive deleters on the pre-collected
            # transitive boundary — children are attempted flat.
            for (child_dimension,child_tag) in
                _geo_removal_cascade(m,dimension,key[2])
                _geo_removal_lookup(m,inset,child_dimension,child_tag) ||
                    continue
                _geo_removal_owned(m,inset,child_dimension,child_tag) &&
                    continue
                child_key=(child_dimension,child_tag)
                push!(removed,child_key);push!(inset,child_key)
            end
        end
        return nothing
    end
    for entry in dim_tags
        (dimension,tag)=entry
        attempt!(Int(dimension),Int(tag))
    end
    isempty(removed) && return removed
    _model_remove_records!(m,inset;keep_dangling_loops=true,
                           keep_stale_physical=true)
    setdiff!(m.occ_kernel.unbound,removed)
    _native_geo_kernel_forget!(m,removed)
    # loops/surface_loops intentionally untouched — records survive dangling.
    # Counter decrement happens per removal, in order (`if(tag==max) max--`).
    for (dimension,tag) in removed
        tag==m.next_tag[dimension+1] && (m.next_tag[dimension+1]-=1)
    end
    return removed
end

"""
    _geo_reset_model_geometry!(model)

`.geo` `Delete Model` — `GEO_Internals::destroy()` plus `GModel::destroy`:
every entity, loop, physical group, and per-entity meshing attribute is
destroyed and all tag counters reset. Like Gmsh, the compound-mesh multimap
(`m.meshing.compounds`) and the physical-group NAME table
(`m.physical_names`) survive — they live outside the freed entity records.
User variables and the current factory are exec-layer state and are untouched
here.
"""
function _geo_reset_model_geometry!(m::GeoModel)
    empty!(m.points);empty!(m.point_size);empty!(m.point_w)
    empty!(m.curves);empty!(m.curve_control_points);empty!(m.curve_types)
    empty!(m.curve_geometry);empty!(m.curve_params)
    empty!(m.loops);empty!(m.derived_loops)
    m.loop_tag_cache=(0,0)
    empty!(m.surfaces);empty!(m.surface_types);empty!(m.surface_geometry)
    empty!(m.surface_loops);empty!(m.derived_surface_loops)
    m.surface_loop_tag_cache=(0,0)
    empty!(m.volumes)
    # `GModel::destroy` frees the entities but does not touch
    # `_elementaryNames`/`_physicalNames` — the name tables survive
    # `Delete Model`. `NewModel`/`Delete All` clear them at their call sites
    # (a fresh `GModel` starts with empty tables).
    empty!(m.entity_visibility);empty!(m.entity_colors)
    empty!(m.physical);empty!(m.entity_physicals);empty!(m.raw_physicals)
    empty!(m.box_extents);empty!(m.cylinders);empty!(m.spheres);empty!(m.cones)
    empty!(m.booleans)
    empty!(m.periodic);empty!(m.embeds);empty!(m.discrete)
    meshing=m.meshing
    empty!(meshing.periodic_uid_history)
    meshing.mesh_authority=nothing
    for store in (meshing.transfinite_curves,meshing.degenerated)
        empty!(store)
    end
    empty!(meshing.transfinite_surfaces)
    empty!(meshing.orientation_stl)
    empty!(meshing.orientation_geo_reverse)
    empty!(meshing.applied_surface_reverse)
    empty!(meshing.layer_nodes)
    empty!(meshing.discrete_curvatures)
    for store in (meshing.transfinite_volumes,meshing.outward_orientation,
                  meshing.quad_tri)
        empty!(store)
    end
    for store in (meshing.recombine,meshing.smoothing,meshing.reverse,
                  meshing.algorithm,meshing.size_at_params,
                  meshing.size_from_boundary,meshing.attached,meshing.extrude,
                  meshing.extrude_sources,meshing.extrude_specs)
        empty!(store)
    end
    empty!(meshing.homology_requests)
    empty!(meshing.chain_entities)
    empty!(meshing.native_curve_endpoints)
    meshing.native_geo_kernel=_ModelNativeGeoKernel()
    m.occ_kernel=_ModelNativeOCCKernel()
    m.next_tag .= 0
    m.physical_tag_max=0
    return nothing
end
