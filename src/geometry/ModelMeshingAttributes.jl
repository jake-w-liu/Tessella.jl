# Per-entity meshing attributes and discrete entities on GeoModel — the model
# half of the Gmsh 4.15.2 `model.mesh` attribute surface. The API wrappers in
# interfaces/API.jl validate and forward here; generation reads these records.

export set_transfinite_curve!, set_transfinite_surface!, set_transfinite_volume!,
       set_transfinite_automatic!, set_recombine!, set_smoothing!, set_reverse!,
       set_algorithm!, set_size_at_parametric_points!, set_size_from_boundary!,
       set_size_callback!, set_compound!, set_outward_orientation!, set_order!,
       set_transfinite_tri!,
       remove_constraints!, add_discrete_entity!, add_discrete_nodes!,
       add_discrete_elements!, add_homology_request!, clear_homology_requests!,
       classify_surfaces!, compute_homology!, create_geometry!,
       create_topology!,
       model_discrete_entity,
       model_discrete_entities

using ..FEMLinearSolvers: _fem_solve_spd

function _mesh_attr_entity!(m::GeoModel,dim::Int,tag::Int,caller::AbstractString;
                            allow_discrete::Bool=false)
    record=get(m.discrete,(dim,tag),nothing)
    if record!==nothing
        # Once `create_geometry!` gave it a geometry, a discrete entity is
        # meshed like any other.
        (allow_discrete || record.geometry_parametrized) && return nothing
        throw(ArgumentError(
            "$caller: ($dim,$tag) is a discrete entity with no parametrization"))
    end
    entities=_model_entity_dictionary(m,dim)
    haskey(entities,tag) || throw(ArgumentError(
        "$caller: unknown entity ($dim,$tag)"))
    return nothing
end

function _mesh_attr_positive_int(value,caller::AbstractString,name::AbstractString)
    value isa Bool && throw(ArgumentError("$caller: $name must not be Bool"))
    value isa Integer || throw(ArgumentError(
        "$caller: $name must be an integer"))
    result=try Int(value) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: $name exceeds the platform Int range"))
    end
    return result
end

function _mesh_attr_finite(value,caller::AbstractString,name::AbstractString)
    value isa Bool && throw(ArgumentError("$caller: $name must not be Bool"))
    value isa Real || throw(ArgumentError("$caller: $name must be a real number"))
    result=try Float64(value) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: $name must be Float64-representable"))
    end
    isfinite(result) || throw(ArgumentError("$caller: $name must be finite"))
    return result
end

# Gmsh's meshType table (gmsh.cpp `setTransfiniteCurve`), matched exactly:
# `Power` aliases `Progression`, the `_HWall` kinds interpret `coef` as a
# signed first-layer wall height instead of a distribution coefficient, and
# any other name, another spelling included, selects Progression.
const _TRANSFINITE_CURVE_KINDS = Dict{String,Symbol}(
    "Progression"=>:progression, "Power"=>:progression,
    "Bump"=>:bump, "Beta"=>:beta,
    "Progression_HWall"=>:progression_hwall,
    "Bump_HWall"=>:bump_hwall, "Beta_HWall"=>:beta_hwall)
const _TRANSFINITE_HWALL_KINDS = (:progression_hwall,:bump_hwall,:beta_hwall)
# `setTransfiniteSurface`'s arrangement table, matched exactly: bare
# `Alternate` is AlternateRight and any other name is Left.
const _TRANSFINITE_ARRANGEMENTS = Dict{String,Symbol}(
    "Left"=>:left, "Right"=>:right,
    "AlternateLeft"=>:alternate_left, "AlternateRight"=>:alternate_right,
    "Alternate"=>:alternate_right)

"""
    set_transfinite_curve!(model, tag, num_nodes, mesh_type="Progression", coef=1.0)

Record a transfinite meshing constraint on `Curve[tag]` — `num_nodes` nodes
distributed by `mesh_type` (`"Progression"`/`"Power"`, `"Bump"`, `"Beta"`, or
the `"Progression_HWall"`/`"Bump_HWall"`/`"Beta_HWall"` wall-height variants)
with `coef`, matching Gmsh's `setTransfiniteCurve`: names match exactly and any
other name selects Progression, and fewer than 2 nodes mesh the Curve as one
segment, as upstream. For the ordinary kinds a negative `coef` flips the
distribution direction, as upstream; for the HWall kinds `coef` is the signed
first-layer wall height.
"""
function set_transfinite_curve!(m::GeoModel,tag,num_nodes,mesh_type="Progression",
                                coef=1.0)
    caller="set_transfinite_curve!"
    t=_tag(tag,caller,1)
    _mesh_attr_entity!(m,1,t,caller)
    # meshGEdge places at least the two end nodes, as for the GEO setter.
    count=max(2,_mesh_attr_positive_int(num_nodes,caller,"num_nodes"))
    mesh_type isa AbstractString || throw(ArgumentError(
        "$caller: mesh_type must be a string"))
    kind=get(_TRANSFINITE_CURVE_KINDS,String(mesh_type),:progression)
    coefficient=_mesh_attr_finite(coef,caller,"coef")
    # Gmsh's API stores `abs(coef)` for the ordinary types and negates the
    # (signed) type when `coef < 0` — a negative coefficient means a reversed
    # distribution. HWall records keep the signed wall height.
    reversed=false
    if !(kind in _TRANSFINITE_HWALL_KINDS)
        reversed=coefficient<0
        coefficient=abs(coefficient)
    end
    m.meshing.transfinite_curves[t]=(num_nodes=count,kind=kind,coef=coefficient,
                                     reversed=reversed)
    return nothing
end

"""
    set_transfinite_surface!(model, tag, arrangement="Left", corners=Int[])

Record a transfinite constraint on `Surface[tag]`, matching Gmsh's
`setTransfiniteSurface`. `arrangement` is `"Left"`, `"Right"`,
`"AlternateLeft"`, or `"AlternateRight"` (`"Alternate"` is AlternateRight, and
any other name Left, as upstream); `corners` optionally pins the corner
Point tags (3 or 4 entries, empty = automatic from the boundary loop).
"""
function set_transfinite_surface!(m::GeoModel,tag,arrangement="Left",
                                  corners=Int[])
    caller="set_transfinite_surface!"
    t=_tag(tag,caller,2)
    _mesh_attr_entity!(m,2,t,caller)
    haskey(m.discrete,(2,t)) && throw(ArgumentError(
        "$caller: transfinite meshing of discrete Surface[$t] is not supported"))
    arrangement isa AbstractString || throw(ArgumentError(
        "$caller: arrangement must be a string"))
    mode=get(_TRANSFINITE_ARRANGEMENTS,String(arrangement),:left)
    (corners isa AbstractVector || corners isa Tuple) || throw(ArgumentError(
        "$caller: corners must be a vector or tuple of Point tags"))
    corner_tags=Int[_mesh_attr_positive_int(c,caller,"corners entry")
                    for c in corners]
    if !isempty(corner_tags)
        length(corner_tags) in (3,4) || throw(ArgumentError(
            "$caller: corners must list 3 or 4 Point tags"))
        for point_tag in corner_tags
            haskey(m.points,point_tag) || throw(ArgumentError(
                "$caller: unknown corner Point[$point_tag]"))
        end
    end
    m.meshing.transfinite_surfaces[t]=(arrangement=mode,corners=corner_tags)
    return nothing
end

"""
    set_transfinite_volume!(model, tag, corners=Int[])

Record a transfinite constraint on `Volume[tag]`, matching Gmsh's
`setTransfiniteVolume`. `corners` optionally pins the 6 or 8 corner Point tags.
"""
function set_transfinite_volume!(m::GeoModel,tag,corners=Int[])
    caller="set_transfinite_volume!"
    t=_tag(tag,caller,3)
    _mesh_attr_entity!(m,3,t,caller;allow_discrete=true)
    (corners isa AbstractVector || corners isa Tuple) || throw(ArgumentError(
        "$caller: corners must be a vector or tuple of Point tags"))
    corner_tags=Int[_mesh_attr_positive_int(c,caller,"corners entry")
                    for c in corners]
    if !isempty(corner_tags)
        length(corner_tags) in (5,6,8) || throw(ArgumentError(
            "$caller: corners must list 5, 6, or 8 Point tags"))
        for point_tag in corner_tags
            haskey(m.points,point_tag) || throw(ArgumentError(
                "$caller: unknown corner Point[$point_tag]"))
        end
    end
    m.meshing.transfinite_volumes[t]=corner_tags
    return nothing
end

"""
    set_recombine!(model, dim, tag, angle=45.0)

Record a recombination constraint on entity `(dim, tag)` — triangles in the
generated mesh are recombined into quadrangles up to `angle` degrees, matching
Gmsh's `setRecombine`.
"""
function set_recombine!(m::GeoModel,dim,tag,angle=45.0)
    caller="set_recombine!"
    dimension=_dimension(dim,caller)
    t=_tag(tag,caller,dimension)
    dimension in (1,2,3) || throw(ArgumentError(
        "$caller: recombination applies to curves, surfaces, or volumes"))
    _mesh_attr_entity!(m,dimension,t,caller;allow_discrete=true)
    value=_mesh_attr_finite(angle,caller,"angle")
    0<=value<=90 || throw(ArgumentError(
        "$caller: angle must be in [0, 90] degrees (got $angle)"))
    m.meshing.recombine[(dimension,t)]=value
    return nothing
end

# Whether the generated surface mesh is recombined into quadrangles — Gmsh's
# `GFace::recombined()` (`meshGFace.cpp`): `Mesh.RecombineAll` or a per-face
# `Recombine Surface[tag]` attribute. The transfinite volume kernels derive
# their recombination masks from these face flags (the `recombined[6]` array
# in `MeshTransfiniteVolume`), so `Recombine Volume` records do not feed the
# structured volume emission.
@inline _model_surface_recombined(m::GeoModel,surface::Int) =
    m.meshing.recombine_all ||
    haskey(m.meshing.recombine,(2,surface))

# `GRegion::meshAttributes.recombine3D` — `Recombine Volume{...}` or
# `API.mesh.set_recombine(dim=3)`, plus the `Mesh.Recombine3DAll` global.
# Upstream's `Generator.cpp` `Mesh3D` splits every quadrangle on each flagged
# Region's boundary faces back to triangles (`quadsToTriangles`) before the
# Delaunay fill. Only Delaunay-admitted Regions qualify: Transfinite and
# Layers-extruded volumes never enter upstream's `delaunay` list, so their
# face quads are not split there either.
@inline _model_volume_recombine3d(m::GeoModel,volume::Int) =
    (m.meshing.recombine_3d_all || haskey(m.meshing.recombine,(3,volume))) &&
    !haskey(m.meshing.transfinite_volumes,volume) &&
    ((params=get(m.meshing.extrude,(3,volume),nothing))===nothing ||
     isempty(params.layers))

# Whether Surface[surface] bounds at least one recombined-3D Region. The
# literal shell membership read avoids `_model_volume_boundary_surfaces`'s
# validation throws — the split gate must not fail a face while its Region
# is still being declared.
function _model_surface_recombine3d(m::GeoModel,surface::Int)
    for (volume,shells) in m.volumes
        _model_volume_recombine3d(m,volume) || continue
        for shell in shells
            members=get(m.surface_loops,shell,nothing)
            members===nothing && continue
            any(signed->abs(signed)==surface,members) && return true
        end
    end
    return false
end

"""
    set_smoothing!(model, dim, tag, val)

Record `val` Laplace-smoother iterations applied to the mesh of entity
`(dim, tag)` during generation, matching Gmsh's `setSmoothing`. A Volume has
no smoothing attribute in Gmsh: a dimension-3 call is accepted and ignored.
"""
function set_smoothing!(m::GeoModel,dim,tag,val)
    caller="set_smoothing!"
    dimension=_dimension(dim,caller)
    t=_tag(tag,caller,dimension)
    _mesh_attr_entity!(m,dimension,t,caller)
    count=_mesh_attr_positive_int(val,caller,"val")
    # `GEO_Internals::setSmoothing` and `gmsh::model::mesh::setSmoothing`
    # only reach Surfaces; a stored Volume count smoothed the tetrahedra and
    # moved embedded nodes off their entities.
    dimension==3 && return nothing
    m.meshing.smoothing[(dimension,t)]=count
    return nothing
end

"""
    set_reverse!(model, dim, tag, val=true)

Record a reverse-orientation constraint on entity `(dim, tag)`, matching
Gmsh's `setReverse`. Generated element orientations on that entity are flipped
with respect to the natural orientation when `val` is true. Gmsh reverses only
Curves and Surfaces: a Volume call is accepted and ignored.
"""
function set_reverse!(m::GeoModel,dim,tag,val=true)
    caller="set_reverse!"
    dimension=_dimension(dim,caller)
    t=_tag(tag,caller,dimension)
    dimension in (1,2,3) || throw(ArgumentError(
        "$caller: reverse applies to curves, surfaces, or volumes"))
    val isa Bool || throw(ArgumentError("$caller: val must be Bool"))
    _mesh_attr_entity!(m,dimension,t,caller)
    # `setReverseMesh` stores the flag on GEdges and GFaces only, and
    # Generator.cpp leaves every volume element positive: a stored Volume flag
    # emitted every tetrahedron inverted.
    dimension==3 && return nothing
    if val
        m.meshing.reverse[(dimension,t)]=true
    else
        delete!(m.meshing.reverse,(dimension,t))
    end
    return nothing
end

# The native surface generator is a constrained-Delaunay refinement pipeline —
# Gmsh's algorithm ids 5 (Delaunay) and 6 (Frontal-Delaunay) both select it.
const _SUPPORTED_SURFACE_ALGORITHMS = (5,6)
const _SUPPORTED_VOLUME_ALGORITHMS = (1,)

"""
    set_algorithm!(model, dim, tag, val)

Record the meshing algorithm for entity `(dim, tag)`, matching Gmsh's
`setAlgorithm`. Only dimension 2 writes an attribute; other dimensions are
no-ops. Zero restores the global `Mesh.Algorithm` selection. Integer algorithm
values are stored, and meshing resolves them after its entity-specific paths.
"""
function set_algorithm!(m::GeoModel,dim,tag,val)
    caller="set_algorithm!"
    dimension=_mesh_attr_positive_int(dim,caller,"dim")
    dimension==2 || return nothing
    t=_tag(tag,caller,dimension)
    _mesh_attr_entity!(m,dimension,t,caller)
    number=_mesh_attr_positive_int(val,caller,"val")
    m.meshing.algorithm[(dimension,t)]=number
    return nothing
end

@inline function _surface_mesh_algorithm(m::GeoModel,tag::Int)
    stored=get(m.meshing.algorithm,(2,tag),0)
    return stored==0 ? m.meshing.algorithm_2d : stored
end

"""
    set_size_at_parametric_points!(model, dim, tag, parametric_coord, sizes)

Record mesh sizes at parametric points of entity `(dim, tag)`, matching Gmsh's
`setSizeAtParametricPoints`. Only `dim == 1` is supported, as upstream:
`parametric_coord` lists parameters of the Curve's own parametrization (the
range `model_parametrization_bounds` reports; values outside it are admitted,
as upstream) and `sizes` the sizes there. They enter the Curve's size field
only — interpolated linearly, constant before the first parameter and
extrapolated past the last (`GEdge::prescribedMeshSizeAtParam`) — and place no
mesh node.
"""
function set_size_at_parametric_points!(m::GeoModel,dim,tag,parametric_coord,
                                        sizes)
    caller="set_size_at_parametric_points!"
    dimension=_dimension(dim,caller)
    t=_tag(tag,caller,dimension)
    dimension==1 || throw(ArgumentError(
        "$caller: only dim 1 (curves) is supported"))
    _mesh_attr_entity!(m,dimension,t,caller)
    (parametric_coord isa AbstractVector || parametric_coord isa Tuple) ||
        throw(ArgumentError(
            "$caller: parametric_coord must be a vector or tuple of parameters"))
    (sizes isa AbstractVector || sizes isa Tuple) || throw(ArgumentError(
        "$caller: sizes must be a vector or tuple of real numbers"))
    length(parametric_coord)==length(sizes) || throw(ArgumentError(
        "$caller: parametric_coord and sizes length mismatch " *
        "($(length(parametric_coord)) vs $(length(sizes)))"))
    # Entries are stored as fractions of the native range, the frame
    # `_model_curve_l5` samples in. The affine map keeps upstream's order and
    # interpolation weights between the native parameters.
    t0,t1=_model_curve_param_bounds(m,t,caller)
    t1>t0 || throw(ArgumentError(
        "$caller: Curve[$t] has an empty parameter range"))
    entries=Tuple{Float64,Float64}[]
    for i in eachindex(parametric_coord)
        parameter=_mesh_attr_finite(parametric_coord[i],caller,
                                    "parametric_coord entry")
        fraction=(parameter-t0)/(t1-t0)
        isfinite(fraction) || throw(ArgumentError(
            "$caller: parametric_coord entry $parameter is not representable " *
            "relative to the range [$t0, $t1]"))
        size_value=_mesh_attr_finite(sizes[i],caller,"sizes entry")
        size_value>0 || throw(ArgumentError(
            "$caller: sizes entry $size_value must be positive"))
        push!(entries,(fraction,size_value))
    end
    sort!(entries;by=entry->entry[1])
    m.meshing.size_at_params[(1,t)]=[(Float64[p],s) for (p,s) in entries]
    return nothing
end

"""
    set_size_from_boundary!(model, dim, tag, val)

Record whether the interior mesh size of entity `(dim, tag)` extends its
boundary sizes rather than interpolating them, matching Gmsh's
`setSizeFromBoundary`. `val` stores a truncated integer flag — `0` disables
boundary extension for the entity and a negative value behaves as unset,
deferring to the global `Mesh.MeshSizeExtendFromBoundary` option at generate
time. Only `dim == 2` is supported, as upstream.
"""
function set_size_from_boundary!(m::GeoModel,dim,tag,val)
    caller="set_size_from_boundary!"
    dimension=_dimension(dim,caller)
    t=_tag(tag,caller,dimension)
    dimension==2 || throw(ArgumentError(
        "$caller: only dim 2 (surfaces) is supported"))
    val isa Integer || val isa Bool || throw(ArgumentError(
        "$caller: val must be an integer flag"))
    number=try Int(val) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: val exceeds the platform Int range"))
    end
    _mesh_attr_entity!(m,dimension,t,caller)
    m.meshing.size_from_boundary[(dimension,t)]=number
    return nothing
end

"""
    set_size_callback!(model, callback)

Record a model-level mesh-size callback `(dim, tag, x, y, z, lc) -> size`,
matching Gmsh's `setSizeCallback`. The generator calls it wherever it would
otherwise prescribe `lc`; returning `lc` is a no-op. Pass `nothing` to clear.
"""
function set_size_callback!(m::GeoModel,callback)
    caller="set_size_callback!"
    callback===nothing || callback isa Function || throw(ArgumentError(
        "$caller: callback must be a Function or nothing"))
    m.meshing.size_callback=callback
    return nothing
end

"""
    set_compound!(model, dim, tags)

Record a compound meshing constraint — entities `(dim, tags)` are meshed as a
single entity, matching Gmsh's `setCompound`. `dim` must be 1 or 2 and every
listed entity must exist.
"""
function set_compound!(m::GeoModel,dim,tags)
    caller="set_compound!"
    dimension=_dimension(dim,caller)
    dimension in (1,2) || throw(ArgumentError(
        "$caller: only dim 1 (curves) or dim 2 (surfaces) is supported"))
    (tags isa AbstractVector || tags isa Tuple) || throw(ArgumentError(
        "$caller: tags must be a vector or tuple of entity tags"))
    isempty(tags) && throw(ArgumentError("$caller: tags must not be empty"))
    entity_tags=Int[]
    for raw in tags
        t=_mesh_attr_positive_int(raw,caller,"tags entry")
        _mesh_attr_entity!(m,dimension,t,caller)
        push!(entity_tags,t)
    end
    sort!(unique!(entity_tags))
    push!(m.meshing.compounds,dimension=>entity_tags)
    return nothing
end

"""
    set_outward_orientation!(model, tag)

Determine boundary Surface reverse flags from the retained STL, then reorient
existing record cells relative to their native normals and those flags.
"""
function set_outward_orientation!(m::GeoModel,tag)
    caller="set_outward_orientation!"
    t=_tag(tag,caller,3)
    _mesh_attr_entity!(m,3,t,caller;allow_discrete=true)
    _model_orient_record_mesh!(m,t)
    return nothing
end

"""
    remove_constraints!(model, dim_tags=NTuple{2,Int}[])

Reset the meshing constraints of the listed entities — every entity when
`dim_tags` is empty — matching Gmsh 4.15.2's `mesh.removeConstraints`, which
calls `GEntity::resetMeshAttributes` on each entity once all are found: an
unknown entry fails before anything changes. Transfinite, recombine,
smoothing, reverse, algorithm and boundary-size records are cleared, except
that a built-in GEO Curve takes back the transfinite law of its GEO
declaration (`gmshEdge` copies its `Curve`'s). Extrusion and QuadTri records
are cleared on OpenCASCADE entities and kept on built-in GEO ones, which
restore them from their GEO declaration (no mesh setter writes them).
OpenCASCADE and discrete Points lose their prescribed size (`MAX_LC`),
built-in GEO Points keep theirs (`gmshVertex` restores its `Vertex::lc`).
Sizes at parametric points, the size callback, compounds, `Degenerated`
Curves, periodic relations and embeddings are not reset upstream and are
retained.
"""
function remove_constraints!(m::GeoModel,dim_tags=NTuple{2,Int}[])
    caller="remove_constraints!"
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dim_tags must be a vector or tuple of (dim, tag) pairs"))
    entities=Tuple{Int,Int}[]
    for entry in dim_tags
        pair=if entry isa Pair
            (first(entry),last(entry))
        elseif (entry isa Tuple || entry isa AbstractVector) && length(entry)==2
            (entry[1],entry[2])
        else
            throw(ArgumentError(
                "$caller: each dim_tags entry must be a (dim, tag) pair"))
        end
        dimension=_dimension(pair[1],caller)
        tag=_tag(pair[2],caller,dimension)
        _model_entity_known(m,dimension,tag) || throw(ArgumentError(
            "$caller: unknown entity ($dimension,$tag)"))
        push!(entities,(dimension,tag))
    end
    meshing=m.meshing
    occ_points=_remove_constraints_occ_points(m)
    occ(dimension,tag)=_remove_constraints_occ(m,dimension,tag,occ_points)
    if isempty(entities)
        empty!(meshing.transfinite_curves)
        for curve in keys(m.curves)
            declared=_remove_constraints_geo_transfinite(m,curve)
            declared===nothing || (meshing.transfinite_curves[curve]=declared)
        end
        empty!(meshing.transfinite_surfaces)
        empty!(meshing.transfinite_volumes)
        empty!(meshing.recombine)
        empty!(meshing.smoothing)
        empty!(meshing.reverse)
        empty!(meshing.algorithm)
        empty!(meshing.size_from_boundary)
        empty!(meshing.outward_orientation)
        for store in (meshing.extrude,meshing.extrude_sources,meshing.extrude_specs)
            filter!(entry->!occ(first(entry)...),store)
        end
        filter!(volume->!occ(3,volume),meshing.quad_tri)
        for point in keys(m.points)
            _remove_constraints_point_size!(m,point,occ_points)
        end
        for (dimension,point) in keys(m.discrete)
            dimension==0 && _remove_constraints_point_size!(m,point,occ_points)
        end
        return nothing
    end
    for (dimension,tag) in entities
        if dimension==0
            _remove_constraints_point_size!(m,tag,occ_points)
        elseif dimension==1
            declared=_remove_constraints_geo_transfinite(m,tag)
            if declared===nothing
                delete!(meshing.transfinite_curves,tag)
            else
                meshing.transfinite_curves[tag]=declared
            end
        elseif dimension==2
            delete!(meshing.transfinite_surfaces,tag)
        else
            delete!(meshing.transfinite_volumes,tag)
            delete!(meshing.outward_orientation,tag)
            occ(3,tag) && delete!(meshing.quad_tri,tag)
        end
        for store in (meshing.recombine,meshing.smoothing,meshing.reverse,
                      meshing.algorithm,meshing.size_from_boundary)
            delete!(store,(dimension,tag))
        end
        if occ(dimension,tag)
            for store in (meshing.extrude,meshing.extrude_sources,meshing.extrude_specs)
                delete!(store,(dimension,tag))
            end
        end
    end
    return nothing
end

# OpenCASCADE entities take the base `resetMeshAttributes` defaults, built-in
# GEO ones their GEO declaration. An entity bound in the OCC kernel or
# carrying OCC geometry is an OpenCASCADE one, and so is a Point bounding an
# OpenCASCADE Curve: an `OCCVertex` only bounds `OCCEdge`s.
function _remove_constraints_occ(m::GeoModel,dimension::Int,tag::Int,occ_points)
    haskey(m.occ_kernel.bindings,(dimension,tag)) && return true
    dimension==0 && return tag in occ_points
    geometry=dimension==1 ? get(m.curve_geometry,tag,nothing) :
        dimension==2 ? get(m.surface_geometry,tag,nothing) : nothing
    return geometry!==nothing && hasproperty(geometry,:occ)
end

function _remove_constraints_occ_points(m::GeoModel)
    points=Set{Int}()
    for (curve,(a,b)) in m.curves
        _remove_constraints_occ(m,1,curve,points) || continue
        push!(points,a,b)
    end
    return points
end

function _remove_constraints_point_size!(m::GeoModel,point::Int,occ_points)
    haskey(m.point_size,point) || return nothing
    (haskey(m.discrete,(0,point)) ||
     _remove_constraints_occ(m,0,point,occ_points)) && (m.point_size[point]=0.0)
    return nothing
end

# `gmshEdge::resetMeshAttributes` copies back the GEO Curve's own transfinite
# declaration; `nothing` for other Curves and for undeclared ones.
function _remove_constraints_geo_transfinite(m::GeoModel,curve::Int)
    kernel=m.meshing.native_geo_kernel
    origin=get(kernel.curve_aliases,curve,curve)
    haskey(kernel.curves,origin) || return nothing
    return get(kernel.transfinite_curves,origin,nothing)
end

"""
    add_discrete_entity!(model, dim, tag=0, boundary=NTuple{2,Int}[]) -> tag

Create a parametrization-free entity of dimension `dim`, matching Gmsh's
`model.addDiscreteEntity`. `tag=0` allocates the next tag; `boundary` lists
declared `(dim, tag)` boundary entities. The entity coexists with native
entities in queries but has no geometry parametrization.
"""
function add_discrete_entity!(m::GeoModel,dim,tag=0,boundary=NTuple{2,Int}[])
    caller="add_discrete_entity!"
    dimension=_dimension(dim,caller)
    value=_tag(tag,caller,dimension)
    if value==0
        value=m.next_tag[dimension+1]+1
        while haskey(_model_entity_dictionary(m,dimension),value) ||
              haskey(m.discrete,(dimension,value))
            value+=1
        end
        _tag(value,caller,dimension)
    end
    (haskey(_model_entity_dictionary(m,dimension),value) ||
     haskey(m.discrete,(dimension,value))) && throw(ArgumentError(
        "$caller: entity ($dimension,$value) already exists"))
    (boundary isa AbstractVector || boundary isa Tuple) || throw(ArgumentError(
        "$caller: boundary must be a vector or tuple of (dim, tag) pairs"))
    pairs=NTuple{2,Int}[]
    for entry in boundary
        pair=if entry isa Pair
            (first(entry),last(entry))
        elseif (entry isa Tuple || entry isa AbstractVector) && length(entry)==2
            (entry[1],entry[2])
        else
            throw(ArgumentError(
                "$caller: each boundary entry must be a (dim, tag) pair"))
        end
        bdim=_dimension(pair[1],caller)
        bdim<dimension || throw(ArgumentError(
            "$caller: boundary dimension $bdim must be below $dimension"))
        btag=_mesh_attr_positive_int(pair[2],caller,"boundary tag")
        -typemax(Int32)<=btag<=typemax(Int32) || throw(ArgumentError(
            "$caller: boundary tag magnitude exceeds Int32"))
        _model_entity_known(m,bdim,abs(btag)) || throw(ArgumentError(
            "$caller: unknown boundary entity ($bdim,$btag)"))
        push!(pairs,(bdim,btag))
    end
    entity=DiscreteEntity()
    entity.boundary=pairs
    m.discrete[(dimension,value)]=entity
    m.next_tag[dimension+1]=max(m.next_tag[dimension+1],value)
    return value
end

"""Return the [`DiscreteEntity`](@ref) record for `(dim, tag)` or `nothing`."""
model_discrete_entity(m::GeoModel,dim,tag)=get(m.discrete,(Int(dim),Int(tag)),nothing)

"""Sorted `(dim, tag)` pairs of every discrete entity in `model`."""
function model_discrete_entities(m::GeoModel,dim=-1)
    selected=_query_dimension(dim,"model_discrete_entities")
    result=Tuple{Int,Int}[]
    for (dimension,tag) in keys(m.discrete)
        (selected==-1 || selected==dimension) || continue
        push!(result,(dimension,tag))
    end
    return sort!(result)
end

"""
    set_order!(model, order)

Record the global element order for generation, matching Gmsh's `setOrder`.
Orders 1 and 2 are supported; higher values are stored and fail explicitly at
`generate` time.
"""
function set_order!(m::GeoModel,order)
    caller="set_order!"
    value=_mesh_attr_positive_int(order,caller,"order")
    value>=1 || throw(ArgumentError(
        "$caller: order must be at least 1 (got $order)"))
    m.meshing.order=value
    return nothing
end

"""
    set_transfinite_tri!(model, value)

Record the three-sided transfinite surface algorithm for generation, matching
Gmsh's `Mesh.TransfiniteTri` mesh option. `0` (the default) selects the legacy
collapsed-quadrilateral algorithm, which accepts any boundary whose two sides
incident to the collapsed corner carry equal node counts; `1` selects the
compact triangular-lattice algorithm, which requires equal node counts on all
three sides. Other values are rejected.
"""
function set_transfinite_tri!(m::GeoModel,value)
    caller="set_transfinite_tri!"
    value isa Integer || throw(ArgumentError(
        "$caller: transfinite triangle mode must be 0 or 1 (got $value)"))
    value in (0,1) || throw(ArgumentError(
        "$caller: transfinite triangle mode must be 0 or 1 (got $value)"))
    m.meshing.transfinite_tri=Int(value)
    return nothing
end

"""
    set_transfinite_automatic!(model, dim_tags=NTuple{2,Int}[],
                               corner_angle=2.35, recombine=true;
                               options=nothing)

Apply transfinite constraints automatically, matching Gmsh's
`setTransfiniteAutomatic` (`MeshSetTransfiniteFacesAutomatic`). Candidate
surfaces (all surfaces when `dim_tags` is empty, else the listed surfaces and
the faces of the listed volumes) must have exactly four bounding curves forming
one closed loop, no embedded entities, and no corner whose tangent angle exceeds
`corner_angle` radians. Their curves are grouped into chords of opposite quad
edges; every curve of a chord receives the chord's mean target node count (the
count ordinary 1-D meshing would produce under `options`), rounded and raised to
an even number, with a uniform Progression. A candidate whose opposite curves
then agree becomes a transfinite surface with the `Right` arrangement (and a 45°
recombination when `recombine`). Six-faced volumes of Euler characteristic 2
(all volumes, or the listed ones) whose faces are all transfinite become
transfinite volumes.
"""
function set_transfinite_automatic!(m::GeoModel,dim_tags=NTuple{2,Int}[],
                                    corner_angle=2.35,recombine=true;
                                    options=nothing)
    caller="set_transfinite_automatic!"
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dim_tags must be a vector or tuple of (dim, tag) pairs"))
    angle=_mesh_attr_finite(corner_angle,caller,"corner_angle")
    recombine isa Bool || throw(ArgumentError(
        "$caller: recombine must be Bool"))
    pairs=Tuple{Int,Int}[]
    for entry in dim_tags
        pair=if entry isa Pair
            (first(entry),last(entry))
        elseif (entry isa Tuple || entry isa AbstractVector) && length(entry)==2
            (entry[1],entry[2])
        else
            throw(ArgumentError(
                "$caller: each dim_tags entry must be a (dim, tag) pair"))
        end
        dimension=_dimension(pair[1],caller)
        t=_tag(pair[2],caller,dimension)
        dimension in (2,3) || continue
        _mesh_attr_entity!(m,dimension,t,caller)
        push!(pairs,(dimension,t))
    end
    candidates=Set{Int}()
    if isempty(pairs)
        union!(candidates,keys(m.surfaces))
    else
        for (dimension,t) in pairs
            dimension==2 ? push!(candidates,t) :
                union!(candidates,_transfinite_automatic_volume_faces(m,t))
        end
    end
    faces=Int[]
    for surface in sort!(collect(candidates))
        isempty(get(m.embeds,(2,surface),NTuple{2,Int}[])) || continue
        _transfinite_automatic_valid_quad(m,surface,angle,caller) &&
            push!(faces,surface)
    end
    opts=options===nothing ? _model_default_mesh1d_options(m,caller) : options
    target=Dict{Int,Int}()
    target_points(curve)=get!(target,curve) do
        _transfinite_automatic_target_points(m,curve,opts,caller)
    end
    # build_chords: connected classes of opposite quad edges.
    edge_faces=Dict{Int,Vector{Int}}()
    for face in faces, curve in _transfinite_automatic_face_curves(m,face)
        push!(get!(edge_faces,curve,Int[]),face)
    end
    done=Set{Int}()
    chords=Vector{Vector{Int}}()
    for start in sort!(collect(keys(edge_faces)))
        start in done && continue
        push!(done,start)
        queue=[start];chord=Int[]
        while !isempty(queue)
            curve=popfirst!(queue)
            push!(chord,curve)
            for face in edge_faces[curve]
                opposite=_transfinite_automatic_opposite(m,face,curve)
                opposite===nothing && continue
                opposite in done && continue
                push!(queue,opposite);push!(done,opposite)
            end
        end
        length(chord)>=2 && push!(chords,chord)
    end
    # Every chord's target is graded before any attribute is written, so a
    # failure (a size callback error, say) leaves the model unchanged.
    averages=[sum(target_points,chord)/length(chord) for chord in chords]
    for (chord,average) in zip(chords,averages)
        n=trunc(Int,average+0.5)
        n==0 && (n=2)
        isodd(n) && (n+=1)
        for curve in chord
            m.meshing.transfinite_curves[curve]=
                (num_nodes=n,kind=:progression,coef=1.0,reversed=false)
        end
    end
    for face in faces
        curves=_transfinite_automatic_face_curves(m,face)
        counts=[get(m.meshing.transfinite_curves,c,nothing) for c in curves]
        any(isnothing,counts) && continue
        n=[c.num_nodes for c in counts]
        n[1]==n[3] && n[2]==n[4] || continue
        m.meshing.transfinite_surfaces[face]=(arrangement=:right,corners=Int[])
        recombine && (m.meshing.recombine[(2,face)]=45.0)
    end
    volumes=isempty(pairs) ? sort!(collect(keys(m.volumes))) :
        Int[t for (dimension,t) in pairs if dimension==3]
    for volume in volumes
        surfaces=_transfinite_automatic_volume_faces(m,volume)
        length(surfaces)==6 &&
            _transfinite_automatic_euler(m,surfaces)==2 &&
            all(s->haskey(m.meshing.transfinite_surfaces,s),surfaces) ||
            continue
        haskey(m.meshing.transfinite_volumes,volume) ||
            (m.meshing.transfinite_volumes[volume]=Int[])
    end
    return nothing
end

function _transfinite_automatic_volume_faces(m::GeoModel,volume::Int)
    out=Int[]
    for shell in get(m.volumes,volume,Int[])
        for s in get(m.surface_loops,shell,Int[])
            abs(s) in out || push!(out,abs(s))
        end
    end
    return out
end

# `gf->edges()` in boundary order (all loops), each curve once.
function _transfinite_automatic_face_curves(m::GeoModel,surface::Int)
    out=Int[]
    for loop in get(m.surfaces,surface,Int[]),c in get(m.loops,loop,Int[])
        abs(c) in out || push!(out,abs(c))
    end
    return out
end

# Upstream `quad_face_opposite_edge`: the one face curve sharing no endpoint.
function _transfinite_automatic_opposite(m::GeoModel,face::Int,curve::Int)
    curves=_transfinite_automatic_face_curves(m,face)
    length(curves)==4 && curve in curves || return nothing
    a,b=m.curves[curve]
    found=nothing
    for c in curves
        c==curve && continue
        x,y=m.curves[c]
        (x in (a,b) || y in (a,b)) && continue
        found===nothing || return nothing
        found=c
    end
    return found
end

# V - E + F of the volume's boundary closure (upstream `_eulerCharacteristic`).
function _transfinite_automatic_euler(m::GeoModel,surfaces)
    curves=Set{Int}();points=Set{Int}()
    for s in surfaces, c in _transfinite_automatic_face_curves(m,s)
        push!(curves,c);union!(points,m.curves[c])
    end
    return length(points)-length(curves)+length(surfaces)
end

function _transfinite_automatic_tangent(m::GeoModel,curve::Int,at_end::Bool,
                                        caller::AbstractString)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    t=at_end ? t1 : t0
    d=if _curve_type(m,curve)===:boundary_layer
        # A BoundaryLayerCurve has no CAD and no derivative; its points are
        # its extrusion's (`_model_curve_point`), differenced here. Every
        # other Curve evaluates its derivative, and an error there is real.
        h=(t1-t0)*1e-6
        p=_model_curve_point(m,curve,at_end ? t-h : t,caller)
        q=_model_curve_point(m,curve,at_end ? t : t+h,caller)
        [(q[k]-p[k])/h for k in 1:3]
    else
        model_derivative(m,1,curve,[t])
    end
    n=hypot(d[1],d[2],d[3])
    return n>0 ? (d[1]/n,d[2]/n,d[3]/n) : (0.0,0.0,0.0)
end

# Upstream `faceIsValidQuad`: four curves closing one loop, every corner
# tangent angle at most `threshold`.
function _transfinite_automatic_valid_quad(m::GeoModel,surface::Int,
                                           threshold::Float64,caller::AbstractString)
    curves=_transfinite_automatic_face_curves(m,surface)
    length(curves)==4 || return false
    ends=[m.curves[c] for c in curves]
    any(e->e[1]==e[2],ends) && return false
    loop=Int[ends[1][1],ends[1][2]];used=falses(4);used[1]=true
    while length(loop)<4
        k=findfirst(i->!used[i] && loop[end] in ends[i],1:4)
        k===nothing && return false
        used[k]=true
        push!(loop,ends[k][1]==loop[end] ? ends[k][2] : ends[k][1])
    end
    k=findfirst(!,used)
    Set(ends[k])==Set((loop[4],loop[1])) || return false
    threshold>0 || return true
    for i in 1:4
        v1=loop[i];v2=loop[mod1(i+1,4)];v3=loop[mod1(i+2,4)]
        t21=(0.0,0.0,0.0);t23=(0.0,0.0,0.0)
        for c in curves
            a,b=m.curves[c]
            if (a,b)==(v1,v2)
                t=_transfinite_automatic_tangent(m,c,true,caller);t21=(-t[1],-t[2],-t[3])
            elseif (a,b)==(v2,v1)
                t21=_transfinite_automatic_tangent(m,c,false,caller)
            elseif (a,b)==(v2,v3)
                t23=_transfinite_automatic_tangent(m,c,false,caller)
            elseif (a,b)==(v3,v2)
                t=_transfinite_automatic_tangent(m,c,true,caller);t23=(-t[1],-t[2],-t[3])
            end
        end
        cosine=clamp(t21[1]*t23[1]+t21[2]*t23[2]+t21[3]*t23[3],-1.0,1.0)
        acos(cosine)>threshold && return false
    end
    return true
end

# Upstream `meshGEdgeTargetNumberOfPoints`: the node count the curve's current
# 1-D meshing settings produce before point filtering.
function _transfinite_automatic_target_points(m::GeoModel,curve::Int,options,
                                              caller::AbstractString)
    spec=get(m.meshing.transfinite_curves,curve,nothing)
    spec===nothing ||
        return _flexible_transfinite_nodes(m,spec.num_nodes,curve,caller)
    a,b=m.curves[curve]
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    params=_model_curve_grade_params(m,curve,t0,t1,options,caller;
                                     _skip_filter=true)
    return length(params)
end

# Return the `DiscreteEntity` node/element record for `(dim, tag)` — the
# entity's own record for discrete entities, or an attachment record for native
# entities. A new attachment is published only after the insertion validates.
function _discrete_data(m::GeoModel,dim::Int,tag::Int,caller::AbstractString)
    record=get(m.discrete,(dim,tag),nothing)
    record!==nothing && return record
    _model_entity_known(m,dim,tag) || throw(ArgumentError(
        "$caller: unknown entity ($dim,$tag)"))
    return get(DiscreteEntity,m.meshing.attached,(dim,tag))
end

function _discrete_mesh_tag(value,caller::AbstractString,name::AbstractString)
    value isa Integer && !(value isa Bool) && value>=0 || throw(ArgumentError(
        "$caller: $name must be a non-negative mesh identifier"))
    return try
        UInt64(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: $name exceeds UInt64"))
    end
end

# `(key, record)` pairs over both discrete entities and native-entity
# attachments — the model-side counterpart of the API's
# `_discrete_mesh_records`.
function _discrete_mesh_records_model(m::GeoModel)
    pairs=Tuple{Tuple{Int,Int},DiscreteEntity}[]
    for (key,record) in m.discrete
        push!(pairs,(key,record))
    end
    for (key,record) in m.meshing.attached
        push!(pairs,(key,record))
    end
    return pairs
end

# Tag membership over record tag columns, consulted in order. A column whose
# tag range excludes the tag is skipped, and a column is hashed the first
# time a tag falls in its range, so a check costs one range scan per column
# instead of hashing every tag of the model.
function _record_tag_lookup(columns::Vector{Vector{UInt64}})
    ranges=NTuple{2,UInt64}[isempty(column) ? (typemax(UInt64),UInt64(0)) :
                            extrema(column) for column in columns]
    sets=Union{Nothing,Set{UInt64}}[nothing for _ in columns]
    highest=maximum(range->range[2],ranges;init=UInt64(0))
    return (columns=columns,ranges=ranges,sets=sets,highest=highest)
end

function _record_tag_lookup_has(lookup,tag::UInt64)
    tag>lookup.highest && return false
    for index in eachindex(lookup.columns)
        low,high=lookup.ranges[index]
        low<=tag<=high || continue
        set=lookup.sets[index]
        if set===nothing
            set=Set{UInt64}(lookup.columns[index])
            lookup.sets[index]=set
        end
        tag in set && return true
    end
    return false
end

"""
    add_discrete_nodes!(model, dim, tag, node_tags, coords, params=Float64[])

Append nodes to entity `(dim, tag)`, matching Gmsh's `mesh.addNodes`.
`node_tags` are unique, strictly positive identifiers; `coords` is flattened
x,y,z triples; `params` optionally carries `dim` parametric coordinates per
node. Duplicate tags update the existing node's coordinates. The entity must
exist — discrete entities use their own record, native entities a meshing
attachment.
"""
function add_discrete_nodes!(m::GeoModel,dim,tag,node_tags,coords,
                             params=Float64[])
    caller="add_discrete_nodes!"
    dimension=_dimension(dim,caller)
    t=_tag(tag,caller,dimension)
    (node_tags isa AbstractVector || node_tags isa Tuple) || throw(ArgumentError(
        "$caller: node_tags must be a vector or tuple"))
    (coords isa AbstractVector || coords isa Tuple) || throw(ArgumentError(
        "$caller: coords must be a flat vector or tuple of x,y,z triples"))
    tags=UInt64[_discrete_mesh_tag(t2,caller,"node_tags entry")
             for t2 in node_tags]
    length(coords)==3*length(tags) || throw(ArgumentError(
        "$caller: coords length $(length(coords)) is not 3×" *
        "$(length(tags)) node tags"))
    flat=Float64[_mesh_attr_finite(c,caller,"coords entry") for c in coords]
    pflat=Float64[]
    (params isa AbstractVector || params isa Tuple) || throw(ArgumentError(
        "$caller: params must be a flat vector or tuple"))
    if !isempty(params)
        length(params)==dimension*length(tags) || throw(ArgumentError(
            "$caller: params length $(length(params)) is not $dimension×" *
            "$(length(tags)) node tags"))
        pflat=Float64[_mesh_attr_finite(c,caller,"params entry")
                      for c in params]
    end
    # addNodes creates MEdgeVertex/MFaceVertex only for dimensions 1/2.
    # A Volume node remains a plain vertex even when three parameters were
    # supplied; retain the input validation before discarding those values.
    dimension==3 && empty!(pflat)
    record=_discrete_data(m,dimension,t,caller)
    requested=Set(tags)
    lowest,highest=isempty(tags) ? (typemax(UInt64),UInt64(0)) : extrema(tags)
    for (key,other) in _discrete_mesh_records_model(m)
        other===record && continue
        # A record whose tag range misses the requested one owns none of
        # them; the range scan is far cheaper than hashing every tag.
        isempty(other.node_tags) && continue
        low,high=extrema(other.node_tags)
        (high<lowest || low>highest) && continue
        for node_tag in other.node_tags
            node_tag in requested && throw(ArgumentError(
                "$caller: node tag $node_tag is already owned by entity $key"))
        end
    end
    old_count=length(record.node_tags)
    # The common first batch is already in row order. Repeated tags and
    # updates need a lookup so that the last supplied coordinates win.
    positions=if iszero(old_count) && length(requested)==length(tags)
        append!(record.node_tags,tags)
        nothing
    else
        rows=Dict(node=>index for (index,node) in enumerate(record.node_tags))
        for node in tags
            haskey(rows,node) && continue
            push!(record.node_tags,node)
            rows[node]=length(record.node_tags)
        end
        rows
    end
    total=length(record.node_tags)
    if total!=old_count
        sizehint!(record.node_native_params,total;shrink=false)
        coordinates=Matrix{Float64}(undef,3,total)
        coordinates[:,1:old_count]=record.node_coords
        record.node_coords=coordinates
    end
    parameter_dim=isempty(pflat) ? size(record.node_params,1) : dimension
    if total!=size(record.node_params,2) || parameter_dim!=size(record.node_params,1)
        parameters=zeros(parameter_dim,total)
        if parameter_dim==size(record.node_params,1)
            retained=min(old_count,size(record.node_params,2))
            parameters[:,1:retained]=record.node_params[:,1:retained]
        end
        record.node_params=parameters
    end
    for (index,node) in enumerate(tags)
        position=positions===nothing ? index : positions[node]
        record.node_coords[:,position]=@view flat[3index-2:3index]
        if !isempty(pflat)
            values=@view pflat[dimension*(index-1)+1:dimension*index]
            record.node_native_params[node]=values
            record.node_params[:,position]=values
        elseif position>old_count
            record.node_native_params[node]=NodeParameter()
        end
    end

    haskey(m.discrete,(dimension,t)) ||
        (m.meshing.attached[(dimension,t)]=record)
    return nothing
end

"""
    add_discrete_elements!(model, dim, tag, element_types, element_tags,
                           node_tags)

Append elements to entity `(dim, tag)`, matching Gmsh's `mesh.addElements`:
`element_types` lists MSH type numbers and `element_tags[i]`/`node_tags[i]`
the tag vector and flattened connectivity of block `i`. Every referenced node
must already exist in the model; nodes retain their owning entity, including
boundary nodes used by higher-dimensional elements. Element tags must be strictly
positive and unique across the model. A non-empty block must hold cells of the
entity's dimension: upstream rejects any other as the wrong type of element.
"""
function add_discrete_elements!(m::GeoModel,dim,tag,element_types,element_tags,
                                node_tags;_known_node_tags=())
    caller="add_discrete_elements!"
    dimension=_dimension(dim,caller)
    t=_tag(tag,caller,dimension)
    (element_types isa AbstractVector || element_types isa Tuple) ||
        throw(ArgumentError(
            "$caller: element_types must be a vector or tuple of MSH types"))
    (element_tags isa AbstractVector || element_tags isa Tuple) ||
        throw(ArgumentError(
            "$caller: element_tags must be a vector of tag vectors"))
    (node_tags isa AbstractVector || node_tags isa Tuple) || throw(ArgumentError(
        "$caller: node_tags must be a vector of flat connectivity vectors"))
    length(element_tags)==length(element_types) &&
        length(node_tags)==length(element_types) || throw(ArgumentError(
        "$caller: element_types, element_tags, and node_tags must have the " *
        "same block count"))
    record=_discrete_data(m,dimension,t,caller)
    staged=Tuple{Int32,UInt64,Vector{UInt64}}[]
    seen=Set{UInt64}()
    # The model's node and element tags, consulted without hashing every
    # record on each call (a batched import is otherwise quadratic): the
    # target record comes first, as a block's nodes are mostly its own.
    records=_discrete_mesh_records_model(m)
    order=sortperm([other===record ? 0 : 1 for (_,other) in records])
    known=_record_tag_lookup([records[index][2].node_tags for index in order])
    existing=_record_tag_lookup([records[index][2].element_tags for index in order])
    # API caches retain their dense geometry separately from mesh records.
    # A detached record edit may reference those already-published nodes without
    # creating mirror records or changing which entity owns the node.
    cached=nothing
    for block in eachindex(element_types)
        msh_type=_mesh_attr_positive_int(element_types[block],caller,
                                         "element_types entry")
        spec_nodes=try msh_num_nodes(msh_type) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "$caller: unknown MSH element type $msh_type"))
        end
        block_tags=element_tags[block]
        block_nodes=node_tags[block]
        (block_tags isa AbstractVector || block_tags isa Tuple) ||
            throw(ArgumentError(
                "$caller: element_tags[$block] must be a vector of tags"))
        (block_nodes isa AbstractVector || block_nodes isa Tuple) ||
            throw(ArgumentError(
                "$caller: node_tags[$block] must be a flat connectivity " *
                "vector"))
        length(block_nodes)==spec_nodes*length(block_tags) || throw(
            ArgumentError(
                "$caller: node_tags[$block] length $(length(block_nodes)) is " *
                "not $spec_nodes×$(length(block_tags)) element tags"))
        flat_nodes=UInt64[_discrete_mesh_tag(v,caller,"node_tags entry")
                       for v in block_nodes]
        for (element_index,raw_tag) in enumerate(block_tags)
            element_tag=_discrete_mesh_tag(raw_tag,caller,"element tag")
            (element_tag in seen || _record_tag_lookup_has(existing,element_tag)) &&
                throw(ArgumentError("$caller: duplicate element tag $element_tag"))
            push!(seen,element_tag)
            connectivity=flat_nodes[
                spec_nodes*(element_index-1)+1:spec_nodes*element_index]
            for node in connectivity
                _record_tag_lookup_has(known,node) && continue
                cached===nothing && (cached=Set{UInt64}(
                    _discrete_mesh_tag(cached_node,caller,"known node tag")
                    for cached_node in _known_node_tags))
                node in cached || throw(ArgumentError(
                    "$caller: element $element_tag references node $node " *
                    "which does not exist in the model"))
            end
            push!(staged,(Int32(msh_type),element_tag,connectivity))
        end
        # `_addElements` checks the block's family against the entity after
        # its nodes: points on Points, lines on Curves, triangles and
        # quadrangles on Surfaces, volume cells on Volumes.
        isempty(block_tags) || msh_dimension(msh_type)==dimension ||
            throw(ArgumentError(
                "$caller: wrong type of element for " *
                "$(("Point","Curve","Surface","Volume")[dimension+1]) $t " *
                "(MSH type $msh_type has dimension $(msh_dimension(msh_type)))"))
    end
    for (msh_type,element_tag,connectivity) in staged
        push!(record.element_types,msh_type)
        push!(record.element_tags,element_tag)
        push!(record.element_nodes,connectivity)
    end
    haskey(m.discrete,(dimension,t)) ||
        (m.meshing.attached[(dimension,t)]=record)
    return nothing
end

const _HOMOLOGY_KINDS=("Homology","Cohomology","Betti")

"""
    add_homology_request!(model; kind="Homology", domain_tags=Int[],
                          subdomain_tags=Int[], dims=Int[])

Queue a (co)homology computation request, matching Gmsh's
`mesh.addHomologyRequest`. `kind` is `"Homology"`, `"Cohomology"` or
`"Betti"` (ranks only, no stored chains); `domain_tags`/`subdomain_tags`
list physical-group tags and `dims` the chain dimensions to compute.
"""
function add_homology_request!(m::GeoModel;kind="Homology",domain_tags=Int[],
                               subdomain_tags=Int[],dims=Int[])
    caller="add_homology_request!"
    kind isa AbstractString || throw(ArgumentError(
        "$caller: kind must be a string"))
    String(kind) in _HOMOLOGY_KINDS || throw(ArgumentError(
        "$caller: kind must be \"Homology\", \"Cohomology\" or \"Betti\" " *
        "(got \"$kind\")"))
    domain=Int[_mesh_attr_positive_int(t,caller,"domain_tags entry")
               for t in domain_tags]
    subdomain=Int[_mesh_attr_positive_int(t,caller,"subdomain_tags entry")
                  for t in subdomain_tags]
    for t in Iterators.flatten((domain,subdomain))
        0<=t || throw(ArgumentError("$caller: entity tags must be non-negative"))
    end
    dimensions=Int[]
    for raw in dims
        value=_mesh_attr_positive_int(raw,caller,"dims entry")
        0<=value<=3 || throw(ArgumentError(
            "$caller: dims entry $value must be in 0:3"))
        push!(dimensions,value)
    end
    push!(m.meshing.homology_requests,
          (kind=String(kind),domain=domain,subdomain=subdomain,
           dims=dimensions))
    return nothing
end

"""Clear every queued homology request, matching `mesh.clearHomologyRequests`."""
function clear_homology_requests!(m::GeoModel)
    empty!(m.meshing.homology_requests)
    return nothing
end


# ────────────────────────────────────────────────────────────────────────────────
# Topology creation from discrete mesh data
# ────────────────────────────────────────────────────────────────────────────────

# Boundary-facet tables over the *corner* nodes of each fixed-node MSH type
# (1-based local positions). High-order types share their family's corners.
const _RECORD_FACET_FAMILIES = Dict{Symbol,Vector{NTuple{4,Int}}}(
    :pnt => [(1,-1,-1,-1)],
    :lin => [(1,-1,-1,-1),(2,-1,-1,-1)],
    :tri => [(1,2,-1,-1),(2,3,-1,-1),(3,1,-1,-1)],
    :qua => [(1,2,-1,-1),(2,3,-1,-1),(3,4,-1,-1),(4,1,-1,-1)],
    :tet => [(1,3,2,-1),(1,2,4,-1),(1,4,3,-1),(2,3,4,-1)],
    :hex => [(1,4,3,2),(5,6,7,8),(1,2,6,5),(2,3,7,6),(3,4,8,7),(4,1,5,8)],
    :pri => [(1,3,2,-1),(4,5,6,-1),(1,2,5,4),(2,3,6,5),(3,1,4,6)],
    :pyr => [(1,4,3,2),(1,2,5,-1),(2,3,5,-1),(3,4,5,-1),(4,1,5,-1)],
)

# Facets of one record cell: a vector of node-tag vectors, one per facet.
function _record_cell_facets(msh_type::Int,nodes::AbstractVector{UInt64})
    family=msh_family(msh_type)
    table=get(_RECORD_FACET_FAMILIES,family,nothing)
    table===nothing && return Vector{UInt64}[]
    facets=Vector{UInt64}[]
    for facet in table
        positions=Int[position for position in facet if position>0]
        all(position->position<=length(nodes),positions) || return Vector{UInt64}[]
        push!(facets,UInt64[nodes[position] for position in positions])
    end
    return facets
end

# Facet key invariant to node ordering within the facet.
_facet_key(facet::Vector{UInt64})=Tuple(sort(facet))

# Edge key for facet-adjacency grouping (shared `dim-2` features).
function _facet_subfacets(msh_type::Int,facet::Vector{UInt64})
    # Facet adjacency uses shared corner pairs for surface cells and shared
    # endpoints for segments; higher dims use shared edges of the facet.
    if length(facet)<=2
        return [Tuple(sort(facet[i:i])) for i in eachindex(facet)]
    end
    edges=NTuple{2,UInt64}[]
    n=length(facet)
    for i in 1:n
        a=facet[i];b=facet[mod1(i+1,n)]
        push!(edges,a<b ? (a,b) : (b,a))
    end
    return edges
end

# `(cells, cell_types)` pairs for every record element living on `dim`.
function _record_dim_cells(record::DiscreteEntity,dim::Int)
    cells=Vector{UInt64}[]
    for (i,msh_type) in enumerate(record.element_types)
        msh_dimension(msh_type)==dim || continue
        push!(cells,record.element_nodes[i])
    end
    return cells
end

# Nodes exclusively used by `owned` cells are removed from the record's node
# list and returned as a tag → coordinate/params table for migration.
function _record_extract_nodes!(record::DiscreteEntity,keep::Set{UInt64})
    migrated=Dict{UInt64,Tuple{Vector{Float64},Vector{Float64}}}()
    mask=trues(length(record.node_tags))
    for (i,tag) in enumerate(record.node_tags)
        tag in keep && continue
        mask[i]=false
        parameter=_model_mesh_node_parameters(record,i)
        migrated[tag]=(Vector{Float64}(record.node_coords[:,i]),
                       parameter===nothing ? Float64[] : copy(parameter))
        delete!(record.node_native_params,tag)
    end
    record.node_tags=record.node_tags[mask]
    record.node_coords=record.node_coords[:,mask]
    size(record.node_params,1)>0 &&
        (record.node_params=record.node_params[:,mask])
    return migrated
end

function _record_append_node!(record::DiscreteEntity,tag::UInt64,
                              coords::Vector{Float64},
                              params::AbstractVector{Float64})
    record.node_native_params[tag]=copy(params)
    push!(record.node_tags,tag)
    record.node_coords=hcat(record.node_coords,reshape(coords,3,1))
    if size(record.node_params,1)>0 || !isempty(params)
        width=max(size(record.node_params,1),length(params))
        if size(record.node_params,1)!=width
            grown=zeros(width,length(record.node_tags)-1)
            grown[1:size(record.node_params,1),:].=record.node_params
            record.node_params=grown
        end
        column=zeros(width)
        column[1:length(params)].=params
        record.node_params=hcat(record.node_params,column)
    end
    return nothing
end

# Append `tags` with their coordinates (columns of `coords`) and parameters
# in one step, as repeated `_record_append_node!` calls would: those grow the
# coordinate matrix by `hcat` per node, quadratic in a long chain or patch.
function _record_append_nodes!(record::DiscreteEntity,tags::AbstractVector{UInt64},
                               coords::AbstractMatrix{Float64},
                               params::AbstractVector{<:AbstractVector{Float64}})
    count=length(tags)
    count==0 && return nothing
    old=length(record.node_tags)
    for index in 1:count
        record.node_native_params[tags[index]]=copy(params[index])
    end
    append!(record.node_tags,tags)
    coordinates=Matrix{Float64}(undef,3,old+count)
    copyto!(view(coordinates,:,1:old),record.node_coords)
    copyto!(view(coordinates,:,old+1:old+count),coords)
    record.node_coords=coordinates
    rows=size(record.node_params,1)
    width=max(rows,maximum(length,params;init=0))
    if width>0
        parameters=zeros(width,old+count)
        rows>0 && (parameters[1:rows,1:old].=record.node_params)
        for index in 1:count
            values=params[index]
            parameters[1:length(values),old+index].=values
        end
        record.node_params=parameters
    end
    return nothing
end

# Parameter-free nodes at their `coords` positions, appended in one step.
function _record_append_coordinates!(record::DiscreteEntity,tags::Vector{UInt64},
                                     coords::Dict{UInt64,NTuple{3,Float64}})
    columns=Matrix{Float64}(undef,3,length(tags))
    for (column,tag) in enumerate(tags), axis in 1:3
        columns[axis,column]=coords[tag][axis]
    end
    _record_append_nodes!(record,tags,columns,[Float64[] for _ in tags])
    return nothing
end

function _record_append_element!(record::DiscreteEntity,msh_type::Int,
                                 element_tag::UInt64,nodes::Vector{UInt64})
    push!(record.element_types,Int32(msh_type))
    push!(record.element_tags,element_tag)
    push!(record.element_nodes,copy(nodes))
    return nothing
end

# Fresh element tag above every record and dense-cache tag in the model.
function _model_fresh_element_tag(m::GeoModel)
    result=UInt64(0)
    for (_,record) in _discrete_mesh_records_model(m)
        isempty(record.element_tags) ||
            (result=max(result,maximum(record.element_tags)))
    end
    result<typemax(UInt64) || throw(ArgumentError("discrete topology: element tag counter would wrap UInt64"))
    return result+UInt64(1)
end

# Fresh element tags for one topology pass, which numbers its new cells one
# after another: the first is `_model_fresh_element_tag` when first needed,
# and each later one follows the previous — the tag a rescan of every record
# after each insertion returned, without that per-cell scan. The counter
# holds 0 before the first tag and -1 once typemax(UInt64) is spent.
_model_element_tag_counter()=Ref{Int128}(0)

function _model_take_element_tag!(counter::Base.RefValue{Int128},m::GeoModel)
    iszero(counter[]) && (counter[]=Int128(_model_fresh_element_tag(m)))
    counter[]<0 && throw(ArgumentError(
        "discrete topology: element tag counter would wrap UInt64"))
    tag=UInt64(counter[])
    counter[]=tag==typemax(UInt64) ? Int128(-1) : counter[]+1
    return tag
end

# Chain boundary segments (node-tag pairs) into loops or open chains. Each
# entry is `(node sequence, closed)`.
function _chain_boundary_edges(edges::Vector{NTuple{2,UInt64}})
    incidence=Dict{UInt64,Vector{Int}}()
    for (i,(a,b)) in enumerate(edges)
        push!(get!(Vector{Int},incidence,a),i)
        push!(get!(Vector{Int},incidence,b),i)
    end
    used=falses(length(edges))
    chains=Tuple{Vector{UInt64},Bool}[]
    for start in eachindex(edges)
        used[start] && continue
        a,b=edges[start]
        chain=UInt64[a,b]
        used[start]=true
        while true
            last_node=chain[end]
            advanced=false
            for edge_index in get(incidence,last_node,Int[])
                used[edge_index] && continue
                u,v=edges[edge_index]
                used[edge_index]=true
                push!(chain,u==last_node ? v : u)
                advanced=true
                break
            end
            advanced || break
        end
        # The walk may have started mid-chain: extend the other direction too.
        while true
            first_node=chain[1]
            advanced=false
            for edge_index in get(incidence,first_node,Int[])
                used[edge_index] && continue
                u,v=edges[edge_index]
                used[edge_index]=true
                pushfirst!(chain,u==first_node ? v : u)
                advanced=true
                break
            end
            advanced || break
        end
        push!(chains,(chain,chain[1]==chain[end]))
    end
    return chains
end

# Group boundary facets into components joined by shared facet edges.
function _group_boundary_facets(facets::Vector{Vector{UInt64}})
    n=length(facets)
    n==0 && return Vector{Int}[]
    edge_owner=Dict{NTuple{2,UInt64},Vector{Int}}()
    for (i,facet) in enumerate(facets)
        count=length(facet)
        for k in 1:count
            a=facet[k];b=facet[mod1(k+1,count)]
            push!(get!(Vector{Int},edge_owner,a<b ? (a,b) : (b,a)),i)
        end
    end
    components=Vector{Int}[]
    seen=falses(n)
    for start in 1:n
        seen[start] && continue
        component=Int[]
        stack=[start];seen[start]=true
        while !isempty(stack)
            f=pop!(stack);push!(component,f)
            facet=facets[f]
            count=length(facet)
            for k in 1:count
                a=facet[k];b=facet[mod1(k+1,count)]
                for neighbor in get(edge_owner,a<b ? (a,b) : (b,a),Int[])
                    seen[neighbor] && continue
                    seen[neighbor]=true;push!(stack,neighbor)
                end
            end
        end
        push!(components,component)
    end
    return components
end

# Move `tags` out of `record`'s node table into `child`, preserving
# coordinates and parameters. Element connectivity still references the tags —
# record queries resolve node tags through the global record index.
function _record_migrate_nodes!(record::DiscreteEntity,child::DiscreteEntity,
                                tags::Set{UInt64})
    keep=setdiff(Set{UInt64}(record.node_tags),tags)
    migrated=_record_extract_nodes!(record,keep)
    moved=UInt64[tag for tag in sort!(collect(keys(migrated))) if tag in tags]
    coords=Matrix{Float64}(undef,3,length(moved))
    params=Vector{Vector{Float64}}(undef,length(moved))
    for (column,tag) in enumerate(moved)
        coordinates,parameters=migrated[tag]
        coords[:,column]=coordinates
        params[column]=parameters
    end
    _record_append_nodes!(child,moved,coords,params)
    return nothing
end

# Derive a boundary entity of dimension `dim-1` for `record` at `key`. Returns
# the child entity tag or `nothing` when no boundary exists.
function _record_derive_boundary!(m::GeoModel,dim::Int,tag::Int,
                                  record::DiscreteEntity,caller::AbstractString,
                                  next_element=_model_element_tag_counter())
    cells=_record_dim_cells(record,dim)
    isempty(cells) && return nothing
    element_index=0
    incidence=Dict{Any,Vector{Tuple{Int,Int}}}()
    typed_cells=Tuple{Int,Vector{UInt64}}[]
    for (i,msh_type) in enumerate(record.element_types)
        msh_dimension(msh_type)==dim || continue
        element_index+=1
        push!(typed_cells,(msh_type,record.element_nodes[i]))
        for (f,facet) in enumerate(
                _record_cell_facets(Int(msh_type),record.element_nodes[i]))
            push!(get!(Vector{Tuple{Int,Int}},incidence,
                       _facet_key(facet)),(element_index,f))
        end
    end
    boundary_facets=Tuple{Int,Int,Vector{UInt64}}[]
    for (key2,hits) in incidence
        length(hits)==1 || continue
        cell_index,facet_index=hits[1]
        msh_type,nodes=typed_cells[cell_index]
        facet=_record_cell_facets(msh_type,nodes)[facet_index]
        push!(boundary_facets,(msh_type,facet_index,facet))
    end
    if dim==1 && isempty(boundary_facets) && !isempty(cells)
        # A closed curve loop still gets a seam point (Gmsh semantics).
        node=cells[1][1]
        point_tag=add_discrete_entity!(m,0,0)
        point_record=m.discrete[(0,point_tag)]
        _record_migrate_nodes!(record,point_record,Set{UInt64}([node]))
        _record_append_element!(point_record,15,
            _model_take_element_tag!(next_element,m),UInt64[node])
        record.boundary=NTuple{2,Int}[(0,point_tag)]
        return nothing
    end
    isempty(boundary_facets) && return nothing
    if dim==1
        # Boundary facets of segments are endpoint nodes: each maximal
        # connected boundary-node cluster becomes a point entity.
        seen_nodes=Set{UInt64}()
        for (_,_,facet) in boundary_facets
            push!(seen_nodes,facet[1])
        end
        point_tags=Int[]
        for node in sort!(collect(seen_nodes))
            point_tag=add_discrete_entity!(m,0,0)
            point_record=m.discrete[(0,point_tag)]
            _record_migrate_nodes!(record,point_record,Set{UInt64}([node]))
            _record_append_element!(point_record,15,
                _model_take_element_tag!(next_element,m),UInt64[node])
            push!(point_tags,point_tag)
        end
        record.boundary=NTuple{2,Int}[(0,t) for t in point_tags]
        return nothing
    end
    if dim==2
        # Boundary edges chain into loops; each loop becomes one curve plus a
        # seam point (closed) or two endpoint points (open).
        edges=NTuple{2,UInt64}[]
        for (_,_,facet) in boundary_facets
            length(facet)==2 && push!(edges,(facet[1],facet[2]))
        end
        isempty(edges) && return nothing
        curve_tags=Int[]
        for (chain,closed) in _chain_boundary_edges(edges)
            curve_tag=add_discrete_entity!(m,1,0)
            curve_record=m.discrete[(1,curve_tag)]
            chain_nodes=Set{UInt64}(chain[1:end- (closed ? 1 : 0)])
            _record_migrate_nodes!(record,curve_record,chain_nodes)
            for k in 1:length(chain)-1
                _record_append_element!(curve_record,1,
                    _model_take_element_tag!(next_element,m),
                    UInt64[chain[k],chain[k+1]])
            end
            point_tags=Int[]
            endpoints=closed ? UInt64[chain[1]] : UInt64[chain[1],chain[end]]
            for node in endpoints
                point_tag=add_discrete_entity!(m,0,0)
                point_record=m.discrete[(0,point_tag)]
                _record_migrate_nodes!(curve_record,point_record,
                                       Set{UInt64}([node]))
                _record_append_element!(point_record,15,
                    _model_take_element_tag!(next_element,m),UInt64[node])
                push!(point_tags,point_tag)
            end
            curve_record.boundary=NTuple{2,Int}[(0,t) for t in point_tags]
            push!(curve_tags,curve_tag)
        end
        record.boundary=NTuple{2,Int}[(1,t) for t in curve_tags]
        return nothing
    end
    # dim==3: boundary faces group into components, each becoming a surface.
    facets=Vector{UInt64}[facet for (_,_,facet) in boundary_facets]
    facet_types=Int[msh_type for (msh_type,_,_) in boundary_facets]
    components=_group_boundary_facets(facets)
    surface_tags=Int[]
    for component in components
        surface_tag=add_discrete_entity!(m,2,0)
        surface_record=m.discrete[(2,surface_tag)]
        nodes=Set{UInt64}()
        for index in component
            union!(nodes,facets[index])
        end
        _record_migrate_nodes!(record,surface_record,nodes)
        for index in component
            facet=facets[index]
            child_type=length(facet)==3 ? 2 : 3
            _record_append_element!(surface_record,child_type,
                _model_take_element_tag!(next_element,m),facet)
        end
        push!(surface_tags,surface_tag)
    end
    record.boundary=NTuple{2,Int}[(2,t) for t in surface_tags]
    return nothing
end

"""
    create_topology!(model; make_simply_connected=true, export_discrete=true)

Create a boundary representation from discrete mesh data, matching Gmsh's
`mesh.createTopology`: discrete entities that carry elements but no declared
boundary derive boundary entities one dimension down (volumes → surfaces,
surfaces → boundary-loop curves plus seam points, curves → endpoint points).
New entities own their boundary elements and nodes; parent records keep
higher-dimensional connectivity referencing the migrated node tags.
`make_simply_connected` is accepted for Gmsh compatibility — splits of
non-simply-connected entities are not performed. `export_discrete` is
accepted; native CAD entities are retained.
"""
function create_topology!(m::GeoModel;make_simply_connected=true,
                          export_discrete=true)
    caller="create_topology!"
    make_simply_connected isa Bool || throw(ArgumentError(
        "$caller: make_simply_connected must be Bool"))
    export_discrete isa Bool || throw(ArgumentError(
        "$caller: export_discrete must be Bool"))
    # Gmsh's createTopologyFromMesh for first-order discrete meshes; other
    # element families keep the derivation below.
    _topo_supported(m) && return _create_topology_from_mesh!(m)
    next_element=_model_element_tag_counter()
    for dim in (3,2,1)
        for key in sort!(collect(keys(m.discrete)))
            key[1]==dim || continue
            record=m.discrete[key]
            isempty(record.boundary) || continue
            _record_derive_boundary!(m,dim,key[2],record,caller,next_element)
        end
    end
    return nothing
end

# Deduplicated edge set of a patch-boundary graph chained into open chains
# (starting and ending at multi-valent nodes, degree != 2) and closed loops.
# Returns `(chains, multivalent)` where each chain is `(node sequence, closed)`.
function _chain_boundary_graph(edges::Vector{NTuple{2,UInt64}})
    incidence=Dict{UInt64,Vector{Int}}()
    for (i,(a,b)) in enumerate(edges)
        push!(get!(Vector{Int},incidence,a),i)
        push!(get!(Vector{Int},incidence,b),i)
    end
    used=falses(length(edges))
    multivalent=Set{UInt64}()
    for (node,indices) in incidence
        length(indices)==2 || push!(multivalent,node)
    end
    chains=Tuple{Vector{UInt64},Bool}[]
    for start_node in sort!(collect(multivalent))
        for edge_index in incidence[start_node]
            used[edge_index] && continue
            used[edge_index]=true
            u,v=edges[edge_index]
            chain=UInt64[start_node,u==start_node ? v : u]
            while true
                last_node=chain[end]
                last_node in multivalent && break
                advanced=false
                for next_index in incidence[last_node]
                    used[next_index] && continue
                    used[next_index]=true
                    x,y=edges[next_index]
                    push!(chain,x==last_node ? y : x)
                    advanced=true
                    break
                end
                advanced || push!(multivalent,last_node)
                advanced || break
            end
            push!(chains,(chain,false))
        end
    end
    for start in eachindex(edges)
        used[start] && continue
        used[start]=true
        a,b=edges[start]
        chain=UInt64[a,b]
        while chain[end]!=chain[1]
            last_node=chain[end]
            advanced=false
            for next_index in incidence[last_node]
                used[next_index] && continue
                used[next_index]=true
                x,y=edges[next_index]
                push!(chain,x==last_node ? y : x)
                advanced=true
                break
            end
            advanced || break
        end
        push!(chains,(chain,chain[1]==chain[end]))
    end
    return chains,multivalent
end

# Unit normal of a 2D element from its corner coordinates (Newell for quads).
function _classify_normal(coords::Dict{UInt64,NTuple{3,Float64}},
                          corners::Vector{UInt64})
    normal=zeros(3)
    count=length(corners)
    for k in 1:count
        p=coords[corners[k]];q=coords[corners[mod1(k+1,count)]]
        normal[1]+=(p[2]-q[2])*(p[3]+q[3])
        normal[2]+=(p[3]-q[3])*(p[1]+q[1])
        normal[3]+=(p[1]-q[1])*(p[2]+q[2])
    end
    norm2=sqrt(normal[1]^2+normal[2]^2+normal[3]^2)
    norm2>0 || return normal
    return normal./norm2
end

# Corner node tags (first-order vertices) of a 2D element record entry.
_classify_corners(msh_type::Int,nodes::AbstractVector{UInt64})=
    nodes[1:min(length(nodes),msh_family(msh_type)===:qua ? 4 : 3)]

# Edges of a 2D element restricted to its corner polygon.
function _classify_edges(msh_type::Int,nodes::AbstractVector{UInt64})
    corners=_classify_corners(msh_type,nodes)
    count=length(corners)
    edges=NTuple{2,UInt64}[]
    for k in 1:count
        a=corners[k];b=corners[mod1(k+1,count)]
        push!(edges,a<b ? (a,b) : (b,a))
    end
    return edges
end

# Split each chain at interior nodes where the angle between consecutive
# boundary edges exceeds `curve_angle`; split nodes become open endpoints.
function _split_chains_by_angle(chains::Vector{Tuple{Vector{UInt64},Bool}},
                                coords::Dict{UInt64,NTuple{3,Float64}},
                                curve_angle::Float64)
    curve_angle>=pi && return chains
    result=Tuple{Vector{UInt64},Bool}[]
    for (chain,closed) in chains
        cuts=Int[]
        count=length(chain)-1
        for k in (closed ? 1 : 2):count
            previous=closed ? mod1(k-1,count) : k-1
            a=coords[chain[previous]];b=coords[chain[k]];c=coords[chain[k+1]]
            u=(b[1]-a[1],b[2]-a[2],b[3]-a[3])
            v=(c[1]-b[1],c[2]-b[2],c[3]-b[3])
            nu=sqrt(u[1]^2+u[2]^2+u[3]^2);nv=sqrt(v[1]^2+v[2]^2+v[3]^2)
            (nu>0 && nv>0) || continue
            cosine=clamp((u[1]*v[1]+u[2]*v[2]+u[3]*v[3])/(nu*nv),-1.0,1.0)
            acos(cosine)>curve_angle && push!(cuts,k)
        end
        if isempty(cuts)
            push!(result,(chain,closed))
            continue
        end
        if closed
            for i in eachindex(cuts)
                start=cuts[i];stop=cuts[mod1(i+1,length(cuts))]
                segment=stop>start ? chain[start:stop] :
                    vcat(chain[start:end-1],chain[1:stop])
                push!(result,(segment,false))
            end
        else
            start=1
            for cut in cuts
                push!(result,(chain[start:cut],false))
                start=cut
            end
            push!(result,(chain[start:end],false))
        end
    end
    return result
end

"""
    classify_surfaces!(model; angle, boundary, for_reparametrization,
                       curve_angle)

Classify the discrete surface mesh into patches whose adjacent elements meet
at a dihedral angle below `angle` (radians), matching Gmsh's
`mesh.classifySurfaces`. Every patch becomes a new discrete surface that keeps
its original element tags; each patch-boundary chain (interface or outer
boundary) becomes a discrete curve shared by the patches it borders; chain
endpoints and multi-valent nodes become discrete points owning their node.
Interior chain nodes migrate to their curve record and interior surface nodes
stay on their patch record. Chains split further where consecutive boundary
edges meet above `curve_angle`. Triangle patches retain boundary and
non-manifold edges even with `boundary=false`. With `for_reparametrization=true`,
triangulated shells are split into patches with exterior loops suitable for
surface charts. Source entities whose elements were fully redistributed are
removed.
"""
function classify_surfaces!(m::GeoModel;angle=40*pi/180,boundary=true,
                            for_reparametrization=false,curve_angle=pi)
    caller="classify_surfaces!"
    for (value,name) in ((angle,"angle"),(curve_angle,"curve_angle"))
        (value isa Real && !(value isa Bool) && isfinite(value)) ||
            throw(ArgumentError("$caller: $name must be a finite real number"))
    end
    boundary isa Bool || throw(ArgumentError("$caller: boundary must be Bool"))
    for_reparametrization isa Bool || throw(ArgumentError(
        "$caller: for_reparametrization must be Bool"))
    if _classify_faces_gmsh!(m, Float64(angle), boundary, Float64(curve_angle),
                             for_reparametrization)
        _cf_publish_new_elements!(m)
        _classify_republish_mesh!(m)
        return nothing
    end
    threshold=cos(Float64(angle))
    cut=Float64(curve_angle)

    coords=Dict{UInt64,NTuple{3,Float64}}()
    for (_,record) in _discrete_mesh_records_model(m)
        for column in eachindex(record.node_tags)
            coords[record.node_tags[column]]=
                (record.node_coords[1,column],record.node_coords[2,column],
                 record.node_coords[3,column])
        end
    end

    elements=Tuple{Tuple{Int,Int},Int,Int,Vector{UInt64}}[]
    records=Dict{Tuple{Int,Int},DiscreteEntity}()
    for (key,record) in _discrete_mesh_records_model(m)
        records[key]=record
        key[1]==2 || continue
        for index in eachindex(record.element_types)
            msh_dimension(record.element_types[index])==2 || continue
            nodes=record.element_nodes[index]
            corners=_classify_corners(Int(record.element_types[index]),nodes)
            all(haskey(coords,corner) for corner in corners) ||
                throw(ArgumentError(
                    "$caller: element $(record.element_tags[index]) " *
                    "references nodes without coordinates"))
            push!(elements,(key,index,Int(record.element_types[index]),nodes))
        end
    end
    isempty(elements) && return nothing

    normals=Vector{Vector{Float64}}(undef,length(elements))
    edge_owner=Dict{NTuple{2,UInt64},Vector{Int}}()
    for (i,(_,_,msh_type,nodes)) in enumerate(elements)
        corners=_classify_corners(msh_type,nodes)
        normals[i]=_classify_normal(coords,corners)
        for edge in _classify_edges(msh_type,nodes)
            push!(get!(Vector{Int},edge_owner,edge),i)
        end
    end

    parent=collect(eachindex(elements))
    function _find(x)
        while parent[x]!=x
            parent[x]=parent[parent[x]]
            x=parent[x]
        end
        return x
    end
    for owners in values(edge_owner)
        for i in 2:length(owners)
            a=_find(owners[1]);b=_find(owners[i])
            a==b && continue
            na=normals[owners[1]];nb=normals[owners[i]]
            dot=clamp(na[1]*nb[1]+na[2]*nb[2]+na[3]*nb[3],-1.0,1.0)
            dot>threshold && (parent[b]=a)
        end
    end

    patches=Dict{Int,Vector{Int}}()
    for i in eachindex(elements)
        push!(get!(Vector{Int},patches,_find(i)),i)
    end
    length(patches)<=1 && !boundary && return nothing
    patch_of=[_find(i) for i in eachindex(elements)]
    patch_ids=sort!(collect(keys(patches)))

    # Boundary edges of each patch: edges whose owner set differs from the
    # patch alone (outer boundary or patch interface).
    edge_patches=Dict{NTuple{2,UInt64},Set{Int}}()
    for (edge,owners) in edge_owner
        adjacent=Set{Int}(patch_of[i] for i in owners)
        for i in owners
            if length(owners)==1 || length(adjacent)>1
                push!(get!(Set{Int},edge_patches,edge),patch_of[i])
            end
        end
    end

    curves=NTuple{2,Int}[]
    curve_nodes=Dict{Int,Vector{UInt64}}()
    curve_patches=Dict{Int,Set{Int}}()
    point_of=Dict{UInt64,Int}()
    next_element=_model_element_tag_counter()
    if boundary
        graph_edges=collect(keys(edge_patches))
        chains,multivalent=_chain_boundary_graph(graph_edges)
        chains=_split_chains_by_angle(chains,coords,cut)
        for (chain,closed) in chains
            curve_tag=add_discrete_entity!(m,1,0)
            curve_record=m.discrete[(1,curve_tag)]
            involved=Set{Int}()
            for k in 1:length(chain)-1
                a,b=chain[k],chain[k+1]
                edge=a<b ? (a,b) : (b,a)
                union!(involved,get(edge_patches,edge,Set{Int}()))
                _record_append_element!(curve_record,1,
                    _model_take_element_tag!(next_element,m),UInt64[a,b])
            end
            interior=closed ? chain[1:end-1] : chain[2:end-1]
            curve_nodes[curve_tag]=UInt64[interior...]
            curve_patches[curve_tag]=involved
            endpoints=closed ? UInt64[chain[1]] : UInt64[chain[1],chain[end]]
            point_tags=Int[]
            for node in endpoints
                tag=get!(point_of,node) do
                    point_tag=add_discrete_entity!(m,0,0)
                    point_record=m.discrete[(0,point_tag)]
                    _record_append_element!(point_record,15,
                        _model_take_element_tag!(next_element,m),UInt64[node])
                    point_tag
                end
                push!(point_tags,tag)
            end
            curve_record.boundary=NTuple{2,Int}[(0,t) for t in point_tags]
            push!(curves,(1,curve_tag))
        end
    end

    # Node ownership: points > curves > patches. Interior nodes stay with
    # their patch; boundary chains own their interior nodes.
    point_nodes=Set{UInt64}(keys(point_of))
    curve_owner=Dict{UInt64,Int}()
    for (tag,nodes) in curve_nodes
        for node in nodes
            node in point_nodes || (curve_owner[node]=tag)
        end
    end

    new_surfaces=Dict{Int,DiscreteEntity}()
    source_keys=Set{Tuple{Int,Int}}()
    for patch in patch_ids
        surface_tag=add_discrete_entity!(m,2,0)
        new_surfaces[patch]=m.discrete[(2,surface_tag)]
    end
    for (i,(key,index,msh_type,nodes)) in enumerate(elements)
        patch=patch_of[i]
        source=records[key]
        target=new_surfaces[patch]
        push!(source_keys,key)
        _record_append_element!(target,msh_type,
            source.element_tags[index],nodes)
        source.element_types[index]=Int32(0)
    end
    for key in source_keys
        record=records[key]
        keep=findall(t->t!=0,record.element_types)
        record.element_types=record.element_types[keep]
        record.element_tags=record.element_tags[keep]
        record.element_nodes=record.element_nodes[keep]
    end

    surface_boundary=Dict{Int,Vector{Int}}(patch=>Int[] for patch in patch_ids)
    for (curve_tag,involved) in curve_patches
        for patch in involved
            push!(surface_boundary[patch],curve_tag)
        end
    end
    for patch in patch_ids
        record=new_surfaces[patch]
        record.boundary=NTuple{2,Int}[(1,t) for t in
                                      sort!(surface_boundary[patch])]
        interior=Set{UInt64}()
        for i in patches[patch]
            union!(interior,_classify_corners(elements[i][3],elements[i][4]))
            union!(interior,elements[i][4])
        end
        _record_append_coordinates!(record,UInt64[node for node in interior
            if !(node in point_nodes) && !haskey(curve_owner,node)],coords)
    end
    for (curve_tag,nodes) in curve_nodes
        _record_append_coordinates!(m.discrete[(1,curve_tag)],
            UInt64[node for node in nodes if haskey(curve_owner,node)],coords)
    end
    for (node,tag) in point_of
        record=m.discrete[(0,tag)]
        _record_append_node!(record,node,
            [coords[node][1],coords[node][2],coords[node][3]],Float64[])
    end

    # Sources emptied by the redistribution are dropped; attached records on
    # native entities are cleared, discrete entities are removed.
    stale=Tuple{Int,Int}[]
    for key in source_keys
        record=records[key]
        if haskey(m.meshing.attached,key)
            isempty(record.element_types) && delete!(m.meshing.attached,key)
        elseif isempty(record.element_types)
            push!(stale,key)
        else
            record.boundary=NTuple{2,Int}[]
        end
    end
    for key in stale
        boundary_entities=Tuple{Int,Int}[]
        haskey(m.discrete,key) || continue
        for entity in m.discrete[key].boundary
            push!(boundary_entities,entity)
        end
        delete!(m.discrete,key)
        for entity in boundary_entities
            _drop_unreferenced_discrete!(m,entity)
        end
    end
    _classify_republish_mesh!(m)
    return nothing
end

# Upstream `classifySurfaces` re-parents mesh vertices and elements between
# entities in place, so the retained mesh snapshot must observe the
# redistribution here: records rebuilt from the published classification
# otherwise resurrect emptied source records under their old ownership.
function _classify_republish_mesh!(m::GeoModel)
    authority=m.meshing.mesh_authority
    (authority===nothing || authority.mesh===nothing) && return nothing
    mesh=authority.mesh
    mesh isa MixedMesh || return nothing
    data=mesh.entity_data
    data===nothing && return nothing
    node_owner=Dict{UInt64,Tuple{Int,Int32}}()
    element_owner=Dict{UInt64,Tuple{Int,Int32}}()
    for (key,record) in _discrete_mesh_records_model(m)
        owner=(key[1],Int32(key[2]))
        for node_tag in record.node_tags
            node_owner[node_tag]=owner
        end
        for element_tag in record.element_tags
            element_owner[element_tag]=owner
        end
    end
    for row in eachindex(data.external_node_tags)
        owner=get(node_owner,data.external_node_tags[row],nothing)
        owner===nothing || (data.node_entities[row]=owner)
    end
    for bi in eachindex(data.external_element_tags)
        bi>length(mesh.blocks) && break
        block=mesh.blocks[bi]
        block isa Elements.SpecialElementBlock && continue
        dim=msh_dimension(block.msh)
        column=data.block_entities[bi]
        for (j,element_tag) in enumerate(data.external_element_tags[bi])
            owner=get(element_owner,element_tag,nothing)
            (owner===nothing || owner[1]!=dim) && continue
            column[j]=owner[2]
        end
        elementary=mesh.elementary_entities
        if elementary!==nothing && bi<=length(elementary)
            ecolumn=elementary[bi]
            for (j,element_tag) in enumerate(data.external_element_tags[bi])
                owner=get(element_owner,element_tag,nothing)
                (owner===nothing || owner[1]!=dim) && continue
                ecolumn[j]=owner[2]
            end
        end
    end
    live=Set{Tuple{Int,Int}}(key for (key,_) in _discrete_mesh_records_model(m))
    for key in collect(keys(data.entities))
        key in live || delete!(data.entities,key)
    end
    coordinates=nothing
    for (key,record) in _discrete_mesh_records_model(m)
        haskey(data.entities,key) && continue
        coordinates===nothing && (coordinates=_record_node_coordinates(m))
        bounds=_record_element_bbox(record,key[1],coordinates)
        # MSH4 lists a curve's end vertex negated (GModelIO_MSH4: "convention
        # that the end vertex is negative"), a closed curve's point twice.
        boundaries=Int32[]
        for (index,(_,t)) in enumerate(record.boundary)
            push!(boundaries,key[1]==1 && index==2 ? -Int32(abs(t)) : Int32(abs(t)))
        end
        groups=unique!(Int32[abs(g) for g in get(m.entity_physicals,key,Int[]) if g!=0])
        data.entities[key]=Elements._native_mixed_entity(key[1],key[2],bounds;
            physical_tags=groups,boundaries=boundaries)
    end
    return nothing
end

function _record_node_coordinates(m::GeoModel)
    coordinates=Dict{UInt64,NTuple{3,Float64}}()
    for (_,record) in _discrete_mesh_records_model(m)
        for (index,tag) in enumerate(record.node_tags)
            coordinates[tag]=(record.node_coords[1,index],record.node_coords[2,index],
                              record.node_coords[3,index])
        end
    end
    return coordinates
end

# GEntity::bounds of a discrete entity: the box of its elements' nodes,
# boundary nodes included (Gmsh writes 0 0 0 1 1 0 for a classified unit
# square, whose own nodes are all interior); the owned nodes otherwise.
function _record_element_bbox(record::DiscreteEntity,dim::Int,coordinates)
    dim==0 && return _record_entity_bbox(record,dim)
    low=[Inf,Inf,Inf];high=[-Inf,-Inf,-Inf]
    for nodes in record.element_nodes, node in nodes
        point=get(coordinates,node,nothing)
        point===nothing && continue
        for axis in 1:3
            low[axis]=min(low[axis],point[axis]);high[axis]=max(high[axis],point[axis])
        end
    end
    isfinite(low[1]) || return _record_entity_bbox(record,dim)
    return (low[1],low[2],low[3],high[1],high[2],high[3])
end

# Bounding box of a record's owned nodes; empty records keep a degenerate box.
function _record_entity_bbox(record::DiscreteEntity,dim::Int)
    if dim==0 || isempty(record.node_tags)
        point=isempty(record.node_tags) ? (0.0,0.0,0.0) :
            (record.node_coords[1,1],record.node_coords[2,1],
             record.node_coords[3,1])
        return ntuple(i->point[mod1(i,3)],6)
    end
    return ntuple(6) do i
        axis=mod1(i,3)
        values=view(record.node_coords,axis,:)
        i<=3 ? minimum(values) : maximum(values)
    end
end

# Delete a discrete entity when no remaining entity lists it as a boundary;
# recurse into its own boundary so orphaned chains clean up fully.
function _drop_unreferenced_discrete!(m::GeoModel,key::Tuple{Int,Int})
    key=(key[1],abs(key[2]))
    haskey(m.discrete,key) || return nothing
    for (_,record) in m.discrete
        any(entry->entry[1]==key[1] && abs(entry[2])==key[2],
            record.boundary) && return nothing
    end
    children=Tuple{Int,Int}[(entity[1],abs(entity[2]))
                          for entity in m.discrete[key].boundary]
    delete!(m.discrete,key)
    for child in children
        _drop_unreferenced_discrete!(m,child)
    end
    return nothing
end

# ---- create_geometry ------------------------------------------------------
#
# Gmsh's `mesh.createGeometry` computes a parametrization for discrete
# entities so value/parametrization queries and remeshing work. Tessella
# captures discrete Curve geometry separately from original mesh-vertex parameters and
# discrete surfaces by projection onto their least-squares (PCA) plane; the
# resulting per-node parameters are stored on the entity record — on
# `node_params` for nodes the record owns and on `aux_params` for nodes owned
# by boundary entities, mirroring Gmsh's per-entity node parameter storage.

# Node-tag → coordinate lookup across every record of the model.
function _model_record_node_coords(m::GeoModel)
    coords=Dict{UInt64,NTuple{3,Float64}}()
    for (_,record) in _discrete_mesh_records_model(m)
        for column in eachindex(record.node_tags)
            coords[record.node_tags[column]]=
                (record.node_coords[1,column],record.node_coords[2,column],
                 record.node_coords[3,column])
        end
    end
    return coords
end

# Every node tag referenced by `record`'s elements of dimension `dim`.
function _record_referenced_nodes(record::DiscreteEntity,dim::Int)
    tags=Set{UInt64}()
    for (index,msh_type) in enumerate(record.element_types)
        msh_dimension(msh_type)==dim || continue
        union!(tags,record.element_nodes[index])
    end
    return sort!(collect(tags))
end

# Store `params` for `node` on `target` — into `node_params` when the record
# owns the node, into `aux_params` when a boundary entity owns it. `columns`
# maps each owned node to its first column; without it the column is found
# by a scan of the record's nodes.
function _record_store_param!(m::GeoModel,target::DiscreteEntity,dim::Int,
                              node::UInt64,params::Vector{Float64},
                              caller::AbstractString;columns=nothing)
    column=columns===nothing ? findfirst(==(node),target.node_tags) :
        get(columns,node,nothing)
    if column===nothing
        target.aux_params[node]=params
        return nothing
    end
    if size(target.node_params,1)!=dim
        grown=zeros(dim,length(target.node_tags))
        rows=size(target.node_params,1)
        rows>0 && (grown[1:min(rows,dim),:].=target.node_params[1:min(rows,dim),:])
        target.node_params=grown
    end
    target.node_params[:,column].=params
    return nothing
end

# Whether neighbouring elements of a surface stay apart when seen along `axis`:
# none is seen edge-on, and two with a common edge lie on either side of it.
function _discrete_surface_one_to_one(record::DiscreteEntity,
                                      coords::Dict{UInt64,NTuple{3,Float64}},axis)
    sides=Dict{NTuple{2,UInt64},NTuple{2,Int}}()
    for (msh_type,nodes) in zip(record.element_types,record.element_nodes)
        msh_dimension(msh_type)==2 || continue
        corners=_classify_corners(Int(msh_type),nodes)
        normal=_classify_normal(coords,corners)
        height=normal[1]*axis[1]+normal[2]*axis[2]+normal[3]*axis[3]
        abs(height)>1e-8 || return false
        for (k,a) in enumerate(corners)
            b=corners[mod1(k+1,length(corners))]
            uses,balance=get(sides,minmax(a,b),(0,0))
            sides[minmax(a,b)]=(uses+1,balance+((a<b)==(height>0) ? 1 : -1))
        end
    end
    return all(((uses,balance),)->uses==1 || (uses==2 && balance==0),values(sides))
end

# Why the harmonic map refuses the triangles of a surface, in Gmsh's words, or
# "". The corners of triangles of any order count, and other elements do not.
function _discrete_surface_map_error(record::DiscreteEntity,
                                     coords::Dict{UInt64,NTuple{3,Float64}})
    triangles=NTuple{3,UInt64}[(nodes[1],nodes[2],nodes[3])
        for (msh_type,nodes) in zip(record.element_types,record.element_nodes)
        if msh_family(msh_type)===:tri]
    isempty(triangles) && return ""
    all(node->haskey(coords,node),Iterators.flatten(triangles)) || return ""
    return last(_discrete_face_compute_parametrization(triangles,coords))
end

# Least-squares-plane parametrization of a discrete surface record. Returns
# why there is none, or "".
function _parametrize_discrete_surface!(m::GeoModel,record::DiscreteEntity,
                                        coords::Dict{UInt64,NTuple{3,Float64}},
                                        caller::AbstractString)
    tags=_record_referenced_nodes(record,2)
    isempty(tags) && return ""
    for node in tags
        haskey(coords,node) || throw(ArgumentError(
            "$caller: node $node has no coordinates"))
    end
    centroid=[0.0,0.0,0.0]
    for node in tags
        point=coords[node]
        centroid[1]+=point[1];centroid[2]+=point[2];centroid[3]+=point[3]
    end
    centroid./=length(tags)
    covariance=zeros(3,3)
    for node in tags
        point=coords[node]
        delta=[point[1]-centroid[1],point[2]-centroid[2],point[3]-centroid[3]]
        for i in 1:3,j in 1:3
            covariance[i,j]+=delta[i]*delta[j]
        end
    end
    factorization=eigen(Symmetric(covariance))
    order=sortperm(factorization.values;rev=true)
    first_axis=factorization.vectors[:,order[1]]
    second_axis=factorization.vectors[:,order[2]]
    _discrete_surface_one_to_one(record,coords,factorization.vectors[:,order[3]]) ||
        return "the elements do not project one to one onto a plane"
    # One column lookup per node: a scan per node was quadratic in the patch.
    columns=Dict{UInt64,Int}()
    for (column,node) in enumerate(record.node_tags)
        haskey(columns,node) || (columns[node]=column)
    end
    for node in tags
        point=coords[node]
        delta=(point[1]-centroid[1],point[2]-centroid[2],point[3]-centroid[3])
        u=delta[1]*first_axis[1]+delta[2]*first_axis[2]+delta[3]*first_axis[3]
        v=delta[1]*second_axis[1]+delta[2]*second_axis[2]+
          delta[3]*second_axis[3]
        _record_store_param!(m,record,2,node,[u,v],caller;columns)
    end
    record.geometry_parametrized=true
    return ""
end

"""
    create_geometry!(model, dim_tags=nothing)

Compute a parametrization for discrete entities (all discrete entities when
`dim_tags` is `nothing`), matching Gmsh's `mesh.createGeometry`. Discrete
curves retain a separate piecewise geometry snapshot with integer segment
parameters; discrete surfaces get `discreteFace::createGeometry`'s harmonic
(or, for a flat patch, mean-plane) parametrization, stored apart from the mesh
in `surface_geometry` (see `ModelDiscreteFaceParam.jl`). The nodes' parameters
are also recorded on the record (`node_params`, and `aux_params` for nodes
owned by boundary entities). A surface without 3-node triangles gets the
parameters of its least-squares plane, unless neighbouring elements overlap there.

An error names the surfaces that have no parametrization, such as a closed one
or one with three triangles on an edge. `classify_surfaces!` can divide them.
They keep their mesh, and the other entities still get their geometry.
"""
function create_geometry!(m::GeoModel,dim_tags=nothing)
    caller="create_geometry!"
    targets=Tuple{Int,Int}[]
    if dim_tags===nothing
        for key in sort!(collect(keys(m.discrete)))
            key[1] in (1,2) && push!(targets,key)
        end
    else
        (dim_tags isa AbstractVector || dim_tags isa Tuple) ||
            throw(ArgumentError("$caller: dim_tags must be a vector or tuple"))
        for entry in dim_tags
            (entry isa Tuple || entry isa Pair ||
             (entry isa AbstractVector && length(entry)==2)) &&
                length(entry)==2 || throw(ArgumentError(
                    "$caller: dim_tags entries must be (dim, tag) pairs"))
            dimension=Int(first(entry));tag=Int(last(entry))
            dimension in (1,2) || throw(ArgumentError(
                "$caller: only curve and surface entities can be parametrized"))
            haskey(m.discrete,(dimension,tag)) || throw(ArgumentError(
                "$caller: unknown discrete entity ($dimension,$tag)"))
            push!(targets,(dimension,tag))
        end
    end
    isempty(targets) && return nothing
    coords,owners=_model_discrete_curve_sources(m,caller)
    discrete=deepcopy(m.discrete)
    geometry=copy(m.curve_geometry)
    surface_geometry=copy(m.surface_geometry)
    failed=String[]
    for (dimension,tag) in targets
        record=discrete[(dimension,tag)]
        if dimension==1
            snapshot,boundary=_model_discrete_curve_geometry_plan(
                m,tag,record,coords,owners,caller)
            if snapshot!==nothing
                geometry[tag]=snapshot
                record.boundary=boundary
                record.geometry_parametrized=true
            end
        else
            # discreteFace::createGeometry (ModelDiscreteFaceParam.jl). It
            # maps 3-node triangles; other surfaces have their plane.
            param=_discrete_face_create_geometry(record,coords)
            if param===nothing
                reason=_discrete_surface_map_error(record,coords)
                isempty(reason) &&
                    (reason=_parametrize_discrete_surface!(m,record,coords,caller))
                isempty(reason) || push!(failed,"Surface $tag: $reason")
            else
                surface_geometry[tag]=(discrete_surface=true,param=param)
                column=Dict(node=>index for (index,node) in enumerate(record.node_tags))
                record.node_params=zeros(2,length(record.node_tags))
                for (index,node) in enumerate(param.node_tags)
                    uv=Float64[param.uv[index][1],param.uv[index][2]]
                    position=get(column,node,0)
                    position==0 ? (record.aux_params[node]=uv) :
                        (record.node_params[:,position].=uv)
                end
                record.geometry_parametrized=true
            end
        end
    end
    m.discrete=discrete
    m.curve_geometry=geometry
    m.surface_geometry=surface_geometry
    isempty(failed) || throw(ArgumentError("$caller: "*join(failed,"; ")*
        ". Classify such surfaces into patches first"))
    return nothing
end

# ---- parametrized discrete-surface remesh ----------------------------------
#
# Upstream `discreteFace::mesh` forwards to the ordinary face mesher once
# `createGeometry` populated `_param`, so a parametrized patch is remeshed
# against the boundary products emitted in that generation. Tessella keeps
# the retained element set for un-parametrized records; a parametrized
# record is re-embedded on the same least-squares (u,v) frame
# `create_geometry!` computed and triangulated with its boundary chains as
# constrained loops — the only transport that places every actual
# Curve/Point vertex inside the patch product, which a Region's PLC
# assembly requires. Interior-owned vertices stay embedded; the retained
# reference elements only fix winding (the frame's e1×e2 sign is data
# dependent).
#
# `boundary`/`interior` are actual vertex coordinates; `loops` indexes
# `boundary` as closed rings and `interior_edges` indexes
# `vcat(boundary, interior)` with the retained triangulation's incidence.
# Returns triangle triples indexing `vcat(boundary, interior)`, or `nothing`
# when the patch cannot be embedded — the caller keeps the retained
# elements so the strict Region certificate still reports the exact
# missing identity.
function _model_parametrized_discrete_surface_remesh(
    frame_coords::AbstractVector{NTuple{3,Float64}},
    boundary::AbstractVector{NTuple{3,Float64}},
    loops::AbstractVector{<:AbstractVector{Int32}},
    interior::AbstractVector{NTuple{3,Float64}},
    interior_edges::AbstractVector{NTuple{2,Int32}},
    reference::AbstractVector{NTuple{3,NTuple{3,Float64}}},
    expected_components::Int)
    length(frame_coords)>=3 || return nothing
    isempty(boundary) && return nothing
    center=(0.0,0.0,0.0)
    for point in frame_coords
        center=center.+point
    end
    center=center./length(frame_coords)
    covariance=zeros(3,3)
    for point in frame_coords
        delta=(point[1]-center[1],point[2]-center[2],point[3]-center[3])
        for i in 1:3,j in 1:3
            covariance[i,j]+=delta[i]*delta[j]
        end
    end
    factorization=eigen(Symmetric(covariance))
    order=sortperm(factorization.values;rev=true)
    first_axis=factorization.vectors[:,order[1]]
    second_axis=factorization.vectors[:,order[2]]
    project(point)=((point[1]-center[1])*first_axis[1]+
                    (point[2]-center[2])*first_axis[2]+
                    (point[3]-center[3])*first_axis[3],
                    (point[1]-center[1])*second_axis[1]+
                    (point[2]-center[2])*second_axis[2]+
                    (point[3]-center[3])*second_axis[3])
    # Planar patches embed on the least-squares frame directly. A produced
    # set must also be 3-D clean: a folded projection can still yield a
    # valid 2-D triangulation whose flat triangles pierce each other, which
    # no downstream PLC admission can repair.
    points=NTuple{3,Float64}[boundary...;interior...]
    triangles=_model_plane_domain_remesh(boundary,loops,interior,project,reference)
    if triangles!==nothing
        comp=_model_remesh_component_count(triangles)
        sx=_model_remesh_self_intersects(triangles,points)
        comp==expected_components && !sx && return triangles
    end
    # Folded projections (cylindrical patches) fall back to a polygon-domain
    # harmonic embedding over the retained triangulation's own incidence.
    triangles=_model_polygon_domain_remesh(
        boundary,loops,interior,interior_edges,project,reference)
    if triangles!==nothing
        comp=_model_remesh_component_count(triangles)
        sx=_model_remesh_self_intersects(triangles,points)
        comp==expected_components && !sx && return triangles
    end
    return nothing
end

# A produced patch must remain a locally flat, non-piercing triangulation
# of the same vertex set — the same improper-intersection certificate the
# Region PLC admission applies to the merged boundary.
function _model_remesh_self_intersects(triangles,points)
    isempty(triangles) && return false
    coords=Matrix{Float64}(undef,3,length(points))
    for (index,point) in enumerate(points),axis in 1:3
        coords[axis,index]=point[axis]
    end
    tris=Matrix{Int32}(undef,3,length(triangles))
    for (column,tri) in enumerate(triangles),slot in 1:3
        tris[slot,column]=tri[slot]
    end
    pair=_plc_self_intersection3(Mesh(coords;tris=tris))
    return pair!==nothing
end

# Connected components of a produced triangle list under shared-edge
# adjacency. A correct remesh keeps the retained patch's component count;
# a folded embedding that severs or invents regions is rejected so the
# caller keeps the retained elements.
function _model_remesh_component_count(triangles)
    isempty(triangles) && return 0
    edge_tris=Dict{NTuple{2,Int32},Vector{Int32}}()
    for (cell,tri) in enumerate(triangles)
        for (a,b) in ((tri[1],tri[2]),(tri[2],tri[3]),(tri[3],tri[1]))
            key=a<b ? (a,b) : (b,a)
            push!(get!(()->Int32[],edge_tris,key),Int32(cell))
        end
    end
    seen=falses(length(triangles));count=0
    for cell in eachindex(triangles)
        seen[cell] && continue
        count+=1
        stack=Int32[cell];seen[cell]=true
        while !isempty(stack)
            tri=triangles[pop!(stack)]
            for (a,b) in ((tri[1],tri[2]),(tri[2],tri[3]),(tri[3],tri[1]))
                key=a<b ? (a,b) : (b,a)
                for neighbor in edge_tris[key]
                    seen[neighbor] || (seen[neighbor]=true;push!(stack,neighbor))
                end
            end
        end
    end
    return count
end

# Triangulate `vcat(boundary, interior)` in a supplied (u,v) embedding with
# the boundary loops as constrained segments. Returns the produced
# triangles in the caller's index space, or `nothing` on any failure.
function _model_embedded_domain_remesh(
    xs::Vector{Float64},ys::Vector{Float64},
    segments::Vector{NTuple{2,Int32}},boundary_count::Int)
    embedded=try
        triangulation=constrained_delaunay(xs,ys,segments)
        interior_mask=classify_interior(triangulation)
        to_mesh(triangulation;interior=interior_mask)
    catch error
        error isa InterruptException && rethrow()
        return nothing
    end
    size(embedded.tris,2)>0 ||
        (return nothing)
    # `dedup_points` canonicalizes signed zeros; match that for the lookup.
    canon(value)=value==0.0 ? 0.0 : value
    index=Dict{NTuple{2,Float64},Int32}()
    # Interior entries first so a projected coincidence resolves to the
    # boundary vertex — the Curve/Point node is the one the PLC must carry.
    for i in boundary_count+1:length(xs)
        index[(canon(xs[i]),canon(ys[i]))]=Int32(i)
    end
    for i in 1:boundary_count
        index[(canon(xs[i]),canon(ys[i]))]=Int32(i)
    end
    triangles=NTuple{3,Int32}[]
    sizehint!(triangles,size(embedded.tris,2))
    for column in axes(embedded.tris,2)
        tri=ntuple(3) do slot
            row=embedded.tris[slot,column]
            get(index,(canon(embedded.coords[1,row]),
                       canon(embedded.coords[2,row])),Int32(0))
        end
        all(!iszero,tri) || return nothing
        push!(triangles,tri)
    end
    return triangles
end

function _model_loop_segments(loops)
    segments=NTuple{2,Int32}[]
    for loop in loops,index in eachindex(loop)
        push!(segments,(loop[index],loop[mod1(index+1,length(loop))]))
    end
    return segments
end

function _model_plane_domain_remesh(boundary,loops,interior,project,reference)
    points=NTuple{3,Float64}[boundary...;interior...]
    xs=Vector{Float64}(undef,length(points))
    ys=Vector{Float64}(undef,length(points))
    for (index,point) in enumerate(points)
        xs[index],ys[index]=project(point)
    end
    # A folded projection merges distinct vertices into one (u,v) — the
    # `dedup_points` weld inside `constrained_delaunay` would silently
    # triangulate the collapsed set and produce triangles that pierce the
    # real patch. Detect the fold here so the caller falls back to the
    # polygon-domain embedding instead.
    seen=Dict{NTuple{2,Float64},Int}()
    for index in eachindex(points)
        key=(xs[index]==0.0 ? 0.0 : xs[index], ys[index]==0.0 ? 0.0 : ys[index])
        previous=get(seen,key,0)
        previous!=0 && points[previous]!=points[index] &&
            (return nothing)
        seen[key]=index
    end
    triangles=_model_embedded_domain_remesh(
        xs,ys,_model_loop_segments(loops),length(boundary))
    triangles===nothing && return nothing
    _model_remesh_orientation(triangles,points,reference)<0 &&
        (triangles=[(tri[1],tri[3],tri[2]) for tri in triangles])
    return triangles
end

# Pick the produced winding by the reference triangulation's normals: every
# produced triangle votes against the retained triangle nearest its
# centroid. Valid for folded patches where a projected signed area has no
# meaningful orientation.
function _model_remesh_orientation(triangles,points,reference)
    isempty(reference) && return 1
    centers=NTuple{3,Float64}[]
    normals=NTuple{3,Float64}[]
    sizehint!(centers,length(reference));sizehint!(normals,length(reference))
    for (a,b,c) in reference
        push!(centers,(a.+b.+c)./3)
        push!(normals,_model_cross3(b.-a,c.-a))
    end
    grid=_model_remesh_center_grid(centers)
    score=0.0
    for tri in triangles
        p,q,r=points[tri[1]],points[tri[2]],points[tri[3]]
        normal=_model_cross3(q.-p,r.-p)
        best=_model_remesh_nearest_center(grid,centers,(p.+q.+r)./3)
        score+=normal[1]*normals[best][1]+normal[2]*normals[best][2]+
               normal[3]*normals[best][3]
    end
    return score<0.0 ? -1 : 1
end

# Uniform buckets over the reference centres, about one per centre: the vote
# above asked every centre for every produced triangle, quadratic in the
# patch. A query visits rings of buckets around its own and stops once no
# unvisited bucket can hold a centre as close as the best one, so it returns
# the first nearest index, as the scan did.
function _model_remesh_center_grid(centers::Vector{NTuple{3,Float64}})
    lo=(Inf,Inf,Inf);hi=(-Inf,-Inf,-Inf)
    for center in centers
        lo=min.(lo,center);hi=max.(hi,center)
    end
    spans=hi.-lo
    active=count(>(0.0),spans)
    per_axis=active==0 ? 1 : max(1,round(Int,length(centers)^(1/active)))
    dims=ntuple(axis->spans[axis]>0 ? per_axis : 1,3)
    width=ntuple(axis->spans[axis]>0 ? spans[axis]/dims[axis] : 0.0,3)
    # Coordinates and bucket bounds round differently: an unvisited centre
    # may lie this much inside a bound.
    slack=16*eps(Float64)*(maximum(abs,lo)+maximum(abs,hi))
    grid=(lo=lo,width=width,dims=dims,slack=slack,start=Int[],items=Int32[])
    cells=prod(dims)
    start=zeros(Int,cells+1)
    for center in centers
        start[_model_remesh_grid_index(grid,_model_remesh_grid_cell(grid,center))+1]+=1
    end
    start[1]=1
    for cell in 1:cells
        start[cell+1]+=start[cell]
    end
    items=Vector{Int32}(undef,length(centers))
    fill_at=start[1:cells]
    for (index,center) in enumerate(centers)
        cell=_model_remesh_grid_index(grid,_model_remesh_grid_cell(grid,center))
        items[fill_at[cell]]=Int32(index);fill_at[cell]+=1
    end
    return (lo=lo,width=width,dims=dims,slack=slack,start=start,items=items)
end

@inline function _model_remesh_grid_cell(grid,point)
    return ntuple(3) do axis
        grid.width[axis]>0 ? clamp(floor(Int,(point[axis]-grid.lo[axis])/
            grid.width[axis])+1,1,grid.dims[axis]) : 1
    end
end

@inline _model_remesh_grid_index(grid,cell)=
    cell[1]+(cell[2]-1)*grid.dims[1]+(cell[3]-1)*grid.dims[1]*grid.dims[2]

function _model_remesh_nearest_center(grid,centers,query)
    home=_model_remesh_grid_cell(grid,query)
    slack=grid.slack+16*eps(Float64)*maximum(abs,query)
    best=0;distance=Inf
    work=0
    for ring in 0:maximum(grid.dims)
        lower=max.(home.-ring,1);upper=min.(home.+ring,grid.dims)
        # Far from every centre the rings visit more buckets than there are
        # centres: the scan is then the cheaper exact answer.
        work+=prod(upper.-lower.+1)
        work>length(centers) && return _model_remesh_scan_nearest(centers,query)
        for k in lower[3]:upper[3],j in lower[2]:upper[2],i in lower[1]:upper[1]
            max(abs(i-home[1]),abs(j-home[2]),abs(k-home[3]))==ring || continue
            cell=_model_remesh_grid_index(grid,(i,j,k))
            for slot in grid.start[cell]:grid.start[cell+1]-1
                index=Int(grid.items[slot]);center=centers[index]
                d=(center[1]-query[1])^2+(center[2]-query[2])^2+(center[3]-query[3])^2
                (d<distance || (d==distance && index<best)) && (distance=d;best=index)
            end
        end
        # A centre outside the visited block lies beyond one of its faces;
        # a face on the grid boundary has none beyond it.
        gap=Inf
        for axis in 1:3
            grid.width[axis]>0 || continue
            lower[axis]>1 &&
                (gap=min(gap,query[axis]-(grid.lo[axis]+(lower[axis]-1)*grid.width[axis])))
            upper[axis]<grid.dims[axis] &&
                (gap=min(gap,grid.lo[axis]+upper[axis]*grid.width[axis]-query[axis]))
        end
        gap==Inf && break
        gap-=slack
        best!=0 && gap>0 && distance<gap*gap && break
    end
    # The scan started from the first centre: no finite distance keeps it.
    return best==0 ? 1 : best
end

# The first centre nearest to `query`, scanning all of them.
function _model_remesh_scan_nearest(centers,query)
    best=1;distance=Inf
    for (index,center) in enumerate(centers)
        d=(center[1]-query[1])^2+(center[2]-query[2])^2+(center[3]-query[3])^2
        d<distance && (distance=d;best=index)
    end
    return best
end

# Tutte-style embedding for patches whose least-squares projection folds
# the boundary loops: the outer loop maps to a circle, every inner loop to
# a smaller concentric circle, and free vertices land on a harmonic map
# over the retained triangulation's incidence. Concentric placement keeps
# constrained segments simple for any loop nesting; interior parity then
# reproduces the patch's hole structure.
function _model_polygon_domain_remesh(
    boundary,loops,interior,interior_edges,project,reference)
    outer=argmax(loop->begin
        length_total=0.0
        for index in eachindex(loop)
            a=boundary[loop[index]];b=boundary[loop[mod1(index+1,length(loop))]]
            length_total+=sqrt(sum(k->(b[k]-a[k])^2,1:3))
        end
        length_total
    end,eachindex(loops))
    xs=Vector{Float64}(undef,length(boundary)+length(interior))
    ys=Vector{Float64}(undef,length(boundary)+length(interior))
    function place(loop,radius,offset)
        perimeter=0.0
        for index in eachindex(loop)
            a=boundary[loop[index]];b=boundary[loop[mod1(index+1,length(loop))]]
            perimeter+=sqrt(sum(k->(b[k]-a[k])^2,1:3))
        end
        perimeter>0 || return false
        walked=0.0
        for index in eachindex(loop)
            angle=2*pi*walked/perimeter
            xs[loop[index]]=offset[1]+radius*cos(angle)
            ys[loop[index]]=offset[2]+radius*sin(angle)
            a=boundary[loop[index]];b=boundary[loop[mod1(index+1,length(loop))]]
            walked+=sqrt(sum(k->(b[k]-a[k])^2,1:3))
        end
        return true
    end
    place(loops[outer],1.0,(0.0,0.0)) ||
        (return nothing)
    # The vertex centroid of the convex outer polygon is interior to it;
    # inner circles are placed there and scaled below the polygon's
    # inradius so constrained segments can never cross the outer loop.
    centroid=(0.0,0.0)
    for index in loops[outer]
        centroid=centroid.+(xs[index],ys[index])
    end
    centroid=centroid./length(loops[outer])
    inradius=Inf
    for index in eachindex(loops[outer])
        p=(xs[loops[outer][index]],ys[loops[outer][index]])
        q=(xs[loops[outer][mod1(index+1,length(loops[outer]))]],
           ys[loops[outer][mod1(index+1,length(loops[outer]))]])
        edge=(q[1]-p[1],q[2]-p[2])
        span=edge[1]^2+edge[2]^2
        span>0 || (return nothing)
        t=clamp(((centroid[1]-p[1])*edge[1]+(centroid[2]-p[2])*edge[2])/span,0.0,1.0)
        inradius=min(inradius,hypot(p[1]+t*edge[1]-centroid[1],
                                    p[2]+t*edge[2]-centroid[2]))
    end
    isfinite(inradius) && inradius>0 ||
        (return nothing)
    # Inner loops are holes of the patch: siblings sit on a packed ring
    # inside the outer polygon's incircle — disjoint and strictly interior,
    # so parity reproduces the disk-with-holes region.
    inner=[position for position in eachindex(loops) if position!=outer]
    inner_count=length(inner)
    for (ring,position) in enumerate(inner)
        radius=inner_count==1 ? 0.45*inradius :
            min(0.30*inradius,0.55*inradius*sin(pi/inner_count))
        offset=inner_count==1 ? centroid :
            centroid.+(0.55*inradius*cos(2*pi*(ring-1)/inner_count),
                       0.55*inradius*sin(2*pi*(ring-1)/inner_count))
        place(loops[position],radius,offset) ||
            (return nothing)
    end
    # Free vertices land on the harmonic (Tutte) map of the retained
    # incidence: each sits at the barycenter of its distinct neighbors. The
    # incidence lists every interior edge once per triangle, so neighbours
    # are deduplicated: with the repeats, free neighbours kept half their
    # weight and every free vertex was drawn toward the origin, into the
    # inner circles. Times its degree, the system is the graph Laplacian,
    # solved sparse (a dense matrix is quadratic in memory and cubic in time)
    # — a Jacobi sweep count that converged for small patches leaves large
    # patches crumpled, and a crumpled domain lifts to self-intersecting
    # chords on the folded patch.
    adjacency=Vector{Int32}[Int32[] for _ in eachindex(xs)]
    for (a,b) in interior_edges
        push!(adjacency[a],b);push!(adjacency[b],a)
    end
    free=Int32[]
    for index in length(boundary)+1:length(xs)
        push!(free,Int32(index))
        xs[index],ys[index]=centroid
    end
    nfree=length(free)
    if nfree>0
        row_of=Dict{Int32,Int}(index=>row for (row,index) in enumerate(free))
        rows=Int[];columns=Int[];values=Float64[]
        rhs_x=zeros(Float64,nfree);rhs_y=zeros(Float64,nfree)
        for (row,index) in enumerate(free)
            neighbors=unique!(sort!(adjacency[index]))
            push!(rows,row);push!(columns,row)
            # A free vertex with no retained-incidence neighbours cannot be
            # placed by the map; pin it to the polygon centroid.
            if isempty(neighbors)
                push!(values,1.0)
                rhs_x[row]=centroid[1];rhs_y[row]=centroid[2]
                continue
            end
            push!(values,Float64(length(neighbors)))
            for neighbor in neighbors
                neighbor_row=get(row_of,neighbor,0)
                if neighbor_row==0
                    rhs_x[row]+=xs[neighbor]
                    rhs_y[row]+=ys[neighbor]
                else
                    push!(rows,row);push!(columns,neighbor_row);push!(values,-1.0)
                end
            end
        end
        # A free component without a fixed neighbour has no unique map: the
        # Laplacian is singular and the patch cannot be embedded.
        solved=try
            (_fem_solve_spd(nfree,rows,columns,values,rhs_x),
             _fem_solve_spd(nfree,rows,columns,values,rhs_y))
        catch error
            error isa ArgumentError || rethrow()
            return nothing
        end
        for (row,index) in enumerate(free)
            xs[index]=solved[1][row];ys[index]=solved[2][row]
        end
    end
    all(isfinite,xs) && all(isfinite,ys) ||
        (return nothing)
    triangles=_model_embedded_domain_remesh(
        xs,ys,_model_loop_segments(loops),length(boundary))
    triangles===nothing &&
        (return nothing)
    _model_remesh_orientation(triangles,NTuple{3,Float64}[boundary...;interior...],
        reference)<0 &&
        (triangles=[(tri[1],tri[3],tri[2]) for tri in triangles])
    return triangles
end

# ---- compute_homology ------------------------------------------------------
#
# Gmsh's `mesh.computeHomology` performs the (co)homology computations queued
# through `addHomologyRequest`, representing each generator as a new discrete
# entity holding its representative chain and wrapping it in a physical
# group. The native integer backend retains oriented cellular boundaries and computes
# integral representatives relative to the subdomain closure.

# Canonical simplex cells (node-tag tuples, sorted) decomposing one element.
function _homology_simplices(msh_type::Int,nodes::Vector{UInt64},
                             caller::AbstractString)
    family=msh_family(msh_type)
    family===:pnt && return NTuple{1,UInt64}[(nodes[1],)]
    family===:lin && return NTuple{2,UInt64}[Tuple(sort!(UInt64[nodes[1],
                                                        nodes[2]]))]
    if family===:tri
        return NTuple{3,UInt64}[Tuple(sort!(UInt64[nodes[1],nodes[2],
                                                nodes[3]]))]
    end
    if family===:qua
        a,b,c,d=nodes[1],nodes[2],nodes[3],nodes[4]
        corners=UInt64[a,b,c,d]
        position=argmin(corners)
        if position==1 || position==3
            return NTuple{3,UInt64}[Tuple(sort!(UInt64[a,b,c])),
                                   Tuple(sort!(UInt64[a,c,d]))]
        end
        return NTuple{3,UInt64}[Tuple(sort!(UInt64[a,b,d])),
                               Tuple(sort!(UInt64[b,c,d]))]
    end
    family===:tet && return NTuple{4,UInt64}[Tuple(sort!(UInt64[
        nodes[1],nodes[2],nodes[3],nodes[4]]))]
    throw(ArgumentError(
        "$caller: elements of type $msh_type cannot be decomposed " *
        "into simplicial homology cells"))
end

# GF(2) column reduction: eliminate `column` by registered pivot columns
# (`row => pivot column`). Returns the new pivot row, or 0 when the column
# reduced to zero.
function _gf2_eliminate!(column::Set{Int},pivots::Dict{Int,Set{Int}})
    while !isempty(column)
        row=maximum(column)
        pivot=get(pivots,row,nothing)
        pivot===nothing && return row
        symdiff!(column,pivot)
    end
    return 0
end

# Boundary faces (sorted tuples, one vertex dropped each) of a simplex cell.
function _cell_faces(cell::Tuple)
    n=length(cell)
    return Tuple[Tuple(cell[k] for k in 1:n if k!=j) for j in 1:n]
end

# Build the relative simplicial complex: closure of `domain` element
# decompositions minus the closure of `subdomain`'s. `cells` maps each entity
# to `(msh_type, node_tags)` element pairs. Returns per-dimension sorted cell
# lists (0..3).
function _homology_complex(cells::Dict{Tuple{Int,Int},
                                     Vector{Tuple{Int32,Vector{UInt64}}}},
                           domain::Set{Tuple{Int,Int}},
                           subdomain::Set{Tuple{Int,Int}},
                           caller::AbstractString)
    # Upstream's `ChainComplex` is fixed at dimensions 0:4 — the empty top
    # level lets `complex[k+2]` serve as the boundary target for k=3.
    dom=[Set{Tuple}() for _ in 0:4]
    sub=[Set{Tuple}() for _ in 0:4]
    for (key,elements) in cells
        target=key in subdomain ? sub : key in domain ? dom : nothing
        target===nothing && continue
        for (msh_type,nodes) in elements
            for simplex in _homology_simplices(Int(msh_type),nodes,caller)
                d=length(simplex)-1
                push!(target[d+1],simplex)
                stack=Tuple[simplex]
                while !isempty(stack)
                    cell=pop!(stack)
                    length(cell)==1 && continue
                    for face in _cell_faces(cell)
                        fd=length(face)-1
                        face in target[fd+1] && continue
                        push!(target[fd+1],face)
                        push!(stack,face)
                    end
                end
            end
        end
    end
    relative=[setdiff(dom[d+1],sub[d+1]) for d in 0:4]
    return [sort!(collect(relative[d+1])) for d in 0:4]
end

# GF(2) nullspace of the boundary map restricted to `cells_k` → `cells_km1`:
# each generator is a set of indices into `cells_k` forming a cycle.
function _homology_cycles(cells_km1::Vector{Tuple},cells_k::Vector{Tuple})
    index=Dict{Tuple,Int}(cell=>i for (i,cell) in enumerate(cells_km1))
    pivots=Dict{Int,Set{Int}}()
    transforms=Dict{Int,Set{Int}}()
    cycles=Vector{Set{Int}}()
    for (j,cell) in enumerate(cells_k)
        column=Set{Int}()
        for face in _cell_faces(cell)
            row=get(index,face,0)
            row!=0 && push!(column,row)
        end
        transform=Set{Int}([j])
        while !isempty(column)
            row=maximum(column)
            pivot=get(pivots,row,nothing)
            if pivot===nothing
                pivots[row]=column
                transforms[row]=transform
                break
            end
            symdiff!(column,pivot)
            symdiff!(transform,transforms[row])
        end
        isempty(column) && push!(cycles,transform)
    end
    return cycles
end

# Pivot structure of the boundary map from (k+1)-cells to k-cells, used to
# quotient cycles by boundaries.
function _homology_boundary_pivots(cells_k::Vector{Tuple},
                                   cells_kp1::Vector{Tuple})
    index=Dict{Tuple,Int}(cell=>i for (i,cell) in enumerate(cells_k))
    pivots=Dict{Int,Set{Int}}()
    for cell in cells_kp1
        column=Set{Int}()
        for face in _cell_faces(cell)
            row=get(index,face,0)
            row!=0 && push!(column,row)
        end
        while !isempty(column)
            row=maximum(column)
            pivot=get(pivots,row,nothing)
            pivot===nothing && (pivots[row]=column;break)
            symdiff!(column,pivot)
        end
    end
    return pivots
end

# Coboundary (transpose) pivots for cohomology representatives: images of
# (k-1)-cells among k-cells.
function _homology_coboundary_pivots(cells_km1::Vector{Tuple},
                                     cells_k::Vector{Tuple})
    pivots=Dict{Int,Set{Int}}()
    for cell in cells_km1
        column=Set{Int}()
        for (j,kcell) in enumerate(cells_k)
            _cell_contains(kcell,cell) && push!(column,j)
        end
        row=_gf2_eliminate!(column,pivots)
        row!=0 && (pivots[row]=column)
    end
    return pivots
end

@inline _cell_contains(cell::Tuple,face::Tuple)=
    length(face)==length(cell)-1 && issubset(face,cell)

# Reduce each cycle against boundary pivots; surviving remainders are the
# homology basis representatives.
function _homology_quotient(cycles::Vector{Set{Int}},
                            pivots::Dict{Int,Set{Int}})
    generators=Set{Int}[]
    for cycle in cycles
        remainder=copy(cycle)
        row=_gf2_eliminate!(remainder,pivots)
        row==0 && continue
        pivots[row]=remainder
        push!(generators,remainder)
    end
    return generators
end

# MSH element type for a k-simplex cell.
_homology_cell_type(cell::Tuple)=(15,1,2,4)[length(cell)]

"""
    compute_homology!(model, cells; requests=meshing.homology_requests)

Perform the queued homology requests (see `add_homology_request!`), matching
Gmsh's `mesh.computeHomology`. `cells` maps `(dim, tag)` entity keys to that
entity's `(msh_type, node_tags)` elements; the oriented cell complex is the
closure of the domain entities' cells. Domain and subdomain tags refer to
physical groups of any dimension. Each surviving generator becomes a new
discrete entity of the generator's dimension holding the representative chain,
wrapped in a fresh physical group whose `(dim, tag)` is returned. `"Homology"`
computes integral relative homology H_k(dom, sub); `"Cohomology"` computes
the matching cocycle representatives on the primal complex. Returns the
`(dim, tag)` pairs of all created physical groups.
"""
function compute_homology!(m::GeoModel,cells::Dict{Tuple{Int,Int},
        Vector{Tuple{Int32,Vector{UInt64}}}};
        requests=m.meshing.homology_requests,coordinates=nothing,
        initial_max_element_tag=UInt64(0),initial_element_counter_wrapped=false,
        element_counter_report=nothing,error_callback=nothing)
    return _native_compute_homology!(m,cells,requests;coordinates,initial_max_element_tag,
                                     initial_element_counter_wrapped,element_counter_report,error_callback)
end

# Preserve the established Model entry point for integer connectivity.
# Native producers already use UInt64 and retain their zero-copy dispatch;
# legacy Int32/Int64 callers normalize once at this public boundary.
function compute_homology!(m::GeoModel,cells::Dict{Tuple{Int,Int},
        Vector{Tuple{Int32,Vector{T}}}};kwargs...) where {T<:Integer}
    native=Dict{Tuple{Int,Int},Vector{Tuple{Int32,Vector{UInt64}}}}()
    for (owner,elements) in cells
        normalized=Vector{Tuple{Int32,Vector{UInt64}}}(undef,length(elements))
        for (index,(kind,nodes)) in enumerate(elements)
            normalized[index]=(kind,UInt64.(nodes))
        end
        native[owner]=normalized
    end
    return compute_homology!(m,native;kwargs...)
end

# `_getDomainString` — the `{d1,d2}` domain tag list (or `{0}` for the
# whole-model default) plus a `,{s1,s2}` subdomain suffix, used in the
# generated physical-group names.
function _homology_domain_string(domain,subdomain)
    s="{"*(isempty(domain) ? "0" : join(domain,","))*"}"
    isempty(subdomain) || (s*=",{"*join(subdomain,",")*"}")
    return s
end

# Cocycles of degree k: nullspace of the coboundary δ_k : k-cells → (k+1)-cells
# (the transpose incidence). Each generator is a set of k-cell indices.
function _homology_cocycles(cells_k::Vector{Tuple},cells_kp1::Vector{Tuple})
    index=Dict{Tuple,Int}(cell=>i for (i,cell) in enumerate(cells_k))
    incidence=Dict{Int,Set{Int}}()
    for (row,kp1) in enumerate(cells_kp1)
        for face in _cell_faces(kp1)
            column=get(index,face,0)
            column==0 && continue
            push!(get!(Set{Int},incidence,column),row)
        end
    end
    pivots=Dict{Int,Set{Int}}()
    transforms=Dict{Int,Set{Int}}()
    cycles=Vector{Set{Int}}()
    for j in eachindex(cells_k)
        column=copy(get(incidence,j,Set{Int}()))
        transform=Set{Int}([j])
        while !isempty(column)
            row=maximum(column)
            pivot=get(pivots,row,nothing)
            if pivot===nothing
                pivots[row]=column
                transforms[row]=transform
                break
            end
            symdiff!(column,pivot)
            symdiff!(transform,transforms[row])
        end
        isempty(column) && push!(cycles,transform)
    end
    return cycles
end

# ---- generator consumption -------------------------------------------------
#
# The attribute setters above record state; the functions below are the
# canonical paths the generators consume them through.

# Uniform parameter spacing — the distribution Gmsh's `F_Transfinite` emits
# when the density collapses to a constant (`coef <= 0`, `coef == 1`, Beta with
# `coef < 1`, or an unknown signed type falling through to `val = 1.`).
function _transfinite_uniform_parameters(num_nodes::Int)
    parameters=Vector{Float64}(undef,num_nodes)
    for i in 0:num_nodes-1
        parameters[i+1]=i/(num_nodes-1)
    end
    return parameters
end

# Normalized parameters of the `num_nodes` boundary nodes a transfinite curve
# produces, delegated to the differentially validated `TransfiniteCurve` laws.
#
# Gmsh stores a *signed* transfinite type (negative when the `.geo` tag was
# negative — `reversed` here) and a raw coefficient on the GEO record, and
# `F_Transfinite` maps them to a density: Progression/Power spaces
# geometrically with ratio `coef` (sign flips the ratio to `1/coef`), Bump
# clusters at both ends (type sign ignored), Beta applies the beta law
# (negative type mirrors the argument), and the uniform fallbacks above apply
# to the raw `coef`. The HWall kinds (types 5-7) first transform `coef` — a
# signed first-layer wall height — into an ordinary coefficient through Gmsh's
# `newton_get_r`/`bissection_get_*` solves; that transform reads the signed
# type, so a reversed HWall record (negative type) never reaches it and falls
# to the unknown-type warning path — a uniform distribution — like the
# grammar-only `Beta_Symmetrical`/`Beta_Symmetrical_HWall` kinds (types 8/9).
# HWall needs the curve's geometric length — chord for `Line`, integrated
# arc length for the curved kinds (`_model_curve_length`).
#
# `Mesh.FlexibleTransfinite` (`meshGEdge` in Gmsh): with the option set, the
# stored transfinite count is divided by `Mesh.CharacteristicLengthFactor`
# (`lcFactor`, truncating) before meshing. When `Mesh.RecombinationAlgorithm`
# is nonzero — its default — and either `Mesh.RecombineAll` is set or a face
# the curve bounds is recombine-flagged, Gmsh forces the count odd only when
# the integrated transfinite density is greater than 0.75, so blossom
# recombination can pair the surface triangles. (Gmsh 4.15.2 does not apply
# the older sources' `increaseN` blossom bump to transfinite curves — both
# per-face and `RecombineAll` recombination were verified to stop at the odd
# count.) Division can truncate the count to one — Gmsh meshes the resulting
# degenerate curve as its two endpoints, which the `>= 2` clamp reproduces.
function _flexible_transfinite_nodes(m::GeoModel,num_nodes::Int,curve::Int,
                                     caller::AbstractString;
                                     spec=nothing)
    m.meshing.flexible_transfinite || return num_nodes
    adjusted=num_nodes
    factor=m.meshing.lc_factor
    if factor!=0.0
        q=adjusted/factor
        # Gmsh's `N /= lcFactor` truncates a C int — clamp the quotient into
        # a safe range so Inf/NaN/overflow factors degrade to the degenerate
        # endpoint-only mesh rather than throwing InexactError; counts beyond
        # UInt64 still fail on the parameter laws' node limit.
        adjusted=isfinite(q) ?
            trunc(Int,clamp(q,-2.2e9,2.2e9)) :
            (q>0 ? Int64(2.2e9) : 0)
    end
    if adjusted>=2 && iseven(adjusted) && m.meshing.recombine_algo!=0 &&
       (m.meshing.recombine_all ||
        any(face->haskey(m.meshing.recombine,(2,face)),
            _model_curve_faces(m,curve)))
        law_spec=spec===nothing ? get(m.meshing.transfinite_curves,curve,nothing) : spec
        _model_curve_transfinite_mass(m,curve,law_spec,caller)>0.75 &&
            (adjusted+=1)
    end
    return max(2,adjusted)
end

# Faces a curve bounds through surface curve loops — Gmsh's `GEdge::faces()`,
# which drives the recombined-boundary odd-count rule above.
function _model_curve_faces_scan(m::GeoModel,curve::Int)
    faces=Int[]
    for (surface,loops) in m.surfaces
        any(loop->haskey(m.loops,loop) &&
            any(signed->abs(signed)==curve,m.loops[loop]),loops) ||
            continue
        push!(faces,surface)
    end
    return faces
end

# Grading one Curve asks for its faces several times (the anisotropic
# dispatch, the certificate fields, the two-generatrix floor, recombination
# parity, and once per integration sample under `MeshSizeFromCurvature`).
# Answering each query with a scan of every Surface made the 1-D pass
# quadratic in the size of the model, so the answers for all Curves are built
# in one pass over the Surfaces and kept beside the model. The index is
# rebuilt when either store is replaced or edited: a `Dict` counts its own
# insertions, replacements and deletions in `age`. Loop and Surface lists are
# never edited in place — they are replaced through `setindex!`.
struct _ModelCurveFaceIndex
    surfaces::Dict{Int,Vector{Int}}
    loops::Dict{Int,Vector{Int}}
    surfaces_age::UInt
    loops_age::UInt
    faces::Dict{Int,Vector{Int}}
end

const _MODEL_CURVE_FACE_INDEX=WeakKeyDict{GeoModel,_ModelCurveFaceIndex}()
const _MODEL_DICT_COUNTS_EDITS=hasfield(Dict{Int,Vector{Int}},:age)
const _MODEL_NO_CURVE_FACES=Int[]

function _model_curve_face_index(m::GeoModel)
    surfaces=m.surfaces;loops=m.loops
    surfaces_age=getfield(surfaces,:age)::UInt
    loops_age=getfield(loops,:age)::UInt
    index=get(_MODEL_CURVE_FACE_INDEX,m,nothing)
    index!==nothing && index.surfaces===surfaces && index.loops===loops &&
        index.surfaces_age==surfaces_age && index.loops_age==loops_age &&
        return index
    faces=Dict{Int,Vector{Int}}()
    # The scan's order: Surfaces as the store iterates them, each once.
    for (surface,surface_loops) in surfaces
        for loop in surface_loops
            members=get(loops,loop,nothing)
            members===nothing && continue
            for signed in members
                list=get!(()->Int[],faces,abs(signed))
                (isempty(list) || @inbounds(list[end])!=surface) &&
                    push!(list,surface)
            end
        end
    end
    index=_ModelCurveFaceIndex(surfaces,loops,surfaces_age,loops_age,faces)
    _MODEL_CURVE_FACE_INDEX[m]=index
    return index
end

# The returned list is shared with the index: read it, do not edit it.
function _model_curve_faces(m::GeoModel,curve::Int)
    _MODEL_DICT_COUNTS_EDITS || return _model_curve_faces_scan(m,curve)
    return get(_model_curve_face_index(m).faces,curve,_MODEL_NO_CURVE_FACES)
end

# The Curves of each Point, kept like the Curve-to-Surface index above: the
# curvature size of a Point scanned every Curve of the model, so sizing one
# Point per Curve was quadratic in the Curve count.
struct _ModelPointCurveIndex
    curves::Dict{Int,NTuple{2,Int}}
    age::UInt
    of::Dict{Int,Vector{Int}}
end

const _MODEL_POINT_CURVE_INDEX=WeakKeyDict{GeoModel,_ModelPointCurveIndex}()

function _model_point_curves(m::GeoModel,point::Int)
    _MODEL_DICT_COUNTS_EDITS || return Int[curve for (curve,(a,b)) in m.curves
        if a==point || b==point]
    curves=m.curves
    age=getfield(curves,:age)::UInt
    index=get(_MODEL_POINT_CURVE_INDEX,m,nothing)
    if index===nothing || index.curves!==curves || index.age!=age
        of=Dict{Int,Vector{Int}}()
        # In the store's own order, a closed Curve once.
        for (curve,(a,b)) in curves
            push!(get!(()->Int[],of,a),curve)
            a==b || push!(get!(()->Int[],of,b),curve)
        end
        index=_ModelPointCurveIndex(curves,age,of)
        _MODEL_POINT_CURVE_INDEX[m]=index
    end
    return get(index.of,point,_MODEL_NO_CURVE_FACES)
end

function _transfinite_parameters(m::GeoModel,num_nodes::Int,kind::Symbol,
                                 coef::Float64,caller::AbstractString,curve::Int;
                                 reversed::Bool=false)
    spec=(num_nodes=num_nodes,kind=kind,coef=coef,reversed=reversed)
    num_nodes=_flexible_transfinite_nodes(m,num_nodes,curve,caller;spec)
    if !reversed && kind in _TRANSFINITE_HWALL_KINDS
        law=kind===:progression_hwall ? :progression :
            kind===:bump_hwall ? :bump : :beta
        # `F_Transfinite` reads `fabs(coef)` as the wall height and uses the
        # coefficient's sign as the wall side (Bump is symmetric regardless).
        return transfinite_curve_hwall(num_nodes;mesh_type=law,
            wall_height=abs(coef),
            curve_length=_model_curve_length(m,curve,caller),
            orientation=(coef<0 && law!==:bump) ? :end : :start)
    end
    if kind in (:progression,:bump,:beta) &&
       !(coef<=0.0 || coef==1.0 || (kind===:beta && coef<1.0))
        # The module maps a negative coefficient to the reversed distribution,
        # which is exactly what a negative signed type does in `F_Transfinite`.
        return transfinite_curve_parameters(num_nodes;mesh_type=kind,
            coefficient=reversed ? -coef : coef)
    end
    return _transfinite_uniform_parameters(num_nodes)
end

# Seed `forced` curve-parameter lists from stored transfinite attributes and
# check that every list spans its Curve. `forced` also carries periodic
# synchronization entries, which take precedence for curves already
# constrained. Sizes at parametric points only shape a Curve's 1-D size field
# (`_model_curve_l5`) and place no node, as upstream: the returned
# `(curve, parameter) => size` override map stays empty.
function _attribute_forced_parameters(m::GeoModel,t::Int,
                                      forced::Dict{Int,Vector{Float64}},
                                      caller::AbstractString;_mesh1d_options=nothing)
    boundary_curves=Set{Int}()
    for loop_id in m.surfaces[t]
        for signed in m.loops[loop_id]
            push!(boundary_curves,abs(signed))
        end
    end
    for (edim,etag) in get(m.embeds,(2,t),NTuple{2,Int}[])
        edim==1 && push!(boundary_curves,etag)
    end
    # Upstream `generate(2)` runs the whole `Mesh1D` pass before `Mesh2D`, so
    # `meshGFace` always finds `GEdge::mesh_vertices` populated. Grade any
    # boundary curve still missing stored parameters the same way — without
    # this, an unmeshed curve would contribute only its endpoints.
    _model_surface_mesh_curves!(m,boundary_curves,caller;
                               _mesh1d_options=_mesh1d_options)
    param_sizes=Dict{Tuple{Int,Float64},Float64}()
    for (curve,spec) in m.meshing.transfinite_curves
        curve in boundary_curves || continue
        # A `Degenerated` curve collapses to a single edge before the
        # transfinite branch is considered (Gmsh `meshGEdge` checks
        # `degenerate(0)` first), so it overrides every other attribute.
        curve in m.meshing.degenerated && continue
        haskey(forced,curve) && throw(ArgumentError(
            "$caller: Curve[$curve] has both periodic and transfinite " *
            "constraints"))
        t0,t1=_model_curve_param_bounds(m,curve,caller)
        forced[curve]=_model_curve_transfinite_native_params(
            m,curve,t0,t1,spec,caller)
    end
    for (curve,list) in forced
        curve in boundary_curves || continue
        t0,t1=_model_curve_param_bounds(m,curve,caller)
        (first(list)==t0 && last(list)==t1) || throw(ArgumentError(
            "$caller: Curve[$curve] parameter list must span its native range"))
    end
    # A stored `curve_params` entry is the `Mesh 1` discretization — upstream
    # `meshGFace` reuses `GEdge::mesh_vertices` verbatim, so it takes
    # precedence over the recomputed attribute parameters above. `forced`
    # lists carry the native parameter frame the stored discretization,
    # transfinite sides, and periodic copies all share.
    for curve in boundary_curves
        params=get(m.curve_params,curve,nothing)
        params===nothing && continue
        forced[curve]=Float64.(params)
    end
    return param_sizes
end
