"""
    Model

A native geometry/entity kernel: tagged and named points, curves, curve loops,
surfaces, surface loops, and volumes with atomic retagging, dependency-safe
removal, analytical spatial queries, physical groups, and classified
surface/volume mixed-mesh projection. Native entity type and partition-ownership
metadata, explicit Point/Line/Plane evaluation, presentation state, Point-coordinate
updates, and model attributes are available without meshing.
Meshing dispatches to Tessella's certified simplex and transfinite kernels. This
is not OpenCASCADE; unsupported CAD statements remain explicit blockers.
"""
module Model

import Mmap
import ..Elements
using ..Elements: NodeParameter, NodeParameterColumn
import ..NURBS
import ..BRep
import ..Transfinite
import ..TransfiniteTriangle
import ..QuadToTri3D
import ..Hxt
import ..OrderedMatching
import ..WeightedMatching

using ..MeshTypes: _tet_tables_begin!, _tet_tables_end!
using ..MeshTypes: Mesh, validate, nnodes, nsegs, ntris, ntets, boundary_faces,
                   triangle_area, tet_signed_volume, tet_volume
using ..Elements: ElementBlock, MixedElementBlock, MixedEntity,
                  MixedEntityData, MixedPeriodicLink, MixedPartitionData, MixedMesh,
                  msh_num_nodes, msh_family, msh_dimension,
                  _VOLUME_CELL_EDGES, _VOLUME_CELL_FACES, _native_mixed_entity
using ..Refine: Refine
using ..Mesh2D: constrained_delaunay, refine!, classify_interior, to_mesh,
                _vert, _is_ghost_tri, _is_ghost_v
using ..SizeField: _DistanceCurve, AbstractField, AbstractSizeField, AbstractAnisoField,
                   ConstantSize, FunctionSize, MinSize,
                   MinAnisoField, Metric3, metric_size, PostViewField,
                   BoundedSize, opaque_field,
                   field_value, size_at,
                   AutomaticMeshSizeField, ExtendField, AttractorAnisoCurveField,
                   GMSH_MAX_SIZE, _gmsh_bbox_characteristic_length, _metric_scale,
                   _metric_displacement
import ..SizeField: metric_at, field_value
using ..Geometry: box_surface, cylinder_surface, sphere_surface, cone_surface
using ..Mesh3D: tetrahedralize, mesh_boolean, recover_segment3, recover_triangle3,
                refine_to_size, _refine_gmsh_delaunay3, _refine_frontal3, _gmsh_optimize_tetrahedra,
                _netgen_optimize_tetrahedra, _netgen_optimize_region, _refine_metric3,
                _gopt_gamma, _gopt_area, _gmsh3_native_center
using ..Mesh3D: mesh_covers_segment3, mesh_covers_triangle3,
                _tet_edge_set, _volume_edge_set, _volume_cell_boundary_faces,
                _mesh_covering_faces3, _certify_surface_fill, _fill_boundary_is_surface,
                _sorted_tet_faces, _tet_face_count, _single_tet_faces,
                _protected_cells!, _sorted_face3, _graft_sheet_face3,
                _recover_sheet_edge3,
                _on_segment3, _pt3, _segment_chain3,
                delaunay3d, to_mesh3, _classify_by_centroid, _rb_drop_flats,
                _finish_interior, _recover_boundary_exact, recover_boundary,
                _plc_self_intersection3
using ..BoundaryRecovery: recover_boundary_flips
using ..Periodic: periodic_identify_affine
using ..TransfiniteVolume: mesh_transfinite_volume, _transfinite_volume_coords
using ..TransfinitePrism: mesh_transfinite_prism
using ..StructuredQuadTri: _transfinite_quadtri, _write_pyramid!
using ..TransfiniteCurve: transfinite_curve_parameters, transfinite_curve_hwall
using ..TransfiniteTriangle: mesh_transfinite_triangle,
                             mesh_transfinite_triangle_patch,
                             mesh_transfinite_triangle_collapsed,
                             mesh_transfinite_triangle_collapsed_patch,
                             _collapsed_node, _node
using ..Transfinite: mesh_transfinite_patch
using ..TransfiniteQuad: mesh_transfinite_quad_patch
using ..Recombine: recombine_triangles, _edge_key, _primary_bipartite_face_events
using ..Mesh1D: mesh_curve, curve_length, _adaptive_points, _length_point,
    _invert_primitive, _IntegrationPoint, _GMSH_INTEGRATION_PRECISION,
    _GMSH_MIN_INTEGRATION_DEPTH, _GMSH_MAX_INTEGRATION_DEPTH,
    _DEFAULT_MAX_INTEGRATION_POINTS, _convex_coordinate, _gmsh_edge_count,
    _filter_close_points!, _undershoot_metric_edges!
using ..Transform: _affine_coordinate, _transform_homogeneous,
    _periodic_affine_3x4, _periodic_affine_input
using ..Predicates: orient2, orient3
using ..GmshLibm: _gm_sin, _gm_cos, _gm_tan, _gm_asin, _gm_acos, _gm_atan,
                  _gm_atan2, _gm_pow, _gm_sincos, _gm_exp, _gm_log,
                  _gm87_sincos, _x87_fsincos_emulated
import LinearAlgebra
using LinearAlgebra: Symmetric, eigen
using Printf: @sprintf

include("ModelMeshOrientation.jl")

# A Boolean operand snapshot that could not be formed, with the reason
# (`boolean_volumes_multi!`).
struct _BooleanSnapshotFailure
    reason::String
end

export GeoModel, add_point!, set_point_mesh_size!, add_line!, add_curve_loop!, add_plane_surface!
export add_circle_arc!, add_ellipse_arc!, add_ruled_surface!
export add_spline!, add_bspline!, add_bezier!, add_nurbs!
export add_bezier_surface!, add_bspline_surface!
export add_surface_loop!, add_volume!
export add_box!, add_cylinder!, add_sphere!, add_cone!, add_torus!, boolean_volumes!, boolean_volumes_multi!
export embed!, translate_volume!, dilate_volume!, rotate_volume!
export ModelPeriodicConstraint, set_periodic!, model_periodic_constraints,
       model_periodic_nodes, model_to_mixed
export add_physical_group!, set_physical_name!, remove_physical_groups!
export remove_physical_name!, model_physical_groups
export model_physical_groups_entities, model_entities_for_physical_group
export model_entities_for_physical_name, model_physical_groups_for_entity
export model_physical_name
export model_entities, model_dimension, model_boundary, model_adjacencies
export model_bounding_box, model_entities_in_bounding_box
export model_entity_type, model_entity_properties, model_parent,
       model_number_of_partitions, model_partitions
export model_value, model_derivative, model_second_derivative, model_curvature
export model_principal_curvatures, model_normal, model_parametrization
export model_parametrization_bounds, model_is_inside, model_closest_point,
       model_distance
export model_reparametrize_on_surface
export set_entity_name!, remove_entity_name!, model_entity_name, model_set_tag!
export remove_entities!
export set_entity_visibility!, model_entity_visibility
export set_entity_color!, model_entity_color, set_point_coordinates!
export set_model_attribute!, model_attribute, model_attribute_names
export remove_model_attribute!
export mesh_model_surface, mesh_model_volume, model_entity, model_physical_tags

"""
Owned affine relation between two native entities. `affine` maps the master
entity to the slave entity in Gmsh row-major 4×4 order; it is `nothing` for a
dimension-1 relation declared without a transform (Gmsh's orientation-only
`Periodic Curve {slave} = {master}` form, serialized as a zero-row MSH affine
record). For dimension 1, `reversed` records whether the master start maps to
the slave end — inferred from the signed tags for transform-free relations and
from endpoint geometry otherwise; it is false for dimension 2.
"""
struct ModelPeriodicConstraint
    dim::Int
    slave_entity::Int32
    master_entity::Int32
    affine::Union{Nothing,NTuple{16,Float64}}
    reversed::Bool
    atol::Float64
    # True when the relation was induced by a periodic surface's boundary
    # correspondence (upstream `GEdge::setMeshMaster` inside
    # `GFace::setMeshMaster`) rather than declared directly.
    derived::Bool
end

ModelPeriodicConstraint(dim,slave,master,affine,reversed,atol)=
    ModelPeriodicConstraint(dim,slave,master,affine,reversed,atol,false)

"""
The node tags of a record's cells, as one column: cell `i` is
`data[start[i]:start[i]+width[i]-1]`, read as a view. It reads and writes like
the vector of per-cell vectors it replaces (`cells[i]`, `cells[i]=nodes`,
`push!`, `empty!`, `cells[keep]`), but holds three arrays instead of one array
per cell. A cell given new nodes gets a new slice at the end, so a view read
earlier keeps what it held, as the replaced vector did; writing through a view
writes the cell, as writing into the vector did.
"""
struct RecordCellNodes <: AbstractVector{SubArray{UInt64,1,Vector{UInt64},Tuple{UnitRange{Int}},true}}
    start::Vector{Int}
    width::Vector{Int32}
    data::Vector{UInt64}
end
RecordCellNodes()=RecordCellNodes(Int[],Int32[],UInt64[])

function RecordCellNodes(cells::AbstractVector)
    out=RecordCellNodes()
    sizehint!(out,length(cells))
    for nodes in cells
        push!(out,nodes)
    end
    return out
end

Base.convert(::Type{RecordCellNodes},cells::RecordCellNodes)=cells
Base.convert(::Type{RecordCellNodes},cells::AbstractVector)=RecordCellNodes(cells)

Base.size(cells::RecordCellNodes)=(length(cells.start),)
Base.IndexStyle(::Type{RecordCellNodes})=IndexLinear()
Base.@propagate_inbounds function Base.getindex(cells::RecordCellNodes,i::Int)
    start=cells.start[i]
    return Base.view(cells.data,start:start+Int(cells.width[i])-1)
end

# A selection of cells is a new column holding copies of their nodes.
function Base.getindex(cells::RecordCellNodes,selection::AbstractVector)
    indices=to_indices(cells,(selection,))[1]
    out=RecordCellNodes()
    sizehint!(out,length(indices))
    for i in indices
        push!(out,cells[i])
    end
    return out
end
Base.getindex(cells::RecordCellNodes,::Colon)=copy(cells)

# The nodes are appended; a view of this column is read before it grows.
function _record_cells_append!(cells::RecordCellNodes,nodes)
    values=nodes isa SubArray && Base.parent(nodes)===cells.data ? collect(UInt64,nodes) : nodes
    start=length(cells.data)+1
    for node in values
        push!(cells.data,UInt64(node))
    end
    return start,length(cells.data)-start+1
end

function Base.setindex!(cells::RecordCellNodes,nodes,i::Int)
    checkbounds(cells,i)
    start,width=_record_cells_append!(cells,nodes)
    cells.start[i]=start;cells.width[i]=Int32(width)
    return cells
end

function Base.push!(cells::RecordCellNodes,nodes)
    start,width=_record_cells_append!(cells,nodes)
    push!(cells.start,start);push!(cells.width,Int32(width))
    return cells
end

function Base.append!(cells::RecordCellNodes,more::AbstractVector)
    for nodes in (more===cells ? copy(more) : more)
        push!(cells,nodes)
    end
    return cells
end

function Base.empty!(cells::RecordCellNodes)
    empty!(cells.start);empty!(cells.width);empty!(cells.data)
    return cells
end

function Base.sizehint!(cells::RecordCellNodes,n::Integer)
    sizehint!(cells.start,n);sizehint!(cells.width,n)
    return cells
end

Base.copy(cells::RecordCellNodes)=RecordCellNodes(copy(cells.start),copy(cells.width),copy(cells.data))

"""
Parametrization-free model entity created by `add_discrete_entity!` (Gmsh's
`model.addDiscreteEntity`). Nodes and elements added through the mesh API are
recorded here with their caller-assigned — possibly sparse — tags; `boundary`
stores the declared boundary `(dim, tag)` pairs. The same record also backs the
per-entity `attached` store holding nodes and elements `addNodes`/`addElements`
place on a native entity.
"""
mutable struct DiscreteEntity
    boundary::Vector{NTuple{2,Int}}
    node_tags::Vector{UInt64}
    node_coords::Matrix{Float64}
    node_params::Matrix{Float64}
    element_types::Vector{Int32}
    element_tags::Vector{UInt64}
    element_nodes::RecordCellNodes
    # Parametric coordinates of nodes owned by *other* records with respect to
    # this entity's parametrization (e.g. a classified surface's boundary nodes
    # live on curve records but still carry surface (u,v) parameters after
    # `create_geometry!`).
    aux_params::Dict{UInt64,Vector{Float64}}
    # Original mesh-vertex parameters survive element-based reclassification.
    # Their length can differ from the dimension of the current owner.
    node_native_params::Dict{UInt64,NodeParameter}
    # Mesh-vertex parameters do not create a discrete CAD parametrization.
    # create_geometry! establishes that separate entity state explicitly.
    geometry_parametrized::Bool
end

DiscreteEntity(boundary,tags,coords,params,types,elements,nodes,aux,native)=
    DiscreteEntity(boundary,tags,coords,params,types,elements,nodes,aux,native,false)

DiscreteEntity(boundary,tags,coords,params,types,elements,nodes,aux)=
    DiscreteEntity(boundary,tags,coords,params,types,elements,nodes,aux,
        Dict{UInt64,NodeParameter}())

DiscreteEntity() = DiscreteEntity(NTuple{2,Int}[], UInt64[],
    Matrix{Float64}(undef,3,0), Matrix{Float64}(undef,0,0),
    Int32[], UInt64[], RecordCellNodes(), Dict{UInt64,Vector{Float64}}(), Dict{UInt64,NodeParameter}())

function _model_mesh_node_parameters(record::DiscreteEntity,position::Int)
    stored=get(record.node_native_params,record.node_tags[position],nothing)
    stored!==nothing && return isempty(stored) ? nothing : stored
    size(record.node_params,1)>0 && size(record.node_params,2)==length(record.node_tags) ||
        return nothing
    return collect(@view record.node_params[:,position])
end

Base.:(==)(a::DiscreteEntity,b::DiscreteEntity)=
    all(n->getfield(a,n)==getfield(b,n),fieldnames(DiscreteEntity))

# `Layers`/`Recombine`/`ScaleLast`/`QuadTri*` parameters of a built-in
# `Extrude` shape list, mirrored from Gmsh's `ExtrudeParams::mesh` record and
# attached to every entity the extrusion creates. `layers`/`heights` are empty
# unless a `Layers` parameter ran; `quad_to_tri` is `:none`, `:add_verts`, or
# `:no_new_verts`.
const _GeoExtrudeParams=NamedTuple{
    (:layers,:heights,:scale_last,:recombine,:quad_to_tri,:recomb_laterals),
    Tuple{Vector{Int},Vector{Float64},Bool,Bool,Symbol,Bool}}

# Longest tet edge that can still satisfy Gmsh's 3-D criterion `R <= lc`
# (`MTet4::setup`): every edge is a chord of the circumsphere, so a tet with
# an edge longer than 2·lc has circumradius > lc unconditionally and upstream
# would attempt its insertion. `refine_to_size`'s edge bound therefore uses
# 2·lc — the `lc`->edge-bound conversion that flags exactly the tets Gmsh's
# normalized-radius criterion always rejects.
const _GMSH_TET_EDGE_OVER_RADIUS=2.0

include("ModelMeshAuthority.jl")
include("ModelMshFactory.jl")

struct _ModelNativeCurveEndpoint
    curve::Int
    node::UInt64
    point::NTuple{3,Float64}
end

"""
Owned per-entity meshing attributes on a [`GeoModel`](@ref), mirroring the
Gmsh `model.mesh` generation-attribute surface. Empty containers mean the
attribute is unset; `remove_constraints!` clears the generation-scoped
categories (transfinite, recombine, smoothing, reverse, algorithm, compound,
outward orientation) while periodic relations, embeddings, and Point sizes
live elsewhere on the model.
"""
struct _ModelNativeGeoCurve
    endpoints::NTuple{2,Int}
    controls::Union{Nothing,Vector{Int}}
    kind::Symbol
    geometry::Union{Nothing,NamedTuple}
end
Base.:(==)(a::_ModelNativeGeoCurve,b::_ModelNativeGeoCurve)=
    all(name->getfield(a,name)==getfield(b,name),fieldnames(_ModelNativeGeoCurve))

const _ModelNativePlaneFrameReceipt=NamedTuple{(:origin,:first,:second,:normal,:bounds),
    Tuple{NTuple{3,Float64},NTuple{3,Float64},NTuple{3,Float64},NTuple{3,Float64},
        Tuple{NTuple{2,Float64},NTuple{2,Float64}}}}
mutable struct _ModelNativeGeoKernel
    points::Dict{Int,NTuple{4,Float64}}
    curves::Dict{Int,_ModelNativeGeoCurve}
    transfinite_curves::Dict{Int,NamedTuple{(:num_nodes,:kind,:coef,:reversed),
        Tuple{Int,Symbol,Float64,Bool}}}
    point_aliases::Dict{Int,Int}
    curve_aliases::Dict{Int,Int}
    # Surviving GEdge cells can reference a Point MVertex retired by sync.
    retired_point_curves::Dict{Int,Set{UInt64}}
    point_max::Int
    curve_max::Int
    curve_loops::Dict{Int,Vector{Int}}
    surface_wires::Dict{Int,Vector{Int}}
    # Planes have no entry. A filling has a sphere center point or -1.
    filling_centers::Dict{Int,Int}
    # Copies carry boundary curves directly, without a user-visible Curve Loop tag.
    copied_surfaces::Dict{Int,Vector{Vector{Int}}}
    plane_frames::Dict{Int,_ModelNativePlaneFrameReceipt}
    surface_aliases::Dict{Int,Int}
    loop_max::Int
    surface_max::Int
    surface_loops::Dict{Int,Vector{Int}}
    volumes::Dict{Int,Vector{Int}}
    shell_max::Int
    volume_max::Int
    pending_physicals::Dict{Tuple{Int,Int},Vector{Int}}
    cleared_physicals::Set{Tuple{Int,Int}}
end
_ModelNativeGeoKernel()=_ModelNativeGeoKernel(
    Dict{Int,NTuple{4,Float64}}(),Dict{Int,_ModelNativeGeoCurve}(),
    Dict{Int,NamedTuple{(:num_nodes,:kind,:coef,:reversed),
        Tuple{Int,Symbol,Float64,Bool}}}(),Dict{Int,Int}(),Dict{Int,Int}(),Dict{Int,Set{UInt64}}(),0,0,
    Dict{Int,Vector{Int}}(),Dict{Int,Vector{Int}}(),Dict{Int,Int}(),Dict{Int,Vector{Vector{Int}}}(),
    Dict{Int,_ModelNativePlaneFrameReceipt}(),Dict{Int,Int}(),0,0,
    Dict{Int,Vector{Int}}(),Dict{Int,Vector{Int}}(),0,0,
    Dict{Tuple{Int,Int},Vector{Int}}(),Set{Tuple{Int,Int}}())
Base.:(==)(a::_ModelNativeGeoKernel,b::_ModelNativeGeoKernel)=
    all(name->getfield(a,name)==getfield(b,name),fieldnames(_ModelNativeGeoKernel))

const _ModelImportedEntity=NamedTuple{(:kind,:parent,:partitions,:bbox),
    Tuple{String,Tuple{Int,Int},Vector{Int},NTuple{6,Float64}}}

include("ModelPeriodicUIDHistory.jl")

# Per-selected-field normalized record for `BoundaryLayer Field =`
# selections (upstream `BoundaryLayerField` options after `Field.cpp` list
# resolution). Entity tags are literal model tags; the per-face curve
# intersection upstream computes in `setupFor2d` happens at mesh time in
# `_model_surface_bl_specs` (`ModelBoundaryLayerField.jl`).
struct _ModelBoundaryLayerField
    tag::Int
    curves::Vector{Int}
    points::Vector{Int}
    fan_points::Vector{Int}
    fan_sizes::Vector{Int}
    excluded_surfaces::Vector{Int}
    hwall::Float64
    sizes::Vector{Float64}
    ratio::Float64
    hfar::Float64
    thickness::Float64
    quads::Bool
    fan_elements::Int
    beta_law::Bool
    beta::Float64
    nb_layers::Int
    intersect_metrics::Bool
    aniso_max::Float64
    curve_set::Set{Int}
    fan_set::Set{Int}
    excluded_set::Set{Int}
end

mutable struct ModelMeshingAttributes
    transfinite_curves::Dict{Int,NamedTuple{(:num_nodes,:kind,:coef,:reversed),
                                           Tuple{Int,Symbol,Float64,Bool}}}
    transfinite_surfaces::Dict{Int,NamedTuple{(:arrangement,:corners),
                                             Tuple{Symbol,Vector{Int}}}}
    transfinite_volumes::Dict{Int,Vector{Int}}
    recombine::Dict{Tuple{Int,Int},Float64}
    extrude::Dict{Tuple{Int,Int},_GeoExtrudeParams}
    # `ExtrudeParams::geo.Source`/`geo.Mode` per generated entity —
    # `(src_dim, signed_tag)`: `(0, p)` for a point-extruded generatrix
    # connector, `(1, ±c)` for a curve top copy or a lateral surface's
    # generatrix (the sign selects `copyMesh`'s reversed orientation), and
    # `(2, ±s)` for an extruded volume or its copied top surface.
    extrude_sources::Dict{Tuple{Int,Int},NTuple{2,Int}}
    # The `_ExtrudeSpec` transform record per generated entity — the sweep
    # kernels re-evaluate it at each `Layers` level's normalized parameter
    # (upstream `ExtrudeParams::Extrude(t)`).
    extrude_specs::Dict{Tuple{Int,Int},Any}
    smoothing::Dict{Tuple{Int,Int},Int}
    reverse::Dict{Tuple{Int,Int},Bool}
    algorithm::Dict{Tuple{Int,Int},Int}
    size_at_params::Dict{Tuple{Int,Int},Vector{Tuple{Vector{Float64},Float64}}}
    # Per-entity `MeshSizeFromBoundary`/`setSizeFromBoundary` int attribute —
    # upstream stores `(int)val` verbatim; `< 0` behaves as unset and falls
    # back to the global `lc_extend_from_boundary`.
    size_from_boundary::Dict{Tuple{Int,Int},Int}
    size_callback::Any
    compounds::Vector{Pair{Int,Vector{Int}}}
    outward_orientation::Set{Int}
    # GFace's retained STL is independent of its current mesh and reverse flag.
    orientation_stl::Dict{Int,Vector{_ModelMeshOrientationTriangle}}
    # GEO's source ReverseMesh flag survives changes to the live GFace flag.
    orientation_geo_reverse::Dict{Int,Bool}
    # Reverse constraints already applied to retained CAD surface cells.
    applied_surface_reverse::Set{Int}
    degenerated::Set{Int}
    quad_tri::Set{Int}
    order::Int
    transfinite_tri::Int
    # Generation-scoped mesh options mirrored into the model at mesh time
    # (upstream reads them from global `CTX` state): `Mesh.FlexibleTransfinite`
    # makes transfinite curve counts scale by `1/lcFactor`, `lc_factor` is
    # `Mesh.CharacteristicLengthFactor`/`Mesh.MeshSizeFactor` (one upstream
    # option under two names), `recombine_all`/`recombine_algo` are
    # `Mesh.RecombineAll`/`Mesh.RecombinationAlgorithm` — together they drive
    # meshGEdge's odd-count forcing for recombined boundaries.
    flexible_transfinite::Bool
    lc_factor::Float64
    recombine_all::Bool
    recombine_algo::Int
    # `Mesh.Recombine3DAll` (upstream `CTX::mesh.recombine3DAll`) — the
    # region-global form of `Recombine Volume`'s `recombine3D` attribute.
    # `Recombine3DLevel`/`Recombine3DConformity` are stored verbatim; upstream
    # only consumes them inside the `ALGO_3D_RTREE` `meshCombine3D` path,
    # which this kernel does not implement.
    recombine_3d_all::Bool
    recombine_3d_level::Int
    recombine_3d_conformity::Int
    recombine_topology_passes::Int
    recombine_node_repositioning::Int
    recombine_minimum_quality::Float64
    native_smoothing::Int
    native_max_iter_delaunay3d::Int
    second_order_linear::Bool
    # `Mesh.MeshSizeExtendFromBoundary` (upstream `lcExtendFromBoundary`):
    # the global mode per-entity records fall back to. 1 (default) extends
    # the largest incident boundary edge into surfaces/volumes, 2 extends
    # the smallest on the volume side; upstream's `Extend1dMeshIn2dSurfaces`
    # enables surfaces for `> 0` or `== -2`, `Extend2dMeshIn3dVolumes` for
    # `> 0` or `== -3`, and a resolved 0 disables.
    lc_extend_from_boundary::Int
    # Global Gmsh algorithm selections; nonzero per-Surface `algorithm`
    # attributes override `algorithm_2d`. Algorithm3D id2 aliases id1.
    # `algorithm_switch_on_failure` is `Mesh.AlgorithmSwitchOnFailure`: a
    # curved face whose Delaunay-family mesh fails isMeshValid is remeshed
    # with MeshAdapt.
    algorithm_switch_on_failure::Bool
    algorithm_2d::Int
    algorithm_3d::Int
    attached::Dict{Tuple{Int,Int},DiscreteEntity}
    mesh_authority::Union{Nothing,_ModelMeshAuthority}
    homology_requests::Vector{NamedTuple{(:kind,:domain,:subdomain,:dims),
        Tuple{String,Vector{Int},Vector{Int},Vector{Int}}}}
    # GModel's chain entity collections persist independently of mesh data.
    # Their element vertices take priority during vertex reassociation.
    chain_entities::Set{Tuple{Int,Int}}
    # A closed GEdge can move its singly incident Point's MVertex to point(t0).
    # Keep the producer's identity receipt independent of the geometric Point.
    native_curve_endpoints::Dict{Int,_ModelNativeCurveEndpoint}
    native_geo_kernel::_ModelNativeGeoKernel
    imported_entities::Dict{Tuple{Int,Int},_ModelImportedEntity}
    imported_num_partitions::Int
    # Ghost cells belong to the entity selected at each read-time event.
    # A partition number alone cannot recover this membership after Merge.
    imported_ghost_elements::Dict{Tuple{Int,Int},Vector{Tuple{UInt64,Int32}}}
    periodic_uid_history::Dict{Tuple{Int,Int},_ModelPeriodicUIDHistory}
    # `Mesh.AnisoMax` — bounds the BGM metric aspect ratio hmax/hmin at mesh
    # time (upstream `CTX::mesh.aniso_max`; 1e33 is the unbounded default).
    aniso_max::Float64
    # Per-vertex `Vertex::Typ`/`boundaryLayerIndex` merge class —
    # `(is_boundary_layer_typ, boundary_layer_index)`. Absent entries are the
    # ordinary `(false, 0)` class. `CompareTwoPoints` compares type and index
    # before position, so a boundary-layer copy only ever welds to a same
    # class coincident record, while an ordinary control copy carrying a
    # nonzero index stays coincident with the index-0 source it duplicated.
    point_bl::Dict{Int,Tuple{Bool,Int}}
    # Positional post-view store — upstream's `PView::list`: `.geo`
    # `Merge`/`Include` `.pos` payloads and `Plugin(...).Run` products append
    # in load order (`_geo_sync_meshing_options!` snapshots the geo store);
    # the API path keeps session views in creation order (`SESSION_VIEWS`).
    # Boundary-layer `Extrude`'s `Using View[i]` indexes this list the same
    # way upstream's `PView::list[i]` does.
    post_views::Vector{Any}
    # `BoundaryLayer Field = tag` selections — the resolved topological
    # consumer record (`GModel::getBoundaryLayerFields`). `Mesh n≥2`
    # installs one `_ModelBoundaryLayerField` per selected BoundaryLayer
    # field; `mesh_model_surface` grows the certified wall strip off each
    # listed boundary curve and refills the shrunken face.
    boundary_layer_fields::Dict{Int,_ModelBoundaryLayerField}
    # Generation-scoped: a primitive or Boolean solid fills from the meshes of
    # its own boundary Surfaces, like every other Region, instead of from its
    # compact analytic tessellation. The session generator sets it, because a
    # Region must conform to the Surface meshes it publishes and follow the
    # requested sizes; the analytic tessellation stays the product of the
    # direct `mesh_model_volume` call on a model that has no Surface meshes.
    conforming_solids::Bool
end

ModelMeshingAttributes() = ModelMeshingAttributes(
    Dict{Int,NamedTuple{(:num_nodes,:kind,:coef,:reversed),
                        Tuple{Int,Symbol,Float64,Bool}}}(),
    Dict{Int,NamedTuple{(:arrangement,:corners),Tuple{Symbol,Vector{Int}}}}(),
    Dict{Int,Vector{Int}}(),
    Dict{Tuple{Int,Int},Float64}(),
    Dict{Tuple{Int,Int},_GeoExtrudeParams}(),
    Dict{Tuple{Int,Int},NTuple{2,Int}}(),
    Dict{Tuple{Int,Int},Any}(),
    Dict{Tuple{Int,Int},Int}(),
    Dict{Tuple{Int,Int},Bool}(),
    Dict{Tuple{Int,Int},Int}(),
    Dict{Tuple{Int,Int},Vector{Tuple{Vector{Float64},Float64}}}(),
    Dict{Tuple{Int,Int},Int}(),
    nothing,
    Pair{Int,Vector{Int}}[],
    Set{Int}(),
    Dict{Int,Vector{_ModelMeshOrientationTriangle}}(),
    Dict{Int,Bool}(),
    Set{Int}(),
    Set{Int}(),
    Set{Int}(),
    1,
    0,
    false,
    1.0,
    false,
    1,
    false,
    0,
    0,
    5,
    true,
    0.01,
    1,
    0,
    false,
    1,
    true,
    6,
    1,
    Dict{Tuple{Int,Int},DiscreteEntity}(),
    nothing,
    NamedTuple{(:kind,:domain,:subdomain,:dims),
               Tuple{String,Vector{Int},Vector{Int},Vector{Int}}}[],
    Set{Tuple{Int,Int}}(),
    Dict{Int,_ModelNativeCurveEndpoint}(),
    _ModelNativeGeoKernel(),Dict{Tuple{Int,Int},_ModelImportedEntity}(),0,
    Dict{Tuple{Int,Int},Vector{Tuple{UInt64,Int32}}}(),
    Dict{Tuple{Int,Int},_ModelPeriodicUIDHistory}(),
    1e33,
    Dict{Int,Tuple{Bool,Int}}(),
    Any[],
    Dict{Int,_ModelBoundaryLayerField}(),
    false)

Base.:(==)(a::ModelMeshingAttributes,b::ModelMeshingAttributes)=
    all(n->getfield(a,n)==getfield(b,n),fieldnames(ModelMeshingAttributes))

include("ModelOCCEntityMap.jl")
include("ModelOCCShapeTypes.jl")

mutable struct GeoModel
    points::Dict{Int,NTuple{3,Float64}}
    point_size::Dict{Int,Float64}
    # Hidden per-vertex homogeneous coordinate, mirroring `Vertex::w` in
    # Gmsh's Geo.cpp: initialized to 1 and rewritten by `vecmat4x4` to row 3
    # of every transform matrix applied to the vertex. Sparse — only values
    # != 1.0 are stored (absent means 1.0). `Symmetry`'s upstream
    # `matrix[3][0] = B*C*F` quirk lets w drift off 1, after which it scales
    # the homogeneous column of every subsequent transform on that vertex.
    point_w::Dict{Int,Float64}
    curves::Dict{Int,NTuple{2,Int}}
    # Additional coincident vertices attached to a curve, mirroring the
    # control-point copies Gmsh's `Duplicata` creates for every duplicated
    # curve. Ordinary curves have no entry; transforms and coherence passes
    # treat them as part of the curve.
    curve_control_points::Dict{Int,Vector{Int}}
    # Native geometry kind per curve — :line (default), :circle, :ellipse, or
    # the spline family :spline/:bspline/:bezier/:nurbs. Arcs and splines carry
    # their ordered control points in `curve_control_points` ([start, center,
    # end] or [start, center, major, end] for arcs; the interpolation list for
    # splines); `curve_geometry` stores the `Plane{..}` hint normal on arcs and
    # the float32-rounded knot vector/degree/parameter interval on Nurbs,
    # mirroring Gmsh's `Curve` records.
    curve_types::Dict{Int,Symbol}
    curve_geometry::Dict{Int,NamedTuple}
    # Generated curve discretization — normalized parameters in each curve's
    # native range ([0,1] for built-in types; the OCC/Nurbs interval
    # otherwise), mirroring `GEdge::mesh_vertices`+`lines` once `Mesh 1` (or a
    # higher-dimension mesh that pre-meshes curves) ran. Cleared by entity
    # deletion and `Delete All`/`NewModel` like upstream's deMeshGEdge;
    # regenerated on every explicit `Mesh 1`.
    curve_params::Dict{Int,Vector{Float64}}
    loops::Dict{Int,Vector{Int}}
    surfaces::Dict{Int,Vector{Int}}
    # Native geometry kind per surface — :plane (default), :ruled, or :tric.
    # `surface_geometry` carries auxiliary parameters such as the `In Sphere`
    # center point Gmsh stores on surface-filling records.
    surface_types::Dict{Int,Symbol}
    surface_geometry::Dict{Int,NamedTuple}
    surface_loops::Dict{Int,Vector{Int}}
    volumes::Dict{Int,Vector{Int}}
    entity_names::Dict{Tuple{Int,Int},String}
    entity_visibility::Dict{Tuple{Int,Int},Int}
    entity_colors::Dict{Tuple{Int,Int},NTuple{4,Int}}
    attributes::Dict{String,Vector{String}}
    physical::Dict{Tuple{Int,Int},Vector{Int}}
    physical_names::Dict{Tuple{Int,Int},String}
    # `GEntity::physicals` — the signed, insertion-ordered physical tags each
    # entity carries. `.geo` sync rebuilds it (`gmsh_sign(member) * Num`),
    # `add_physical_group!` appends `(t>0 ? tag : -tag)`, and the observable
    # `m.physical` group view derives from its `abs` values.
    entity_physicals::Dict{Tuple{Int,Int},Vector{Int}}
    physical_tag_max::Int
    box_extents::Dict{Int,NTuple{6,Float64}}
    cylinders::Dict{Int,NamedTuple{(:center,:axis,:radius,:height),
                                   Tuple{NTuple{3,Float64},NTuple{3,Float64},Float64,Float64}}}
    spheres::Dict{Int,NamedTuple{(:center,:radius),Tuple{NTuple{3,Float64},Float64}}}
    cones::Dict{Int,NamedTuple{(:center,:axis,:r1,:r2,:height),
                               Tuple{NTuple{3,Float64},NTuple{3,Float64},Float64,Float64,Float64}}}
    # binary Booleans store (op,a,b); multi-operand results store
    # (op,operands::Vector{Int})
    booleans::Dict{Int,NamedTuple}
    # binary Booleans store (A,B) snapshots; multi-operand results store
    # (meshes::Vector{Mesh}, cell::Union{UInt64,Nothing}) — see
    # `_boolean_result_surface`
    boolean_operands::Dict{Int,Any}
    # extra volume tag → primary tag of a multi-component Boolean result
    boolean_components::Dict{Int,Int}
    periodic::Dict{Tuple{Int,Int},ModelPeriodicConstraint}
    embeds::Dict{Tuple{Int,Int},Vector{NTuple{2,Int}}}
    meshing::ModelMeshingAttributes
    discrete::Dict{Tuple{Int,Int},DiscreteEntity}
    next_tag::Vector{Int}
    # `GModel::getName`/`setName` — set by `.geo` `SetName`, reset by
    # `Delete All`/`NewModel`.
    name::String
    occ_kernel::_ModelNativeOCCKernel
    # Curve-loop records the model derives for `Extrude`/`Duplicata` surfaces.
    # Gmsh's derived surfaces carry no `EdgeLoop`, so these tags stay out of
    # `_maxLineLoopNum` (`newll`/`NEWREG()`) and yield to a later explicit
    # `Curve Loop(t)` declaration.
    derived_loops::Set{Int}
    # Reversed copies used by a built-in Volume with a negative shell.
    # They occupy no user-visible Surface Loop tag, just like derived wires.
    derived_surface_loops::Set{Int}
    # `Geometry.OldNewReg` as last synced by `.geo` execution (default 1):
    # with it, `Duplicata`/`Extrude` copies draw `NEWREG()` tags and a
    # coherence merge resets the per-dimension counters to the live maxima;
    # without it they use `getMaxTag(dim) + 1` and the counters only grow.
    old_newreg::Bool
    # `(maximum, length(loops))`: the largest declared (non-derived) curve
    # loop tag and the loop-table size it was counted at. An automatic tag is
    # that maximum plus one; the maximum is recounted only when the table
    # changed size behind the allocator.
    loop_tag_cache::NTuple{2,Int}
    # `(maximum, length(surface_loops))` for the surface-loop tags.
    surface_loop_tag_cache::NTuple{2,Int}
    # Installation order of every stored periodic relation, keyed like
    # `periodic`. Upstream sets a vertex's mesh master in each
    # `GEdge::setMeshMaster` call on a curve it bounds, so the curve relation
    # installed last on a vertex names the vertex's master.
    periodic_order::Dict{Tuple{Int,Int},Int}
end

"""
    GeoModel()

Create an empty native geometry model. Entity tags are positive 32-bit integers;
passing `tag=0` to an `add_*!` function allocates the next tag in that entity
dimension. Geometry is added explicitly and can then be meshed with
[`mesh_model_surface`](@ref) or [`mesh_model_volume`](@ref).
"""
GeoModel() = GeoModel(Dict{Int,NTuple{3,Float64}}(), Dict{Int,Float64}(),
                      Dict{Int,Float64}(),
                      Dict{Int,NTuple{2,Int}}(), Dict{Int,Vector{Int}}(),
                      Dict{Int,Symbol}(), Dict{Int,NamedTuple}(),
                      Dict{Int,Vector{Float64}}(),
                      Dict{Int,Vector{Int}}(), Dict{Int,Vector{Int}}(),
                      Dict{Int,Symbol}(), Dict{Int,NamedTuple}(),
                      Dict{Int,Vector{Int}}(), Dict{Int,Vector{Int}}(),
                      Dict{Tuple{Int,Int},String}(),
                      Dict{Tuple{Int,Int},Int}(),
                      Dict{Tuple{Int,Int},NTuple{4,Int}}(),
                      Dict{String,Vector{String}}(),
                      Dict{Tuple{Int,Int},Vector{Int}}(),
                      Dict{Tuple{Int,Int},String}(),
                      Dict{Tuple{Int,Int},Vector{Int}}(),
                      0,
                      Dict{Int,NTuple{6,Float64}}(),
                      Dict{Int,NamedTuple{(:center,:axis,:radius,:height),
                           Tuple{NTuple{3,Float64},NTuple{3,Float64},Float64,Float64}}}(),
                      Dict{Int,NamedTuple{(:center,:radius),Tuple{NTuple{3,Float64},Float64}}}(),
                      Dict{Int,NamedTuple{(:center,:axis,:r1,:r2,:height),
                           Tuple{NTuple{3,Float64},NTuple{3,Float64},Float64,Float64,Float64}}}(),
                      Dict{Int,NamedTuple{(:op,:a,:b),Tuple{Symbol,Int,Int}}}(),
                      Dict{Int,Tuple{Mesh,Mesh}}(),
                      Dict{Int,Int}(),
                      Dict{Tuple{Int,Int},ModelPeriodicConstraint}(),
                      Dict{Tuple{Int,Int},Vector{NTuple{2,Int}}}(),
                      ModelMeshingAttributes(),
                      Dict{Tuple{Int,Int},DiscreteEntity}(),
                      Int[0,0,0,0],
                      "",
                      _ModelNativeOCCKernel(),
                      Set{Int}(),
                      Set{Int}(),
                      true,
                      (0,0),
                      (0,0),
                      Dict{Tuple{Int,Int},Int}())

include("ModelMeshProjection.jl")

function _tag(value, caller, dim::Int)
    value isa Integer || throw(ArgumentError("$caller: tag must be an integer"))
    value isa Bool && throw(ArgumentError("$caller: tag must not be Bool"))
    value<0 && throw(ArgumentError("$caller: tag must be non-negative"))
    value>typemax(Int32) && throw(ArgumentError("$caller: tag exceeds Int32"))
    return Int(value)
end

# A member of a Physical group: a negative tag names the reversed entity.
_signed_member_tag(value,caller,dim::Int)=value isa Integer && value<0 ?
    -_tag(-value,caller,dim) : _tag(value,caller,dim)

function _signed_curve_tag(value, caller)
    value isa Integer || throw(ArgumentError("$caller: curve tag must be an integer"))
    value isa Bool && throw(ArgumentError("$caller: curve tag must not be Bool"))
    (-typemax(Int32)<=value<=typemax(Int32)) || throw(ArgumentError(
        "$caller: curve tag magnitude exceeds Int32"))
    return Int(value)
end

function _signed_surface_tag(value, caller)
    value isa Integer || throw(ArgumentError("$caller: surface tag must be an integer"))
    value isa Bool && throw(ArgumentError("$caller: surface tag must not be Bool"))
    (-typemax(Int32)<=value<=typemax(Int32)) || throw(ArgumentError(
        "$caller: surface tag magnitude exceeds Int32"))
    return Int(value)
end

function _dimension(value, caller)
    value isa Integer || throw(ArgumentError("$caller: dimension must be an integer"))
    value isa Bool && throw(ArgumentError("$caller: dimension must not be Bool"))
    (0<=value<=3) || throw(ArgumentError("$caller: dimension must be in 0:3"))
    return Int(value)
end

function _query_dimension(value,caller)
    value isa Integer || throw(ArgumentError(
        "$caller: dimension must be an integer"))
    value isa Bool && throw(ArgumentError(
        "$caller: dimension must not be Bool"))
    value==-1 || 0<=value<=3 || throw(ArgumentError(
        "$caller: dimension must be -1 or in 0:3"))
    return Int(value)
end

# `requested == 0` is the public auto-allocation sentinel. `.geo` execution
# additionally needs Gmsh's `addX(int &tag)` convention — `tag < 0` auto-assigns
# while `tag == 0` stays literal — so `literal_zero` inserts at tag 0.
function _alloc_tag!(m::GeoModel, dim::Int, requested::Int, caller;
                     literal_zero::Bool=false)
    if requested==0 && !literal_zero
        # `getMaxTag(dim) + 1` is a C++ `int` increment — a bump past
        # INT32_MAX wraps to INT32_MIN, and `setMaxTag(dim, max(cur, num))`
        # then keeps the larger previous maximum (a wrapped counter stays
        # pinned at INT32_MAX).
        candidate=Int(reinterpret(Int32,(Int64(m.next_tag[dim+1])+1) % UInt32))
        while haskey(m.discrete,(dim,candidate))
            candidate=Int(reinterpret(Int32,(Int64(candidate)+1) % UInt32))
        end
        m.next_tag[dim+1]=max(m.next_tag[dim+1],candidate)
        return candidate
    end
    m.next_tag[dim+1]=max(m.next_tag[dim+1], requested)
    return requested
end

# `GModel::getMaxPhysicalNumber(dim)` — the largest `abs` physical tag carried
# by a dimension-`dim` entity (the synchronized view), or 0 when none exists.
function _max_entity_physical_number(m::GeoModel, dimension::Int)
    found=0
    for ((d,_),pnums) in m.entity_physicals
        d==dimension || continue
        for pnum in pnums
            a=abs(pnum)
            a>found && (found=a)
        end
    end
    return found
end

function _alloc_physical_tag(m::GeoModel, requested::Int, caller;
                             literal_tag::Bool=false, dimension::Int=-1)
    # `.geo` `Physical X(FExpr)` takes a raw `(int)` tag — 0 and negatives are
    # literal (`GEO_Internals::modifyPhysicalGroup` auto-assigns only for the
    # `"name"`-only form, which callers resolve before reaching here).
    literal_tag && return requested
    requested!=0 && return requested
    # `gmsh::model::addPhysicalGroup` auto-assigns
    # `max(getMaxPhysicalNumber(dim), getMaxPhysicalTag()) + 1` — the larger of
    # the synced per-dimension view and the stored global counter.
    current=if dimension<0
        m.physical_tag_max
    else
        max(m.physical_tag_max,_max_entity_physical_number(m,dimension))
    end
    current<typemax(Int32) || throw(ArgumentError(
        "$caller: no automatic physical tags remain"))
    return current+1
end

# An automatic loop tag is the largest live loop tag plus one, like OCC's
# `_recomputeMaxTag` for its wire and shell tags; the `.geo` path resolves
# `newll`/`newsl` itself and hands the model explicit tags. The largest tag is
# cached with the table size it was counted at, and every tag this allocator
# hands out or is asked for is recorded as about to enter the table, so a run
# of allocations costs O(1) each. Only a change of table size by another
# path — an insertion that bypassed the allocator, a removal — recounts.
function _alloc_surface_loop_tag(m::GeoModel,requested::Int,caller;
                                 literal_zero::Bool=false)
    if requested!=0 || literal_zero
        _yield_derived_surface_loop!(m,requested)
        _surface_loop_tag_reserved!(m,requested)
        return requested
    end
    current=_surface_loop_tag_max(m)
    # A loop at the next tag means the table changed behind the cache.
    if haskey(m.surface_loops,current+1) && !(current+1 in m.derived_surface_loops)
        m.surface_loop_tag_cache=(0,-1)
        current=_surface_loop_tag_max(m)
    end
    current<typemax(Int32) || throw(ArgumentError(
        "$caller: no automatic Surface Loop tags remain"))
    _yield_derived_surface_loop!(m,current+1)
    _surface_loop_tag_reserved!(m,current+1)
    return current+1
end

function _surface_loop_tag_max(m::GeoModel)
    cached,count=m.surface_loop_tag_cache
    count==length(m.surface_loops) && return cached
    current=0
    for t in keys(m.surface_loops)
        t in m.derived_surface_loops || (current=max(current,t))
    end
    m.surface_loop_tag_cache=(current,length(m.surface_loops))
    return current
end

# Surface-loop tag `t` is about to enter the table (a present `t` keeps its
# size).
function _surface_loop_tag_reserved!(m::GeoModel,t::Int)
    current=_surface_loop_tag_max(m)
    count=length(m.surface_loops)+(haskey(m.surface_loops,t) ? 0 : 1)
    m.surface_loop_tag_cache=(max(current,t),count)
    return nothing
end

# Curve-loop tags live in their own Gmsh namespace (`_maxLineLoopNum`), not the
# curve counter — `Curve Loop() = {1}` after `Circle(7)` still yields loop 1.
function _alloc_curve_loop_tag(m::GeoModel,requested::Int,caller;
                               literal_zero::Bool=false)
    if requested!=0 || literal_zero
        _curve_loop_tag_reserved!(m,requested)
        return requested
    end
    current=_declared_loop_max(m)
    # A declared loop at the next tag means the table changed behind the
    # cache; a derived loop there yields to the new declaration.
    if haskey(m.loops,current+1) && !(current+1 in m.derived_loops)
        m.loop_tag_cache=(0,-1)
        current=_declared_loop_max(m)
    end
    current<typemax(Int32) || throw(ArgumentError(
        "$caller: no automatic Curve Loop tags remain"))
    _curve_loop_tag_reserved!(m,current+1)
    return current+1
end

# Largest curve-loop tag outside the derived (`Extrude`/`Duplicata`) records.
function _declared_loop_max(m::GeoModel)
    cached,count=m.loop_tag_cache
    count==length(m.loops) && return cached
    mx=0
    for t in keys(m.loops)
        t in m.derived_loops || (mx=max(mx,t))
    end
    m.loop_tag_cache=(mx,length(m.loops))
    return mx
end

# Declared curve-loop tag `t` is about to enter the table (a present `t`
# keeps its size).
function _curve_loop_tag_reserved!(m::GeoModel,t::Int)
    current=_declared_loop_max(m)
    count=length(m.loops)+(haskey(m.loops,t) ? 0 : 1)
    m.loop_tag_cache=(max(current,t),count)
    # The tag of a removed OpenCASCADE face's loop can be taken again.
    delete!(m.occ_kernel.face_loops,t)
    return nothing
end

# A derived loop occupying the tag of an explicit `Curve Loop(t)` declaration
# moves to a fresh tag (rewiring its surfaces) — upstream the derived surface
# has no loop record that could clash.
function _yield_derived_loop!(m::GeoModel,t::Int)
    (haskey(m.loops,t) && t in m.derived_loops) || return nothing
    fresh=maximum(keys(m.loops))+1
    m.loops[fresh]=pop!(m.loops,t)
    delete!(m.derived_loops,t);push!(m.derived_loops,fresh)
    for (s,ls) in m.surfaces
        any(l->abs(l)==t,ls) || continue
        m.surfaces[s]=Int[abs(l)==t ? (l<0 ? -fresh : fresh) : l for l in ls]
    end
    return nothing
end

function _yield_derived_surface_loop!(m::GeoModel,t::Int)
    t in m.derived_surface_loops || return nothing
    delete!(m.derived_surface_loops,t)
    haskey(m.surface_loops,t) || return nothing
    fresh=_geo_next_surface_loop_tag(m)
    m.surface_loops[fresh]=pop!(m.surface_loops,t)
    push!(m.derived_surface_loops,fresh)
    for shells in values(m.volumes)
        replace!(shells,t=>fresh)
    end
    return nothing
end

# SetSurfaceGeneratrices reverses both the traversal and the edge signs.
# SetVolumeSurfaces negates the face uses without reordering them. Materialize
# these local uses so other surfaces and volumes can still use the same loop
# with its original orientation. Hole/cavity reversal is applied separately.
function _geo_oriented_wires(m::GeoModel,wires,tag)
    all(>=(0),wires) && return wires
    result=copy(wires)
    for (i,wire) in pairs(wires)
        wire<0 || continue
        loop=_geo_derived_loop_tag(m,tag)
        m.loops[loop]=Int[-e for e in Iterators.reverse(m.loops[-wire])]
        push!(m.derived_loops,loop)
        result[i]=loop
    end
    return result
end

function _geo_oriented_shells(m::GeoModel,shells)
    all(>=(0),shells) && return shells
    result=copy(shells)
    for (i,shell) in pairs(shells)
        shell<0 || continue
        loop=_geo_next_surface_loop_tag(m)
        m.surface_loops[loop]=-m.surface_loops[-shell]
        push!(m.derived_surface_loops,loop)
        result[i]=loop
    end
    return result
end

function _finite3(x,y,z,caller)
    p=try (Float64(x),Float64(y),Float64(z)) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: coordinates must be Float64-representable"))
    end
    all(isfinite,p) || throw(ArgumentError("$caller: coordinates must be finite"))
    return p
end

function _finite_vector3(value, caller, what)
    values=try
        Tuple(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: $what must be an iterable with three components"))
    end
    length(values)==3 || throw(ArgumentError(
        "$caller: $what must have exactly three components"))
    return _finite3(values[1],values[2],values[3],caller)
end

function _finite_scalar(value, caller, what)
    result=try
        Float64(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: $what must be Float64-representable"))
    end
    isfinite(result) || throw(ArgumentError("$caller: $what must be finite"))
    return result
end

function _finite_result(values, caller)
    all(isfinite,values) || throw(ArgumentError(
        "$caller: transformed geometry must remain finite"))
    return values
end

"""
    add_point!(model, x, y, z; tag=0, mesh_size=1.0) -> tag

Add a point with finite coordinates and a positive characteristic mesh size.
`tag=0` requests automatic tag allocation.
"""
function add_point!(m::GeoModel, x, y, z; tag::Integer=0, mesh_size::Real=1.0,
                    _zero_literal::Bool=false)
    caller="add_point!"
    p=_finite3(x,y,z,caller)
    h=try Float64(mesh_size) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: mesh_size must be Float64-representable"))
    end
    (isfinite(h) && h>0) || throw(ArgumentError("$caller: mesh_size must be positive"))
    t=_alloc_tag!(m,0,_tag(tag,caller,0),caller;literal_zero=_zero_literal)
    (haskey(m.points,t) || haskey(m.discrete,(0,t))) && throw(ArgumentError("$caller: Point[$t] already exists"))
    m.points[t]=p; m.point_size[t]=h
    return t
end

"""
    set_point_mesh_size!(model, points, mesh_size)

Set one finite, positive mesh-size constraint on existing Point tags. The update
is atomic: every tag and the size are validated before the model is changed.
"""
function set_point_mesh_size!(m::GeoModel,points,mesh_size)
    caller="set_point_mesh_size!"
    (points isa AbstractVector || points isa Tuple) || throw(ArgumentError(
        "$caller: points must be a vector or tuple of Point tags"))
    tags=unique(Int[_tag(point,caller,0) for point in points])
    isempty(tags) && throw(ArgumentError(
        "$caller: points must contain at least one Point tag"))
    mesh_size isa Real || throw(ArgumentError(
        "$caller: mesh_size must be a real number"))
    mesh_size isa Bool && throw(ArgumentError(
        "$caller: mesh_size must not be Bool"))
    size=try
        Float64(mesh_size)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError(
            "$caller: mesh_size must be Float64-representable"))
    end
    (isfinite(size) && size>0) || throw(ArgumentError(
        "$caller: mesh_size must be finite and positive"))
    # A discrete Point (one read from a mesh file) keeps a prescribed size too.
    for tag in tags
        haskey(m.points,tag) || haskey(m.discrete,(0,tag)) || throw(ArgumentError(
            "$caller: unknown Point[$tag]"))
    end
    for tag in tags
        m.point_size[tag]=size
        haskey(m.points,tag) && _native_geo_kernel_update_point!(m,tag)
    end
    return nothing
end

"""
    add_line!(model, start, stop; tag=0) -> tag

Add a straight curve between two distinct existing point tags.
"""
function add_line!(m::GeoModel, a, b; tag::Integer=0, _zero_literal::Bool=false)
    caller="add_line!"
    ta=_tag(a,caller,1); tb=_tag(b,caller,1)
    ta==tb && throw(ArgumentError("$caller: line endpoints must be distinct"))
    haskey(m.points,ta) || throw(ArgumentError("$caller: unknown Point[$ta]"))
    haskey(m.points,tb) || throw(ArgumentError("$caller: unknown Point[$tb]"))
    t=_alloc_tag!(m,1,_tag(tag,caller,1),caller;literal_zero=_zero_literal)
    (haskey(m.curves,t) || haskey(m.discrete,(1,t))) && throw(ArgumentError("$caller: Curve[$t] already exists"))
    m.curves[t]=(ta,tb)
    return t
end

# Periodic slave/master lists may carry signs: for a transform-free curve
# relation Gmsh derives the orientation from `sign(slave*master)`, and every
# lookup resolves `abs(tag)` (`addPeriodicEdge`/`addPeriodicFace`).
function _periodic_signed_tag(value,caller::AbstractString,name::AbstractString)
    value isa Integer || throw(ArgumentError(
        "$caller: $name tag must be an integer"))
    value isa Bool && throw(ArgumentError("$caller: $name tag must not be Bool"))
    (-typemax(Int32)<=value<=typemax(Int32)) || throw(ArgumentError(
        "$caller: $name tag magnitude exceeds Int32"))
    return Int(value)
end

function _periodic_entity_tags(values,dim::Int,caller::AbstractString,
                               name::AbstractString)
    (values isa AbstractVector || values isa Tuple) || throw(ArgumentError(
        "$caller: $name entities must be a vector or tuple"))
    return Int[_periodic_signed_tag(value,caller,name) for value in values]
end

function _model_periodic_tolerance(value,caller::AbstractString)
    value isa Bool && throw(ArgumentError("$caller: atol must not be Bool"))
    value isa Real || throw(ArgumentError("$caller: atol must be real"))
    tolerance=try
        Float64(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: atol must be Float64-representable"))
    end
    (isfinite(tolerance) && tolerance>=0) || throw(ArgumentError(
        "$caller: atol must be finite and non-negative"))
    return tolerance
end

function _model_affine_point(coefficients,translation,p,caller,index::Int)
    a11,a21,a31,a12,a22,a32,a13,a23,a33=coefficients
    x,y,z=p
    return (
        _affine_coordinate(0.0,translation[1],a11,a12,a13,x,y,z,
                           0.0,0.0,0.0,caller,index),
        _affine_coordinate(0.0,translation[2],a21,a22,a23,x,y,z,
                           0.0,0.0,0.0,caller,index),
        _affine_coordinate(0.0,translation[3],a31,a32,a33,x,y,z,
                           0.0,0.0,0.0,caller,index),
    )
end

@inline _model_point_distance(a,b)=
    hypot(a[1]-b[1],a[2]-b[2],a[3]-b[3])

# Geometric curve length — the `GEdge::length()` the transfinite wall laws
# scale their height against. `Line` takes the chord directly; every other
# kind integrates the evaluator at Gmsh's integration precision (the same
# convention `mesh_curve`'s grader uses).
function _model_curve_length(m::GeoModel,curve::Int,caller::AbstractString)
    length1=if _curve_type(m,curve)===:line
        a,b=m.curves[curve];p=m.points[a];q=m.points[b]
        hypot(q[1]-p[1],q[2]-p[2],q[3]-p[3])
    else
        t0,t1=_model_curve_param_bounds(m,curve,caller)
        γ=u->_model_curve_point(m,curve,u,caller)
        curve_length(γ;t0=t0,t1=t1,
                     integration_precision=_GMSH_INTEGRATION_PRECISION)
    end
    (isfinite(length1) && length1>0) || throw(ArgumentError(
        "$caller: Curve[$curve] must have finite positive geometric length"))
    return length1
end

include("ModelTopologyQueries.jl")
include("ModelIdentity.jl")
include("ModelRemoval.jl")
include("ModelEntityState.jl")
include("ModelSpatialQueries.jl")
include("ModelEntityMetadata.jl")
include("ModelEntityEvaluation.jl")
include("ModelDiscreteCurveGeometry.jl")
include("ModelHighOrderArcGeometry.jl")
include("ModelHighOrderCurveGeometry.jl")
include("ModelHighOrderSplineGeometry.jl")
include("ModelHomologyNativeGeometry.jl")
include("ModelHomologyNativeCells.jl")
include("ModelHomologyNativeReduction.jl")
include("ModelHomologyNativeNormalForms.jl")
include("ModelHomologyNativeChains.jl")
include("ModelHomologyNative.jl")
include("ModelMeshingAttributes.jl")
include("ModelClassifyFaces.jl")    # Gmsh's classifyFaces, step by step
include("ModelDiscreteTopology.jl")   # Gmsh's createTopologyFromMesh
include("ModelMeshOrientationFrontend.jl")
include("ModelTransforms.jl")
include("ModelCurved.jl")
include("ModelOCCArcGeometry.jl")
include("ModelSplines.jl")
include("ModelNURBSSurfaces.jl")
include("ModelOCCCurves.jl")
include("ModelNURBSProjectionCache.jl")
include("ModelNURBSProjectionLinear.jl")
include("ModelNURBSProjectionRoot.jl")
include("ModelNURBSProjectionSeeds.jl")
include("ModelOCCShapeRegistry.jl")
include("ModelOCCCurveShapes.jl")
include("ModelOCCSpline.jl")
include("ModelOCCPlaneShapes.jl")
include("ModelOCCVolumeShapes.jl")
include("ModelOCCCornerOps.jl")
include("ModelOCCPrimitiveShapes.jl")
include("ModelOCCTransforms.jl")
include("ModelOCCQueries.jl")
include("ModelOCCMeasures.jl")
include("ModelOCCClosest.jl")
include("ModelOCCSweep.jl")
include("ModelStructuralKey.jl")
include("ModelBoolean.jl")
include("ModelOCCBoolean.jl")
include("ModelOCCBooleanLowDim.jl")
include("ModelOCCNurbsConvert.jl")
include("ModelOCCLoft.jl")
include("ModelOCCFilletCorners.jl")
include("ModelOCCExplorerOrder.jl")
include("ModelOCCImport.jl")
include("ModelOCCIGES.jl")

@inline function _model_periodic_entity_label(dim::Int)
    dim==1 && return "Curve"
    dim==2 && return "Surface"
    dim==3 && return "Volume"
    return "Entity($dim)"
end

function _model_periodic_surface_points(
    m::GeoModel,surface::Int,caller::AbstractString;
    include_embeddings::Bool)
    points=_model_points_of(m,[(2,surface)],caller)
    if include_embeddings
        embedded_points,embedded_curves=
            _model_surface_embedding_tags(m,surface,caller)
        append!(points,embedded_points)
        for curve in embedded_curves
            append!(points,m.curves[curve])
        end
    end
    sort!(unique!(points))
    isempty(points) && throw(ArgumentError(
        "$caller: Surface[$surface] has no boundary points"))
    # A disk bounded by one closed curve (the end face of a torus segment
    # in examples/boolean/periodic.geo) has a single point; Gmsh pairs it
    # through the affine map like any other. The projection check needs
    # three points to define a chart.
    if length(points)>=3
        coordinates=NTuple{3,Float64}[m.points[point] for point in points]
        _model_surface_projection(coordinates,points,surface,caller)
    end
    return points
end

function _model_periodic_loop_signature(
    m::GeoModel,loop::Int,point_map::Dict{Int,Int})
    points=_loop_points(m,loop)
    edges=NTuple{2,Int}[]
    for index in eachindex(points)
        first_point=point_map[points[index]]
        second_point=point_map[points[mod1(index+1,length(points))]]
        push!(edges,first_point<second_point ?
                    (first_point,second_point) : (second_point,first_point))
    end
    sort!(edges)
    return Tuple(edges)
end

function _model_periodic_surface_topology(
    m::GeoModel,slave::Int,master::Int,point_map::Dict{Int,Int},
    caller::AbstractString;include_embeddings::Bool)
    slave_identity=Dict(point=>point for point in
        _model_periodic_surface_points(
            m,slave,caller;include_embeddings=include_embeddings))
    slave_loops=m.surfaces[slave];master_loops=m.surfaces[master]
    length(slave_loops)==length(master_loops) || throw(ArgumentError(
        "$caller: Surface[$slave] and Surface[$master] loop counts differ"))
    _model_periodic_loop_signature(m,first(master_loops),point_map)==
        _model_periodic_loop_signature(m,first(slave_loops),slave_identity) ||
        throw(ArgumentError(
            "$caller: affine map does not preserve the outer boundary of " *
            "Surface[$master] -> Surface[$slave]"))
    master_holes=sort!([_model_periodic_loop_signature(m,loop,point_map)
                        for loop in Iterators.drop(master_loops,1)])
    slave_holes=sort!([_model_periodic_loop_signature(m,loop,slave_identity)
                       for loop in Iterators.drop(slave_loops,1)])
    master_holes==slave_holes || throw(ArgumentError(
        "$caller: affine map does not preserve the holes of " *
        "Surface[$master] -> Surface[$slave]"))
    include_embeddings || return nothing

    slave_points,slave_curves=
        _model_surface_embedding_tags(m,slave,caller)
    master_points,master_curves=
        _model_surface_embedding_tags(m,master,caller)
    sort!(Int[point_map[point] for point in master_points])==
        sort!(copy(slave_points)) || throw(ArgumentError(
            "$caller: periodic surfaces have different embedded points"))
    function curve_signatures(curves,map)
        signatures=NTuple{2,Int}[]
        for curve in curves
            first_point,second_point=m.curves[curve]
            first_mapped=map[first_point];second_mapped=map[second_point]
            push!(signatures,first_mapped<second_mapped ?
                  (first_mapped,second_mapped) :
                  (second_mapped,first_mapped))
        end
        sort!(signatures)
        return signatures
    end
    curve_signatures(master_curves,point_map)==
        curve_signatures(slave_curves,slave_identity) || throw(ArgumentError(
            "$caller: periodic surfaces have different embedded curves"))
    return nothing
end

function _model_periodic_surface_point_map(
    m::GeoModel,slave::Int,master::Int,affine,atol::Float64,
    caller::AbstractString;include_embeddings::Bool)
    slave_points=_model_periodic_surface_points(
        m,slave,caller;include_embeddings=include_embeddings)
    master_points=_model_periodic_surface_points(
        m,master,caller;include_embeddings=include_embeddings)
    # Faces sharing an edge (a rotation about it) keep the shared points
    # fixed: upstream maps each to itself through the same search below.
    length(slave_points)==length(master_points) || throw(ArgumentError(
        "$caller: Surface[$slave] and Surface[$master] point counts differ"))
    coefficients,translation=_periodic_affine_3x4(affine)
    point_map=Dict{Int,Int}()
    mapped_slaves=Set{Int}()
    for (index,master_point) in pairs(master_points)
        expected=_model_affine_point(
            coefficients,translation,m.points[master_point],caller,index)
        # `GFace::setMeshMaster` scans the slave vertex set in tag order and
        # keeps the first point inside `geom.tolerance*lc` — coincident slave
        # points are not an error until the bijection check below.
        slave_point=0
        dist_min=Inf
        for candidate in slave_points
            distance=_model_point_distance(m.points[candidate],expected)
            dist_min=min(dist_min,distance)
            if distance<atol
                slave_point=candidate
                break
            end
        end
        slave_point==0 && throw(ArgumentError(
            "$caller: no corresponding point $master_point for periodic " *
            "connection of surface $master to $slave (min. distance = " *
            "$dist_min, tolerance = $atol)"))
        point_map[master_point]=slave_point
        push!(mapped_slaves,slave_point)
    end
    length(mapped_slaves)==length(master_points) || throw(ArgumentError(
        "$caller: could not find all point correspondences for the " *
        "periodic connection from surface $master to $slave"))
    _model_periodic_surface_topology(
        m,slave,master,point_map,caller;
        include_embeddings=include_embeddings)
    return point_map
end

# `GFace::setMeshMaster(master, tfo)`'s induced-edge resolution: every slave
# boundary edge (`l_edges`, in loop order) and embedded edge must resolve a
# master counterpart through the vertex correspondence. Directed endpoint
# signatures give the unique forward/backward match; several candidates
# disambiguate by comparing the transformed parametric midpoint inside
# `localbb.diag()*1e-3`, then the transformed sampled bounding box — the same
# order and tolerances as upstream (`GEdge::bounds(true)` samples three
# parameter points, `point(0.5*(low+high))` is the mid). `on_match(slave,
# master)` fires per resolved edge, in upstream's multimap order — slave
# edges sorted by their `(begin, end)` vertex tags, boundary before embedded
# among equal keys — so the executor can emit Gmsh's `Setting curve master`
# progress lines. Returns `(point_map, pairs)` where `pairs` lists
# `slave_curve => master_curve` in that order.
function _model_periodic_surface_edge_map(
        m::GeoModel,slave::Int,master::Int,affine,atol::Float64,
        caller::AbstractString;on_match=nothing)
    function edge_order(surface::Int)
        curves=Int[];seen=Set{Int}()
        for loop in m.surfaces[surface],signed in m.loops[loop]
            curve=abs(signed)
            curve in seen || (push!(seen,curve);push!(curves,curve))
        end
        _,embedded=_model_surface_embedding_tags(m,surface,caller)
        return vcat(curves,embedded)
    end
    slave_edges=edge_order(slave);master_edges=edge_order(master)
    length(slave_edges)==length(master_edges) || throw(ArgumentError(
        "$caller: different number of curves ($(length(slave_edges)) vs " *
        "$(length(master_edges))) for periodic correspondence between " *
        "surfaces $master and $slave"))
    point_map=_model_periodic_surface_point_map(
        m,slave,master,affine,atol,caller;include_embeddings=true)
    slave_to_master=Dict{Int,Int}(slave_point=>master_point
        for (master_point,slave_point) in point_map)
    master_lookup=Dict{NTuple{2,Int},Vector{Int}}()
    for curve in master_edges
        endpoints=m.curves[curve]
        push!(get!(Vector{Int},master_lookup,endpoints),curve)
    end
    coefficients,translation=_periodic_affine_3x4(affine)
    # `localbb`/`localp` are computed once per slave edge upstream — lazily
    # here since the unique-match path never consults them.
    function slave_geometry(edge::Int)
        midpoint=try
            lower,upper=model_parametrization_bounds(m,1,edge)
            _model_curve_point(
                m,edge,0.5*(lower[1]+upper[1]),caller)
        catch err
            err isa InterruptException && rethrow()
            nothing
        end
        return midpoint
    end
    function edge_bbox(edge::Int)
        lower,upper=model_parametrization_bounds(m,1,edge)
        corners=[_model_curve_point(
            m,edge,lower[1]+(index-1)/2*(upper[1]-lower[1]),caller)
                 for index in 1:3]
        lo=ntuple(axis->minimum(point->point[axis],corners),3)
        hi=ntuple(axis->maximum(point->point[axis],corners),3)
        return lo,hi
    end
    pairs=Pair{Int,Int}[]
    pair_reversed=Bool[]
    # The multimap orders by (begin, end) vertex tags; equal keys keep
    # insertion order (boundary first, then embedded).
    ordered_slave=sort(slave_edges;by=curve->m.curves[curve])
    for curve in ordered_slave
        s0,s1=m.curves[curve]
        mb0=slave_to_master[s0];mb1=slave_to_master[s1]
        forward_list=get(master_lookup,(mb0,mb1),Int[])
        backward_list=get(master_lookup,(mb1,mb0),Int[])
        master_curve=nothing
        curve_reversed=false
        if length(forward_list)==1 && (isempty(backward_list) || mb0==mb1)
            master_curve=forward_list[1]
        elseif length(backward_list)==1 && (isempty(forward_list) || mb0==mb1)
            master_curve=backward_list[1]
            curve_reversed=true
        else
            local_lo,local_hi=edge_bbox(curve)
            tolerance=1e-3*_model_point_distance(local_lo,local_hi)
            local_mid=slave_geometry(curve)
            for (candidates,reversed) in
                    ((forward_list,false),(backward_list,true))
                master_curve===nothing || break
                isempty(candidates) && continue
                for candidate in candidates
                    master_mid=try
                        lower,upper=model_parametrization_bounds(m,1,candidate)
                        point=_model_curve_point(
                            m,candidate,0.5*(lower[1]+upper[1]),caller)
                        _model_affine_point(
                            coefficients,translation,point,caller,1)
                    catch err
                        err isa InterruptException && rethrow()
                        nothing
                    end
                    if local_mid!==nothing && master_mid!==nothing &&
                            _model_point_distance(local_mid,master_mid)<tolerance
                        master_curve=candidate
                        curve_reversed=reversed
                        break
                    end
                    lo,hi=edge_bbox(candidate)
                    mapped_lo=_model_affine_point(
                        coefficients,translation,lo,caller,1)
                    mapped_hi=_model_affine_point(
                        coefficients,translation,hi,caller,1)
                    if _model_point_distance(mapped_lo,local_lo)<tolerance &&
                            _model_point_distance(mapped_hi,local_hi)<tolerance
                        master_curve=candidate
                        curve_reversed=reversed
                        break
                    end
                end
            end
        end
        master_curve===nothing && throw(ArgumentError(
            "$caller: could not find counterpart of curve $curve with end " *
            "points $s0 $s1 (corresponding to curve with end points " *
            "$mb0 $mb1) in surface $master"))
        # `if(masterEdge->getMeshMaster() != localEdge)`: an edge shared by
        # both faces maps onto itself and gets no curve master.
        on_match===nothing || curve==master_curve || on_match(curve,master_curve)
        push!(pairs,curve=>master_curve)
        push!(pair_reversed,curve_reversed)
    end
    return point_map,pairs,pair_reversed
end

function _model_periodic_dependency_parents(
    constraints,caller::AbstractString)
    parents=Dict{Tuple{Int,Int},Tuple{Int,Int}}()
    for constraint in constraints
        slave=(constraint.dim,Int(constraint.slave_entity))
        master=(constraint.dim,Int(constraint.master_entity))
        haskey(parents,slave) && throw(ArgumentError(
            "$caller: $(_model_periodic_entity_label(slave[1]))[$(slave[2])] " *
            "has more than one periodic master"))
        parents[slave]=master
    end
    return parents
end

# Upstream stores cyclic relations and serializes every stored slave→master
# link; only its mesh-time copy defers a slave whose master is still pending,
# which starves cycle members. Tessella's pairwise machinery needs no special
# ordering inside a consistent cycle — a `positions` re-entry simply ends the
# depth walk so cyclic members order among themselves deterministically.
function _model_periodic_constraint_order(constraints,caller::AbstractString)
    parents=_model_periodic_dependency_parents(constraints,caller)
    depths=Dict{Tuple{Int,Int},Int}()
    for start in sort!(collect(keys(parents)))
        haskey(depths,start) && continue
        path=Tuple{Int,Int}[]
        positions=Dict{Tuple{Int,Int},Int}()
        current=start
        while haskey(parents,current) && !haskey(depths,current) &&
              !haskey(positions,current)
            positions[current]=length(path)+1
            push!(path,current)
            current=parents[current]
        end
        depth=get(depths,current,-1)
        for entity in Iterators.reverse(path)
            depth+=1
            depths[entity]=depth
        end
    end
    return sort!(collect(constraints);by=constraint->(
        constraint.dim,
        depths[(constraint.dim,Int(constraint.slave_entity))],
        constraint.slave_entity))
end

# Entities whose dependency chain never reaches a masterless root — cycle
# members and everything downstream of a cycle. Upstream's PENDING-defer
# loop starves exactly this set: the members' masters are never done, and a
# dependent's pending master starves it the same way.
function _model_periodic_starved(constraints)
    parents=Dict{Int,Int}()
    for constraint in constraints
        parents[Int(constraint.slave_entity)]=Int(constraint.master_entity)
    end
    resolved=Dict{Int,Bool}()
    for start in sort!(collect(keys(parents)))
        haskey(resolved,start) && continue
        path=Int[]
        positions=Dict{Int,Int}()
        current=start
        starved=false
        while haskey(parents,current)
            if haskey(resolved,current)
                starved=!resolved[current]
                break
            elseif haskey(positions,current)
                starved=true
                break
            end
            positions[current]=length(path)+1
            push!(path,current)
            current=parents[current]
        end
        for entity in path
            resolved[entity]=!starved
        end
    end
    return Set(entity for (entity,meshable) in resolved if !meshable)
end

# One seed per dependency cycle among `candidates` (the dim-1 slave tags still
# pending in a meshing pass): walking each candidate's master chain re-enters
# the path exactly when a loop exists, and the loop's lowest tag becomes the
# seed. A cycle has no resolvable member, so the copy-defer loop can never
# start one — the seed meshes natively instead, after which the ordinary
# periodic copy resolves every remaining member and downstream dependent.
# Upstream's PENDING-defer starves the whole cycle; Tessella's pairwise
# machinery converges it (a documented strict superset), and the native seed
# anchors the converged discretization.
function _model_periodic_cycle_seeds(m::GeoModel,candidates)
    seeds=Int[]
    chosen=Set{Int}()
    for start in candidates
        get(m.periodic,(1,start),nothing)===nothing && continue
        path=Int[]
        positions=Dict{Int,Int}()
        current=Int(start)
        while get(m.periodic,(1,current),nothing)!==nothing &&
              !haskey(positions,current)
            positions[current]=length(path)+1
            push!(path,current)
            current=Int(abs(m.periodic[(1,current)].master_entity))
        end
        haskey(positions,current) || continue
        representative=minimum(view(path,positions[current]:length(path)))
        representative in chosen && continue
        push!(chosen,representative)
        push!(seeds,representative)
    end
    return sort!(seeds)
end

# `GEdge::setMeshMaster(ge, tfo)`'s endpoint test: transform the master
# endpoints by the affine and compare them with the slave endpoints both
# forward and reversed. Returns `(reversed, mismatch)` — `reversed` is
# `nothing` when neither assignment fits inside `tolerance` (upstream drops the
# relation with an Info diagnostic in that case).
function _model_periodic_curve_orientation(
        m::GeoModel,slave::Int,master::Int,coefficients,translation,
        tolerance::Float64,caller::AbstractString,index::Int=1)
    slave_points=m.curves[slave];master_points=m.curves[master]
    slave_start=m.points[slave_points[1]]
    slave_stop=m.points[slave_points[2]]
    mapped_start=_model_affine_point(
        coefficients,translation,m.points[master_points[1]],caller,index)
    mapped_stop=_model_affine_point(
        coefficients,translation,m.points[master_points[2]],caller,index+1)
    # `GEdge::setMeshMaster`'s distance names: `d01` is slave start against
    # the transformed master end and `d10` slave end against the transformed
    # master start — the Info diagnostic reports them in that order.
    d00=_model_point_distance(mapped_start,slave_start)
    d11=_model_point_distance(mapped_stop,slave_stop)
    d01=_model_point_distance(mapped_stop,slave_start)
    d10=_model_point_distance(mapped_start,slave_stop)
    # `GEdge::setMeshMaster` tries the forward correspondence first, then the
    # reversed one; a symmetric transform resolving both directions always
    # stays forward. On mismatch its Info reports the endpoint distances of
    # the direction preferred by the `d00*d11 < d01*d10` product comparison.
    # Both comparisons are strict like upstream's `d.norm() < tol`.
    reversed=if d00<tolerance && d11<tolerance
        false
    elseif d01<tolerance && d10<tolerance
        true
    else
        nothing
    end
    distances=d00*d11<d01*d10 ? (d00,d11) : (d01,d10)
    return (reversed=reversed,mismatch=max(distances...),distances=distances)
end

"""
    set_periodic!(model, dim, slave_entities, master_entities, affine;
                  atol=1e-12)

Persist affine relations between equally sized lists of native curves
(`dim=1`), planar native surfaces (`dim=2`), or native volumes (`dim=3`).
`affine` maps each master entity to its slave in Gmsh row-major 4×4 order —
a 16-entry vector or 4×4 matrix is stored verbatim like
`GEntity::setMeshMaster` (only the first twelve entries are ever applied), a
12-entry vector pads to the canonical homogeneous row.
Entity tags may be signed — lookups resolve `abs(tag)` like Gmsh's
`addPeriodicEdge`/`addPeriodicFace`. For `dim=1`, `affine` may be `nothing`,
recording Gmsh's orientation-only `Periodic Curve {slave} = {master}` relation:
each pair's `reversed` flag is then `sign(slave_tag*master_tag) < 0` and no
geometric endpoint check runs, matching `GEdge::setMeshMaster(source, ori)`.
An entity may be the master of multiple relations or both a slave and a master
in a dependency chain; each slave has exactly one master. Cycles are stored and
serialized like upstream — upstream's mesh-time copy defers on pending masters
and starves cycle members, so `mesh_model_surface` on a cyclic slave surface
fails explicitly rather than recursing; cyclic curve relations on a meshed
surface still synchronize and snap pairwise. Periodic surfaces require disjoint, affine-equivalent boundary point
and loop topology; embedded topology is rechecked when an explicit planar-shell
volume is meshed. Periodic volumes are stored and reported as a Tessella
extension — Gmsh exposes no volume periodicity through either its `.geo`
grammar or `gmsh.model.mesh.setPeriodic` — and constrain no interior mesh:
volume correspondence is carried entirely by the periodic boundary entities.
The update is atomic. `overwrite=true` mirrors `.geo` redeclaration — like
upstream's `setMeshMaster`, a repeated slave tag silently replaces its stored
relation instead of raising.
"""
function set_periodic!(m::GeoModel,dim,slave_entities,master_entities,affine;
                       atol=1e-12,overwrite::Bool=false)
    caller="set_periodic!"
    d=_dimension(dim,caller)
    d in (1,2,3) || throw(ArgumentError(
        "$caller: only Curve, Surface, and Volume periodicity " *
        "(dimensions 1, 2, and 3) are implemented"))
    affine===nothing && d!=1 && throw(ArgumentError(
        "$caller: only dimension-1 relations may omit the affine transform"))
    label=_model_periodic_entity_label(d)
    slaves=_periodic_entity_tags(slave_entities,d,caller,"slave")
    masters=_periodic_entity_tags(master_entities,d,caller,"master")
    length(slaves)==length(masters) || throw(ArgumentError(
        "$caller: slave and master entity counts differ"))
    isempty(slaves) && throw(ArgumentError(
        "$caller: need at least one slave/master $label pair"))
    abs_slaves=abs.(slaves)
    length(unique(abs_slaves))==length(abs_slaves) || throw(ArgumentError(
        "$caller: slave $label tags must be unique"))
    # A relation induced by a periodic surface is not a declaration conflict —
    # an explicit pair for the same slave replaces it like any other
    # `setMeshMaster` call.
    overlap=sort!(Int[slave for slave in abs_slaves
                      if haskey(m.periodic,(d,slave)) &&
                         !m.periodic[(d,slave)].derived])
    # `.geo` redeclaration replaces a slave's relation like upstream's
    # `setMeshMaster` — `overwrite` skips the uniqueness check and the write
    # phase below replaces the stored constraint atomically.
    (overwrite || isempty(overlap)) || throw(ArgumentError(
        "$caller: $label[$(first(overlap))] already has a periodic master"))
    tolerance=_model_periodic_tolerance(atol,caller)
    coefficients=translation=nothing
    stored_affine=nothing
    if affine!==nothing
        coefficients,translation,stored_affine=_periodic_affine_input(
            affine,caller;name="affine transform")
    end
    pending=ModelPeriodicConstraint[]
    # Periodic surface relations induce curve-level masters upstream
    # (`GFace::setMeshMaster` calls `GEdge::setMeshMaster` per resolved
    # boundary pair) — collect them alongside the surface pair.
    derived_curve_constraints=ModelPeriodicConstraint[]
    # Upstream's `setMeshMaster` call order, one stamp per installed
    # relation: the vertex masters read the last relation on each vertex.
    stamp=maximum(values(m.periodic_order);init=0)
    pending_order=Int[];derived_order=Int[]
    for (pair_index,(signed_slave,signed_master)) in
            enumerate(zip(slaves,masters))
        slave=abs(signed_slave);master=abs(signed_master)
        entities=d==1 ? m.curves : d==2 ? m.surfaces : m.volumes
        haskey(entities,slave) || throw(ArgumentError(
            "$caller: unknown slave $label[$slave]"))
        haskey(entities,master) || throw(ArgumentError(
            "$caller: unknown master $label[$master]"))
        slave!=master || throw(ArgumentError(
            "$caller: slave and master $label tags must differ"))
        reversed=false
        if d==1
            if coefficients===nothing
                # Gmsh's orientation-only path (`GEdge::setMeshMaster(source,
                # ori)`): no geometric check at all — `masterOrientation` is
                # the sign of `iSource*iTarget` and parameter correspondence
                # does the rest at mesh time.
                reversed=signed_slave*signed_master<0
            else
                # The endpoint-correspondence check is curve-kind agnostic;
                # the length call keeps the degenerate (zero-length)
                # rejection and now covers curved kinds via integrated arc
                # length.
                # Curves may share an endpoint: the radial sides of a
                # rotational sector share the rotation centre, which then is
                # its own counterpart (`GEdge::setMeshMaster` has no such
                # restriction; Gmsh pairs the centre with itself).
                _model_curve_length(m,slave,caller)
                _model_curve_length(m,master,caller)
                orientation=_model_periodic_curve_orientation(
                    m,slave,master,coefficients,translation,tolerance,caller,
                    2pair_index-1)
                orientation.reversed===nothing && throw(ArgumentError(
                    "$caller: affine map misses slave Curve[$slave] endpoints " *
                    "by $(orientation.mismatch)"))
                reversed=orientation.reversed
            end
        elseif d==2
            # Upstream's `GFace::setMeshMaster` resolves the full vertex and
            # (boundary + embedded) edge correspondence at declaration time
            # and stores the induced curve masters — a slave edge without a
            # counterpart aborts the whole relation.
            _,curve_pairs,curve_reversed=_model_periodic_surface_edge_map(
                m,slave,master,stored_affine,tolerance,caller)
            for (pair_index,(slave_curve,master_curve)) in
                    enumerate(curve_pairs)
                # A shared edge is its own counterpart: no curve master.
                slave_curve==master_curve && continue
                # `GFace::setMeshMaster` leaves a master curve whose own
                # master already is this slave alone (`masterEdge->
                # getMeshMaster() != localEdge`), so the declared direction
                # survives instead of closing a two-curve cycle. Relations
                # induced earlier in this call count, as upstream installs
                # them pair by pair.
                induced=findlast(c->Int(c.slave_entity)==master_curve,
                                 derived_curve_constraints)
                current=induced===nothing ? get(m.periodic,(1,master_curve),nothing) :
                    derived_curve_constraints[induced]
                current!==nothing && Int(current.master_entity)==slave_curve && continue
                constraint=ModelPeriodicConstraint(
                    1,Int32(slave_curve),Int32(master_curve),stored_affine,
                    curve_reversed[pair_index],tolerance,true)
                # Several face pairs can induce the same slave curve; the
                # last relation replaces the earlier one, as a repeated
                # `GEdge::setMeshMaster` does.
                stamp+=1
                previous=findfirst(c->Int(c.slave_entity)==slave_curve,
                                   derived_curve_constraints)
                if previous===nothing
                    push!(derived_curve_constraints,constraint)
                    push!(derived_order,stamp)
                else
                    derived_curve_constraints[previous]=constraint
                    derived_order[previous]=stamp
                end
            end
        end
        stamp+=1
        push!(pending,ModelPeriodicConstraint(
            d,Int32(slave),Int32(master),stored_affine,reversed,tolerance))
        push!(pending_order,stamp)
    end
    existing=_model_all_periodic_constraints(m)
    # Every newly installed pair — declared or surface-derived — replaces the
    # stored relation for its slave; keep `existing` free of those keys so the
    # dependency check sees one master per slave.
    replacing=Set{Tuple{Int,Int}}()
    for constraint in pending
        push!(replacing,(constraint.dim,Int(constraint.slave_entity)))
    end
    for constraint in derived_curve_constraints
        push!(replacing,(1,Int(constraint.slave_entity)))
    end
    filter!(existing) do constraint
        return !((constraint.dim,Int(constraint.slave_entity)) in replacing)
    end
    # Upstream stores cyclic relations — `setMeshMaster` has no cycle check —
    # and serializes every stored pair. Only mesh-time master copies defer on
    # pending masters, starving cycle members; that surfaces where the copy
    # runs, not at declaration.
    _model_periodic_dependency_parents(
        vcat(existing,pending,derived_curve_constraints),caller)
    histories=copy(m.meshing.periodic_uid_history)
    for constraint in pending
        constraint.dim==2 || continue
        histories[(2,Int(constraint.slave_entity))]=
            _model_periodic_uid_declaration_history(m,constraint,caller)
    end
    for (constraint,order) in zip(pending,pending_order)
        key=(constraint.dim,Int(constraint.slave_entity))
        m.periodic[key]=constraint
        m.periodic_order[key]=order
    end
    m.meshing.periodic_uid_history=histories
    # Derived curve masters install last so the slave curve's stored
    # parameters mirror its master (upstream `GEdge::setMeshMaster` semantics
    # — later relations overwrite earlier ones for the same slave curve).
    for (constraint,order) in zip(derived_curve_constraints,derived_order)
        key=(1,Int(constraint.slave_entity))
        m.periodic[key]=constraint
        m.periodic_order[key]=order
    end
    # A newly declared relation makes its slave's retained `Mesh 1`
    # discretization (`GEdge::mesh_vertices`) stale: the slave must re-copy
    # the (new) master at the next generation. Dependents that copied the
    # stale slave are equally stale — a curve is stale whenever its master
    # is — so the closure runs to a fixpoint over the stored constraint
    # graph. Cycle-closing declarations therefore invalidate the whole cycle
    # and regeneration re-derives it like a cold generate.
    stale=Set{Int}(Int(constraint.slave_entity) for constraint in
        Iterators.flatten((pending,derived_curve_constraints))
        if constraint.dim==1)
    if !isempty(stale)
        changed=true
        while changed
            changed=false
            for ((edim,slave),constraint) in m.periodic
                edim==1 || continue
                slave in stale && continue
                Int(constraint.master_entity) in stale || continue
                push!(stale,slave);changed=true
            end
        end
        for curve in stale
            delete!(m.curve_params,curve)
        end
    end
    return nothing
end

"""
    model_periodic_constraints(model) -> Vector{ModelPeriodicConstraint}

Return the model's immutable periodic constraints in deterministic dimension and
slave-entity order.
"""
function model_periodic_constraints(m::GeoModel)
    # The declared set only — relations induced by a periodic surface's
    # boundary pairing are internal machinery (upstream keeps them inside
    # `GFace::setMeshMaster`; `getPeriodic`-style queries still see them).
    return sort!(collect(values(m.periodic));
                 by=constraint->(constraint.dim,constraint.slave_entity)) |>
        constraints->filter!(constraint->!constraint.derived,constraints)
end

# Every stored relation, including curve masters induced by periodic surface
# declarations — the internal view matching upstream's constraint graph.
function _model_all_periodic_constraints(m::GeoModel)
    return sort!(collect(values(m.periodic));
                 by=constraint->(constraint.dim,constraint.slave_entity))
end

"""
    add_curve_loop!(model, curves; tag=0) -> tag

Add a curve loop from signed curve tags. Mirroring Gmsh's `Curve Loop`, the
tags are reordered into connectivity order — each curve's oriented end must
match the next curve's oriented start — so input order is irrelevant. A chain
that dead-ends before consuming every curve fails; closed single-curve loops
(periodic curves) and multi-subloop lists are accepted like Gmsh. Closure of
each boundary chain is certified at mesh time.
"""
function add_curve_loop!(m::GeoModel, curves; tag::Integer=0,
                         _zero_literal::Bool=false)
    caller="add_curve_loop!"
    ids=Int[_signed_curve_tag(c,caller) for c in curves]
    for id in ids
        haskey(m.curves,abs(id)) || throw(ArgumentError("$caller: unknown Curve[$(abs(id))]"))
    end
    ordered=_sort_curve_loop(m,ids,caller)
    t=_alloc_curve_loop_tag(m,_tag(tag,caller,1),caller;
                            literal_zero=_zero_literal)
    _yield_derived_loop!(m,t)
    haskey(m.loops,t) && throw(ArgumentError("$caller: Loop[$t] already exists"))
    m.loops[t]=ordered
    delete!(m.derived_loops,t)
    return t
end

"""
    add_plane_surface!(model, loops; tag=0) -> tag

Add a planar surface bounded by existing curve loops. The first loop is the
outer boundary and subsequent loops are holes.
"""
function add_plane_surface!(m::GeoModel, loops; tag::Integer=0,
                            _zero_literal::Bool=false)
    caller="add_plane_surface!"
    ids=Int[_tag(ℓ,caller,2) for ℓ in loops]
    isempty(ids) && throw(ArgumentError("$caller: need an outer loop"))
    for id in ids
        haskey(m.loops,id) || throw(ArgumentError("$caller: unknown Loop[$id]"))
    end
    t=_alloc_tag!(m,2,_tag(tag,caller,2),caller;literal_zero=_zero_literal)
    (haskey(m.surfaces,t) || haskey(m.discrete,(2,t))) && throw(ArgumentError("$caller: Surface[$t] already exists"))
    m.surfaces[t]=ids
    return t
end

function _validate_surface_loop(m::GeoModel,surfaces,caller::AbstractString)
    unsigned=abs.(surfaces)
    length(unique(unsigned))==length(unsigned) || throw(ArgumentError(
        "$caller: a surface loop cannot repeat a Surface tag"))
    curve_owners=Dict{Int,Set{Int}}()
    curve_incidence=Dict{Int,Int}()
    for surface in unsigned
        if haskey(m.surfaces,surface)
            for loop in m.surfaces[surface]
                haskey(m.loops,loop) || throw(ArgumentError(
                    "$caller: Surface[$surface] references unknown Loop[$loop]"))
                for signed_curve in m.loops[loop]
                    curve=abs(signed_curve)
                    haskey(m.curves,curve) || throw(ArgumentError(
                        "$caller: Loop[$loop] references unknown Curve[$curve]"))
                    curve_incidence[curve]=get(curve_incidence,curve,0)+1
                    push!(get!(Set{Int},curve_owners,curve),surface)
                end
            end
        elseif haskey(m.discrete,(2,surface))
            # Discrete surfaces declare their boundary curves directly on the
            # record (ClassifySurfaces/CreateTopology populate it).
            for (bdim,btag) in m.discrete[(2,surface)].boundary
                bdim==1 || continue
                curve=abs(btag)
                curve_incidence[curve]=get(curve_incidence,curve,0)+1
                push!(get!(Set{Int},curve_owners,curve),surface)
            end
        else
            throw(ArgumentError("$caller: unknown Surface[$surface]"))
        end
    end
    if isempty(curve_incidence) && length(unsigned)==1
        geometry=get(m.surface_geometry,only(unsigned),nothing)
        geometry!==nothing &&
            Base.inferencebarrier(_occ_natural_surface_closed)(geometry) && return nothing
    end
    # A closed discrete surface (a merged STL sphere) has no boundary curves.
    isempty(curve_incidence) &&
        all(s->!haskey(m.surfaces,s) && haskey(m.discrete,(2,s)),unsigned) && return nothing
    isempty(curve_incidence) && throw(ArgumentError(
        "$caller: a surface loop must contain boundary curves"))
    # Two incidence patterns extend the planar-manifold rule for OCC-style
    # solids: a periodic face's seam curve occurs twice on its own surface in
    # opposite directions, and a degenerate pole/apex edge occurs once. Both
    # curve kinds only arise from materialized primitive construction.
    for curve in sort!(collect(keys(curve_incidence)))
        count=curve_incidence[curve]
        owners=curve_owners[curve]
        count==2 && length(owners)==2 && continue
        if haskey(m.curves,curve)
            a,b=m.curves[curve]
            _curve_type(m,curve)==:degenerate && a==b && continue
        end
        if count==2 && length(owners)==1 && haskey(m.surfaces,only(owners)) &&
                _surface_type(m,only(owners))!=:plane
            surface=only(owners)
            signs=Int[]
            for loop in m.surfaces[surface], signed in m.loops[loop]
                abs(signed)==curve && push!(signs,sign(signed))
            end
            sort!(signs)==[-1,1] && continue
        end
        throw(ArgumentError(
            "$caller: Curve[$curve] must occur once on each of two distinct " *
            "surfaces (found $count occurrences on $(length(owners)) surfaces)"))
    end
    adjacency=Dict(surface=>Set{Int}() for surface in unsigned)
    for owners in values(curve_owners)
        length(owners)==2 || continue
        first_surface,second_surface=Tuple(owners)
        push!(adjacency[first_surface],second_surface)
        push!(adjacency[second_surface],first_surface)
    end
    visited=Set{Int}();stack=Int[first(unsigned)]
    while !isempty(stack)
        surface=pop!(stack)
        surface in visited && continue
        push!(visited,surface)
        append!(stack,adjacency[surface])
    end
    length(visited)==length(unsigned) || throw(ArgumentError(
        "$caller: surfaces must form one connected closed shell"))
    return nothing
end

"""
    add_surface_loop!(model, surfaces; tag=0) -> tag

Add one connected closed shell of existing planar surfaces. Signed surface tags
are retained for entity-boundary metadata. Every shell curve must be shared by
exactly two distinct surfaces; open, branched, disconnected, or repeated shells
are rejected before the model is changed. Two OCC-style exceptions are allowed:
a periodic (non-plane) face may carry a seam curve twice in opposite
directions, and a degenerate pole/apex edge may occur once — both patterns only
arise from materialized primitive construction.
"""
function add_surface_loop!(m::GeoModel,surfaces;tag::Integer=0,
                           _zero_literal::Bool=false,
                           _skip_validation::Bool=false)
    caller="add_surface_loop!"
    ids=Int[_signed_surface_tag(surface,caller) for surface in surfaces]
    isempty(ids) && throw(ArgumentError("$caller: need at least one Surface"))
    # Gmsh's `addSurfaceLoop` stores the member list without a closure check —
    # open shells error later at `Volume` creation. `.geo` execution takes the
    # same deferred path; the public API keeps eager validation.
    _skip_validation || _validate_surface_loop(m,ids,caller)
    requested=_tag(tag,caller,2)
    t=_alloc_surface_loop_tag(m,requested,caller;literal_zero=_zero_literal)
    haskey(m.surface_loops,t) && throw(ArgumentError(
        "$caller: Surface Loop[$t] already exists"))
    m.surface_loops[t]=ids
    return t
end

"""
    add_volume!(model, surface_loops; tag=0) -> tag

Add an explicitly modeled volume. The first surface loop is the exterior shell;
later loops are cavities. Shells must exist, be distinct, and have disjoint
surface entities. Meshing and classified projection also certify that the cavity
shells are disjoint and lie inside the exterior. Native primitive and Boolean
volumes use the same volume tag namespace.
"""
function add_volume!(m::GeoModel,surface_loops;tag::Integer=0,
                     _zero_literal::Bool=false,
                     _skip_validation::Bool=false)
    caller="add_volume!"
    shells=Int[_tag(shell,caller,3) for shell in surface_loops]
    isempty(shells) && throw(ArgumentError(
        "$caller: need an exterior Surface Loop"))
    all(shell->shell>=0,shells) || throw(ArgumentError(
        "$caller: Surface Loop tags must be non-negative"))
    # Gmsh's `SetVolumeSurfaces` checks only that each shell and every member
    # surface exists — closure, disjointness, and shell uniqueness are not
    # verified until meshing. `.geo` execution takes the same deferred path.
    if _skip_validation
        for shell in shells
            haskey(m.surface_loops,shell) || throw(ArgumentError(
                "$caller: unknown Surface Loop[$shell]"))
            for signed_surface in m.surface_loops[shell]
                surface=abs(signed_surface)
                (haskey(m.surfaces,surface) ||
                 haskey(m.discrete,(2,surface))) || throw(ArgumentError(
                    "$caller: unknown Surface[$surface]"))
            end
        end
        requested=_tag(tag,caller,3)
        (requested!=0 || _zero_literal) &&
            (haskey(m.volumes,requested) || haskey(m.discrete,(3,requested))) &&
            throw(ArgumentError("$caller: Volume[$requested] already exists"))
        t=_alloc_tag!(m,3,requested,caller;literal_zero=_zero_literal)
        haskey(m.volumes,t) && throw(ArgumentError(
            "$caller: Volume[$t] already exists"))
        m.volumes[t]=shells
        return t
    end
    length(unique(shells))==length(shells) || throw(ArgumentError(
        "$caller: a volume cannot repeat a Surface Loop tag"))
    seen_surfaces=Set{Int}()
    for shell in shells
        haskey(m.surface_loops,shell) || throw(ArgumentError(
            "$caller: unknown Surface Loop[$shell]"))
        _validate_surface_loop(m,m.surface_loops[shell],caller)
        for signed_surface in m.surface_loops[shell]
            surface=abs(signed_surface)
            surface in seen_surfaces && throw(ArgumentError(
                "$caller: Surface[$surface] belongs to multiple shells"))
            push!(seen_surfaces,surface)
        end
    end
    requested=_tag(tag,caller,3)
    (requested!=0 || _zero_literal) &&
        (haskey(m.volumes,requested) || haskey(m.discrete,(3,requested))) &&
        throw(ArgumentError("$caller: Volume[$requested] already exists"))
    t=_alloc_tag!(m,3,requested,caller;literal_zero=_zero_literal)
    haskey(m.volumes,t) && throw(ArgumentError(
        "$caller: Volume[$t] already exists"))
    m.volumes[t]=shells
    return t
end

"""
    add_box!(model, x, y, z, dx, dy, dz; tag=0) -> tag

Add an axis-aligned box volume from finite corner `(x,y,z)` and signed
extents `(dx,dy,dz)`, built from built-in kernel entities: its Lines and Plane
Surfaces are those of the equivalent `.geo` construction (Points, Lines, Curve
Loops, Plane Surfaces, a Surface Loop and a Volume in the order below), which
Gmsh 4.15.2 meshes to the same counts. Like Gmsh's OCC `addBox`, the two rounded Float64
corners determine its minimum corner and positive spans; every span must
exceed OpenCASCADE's geometric confusion tolerance `1e-7`. The box is a real boundary
representation: it owns 8 corner Points, 12 edge Curves, 6 planar Surfaces and
one Surface Loop, all allocated from the shared per-dimension tag namespaces
and queryable through the entity, boundary, and adjacency APIs. Entity order
matches Gmsh 4.15.2's `addBox` numbering, and the shell stores Gmsh's
oriented-boundary signs `[-1, 2, -3, 4, -5, 6]` (each face's stored loop
normal points along its positive coordinate axis). The `box_extents` encoding
is retained alongside the topology for primitive transforms, bounds, and
Boolean operand snapshots; volume meshing itself flows through the explicit
planar-shell path.

Like Gmsh's OCC `addBox` corners, the materialized corner Points carry no
explicit mesh-size constraint; the boundary size field derives their sizes
from incident edges. Assign explicit sizes with `set_point_mesh_size!` or
`setSize` to refine.
"""
function add_box!(m::GeoModel, xmin, ymin, zmin, dx, dy, dz; tag::Integer=0,
                  _zero_literal::Bool=false, builtin::Bool=false)
    caller="add_box!"
    first_corner=_finite3(xmin,ymin,zmin,caller)
    extent=_finite3(dx,dy,dz,caller)
    second_corner=ntuple(index->first_corner[index]+extent[index],3)
    all(isfinite,second_corner) || throw(ArgumentError(
        "$caller: Box endpoints must remain finite in Float64"))
    # Gmsh4.15.2 constructs OCC7.8.1 BRepPrimAPI_MakeBox(P1,P2).
    # Its minimum corner and Abs(P2-P1) spans are authoritative; GWedge
    # rejects spans <= Precision::Confusion(), independently of Geometry.Tolerance.
    origin=ntuple(index->min(first_corner[index],second_corner[index]),3)
    d=ntuple(index->abs(second_corner[index]-first_corner[index]),3)
    all(value->isfinite(value) && value>_OCC_CONFUSION,d) || throw(ArgumentError(
        "$caller: actual Box spans must be finite and exceed 1e-7"))
    # OCC translates its minimum corner by each span to emit the other corners.
    # Reconstructing this endpoint also retains its rounded two-corner arithmetic.
    upper=ntuple(index->origin[index]+d[index],3)
    all(isfinite,upper) || throw(ArgumentError(
        "$caller: constructed Box endpoints must remain finite in Float64"))
    t=_alloc_tag!(m,3,_tag(tag,caller,3),caller;literal_zero=_zero_literal)
    (haskey(m.volumes,t) || haskey(m.discrete,(3,t))) && throw(ArgumentError("$caller: Volume[$t] already exists"))
    x0,y0,z0=origin
    x1,y1,z1=upper
    created_points=Int[];created_curves=Int[]
    created_loops=Int[];created_surfaces=Int[]
    shell=0
    try
        # Gmsh addBox corner order: x outermost, z innermost with zmax first.
        # Each entity is registered for rollback before the next call so a
        # mid-construction failure cannot leak partially built state.
        for corner in ((x0,y0,z1),(x0,y0,z0),(x0,y1,z1),(x0,y1,z0),
                       (x1,y0,z1),(x1,y0,z0),(x1,y1,z1),(x1,y1,z0))
            push!(created_points,add_point!(m,corner...))
        end
        p=created_points
        # Like Gmsh's OCC `addBox` corners, materialized corners carry no
        # explicit mesh-size constraint: `_volume_boundary_size_field` then
        # derives their sizes from incident edges, so a plain box meshes
        # identically to the encoding-only primitive it replaces.
        for corner in p
            delete!(m.point_size,corner)
            delete!(m.point_w,corner)
        end
        # Gmsh addBox edge order and directions.
        for edge in ((p[2],p[1]),(p[1],p[3]),(p[4],p[3]),(p[2],p[4]),
                     (p[6],p[5]),(p[5],p[7]),(p[8],p[7]),(p[6],p[8]),
                     (p[2],p[6]),(p[1],p[5]),(p[4],p[8]),(p[3],p[7]))
            # The built-in kernel's box (API `model.add_box`, `builtin=true`)
            # is plain Lines and Plane Surfaces, as the equivalent .geo
            # construction makes them (Gmsh meshes that construction to the
            # same nodes and cells). The OpenCASCADE `Box` of a .geo file keeps
            # the OCC edge and plane records its OCC operations read.
            push!(created_curves,add_line!(m,edge...))
            builtin || (m.curve_geometry[last(created_curves)]=_model_box_edge_geometry(m,edge))
        end
        c=created_curves
        # Face loops, each oriented so its stored normal points along the
        # positive coordinate axis (xmin/ymin/zmin faces read inward, matching
        # the natural orientation of Gmsh's OCC faces).
        loop_curve_signs=([c[4],c[3],-c[2],-c[1]],
                          [c[8],c[7],-c[6],-c[5]],
                          [c[1],c[10],-c[5],-c[9]],
                          [c[3],c[12],-c[7],-c[11]],
                          [c[9],c[8],-c[11],-c[4]],
                          [c[10],c[6],-c[12],-c[2]])
        # OpenCASCADE's box wires begin one edge earlier on the same cycle
        # (Gmsh 4.15.2 `getBoundary(combined=false)`: face 1 is -1,4,3,-2);
        # the built-in construction keeps its Curve Loops as declared
        builtin || (loop_curve_signs=map(l->circshift(l,1),loop_curve_signs))
        for (face,signed_curves) in enumerate(loop_curve_signs)
            push!(created_loops,add_curve_loop!(m,signed_curves))
            push!(created_surfaces,
                  add_plane_surface!(m,[last(created_loops)]))
            builtin || (m.surface_geometry[last(created_surfaces)]=
                _model_box_plane_geometry(m,last(created_surfaces),origin,d,face))
        end
        shell=add_surface_loop!(m,[-created_surfaces[1],created_surfaces[2],
                                   -created_surfaces[3],created_surfaces[4],
                                   -created_surfaces[5],created_surfaces[6]])
    catch
        shell!=0 && delete!(m.surface_loops,shell)
        for surface in created_surfaces
            delete!(m.surfaces,surface)
            delete!(m.surface_geometry,surface)
        end
        for loop in created_loops
            delete!(m.loops,loop)
        end
        for curve in created_curves
            delete!(m.curves,curve)
            delete!(m.curve_geometry,curve)
        end
        for point in created_points
            delete!(m.points,point);delete!(m.point_size,point)
            delete!(m.point_w,point)
        end
        rethrow()
    end
    m.volumes[t]=[shell]
    m.box_extents[t]=(origin[1],origin[2],origin[3],d[1],d[2],d[3])
    return t
end

"""
    add_cylinder!(model, x, y, z, dx, dy, dz, radius; tag=0) -> tag

Add a cylinder whose base center is `(x,y,z)` and whose finite, nonzero axis
vector is `(dx,dy,dz)`. `radius` must be finite and positive.

Like Gmsh's OpenCASCADE `addCylinder`, the solid is a real boundary
representation: two rim Points, two closed-circle edges and a seam Line, a
`Cylinder` lateral face plus `Plane` caps, and one Surface Loop, all allocated
from the shared per-dimension tag namespaces and queryable through the entity,
boundary, and adjacency APIs. Entity order, wire signs `[-top,-seam,bottom,
seam]`, and shell signs `[lateral,+top,-bottom]` match Gmsh 4.15.2's OCC
layout. The compact `cylinders` encoding is retained alongside the topology;
volume meshing keeps flowing through the native analytic tessellation rather
than the planar-shell path.
"""
function add_cylinder!(m::GeoModel, x, y, z, dx, dy, dz, radius; tag::Integer=0,
                       _zero_literal::Bool=false)
    caller="add_cylinder!"
    c=_finite3(x,y,z,caller); a=_finite3(dx,dy,dz,caller)
    h=_occ_modulus(a)
    (isfinite(h) && h>0) || throw(ArgumentError("$caller: axis must have finite positive length"))
    r=_finite_scalar(radius,caller,"radius")
    r>0 || throw(ArgumentError("$caller: radius must be positive"))
    t=_alloc_tag!(m,3,_tag(tag,caller,3),caller;literal_zero=_zero_literal)
    (haskey(m.volumes,t) || haskey(m.discrete,(3,t))) && throw(ArgumentError("$caller: Volume[$t] already exists"))
    shell=_materialize_cylinder!(m,c,a,r,h)
    m.volumes[t]=[shell]
    m.cylinders[t]=(center=c, axis=a, radius=r, height=h)
    return t
end

"""
    add_sphere!(model, x, y, z, radius; tag=0) -> tag

Add a sphere with a finite center and finite positive radius.

Like Gmsh's OpenCASCADE `addSphere`, the solid materializes two pole Points,
a degenerate edge on each pole, a meridian Circle edge, and one `Sphere` face
bounded by `[-degN,-meridian,degS,meridian]` — queryable through the entity,
boundary, and adjacency APIs. The compact `spheres` encoding is retained for
native meshing and bounds.
"""
function add_sphere!(m::GeoModel, x, y, z, radius; tag::Integer=0,
                     _zero_literal::Bool=false)
    caller="add_sphere!"
    c=_finite3(x,y,z,caller)
    r=_finite_scalar(radius,caller,"radius")
    r>0 || throw(ArgumentError("$caller: radius must be positive"))
    t=_alloc_tag!(m,3,_tag(tag,caller,3),caller;literal_zero=_zero_literal)
    (haskey(m.volumes,t) || haskey(m.discrete,(3,t))) && throw(ArgumentError("$caller: Volume[$t] already exists"))
    shell=_materialize_sphere!(m,c,r)
    m.volumes[t]=[shell]
    m.spheres[t]=(center=c, radius=r)
    return t
end

"""
    add_cone!(model, x, y, z, dx, dy, dz, r1, r2; tag=0) -> tag

Add a cone or conical frustum along the finite, nonzero axis `(dx,dy,dz)`.
Both radii must be finite and non-negative, and at least one must be positive.

Like Gmsh's OpenCASCADE `addCone`, the boundary representation matches the
cylinder layout except that a zero-radius end collapses to a degenerate apex
edge and loses its Plane cap: a frustum gets `[lateral,+top,-bottom]`, `r1=0`
gets `[lateral,+top]`, and `r2=0` gets `[lateral,-bottom]`. The compact `cones`
encoding is retained for native meshing and bounds.
"""
function add_cone!(m::GeoModel, x, y, z, dx, dy, dz, r1, r2; tag::Integer=0,
                   _zero_literal::Bool=false)
    caller="add_cone!"
    c=_finite3(x,y,z,caller); a=_finite3(dx,dy,dz,caller)
    h=_occ_modulus(a)
    (isfinite(h) && h>0) || throw(ArgumentError("$caller: axis must have finite positive length"))
    ra=_finite_scalar(r1,caller,"r1")
    rb=_finite_scalar(r2,caller,"r2")
    (ra>=0 && rb>=0 && (ra>0 || rb>0)) || throw(ArgumentError(
        "$caller: radii must be non-negative with at least one positive"))
    t=_alloc_tag!(m,3,_tag(tag,caller,3),caller;literal_zero=_zero_literal)
    (haskey(m.volumes,t) || haskey(m.discrete,(3,t))) && throw(ArgumentError("$caller: Volume[$t] already exists"))
    shell=_materialize_cone!(m,c,a,ra,rb,h)
    m.volumes[t]=[shell]
    m.cones[t]=(center=c, axis=a, r1=ra, r2=rb, height=h)
    return t
end

"""
    add_torus!(model, x, y, z, r1, r2; tag=0, angle=2π) -> tag

Add a torus of major radius `r1` and minor radius `r2` centered at `(x,y,z)`,
revolved about the z axis through `angle` radians (`2π` for a full torus).
Both radii must be finite and positive and `angle` finite in `(0, 2π]` —
matching `gmsh.model.occ.addTorus` and the `.geo` `Torus` statement, which
build every torus about the z axis (apply `Rotate` for other axes).

Like Gmsh's OpenCASCADE result, the solid materializes real boundary topology:
a full torus is one rim Point, an outer-equator Circle and a meridian Circle
closed on it, and a single `Torus` face wired `[-equator,+meridian,+equator,
-meridian]`; a partial torus adds a second rim vertex, trims the equator to
`[0,angle]`, closes the two end meridians, and caps the ends with `Plane`
faces under shell `[torus,+start_cap,-end_cap]`. There is no compact encoding:
entity, boundary, evaluation, and bounds queries read the materialized
entities. Native surface and volume meshing consume these parameterized
boundary products, including the periodic seams of a full torus.
"""
function add_torus!(m::GeoModel, x, y, z, r1, r2;
                    tag::Integer=0, angle::Real=2π, _zero_literal::Bool=false)
    caller="add_torus!"
    c=_finite3(x,y,z,caller)
    ra=_finite_scalar(r1,caller,"r1")
    rb=_finite_scalar(r2,caller,"r2")
    a=_finite_scalar(angle,caller,"angle")
    (ra>0 && rb>0) || throw(ArgumentError(
        "$caller: radii must be positive"))
    (a>0 && a<=2π) || throw(ArgumentError(
        "$caller: angle must lie in (0, 2π]"))
    t=_alloc_tag!(m,3,_tag(tag,caller,3),caller;literal_zero=_zero_literal)
    (haskey(m.volumes,t) || haskey(m.discrete,(3,t))) && throw(ArgumentError("$caller: Volume[$t] already exists"))
    shell=_materialize_torus!(m,c,ra,rb,a)
    m.volumes[t]=[shell]
    return t
end

"""
    embed!(model, dim, tags, target_dim, target_tag) -> target_tag

Embed existing points or curves in a surface, or existing points, curves, or
surfaces in a volume. The operation is atomic: an invalid entry adds no
embedding. An entity repeated in `tags`, or already embedded in the target, is
recorded once — Gmsh 4.15.2 accepts such repeats through `mesh.embed` and the
`.geo` `In Surface`/`In Volume` statements, and a repeat changes no mesh.
"""
function embed!(m::GeoModel, dim, tags, target_dim, target_tag)
    caller="embed!"
    d=_dimension(dim,caller); td=_dimension(target_dim,caller)
    tt=_tag(target_tag,caller,td)
    (d==0 && td==2) || (d==1 && td==2) || (d==0 && td==3) ||
    (d==1 && td==3) || (d==2 && td==3) || throw(ArgumentError(
        "$caller: supported embeddings are Point/Line In Surface and Point/Line/Surface In Volume (got dim=$d in dim=$td)"))
    # A discrete Surface or Volume (one read from a mesh file) records its
    # embedded entities like a geometric one, and they may be discrete too.
    discrete=!haskey(td==2 ? m.surfaces : m.volumes,tt) && haskey(m.discrete,(td,tt))
    if td==2
        haskey(m.surfaces,tt) || discrete || throw(ArgumentError("$caller: unknown Surface[$tt]"))
    else
        haskey(m.volumes,tt) || discrete || throw(ArgumentError("$caller: unknown Volume[$tt]"))
    end
    ents=Int[_tag(raw,caller,d) for raw in tags]
    for ent in ents
        known=discrete && haskey(m.discrete,(d,ent))
        if d==0
            haskey(m.points,ent) || known || throw(ArgumentError("$caller: unknown Point[$ent]"))
        elseif d==1
            haskey(m.curves,ent) || known || throw(ArgumentError("$caller: unknown Curve[$ent]"))
        else
            haskey(m.surfaces,ent) || known || throw(ArgumentError("$caller: unknown Surface[$ent]"))
        end
    end
    # Upstream `GFace::addEmbeddedVertex` inserts into a set; its Curve and
    # Volume members are vectors whose repeats mesh like one entry. A repeat
    # is not a second constraint, so each entity enters once, in first-seen
    # order.
    recorded=Set{NTuple{2,Int}}(get(m.embeds,(td,tt),NTuple{2,Int}[]))
    added=NTuple{2,Int}[]
    for ent in ents
        (d,ent) in recorded && continue
        push!(recorded,(d,ent));push!(added,(d,ent))
    end
    isempty(added) || append!(get!(Vector{NTuple{2,Int}},m.embeds,(td,tt)),added)
    return tt
end

"""
    remove_embedded!(m::GeoModel, dim_tags, dim=-1)

Remove embedded entities recorded on each listed parent entity. `dim` below 0
removes every embedded dimension; otherwise only embedded entities of that
dimension are dropped. Unknown parents fail explicitly.
"""
function remove_embedded!(m::GeoModel, dim_tags, dim=-1)
    caller="remove_embedded!"
    filter_dim=_query_dimension(dim,caller)
    filter_dim in (-1,0,1,2) || throw(ArgumentError(
        "$caller: embedded dimension filter must be -1 or in 0:2"))
    for entry in dim_tags
        pair=if entry isa Pair
            (first(entry),last(entry))
        elseif entry isa Tuple && length(entry)==2
            entry
        else
            throw(ArgumentError(
                "$caller: each dim_tags entry must be a (dimension, tag) pair"))
        end
        pd=_dimension(pair[1],caller)
        pt=_tag(pair[2],caller,pd)
        pd in (2,3) || throw(ArgumentError(
            "$caller: embedded parents must be Surfaces or Volumes " *
            "(got dim=$pd)"))
        parent_dict=pd==2 ? m.surfaces : m.volumes
        # `embed!` records embeddings on discrete parents too.
        haskey(parent_dict,pt) || haskey(m.discrete,(pd,pt)) || throw(ArgumentError(
            "$caller: unknown $(pd==2 ? "Surface" : "Volume")[$pt]"))
        entries=get(m.embeds,(pd,pt),NTuple{2,Int}[])
        if filter_dim<0
            delete!(m.embeds,(pd,pt))
        else
            kept=[child for child in entries if child[1]!=filter_dim]
            isempty(kept) ? delete!(m.embeds,(pd,pt)) :
                            (m.embeds[(pd,pt)]=kept)
        end
    end
    return nothing
end

# Every Point owned through the volume's surface loops — used to keep a
# materialized primitive's boundary entities (add_box!) synchronized with its
# compact encoding under the native transforms below.
function _model_volume_owned_points(m::GeoModel,t::Int)
    points=Set{Int}()
    for shell in m.volumes[t], signed_surface in m.surface_loops[shell],
        loop in m.surfaces[abs(signed_surface)], signed_curve in m.loops[loop]
        a,b=m.curves[abs(signed_curve)]
        push!(points,a);push!(points,b)
    end
    return points
end

"""
    translate_volume!(model, tag, offset) -> tag

Translate a native volume by the finite three-component `offset`. Explicit
boundary topology and materialized boundary Points (from `add_box!`) move with
the volume; compact primitive encodings are updated in place. The model is
unchanged if a translated coordinate is not representable as a finite `Float64`.
"""
function translate_volume!(m::GeoModel, tag, offset)
    caller="translate_volume!"
    t=_tag(tag,caller,3)
    transform_entities!(m,_affine_translation(
        _finite_vector3(offset,caller,"offset"),caller),[(3,t)];caller=caller)
    return t
end

"""
    dilate_volume!(model, tag, center, scale) -> tag

Dilate a native volume about the three-component finite `center`. `scale` must
be finite and positive. Explicit boundary topology and materialized boundary
Points move with the volume; compact primitive encodings are updated in place.
"""
function dilate_volume!(m::GeoModel, tag, center, scale)
    caller="dilate_volume!"
    t=_tag(tag,caller,3)
    s=_finite_scalar(scale,caller,"scale")
    s>0 || throw(ArgumentError("$caller: scale must be positive"))
    transform_entities!(m,_affine_dilation(center,s,caller),[(3,t)];caller=caller)
    return t
end

"""
    rotate_volume!(model, tag, axis, origin, angle) -> tag

Rotate a native volume about the finite, nonzero `axis` vector through
`origin` by the finite `angle` (radians). Explicit boundary topology and
materialized boundary Points move with the volume; compact primitive encodings
are updated in place. A materialized `add_box!` volume keeps its
`box_extents` encoding only while the rotated corners still form an
axis-aligned box — otherwise the shell topology survives and the encoding is
dropped.
"""
function rotate_volume!(m::GeoModel, tag, axis, origin, angle)
    caller="rotate_volume!"
    t=_tag(tag,caller,3)
    transform_entities!(m,_affine_rotation(axis,origin,angle,caller),
                        [(3,t)];caller=caller)
    return t
end

"""
    boolean_volumes!(model, op, a, b; tag=0) -> tag

Add a native Boolean volume combining existing volumes `a` and `b`. Supported
operations are `:union`, `:intersection`, and `:difference` (`a \\ b`). The
result owns operation-time snapshots of both operands, so later operand changes do
not change the Boolean geometry. A geometrically empty result (for example a
zero-volume face-touching intersection) binds nothing and returns `0`, matching
Gmsh's OCC kernel which reports an empty output list.
"""
function boolean_volumes!(m::GeoModel, op::Symbol, a, b; tag::Integer=0)
    caller="boolean_volumes!"
    op in (:union,:intersection,:difference) || throw(ArgumentError(
        "$caller: op must be :union, :intersection, or :difference"))
    ta=_tag(a,caller,3); tb=_tag(b,caller,3)
    haskey(m.volumes,ta) || throw(ArgumentError("$caller: unknown Volume[$ta]"))
    haskey(m.volumes,tb) || throw(ArgumentError("$caller: unknown Volume[$tb]"))
    requested=_tag(tag,caller,3)
    requested!=0 && (haskey(m.volumes,requested) || haskey(m.discrete,(3,requested))) && throw(ArgumentError(
        "$caller: Volume[$requested] already exists"))
    operand_a=_volume_surface(m,ta,caller)
    operand_b=_volume_surface(m,tb,caller)
    t=_alloc_tag!(m,3,requested,caller)
    haskey(m.volumes,t) && throw(ArgumentError(
        "$caller: automatic Volume[$t] already exists"))
    m.volumes[t]=Int[]
    m.booleans[t]=(op=op, a=ta, b=tb)
    m.boolean_operands[t]=(operand_a,operand_b)
    try
        _brep_materialize_boolean!(m,t,op,ta,tb,caller)
    catch
        delete!(m.volumes,t)
        delete!(m.booleans,t)
        delete!(m.boolean_operands,t)
        delete!(m.boolean_components,t)
        rethrow()
    end
    if isempty(m.volumes[t])
        # geometrically empty result (zero-volume contact) — OCC/Gmsh bind
        # nothing for it; drop the pre-allocated records. An automatic tag
        # was never claimed by any entity, so the watermark steps back.
        delete!(m.volumes,t)
        delete!(m.booleans,t)
        delete!(m.boolean_operands,t)
        delete!(m.boolean_components,t)
        requested==0 && m.next_tag[4]==t && (m.next_tag[4]-=1)
        return 0
    end
    return t
end

# Recoverable `Msg::Error` for diagnostics the operation survives (upstream
# reports them through `Msg::Error` and keeps going — e.g. `_multiBind`'s
# "Cannot bind multiple volumes to single tag"). Callers that own a Msg
# channel pass a `Vector{String}` sink; without one the diagnostic surfaces
# through Julia's error logger like an unconsumed stderr line.
_boolean_bind_msg!(sink::AbstractVector{String},msg::AbstractString)=
    (push!(sink,msg);nothing)
_boolean_bind_msg!(::Nothing,msg::AbstractString)=(@error msg;nothing)

"""
    boolean_volumes_multi!(model, op, objects, tools; tag=0,
                           remove_object=true, remove_tool=true) -> out tags

Multi-operand Boolean over volume lists — the `.geo` `BooleanX{..}{..}` form
mirroring Gmsh's OCC `booleanOperator`. `objects` and `tools` are volume tag
lists (`tools` may be empty); `op` is `:union`, `:intersection`,
`:difference`, or `:fragments`. The arrangement decomposes into cells labeled
by operand membership; each kept cell materializes into its own result
volume — one volume per disconnected piece for a fuse, one per object/tool
membership cell for the other ops — with partition faces shared between
adjacent cells.

Tag/delete semantics follow `occBooleanPreserveNumbering`: an operand whose
only image is itself (no geometric interaction) keeps its tag and stays in
`out`; an operand whose image is a single piece is rebound to its tag when
the operand is removed; all other pieces get fresh tags after the surviving
maximum. `remove_object`/`remove_tool` are the `Delete;` markers of each
operand group. With an explicit `tag`, upstream `_multiBind` binds the first
top-dim piece to `tag` and reports `Msg::Error` on every further piece — the
operation still succeeds and the extra pieces are dropped, not rebound.
`msg_out` collects that recoverable diagnostic for the caller's Msg channel;
without a sink it prints through Julia's logger. Returns the output volume
tags in piece order, matching Gmsh's `outDimTags`. When `image_out`
is a `Vector{Vector{Int}}` it is resized to the operand count and filled with
each operand's result-tag image — the `outDimTagsMap` equivalent.
"""
function boolean_volumes_multi!(m::GeoModel,op::Symbol,
        objects::AbstractVector{<:Integer},tools::AbstractVector{<:Integer};
        tag::Integer=0,remove_object::Bool=true,remove_tool::Bool=true,
        caller::AbstractString="boolean_volumes_multi!",
        image_out::Union{Nothing,Vector{Vector{Int}}}=nothing,
        msg_out::Union{Nothing,AbstractVector{String}}=nothing,
        snapshots::Bool=true,fresh_floor::Int=0)
    op in (:union,:intersection,:difference,:fragments) || throw(ArgumentError(
        "$caller: op must be :union, :intersection, :difference, or :fragments"))
    remove_object isa Bool && remove_tool isa Bool || throw(ArgumentError(
        "$caller: remove flags must be Bool"))
    nobj=length(objects)
    nobj>=1 || throw(ArgumentError("$caller: at least one object operand"))
    tags=Int[_tag(t,caller,3) for t in objects]
    append!(tags,Int[_tag(t,caller,3) for t in tools])
    N=length(tags)
    length(unique(tags))==N || throw(ArgumentError(
        "$caller: Boolean operands must be distinct volumes"))
    for t in tags
        haskey(m.volumes,t) || throw(ArgumentError(
            "$caller: unknown Volume[$t]"))
    end
    requested=_tag(tag,caller,3)
    requested!=0 && (haskey(m.volumes,requested) ||
        haskey(m.discrete,(3,requested))) && throw(ArgumentError(
            "$caller: Volume[$requested] already exists"))
    # operand snapshots are operation-time — take them before any mutation.
    # They only serve the analytic (non-conforming) mesh path and Boolean
    # bounds; an operand whose snapshot cannot be formed (a Boolean of
    # coplanar boxes: the triangle-soup Boolean refuses coplanar overlap)
    # records why, and only a consumer of that snapshot fails. The OCC
    # bridge's scratch model is discarded after publication and takes none.
    meshes=Any[snapshots ? _boolean_operand_snapshot(m,t,caller) :
               _BooleanSnapshotFailure("no snapshot taken by the OCC kernel")
               for t in tags]
    kept,touched=_brep_collect_faces_n(m,op,tags,nobj,caller)
    if isempty(kept)
        # empty result — OCC binds nothing; operands still get removed per
        # their group's Delete flag (nothing of them remains in the result)
        for i in 1:N
            rem=i<=nobj ? remove_object : remove_tool
            rem && _remove_volume_entity!(m,tags[i])
        end
        if image_out!==nothing
            resize!(image_out,N)
            for i in 1:N
                image_out[i]=Int[]
            end
        end
        return Int[]
    end
    # the OCC bridge publishes faces in OpenCASCADE's orientation and edge
    # order (`snapshots=false` is its scratch model)
    pieces,image,created=_brep_materialize_multi!(
        m,op,tags,kept,touched,N,nobj,caller;natural=!snapshots)
    # operand dispositions (OCC preserve-numbering):
    #   image empty → the operand is deleted from the result — removed when
    #   its group carries Delete
    #   single materialized image + remove → the piece rebinds the tag
    #   unmodified (pseudo) → preserved in place
    try
        unbind=falses(N)
        piece_tag=zeros(Int,length(pieces))
        if requested==0
            for i in 1:N
                rem=i<=nobj ? remove_object : remove_tool
                imgs=image[i]
                if length(imgs)==1 && pieces[imgs[1]].pseudo==i
                    continue                       # Extent 0 — preserved
                elseif isempty(imgs)
                    unbind[i]=rem                  # IsDeleted
                elseif op!==:union && length(imgs)==1 && rem &&
                        count(j->image[j]==imgs &&
                            pieces[imgs[1]].pseudo!=j,1:N)==1
                    # the operand is the unique source whose entire image is
                    # this piece — a 1:1 modification that rebinds the tag
                    # (OCC preserve-numbering); a piece shared by several
                    # sole-image operands (a fuse) is not a bijection
                    unbind[i]=true
                    piece_tag[imgs[1]]=tags[i]
                else
                    unbind[i]=rem
                end
            end
        else
            # upstream `_multiBind(result, tag, …)`: the first result piece
            # binds at `tag` (recursively); a second top-dim piece reports
            # `Msg::Error("Cannot bind multiple volumes to single tag")` and
            # the unbound remainder is dropped — the operator still succeeds.
            length(pieces)>1 && _boolean_bind_msg!(msg_out,
                "Cannot bind multiple volumes to single tag $requested")
            for i in 1:N
                rem=i<=nobj ? remove_object : remove_tool
                imgs=image[i]
                # an unmodified operand under an explicit tag is re-bound to
                # the result tag, not deleted
                if length(imgs)==1 && pieces[imgs[1]].pseudo==i && !rem
                    continue
                end
                unbind[i]=rem
            end
        end
        if requested!=0
            p=pieces[1]
            for i in 1:N
                (unbind[i] && i!=p.pseudo) || continue
                _remove_volume_entity!(m,tags[i])
            end
            if p.pseudo!=0
                # the sole result is an unmodified operand — it moves to the
                # requested tag when removed; when kept, OCC returns the
                # requested tag in outDimTags but the model keeps the operand
                # in place (no copy is materialized)
                rem_i=p.pseudo<=nobj ? remove_object : remove_tool
                rem_i && model_set_tag!(m,3,tags[p.pseudo],requested)
            else
                _bind_boolean_piece!(m,requested,op,tags,meshes,p,caller)
            end
            # upstream `_multiBind` never binds the remainder pieces — their
            # exclusive sub-entities leave the model with them (shared
            # partition faces stay reachable through the bound volume)
            if length(pieces)>1
                keep_sh=Set{Int}();keep_s=Set{Int}();keep_l=Set{Int}()
                keep_c=Set{Int}();keep_p=Set{Int}()
                for (_,vol) in m.volumes, sh in vol
                    push!(keep_sh,abs(sh))
                    for st in get(m.surface_loops,abs(sh),Int[])
                        push!(keep_s,abs(st))
                    end
                end
                for st in keep_s, lt in get(m.surfaces,st,Int[])
                    push!(keep_l,abs(lt))
                end
                for lt in keep_l, ct in get(m.loops,lt,Int[])
                    push!(keep_c,abs(ct))
                end
                for ct in keep_c, pt in get(m.curves,ct,())
                    push!(keep_p,pt)
                end
                for sh in created.shells
                    sh in keep_sh || delete!(m.surface_loops,sh)
                end
                for st in created.surfaces
                    st in keep_s && continue
                    delete!(m.surfaces,st)
                    delete!(m.surface_types,st)
                    delete!(m.surface_geometry,st)
                end
                for lt in created.loops
                    lt in keep_l || delete!(m.loops,lt)
                end
                for ct in created.curves
                    ct in keep_c && continue
                    delete!(m.curves,ct)
                    delete!(m.curve_types,ct)
                    delete!(m.curve_geometry,ct)
                    delete!(m.curve_control_points,ct)
                    delete!(m.curve_params,ct)
                end
                for pt in created.points
                    pt in keep_p && continue
                    delete!(m.points,pt)
                    delete!(m.point_size,pt)
                    delete!(m.point_w,pt)
                end
            end
            if image_out!==nothing
                resize!(image_out,N)
                for i in 1:N
                    imgs=image[i]
                    if op===:union
                        # Fuse's volume history reports bound source tags,
                        # including retained operands outside the result.
                        image_out[i]=haskey(m.volumes,tags[i]) ? Int[tags[i]] : Int[]
                    elseif length(imgs)==1 && pieces[imgs[1]].pseudo==i &&
                            !unbind[i]
                        image_out[i]=Int[tags[i]]
                    elseif isempty(imgs) || !(1 in imgs)
                        # dropped pieces leave no bound image — only the
                        # operand(s) producing the tagged piece map to it
                        image_out[i]=Int[]
                    else
                        image_out[i]=Int[requested]
                    end
                end
            end
            return [requested]
        end
        for i in 1:N
            unbind[i] || continue
            _remove_volume_entity!(m,tags[i])
        end
        # rebound pieces bind during the operand pass; fresh pieces take
        # sequential tags after the surviving maximum (OCC _multiBind order)
        for (pi,p) in enumerate(pieces)
            p.pseudo!=0 && continue
            piece_tag[pi]==0 && continue
            _bind_boolean_piece!(m,piece_tag[pi],op,tags,meshes,p,caller)
        end
        fresh=isempty(m.volumes) ? 0 : maximum(keys(m.volumes))
        # the OCC bridge's scratch model numbers fresh pieces above every
        # operand tag, so a fresh piece is never taken for a rebound operand
        fresh=max(fresh,fresh_floor)
        out=Int[]
        for (pi,p) in enumerate(pieces)
            if p.pseudo!=0
                push!(out,tags[p.pseudo]);continue
            end
            if piece_tag[pi]==0
                fresh+=1
                while haskey(m.volumes,fresh)
                    fresh+=1
                end
                piece_tag[pi]=fresh
                _bind_boolean_piece!(m,fresh,op,tags,meshes,p,caller)
            end
            push!(out,piece_tag[pi])
        end
        # a multi-piece fuse extracts each volume's own component from the
        # shared fused snapshot mesh — link them like the binary path does
        # (preserved operands mesh through their own records)
        bound=[piece_tag[pi] for (pi,p) in enumerate(pieces)
               if p.pseudo==0]
        # pieces sharing one snapshot mesh — all fuse pieces share the fused
        # mesh; cell-op pieces with equal membership masks share a cell mesh —
        # each extracts its own connected components via the link marker
        # (preserved operands mesh through their own records)
        if op===:union
            if length(pieces)>1 && !isempty(bound)
                primary=bound[1]
                m.boolean_components[primary]=primary
                for t in bound[2:end]
                    m.boolean_components[t]=primary
                end
            end
        else
            cell_tags=Dict{UInt64,Vector{Int}}()
            for (pi,p) in enumerate(pieces)
                p.pseudo==0 || continue
                push!(get!(cell_tags,p.srcs,Int[]),piece_tag[pi])
            end
            for shared in values(cell_tags)
                length(shared)>1 || continue
                primary=shared[1]
                m.boolean_components[primary]=primary
                for t in shared[2:end]
                    m.boolean_components[t]=primary
                end
            end
        end
        if image_out!==nothing
            resize!(image_out,N)
            for i in 1:N
                image_out[i]=op===:union ?
                    (haskey(m.volumes,tags[i]) ? Int[tags[i]] : Int[]) :
                    Int[out[pi] for pi in image[i]]
            end
        end
        return out
    catch
        for sh in created.shells
            delete!(m.surface_loops,sh)
        end
        _occ_materialize_rollback!(
            m,created.points,created.curves,created.loops,created.surfaces,0)
        rethrow()
    end
end

function _boolean_operand_snapshot(m::GeoModel,t::Int,caller)
    try
        return _volume_surface(m,t,caller)
    catch err
        (err isa ArgumentError || err isa ErrorException) || rethrow()
        return _BooleanSnapshotFailure(sprint(showerror,err))
    end
end

_boolean_snapshot_mesh(snap::Mesh,caller)=snap
_boolean_snapshot_mesh(snap::_BooleanSnapshotFailure,caller)=throw(ArgumentError(
    "$caller: a Boolean operand has no surface snapshot ($(snap.reason))"))

# Materialize one result piece's volume records at `t`. `meshes` are the
# operand snapshots; the piece's mesh cell is its membership mask — nothing
# for a fuse piece, whose boundary is the fused mesh's own component.
function _bind_boolean_piece!(m::GeoModel,t::Int,op::Symbol,
        tags::Vector{Int},meshes,p,caller)
    haskey(m.volumes,t) && throw(ArgumentError(
        "$caller: Volume[$t] already exists"))
    _alloc_tag!(m,3,t,caller)
    isempty(p.shells) && throw(ErrorException(
        "$caller: Boolean result piece has no boundary shells"))
    m.volumes[t]=p.shells
    m.booleans[t]=(op=op,operands=copy(tags))
    if get(p,:swept_tube,false)
        m.booleans[t]=merge(m.booleans[t],(swept_tube=true,))
    end
    m.boolean_operands[t]=(meshes=meshes,
                           cell=op===:union ? nothing : p.srcs,
                           members=p.srcs)
    return t
end

function _has_entity(m::GeoModel, dim::Int, tag::Int)
    haskey(m.discrete,(dim,tag)) && return true
    dim==0 && return haskey(m.points,tag)
    dim==1 && return haskey(m.curves,tag)
    dim==2 && return haskey(m.surfaces,tag)
    return haskey(m.volumes,tag)
end

function _physical_group_key(dim,tag,caller)
    d=_dimension(dim,caller)
    # Lookups take the raw tag — `.geo` can bind names to negative physical
    # tags, and a negative group tag simply resolves to nothing in the
    # observable (abs-keyed) view.
    t=_tag(tag,caller,d)
    return (d,t)
end

function _physical_name_is_available(m::GeoModel,dimension::Int,
                                     name::String)
    isempty(name) && return false
    return all(d!=dimension || existing!=name
               for ((d,_),existing) in m.physical_names)
end

"""
    add_physical_group!(model, dim, tags; tag=0, name="") -> tag

Group one or more existing entities of dimension `dim` under an independent
physical tag. Automatic physical tags share one global namespace across entity
dimensions, separate from geometry tags. An optional nonempty `name` is recorded
when no group in the same dimension already uses it; the group is still added when
the requested name is unavailable. As in Gmsh, a negative member stands for the
reversed entity: queries of the entity return the tag of the group negated.
"""
function add_physical_group!(m::GeoModel, dim::Integer, tags; tag::Integer=0,
                             name::AbstractString="", _literal_tag::Bool=false)
    caller="add_physical_group!"
    d=_dimension(dim,caller)
    members=Int[_signed_member_tag(t,caller,d) for t in tags]
    ents=abs.(members)
    isempty(ents) && throw(ArgumentError("$caller: physical group needs at least one entity"))
    length(unique(ents))==length(ents) || throw(ArgumentError(
        "$caller: physical group contains duplicate entity tags"))
    for ent in ents
        _has_entity(m,d,ent) || throw(ArgumentError(
            "$caller: unknown entity ($d,$ent)"))
    end
    group_name=String(name)
    requested=if _literal_tag
        tag isa Integer || throw(ArgumentError("$caller: tag must be an integer"))
        tag isa Bool && throw(ArgumentError("$caller: tag must not be Bool"))
        (-typemax(Int32)<=tag<=typemax(Int32)) || throw(ArgumentError(
            "$caller: tag magnitude exceeds Int32"))
        Int(tag)
    else
        _tag(tag,caller,d)
    end
    pt=_alloc_physical_tag(m,requested,caller;literal_tag=_literal_tag,
                           dimension=d)
    haskey(m.physical,(d,pt)) && throw(ArgumentError("$caller: Physical($d,$pt) already exists"))
    m.physical[(d,pt)]=ents
    for (ent,member) in zip(ents,members)
        # `GModel::addPhysicalGroup` stores `t>0 ? tag : -tag` on each entity.
        push!(get!(() -> Int[],m.entity_physicals,(d,ent)),
              member<0 ? -pt : pt)
    end
    _physical_name_is_available(m,d,group_name) &&
        (m.physical_names[(d,pt)]=group_name)
    m.physical_tag_max=max(m.physical_tag_max,pt)
    return pt
end

"""
    set_physical_name!(model, dim, tag, name) -> name

Bind `name` to the physical tag `tag` in dimension `dim`, returning the
effective name bound at that tag. Names are unique within one entity dimension.
As in Gmsh 4.15.2 (`GModel::setPhysicalName`), `tag == 0` resolves to
`maxPhysicalNumber(dim) + 1` and the raw tag is bound whether or not a group
currently carries it; an empty name binds nothing, a name already used in that
dimension binds nothing at the requested tag, and an already named tag keeps
its existing name — use [`remove_physical_name!`](@ref) before assigning a
replacement.
"""
function set_physical_name!(m::GeoModel, dim::Integer, tag::Integer, name::AbstractString)
    caller="set_physical_name!"
    dimension=_dimension(dim,caller)
    tag isa Integer || throw(ArgumentError("$caller: tag must be an integer"))
    tag isa Bool && throw(ArgumentError("$caller: tag must not be Bool"))
    (-typemax(Int32)<=tag<=typemax(Int32)) || throw(ArgumentError(
        "$caller: tag magnitude exceeds Int32"))
    group_name=String(name)
    # `GModel::setPhysicalName` — a name already bound in this dimension wins
    # (`getPhysicalNumber` resolves it and the binding stays put, so nothing is
    # bound at the requested tag); `tag == 0` auto-assigns
    # `getMaxPhysicalNumber(dim) + 1`; the `(dim, tag)` key keeps its existing
    # name when already taken (std::map `insert` never overwrites). The raw
    # tag is bound whether or not a group currently carries it.
    isempty(group_name) ||
        (_physical_name_is_available(m,dimension,group_name) || return "")
    number=tag==0 ? _max_entity_physical_number(m,dimension)+1 : Int(tag)
    key=(dimension,number)
    existing=get(m.physical_names,key,"")
    isempty(existing) || return existing
    isempty(group_name) || (m.physical_names[key]=group_name)
    return group_name
end

function _physical_dim_tags(dim_tags,caller)
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dim_tags must be a vector or tuple of (dimension, tag) pairs"))
    result=Tuple{Int,Int}[]
    for entry in dim_tags
        pair=if entry isa Pair
            (first(entry),last(entry))
        elseif entry isa Tuple && length(entry)==2
            entry
        else
            throw(ArgumentError(
                "$caller: each dim_tags entry must be a (dimension, tag) pair"))
        end
        push!(result,_physical_group_key(pair[1],pair[2],caller))
    end
    return unique!(result)
end

"""
    remove_physical_groups!(model, dim_tags=()) -> Int

Remove the selected `(dimension, physical_tag)` groups and their name bindings,
returning the number of selected tags that carried a group or name binding.
An empty selection clears every entity's physical memberships without erasing
the name table, matching `gmsh::model::removePhysicalGroups`; a targeted
selection erases each tag's name binding even when no group exists there, and
such a name-only erasure counts as a removal. Unknown valid groups are ignored,
all inputs are checked before mutation, and the global automatic-tag counter
remains monotonic.
"""
function remove_physical_groups!(m::GeoModel,dim_tags=())
    caller="remove_physical_groups!"
    selected=_physical_dim_tags(dim_tags,caller)
    removed=0
    if isempty(selected)
        # `gmsh::model::removePhysicalGroups({})` — `resetPhysicalGroups` +
        # `GModel::removePhysicalGroups`: every entity's physical list is
        # cleared but the name table is NOT erased.
        removed=length(m.physical)
        empty!(m.physical)
        for pnums in values(m.entity_physicals)
            empty!(pnums)
        end
        return removed
    end
    for key in selected
        # `GModel::removePhysicalGroup` strips every entity physical whose
        # `abs` equals the tag and erases the raw name binding — both run
        # unconditionally, so a name bound to a groupless tag is erased too.
        # A tag counts as removed when it carried a group or a name binding,
        # so a name-only erasure reports a removal like Gmsh's mutation does.
        had_group=haskey(m.physical,key)
        had_name=haskey(m.physical_names,key)
        had_group && delete!(m.physical,key)
        had_name && delete!(m.physical_names,key)
        (had_group || had_name) && (removed+=1)
        for ((d,e),pnums) in m.entity_physicals
            d==key[1] || continue
            filter!(pnum->abs(pnum)!=key[2],pnums)
        end
    end
    return removed
end

"""
    remove_physical_name!(model, name) -> Int

Remove `name` from every Physical group carrying it without removing any group or
geometry. Return the number of names removed; a missing or empty name is a no-op.
"""
function remove_physical_name!(m::GeoModel,name::AbstractString)
    group_name=String(name)
    isempty(group_name) && return 0
    targets=Tuple{Int,Int}[
        key for (key,existing) in m.physical_names if existing==group_name]
    for key in targets
        delete!(m.physical_names,key)
    end
    return length(targets)
end

# Live members of a stored Physical group. `.geo` `Delete` leaves the stale
# member integers in the record (Gmsh's internals keep them and resurrect the
# membership if the tag is re-created), so resolution filters to entities that
# currently exist — the same view `GModel::getPhysicalGroups` produces.
function _physical_live_members(m::GeoModel,dimension::Int,members)
    return Int[tag for tag in members
               if _model_entity_known(m,dimension,tag)]
end

"""
    model_physical_groups(model, dim=-1) -> Vector{Tuple{Int,Int}}

Return detached Physical `(dimension, tag)` pairs in deterministic order. `dim=-1`
selects every dimension; `dim=0:3` filters the result.
"""
function model_physical_groups(m::GeoModel,dim=-1)
    dimension=_query_dimension(dim,"model_physical_groups")
    # A group whose members all resolve to nothing is not listed, matching
    # `GModel::getPhysicalGroups`, which builds the map from live entities.
    groups=Tuple{Int,Int}[
        key for (key,members) in m.physical
        if (dimension==-1 || key[1]==dimension) &&
           !isempty(_physical_live_members(m,key[1],members))]
    return sort!(groups)
end

"""
    model_entities_for_physical_group(model, dim, tag) -> Vector{Int}

Return detached, sorted entity tags for an existing Physical group.
"""
function model_entities_for_physical_group(m::GeoModel,dim,tag)
    key=_physical_group_key(dim,tag,"model_entities_for_physical_group")
    members=get(m.physical,key,nothing)
    # `getEntitiesForPhysicalGroup` reads the *derived* map: a raw group with
    # no live member (empty `={}`, or every member `Delete`d/unresolvable) is
    # absent there and reports "Physical ... does not exist".
    live=members===nothing ? Int[] : _physical_live_members(m,key[1],members)
    isempty(live) && throw(ArgumentError(
        "model_entities_for_physical_group: Physical$(key) does not exist"))
    return sort!(live)
end

"""
    model_physical_groups_for_entity(model, dim, tag) -> Vector{Int}

Return the Physical tags an existing geometry entity carries, in stored order.
Tags are signed like Gmsh's `getPhysicalGroupsForEntity`: an entity added to a
group through a negative `.geo` member or group tag reports the corresponding
negative tag.
"""
function model_physical_groups_for_entity(m::GeoModel,dim,tag)
    caller="model_physical_groups_for_entity"
    dimension=_dimension(dim,caller)
    entity_tag=_tag(tag,caller,dimension)
    entity_tag>=0 || throw(ArgumentError("$caller: entity tag must be non-negative"))
    key=(dimension,entity_tag)
    _has_entity(m,key...) || throw(ArgumentError(
        "$caller: entity $(key) does not exist"))
    return copy(get(m.entity_physicals,key,Int[]))
end

"""
    model_physical_name(model, dim, tag) -> String

Return the Physical group name, or an empty string when the group is unnamed or
does not exist.
"""
function model_physical_name(m::GeoModel,dim,tag)
    key=_physical_group_key(dim,tag,"model_physical_name")
    return get(m.physical_names,key,"")
end

"""
    model_entities_for_physical_name(model, name) -> Vector{Tuple{Int,Int}}

Return detached, sorted geometry `(dimension, tag)` pairs belonging to every group
named `name`. The same name can identify one group in each dimension. A missing or
empty name is rejected.
"""
function model_entities_for_physical_name(m::GeoModel,name::AbstractString)
    group_name=String(name)
    isempty(group_name) && throw(ArgumentError(
        "model_entities_for_physical_name: Physical name must not be empty"))
    group_keys=Tuple{Int,Int}[
        key for (key,existing) in m.physical_names if existing==group_name]
    isempty(group_keys) && throw(ArgumentError(
        "model_entities_for_physical_name: Physical name $(repr(group_name)) does not exist"))
    entities=Tuple{Int,Int}[]
    for key in group_keys
        # `getEntitiesForPhysicalName` matches `abs(entity->physicals[j])`
        # against the *raw* bound tag — a name bound to a negative tag never
        # resolves, and a raw tag of 0 hits the pnum-0 view group.
        key[2]<0 && continue
        for entity in _physical_live_members(
                m,key[1],get(m.physical,key,Int[]))
            push!(entities,(key[1],entity))
        end
    end
    # Gmsh reports "Physical name '...' does not exist" whenever the lookup
    # yields no entities — including a bound name that resolves to nothing.
    isempty(entities) && throw(ArgumentError(
        "model_entities_for_physical_name: Physical name $(repr(group_name)) does not exist"))
    return sort!(unique!(entities))
end

"""
    model_physical_groups_entities(model, dim=-1)

Return the same ordered groups as [`model_physical_groups`](@ref), together with a
detached vector of sorted `(dimension, entity_tag)` members for each group.
"""
function model_physical_groups_entities(m::GeoModel,dim=-1)
    groups=model_physical_groups(m,dim)
    entities=Vector{Vector{Tuple{Int,Int}}}(undef,length(groups))
    for (index,(dimension,physical_tag)) in pairs(groups)
        entities[index]=Tuple{Int,Int}[
            (dimension,tag) for tag in sort!(_physical_live_members(
                m,dimension,m.physical[(dimension,physical_tag)]))]
    end
    return groups,entities
end

"""
    model_entity(model, dim, tag)

Return the stored native entity representation for `(dim,tag)`, or `nothing`
when that entity does not exist.
"""
function model_entity(m::GeoModel, dim::Integer, tag::Integer)
    caller="model_entity"
    d=_dimension(dim,caller); t=_tag(tag,caller,d)
    d==0 && return get(m.points,t,nothing)
    d==1 && return get(m.curves,t,nothing)
    d==2 && return get(m.surfaces,t,nothing)
    d==3 && return get(m.volumes,t,nothing)
end

"""
    model_physical_tags(model, dim, tag) -> Vector{Int}

Return a copy of the entity tags in a physical group, or an empty vector when
the group does not exist.
"""
function model_physical_tags(m::GeoModel, dim::Integer, tag::Integer)
    caller="model_physical_tags"
    d=_dimension(dim,caller); t=_tag(tag,caller,d)
    members=get(m.physical,(d,t),nothing)
    members===nothing && return Int[]
    return _physical_live_members(m,d,members)
end

function _loop_points(m::GeoModel, loop_id::Int)
    curves=m.loops[loop_id]
    pts=Int[]
    for signed in curves
        a,b=m.curves[abs(signed)]
        signed>0 ? push!(pts,a) : push!(pts,b)
    end
    return pts
end

# Interior native parameters a curved boundary contributes to a polygon
# chain: the stored `Mesh 1` discretization when present — so post-mesh
# projections see the exact emitted nodes — else a uniform interior sample.
function _surface_curve_polygon_params(m::GeoModel,curve::Int,
                                       caller::AbstractString;
                                       fallback::Int=32)
    stored=get(m.curve_params,curve,nothing)
    (stored!==nothing && length(stored)>2) && return @view(stored[2:end-1])
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    return Float64[t0+(t1-t0)*(k/(fallback+1)) for k in 1:fallback]
end

# Ordered 3-D vertex chain for a boundary loop: each curve contributes its
# traversal-direction start endpoint plus, for non-`Line` curves, the
# interior subdivision coordinates in traversal order. The curve's trailing
# endpoint is omitted — it is the next curve's start (and the last curve's
# end is the first's start). Returns `(coordinates, representative_tags,
# is_endpoint)` — sampled coordinates reuse the curve's first endpoint tag
# for diagnostics, and `is_endpoint` marks entries that are stored model
# points (vs evaluated interior samples).
function _surface_loop_vertex_chain(m::GeoModel,loop_id::Int,
                                    caller::AbstractString)
    haskey(m.loops,loop_id) || throw(ArgumentError(
        "$caller: unknown Loop[$loop_id]"))
    vertices=NTuple{3,Float64}[]
    tags=Int[]
    endpoints=Bool[]
    for signed in m.loops[loop_id]
        curve=abs(signed)
        haskey(m.curves,curve) || throw(ArgumentError(
            "$caller: Loop[$loop_id] references unknown Curve[$curve]"))
        a,b=m.curves[curve]
        start=signed>0 ? a : b
        push!(vertices,m.points[start]);push!(tags,start);push!(endpoints,true)
        _curve_type(m,curve)===:line && continue
        interior=_surface_curve_polygon_params(m,curve,caller)
        for u in (signed>0 ? interior : Iterators.reverse(interior))
            push!(vertices,_model_curve_point(m,curve,u,caller))
            push!(tags,a);push!(endpoints,false)
        end
    end
    return vertices,tags,endpoints
end

function _add_surface_point!(xs,ys,mesh_sizes,index,canonical,m::GeoModel,
                             pid::Int,caller,plane)
    haskey(index, pid) && return index[pid]
    haskey(m.points,pid) || throw(ArgumentError("$caller: unknown Point[$pid]"))
    p=m.points[pid]
    scale=max(1.0,hypot(p...))
    abs(_plane_offset(plane,p))<=1e-12*scale || throw(ArgumentError(
        "$caller: Point[$pid] is not coplanar with the surface " *
        "(off-plane distance $(_plane_offset(plane,p)))"))
    ax=plane.axes
    push!(xs,p[ax[1]]); push!(ys,p[ax[2]])
    # The stored value is a marker: 0.0 marks an unconstrained point;
    # `_surface_vertex_sizes` converts markers into incident-edge target
    # sizes once the initial triangulation exists.
    push!(mesh_sizes,get(m.point_size,pid,0.0))
    u=p[ax[1]];v=p[ax[2]]
    # Same -0.0 canonicalization `dedup_points` applies, so output-mesh keys
    # match bitwise.
    canonical[(u==0 ? 0.0 : u,v==0 ? 0.0 : v)]=p
    index[pid]=length(xs)
    return index[pid]
end

function _add_surface_curve_point!(xs,ys,mesh_sizes,index,canonical,
                                   m::GeoModel,point,
                                   mesh_size::Float64,curve::Int,
                                   caller::AbstractString,plane)
    scale=max(1.0,hypot(point...))
    tolerance=128eps(Float64)*scale
    matched_vertex=0
    matched_point=0
    for point_tag in sort!(collect(keys(index)))
        candidate=m.points[point_tag]
        distance=hypot(candidate[1]-point[1],candidate[2]-point[2],
                       candidate[3]-point[3])
        distance<=tolerance || continue
        vertex=index[point_tag]
        if matched_vertex!=0 && matched_vertex!=vertex
            throw(ArgumentError(
                "$caller: Curve[$curve] subdivision coincides with " *
                "Points[$matched_point] and [$point_tag]"))
        end
        matched_vertex=vertex
        matched_point=point_tag
    end
    if matched_vertex!=0
        existing=mesh_sizes[matched_vertex]
        # Unsized markers (<=0) keep the existing value; otherwise the
        # tighter constraint wins, like the embedded-point `min` above.
        mesh_sizes[matched_vertex]=
            existing>0 ? (mesh_size>0 ? min(existing,mesh_size) : existing) :
                         mesh_size
        return matched_vertex
    end
    ax=plane.axes
    u=point[ax[1]];v=point[ax[2]]
    push!(xs,u);push!(ys,v)
    push!(mesh_sizes,mesh_size)
    canonical[(u==0 ? 0.0 : u,v==0 ? 0.0 : v)]=point
    return length(xs)
end

@inline function _surface_curve_mesh_size(m::GeoModel,curve::Int,
                                          parameter::Float64,
                                          caller::AbstractString)
    a,b=m.curves[curve]
    # `point_size` stores 0 for unsized points (Gmsh's `!lc → MAX_LC`
    # convention). A curve with no sized endpoint contributes no
    # interpolation constraint at all — upstream's `setLcs` sizes those
    # boundary vertices by incident edge length, which
    # `_surface_vertex_sizes` reproduces, so the unsized marker
    # (0.0) is returned rather than a fabricated value.
    first_size=get(m.point_size,a,0.0)
    last_size=get(m.point_size,b,0.0)
    first_size<=0.0 && last_size<=0.0 && return 0.0
    # A sized endpoint propagates toward the edge length, matching the
    # boundary-mesh-derived sizing used for unconstrained vertices. `parameter`
    # arrives in the curve's native frame; the interpolation weight is the
    # normalized fraction.
    p,q=m.points[a],m.points[b]
    edge_length=hypot(q[1]-p[1],q[2]-p[2],q[3]-p[3])
    first_size<=0.0 && (first_size=edge_length)
    last_size<=0.0 && (last_size=edge_length)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    alpha=(parameter-t0)/(t1-t0)
    mesh_size=muladd(alpha,last_size-first_size,first_size)
    (isfinite(mesh_size) && mesh_size>0) || throw(ErrorException(
        "$caller: Curve[$curve] has an unrepresentable interpolated Point size"))
    return mesh_size
end

# A node of a built-in `Line` at chord fraction `parameter`.
@inline function _model_line_mesh_node(p::NTuple{3,Float64},q::NTuple{3,Float64},
                                       parameter::Float64,caller,curve)
    return (_affine_coordinate(p[1],0.0,parameter,0.0,0.0,q[1],0.0,0.0,
                p[1],0.0,0.0,caller,curve),
            _affine_coordinate(p[2],0.0,parameter,0.0,0.0,q[2],0.0,0.0,
                p[2],0.0,0.0,caller,curve),
            _affine_coordinate(p[3],0.0,parameter,0.0,0.0,q[3],0.0,0.0,
                p[3],0.0,0.0,caller,curve))
end

function _periodic_curve_point(m::GeoModel,curve::Int,parameter::Float64,
                               caller::AbstractString;_native_producer::Bool=false,
                               _parameter_source=m.curve_params)
    # The cycle guard is made only on an affine slave's routed chain: an
    # ordinary Curve evaluates each node without allocating one.
    return _periodic_curve_point(m,curve,parameter,caller,nothing;
        _native_producer,_parameter_source)
end

function _periodic_curve_point(m::GeoModel,curve::Int,parameter::Float64,
                               caller::AbstractString,seen::Union{Nothing,Set{Int}};
                               _native_producer::Bool=false,
                               _parameter_source=m.curve_params)
    # A periodic slave curve emits its master's mesh coordinates verbatim:
    # upstream copies `mesh_vertices` through the relation transform instead
    # of re-evaluating the slave geometry, so every face sharing the slave
    # sees bitwise-identical nodes to the periodic surface copy. Orientation-
    # only relations (no affine) cannot map coordinates, so those keep the
    # slave's own evaluator. Cyclic relations converge instead of starving
    # like upstream: each cycle's lowest-tagged member is the native anchor
    # (the seed `_model_periodic_cycle_seeds` meshes first), and every other
    # member's routed chain terminates at the anchor's own evaluation, so the
    # stored position satisfies `slave == affine(master)` bitwise on the
    # shared node.
    constraint=get(m.periodic,(1,curve),nothing)
    if constraint!==nothing && constraint.affine!==nothing &&
            (seen===nothing || !(curve in seen))
        master=Int(abs(constraint.master_entity))
        seeds=_model_periodic_cycle_seeds(m,(curve,))
        if haskey(m.curves,master) && (isempty(seeds) || only(seeds)!=curve)
            t0,t1=_model_curve_param_bounds(m,curve,caller)
            m0,m1=_model_curve_param_bounds(m,master,caller)
            # The stored parameter lists carry the vertex pairing —
            # resolving the slave's parameter to its paired MASTER entry
            # reproduces `affine(master node)` bitwise; recomputing the
            # mirror inside the evaluation is not involutive in floating
            # point.
            u=nothing
            slave_params=get(_parameter_source,curve,nothing)
            master_params=get(_parameter_source,master,nothing)
            if slave_params!==nothing && master_params!==nothing &&
                    length(slave_params)==length(master_params)
                # The first nearest stored parameter, without an n-entry
                # temporary per node (a slave sweep was quadratic in bytes).
                _,index=findmin(value->abs(value-parameter),slave_params)
                if abs(slave_params[index]-parameter)<=
                        1e-9*max(1.0,abs(t1-t0))
                    u=constraint.reversed ? master_params[end+1-index] :
                                            master_params[index]
                end
            end
            u===nothing && (u=constraint.reversed ?
                m1-(parameter-t0) : parameter-t0+m0)
            seen===nothing && (seen=Set{Int}())
            push!(seen,curve)
            point=_periodic_curve_point(m,master,u,caller,seen;
                _native_producer,_parameter_source)
            coefficients,translation=_periodic_affine_3x4(constraint.affine)
            return _model_affine_point(
                coefficients,translation,point,caller,curve)
        end
    end
    # Discrete curves evaluate through their classified parametrization —
    # `_model_curve_point`'s leading dispatch — never the `m.curves` table.
    haskey(m.discrete,(1,curve)) &&
        return _model_curve_point(m,curve,parameter,caller)
    # `parameter` is the stored/native parameter convention: the chord
    # fraction for `Line`, the sweep/native parameter for arcs and the
    # spline family, and the OCC range for materialized edges. An OCC line
    # carries `gp_Lin` parameters (its `t0` need not be 0), so it must
    # evaluate through `_occ_line_point` rather than the chord fraction —
    # `_model_curve_point`'s dispatch orders OCC kinds ahead of `:line`.
    if _curve_type(m,curve)===:line && _occ_geometry(m,curve)===nothing
        a,b=m.curves[curve];p=m.points[a];q=m.points[b]
        point=_native_producer ? _model_native_line_point(p,q,parameter) :
            _model_line_mesh_node(p,q,parameter,caller,curve)
    else
        point=_model_curve_point(m,curve,parameter,caller)
    end
    all(isfinite,point) || throw(ArgumentError(
        "$caller: Curve[$curve] periodic subdivision is not Float64-representable"))
    return point
end

# A periodic-sync transported position: parameters propagated across a
# relation carry their paired node's stored coordinates through the affine
# (`positions` is built by `_synchronize_periodic_parameters!`), so the
# emitted vertex satisfies `slave == affine(master)` bitwise — upstream
# copies `mesh_vertices` through the transform rather than re-evaluating,
# and re-evaluating a projected parameter is not invertible to the stored
# node anyway. Only exact-translation relations transport; everything else
# falls back to the routed/native evaluation.
function _periodic_forced_curve_point(m::GeoModel,curve::Int,
                                      parameter::Float64,positions,caller)
    if positions!==nothing
        curve_positions=get(positions,curve,nothing)
        if curve_positions!==nothing
            # A retained Curve node has its exact native parameter. Only
            # inverse-projected or propagated values need a tolerance scan.
            point=get(curve_positions,parameter,nothing)
            point===nothing || return point
            t0,t1=_model_curve_param_bounds(m,curve,caller)
            tolerance=1e-9*max(1.0,abs(t1-t0))
            best=nothing;distance=Inf
            for (stored,point) in curve_positions
                delta=abs(stored-parameter)
                delta<=tolerance && delta<distance &&
                    (best=point;distance=delta)
            end
            best!==nothing && return best
        end
    end
    return _periodic_curve_point(m,curve,parameter,caller)
end

function _surface_curve_parameters(m::GeoModel,forced,curve::Int,signed::Int,
                                   caller::AbstractString)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    # A `Degenerated` curve meshes to a single edge: it contributes only its
    # first endpoint, regardless of any stored parameter source (transfinite,
    # periodic, or size-at-params).
    curve in m.meshing.degenerated && return signed>0 ? (t0,) : (t1,)
    parameters=get(forced,curve,nothing)
    parameters===nothing && return signed>0 ? (t0,) : (t1,)
    # Parameters a few ulps from an endpoint come from inverse-projection or
    # arclength-normalization drift — evaluating them would place a distinct
    # node within curve-match tolerance of the corner, duplicating it and
    # cracking the boundary shared with the adjacent surface. Snap them so
    # the endpoint routes through the model-point vertex instead. `forced`
    # lists live in the curve's native parameter frame, so the endpoint tests
    # compare against the native bounds.
    tolerance=128eps(Float64)*max(1.0,abs(t1-t0))
    function emit(u)
        u-t0<=tolerance && return t0
        t1-u<=tolerance && return t1
        return u
    end
    # A closed edge (same vertex at both ends) has no neighbor edge to emit a
    # dropped endpoint inside its own wire, but on periodic surfaces the two
    # endpoint parameters carry DIFFERENT pcurve representatives (u=0 vs
    # u=2π). Keep the drop-end convention against the stored list and supply
    # the traversal-entry representative explicitly: fwd enters at t0, rev at
    # t1. Stored lists that already carry t1 reuse it as the entry.
    if m.curves[curve][1]==m.curves[curve][2]
        signed>0 && return [emit(u) for u in parameters]
        rev_list=!isempty(parameters) && t1-parameters[end]<=tolerance ?
            @view(parameters[2:end]) : vcat(@view(parameters[2:end]),t1)
        return [emit(u) for u in Iterators.reverse(rev_list)]
    end
    return signed>0 ? [emit(u) for u in @view(parameters[1:end-1])] :
                      [emit(u) for u in Iterators.reverse(@view(parameters[2:end]))]
end

function _surface_pslg(m::GeoModel,t::Int,forced,caller::AbstractString;
                       param_sizes::Dict{Tuple{Int,Float64},Float64}=
                           Dict{Tuple{Int,Float64},Float64}(),
                       plane=_model_surface_plane(m,t,caller;
                                                  allow_ruled=true),
                       _periodic_positions=nothing)
    xs=Float64[];ys=Float64[];mesh_sizes=Float64[]
    segs=Tuple{Int,Int}[]
    index=Dict{Int,Int}()
    # (u,v) -> canonical 3-D coordinate for every entity-derived vertex —
    # upstream's `GEdge::mesh_vertices` carry their evaluated coordinates
    # verbatim, so two faces sharing a curve emit bitwise-identical nodes.
    canonical=Dict{Tuple{Float64,Float64},NTuple{3,Float64}}()
    for loop_id in m.surfaces[t]
        _verify_loop_closed(m,loop_id,caller,"Surface[$t]")
        loop_idx=Int[]
        for signed in m.loops[loop_id]
            curve=abs(signed)
            a,b=m.curves[curve]
            t0,t1=_model_curve_param_bounds(m,curve,caller)
            for parameter in _surface_curve_parameters(m,forced,curve,signed,
                                                       caller)
                vertex=if parameter==t0
                    _add_surface_point!(xs,ys,mesh_sizes,index,canonical,
                                        m,a,caller,plane)
                elseif parameter==t1
                    _add_surface_point!(xs,ys,mesh_sizes,index,canonical,
                                        m,b,caller,plane)
                else
                    point=_periodic_forced_curve_point(
                        m,curve,parameter,_periodic_positions,caller)
                    scale=max(1.0,hypot(point...))
                    abs(_plane_offset(plane,point))<=1e-12*scale ||
                        throw(ArgumentError(
                            "$caller: Curve[$curve] subdivision is not " *
                            "coplanar with Surface[$t]"))
                    _add_surface_curve_point!(
                        xs,ys,mesh_sizes,index,canonical,m,point,
                        get(param_sizes,(curve,parameter),
                            _surface_curve_mesh_size(
                                m,curve,parameter,caller)),
                        curve,caller,plane)
                end
                push!(loop_idx,vertex)
            end
        end
        nloop=length(loop_idx)
        nloop>=3 || throw(ArgumentError(
            "$caller: Loop[$loop_id] needs at least three points"))
        for k in 1:nloop
            i,j=loop_idx[k],loop_idx[mod1(k+1,nloop)]
            # Two forced parameters can evaluate to bitwise-identical
            # coordinates — a periodic slave's stale subdivision resolves to
            # its paired master node in `_periodic_curve_point` regardless of
            # the stored parameter's drift. The segment between coincident
            # endpoints carries no boundary constraint (`dedup_points` welds
            # the nodes regardless), so emit nothing rather than feeding
            # `constrained_delaunay` a zero-length record.
            i==j || (xs[i]==xs[j] && ys[i]==ys[j]) || push!(segs,(i,j))
        end
    end
    embedded=get(m.embeds,(2,t),NTuple{2,Int}[])
    internal=Tuple{Int,Int}[]
    for (edim,etag) in embedded
        if edim==0
            _add_surface_point!(xs,ys,mesh_sizes,index,canonical,m,etag,
                                caller,plane)
        elseif edim!=1
            throw(ArgumentError(
                "$caller: unsupported embedding dimension $edim"))
        end
    end
    for (edim,etag) in embedded
        edim==1 || continue
        haskey(m.curves,etag) || throw(ArgumentError(
            "$caller: unknown embedded Curve[$etag]"))
        a,b=m.curves[etag]
        t0,t1=_model_curve_param_bounds(m,etag,caller)
        parameters=etag in m.meshing.degenerated ? nothing :
                   get(forced,etag,nothing)
        curve_nodes=Int[]
        if parameters===nothing
            push!(curve_nodes,_add_surface_point!(
                xs,ys,mesh_sizes,index,canonical,m,a,caller,plane))
            push!(curve_nodes,_add_surface_point!(
                xs,ys,mesh_sizes,index,canonical,m,b,caller,plane))
        else
            for parameter in parameters
                vertex=if parameter==t0
                    _add_surface_point!(xs,ys,mesh_sizes,index,canonical,m,a,
                                        caller,plane)
                elseif parameter==t1
                    _add_surface_point!(xs,ys,mesh_sizes,index,canonical,m,b,
                                        caller,plane)
                else
                    point=_periodic_forced_curve_point(
                        m,etag,parameter,_periodic_positions,caller)
                    scale=max(1.0,hypot(point...))
                    abs(_plane_offset(plane,point))<=1e-12*scale ||
                        throw(ArgumentError(
                            "$caller: embedded Curve[$etag] subdivision is " *
                            "not coplanar with Surface[$t]"))
                    _add_surface_curve_point!(
                        xs,ys,mesh_sizes,index,canonical,m,point,
                        get(param_sizes,(etag,parameter),
                            _surface_curve_mesh_size(
                                m,etag,parameter,caller)),
                        etag,caller,plane)
                end
                push!(curve_nodes,vertex)
            end
        end
        length(curve_nodes)>=2 || throw(ArgumentError(
            "$caller: embedded Curve[$etag] needs two distinct endpoints"))
        for segment_index in 1:(length(curve_nodes)-1)
            first_node=curve_nodes[segment_index]
            second_node=curve_nodes[segment_index+1]
            (first_node==second_node ||
             (xs[first_node]==xs[second_node] &&
              ys[first_node]==ys[second_node])) && throw(ArgumentError(
                "$caller: embedded Curve[$etag] has coincident subdivision nodes"))
            push!(internal,(first_node,second_node))
        end
    end
    return xs,ys,mesh_sizes,segs,embedded,internal,index,canonical
end

# Per-vertex target sizes for a surface's initial triangulation, mirroring
# `buildMeshGenerationDataStructures` (meshGFaceOptimize.cpp): every vertex
# takes the shortest incident triangulation edge (`setLcs`), each boundary
# segment then floors its endpoints at half the segment length (upstream's
# "small edges do not pollute" rule over `gf->edges()`), and embedded point
# vertices cap at their prescribed Point size. `markers` carries the PSLG
# marker values (prescribed lc or 0); `floor_segs` is the boundary-segment
# list the floor applies to. Vertices with no incident edge fall back to the
# surface bounding scale. Returns one size per triangulation vertex.
# Sizes live on triangulation vertices; `constrained_delaunay` merges
# coincident PSLG points, so PSLG indices map to vertex ids by coordinate.
function _pslg_vertex_map(T,xs::Vector{Float64},ys::Vector{Float64})
    vid_of=Dict{NTuple{2,Float64},Int32}()
    sizehint!(vid_of,T.nreal)
    @inbounds for vid in 1:T.nreal
        vid_of[_surface_size_key(T.x[vid],T.y[vid])]=Int32(vid)
    end
    return vid_of
end

function _surface_vertex_sizes(T,xs::Vector{Float64},ys::Vector{Float64},
                               floor_segs,markers::Vector{Float64},
                               embedded_vertices;interior=nothing)
    interior===nothing || (interior isa AbstractVector{Bool} &&
        length(interior)==length(T.alive)) || throw(ArgumentError(
        "surface vertex sizes: interior flags must align with triangle storage"))
    vid_of=_pslg_vertex_map(T,xs,ys)
    vid(i::Int)=vid_of[_surface_size_key(xs[i],ys[i])]
    n=T.nreal
    sizes=fill(Inf,n)
    @inbounds for t in eachindex(T.alive)
        (T.alive[t] && !_is_ghost_tri(T,t)) || continue
        interior===nothing || interior[t] || continue
        for (i,j) in ((1,2),(2,3),(3,1))
            a=_vert(T,t,i); b=_vert(T,t,j)
            (_is_ghost_v(a) || _is_ghost_v(b)) && continue
            len=hypot(T.x[b]-T.x[a],T.y[b]-T.y[a])
            len>0 || continue
            len<sizes[a] && (sizes[a]=len)
            len<sizes[b] && (sizes[b]=len)
        end
    end
    @inbounds for (a,b) in floor_segs
        va=vid(a);vb=vid(b)
        half=0.5*hypot(xs[b]-xs[a],ys[b]-ys[a])
        sizes[va]<half && (sizes[va]=half)
        sizes[vb]<half && (sizes[vb]=half)
    end
    @inbounds for vertex in embedded_vertices
        v=vid(vertex)
        prescribed=markers[vertex]
        (isfinite(prescribed) && prescribed>0 && prescribed<sizes[v]) &&
            (sizes[v]=prescribed)
    end
    if any(isinf,sizes)
        scale=hypot(maximum(xs)-minimum(xs),maximum(ys)-minimum(ys))
        fallback=(isfinite(scale) && scale>0) ? scale : 1.0
        @inbounds for vertex in eachindex(sizes)
            isinf(sizes[vertex]) && (sizes[vertex]=fallback)
        end
    end
    return sizes
end

# Vertex indices of the dim-0 entities embedded in a surface — the
# `embeddedVertices` set upstream sizes through the background field.
function _surface_embedded_vertex_ids(embedded,index::Dict{Int,Int})
    ids=Int[]
    for (edim,etag) in embedded
        edim==0 || continue
        haskey(index,etag) && push!(ids,index[etag])
    end
    return ids
end

function _surface_boundary_topology(mesh::Mesh,caller::AbstractString)
    edge_counts=Dict{Tuple{Int32,Int32},Int}()
    @inbounds for cell in axes(mesh.tris,2),slots in ((1,2),(2,3),(3,1))
        a=mesh.tris[slots[1],cell];b=mesh.tris[slots[2],cell]
        key=a<b ? (a,b) : (b,a)
        edge_counts[key]=get(edge_counts,key,0)+1
    end
    return _surface_boundary_from_counts(edge_counts,nnodes(mesh),caller)
end

# Degree-1 edge/node recovery shared by the simplex and mixed surface
# containers — recombination leaves the boundary edge set invariant (paired
# diagonals are interior), so the same count audit applies.
function _surface_boundary_from_counts(edge_counts,nn::Int,
                                       caller::AbstractString)
    boundary=falses(nn)
    edges=Set{Tuple{Int32,Int32}}()
    for ((a,b),count) in edge_counts
        count<=2 || throw(ArgumentError(
            "$caller: mesh edge ($a,$b) has $count incident surface cells"))
        count==1 || continue
        push!(edges,(a,b))
        boundary[a]=true;boundary[b]=true
    end
    return boundary,edges
end

# Edge slots of a linear dim-2 MSH element: triangle perimeter, quadrangle
# perimeter. Returns `nothing` for non-polygon or unsupported widths.
@inline _surface_cell_edge_slots(width::Int) =
    width==3 ? ((1,2),(2,3),(3,1)) :
    width==4 ? ((1,2),(2,3),(3,4),(4,1)) : nothing

# Oriented dim-2 cell edges of a mixed surface mesh — the quadrangle
# perimeter replaces the two shared diagonals an unrecombined simplex mesh
# carried. Line blocks are skipped.
function _surface_boundary_topology(mesh::MixedMesh,caller::AbstractString)
    edge_counts=Dict{Tuple{Int32,Int32},Int}()
    for block in mesh.blocks
        block isa ElementBlock || continue
        msh_dimension(block.msh)==2 || continue
        slots=_surface_cell_edge_slots(msh_num_nodes(block.msh))
        slots===nothing && continue
        @inbounds for cell in axes(block.nodes,2),slots in slots
            a=block.nodes[slots[1],cell];b=block.nodes[slots[2],cell]
            key=a<b ? (a,b) : (b,a)
            edge_counts[key]=get(edge_counts,key,0)+1
        end
    end
    return _surface_boundary_from_counts(edge_counts,nnodes(mesh),caller)
end

function _curve_parameter_nodes(m::GeoModel,mesh,curve::Int,eligible_nodes,
                                eligible_edges,atol::Float64,
                                caller::AbstractString)
    _curve_type(m,curve)===:line ||
        return _curve_parameter_nodes_curved(
            m,mesh,curve,eligible_nodes,eligible_edges,atol,caller)
    a,b=m.curves[curve];p=m.points[a];q=m.points[b]
    vx=q[1]-p[1];vy=q[2]-p[2];vz=q[3]-p[3]
    length2=muladd(vx,vx,muladd(vy,vy,vz*vz))
    (isfinite(length2) && length2>0) || throw(ArgumentError(
        "$caller: Curve[$curve] has an unusable planar length"))
    length1=sqrt(length2)
    # Membership and endpoint snapping use differences from the first
    # endpoint. A common coordinate offset is not geometric uncertainty:
    # scaling tolerance by it would admit neighboring edges of an otherwise
    # exactly representable translated patch.
    scale=length1
    geometric_tolerance=max(atol,128eps(Float64)*scale)
    cross_bound=(geometric_tolerance*length1)^2
    fraction_tolerance=max(128eps(Float64),geometric_tolerance/length1)
    # Entries carry the native parameter frame — `m.curve_params` values and
    # `_periodic_curve_point` consume it. A `Line` entity's chord fraction
    # coincides with its native parameter, but an OCC `gp_Lin` keeps its own
    # `t0..t1` range, so the fraction is scaled onto the stored bounds.
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    span=t1-t0
    (isfinite(span) && span>0) || throw(ArgumentError(
        "$caller: Curve[$curve] has an unusable parameter range"))
    admittance_tolerance=fraction_tolerance*span
    parameter_tolerance=fraction_tolerance<0.5 ? admittance_tolerance : 0.0
    # An evaluated sample rounds at its coordinate magnitude: on an oblique
    # line near x = 1e5 the emitted nodes sit ~5.6e-12 off the exact chord,
    # outside the length-relative band. Within a magnitude-relative band a
    # node is admitted only as one of the curve's own stored samples, bitwise,
    # with that sample's native parameter — the identity the curved
    # classifier uses — so no neighboring vertex of a translated patch joins.
    magnitude=max(1.0,hypot(p[1],p[2],p[3]),hypot(q[1],q[2],q[3]))
    sample_bound=(max(geometric_tolerance,128eps(Float64)*magnitude)*length1)^2
    stored=get(m.curve_params,curve,nothing)
    samples=nothing
    entries=Tuple{Float64,Int}[]
    @inbounds for node in 1:nnodes(mesh)
        eligible_nodes[node] || continue
        wx=mesh.coords[1,node]-p[1];wy=mesh.coords[2,node]-p[2]
        wz=mesh.coords[3,node]-p[3]
        cx=vy*wz-vz*wy;cy=vz*wx-vx*wz;cz=vx*wy-vy*wx
        cross2=muladd(cx,cx,muladd(cy,cy,cz*cz))
        if cross2<=cross_bound
            fraction=muladd(wx,vx,muladd(wy,vy,wz*vz))/length2
            if -geometric_tolerance/length1<=fraction<=
                    1+geometric_tolerance/length1
                fraction=clamp(fraction,0.0,1.0)
                # Keep represented interior fractions until the complete
                # chain can bound snapping below its actual neighboring
                # sample separation.
                parameter=fraction==0.0 ? t0 : fraction==1.0 ? t1 :
                          t0+fraction*span
                push!(entries,(parameter,node))
                continue
            end
        end
        (stored!==nothing && cross2<=sample_bound) || continue
        if samples===nothing
            samples=Dict{NTuple{3,Float64},Float64}()
            for u in stored
                get!(samples,_model_curve_part_point(m,curve,u,caller),u)
            end
        end
        hit=get(samples,(mesh.coords[1,node],mesh.coords[2,node],
                         mesh.coords[3,node]),nothing)
        hit===nothing || push!(entries,(hit,node))
    end
    sort!(entries;by=first)
    length(entries)>=2 || throw(ErrorException(
        "$caller: Curve[$curve] is not represented by a two-node mesh-edge chain"))
    for i in 1:(length(entries)-1)
        gap=entries[i+1][1]-entries[i][1]
        gap>0.0 && (parameter_tolerance=min(parameter_tolerance,gap/4))
    end
    for i in eachindex(entries)
        parameter,node=entries[i]
        parameter-t0<=parameter_tolerance && (parameter=t0)
        t1-parameter<=parameter_tolerance && (parameter=t1)
        entries[i]=(parameter,node)
    end
    first(entries)[1]-t0<=admittance_tolerance &&
        t1-last(entries)[1]<=admittance_tolerance || throw(ErrorException(
            "$caller: Curve[$curve] mesh chain does not reach both endpoints"))
    for index in 1:(length(entries)-1)
        first_node=Int32(entries[index][2])
        second_node=Int32(entries[index+1][2])
        first_node!=second_node || throw(ErrorException(
            "$caller: Curve[$curve] repeats a mesh node"))
        key=first_node<second_node ? (first_node,second_node) :
                                     (second_node,first_node)
        key in eligible_edges || throw(ErrorException(
            "$caller: Curve[$curve] nodes do not form a mesh-edge chain"))
    end
    return entries,parameter_tolerance
end

# Non-`Line` variant: the emitting paths evaluate the same deterministic
# evaluator at the stored parameters, so every curved-edge boundary node
# bitwise-matches an entry of the stored discretization — coordinate lookup
# recovers each node's parameter exactly, with the endpoint model points
# mapped to the parameter bounds. Nodes that fail the bitwise lookup fall
# back to `model_closest_point` projection at the projector's own tolerance;
# the sorted-chain audit is identical to the line path.
#
# An extruded entity is the exception: upstream `copyMesh`/`extrudeMesh`
# positions each copied node at `ep->Extrude` of the *source's* stored
# vertex and carries that node's parameter verbatim — the copy's own record
# is never consulted. A boundary-layer chapeau is the extreme case: its
# `DuplicateCurve` keeps the generatrix geometry while its emitted top row
# follows the smoothed normal field legitimately off the source arc.
# Classifying the chain against the emitted part (`_model_curve_part_point`,
# which itself reduces to the native evaluation for non-extruded curves)
# binds the node to its carried parameter — the certificate still rejects
# any node the emitting path could not have produced.
function _curve_parameter_nodes_curved(m::GeoModel,mesh,curve::Int,
                                       eligible_nodes,eligible_edges,
                                       atol::Float64,
                                       caller::AbstractString)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    span=t1-t0
    (isfinite(span) && span>0) || throw(ArgumentError(
        "$caller: Curve[$curve] has an unusable parameter range"))
    a,b=m.curves[curve];p=m.points[a];q=m.points[b]
    index=Dict{NTuple{3,Float64},Float64}()
    # Exact stored samples name their native parameters irrespective of a
    # common translation. Fallback projection tolerances use this curve's
    # local extent, rather than its distance from the coordinate origin.
    scale=hypot(q[1]-p[1],q[2]-p[2],q[3]-p[3])
    stored=get(m.curve_params,curve,nothing)
    evaluate=haskey(m.meshing.extrude_sources,(1,curve)) ?
        u->_model_curve_part_point(m,curve,u,caller) :
        u->_model_curve_point(m,curve,u,caller)
    if stored!==nothing
        for u in stored
            point=evaluate(u)
            all(isfinite,point) || throw(ArgumentError(
                "$caller: Curve[$curve] evaluation is not " *
                "Float64-representable"))
            scale=max(scale,hypot(point[1]-p[1],point[2]-p[2],point[3]-p[3]))
            haskey(index,point) || (index[point]=u)
        end
    end
    if a==b && scale==0.0
        # A closed curve's endpoints carry no extent. Without a useful
        # stored discretization, measure interior evaluations relative to
        # its seam so projection residuals retain a local length scale.
        for fraction in (0.25,0.5,0.75)
            point=_model_curve_point(m,curve,t0+fraction*span,caller)
            all(isfinite,point) || throw(ArgumentError(
                "$caller: Curve[$curve] evaluation is not " *
                "Float64-representable"))
            scale=max(scale,hypot(point[1]-p[1],point[2]-p[2],point[3]-p[3]))
        end
    end
    (isfinite(scale) && scale>0.0) || throw(ArgumentError(
        "$caller: Curve[$curve] has an unusable local extent"))
    haskey(index,p) || (index[p]=t0)
    haskey(index,q) || (index[q]=t1)
    geometric_tolerance=max(atol,128eps(Float64)*scale)
    admittance_tolerance=max(128eps(Float64)*span,
                            (geometric_tolerance/scale)*span)
    parameter_tolerance=admittance_tolerance
    # A world-space admission tolerance has to be converted to the native
    # parameter frame. When its endpoint neighborhoods overlap, it cannot
    # identify either endpoint; preserve the actual native parameters.
    parameter_tolerance<span/2 || (parameter_tolerance=0.0)
    entries=Tuple{Float64,Int}[]
    unmatched_nodes=Int[]
    unmatched=Float64[]
    @inbounds for node in 1:nnodes(mesh)
        eligible_nodes[node] || continue
        key=(mesh.coords[1,node],mesh.coords[2,node],mesh.coords[3,node])
        hit=get(index,key,nothing)
        if hit!==nothing
            push!(entries,(hit,node))
        else
            push!(unmatched_nodes,node)
            push!(unmatched,key[1],key[2],key[3])
        end
    end
    # `GEdge::closestPoint` declines `BoundaryLayerCurve` upstream — the
    # mesh-only chapeau has no analytic projector. Its emitted row names
    # every admissible coordinate bitwise; an unmatched node — the shared
    # generatrix's own vertices included — is simply foreign to it.
    if !isempty(unmatched_nodes) && _curve_type(m,curve)!==:boundary_layer
        closest,parameters=model_closest_point(m,1,curve,unmatched)
        # `GEdge::closestPoint` converges to a ~1e-8·scale residual — the
        # admittance bound for a node the stored discretization cannot name.
        projection_tolerance=max(geometric_tolerance,1e-8*scale)
        @inbounds for i in eachindex(unmatched_nodes)
            j=3i-2
            dx=unmatched[j]-closest[j];dy=unmatched[j+1]-closest[j+1]
            dz=unmatched[j+2]-closest[j+2]
            muladd(dx,dx,muladd(dy,dy,dz*dz))<=
                projection_tolerance*projection_tolerance || continue
            parameter=parameters[i]
            push!(entries,(parameter,unmatched_nodes[i]))
        end
    end
    sort!(entries;by=first)
    length(entries)>=2 || throw(ErrorException(
        "$caller: Curve[$curve] is not represented by a two-node mesh-edge chain"))
    # Surface writeback consumes this same tolerance when matching stored
    # samples and snapping endpoints. Keep it below the separation of actual
    # native samples so a short, known interval cannot be collapsed there.
    for i in 1:(length(entries)-1)
        gap=entries[i+1][1]-entries[i][1]
        gap>0.0 && (parameter_tolerance=min(parameter_tolerance,gap/4))
    end
    for i in eachindex(entries)
        parameter,node=entries[i]
        parameter-t0<=parameter_tolerance && (parameter=t0)
        t1-parameter<=parameter_tolerance && (parameter=t1)
        entries[i]=(parameter,node)
    end
    if a==b
        # A closed curve's shared vertex classifies at `t0`; the loop closes
        # when the last chain node's edge reaches back to it.
        first(entries)[1]-t0<=admittance_tolerance || throw(ErrorException(
            "$caller: Curve[$curve] mesh chain does not reach its start vertex"))
    else
        first(entries)[1]-t0<=admittance_tolerance &&
            t1-last(entries)[1]<=admittance_tolerance || throw(ErrorException(
                "$caller: Curve[$curve] mesh chain does not reach both endpoints"))
    end
    for index in 1:(length(entries)-1)
        first_node=Int32(entries[index][2])
        second_node=Int32(entries[index+1][2])
        first_node!=second_node || throw(ErrorException(
            "$caller: Curve[$curve] repeats a mesh node"))
        key=first_node<second_node ? (first_node,second_node) :
                                     (second_node,first_node)
        key in eligible_edges || throw(ErrorException(
            "$caller: Curve[$curve] nodes do not form a mesh-edge chain"))
    end
    if a==b
        first_node=Int32(entries[end][2])
        second_node=Int32(entries[1][2])
        key=first_node<second_node ? (first_node,second_node) :
                                     (second_node,first_node)
        key in eligible_edges || throw(ErrorException(
            "$caller: Curve[$curve] nodes do not form a mesh-edge chain"))
    end
    return entries,parameter_tolerance
end

# `parameters` is ascending — every list merged here is a curve's native
# parameter sequence. Subtraction is monotone, so the candidate's two sorted
# neighbours are the nearest entries: if neither lies within `tolerance`, no
# entry does. A merge of n candidates is O(n log n) comparisons instead of a
# scan and a full sort per insertion.
function _insert_periodic_parameter!(parameters::Vector{Float64},value::Float64,
                                     tolerance::Float64,
                                     bounds::Tuple{Float64,Float64})
    candidate=clamp(value,bounds[1],bounds[2])
    slot=searchsortedfirst(parameters,candidate)
    slot>1 && abs(parameters[slot-1]-candidate)<=tolerance && return false
    slot<=length(parameters) && abs(parameters[slot]-candidate)<=tolerance &&
        return false
    insert!(parameters,slot,candidate)
    return true
end

# Parameters closer than this cannot produce distinct boundary nodes: a
# periodic slave's forced parameter resolves to the paired MASTER entry in
# `_periodic_curve_point` whenever it lands within `1e-9*max(1,|t1-t0|)` of a
# stored `curve_params` entry (native frame), so two candidates inside that
# resolution evaluate to bitwise-identical coordinates and the segment
# between them collapses to zero length. Propagated/extracted candidates are
# therefore merged at the same native-frame resolution.
function _periodic_parameter_merge_tolerance(m::GeoModel,curve::Int,
                                             tolerance::Float64,
                                             caller::AbstractString)
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    span=abs(t1-t0)
    return max(tolerance,1e-9*max(1.0,span))
end

function _surface_periodic_constraints(m::GeoModel,t::Int,
                                       caller::AbstractString;
                                       external_curves::Union{Nothing,
                                                              Set{Int}}=nothing,
                                       reject_one_sided::Bool=false)
    boundary_curves=Set{Int}()
    for loop in m.surfaces[t],signed in m.loops[loop]
        push!(boundary_curves,abs(signed))
    end
    _,embedded_curve_tags=_model_surface_embedding_tags(m,t,caller)
    surface_curves=union(boundary_curves,Set(embedded_curve_tags))
    constraints=ModelPeriodicConstraint[]
    for constraint in _model_all_periodic_constraints(m)
        constraint.dim==1 || continue
        slave=Int(constraint.slave_entity);master=Int(constraint.master_entity)
        slave_present=slave in surface_curves
        master_present=master in surface_curves
        if slave_present!=master_present
            foreign=slave_present ? master : slave
            # A relation whose far endpoint lives on another surface being
            # projected is skipped here — the multi-surface path emits it.
            (external_curves!==nothing && foreign in external_curves) &&
                continue
            # A Surface-induced relation (upstream `GEdge::setMeshMaster`
            # inside `GFace::setMeshMaster`) legitimately pairs this
            # surface's boundary curve with a master on a different side
            # surface — a proper rotation copies a slave face's edge onto a
            # master edge that does not bound this face. The owned lower
            # producer already enforces that copy through
            # `_periodic_curve_point`, so no local parameter sync applies.
            constraint.derived && continue
            # A declared relation across surfaces is the same copy (Gmsh
            # 4.15.2 meshes `Periodic Curve {7} = {-1}` between two
            # rectangles), so meshing skips it too; only the single-surface
            # classified projection, which serializes the relation, needs
            # both curves.
            reject_one_sided || continue
            throw(ArgumentError(
                "$caller: periodic Curve[$slave]/Curve[$master] relation " *
                "has only one entity on Surface[$t]"))
        end
        slave_present && push!(constraints,constraint)
    end
    return constraints
end

# A point entity that is not one of the curve's endpoints is a separate
# vertex — its node may still sit exactly on the curve (a spline's
# interpolation points project at ~0 residual) and be admitted as a bogus
# chain link that cannot form a mesh edge. Recovery therefore runs the
# unrestricted classification first — an embedded point wired into the
# curve's edge chain is a legitimate member — and only retries with foreign
# point entities masked out when that classification fails.
function _periodic_curve_eligible_nodes(m::GeoModel,mesh,curve::Int)
    a,b=m.curves[curve]
    start,stop=m.points[a],m.points[b]
    eligible=trues(nnodes(mesh))
    masked=false
    for (_,point) in m.points
        point==start && continue
        point==stop && continue
        masked=true
        for node in 1:nnodes(mesh)
            mesh.coords[1,node]==point[1] &&
                mesh.coords[2,node]==point[2] &&
                mesh.coords[3,node]==point[3] &&
                (eligible[node]=false)
        end
    end
    return eligible,masked
end

# Every coordinate a curve owns outright — its model endpoints plus the
# evaluated nodes of its stored discretization — mapped to the owning curve
# set. At a boundary pinch two curves place distinct vertices within the
# chain audit's projection tolerance of each other; a foreign-owned vertex
# is not a Steiner candidate for this curve's chain, so per-curve masks
# exclude it. Evaluations use `_model_curve_part_point` so the map names the
# emitted coordinates periodic slaves and extruded copies carry.
function _curve_owned_coordinates(m::GeoModel,curves,caller::AbstractString)
    owned=Dict{NTuple{3,Float64},Set{Int}}()
    for curve in curves
        haskey(m.curves,curve) || continue
        a,b=m.curves[curve]
        for endpoint in (a,b)
            haskey(m.points,endpoint) || continue
            push!(get!(()->Set{Int}(),owned,m.points[endpoint]),curve)
        end
        params=get(m.curve_params,curve,nothing)
        params===nothing && continue
        for u in params
            # `_model_curve_part_point` reduces to `_periodic_curve_point`
            # on plain curves; on an extruded copy it names the emitted
            # position (`copyMesh` binds the copy's nodes through the source
            # record) — a boundary-layer chapeau owns its displaced top row.
            point=_model_curve_part_point(m,curve,u,caller)
            all(isfinite,point) || continue
            push!(get!(()->Set{Int}(),owned,point),curve)
        end
    end
    return owned
end

# `base` node eligibility minus vertices a different curve owns outright.
# Nodes whose coordinates match one of this curve's own discretization
# points keep their eligibility — a genuinely shared pinch vertex is owned
# by both curves.
function _curve_chain_eligible(mesh,base,
                               owned::Dict{NTuple{3,Float64},Set{Int}},
                               curve::Int)
    isempty(owned) && return base
    mask=copy(base)
    @inbounds for node in 1:nnodes(mesh)
        mask[node] || continue
        key=(mesh.coords[1,node],mesh.coords[2,node],mesh.coords[3,node])
        owners=get(owned,key,nothing)
        owners===nothing || curve in owners || (mask[node]=false)
    end
    return mask
end

function _periodic_curve_parameter_nodes(m::GeoModel,mesh,curve::Int,
                                         mesh_edges,atol::Float64,
                                         caller::AbstractString;
                                         owned::Union{Nothing,
                                             Dict{NTuple{3,Float64},Set{Int}}}=
                                             nothing)
    first_pass=owned===nothing ? trues(nnodes(mesh)) :
        _curve_chain_eligible(mesh,trues(nnodes(mesh)),owned,curve)
    try
        return _curve_parameter_nodes(
            m,mesh,curve,first_pass,mesh_edges,atol,caller)
    catch err
        err isa InterruptException && rethrow()
        # Only the audit's own argument/error failures justify a masked
        # retry — an unrelated internal error must surface unchanged.
        (err isa ArgumentError || err isa ErrorException) || rethrow()
        eligible,masked=_periodic_curve_eligible_nodes(m,mesh,curve)
        masked || rethrow()
        owned===nothing ||
            (eligible=_curve_chain_eligible(mesh,eligible,owned,curve))
        return _curve_parameter_nodes(
            m,mesh,curve,eligible,mesh_edges,atol,caller)
    end
end

# `positions` accumulates the emitted-coordinate source for every synced
# parameter: seeded from each real mesh node, then carried across relations
# through their affines. Only exact-translation relations transport — a
# general affine's inverse need not round-trip bitwise, and evaluated
# positions already satisfy the pairing tolerance there. The next pass's
# forced-parameter emission reads it through `_periodic_forced_curve_point`.
function _synchronize_periodic_parameters!(forced,m::GeoModel,mesh,
                                           constraints,surface::Int,
                                           positions::Union{Nothing,
                                               Dict{Int,Dict{Float64,
                                                    NTuple{3,Float64}}}}=
                                               nothing)
    positions===nothing || empty!(positions)
    mesh_edges=_model_projection_triangle_edges(mesh)
    # Foreign-curve-owned vertices are not admissible sync candidates — a
    # periodic boundary pinching against an unconstrained curve would
    # otherwise smear the other's owned vertex into this curve's chain.
    # `owned` spans the whole surface boundary: relation curves can decoy
    # against unconstrained members too.
    owned=_curve_owned_coordinates(
        m,Iterators.flatten(
            ((abs(signed) for loop in m.surfaces[surface] for
              signed in m.loops[loop]),
             (etag for (edim,etag) in get(m.embeds,(2,surface),
                                        NTuple{2,Int}[]) if edim==1))),
        "mesh_model_surface")
    raw_parameters=Dict{Int,Vector{Float64}}()
    raw_nodes=Dict{Int,Dict{Float64,Int}}()
    curve_tolerances=Dict{Int,Float64}()
    relations=Tuple{ModelPeriodicConstraint,Float64}[]
    for constraint in constraints
        slave=Int(constraint.slave_entity);master=Int(constraint.master_entity)
        master_entries,master_tolerance=_periodic_curve_parameter_nodes(
            m,mesh,master,mesh_edges,constraint.atol,"mesh_model_surface";
            owned=owned)
        slave_entries,slave_tolerance=_periodic_curve_parameter_nodes(
            m,mesh,slave,mesh_edges,constraint.atol,"mesh_model_surface";
            owned=owned)
        tolerance=max(master_tolerance,slave_tolerance)
        for (curve,entries) in ((master,master_entries),(slave,slave_entries))
            values=get!(()->Float64[],raw_parameters,curve)
            nodes=positions===nothing ? nothing :
                get!(()->Dict{Float64,Int}(),raw_nodes,curve)
            for (parameter,node) in entries
                push!(values,parameter)
                nodes===nothing || haskey(nodes,parameter) ||
                    (nodes[parameter]=node)
            end
            curve_tolerances[curve]=min(
                get(curve_tolerances,curve,Inf),tolerance)
        end
        push!(relations,(constraint,tolerance))
    end

    adjacency=Dict{Int,Vector{Int}}()
    for (constraint,_) in relations
        slave=Int(constraint.slave_entity)
        master=Int(constraint.master_entity)
        push!(get!(()->Int[],adjacency,slave),master)
        push!(get!(()->Int[],adjacency,master),slave)
    end
    component_tolerances=Dict{Int,Float64}()
    visited=Set{Int}()
    for start in sort!(collect(keys(adjacency)))
        start in visited && continue
        component=Int[]
        stack=Int[start]
        tolerance=Inf
        while !isempty(stack)
            curve=pop!(stack)
            curve in visited && continue
            push!(visited,curve)
            push!(component,curve)
            tolerance=min(tolerance,curve_tolerances[curve])
            append!(stack,adjacency[curve])
        end
        for curve in component
            component_tolerances[curve]=tolerance
        end
    end

    parameters=Dict{Int,Vector{Float64}}()
    for curve in sort!(collect(keys(raw_parameters)))
        values=Float64[]
        tolerance=component_tolerances[curve]
        bounds=_model_curve_param_bounds(m,curve,"mesh_model_surface")
        curve_positions=positions===nothing ? nothing :
            get!(()->Dict{Float64,NTuple{3,Float64}}(),positions,curve)
        nodes=curve_positions===nothing ? nothing : raw_nodes[curve]
        for parameter in raw_parameters[curve]
            if _insert_periodic_parameter!(values,parameter,tolerance,bounds) &&
                    curve_positions!==nothing
                node=get(nodes,parameter,0)
                node==0 || (curve_positions[
                    clamp(parameter,bounds[1],bounds[2])]=
                    (mesh.coords[1,node],mesh.coords[2,node],
                     mesh.coords[3,node]))
            end
        end
        parameters[curve]=values
    end

    # Only exact-translation relations transport positions bitwise —
    # componentwise ± round-trips in Float64 where a general affine inverse
    # need not. Cyclic relations are excluded: transports around a cycle are
    # path-dependent (0.8−0.3−0.3 ≠ 0.8−0.6 bitwise), and the routed
    # slave-evaluation in `_periodic_curve_point` is the consistent
    # convention there.
    translations=positions===nothing ? nothing : map(relations) do (c,_)
        c.affine===nothing && return nothing
        isempty(_model_periodic_cycle_seeds(m,(Int(c.slave_entity),))) ||
            return nothing
        coefficients,translation=_periodic_affine_3x4(c.affine)
        coefficients==(1.0,0.0,0.0, 0.0,1.0,0.0, 0.0,0.0,1.0) ?
            translation : nothing
    end
    converged=false
    for _ in 1:(length(relations)+1)
        propagated=false
        for (relation_index,(constraint,_)) in enumerate(relations)
            slave=Int(constraint.slave_entity)
            master=Int(constraint.master_entity)
            slave_bounds=_model_curve_param_bounds(
                m,slave,"mesh_model_surface")
            master_bounds=_model_curve_param_bounds(
                m,master,"mesh_model_surface")
            slave_tolerance=_periodic_parameter_merge_tolerance(
                m,slave,component_tolerances[slave],"mesh_model_surface")
            master_tolerance=_periodic_parameter_merge_tolerance(
                m,master,component_tolerances[master],"mesh_model_surface")
            master_values=copy(parameters[master])
            slave_values=copy(parameters[slave])
            # The cross-map is `_model_curve_periodic_params`'s upstream
            # `newu = u_max − u + to_u_min` shift, expressed per direction —
            # for `[0,1]` line ranges it is the `1 − u` mirror verbatim.
            translation=translations===nothing ? nothing :
                translations[relation_index]
            slave_positions=translation===nothing ? nothing :
                get!(()->Dict{Float64,NTuple{3,Float64}}(),positions,slave)
            master_positions=translation===nothing ? nothing :
                get!(()->Dict{Float64,NTuple{3,Float64}}(),positions,master)
            for parameter in master_values
                mapped=constraint.reversed ?
                    master_bounds[2]-parameter+slave_bounds[1] :
                    parameter-master_bounds[1]+slave_bounds[1]
                if _insert_periodic_parameter!(
                        parameters[slave],mapped,slave_tolerance,slave_bounds)
                    propagated=true
                    if slave_positions!==nothing
                        source=get(positions[master],parameter,nothing)
                        source===nothing || (slave_positions[
                            clamp(mapped,slave_bounds[1],slave_bounds[2])]=
                            (source[1]+translation[1],
                             source[2]+translation[2],
                             source[3]+translation[3]))
                    end
                end
            end
            for parameter in slave_values
                mapped=constraint.reversed ?
                    slave_bounds[2]-parameter+master_bounds[1] :
                    parameter-slave_bounds[1]+master_bounds[1]
                if _insert_periodic_parameter!(
                        parameters[master],mapped,
                        master_tolerance,master_bounds)
                    propagated=true
                    if master_positions!==nothing
                        source=get(positions[slave],parameter,nothing)
                        source===nothing || (master_positions[
                            clamp(mapped,master_bounds[1],master_bounds[2])]=
                            (source[1]-translation[1],
                             source[2]-translation[2],
                             source[3]-translation[3]))
                    end
                end
            end
        end
        if !propagated
            converged=true
            break
        end
    end
    converged || throw(ErrorException(
        "mesh_model_surface: periodic parameter graph did not converge"))

    changed=false
    for curve in sort!(collect(keys(parameters)))
        bounds=_model_curve_param_bounds(m,curve,"mesh_model_surface")
        curve_forced=get!(()->Float64[bounds...],forced,curve)
        tolerance=_periodic_parameter_merge_tolerance(
            m,curve,component_tolerances[curve],"mesh_model_surface")
        for parameter in parameters[curve]
            changed|=_insert_periodic_parameter!(
                curve_forced,parameter,tolerance,bounds)
        end
    end
    return changed
end

# A deferred slave copy reparametrizes on the slave geometry: `parFromPoint`
# converges a ~`1e-8·lc` coordinate residual of `affine(master)`, which maps
# back through a chord-`c`, span-`Δu` curve as a `1e-8·lc·Δu/c` parameter
# drift — the window `_model_periodic_curve_nodes` adds to its positional
# pairing on each side of a relation. A degenerate (zero-chord) curve keeps
# the raw residual as a floor.
function _periodic_pair_parameter_window(m::GeoModel,curve::Int,
                                         bounds::NTuple{2,Float64})
    endpoints=get(m.curves,curve,nothing)
    endpoints===nothing && return 0.0
    chord=_model_point_distance(m.points[endpoints[1]],
                                m.points[endpoints[2]])
    span=abs(bounds[2]-bounds[1])
    return chord>0 ? 1e-8*_model_lc(m)*max(1.0,span)/chord :
        1e-8*_model_lc(m)*max(1.0,span)
end

# The coordinate-space counterpart: native periodic copies reparametrize on
# the slave geometry instead of publishing `affine(master)` bitwise, so a
# positional certificate must accept the projection's `1e-8·lc` residual —
# never less than the declaring relation's own `atol`.
function _periodic_coordinate_tolerance(m::GeoModel,atol::Float64)
    return max(atol,1e-8*_model_lc(m))
end

function _model_periodic_curve_nodes(m::GeoModel,mesh,
                                     constraint::ModelPeriodicConstraint)
    mesh_edges=_model_projection_triangle_edges(mesh)
    slave=Int(constraint.slave_entity);master=Int(constraint.master_entity)
    owned=_curve_owned_coordinates(m,(slave,master),"model_periodic_nodes")
    master_entries,master_tolerance=_periodic_curve_parameter_nodes(
        m,mesh,master,mesh_edges,constraint.atol,"model_periodic_nodes";
        owned=owned)
    slave_entries,slave_tolerance=_periodic_curve_parameter_nodes(
        m,mesh,slave,mesh_edges,constraint.atol,"model_periodic_nodes";
        owned=owned)
    # A closed Curve lists its seam vertex once, first. Reversal maps the
    # seam onto the seam (its vertex is its own counterpart) and walks the
    # remaining nodes backwards; reversing the whole list would pair the
    # master seam with the slave's last interior node.
    closed=haskey(m.curves,slave) && first(m.curves[slave])==last(m.curves[slave])
    ordered_slave=!constraint.reversed ? slave_entries :
        closed && !isempty(slave_entries) ?
            vcat(slave_entries[1:1],reverse(slave_entries[2:end])) :
            reverse(slave_entries)
    length(master_entries)==length(ordered_slave) || throw(ErrorException(
        "model_periodic_nodes: Curve[$slave] and Curve[$master] node counts differ"))
    slave_bounds=_model_curve_param_bounds(m,slave,"model_periodic_nodes")
    master_bounds=_model_curve_param_bounds(m,master,"model_periodic_nodes")
    # Positional pairing stays exact — the recovered parameters merely
    # certify each ordinal names the same vertex, so the window widens by
    # the reparametrization drift both curves can carry.
    tolerance=max(master_tolerance,slave_tolerance,
        _periodic_pair_parameter_window(m,slave,slave_bounds),
        _periodic_pair_parameter_window(m,master,master_bounds))
    master_nodes=Vector{Int32}(undef,length(master_entries))
    slave_nodes=similar(master_nodes)
    for index in eachindex(master_entries)
        master_parameter,master_node=master_entries[index]
        slave_parameter,slave_node=ordered_slave[index]
        # `_model_curve_periodic_params`'s `newu = u_max − u + to_u_min`
        # mirror, expressed in the master frame — `1 − u` only on `[0,1]`.
        mapped=constraint.reversed ?
            slave_bounds[2]-slave_parameter+master_bounds[1] :
            slave_parameter-slave_bounds[1]+master_bounds[1]
        # On a closed Curve the mirrored seam lands on the master's end
        # parameter, the same vertex as its start.
        closed && constraint.reversed && index==firstindex(master_entries) &&
            abs(mapped-master_bounds[2])<=tolerance && (mapped=master_bounds[1])
        abs(master_parameter-mapped)<=tolerance || throw(ErrorException(
            "model_periodic_nodes: Curve[$slave]/Curve[$master] parameters differ"))
        master_nodes[index]=Int32(master_node);slave_nodes[index]=Int32(slave_node)
    end
    return (master_entity=master,slave_nodes=slave_nodes,
            master_nodes=master_nodes,affine=constraint.affine)
end

function _model_periodic_nodes(m::GeoModel,mesh,
                               constraint::ModelPeriodicConstraint)
    constraint.dim==1 && return _model_periodic_curve_nodes(
        m,mesh,constraint)
    constraint.dim==2 && (mesh isa Mesh || throw(ArgumentError(
        "model_periodic_nodes: periodic Surface mapping requires a " *
        "tetrahedron volume mesh"))) &&
        return _model_periodic_surface_nodes(m,mesh,constraint)
    constraint.dim==3 && return (
        master_entity=Int(constraint.master_entity),
        slave_nodes=Int32[],master_nodes=Int32[],affine=constraint.affine)
    throw(ArgumentError(
        "model_periodic_nodes: unsupported periodic dimension $(constraint.dim)"))
end

function _model_mapping_matches(m::GeoModel,mesh,
                                constraint::ModelPeriodicConstraint,
                                mapping,caller::AbstractString;exact::Bool)
    # Orientation-only curve relations carry no affine: the node pairing is
    # parameter-based and was already verified while the mapping was built.
    constraint.affine===nothing && return true
    coefficients,translation=_periodic_affine_3x4(constraint.affine)
    tolerance=_periodic_coordinate_tolerance(m,constraint.atol)
    for (master_node,slave_node) in zip(mapping.master_nodes,
                                        mapping.slave_nodes)
        master=(mesh.coords[1,master_node],mesh.coords[2,master_node],
                mesh.coords[3,master_node])
        expected=_model_affine_point(
            coefficients,translation,master,caller,Int(master_node))
        slave=(mesh.coords[1,slave_node],mesh.coords[2,slave_node],
               mesh.coords[3,slave_node])
        if exact
            slave==expected || return false
        elseif _model_point_distance(slave,expected)>tolerance
            throw(ArgumentError(
                "$caller: slave node $slave_node is not affine(master node $master_node)"))
        end
    end
    return true
end

# Slave curve endpoint nodes keep the slave's own vertex coordinates —
# upstream's `GEdge::setMeshMaster` maps interior `mesh_vertices` through the
# relation transform but the slave `GVertex` keeps its position. An affine
# whose coefficients don't reproduce the endpoint bitwise (a `Rotate` with an
# inexact axis term, for instance) would otherwise rewrite a shared corner to
# `affine(master point)`, cracking the boundary the corner is welded on.
function _model_periodic_snap_mapping(m::GeoModel,mesh,
                                      constraint::ModelPeriodicConstraint)
    mapping=_model_periodic_nodes(m,mesh,constraint)
    constraint.dim==1 || return mapping
    a,b=m.curves[Int(constraint.slave_entity)]
    endpoint_coords=(m.points[a],m.points[b])
    keep=Int[]
    for index in eachindex(mapping.slave_nodes)
        coordinate=(mesh.coords[1,mapping.slave_nodes[index]],
                    mesh.coords[2,mapping.slave_nodes[index]],
                    mesh.coords[3,mapping.slave_nodes[index]])
        coordinate==endpoint_coords[1] && continue
        coordinate==endpoint_coords[2] && continue
        push!(keep,index)
    end
    return (master_entity=mapping.master_entity,
            slave_nodes=mapping.slave_nodes[keep],
            master_nodes=mapping.master_nodes[keep],
            affine=mapping.affine)
end

function _snap_surface_periodic(m::GeoModel,mesh,constraints,
                                caller::AbstractString)
    output=mesh
    ordered=_model_periodic_constraint_order(constraints,caller)
    for constraint in ordered
        mapping=_model_periodic_snap_mapping(m,output,constraint)
        # Orientation-only relations have no transform to snap with; the
        # synchronized parameters already pair the nodes on their own curves.
        constraint.affine===nothing && continue
        # Nodes on an edge shared by master and slave are their own images.
        moved=findall(i->mapping.master_nodes[i]!=mapping.slave_nodes[i],
                      eachindex(mapping.slave_nodes))
        isempty(moved) && continue
        output=periodic_identify_affine(
            output,constraint.affine,mapping.master_nodes[moved],mapping.slave_nodes[moved];
            atol=_periodic_coordinate_tolerance(m,constraint.atol))
    end
    for constraint in ordered
        mapping=_model_periodic_snap_mapping(m,output,constraint)
        _model_mapping_matches(
            m,output,constraint,mapping,caller;exact=true) || throw(ErrorException(
            "$caller: stored periodic constraints do not share an exact curve-node solution"))
    end
    return output
end

"""
    model_periodic_nodes(model, mesh, dim, slave_entity)

Return the master entity, compact slave/master node arrays, and affine transform
for one meshed curve or planar boundary-surface relation as a named tuple. Curve
relations require a synchronized boundary or embedded discretization produced by
[`mesh_model_surface`](@ref). Surface relations require a tetrahedron mesh of an
explicit planar-shell volume produced by [`mesh_model_volume`](@ref). Volume
relations return empty node arrays with the stored master and affine: as in
Gmsh 4.15.2, volume periodicity is mesh-inert and carries no node
correspondence. `dim=0` queries a periodic vertex relation derived from the
stored curve constraints — upstream's `GVertex` master set inside
`GEdge::setMeshMaster`. A corner shared by several curve directions takes the
master of the curve relation installed last on it, like upstream's last
`GEdge::setMeshMaster` call, the same dim-0 pair `model_to_mixed` serializes;
its node is the unique mesh row on the point.
"""
function model_periodic_nodes(m::GeoModel,mesh,dim,slave_entity)
    caller="model_periodic_nodes"
    d=_dimension(dim,caller);slave=_tag(slave_entity,caller,d)
    if d==0
        relation=_model_periodic_point_relation(m,slave,caller)
        relation===nothing && throw(ArgumentError(
            "$caller: no periodic relation for entity (0,$slave)"))
        diagnostic=validate(mesh)
        diagnostic.ok || throw(ArgumentError(
            "$caller: input mesh is invalid — "*join(diagnostic.messages,"; ")))
        constraint=ModelPeriodicConstraint(
            0,Int32(slave),Int32(relation.master),relation.affine,false,
            relation.atol)
        mapping=(master_entity=relation.master,
            slave_nodes=Int32[_model_periodic_point_node(
                m,mesh,slave,relation.atol,caller)],
            master_nodes=Int32[_model_periodic_point_node(
                m,mesh,relation.master,relation.atol,caller)],
            affine=relation.affine)
        _model_mapping_matches(m,mesh,constraint,mapping,caller;exact=false)
        return mapping
    end
    constraint=get(m.periodic,(d,slave),nothing)
    constraint===nothing && throw(ArgumentError(
        "$caller: no periodic relation for entity ($d,$slave)"))
    diagnostic=validate(mesh)
    diagnostic.ok || throw(ArgumentError(
        "$caller: input mesh is invalid — "*join(diagnostic.messages,"; ")))
    mapping=_model_periodic_nodes(m,mesh,constraint)
    _model_mapping_matches(m,mesh,constraint,mapping,caller;exact=false)
    return mapping
end

function _model_projection_physical_tags(m::GeoModel,dim::Int,entity::Int)
    tags=Int32[]
    for ((group_dim,physical),members) in m.physical
        # A model may carry literal physical group zero. MixedMesh reserves
        # zero for the absence of a group, so keep those memberships on m.
        group_dim==dim && physical!=0 && entity in members && push!(tags,Int32(physical))
    end
    sort!(tags)
    return tags
end

function _model_projection_physical_names(m::GeoModel)
    any(d->haskey(m.physical_names,(d,0)),0:3) || return m.physical_names
    return filter(pair->first(pair)[2]!=0,m.physical_names)
end

@inline _model_projection_legacy_tag(tags::Vector{Int32})=
    isempty(tags) ? Int32(0) : first(tags)

function _model_mesh_entity_metadata(m::GeoModel,dim::Int,tag::Int,bounds;
                                      physical_tags=Int32[],boundaries=Int32[],
                                      embedded_curves=Int32[])
    native_zero=tag==0 || (dim==1 && any(iszero,boundaries) &&
        _model_entity_known(m,0,0))
    if native_zero && _model_entity_known(m,dim,tag)
        return _native_mixed_entity(dim,tag,bounds;
            physical_tags,boundaries,embedded_curves)
    end
    return MixedEntity(dim,tag,bounds;physical_tags,boundaries,embedded_curves)
end

function _model_projection_bbox(mesh,nodes,caller::AbstractString)
    isempty(nodes) && throw(ErrorException(
        "$caller: internal entity projection has no nodes"))
    first_node=Int(first(nodes))
    xlo=xhi=mesh.coords[1,first_node]
    ylo=yhi=mesh.coords[2,first_node]
    zlo=zhi=mesh.coords[3,first_node]
    for raw_node in Iterators.drop(nodes,1)
        node=Int(raw_node)
        x=mesh.coords[1,node];y=mesh.coords[2,node];z=mesh.coords[3,node]
        xlo=min(xlo,x);xhi=max(xhi,x)
        ylo=min(ylo,y);yhi=max(yhi,y)
        zlo=min(zlo,z);zhi=max(zhi,z)
    end
    return (xlo,ylo,zlo,xhi,yhi,zhi)
end

function _model_projection_surface_curves(m::GeoModel,surface::Int)
    curves=Int[]
    for loop in m.surfaces[surface],signed_curve in m.loops[loop]
        push!(curves,abs(signed_curve))
    end
    return sort!(unique!(curves))
end

# Wire curves that appear with both orientations are the seam of a closed
# (periodic-direction) face — a full-turn revolve lateral lists its
# generatrix edge twice. Their cells close the emitted strip, so for the
# extrusion coverage check they are interior support, not emitted
# boundary. `signs[k]` stays nonzero only when every occurrence agreed.
function _model_emitted_boundary_curves(m::GeoModel,surface::Int)
    signs=Dict{Int,Int}()
    for loop in m.surfaces[surface],c in m.loops[loop]
        k=abs(c);s=sign(c)
        signs[k]=get(signs,k,0)==-s ? 0 : s
    end
    return sort!(Int[k for (k,v) in signs if v!=0])
end

function _model_projection_surface_boundaries(m::GeoModel,surface::Int)
    return Int32.(_model_surface_boundary_curves(
        m,surface,"model_to_mixed";orient_holes=true))
end

function _model_surface_embedding_tags(
    m::GeoModel,surface::Int,caller::AbstractString)
    point_tags=Int[];curve_tags=Int[]
    for (embedded_dim,embedded_tag) in
            get(m.embeds,(2,surface),NTuple{2,Int}[])
        if embedded_dim==0
            haskey(m.points,embedded_tag) || throw(ArgumentError(
                "$caller: unknown embedded Point[$embedded_tag]"))
            push!(point_tags,embedded_tag)
        elseif embedded_dim==1
            haskey(m.curves,embedded_tag) || throw(ArgumentError(
                "$caller: unknown embedded Curve[$embedded_tag]"))
            push!(curve_tags,embedded_tag)
        else
            throw(ArgumentError(
                "$caller: unsupported Surface[$surface] embedding dimension " *
                "$embedded_dim"))
        end
    end
    return sort!(unique!(point_tags)),sort!(unique!(curve_tags))
end

function _model_projection_point!(point_nodes,node_points,point::Int,node::Int,
                                  caller::AbstractString)
    compact=Int32(node)
    existing=get(point_nodes,point,Int32(0))
    (existing==0 || existing==compact) || throw(ArgumentError(
        "$caller: Point[$point] maps to multiple mesh nodes"))
    other=get(node_points,compact,0)
    (other==0 || other==point) || throw(ArgumentError(
        "$caller: Points[$other] and [$point] map to mesh node $node"))
    point_nodes[point]=compact
    node_points[compact]=point
    return nothing
end

function _model_projection_external_elements(blocks)
    output=Vector{Vector{UInt64}}(undef,length(blocks))
    next_tag=UInt64(1)
    for (block_index,block) in pairs(blocks)
        count=length(block.tags)
        tags=Vector{UInt64}(undef,count)
        for cell in 1:count
            tags[cell]=next_tag
            next_tag+=UInt64(1)
        end
        output[block_index]=tags
    end
    return output
end

function _model_projection_triangle_edges(mesh::Mesh)
    edges=Set{Tuple{Int32,Int32}}()
    @inbounds for cell in axes(mesh.tris,2),slots in ((1,2),(2,3),(3,1))
        first_node=mesh.tris[slots[1],cell]
        second_node=mesh.tris[slots[2],cell]
        push!(edges,first_node<second_node ? (first_node,second_node) :
                                             (second_node,first_node))
    end
    return edges
end

# Dim-2 cell edges of a recombined surface part — quadrangle perimeters count
# once each; the absorbed diagonal is gone. Periodic-chain classification
# audits the same degree-1 boundary on either container.
function _model_projection_triangle_edges(mesh::MixedMesh)
    edges=Set{Tuple{Int32,Int32}}()
    for block in mesh.blocks
        block isa ElementBlock || continue
        msh_dimension(block.msh)==2 || continue
        slots=_surface_cell_edge_slots(msh_num_nodes(block.msh))
        slots===nothing && continue
        @inbounds for cell in axes(block.nodes,2),(a,b) in slots
            first_node=block.nodes[a,cell]
            second_node=block.nodes[b,cell]
            push!(edges,first_node<second_node ?
                  (first_node,second_node) : (second_node,first_node))
        end
    end
    return edges
end

function _model_projection_embedded_curve_nodes(
    m::GeoModel,mesh,curve::Int,mesh_edges,
    atol::Float64,caller::AbstractString;
    owned::Union{Nothing,Dict{NTuple{3,Float64},Set{Int}}}=nothing)
    # Non-`Line` embedded curves classify through the same stored-parameter
    # chain audit boundary curves use — emitting paths evaluate the shared
    # native discretization, so the lookup recovers each node exactly.
    if _curve_type(m,curve)!==:line
        entries,_=_periodic_curve_parameter_nodes(
            m,mesh,curve,mesh_edges,atol,caller;owned=owned)
        return entries
    end
    eligible=owned===nothing ? trues(nnodes(mesh)) :
        _curve_chain_eligible(mesh,trues(nnodes(mesh)),owned,curve)
    return _embedded_line_curve_nodes(
        m,mesh,curve,mesh_edges,atol,caller;eligible_nodes=eligible)
end

function _embedded_line_curve_nodes(
    m::GeoModel,mesh,curve::Int,mesh_edges,
    atol::Float64,caller::AbstractString;
    eligible_nodes=trues(nnodes(mesh)))
    start_point,stop_point=m.curves[curve]
    first_coordinate=m.points[start_point]
    last_coordinate=m.points[stop_point]
    vx=last_coordinate[1]-first_coordinate[1]
    vy=last_coordinate[2]-first_coordinate[2]
    vz=last_coordinate[3]-first_coordinate[3]
    length2=muladd(vx,vx,muladd(vy,vy,vz*vz))
    (isfinite(length2) && length2>0) || throw(ArgumentError(
        "$caller: embedded Curve[$curve] has an unusable planar length"))
    length1=sqrt(length2)
    scale=max(1.0,hypot(first_coordinate...),hypot(last_coordinate...))
    geometric_tolerance=max(atol,128eps(Float64)*scale)
    cross_bound=(geometric_tolerance*length1)^2
    fraction_tolerance=max(128eps(Float64),geometric_tolerance/length1)
    # Same native-frame contract as `_curve_parameter_nodes`: an OCC `gp_Lin`
    # keeps its own `t0..t1`, so the chord fraction scales onto the bounds.
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    span=t1-t0
    (isfinite(span) && span>0) || throw(ArgumentError(
        "$caller: embedded Curve[$curve] has an unusable parameter range"))
    parameter_tolerance=fraction_tolerance*span
    entries=Tuple{Float64,Int}[]
    @inbounds for node in 1:nnodes(mesh)
        eligible_nodes[node] || continue
        wx=mesh.coords[1,node]-first_coordinate[1]
        wy=mesh.coords[2,node]-first_coordinate[2]
        wz=mesh.coords[3,node]-first_coordinate[3]
        cx=vy*wz-vz*wy;cy=vz*wx-vx*wz;cz=vx*wy-vy*wx
        muladd(cx,cx,muladd(cy,cy,cz*cz))<=cross_bound || continue
        fraction=muladd(wx,vx,muladd(wy,vy,wz*vz))/length2
        -fraction_tolerance<=fraction<=1+fraction_tolerance || continue
        fraction=clamp(fraction,0.0,1.0)
        parameter=fraction==0.0 ? t0 : fraction==1.0 ? t1 :
                  t0+fraction*span
        push!(entries,(parameter,node))
    end
    sort!(entries;by=entry->(entry[1],entry[2]))
    length(entries)>=2 || throw(ArgumentError(
        "$caller: embedded Curve[$curve] is not represented by two mesh nodes"))
    first(entries)[1]-t0<=parameter_tolerance &&
        t1-last(entries)[1]<=parameter_tolerance || throw(ArgumentError(
        "$caller: embedded Curve[$curve] mesh chain does not reach both endpoints"))
    for index in 1:(length(entries)-1)
        first_parameter,first_raw=entries[index]
        second_parameter,second_raw=entries[index+1]
        second_parameter-first_parameter>parameter_tolerance || throw(ArgumentError(
            "$caller: embedded Curve[$curve] maps multiple mesh nodes to one parameter"))
        first_node=Int32(first_raw);second_node=Int32(second_raw)
        edge=first_node<second_node ? (first_node,second_node) :
                                      (second_node,first_node)
        edge in mesh_edges || throw(ArgumentError(
            "$caller: embedded Curve[$curve] nodes do not form a mesh-edge chain"))
    end
    return entries
end

function _model_projection_embedded_point_node(
    m::GeoModel,mesh,point::Int,atol::Float64,caller::AbstractString)
    coordinate=m.points[point]
    scale=max(1.0,hypot(coordinate...))
    tolerance=max(atol,128eps(Float64)*scale)
    matches=Int[]
    exact_matches=Int[]
    @inbounds for node in 1:nnodes(mesh)
        distance=hypot(mesh.coords[1,node]-coordinate[1],
                       mesh.coords[2,node]-coordinate[2],
                       mesh.coords[3,node]-coordinate[3])
        distance<=tolerance && push!(matches,node)
        distance==0.0 && push!(exact_matches,node)
    end
    # Recovery can insert a distinct live Steiner vertex within the fallback
    # tolerance of a seeded CAD Point. Its nearby coordinate is not another
    # identity for an exact seed; retain ambiguity checks within the exact
    # class, and use tolerant matching only when no exact seed is present.
    isempty(exact_matches) || (matches=exact_matches)
    isempty(matches) && throw(ArgumentError(
        "$caller: embedded Point[$point] is not a mesh node"))
    length(matches)==1 || throw(ArgumentError(
        "$caller: embedded Point[$point] matches $(length(matches)) mesh nodes; " *
        "expected exactly one"))
    return only(matches)
end

function _model_projection_periodic_links(m::GeoModel,mesh,point_nodes,
                                          constraints,caller::AbstractString)
    curve_links=MixedPeriodicLink[]
    # A relation cycle's members can legitimately be absent from the mesh —
    # upstream's deferred copy starves them and still serializes the link with
    # an empty node list.
    starved=_model_periodic_starved(
        Iterators.filter(
            constraint->constraint.dim==1,_model_all_periodic_constraints(m)))
    for constraint in constraints
        mapping=try
            _model_periodic_nodes(m,mesh,constraint)
        catch err
            err isa InterruptException && rethrow()
            (err isa ArgumentError || err isa ErrorException) || rethrow()
            Int(constraint.slave_entity) in starved ||
                throw(ArgumentError(
                    "$caller: periodic Curve[$(constraint.slave_entity)] " *
                    "mapping is incompatible with the input mesh — " *
                    sprint(showerror,err)))
            nothing
        end
        if mapping===nothing
            push!(curve_links,MixedPeriodicLink(
                1,constraint.slave_entity,constraint.master_entity,
                Int32[],Int32[];affine=constraint.affine))
        else
            # Native copies evaluate on the slave curve. Certify the same
            # ordered pairs and affine residual as `model_periodic_nodes`,
            # retaining the producer's coordinates for serialization.
            _model_mapping_matches(m,mesh,constraint,mapping,caller;exact=false)
            push!(curve_links,MixedPeriodicLink(
                1,constraint.slave_entity,constraint.master_entity,
                mapping.slave_nodes,mapping.master_nodes;
                affine=constraint.affine))
        end
    end

    parents=_model_periodic_endpoint_forest(m,constraints,caller)
    links=MixedPeriodicLink[]
    for slave_point in sort!(collect(keys(parents)))
        master_point,affine=parents[slave_point]
        haskey(point_nodes,slave_point) && haskey(point_nodes,master_point) ||
            throw(ErrorException(
                "$caller: periodic endpoint is absent from the surface projection"))
        # The transform's tolerance applies between paired vertices. Each
        # endpoint must still coincide with its own CAD Point to roundoff.
        for point in (slave_point,master_point)
            node=point_nodes[point]
            actual=(mesh.coords[1,node],mesh.coords[2,node],mesh.coords[3,node])
            expected=m.points[point]
            _model_point_distance(actual,expected)<=128eps(Float64)*max(1.0,hypot(expected...)) ||
                throw(ArgumentError(
                    "$caller: periodic endpoint node $node is displaced from Point[$point]"))
        end
        push!(links,MixedPeriodicLink(
            0,slave_point,master_point,
            Int32[point_nodes[slave_point]],Int32[point_nodes[master_point]];
            affine=affine))
    end
    append!(links,curve_links)
    return links
end

# Vertex masters of the dim-1 relations among `constraints`, assigned like
# upstream: every `GEdge::setMeshMaster` call sets the masters of the slave
# curve's begin and end vertices (begin first), so the relation installed
# last on a vertex (`periodic_order`; relations without one rank first, in the
# given order) names its master. A vertex mapped onto itself — the centre of
# a rotation, a corner shared by both faces of a rotation about their common
# edge — has no master. Returns `slave point => (master point, affine)`,
# one master per vertex as MSH requires, for the surface projection and the
# actual-product link assembly alike.
function _model_periodic_endpoint_forest(m::GeoModel,constraints,
                                         caller::AbstractString)
    parents=Dict{Int,Tuple{Int,Union{Nothing,NTuple{16,Float64}}}}()
    for (point,(master,constraint)) in _model_periodic_endpoint_relations(m,constraints)
        parents[point]=(master,constraint.affine)
    end
    return parents
end

# The relation behind each vertex master of `_model_periodic_endpoint_forest`:
# `slave point => (master point, constraint)` — the last relation installed
# on the vertex, whose transform and tolerance its dim-0 record carries.
function _model_periodic_endpoint_relations(m::GeoModel,constraints)
    relations=ModelPeriodicConstraint[]
    for constraint in constraints
        constraint.dim==1 && push!(relations,constraint)
    end
    sort!(relations;alg=MergeSort,
          by=constraint->get(m.periodic_order,
                             (1,Int(constraint.slave_entity)),0))
    producers=Dict{Int,Tuple{Int,ModelPeriodicConstraint}}()
    for constraint in relations
        slave_start,slave_stop=m.curves[Int(constraint.slave_entity)]
        master_start,master_stop=m.curves[Int(constraint.master_entity)]
        endpoint_pairs=constraint.reversed ?
            ((slave_start,master_stop),(slave_stop,master_start)) :
            ((slave_start,master_start),(slave_stop,master_stop))
        for (slave_point,master_point) in endpoint_pairs
            producers[slave_point]=(master_point,constraint)
        end
    end
    filter!(entry->first(entry)!=first(last(entry)),producers)
    return producers
end

# Vertex periodicity is never a stored constraint: upstream sets each
# `GVertex`'s mesh master inside `GEdge::setMeshMaster` (declared curve
# relations) and `GFace::setMeshMaster` (surface-derived boundary pairs), so
# the dim-0 relation lives in the dim-1 endpoint graph. The relation
# installed last on the vertex names the parent the serialized dim-0 links
# carry.
# `(master, affine, atol)` is returned, or `nothing` when no stored curve
# relation binds the point; `atol` is the strictest declaring tolerance among
# the constraints producing the chosen pair (the forest may select either of
# several relations binding one shared corner).
function _model_periodic_point_relation(m::GeoModel,point::Int,
                                        caller::AbstractString)
    constraints=ModelPeriodicConstraint[]
    for constraint in _model_all_periodic_constraints(m)
        constraint.dim==1 || continue
        push!(constraints,constraint)
    end
    isempty(constraints) && return nothing
    parents=_model_periodic_endpoint_forest(m,constraints,caller)
    relation=get(parents,point,nothing)
    relation===nothing && return nothing
    master,affine=relation
    atol=Inf
    for constraint in constraints
        constraint.affine==affine || continue
        slave_start,slave_stop=m.curves[Int(constraint.slave_entity)]
        master_start,master_stop=m.curves[Int(constraint.master_entity)]
        endpoint_pairs=constraint.reversed ?
            ((slave_stop,master_start),(slave_start,master_stop)) :
            ((slave_start,master_start),(slave_stop,master_stop))
        for (slave_point,master_point) in endpoint_pairs
            slave_point==point && master_point==master || continue
            atol=min(atol,constraint.atol)
        end
    end
    # The forest pair is generated from exactly these endpoint maps, so a
    # producing constraint always exists; keep a defensive default anyway.
    isfinite(atol) || (atol=1e-12)
    return (master=master,affine=affine,atol=atol)
end

# A vertex's mesh node is the unique row classified on `(0, point)` — or, on
# an unclassified carrier, the unique row at the Point's coordinates (the
# embedded-Point lookup already prefers exact matches over tolerant ones).
function _model_periodic_point_node(m::GeoModel,mesh,point::Int,
                                    atol::Float64,caller::AbstractString)
    if mesh isa MixedMesh
        data=mesh.entity_data
        if data!==nothing
            rows=Int[row for row in eachindex(data.node_entities)
                     if data.node_entities[row]==(0,Int32(point))]
            length(rows)>1 && throw(ArgumentError(
                "$caller: Point[$point] owns $(length(rows)) mesh nodes"))
            length(rows)==1 && return Int32(only(rows))
        end
    end
    return Int32(_model_projection_embedded_point_node(
        m,mesh,point,atol,caller))
end

# The structural audit of a mesh handed to `model_to_mixed`. Flat tetrahedra
# are admitted: Gmsh emits them where a sweep stays in its source's plane
# (an Extrude rotating a surface about its own normal).
_model_input_diagnostic(mesh::Mesh)=validate(mesh;allow_flat_tets=true)
_model_input_diagnostic(mesh::MixedMesh)=validate(mesh)

"""
    model_to_mixed(model, mesh, surface_tag) -> MixedMesh

Project a native planar surface mesh and its geometry ownership into an owned
[`MixedMesh`](@ref). The result contains point, boundary/embedded-line, and
triangle blocks; MSH2 elementary entities; MSH4 point/curve/surface
classification; all projected physical memberships and names; embedded-curve
ownership; and the surface's stored periodic curve links. It can be
written with [`Tessella.Elements.write_mixed_msh`](@ref) without dropping the
supported metadata. MSH4 retains every physical membership and Gmsh's
curve-in-surface relation. Gmsh 4.15.2 does not serialize Point-In-Surface as an
entity relation, but the classified point node and point element are retained.
Default MSH2 output emits one record per distinct physical membership.

`mesh` must be a validated, segment-free triangle mesh whose boundary and
embedded chains represent the selected [`mesh_model_surface`](@ref) geometry.
Stored periodic curves must have matching parameter chains and satisfy the
same affine tolerance as [`model_periodic_nodes`](@ref). Endpoints stay on
their own model vertices.
Each periodic endpoint takes the master of the curve relation installed last on
it, as Gmsh's `GEdge::setMeshMaster` assigns vertex masters: one master per
slave Point, as MSH requires, while every curve link is retained.
"""
function model_to_mixed(m::GeoModel,mesh::Union{Mesh,MixedMesh},
                        surface_tag::Integer;
                        external_curves::Union{Nothing,Set{Int}}=nothing,
                        _extrude_scope=nothing)
    caller="model_to_mixed"
    surface=_tag(surface_tag,caller,2)
    haskey(m.surfaces,surface) || throw(ArgumentError(
        "$caller: unknown Surface[$surface]"))
    diagnostic=_model_input_diagnostic(mesh)
    # A detached triangle mesh has no node classification. For an otherwise
    # valid plane, defer a failed link check until the boundary curve chains
    # have independently assigned their CAD points to the mesh rows below.
    defer_links=!diagnostic.ok && mesh isa Mesh &&
        !isempty(_model_boundary_fan_counts(m,surface)) &&
        !_extrude_is_nonew(_extrude_gate(m,2,surface)) &&
        validate(mesh;require_manifold_tris=false).ok
    diagnostic.ok || defer_links || throw(ArgumentError(
        "$caller: input mesh is invalid — "*join(diagnostic.messages,"; ")))
    actual=_model_mesh_actual_projection(m,mesh,2,surface,caller)
    actual===nothing || return actual
    if mesh isa Mesh
        nsegs(mesh)==0 || throw(ArgumentError(
            "$caller: input must not contain explicit segment cells"))
        ntets(mesh)==0 || throw(ArgumentError(
            "$caller: input must be a surface mesh without tetrahedra"))
        ntris(mesh)>0 || throw(ArgumentError(
            "$caller: input must contain triangle cells"))
        all(iszero,mesh.tri_tag) || throw(ArgumentError(
            "$caller: input triangle tags must be zero; physical ownership comes from the model"))
    else
        # A recombined part arrives as a `MixedMesh`: the same contract —
        # dim-2 element blocks only, untagged (physical ownership is
        # re-derived from the model here).
        for block in mesh.blocks
            block isa ElementBlock || throw(ArgumentError(
                "$caller: input must not contain special-element blocks"))
            dimension=msh_dimension(block.msh)
            dimension==1 && throw(ArgumentError(
                "$caller: input must not contain explicit segment cells"))
            dimension==3 && throw(ArgumentError(
                "$caller: input must be a surface mesh without volume cells"))
            dimension==0 && throw(ArgumentError(
                "$caller: input must not contain point cells"))
        end
        _surface_cell_count(mesh)>0 || throw(ArgumentError(
            "$caller: input must contain dim-2 cells"))
        all(block->all(iszero,block.tags),mesh.blocks) || throw(ArgumentError(
            "$caller: input cell tags must be zero; physical ownership comes from the model"))
    end

    planned=_extrude_nonew_surface_projection(
        m,mesh,surface,caller;scope=_extrude_scope)
    planned===nothing || return planned

    embedded_points,embedded_curves=
        _model_surface_embedding_tags(m,surface,caller)

    plane=_model_surface_plane_admission(m,surface,caller)
    constraints=_surface_periodic_constraints(
        m,surface,caller;external_curves=external_curves,reject_one_sided=true)
    geometric_tolerance=max(1e-12,
        isempty(constraints) ? 0.0 : maximum(c.atol for c in constraints))
    if plane===nothing
        # A genuinely warped declared ruled patch: `parFromPoint`
        # (`XYZtoUV`) round-trips each coordinate through the patch
        # evaluator; the residual distance is the on-surface audit the
        # plane offset performs for coplanar members. The floor carries the
        # inverse map's own convergence scale, `1e-8·lc`, matching the
        # `XYZtoUV` error bound.
        ruled_lc=_model_lc(m)
        ruled_lift=(u,v)->_ruled_surface_point(m,surface,u,v,caller)
        ruled_tol=max(geometric_tolerance,1e-8*ruled_lc)
        ruled_silent=Returns(nothing)
        ruled_offset=(coordinate)->begin
            # The audit needs the strict inverse: a stalled Newton iterate
            # that converges in (u,v) but lifts away from the target is not
            # an on-surface certificate. `test_xyz=true` rejects those
            # pseudo-converges and keeps iterating the 9×9 guess grid — the
            # same contract `model::getParametrization` documents for ruled
            # patches (`ModelEntityEvaluation.jl`). Without it a folded
            # patch (a BSpline generatrix bowing past its own corner)
            # misinverts an exact corner node and the audit fails.
            u,v=_ruled_xyz_to_uv(m,surface,coordinate,1.0,ruled_lc,true,
                ruled_silent,ruled_silent,caller)
            point=ruled_lift(u,v)
            hypot(point[1]-coordinate[1],point[2]-coordinate[2],
                  point[3]-coordinate[3])
        end
        # A node of the mesh boundary belongs to a bounding curve, and the
        # curve chains below certify it there. A surface made by a rotating
        # Extrude is its source curve moved by the sweep, while the curves
        # its end points trace are splines that only approximate their
        # helices (`InterpolateExtrudedSurface` against the Nurb
        # trajectories): their nodes sit off the surface by the spline's
        # error and `XYZtoUV` does not converge on them, in Gmsh as here.
        # Gmsh never inverts them (`gmshEdge::reparamOnFace` maps a
        # generatrix parameter straight to the patch side), so only the
        # nodes inside the patch are held to the surface. (An inversion that
        # does not converge runs every relaxation level of the 81-guess
        # Newton, about 13 ms a node, so the boundary is not even tried.)
        mesh_boundary=first(_surface_boundary_topology(mesh,caller))
        for node in axes(mesh.coords,2)
            mesh_boundary[node] && continue
            coordinate=(mesh.coords[1,node],mesh.coords[2,node],
                        mesh.coords[3,node])
            offset=ruled_offset(coordinate)
            (isfinite(offset) && offset<=ruled_tol) || throw(ArgumentError(
                "$caller: input node $node is $offset off Surface[$surface], " *
                "outside the tolerance $ruled_tol"))
        end
    else
        for node in axes(mesh.coords,2)
            coordinate=(mesh.coords[1,node],mesh.coords[2,node],
                        mesh.coords[3,node])
            offset=_plane_offset(plane,coordinate)
            # The plane offset of a lifted node rounds with its coordinate
            # magnitude, like the Point audits below (`1e-12*scale`): an
            # oblique face near x = 1e5 places its own nodes ~5e-12 off.
            tolerance=max(geometric_tolerance,
                          1e-12*max(1.0,hypot(coordinate...)))
            abs(offset)<=tolerance || throw(ArgumentError(
                "$caller: input node $node is $offset off the " *
                "Surface[$surface] plane, outside the tolerance " *
                "$tolerance"))
        end
    end
    curve_tags=_model_projection_surface_curves(m,surface)
    isempty(curve_tags) && throw(ArgumentError(
        "$caller: Surface[$surface] has no boundary curves"))
    any(curve->curve in curve_tags,embedded_curves) && throw(ArgumentError(
        "$caller: a surface curve cannot be both bounding and embedded"))
    all_curve_tags=sort!(unique!(vcat(curve_tags,embedded_curves)))
    if plane===nothing
        # Only the boundary curves' endpoints are guaranteed to lie on a
        # non-planar ruled patch: the patch interpolates its bounding curves
        # as parametric edges, while auxiliary control points — a Circle's
        # center, a spline's interior poles — are construction aids that
        # legitimately sit off the surface (unlike a plane face, where the
        # coplanarity audit must cover them). The curves' on-surface-ness is
        # still audited through their produced boundary mesh nodes above.
        #
        # A curve need not end at its end point: Gmsh draws a Circle with the
        # radius of its first point and accepts a last point up to 10% off
        # that radius (`End_Curve`), and written coordinates are rarely
        # cocircular to the last digit (examples/simple_geo/piece.geo: 1e-5).
        # The patch's corner is its generatrices' ends blended, so it sits
        # beside the model point by at most the two mismatches meeting there.
        end_slack=0.0
        for curve in all_curve_tags
            first_point,last_point=m.curves[curve]
            mismatch=try
                t0,t1=_model_curve_param_bounds(m,curve,caller)
                p0=_model_curve_point(m,curve,t0,caller)
                p1=_model_curve_point(m,curve,t1,caller)
                q0=m.points[first_point];q1=m.points[last_point]
                max(hypot(p0[1]-q0[1],p0[2]-q0[2],p0[3]-q0[3]),
                    hypot(p1[1]-q1[1],p1[2]-q1[2],p1[3]-q1[3]))
            catch err
                err isa ArgumentError || rethrow()
                0.0
            end
            isfinite(mismatch) && mismatch>end_slack && (end_slack=mismatch)
        end
        corner_tol=ruled_tol+2*end_slack
        for curve in all_curve_tags,
            point in m.curves[curve]
            p=m.points[point]
            offset=ruled_offset(p)
            (isfinite(offset) && offset<=corner_tol) || throw(ArgumentError(
                "$caller: Point[$point] is not on Surface[$surface] " *
                "(offset $offset)"))
        end
        for point in embedded_points
            p=m.points[point]
            offset=ruled_offset(p)
            (isfinite(offset) && offset<=ruled_tol) || throw(ArgumentError(
                "$caller: embedded Point[$point] is not on " *
                "Surface[$surface] (offset $offset)"))
        end
    else
        for curve in all_curve_tags,
            point in Iterators.flatten(
                (m.curves[curve],get(m.curve_control_points,curve,Int[])))
            p=m.points[point]
            scale=max(1.0,hypot(p...))
            abs(_plane_offset(plane,p))<=1e-12*scale || throw(ArgumentError(
                "$caller: Point[$point] is not coplanar with " *
                "Surface[$surface]"))
        end
        for point in embedded_points
            p=m.points[point]
            scale=max(1.0,hypot(p...))
            abs(_plane_offset(plane,p))<=1e-12*scale || throw(ArgumentError(
                "$caller: embedded Point[$point] is not coplanar with " *
                "Surface[$surface]"))
        end
    end
    boundary,boundary_edges=_surface_boundary_topology(mesh,caller)
    isempty(boundary_edges) && throw(ArgumentError(
        "$caller: input mesh has no boundary edges"))
    curve_entries=Dict{Int,Vector{Tuple{Float64,Int}}}()
    point_nodes=Dict{Int,Int32}()
    node_points=Dict{Int32,Int}()
    line_cells=NTuple{2,Int32}[]
    line_entities=Int32[]
    claimed_edges=Set{Tuple{Int32,Int32}}()
    # A closed two-node loop emits the same edge from both its links — only
    # an edge owned by a *different* curve conflicts.
    edge_owners=Dict{Tuple{Int32,Int32},Int32}()
    # Vertices a sibling curve owns outright are excluded per curve — at a
    # boundary pinch the two sides' subdivision vertices sit inside the
    # classification tolerance without sharing an edge.
    owned=_curve_owned_coordinates(m,all_curve_tags,caller)
    for curve in curve_tags
        entries=try
            first(_curve_parameter_nodes(
                m,mesh,curve,
                _curve_chain_eligible(mesh,boundary,owned,curve),
                boundary_edges,geometric_tolerance,caller))
        catch err
            err isa InterruptException && rethrow()
            err isa ArgumentError && rethrow()
            throw(ArgumentError(
                "$caller: input mesh does not represent Curve[$curve] — " *
                sprint(showerror,err)))
        end
        curve_entries[curve]=entries
        start_point,stop_point=m.curves[curve]
        _model_projection_point!(
            point_nodes,node_points,start_point,entries[1][2],caller)
        closed=start_point==stop_point
        closed || _model_projection_point!(
            point_nodes,node_points,stop_point,entries[end][2],caller)
        for index in 1:(closed ? length(entries) : length(entries)-1)
            first_node=Int32(entries[index][2])
            second_node=Int32(entries[index<length(entries) ? index+1 : 1][2])
            edge=first_node<second_node ? (first_node,second_node) :
                                          (second_node,first_node)
            owner=get(edge_owners,edge,Int32(0))
            (owner==Int32(0) || owner==Int32(curve)) ||
                throw(ArgumentError(
                    "$caller: boundary edge $edge belongs to multiple model curves"))
            owner==Int32(0) || continue
            edge_owners[edge]=Int32(curve)
            push!(claimed_edges,edge)
            push!(line_cells,(first_node,second_node))
            push!(line_entities,Int32(curve))
        end
    end
    claimed_edges==boundary_edges || throw(ArgumentError(
        "$caller: model curves cover $(length(claimed_edges)) of " *
        "$(length(boundary_edges)) mesh boundary edges"))
    if defer_links
        owners=fill((2,Int32(surface)),nnodes(mesh))
        for (point,row) in point_nodes
            owners[row]=(0,Int32(point))
        end
        checked=_model_validate_surface(m,surface,mesh,owners)
        checked.ok || throw(ArgumentError(
            "$caller: input mesh is invalid — "*join(checked.messages,"; ")))
    end

    mesh_edges=_model_projection_triangle_edges(mesh)
    # A separately tagged endpoint of an embedded Curve can coincide with a
    # boundary Point. The triangles use the corner's row. The Point and Line
    # records need their own classified row at that very same coordinate.
    extra_nodes=Int32[]
    for curve in embedded_curves
        entries=_model_projection_embedded_curve_nodes(
            m,mesh,curve,mesh_edges,geometric_tolerance,caller;
            owned=owned)
        curve_entries[curve]=entries
        start_point,stop_point=m.curves[curve]
        closed=start_point==stop_point
        for (point,index) in ((start_point,1),(stop_point,length(entries)))
            closed && index!=1 && continue
            node=entries[index][2]
            corner=get(node_points,Int32(node),0)
            if corner!=0 && corner!=point && boundary[node] &&
                    m.points[corner]==m.points[point]
                existing=get(point_nodes,point,Int32(0))
                if existing==0
                    push!(extra_nodes,Int32(node))
                    existing=Int32(nnodes(mesh)+length(extra_nodes))
                end
                node=Int(existing)
            end
            _model_projection_point!(point_nodes,node_points,point,node,caller)
        end
        for index in 1:(closed ? length(entries) : length(entries)-1)
            first_node=Int32(entries[index][2])
            second_node=Int32(entries[index<length(entries) ? index+1 : 1][2])
            edge=first_node<second_node ? (first_node,second_node) :
                                          (second_node,first_node)
            owner=get(edge_owners,edge,Int32(0))
            (owner==Int32(0) || owner==Int32(curve)) ||
                throw(ArgumentError(
                    "$caller: mesh edge $edge belongs to multiple model curves"))
            owner==Int32(0) || continue
            edge_owners[edge]=Int32(curve)
            push!(claimed_edges,edge)
            start=index==1 ? point_nodes[start_point] : first_node
            stop=index==(closed ? length(entries) : length(entries)-1) ?
                point_nodes[stop_point] : second_node
            push!(line_cells,(start,stop))
            push!(line_entities,Int32(curve))
        end
    end
    for point in embedded_points
        node=_model_projection_embedded_point_node(
            m,mesh,point,geometric_tolerance,caller)
        _model_projection_point!(
            point_nodes,node_points,point,node,caller)
    end

    coords=isempty(extra_nodes) ? mesh.coords : hcat(mesh.coords,mesh.coords[:,extra_nodes])
    node_entities=fill((2,Int32(surface)),size(coords,2))
    for (point,node) in point_nodes
        node_entities[node]=(0,Int32(point))
    end
    for curve in all_curve_tags
        entries=curve_entries[curve]
        if length(entries)>2
            # A closed curve's last entry is interior — the chain's tail
            # wraps back to its shared start vertex.
            stop=m.curves[curve][1]==m.curves[curve][2] ?
                length(entries) : length(entries)-1
            for index in 2:stop
                node=entries[index][2]
                owner=node_entities[node]
                if owner[1]==2
                    node_entities[node]=(1,Int32(curve))
                elseif owner[1]==0
                    # A classified embedded point takes precedence over a curve
                    # that passes through the same mesh node.
                    continue
                elseif owner!=(1,Int32(curve))
                    throw(ArgumentError(
                        "$caller: mesh node $node belongs to Curves[$(owner[2])] and [$curve]"))
                end
            end
        end
    end
    for node in eachindex(boundary)
        boundary[node] && node_entities[node][1]==2 && throw(ArgumentError(
            "$caller: boundary mesh node $node has no model entity"))
    end

    links=_model_projection_periodic_links(
        m,mesh,point_nodes,constraints,caller)

    point_tags=sort!(collect(keys(point_nodes)))
    total_elements=try
        subtotal=Base.checked_add(length(point_tags),length(line_cells))
        Base.checked_add(subtotal,_surface_cell_count(mesh))
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: projected element count overflows Int"))
    end
    total_elements<=typemax(Int32) || throw(ArgumentError(
        "$caller: projected element count exceeds the Int32 MSH limit"))
    point_matrix=reshape(Int32[point_nodes[tag] for tag in point_tags],1,:)
    point_physical=Vector{Int32}(undef,length(point_tags))
    entities=Dict{Tuple{Int,Int},MixedEntity}()
    projected_groups=Set{Tuple{Int,Int}}()
    for (index,point) in pairs(point_tags)
        tags=_model_projection_physical_tags(m,0,point)
        point_physical[index]=_model_projection_legacy_tag(tags)
        union!(projected_groups,((0,Int(tag)) for tag in tags))
        node=point_nodes[point]
        coordinate=(coords[1,node],coords[2,node],coords[3,node])
        entities[(0,point)]=_model_mesh_entity_metadata(m,
            0,point,coordinate;physical_tags=tags)
    end

    line_matrix=Matrix{Int32}(undef,2,length(line_cells))
    line_physical=Vector{Int32}(undef,length(line_cells))
    curve_physical=Dict{Int,Vector{Int32}}()
    for curve in all_curve_tags
        tags=_model_projection_physical_tags(m,1,curve)
        curve_physical[curve]=tags
        union!(projected_groups,((1,Int(tag)) for tag in tags))
        nodes=Int32[entry[2] for entry in curve_entries[curve]]
        start_point,stop_point=m.curves[curve]
        entities[(1,curve)]=_model_mesh_entity_metadata(m,
            1,curve,_model_projection_bbox(mesh,nodes,caller);
            physical_tags=tags,
            boundaries=Int32[Int32(start_point),-Int32(stop_point)])
    end
    for (cell,(first_node,second_node)) in pairs(line_cells)
        line_matrix[1,cell]=first_node;line_matrix[2,cell]=second_node
        line_physical[cell]=_model_projection_legacy_tag(
            curve_physical[Int(line_entities[cell])])
    end

    surface_physical=_model_projection_physical_tags(m,2,surface)
    union!(projected_groups,((2,Int(tag)) for tag in surface_physical))
    surface_boundaries=_model_projection_surface_boundaries(m,surface)
    entities[(2,surface)]=_model_mesh_entity_metadata(m,
        2,surface,_model_projection_bbox(mesh,axes(mesh.coords,2),caller);
        physical_tags=surface_physical,boundaries=surface_boundaries,
        embedded_curves=embedded_curves)
    surface_legacy=_model_projection_legacy_tag(surface_physical)

    blocks=ElementBlock[
        ElementBlock(15,point_matrix,point_physical),
        ElementBlock(1,line_matrix,line_physical),
    ]
    block_entities=Vector{Int32}[
        Int32.(point_tags),
        line_entities,
    ]
    # Dim-2 cells emit one block per input block — a simplex part is a
    # single triangle block; a recombined part keeps its triangle and
    # quadrangle blocks, each cell classified on the surface entity.
    for (msh,cells) in _surface_dim2_blocks(mesh)
        count=size(cells,2)
        push!(blocks,ElementBlock(
            msh,cells,fill(surface_legacy,count)))
        push!(block_entities,fill(Int32(surface),count))
    end
    external_node_tags=UInt64.(axes(coords,2))
    external_element_tags=_model_projection_external_elements(blocks)
    node_parametric=Union{Nothing,NodeParameter}[
        nothing for _ in axes(coords,2)]
    data=Elements._native_mixed_entity_data(
        entities;node_entities=node_entities,node_parametric=node_parametric,
        external_node_tags=external_node_tags,block_entities=block_entities,
        external_element_tags=external_element_tags)
    names=Dict{Tuple{Int,Int},String}()
    for key in sort!(collect(projected_groups))
        haskey(m.physical_names,key) && (names[key]=m.physical_names[key])
    end
    output=MixedMesh(
        coords,blocks;physical_names=names,entity_data=data,
        elementary_entities=block_entities,periodic_links=links)
    output_diagnostic=validate(output)
    output_diagnostic.ok || throw(ErrorException(
        "$caller: invalid projected mixed mesh — " *
        join(output_diagnostic.messages,"; ")))
    return output
end

"""
    model_to_mixed(model, surface_meshes) -> MixedMesh

Project several native planar surface meshes into one classified
[`MixedMesh`](@ref), the combined output a `Mesh 2` produces in Gmsh.
`surface_meshes` is a vector of `(surface_tag, mesh)` pairs produced by
[`mesh_model_surface`](@ref). Nodes shared by several surfaces — common corner
points and shared boundary-curve nodes — unify on bitwise-identical
coordinates, and cells shared by two projected surfaces are emitted once,
matching the single record per entity upstream writes.

Periodic surface relations whose slave and master surfaces are both projected
emit their dim-2 node map. Every stored periodic curve relation between
projected curves — declared or induced by a surface relation, within one
surface or across two — emits its curve link once, and each periodic vertex
the master of the relation installed last on it, as Gmsh's
`GEdge::setMeshMaster` assigns vertex masters. A periodic relation whose far
endpoint does not belong to any projected surface is rejected like the
single-entity projection, and a surface relation covering only one projected
surface fails.
"""
@inline _model_projection_bits(point)=
    (reinterpret(Int,Float64(point[1])),reinterpret(Int,Float64(point[2])),
     reinterpret(Int,Float64(point[3])))

# Interior nodes of slave Curves that the parts carry twice: at the Curve's own
# point and at the transformed master node (`_periodic_curve_point`). Keys and
# values are coordinate bits; the transformed node stands for both.
function _model_projection_slave_curve_aliases(m::GeoModel,relations,parts,
                                               caller::AbstractString)
    aliases=Dict{NTuple{3,Int},NTuple{3,Int}}()
    present=Set{NTuple{3,Int}}()
    for relation in relations
        relation.affine===nothing && continue
        curve=Int(relation.slave_entity)
        params=get(m.curve_params,curve,nothing)
        (params===nothing || !haskey(m.curves,curve)) && continue
        if isempty(present)
            for (_,mesh) in parts,node in 1:nnodes(mesh)
                push!(present,_model_projection_bits(@view mesh.coords[:,node]))
            end
        end
        for index in 2:length(params)-1
            parameter=Float64(params[index])
            own=_model_projection_bits(
                _model_native_curve_node(m,curve,parameter,caller))
            copied=_model_projection_bits(
                _periodic_curve_point(m,curve,parameter,caller))
            own!=copied && own in present && copied in present &&
                (aliases[own]=copied)
        end
    end
    return aliases
end

function model_to_mixed(m::GeoModel,parts::AbstractVector)
    caller="model_to_mixed"
    surface_parts=Tuple{Int,Union{Mesh,MixedMesh}}[]
    for part in parts
        (part isa Tuple && length(part)==2) || throw(ArgumentError(
            "$caller: each surface entry must be a (tag, mesh) pair"))
        tag=_tag(part[1],caller,2)
        mesh=part[2]
        mesh isa Union{Mesh,MixedMesh} || throw(ArgumentError(
            "$caller: each surface entry must be a (tag, mesh) pair"))
        haskey(m.surfaces,tag) || throw(ArgumentError(
            "$caller: unknown Surface[$tag]"))
        push!(surface_parts,(tag,mesh))
    end
    isempty(surface_parts) && throw(ArgumentError(
        "$caller: at least one surface mesh is required"))
    tags=[tag for (tag,_) in surface_parts]
    allunique(tags) || throw(ArgumentError(
        "$caller: duplicate surface tags in input"))
    tagset=Set(tags)

    # Curves living on another projected surface relax the single-surface
    # one-side rule — those relations emit at the merged level below.
    function surface_curve_set(surface::Int)
        boundary=_model_projection_surface_curves(m,surface)
        _,embedded=_model_surface_embedding_tags(m,surface,caller)
        return union(Set{Int}(boundary),Set{Int}(embedded))
    end
    part_curves=[surface_curve_set(tag) for (tag,_) in surface_parts]
    included_curves=union(part_curves...)
    curve_surfaces=Dict{Int,Set{Int}}()
    for (index,(tag,_)) in enumerate(surface_parts),curve in part_curves[index]
        push!(get!(()->Set{Int}(),curve_surfaces,curve),tag)
    end

    all_constraints=_model_all_periodic_constraints(m)
    surface_constraints=ModelPeriodicConstraint[]
    for constraint in all_constraints
        constraint.dim==2 || continue
        slave_present=Int(constraint.slave_entity) in tagset
        master_present=Int(constraint.master_entity) in tagset
        slave_present==master_present || throw(ArgumentError(
            "$caller: periodic Surface[$(constraint.slave_entity)]/" *
            "Surface[$(constraint.master_entity)] relation has only one " *
            "entity among the projected surfaces"))
        slave_present && push!(surface_constraints,constraint)
    end
    # Every stored curve relation between projected curves, within one
    # surface or across two, serializes once at the merged level below.
    curve_relations=ModelPeriodicConstraint[]
    for constraint in all_constraints
        constraint.dim==1 || continue
        Int(constraint.slave_entity) in included_curves &&
            Int(constraint.master_entity) in included_curves &&
            push!(curve_relations,constraint)
    end

    # Nodes shared across surfaces are bitwise-identical (the surface mesher
    # produces the same coordinates for common geometry), like upstream's
    # shared-node model. A periodic copy is the exception: it places a slave
    # Curve's nodes at the transformed master's, the Curve's other faces at
    # the Curve's own (a rounding apart); those are one node.
    slave_nodes=_model_projection_slave_curve_aliases(
        m,curve_relations,surface_parts,caller)
    lookup=Dict{NTuple{3,Int},Int32}()
    coordinates=NTuple{3,Float64}[]
    remaps=Vector{Vector{Int32}}(undef,length(surface_parts))
    for (index,(tag,mesh)) in enumerate(surface_parts)
        remap=Vector{Int32}(undef,nnodes(mesh))
        for node in 1:nnodes(mesh)
            key=_model_projection_bits(@view mesh.coords[:,node])
            key=get(slave_nodes,key,key)
            mapped=get(lookup,key,Int32(0))
            if mapped==0
                mapped=Int32(length(coordinates)+1)
                lookup[key]=mapped
                push!(coordinates,reinterpret.(Float64,key))
            end
            remap[node]=mapped
        end
        remaps[index]=remap
    end
    subs=[model_to_mixed(m,mesh,tag;
          external_curves=setdiff(included_curves,part_curves[index]))
          for (index,(tag,mesh)) in enumerate(surface_parts)]
    # A coincident embedded endpoint is a distinct Point in the projected
    # Line blocks. Share such appended rows by Point identity across parts.
    extra_points=Dict{Int32,Int32}()
    for (index,sub) in enumerate(subs)
        remap=remaps[index]
        for row in length(remap)+1:nnodes(sub)
            point=sub.entity_data.node_entities[row][2]
            mapped=get!(extra_points,point) do
                push!(coordinates,ntuple(axis->sub.coords[axis,row],3))
                Int32(length(coordinates))
            end
            push!(remap,mapped)
        end
    end
    total_nodes=length(coordinates)
    merged_coords=Matrix{Float64}(undef,3,total_nodes)
    for (index,(x,y,z)) in enumerate(coordinates)
        merged_coords[1,index]=x;merged_coords[2,index]=y;merged_coords[3,index]=z
    end

    # Merged cells: shared corner points and boundary curves appear in both
    # part projections — upstream serializes each entity's cells once.
    cell_lists=Dict{Int,Vector{Tuple{Vector{Int32},Int32,Int32}}}()
    type_order=Int[]
    seen=Set{Tuple{Int,NTuple{4,Int32}}}()
    for (part,sub) in enumerate(subs)
        data=sub.entity_data;remap=remaps[part]
        for (block_index,block) in enumerate(sub.blocks)
            block isa ElementBlock || throw(ErrorException(
                "$caller: unexpected element block in surface projection"))
            entities=data.block_entities[block_index]
            for column in axes(block.nodes,2)
                mapped=Int32[remap[block.nodes[slot,column]]
                             for slot in axes(block.nodes,1)]
                sorted=sort(mapped)
                key=(block.msh,ntuple(
                    slot->slot<=length(sorted) ? sorted[slot] : Int32(0),4))
                key in seen && continue
                push!(seen,key)
                list=get!(cell_lists,block.msh) do
                    push!(type_order,block.msh)
                    Tuple{Vector{Int32},Int32,Int32}[]
                end
                push!(list,(mapped,block.tags[column],entities[column]))
            end
        end
    end
    blocks=ElementBlock[]
    block_entities=Vector{Int32}[]
    for msh_type in sort!(type_order)
        list=cell_lists[msh_type]
        width=length(first(list)[1])
        matrix=Matrix{Int32}(undef,width,length(list))
        physical=Vector{Int32}(undef,length(list))
        entities=Vector{Int32}(undef,length(list))
        for (column,(nodes,phys,entity)) in enumerate(list)
            matrix[:,column]=nodes
            physical[column]=phys;entities[column]=entity
        end
        push!(blocks,ElementBlock(msh_type,matrix,physical))
        push!(block_entities,entities)
    end

    # Node ownership: the lower-dimension entity wins, like the per-surface
    # projection — equal-dimension disagreements mean a real conflict.
    node_entities=fill((typemax(Int),Int32(0)),total_nodes)
    for (part,sub) in enumerate(subs)
        remap=remaps[part]
        for (column,owner) in enumerate(sub.entity_data.node_entities)
            node=Int(remap[column]);current=node_entities[node]
            if owner[1]<current[1]
                node_entities[node]=owner
            elseif owner[1]==current[1] && owner!=current
                labels=("Point","Curve","Surface","Volume")
                throw(ArgumentError(
                    "$caller: mesh node $node is classified to both " *
                    "$(labels[current[1]+1])[$(current[2])] and " *
                    "$(labels[owner[1]+1])[$(owner[2])]"))
            end
        end
    end
    any(owner->owner[1]==typemax(Int),node_entities) && throw(ErrorException(
        "$caller: internal merge left an unclassified node"))

    entities=Dict{Tuple{Int,Int},MixedEntity}()
    names=Dict{Tuple{Int,Int},String}()
    node_parametric=Union{Nothing,NodeParameter}[
        nothing for _ in 1:total_nodes]
    links=MixedPeriodicLink[]
    for (part,sub) in enumerate(subs)
        data=sub.entity_data;remap=remaps[part]
        for (key,entity) in pairs(data.entities)
            haskey(entities,key) || (entities[key]=entity)
        end
        for (key,name) in pairs(sub.physical_names)
            haskey(names,key) || (names[key]=name)
        end
        for (column,value) in enumerate(data.node_parametric)
            value===nothing && continue
            node_parametric[Int(remap[column])]=value
        end
    end

    # The parts' own periodic links are not merged: a vertex shared by two
    # parts takes one master (the relation installed last on it), and each
    # relation serializes once, so every link is emitted here.
    if !isempty(surface_constraints) || !isempty(curve_relations)
        # Each part's dim-2 cells in merged node numbering — the triangles of
        # a simplex part, the triangle and quadrangle blocks of a recombined
        # one — for the surface maps; the merged carrier holds coordinates.
        surface_cells=Dict{Int,_ModelProjectionSurfaceCells}()
        surface_nodes=Dict{Int,Set{Int32}}()
        for (index,(tag,mesh)) in enumerate(surface_parts)
            remap=remaps[index]
            triangles=NTuple{3,Int32}[];quadrangles=NTuple{4,Int32}[]
            nodes=Set{Int32}()
            for (msh,connectivity) in _surface_dim2_blocks(mesh)
                width=size(connectivity,1)
                (msh in (2,3) && width==msh_num_nodes(msh)) ||
                    throw(ArgumentError(
                        "$caller: periodic Surface[$tag] part has MSH $msh " *
                        "cells; only linear triangles and quadrangles map"))
                for cell in axes(connectivity,2), slot in 1:width
                    push!(nodes,remap[connectivity[slot,cell]])
                end
                if width==3
                    for cell in axes(connectivity,2)
                        push!(triangles,
                            ntuple(slot->remap[connectivity[slot,cell]],Val(3)))
                    end
                else
                    for cell in axes(connectivity,2)
                        push!(quadrangles,
                            ntuple(slot->remap[connectivity[slot,cell]],Val(4)))
                    end
                end
            end
            surface_cells[tag]=(triangles,quadrangles);surface_nodes[tag]=nodes
        end
        merged_mesh=Mesh(merged_coords)
        tolerance=max(1e-12,maximum(
            (constraint.atol for constraint in Iterators.flatten(
                (surface_constraints,curve_relations))),init=0.0))
        point_nodes=Dict{Int,Int32}()
        curve_entries=Dict{Int,Vector{Tuple{Float64,Int}}}()
        # Classification runs on each part's own mesh — identical inputs to the
        # per-surface projection — and remaps node indices into merged space.
        for (index,(tag,mesh)) in enumerate(surface_parts)
            remap=remaps[index]
            boundary,boundary_edges=_surface_boundary_topology(mesh,caller)
            mesh_edges=_model_projection_triangle_edges(mesh)
            boundary_curve_tags=_model_projection_surface_curves(m,tag)
            _,embedded_curve_tags=_model_surface_embedding_tags(m,tag,caller)
            owned=_curve_owned_coordinates(
                m,vcat(boundary_curve_tags,embedded_curve_tags),caller)
            for curve in vcat(boundary_curve_tags,embedded_curve_tags)
                haskey(curve_entries,curve) && continue
                entries_list=if curve in boundary_curve_tags
                    try
                        first(_curve_parameter_nodes(
                            m,mesh,curve,
                            _curve_chain_eligible(mesh,boundary,owned,curve),
                            boundary_edges,tolerance,caller))
                    catch err
                        err isa InterruptException && rethrow()
                        err isa ArgumentError && rethrow()
                        throw(ArgumentError(
                            "$caller: merged mesh does not represent " *
                            "Curve[$curve] — " * sprint(showerror,err)))
                    end
                else
                    _model_projection_embedded_curve_nodes(
                        m,mesh,curve,mesh_edges,tolerance,caller;owned=owned)
                end
                remapped=Tuple{Float64,Int}[
                    (param,Int(remap[node])) for (param,node) in entries_list]
                curve_entries[curve]=remapped
                start_point,stop_point=m.curves[curve]
                point_nodes[start_point]=Int32(remapped[1][2])
                # A closed curve's last entry is interior: its chain wraps
                # back to the single Point at `remapped[1]`.
                start_point==stop_point ||
                    (point_nodes[stop_point]=Int32(remapped[end][2]))
            end
        end
        append!(links,_model_projection_periodic_surface_links(
            m,merged_mesh,surface_constraints,point_nodes,curve_entries,
            surface_nodes,caller;curves=included_curves,
            surface_cells=surface_cells))
    end

    data=Elements._native_mixed_entity_data(
        entities;node_entities=node_entities,node_parametric=node_parametric,
        external_node_tags=UInt64.(1:total_nodes),
        block_entities=block_entities,
        external_element_tags=_model_projection_external_elements(blocks))
    output=MixedMesh(
        merged_coords,blocks;physical_names=names,entity_data=data,
        elementary_entities=block_entities,periodic_links=links)
    output_diagnostic=validate(output)
    output_diagnostic.ok || throw(ErrorException(
        "$caller: invalid projected mixed mesh — " *
        join(output_diagnostic.messages,"; ")))
    return output
end

# Classify the tet-mesh nodes a non-`Line` curve occupies. Three admission
# channels mirror the realized chain: stored-parameter nodes bitwise (the
# volume seeds and boundary parts evaluate the same coordinates), link-
# interior subdivision vertices on each straight chord (recovery splits a
# link into several tet edges — upstream emits the subdivided elements as
# the embedded curve's mesh), and `model_closest_point`-projected nodes at
# the projector's tolerance (caller-supplied meshes may carry the curve at
# a different sampling). Consecutive sorted entries must be tet-edge
# adjacent, so foreign nodes admitted by tolerance surface immediately.
function _model_projection_tet_curve_nodes_curved(
        m::GeoModel,mesh,curve::Int,tet_edges,eligible,
        atol::Float64,caller::AbstractString;
        edges=tet_edges)
    a,b=m.curves[curve];p=m.points[a];q=m.points[b]
    t0,t1=_model_curve_param_bounds(m,curve,caller)
    span=t1-t0
    (isfinite(span) && span>0) || throw(ArgumentError(
        "$caller: Curve[$curve] has an unusable parameter range"))
    scale=max(1.0,hypot(p[1],p[2],p[3]),hypot(q[1],q[2],q[3]))
    points=NTuple{3,Float64}[]
    link_params=Float64[]
    params=get(m.curve_params,curve,nothing)
    if params===nothing || isempty(params)
        params=[t0,t1]
    end
    for u in params
        point=_periodic_curve_point(m,curve,u,caller)
        all(isfinite,point) || throw(ArgumentError(
            "$caller: Curve[$curve] evaluation is not " *
            "Float64-representable"))
        scale=max(scale,abs(point[1]),abs(point[2]),abs(point[3]))
        push!(points,point);push!(link_params,u)
    end
    closed=a==b
    if closed && length(points)>1 && link_params[end]>=t1
        # A closed stored discretization can keep the duplicated hi endpoint;
        # the realized loop closes through the shared vertex instead.
        pop!(points);pop!(link_params)
    end
    # Endpoints weld to the model vertices like the emitting paths do. A
    # closed curve's last stored parameter is interior — the loop closes
    # through a wraparound link back to the shared vertex.
    points[1]=p
    closed || (points[end]=q)
    geometric_tolerance=max(atol,128eps(Float64)*scale)
    link_tolerance=max(1e-9,geometric_tolerance)
    nlinks=closed ? length(points) : length(points)-1
    # Each stored link is realized as a straight-chord edge chain. The BFS
    # corridor path is the chain itself — vertices seeded off the corridor
    # (near-duplicate Steiner nodes, foreign-corridor strays) are simply not
    # on it, matching upstream's per-element chord constraint.
    entries=Tuple{Float64,Int}[]
    @inbounds for i in 1:nlinks
        j=closed && i==length(points) ? 1 : i+1
        P=points[i];Q=points[j]
        vx=Q[1]-P[1];vy=Q[2]-P[2];vz=Q[3]-P[3]
        L2=muladd(vx,vx,muladd(vy,vy,vz*vz))
        L2>0 || continue
        u_i=link_params[i];u_j=j==1 ? t1 : link_params[j]
        chain=_segment_chain3(mesh,P,Q,edges;
                              atol=link_tolerance,eligible=eligible)
        chain===nothing && throw(ErrorException(
            "$caller: Curve[$curve] nodes do not form a mesh-edge chain"))
        isempty(entries) && push!(entries,(u_i,Int(chain[1])))
        # Interior members interpolate the link's parameter span over the
        # chord; the far endpoint keeps its stored parameter. A closed
        # loop's closing endpoint is the shared start vertex — already the
        # first entry — so its link stops one member short.
        for k in 2:length(chain)
            (closed && i==nlinks && k==length(chain)) && break
            node=Int(chain[k])
            u=k==length(chain) ? u_j :
                u_i+(((mesh.coords[1,node]-P[1])*vx+
                      (mesh.coords[2,node]-P[2])*vy+
                      (mesh.coords[3,node]-P[3])*vz)/L2)*(u_j-u_i)
            push!(entries,(u,node))
        end
    end
    length(entries)>=2 || throw(ErrorException(
        "$caller: Curve[$curve] is not represented by a two-node mesh-edge chain"))
    return entries
end

function _model_projection_tet_curve_nodes(
    m::GeoModel,mesh,curve::Int,tet_edges,
    caller::AbstractString;
    owned::Union{Nothing,Dict{NTuple{3,Float64},Set{Int}}}=nothing,
    edges=tet_edges)
    if _curve_type(m,curve)!==:line
        first_pass=owned===nothing ? trues(nnodes(mesh)) :
            _curve_chain_eligible(mesh,trues(nnodes(mesh)),owned,curve)
        try
            return _model_projection_tet_curve_nodes_curved(
                m,mesh,curve,tet_edges,first_pass,1e-12,caller;edges=edges)
        catch err
            err isa InterruptException && rethrow()
            (err isa ArgumentError || err isa ErrorException) || rethrow()
            eligible,masked=_periodic_curve_eligible_nodes(m,mesh,curve)
            masked || rethrow()
            owned===nothing ||
                (eligible=_curve_chain_eligible(mesh,eligible,owned,curve))
            return _model_projection_tet_curve_nodes_curved(
                m,mesh,curve,tet_edges,eligible,1e-12,caller;edges=edges)
        end
    end
    start_point,stop_point=m.curves[curve]
    first_coordinate=m.points[start_point]
    last_coordinate=m.points[stop_point]
    vx=last_coordinate[1]-first_coordinate[1]
    vy=last_coordinate[2]-first_coordinate[2]
    vz=last_coordinate[3]-first_coordinate[3]
    length2=muladd(vx,vx,muladd(vy,vy,vz*vz))
    (isfinite(length2) && length2>0) || throw(ArgumentError(
        "$caller: Curve[$curve] has an unusable length"))
    length1=sqrt(length2)
    scale=max(1.0,hypot(first_coordinate...),hypot(last_coordinate...))
    geometric_tolerance=max(1e-12,128eps(Float64)*scale)
    # The chord's realized tet-edge path is the chain — corridor vertices
    # that are not on it (near-duplicate Steiner nodes, foreign strays) are
    # simply skipped, matching upstream's per-element chord constraint.
    eligible=owned===nothing ? nothing :
        _curve_chain_eligible(mesh,trues(nnodes(mesh)),owned,curve)
    chain=_segment_chain3(mesh,first_coordinate,last_coordinate,edges;
                          atol=max(geometric_tolerance,1e-9),
                          eligible=eligible)
    chain===nothing && throw(ArgumentError(
        "$caller: Curve[$curve] nodes do not form a tetrahedron-edge chain"))
    entries=Tuple{Float64,Int}[]
    push!(entries,(0.0,Int(chain[1])))
    @inbounds for k in 2:length(chain)
        node=Int(chain[k])
        parameter=k==length(chain) ? 1.0 :
            clamp(muladd(mesh.coords[1,node]-first_coordinate[1],vx,
                  muladd(mesh.coords[2,node]-first_coordinate[2],vy,
                         (mesh.coords[3,node]-first_coordinate[3])*vz))/length2,
                  0.0,1.0)
        push!(entries,(parameter,node))
    end
    length(entries)>=2 || throw(ArgumentError(
        "$caller: Curve[$curve] is not represented by two mesh nodes"))
    return entries
end

@inline function _model_projection_face_key(face::NTuple{3,Int32})
    first_node,second_node,third_node=face
    first_node>second_node &&
        ((first_node,second_node)=(second_node,first_node))
    second_node>third_node &&
        ((second_node,third_node)=(third_node,second_node))
    first_node>second_node &&
        ((first_node,second_node)=(second_node,first_node))
    return (first_node,second_node,third_node)
end

@inline function _model_projection_face_key(face::NTuple{4,Int32})
    a,b,c,d=face
    a>b && ((a,b)=(b,a)); c>d && ((c,d)=(d,c))
    a>c && ((a,c)=(c,a)); b>d && ((b,d)=(d,b))
    b>c && ((b,c)=(c,b))
    return (a,b,c,d)
end

@inline _model_projection_coordinate_key(value::Float64)=
    value==0 ? 0.0 : value

# The coordinate-axis plane record for one planar surface: `axes` are the two
# kept coordinates of the nondegenerate projection `_model_surface_projection`
# selects, `k` is the dropped axis, `anchor` a boundary point on the plane and
# `normal` the unnormalized plane normal (its `k` component is nonzero because
# the projected anchor triangle is nondegenerate). `norm` is |normal|, used to
# turn dot products into absolute signed distances.
# `allow_ruled` admits `:ruled`/`:tric` surface-filling records for meshing
# paths: Gmsh's translational `Extrude` types every lateral `Surface`, and a
# ruled patch whose boundary certifies planar is planar in fact. Every
# boundary point is offset-checked while the PSLG is built, so a genuinely
# non-planar ruled boundary still fails explicitly there.
# Evaluated samples for native (non-OCC, non-`Line`) boundary curves — the
# analogue of `_occ_surface_samples` for built-in arcs and splines. Returns
# (coordinates, stand-in point tags) pairs; the stand-in tag is the curve's
# first endpoint like the OCC helper uses.
function _native_curve_plane_samples(m::GeoModel,surface::Int,
                                     caller::AbstractString)
    samples=NTuple{3,Float64}[]
    tags=Int[]
    for loop in m.surfaces[surface], signed in m.loops[loop]
        curve=abs(signed)
        _curve_type(m,curve)===:line && continue
        _occ_geometry_checked(m,curve,caller)!==nothing && continue
        t0,t1=_model_curve_param_bounds(m,curve,caller)
        a,_=m.curves[curve]
        for k in 0:2
            push!(samples,_model_curve_point(
                m,curve,t0+(t1-t0)*(k/3),caller))
            push!(tags,a)
        end
    end
    return samples,tags
end

function _model_surface_plane(m::GeoModel,surface::Int,caller::AbstractString;
                              allow_ruled::Bool=false)
    haskey(m.surfaces,surface) || throw(ArgumentError(
        "$caller: unknown Surface[$surface]"))
    kind=_surface_type(m,surface)
    if kind!=:plane && !(allow_ruled && kind in (:ruled,:tric))
        _model_require_plane_surface(m,surface,caller,"plane geometry")
    end
    point_tags=Int[]
    for loop in m.surfaces[surface]
        haskey(m.loops,loop) || throw(ArgumentError(
            "$caller: Surface[$surface] references unknown Loop[$loop]"))
        for signed_curve in m.loops[loop]
            curve=abs(signed_curve)
            haskey(m.curves,curve) || throw(ArgumentError(
                "$caller: Loop[$loop] references unknown Curve[$curve]"))
            a,b=m.curves[curve]
            # Arc control points join the fit: the exact coplanarity check then
            # certifies the whole arc lies in the surface's plane.
            for point in Iterators.flatten(
                    ((a,b),get(m.curve_control_points,curve,Int[])))
                haskey(m.points,point) || throw(ArgumentError(
                    "$caller: Curve[$curve] references unknown Point[$point]"))
                push!(point_tags,point)
            end
        end
    end
    unique!(point_tags)
    coordinates=NTuple{3,Float64}[m.points[point] for point in point_tags]
    # An OCC circle edge collapses to a single endpoint; evaluated rim samples
    # stand in for the missing vertices so a cap bounded by one closed circle
    # still yields three non-collinear plane points.
    occ_samples,occ_sample_tags=_occ_surface_samples(m,surface,caller)
    append!(point_tags,occ_sample_tags)
    append!(coordinates,occ_samples)
    anchor,second,third,axes=try
        _model_surface_projection(coordinates,point_tags,surface,caller)
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        # A loop of one closed curve — a full-circle disk, say — declares too
        # few distinct points to fit a plane. Retry with evaluated on-curve
        # samples (guaranteed coplanar modulo evaluator noise); a genuinely
        # non-planar or collinear boundary rethrows unchanged.
        native_samples,native_sample_tags=_native_curve_plane_samples(
            m,surface,caller)
        isempty(native_samples) && rethrow()
        append!(point_tags,native_sample_tags)
        append!(coordinates,native_samples)
        _model_surface_projection(coordinates,point_tags,surface,caller)
    end
    u=(second[1]-anchor[1],second[2]-anchor[2],second[3]-anchor[3])
    v=(third[1]-anchor[1],third[2]-anchor[2],third[3]-anchor[3])
    normal=(u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],u[1]*v[2]-u[2]*v[1])
    k=axes==(1,2) ? 3 : axes==(1,3) ? 2 : 1
    magnitude=sqrt(normal[1]^2+normal[2]^2+normal[3]^2)
    if !(0<magnitude<Inf) || iszero(normal[k])
        # The exact projection proved this component nonzero. Recover its
        # direction when forming or squaring the cross product lost it.
        a=Rational{BigInt}.(anchor)
        x=Rational{BigInt}.(second).-a
        y=Rational{BigInt}.(third).-a
        n=(x[2]*y[3]-x[3]*y[2],x[3]*y[1]-x[1]*y[3],x[1]*y[2]-x[2]*y[1])
        normal=Float64.(n./maximum(abs,n))
        magnitude=hypot(normal...)
    end
    return (axes=axes,k=k,anchor=anchor,normal=normal,
            norm=magnitude)
end

# `GFace::computeMeanPlane`'s planar fast path (GFace.cpp 569-631) — the
# parametrization a builtin `Plane Surface` reports through
# `parFromPoint`/`point`: every boundary edge contributes the points at
# 1/3 and 2/3 of its own parameter range (in the edge's forward
# direction, unsigned); the first cross product `pts[1]-pts[0]` ×
# `pts[i]-pts[0]` whose norm clears `sqrt(geom.tolerance)·lc` (1e-4·lc
# upstream) fixes the plane normal `res`; the tangent frame is
# `t1 = norm(res×e)`, `t2 = norm(t1×res)` with `e` the first coordinate
# axis whose `res` component is exactly zero; `res[3] = pts[0]·res` and
# the origin projects `d` onto the dominant-|coefficient| axis
# (`fillMeanPlane`). `prodve`/`norme`/`crossprod` arithmetic is kept in
# upstream's operation order so BL strip coordinates round identically.
# Returns `(origin, t1, t2)` or `nothing` when the fast path cannot run
# (collinear samples, missing parametrization) — upstream then falls back
# to the SVD mean plane, which we do not reproduce here.
function _model_surface_meanplane_frame(m::GeoModel,surface::Int,
                                        caller::AbstractString)
    pts=NTuple{3,Float64}[]
    for loop in m.surfaces[surface]
        haskey(m.loops,loop) || throw(ArgumentError(
            "$caller: Surface[$surface] references unknown Loop[$loop]"))
        for signed in m.loops[loop]
            curve=abs(signed)
            haskey(m.curves,curve) || return nothing
            t0,t1=try
                _model_curve_param_bounds(m,curve,caller)
            catch err
                err isa InterruptException && rethrow()
                return nothing
            end
            p1=try
                _model_curve_point(m,curve,
                                   t0+0.333*(t1-t0),caller)
            catch err
                err isa InterruptException && rethrow()
                return nothing
            end
            p2=try
                _model_curve_point(m,curve,
                                   t0+0.666*(t1-t0),caller)
            catch err
                err isa InterruptException && rethrow()
                return nothing
            end
            push!(pts,(Float64(p1[1]),Float64(p1[2]),Float64(p1[3])))
            push!(pts,(Float64(p2[1]),Float64(p2[2]),Float64(p2[3])))
        end
    end
    length(pts)>=3 || return nothing
    all(p->all(isfinite,p),pts) || return nothing
    # `CTX::lc` — the model bounding-box diagonal used by the collinearity
    # threshold.
    xmin=ymin=zmin=Inf; xmax=ymax=zmax=-Inf
    for (_,p) in m.points
        xmin=min(xmin,p[1]);xmax=max(xmax,p[1])
        ymin=min(ymin,p[2]);ymax=max(ymax,p[2])
        zmin=min(zmin,p[3]);zmax=max(zmax,p[3])
    end
    lc=sqrt((xmax-xmin)^2+(ymax-ymin)^2+(zmax-zmin)^2)
    lc>0 && isfinite(lc) || (lc=1.0)
    d01=(pts[2][1]-pts[1][1],pts[2][2]-pts[1][2],pts[2][3]-pts[1][3])
    res=nothing
    thresh=sqrt(1e-8)*lc
    for i in 3:length(pts)
        d0i=(pts[i][1]-pts[1][1],pts[i][2]-pts[1][2],pts[i][3]-pts[1][3])
        # `SVector3::crossprod` component order.
        n=(d01[2]*d0i[3]-d0i[2]*d01[3],
           -(d01[1]*d0i[3]-d0i[1]*d01[3]),
           d01[1]*d0i[2]-d0i[1]*d01[2])
        sqrt(n[1]*n[1]+n[2]*n[2]+n[3]*n[3])>thresh || continue
        res=n; break
    end
    res===nothing && return nothing
    ex=res[1]==0.0 ? (1.0,0.0,0.0) :
       res[2]==0.0 ? (0.0,1.0,0.0) : (0.0,0.0,1.0)
    t1=_mp_prodve_unit(res,ex)
    t1===nothing && return nothing
    t2=_mp_prodve_unit(t1,res)
    t2===nothing && return nothing
    d=pts[1][1]*res[1]+pts[1][2]*res[2]+pts[1][3]*res[3]
    a,b,c=res
    origin=if abs(a)>=abs(b) && abs(a)>=abs(c)
        (d/a,0.0,0.0)
    elseif abs(b)>=abs(a) && abs(b)>=abs(c)
        (0.0,d/b,0.0)
    else
        (0.0,0.0,d/c)
    end
    all(isfinite,origin) || return nothing
    return (origin,t1,t2)
end

# `prodve` (Numeric.h): `c = a×b` with upstream's component expressions —
# c0 = a1·b2 − a2·b1, c1 = −a0·b2 + a2·b0, c2 = a0·b1 − a1·b0 — then
# `norme`: components scale by `1/sqrt(Σ squares)`.
function _mp_prodve_unit(a,b)
    c=(a[2]*b[3]-a[3]*b[2],
       -a[1]*b[3]+a[3]*b[1],
       a[1]*b[2]-a[2]*b[1])
    mod=sqrt(c[1]*c[1]+c[2]*c[2]+c[3]*c[3])
    mod==0.0 && return nothing
    inv=1.0/mod
    return (c[1]*inv,c[2]*inv,c[3]*inv)
end

# Ordinary-fill plane admission shared by `mesh_model_surface`'s early gate
# and the surface-once fallback: a declared ruled/tric patch whose boundary
# cannot be coplanar is admissible (it routes to the parameter-domain ruled
# fill, matching upstream's `RuledSurface` GFace triangulation); every other
# plane-fit failure — unknown entities, degenerate loops, collinear wires —
# still reports through the planar-surface contract.
function _model_surface_plane_admission(m::GeoModel,t::Int,caller)
    ruled=_surface_type(m,t) in (:ruled,:tric)
    try
        return _model_surface_plane(m,t,caller;allow_ruled=true)
    catch err
        err isa InterruptException && rethrow()
        (ruled && err isa ArgumentError &&
         occursin("not coplanar with",err.msg)) || rethrow()
        return nothing
    end
end

# Signed distance from `point` to `plane`, in absolute units. On an axis plane
# this reduces to the single dropped-coordinate difference the historical z=0
# checks measured.
@inline function _plane_offset(plane,point::NTuple{3,Float64})
    n=plane.normal;a=plane.anchor
    return (n[1]*(point[1]-a[1])+n[2]*(point[2]-a[2])+
            n[3]*(point[3]-a[3]))/plane.norm
end

# The dropped-axis coordinate of the on-plane point whose kept coordinates are
# `(u, v)` — the exact plane-equation solve. For axis planes the normal's kept
# components vanish and this returns `anchor[k]` bitwise.
@inline function _plane_dropped_coordinate(plane,u::Float64,v::Float64)
    n=plane.normal;a=plane.anchor;ax=plane.axes
    return a[plane.k]-(n[ax[1]]*(u-a[ax[1]])+n[ax[2]]*(v-a[ax[2]]))/n[plane.k]
end

function _model_surface_projection(
    coordinates::Vector{NTuple{3,Float64}},point_tags::Vector{Int},
    surface::Int,caller::AbstractString)
    length(coordinates)>=3 || throw(ArgumentError(
        "$caller: Surface[$surface] needs at least three points"))
    # Canonicalize mantissa dust before the exact predicates. Boolean
    # materialization snaps vertex stores to fifteen significant digits
    # (`_model_occ_snap_coord`), but evaluated boundary samples keep their
    # record arithmetic — the same rim lands ~ulp off the snapped vertex,
    # and the exact orient3 certificate compares unlike quantities.
    # Running varying components through the same canonicalization makes
    # the predicate decide geometry, not evaluation dust; non-planar
    # boundaries still fail at any meaningful offset. Keep exactly constant
    # components fixed: rounding their common value can translate a plane
    # at large coordinate offsets.
    # An exactly axis-aligned plane needs no noise removal. Rounding the
    # other two coordinates can erase the only nonzero projected area.
    any(axis->all(p->p[axis]==coordinates[1][axis],coordinates),1:3) &&
        return _model_surface_projection_basis(
            coordinates,point_tags,surface,caller)
    # Snapping to 15 significant digits removes OCC evaluation noise, but far
    # from the origin (|x| near 2^51) it merges distinct representable
    # coordinates; an axis the snap would merge keeps its exact values.
    merges=ntuple(3) do axis
        length(unique(c[axis] for c in coordinates))!=
            length(unique(_model_occ_snap_coord(c[axis]) for c in coordinates))
    end
    snapped=NTuple{3,Float64}[
        ntuple(axis->merges[axis] ? c[axis] : _model_occ_snap_coord(c[axis]),3)
        for c in coordinates]
    return _model_surface_projection_basis(snapped,point_tags,surface,caller,coordinates)
end

function _model_surface_projection_basis(coordinates,point_tags,surface,caller,original=nothing)
    anchor=coordinates[1]
    # The second plane point must be geometrically distinct from the anchor:
    # an evaluated rim sample of a closed circle edge lands a few ulps off
    # the edge's own vertex on an oblique plane, and a basis vector made of
    # that rounding noise spans no plane at all. Skip such near-duplicates
    # (relative to the boundary's extent); exact input keeps its first
    # distinct point.
    spread=0.0
    for coordinate in coordinates
        spread=max(spread,abs(coordinate[1]-anchor[1]),
                   abs(coordinate[2]-anchor[2]),abs(coordinate[3]-anchor[3]))
    end
    threshold=isfinite(spread) ? 1e-9*spread : 0.0
    second_index=findfirst(@view coordinates[2:end]) do point
        max(abs(point[1]-anchor[1]),abs(point[2]-anchor[2]),
            abs(point[3]-anchor[3]))>threshold
    end
    second_index===nothing && throw(ArgumentError(
        "$caller: Surface[$surface] has only one distinct coordinate"))
    second_index+=1
    second=coordinates[second_index]
    projection=nothing
    plane_third=nothing
    # Choose the best-conditioned coordinate-plane projection: among axis
    # pairs where the exact predicate proves non-collinearity, keep the one
    # with the largest projected anchor-second-candidate area. The first
    # nonzero pair is not enough — a plane rotated through transcendental
    # angles leaves ~ulp-sized noise along its normal axis, which still reads
    # as "nonzero" yet collapses distinct corners to the same (u,v) key.
    best_area=0.0
    for candidate in coordinates
        for axes in ((1,2),(1,3),(2,3))
            pa=(anchor[axes[1]],anchor[axes[2]])
            pb=(second[axes[1]],second[axes[2]])
            pc=(candidate[axes[1]],candidate[axes[2]])
            orient2(pa,pb,pc)!=0 || continue
            area=abs((pa[1]-pc[1])*(pb[2]-pc[2])-(pa[2]-pc[2])*(pb[1]-pc[1]))
            if area==0.0 || !isfinite(area)
                # Exact orientation already established a nonzero area;
                # preserve its magnitude when products underflow or overflow.
                ra=Rational{BigInt}.(pa);rb=Rational{BigInt}.(pb)
                rc=Rational{BigInt}.(pc)
                area=abs((ra[1]-rc[1])*(rb[2]-rc[2])-
                         (ra[2]-rc[2])*(rb[1]-rc[1]))
            end
            area>best_area || continue
            best_area=area
            projection=axes
            plane_third=candidate
        end
    end
    if projection===nothing
        original===nothing || return _model_surface_projection_basis(
            original,point_tags,surface,caller)
        throw(ArgumentError("$caller: Surface[$surface] points are collinear"))
    end
    third=plane_third::NTuple{3,Float64}
    # The exact predicate certifies dyadically coplanar input. A plane that
    # went through a rotation, an oblique axis or a trigonometric sector
    # angle (a rotated box, the cap of a tilted cylinder, a Boolean vertex
    # inherited from a sphere pole) carries rounding noise of a few ulps of
    # its coordinates on every vertex, which no canonicalization removes;
    # such a point is still on the plane. Admit an offset within that noise
    # floor, relative to the coordinate magnitude (cancellation far from the
    # origin) and to the boundary's own extent, and keep rejecting genuine
    # warp. The offset is measured against a well-conditioned plane, the
    # widest triple reachable from the anchor, rather than the fit triple.
    # Once one point needs the tolerance, every point is measured against
    # that plane: the widest triple may contain the very point that failed
    # the exact predicate (a corner lifted out of a quadrilateral spans the
    # widest triangle with its diagonal), and it then lies on "its" plane
    # while the remaining corners do not.
    tolerant=nothing
    exact=all(coordinate->orient3(anchor,second,third,coordinate)==0,
              coordinates)
    for (index,coordinate) in pairs(coordinates)
        exact && break
        if tolerant===nothing
            far=anchor;far_distance=0.0;magnitude=0.0;extent=0.0
            for candidate in coordinates
                distance=hypot(candidate[1]-anchor[1],candidate[2]-anchor[2],
                               candidate[3]-anchor[3])
                distance>far_distance && (far=candidate;far_distance=distance)
                magnitude=max(magnitude,abs(candidate[1]),abs(candidate[2]),
                              abs(candidate[3]))
                extent=max(extent,abs(candidate[1]-anchor[1]),
                           abs(candidate[2]-anchor[2]),abs(candidate[3]-anchor[3]))
            end
            u=(far[1]-anchor[1],far[2]-anchor[2],far[3]-anchor[3])
            normal=(0.0,0.0,0.0);normal_length=0.0
            for candidate in coordinates
                v=(candidate[1]-anchor[1],candidate[2]-anchor[2],
                   candidate[3]-anchor[3])
                n=(u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],
                   u[1]*v[2]-u[2]*v[1])
                length_n=hypot(n...)
                length_n>normal_length && (normal=n;normal_length=length_n)
            end
            noise=max(256eps(Float64)*magnitude,1e-11*extent,1e-12*max(1.0,magnitude))
            tolerant=(normal,normal_length,noise)
        end
        normal,normal_length,noise=tolerant
        offset=normal_length>0 && isfinite(normal_length) ?
            abs(normal[1]*(coordinate[1]-anchor[1])+
                normal[2]*(coordinate[2]-anchor[2])+
                normal[3]*(coordinate[3]-anchor[3]))/normal_length : Inf
        (isfinite(offset) && offset<=noise) || throw(ArgumentError(
            "$caller: Point[$(point_tags[index])] is not coplanar with " *
            "Surface[$surface]"))
    end
    return anchor,second,third,projection::Tuple{Int,Int}
end

function _model_planar_surface_mesh(
    m::GeoModel,surface::Int,caller::AbstractString;
    include_embeddings::Bool=true)
    haskey(m.surfaces,surface) || throw(ArgumentError(
        "$caller: unknown Surface[$surface]"))
    point_tags=Int[]
    coordinates=NTuple{3,Float64}[]
    vertex_index=Dict{NTuple{3,Float64},Int}()
    # Vertices deduplicate on coordinates — an evaluated interior sample can
    # coincide with a distinct model point the same weld would merge.
    function add_coordinate!(point::Int,coordinate)
        get!(vertex_index,coordinate) do
            push!(coordinates,coordinate);push!(point_tags,point)
            length(coordinates)
        end
    end
    function add_point_tag!(point::Int)
        haskey(m.points,point) || throw(ArgumentError(
            "$caller: Surface[$surface] references unknown Point[$point]"))
        return add_coordinate!(point,m.points[point])
    end
    segments=Tuple{Int,Int}[]
    for loop in m.surfaces[surface]
        chain,chain_tags,_=_surface_loop_vertex_chain(m,loop,caller)
        length(chain)>=3 || throw(ArgumentError(
            "$caller: Surface[$surface] Loop[$loop] needs at least three points"))
        indices=Int[add_coordinate!(tag,coordinate)
                    for (coordinate,tag) in zip(chain,chain_tags)]
        for index in eachindex(indices)
            i,j=indices[index],indices[mod1(index+1,length(indices))]
            i==j || push!(segments,(i,j))
        end
    end
    internal_segments=Tuple{Int,Int}[]
    if include_embeddings
        embedded_points,embedded_curves=
            _model_surface_embedding_tags(m,surface,caller)
        boundary_curves=Set(_model_projection_surface_curves(m,surface))
        overlap=sort!(collect(intersect(boundary_curves,Set(embedded_curves))))
        isempty(overlap) || throw(ArgumentError(
            "$caller: Surface[$surface] Curve tags $overlap cannot be both " *
            "bounding and embedded"))
        for point in embedded_points
            add_point_tag!(point)
        end
        for curve in embedded_curves
            haskey(m.curves,curve) || throw(ArgumentError(
                "$caller: unknown embedded Curve[$curve]"))
            start_point,stop_point=m.curves[curve]
            ids=Int[add_point_tag!(start_point)]
            if _curve_type(m,curve)!==:line
                for u in _surface_curve_polygon_params(m,curve,caller)
                    push!(ids,add_coordinate!(
                        start_point,
                        _model_curve_point(m,curve,u,caller)))
                end
            end
            push!(ids,add_point_tag!(stop_point))
            for k in 1:(length(ids)-1)
                ids[k]==ids[k+1] ||
                    push!(internal_segments,(ids[k],ids[k+1]))
            end
        end
    end
    _,_,_,projection=_model_surface_projection(
        coordinates,point_tags,surface,caller)
    first_axis,second_axis=projection
    xs=Float64[_model_projection_coordinate_key(point[first_axis])
               for point in coordinates]
    ys=Float64[_model_projection_coordinate_key(point[second_axis])
               for point in coordinates]
    coordinate_map=Dict{Tuple{Float64,Float64},NTuple{3,Float64}}()
    for (index,coordinate) in pairs(coordinates)
        key=(xs[index],ys[index])
        existing=get(coordinate_map,key,nothing)
        (existing===nothing || existing==coordinate) || throw(ArgumentError(
            "$caller: Surface[$surface] projection merges distinct coordinates"))
        coordinate_map[key]=coordinate
    end
    triangulation=constrained_delaunay(
        xs,ys,segments;internal_segments=internal_segments)
    local_mesh=to_mesh(
        triangulation;interior=classify_interior(triangulation))
    ntris(local_mesh)>0 || throw(ArgumentError(
        "$caller: Surface[$surface] has no meshed interior"))
    output_coordinates=Matrix{Float64}(undef,3,nnodes(local_mesh))
    for node in 1:nnodes(local_mesh)
        key=(_model_projection_coordinate_key(local_mesh.coords[1,node]),
             _model_projection_coordinate_key(local_mesh.coords[2,node]))
        coordinate=get(coordinate_map,key,nothing)
        coordinate===nothing && throw(ErrorException(
            "$caller: Surface[$surface] triangulation introduced an " *
            "unmapped coordinate"))
        output_coordinates[:,node].=coordinate
    end
    output=Mesh(output_coordinates;tris=local_mesh.tris)
    diagnostic=validate(output)
    diagnostic.ok || throw(ErrorException(
        "$caller: Surface[$surface] triangulation is invalid — " *
        join(diagnostic.messages,"; ")))
    return output
end

# Model-level automatic sizing shared by the `.geo` executor and the API
# session: union the surface meshes reachable through the `(dim, tag)`
# entity callback and hand them to the native `AutomaticMeshSizeField`.
function _automatic_context_field(m::GeoModel,spec,config,entities,
                                  caller::AbstractString)
    isempty(config.p4est_file) || throw(ArgumentError(
        "$caller: Field[$(spec.tag)].p4estFileToLoad is not supported"))
    surfaces=Mesh[]
    for tag in sort!(collect(keys(m.surfaces)))
        value=entities(2,string(tag))
        value===nothing && throw(ArgumentError(
            "$caller: Field[$(spec.tag)] could not mesh Surface[$tag]"))
        if value isa Mesh
            push!(surfaces,value)
        elseif value isa AbstractVector && all(v->v isa Mesh,value)
            append!(surfaces,value)
        else
            throw(ArgumentError(
                "$caller: Field[$(spec.tag)] Surface[$tag] resolved to " *
                "$(typeof(value)), expected Mesh"))
        end
    end
    isempty(surfaces) && throw(ArgumentError(
        "$caller: Field[$(spec.tag)] kind automaticmeshsizefield requires " *
        "at least one model surface"))
    return AutomaticMeshSizeField(surfaces;
        n_nodes_per_circle=config.points_per_circle,
        n_points_per_gap=config.points_per_gap,
        hmin=config.hmin>=0 ? config.hmin : nothing,
        hmax=config.hmax>=0 ? config.hmax : nothing,
        hbulk=config.hbulk>=0 ? config.hbulk : nothing,
        gradation=config.gradation,smoothing=config.smoothing,
        features=config.features)
end

# Upstream `AttractorAnisoCurveField::update`: `Sampling` points per listed
# curve at equal parameter steps over `parBounds(0)`, each with its normalized
# first derivative; unknown curves are skipped. Shared by the `.geo` executor
# and the API session.
function _attractor_aniso_curve_context_field(m::GeoModel,spec,config,
                                              caller::AbstractString)
    points=NTuple{3,Float64}[];tangents=NTuple{3,Float64}[]
    n=config.sampling
    for tag in config.curves
        haskey(m.curves,tag) || continue
        low,high=model_parametrization_bounds(m,1,tag)
        ts=[low[1]+(n==1 ? 0.0 : i/(n-1))*(high[1]-low[1]) for i in 0:n-1]
        xyz=model_value(m,1,tag,ts)
        der=model_derivative(m,1,tag,ts)
        for i in 1:n
            push!(points,(xyz[3i-2],xyz[3i-1],xyz[3i]))
            d=(der[3i-2],der[3i-1],der[3i]);l=hypot(d...)
            push!(tangents,l>0 ? d./l : d)
        end
    end
    isempty(points) && throw(ArgumentError(
        "$caller: Field[$(spec.tag)] AttractorAnisoCurve samples no curves"))
    return AttractorAnisoCurveField(points,tangents;
        dist_min=config.dist_min,dist_max=config.dist_max,
        size_min_tangent=config.size_min_tangent,
        size_max_tangent=config.size_max_tangent,
        size_min_normal=config.size_min_normal,
        size_max_normal=config.size_max_normal)
end

# Upstream `ExtendField` reads the boundary mesh when the first surface is
# meshed (`recomputeCurves`: one sample per mesh line of each listed curve,
# barycentre and length). The field is built before any curve is meshed, so
# the samples are collected from the model's curve meshes on the first
# surface query; earlier (dim 0/1) and entity-free queries return MAX_LC.
# A listed curve the model holds no mesh for yet (the generation pipeline
# keeps its curve product outside the model) is discretized with the
# caller's 1-D options (`mesh1d`, a thunk), the same `meshGEdge` run.
mutable struct _ModelExtendField <: AbstractSizeField
    m::GeoModel
    curves::Vector{Int}
    config::Any
    global_factor::Float64
    caller::String
    mesh1d::Any
    field::Union{Nothing,ExtendField}
    surfaces::Vector{Int}
    surface_field::Union{Nothing,ExtendField}
end

# Upstream `recomputeSurfaces` (first volume query): one sample per triangle
# of each listed surface, its barycentre and the mean of its three edge
# lengths, read from the surface product of the pass that meshes the volume
# (`mesh_model_volume` leaves it in task-local storage), or else from the
# model's mesh.
function _model_extend_surface_samples!(f::_ModelExtendField)
    f.surface_field===nothing || return f.surface_field
    seeds=NTuple{3,Float64}[];sizes=Float64[]
    input=get(task_local_storage(),:tessella_volume_mesh_input,nothing)
    authority=input===nothing ? f.m.meshing.mesh_authority : input
    mesh=authority===nothing || !hasproperty(authority,:mesh) ? nothing : authority.mesh
    listed=Set(f.surfaces)
    if mesh isa Elements.MixedMesh && mesh.entity_data!==nothing
        data=mesh.entity_data;x=mesh.coords
        for (bi,block) in enumerate(mesh.blocks)
            block isa ElementBlock && Elements.msh_family(block.msh)===:tri || continue
            owners=data.block_entities[bi]
            for j in axes(block.nodes,2)
                Int(owners[j]) in listed || continue
                a=block.nodes[1,j];b=block.nodes[2,j];c=block.nodes[3,j]
                push!(seeds,((x[1,a]+x[1,b]+x[1,c])/3,(x[2,a]+x[2,b]+x[2,c])/3,
                             (x[3,a]+x[3,b]+x[3,c])/3))
                e(p,q)=hypot(x[1,q]-x[1,p],x[2,q]-x[2,p],x[3,q]-x[3,p])
                push!(sizes,(e(a,b)+e(b,c)+e(c,a))/3)
            end
        end
    end
    config=f.config
    field=ExtendField(;
        surface_seeds=isempty(seeds) ? nothing : seeds,surface_sizes=sizes,
        dist_max=config.dist_max,size_max=config.size_max,power=config.power,
        global_factor=f.global_factor)
    isempty(seeds) || (f.surface_field=field)
    return field
end

function _model_extend_samples!(f::_ModelExtendField)
    f.field===nothing || return f.field
    seeds=NTuple{3,Float64}[];sizes=Float64[]
    for tag in f.curves
        params=get(f.m.curve_params,tag,nothing)
        if params===nothing && f.mesh1d!==nothing && haskey(f.m.curves,tag)
            result=_model_mesh_curve!(f.m,tag,f.mesh1d(),f.caller)
            result isa AbstractVector && (params=result)
        end
        params===nothing && continue
        previous=nothing
        for u in params
            p=_model_curve_part_point(f.m,tag,Float64(u),f.caller)
            if previous!==nothing
                push!(seeds,((previous[1]+p[1])/2,(previous[2]+p[2])/2,
                             (previous[3]+p[3])/2))
                push!(sizes,hypot(p[1]-previous[1],p[2]-previous[2],
                                  p[3]-previous[3]))
            end
            previous=p
        end
    end
    config=f.config
    field=ExtendField(;
        curve_seeds=isempty(seeds) ? nothing : seeds,curve_sizes=sizes,
        dist_max=config.dist_max,size_max=config.size_max,power=config.power,
        global_factor=f.global_factor)
    # Upstream recomputes while `_sizeCurves` is still empty.
    isempty(seeds) || (f.field=field)
    return field
end

field_value(::_ModelExtendField,x,y,z)=GMSH_MAX_SIZE
field_value(::_ModelExtendField,x,y,z,::Nothing)=GMSH_MAX_SIZE
function field_value(f::_ModelExtendField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}
    dim=Int(entity[1])
    dim==2 && !isempty(f.curves) && return field_value(_model_extend_samples!(f),x,y,z,entity)
    dim==3 && !isempty(f.surfaces) &&
        return field_value(_model_extend_surface_samples!(f),x,y,z,entity)
    return GMSH_MAX_SIZE
end

function _extend_context_field(m::GeoModel,spec,config,params,
                               caller::AbstractString;mesh1d=nothing)
    factor=params.mesh_size_factor
    return _ModelExtendField(m,collect(Int,config.curves),config,
        (isfinite(factor) && factor>0) ? Float64(factor) : 1.0,
        String(caller),mesh1d,nothing,collect(Int,config.surfaces),nothing)
end

# A Curve node as the native 1-D producer places it: the Curve's own point at
# its stored parameter (upstream copyMesh, `gp = to->point(newu)`), without the
# master-chain routing of `_periodic_curve_point`.
function _model_native_curve_node(m::GeoModel,curve::Int,parameter::Float64,
                                  caller::AbstractString)
    if _curve_type(m,curve)===:line && _occ_geometry(m,curve)===nothing
        a,b=m.curves[curve]
        return _model_native_line_point(m.points[a],m.points[b],parameter)
    end
    return _model_curve_point(m,curve,parameter,caller)
end

# `neighbours` are the meshes of the other faces around the slave Surface:
# a slave Curve node takes the coordinates they carry, so the copy welds to
# them.
function _model_periodic_surface_mesh(
    m::GeoModel,master_mesh,constraint::ModelPeriodicConstraint,
    caller::AbstractString;neighbours=())
    constraint.dim==2 || throw(ErrorException(
        "$caller: internal periodic surface mesh received dimension " *
        "$(constraint.dim)"))
    slave=Int(constraint.slave_entity)
    master=Int(constraint.master_entity)
    # The edge map resolves the slave↔master boundary correspondence at the
    # same time — upstream's copyMesh binds each boundary vertex to the SLAVE
    # edge's own `mesh_vertices` (themselves produced by the edge's master
    # transform), so a curve shared by two periodic slaves keeps one set of
    # coordinates rather than two different affine compositions.
    point_map,pairs,pair_reversed=_model_periodic_surface_edge_map(
        m,slave,master,constraint.affine,constraint.atol,caller)
    master_points=_model_periodic_surface_points(
        m,master,caller;include_embeddings=true)
    coordinate_points=Dict{NTuple{3,Float64},Int}()
    for point in master_points
        coordinate=m.points[point]
        key=ntuple(
            axis->_model_projection_coordinate_key(coordinate[axis]),3)
        haskey(coordinate_points,key) && throw(ArgumentError(
            "$caller: Surface[$master] has multiple point tags at $key"))
        coordinate_points[key]=point
    end
    # Master boundary-node coordinate -> slave-side coordinate, keyed like the
    # merge below: interior params evaluate the slave curve through its own
    # periodic relation (`_periodic_curve_point` routes a slave through its
    # master chain), reproducing `ge->mesh_vertices[is]` verbatim.
    boundary_overrides=Dict{NTuple{3,Float64},NTuple{3,Float64}}()
    coordinate_key(point)=ntuple(axis->_model_projection_coordinate_key(point[axis]),3)
    welded=Set{NTuple{3,Float64}}()
    for mesh in neighbours
        for node in 1:nnodes(mesh)
            push!(welded,coordinate_key(@view mesh.coords[:,node]))
        end
    end
    for (pair_index,(slave_curve,master_curve)) in enumerate(pairs)
        haskey(m.curves,slave_curve) || continue
        master_params=get(m.curve_params,master_curve,nothing)
        master_params===nothing && continue
        t0,t1=_model_curve_param_bounds(m,slave_curve,caller)
        m0,m1=_model_curve_param_bounds(m,master_curve,caller)
        reversed=pair_reversed[pair_index]
        # The slave's own stored parameters pair with the master's in order:
        # the 1-D pass inverts each transformed master node on the slave, and
        # its result can differ from the master's parameter by rounding.
        slave_params=get(m.curve_params,slave_curve,nothing)
        paired=slave_params!==nothing && length(slave_params)==length(master_params)
        for (index,parameter) in enumerate(master_params)
            (parameter==m0 || parameter==m1) && continue
            mapped=reversed ? m1-(parameter-t0) : parameter-m0+t0
            slave_parameter=paired ? Float64(slave_params[reversed ? end+1-index : index]) :
                Float64(mapped)
            slave_node=_periodic_curve_point(m,slave_curve,mapped,caller)
            if !isempty(welded) && !(coordinate_key(slave_node) in welded)
                native=_model_native_curve_node(m,slave_curve,slave_parameter,caller)
                coordinate_key(native) in welded && (slave_node=native)
            end
            boundary_overrides[coordinate_key(
                _periodic_curve_point(m,master_curve,parameter,caller))]=slave_node
            boundary_overrides[coordinate_key(
                _model_native_curve_node(m,master_curve,Float64(parameter),caller))]=slave_node
        end
    end
    coefficients,translation=_periodic_affine_3x4(constraint.affine)
    output_coordinates=Matrix{Float64}(undef,3,nnodes(master_mesh))
    for node in 1:nnodes(master_mesh)
        key=ntuple(axis->_model_projection_coordinate_key(
            master_mesh.coords[axis,node]),3)
        master_point=get(coordinate_points,key,nothing)
        if master_point===nothing
            slave_coordinate=get(boundary_overrides,key,nothing)
            if slave_coordinate===nothing
                # Interior nodes take the transform image, like upstream's
                # per-vertex `SPoint3::transform` copy.
                slave_coordinate=_model_affine_point(
                    coefficients,translation,
                    (master_mesh.coords[1,node],master_mesh.coords[2,node],
                     master_mesh.coords[3,node]),caller,node)
            end
            output_coordinates[:,node].=slave_coordinate
        else
            slave_point=point_map[master_point]
            output_coordinates[:,node].=m.points[slave_point]
        end
    end
    # Upstream copyMesh repeats the master's cells in their own order, so a
    # mirrored transform turns the copy against the slave's geometry (Gmsh
    # 4.15.2 faces every slave triangle of an x-mirrored square -z), and
    # orientMeshGFace never reorients a slave but applies each face's own
    # `reverseMesh` after the copy. `master_mesh` carries the master's
    # Reverse, which therefore comes off again; the slave's own goes on.
    # Swaps follow `_reversed_surface_mesh`: triangles 2↔3, quadrangles 2↔4.
    reverse_cells=xor(get(m.meshing.reverse,(2,master),false),
                      get(m.meshing.reverse,(2,slave),false))
    flip=cell->begin
        width=size(cell,1)
        width==3 && return cell[[1,3,2],:]
        width==4 && return cell[[1,4,3,2],:]
        cell
    end
    if master_mesh isa Mesh
        tris=master_mesh.tris
        reverse_cells && (tris=flip(tris))
        output=Mesh(output_coordinates;tris=tris)
    else
        blocks=map(master_mesh.blocks) do block
            block isa ElementBlock &&
                msh_dimension(block.msh)==2 ||
                return block
            nodes=reverse_cells ?
                flip(block.nodes) : Matrix{Int32}(block.nodes)
            ElementBlock(block.msh,nodes,copy(block.tags))
        end
        output=((Base.inferencebarrier(MixedMesh))(output_coordinates,blocks;
                         physical_names=master_mesh.physical_names,
                         entity_data=master_mesh.entity_data,
                         elementary_entities=master_mesh.elementary_entities,
                         periodic_links=master_mesh.periodic_links,
                         ancillary_sections=master_mesh.ancillary_sections,
                         data_sections=master_mesh.data_sections,
                         partition_data=master_mesh.partition_data))::MixedMesh
    end
    diagnostic=validate(output)
    diagnostic.ok || throw(ArgumentError(
        "$caller: synchronized periodic Surface[$slave] mesh is invalid — " *
        join(diagnostic.messages,"; ")))
    return output
end

function _model_loop_position2(point,polygon)
    # Scale for the on-boundary tolerance: mesh nodes on a boundary curve are
    # generated by floating-point affine evaluation, so a vertex on the loop's
    # own edge can land ~ulp off the exact segment line.
    edge_tol=1e-12*max(
        maximum(p->p[1],polygon)-minimum(p->p[1],polygon),
        maximum(p->p[2],polygon)-minimum(p->p[2],polygon),1.0)
    inside=false
    previous=last(polygon)
    for current in polygon
        orientation=orient2(previous,current,point)
        if orientation==0 &&
                min(previous[1],current[1])<=point[1]<=max(previous[1],current[1]) &&
                min(previous[2],current[2])<=point[2]<=max(previous[2],current[2])
            return 2
        end
        edge_dx=current[1]-previous[1]
        edge_dy=current[2]-previous[2]
        edge_len=hypot(edge_dx,edge_dy)
        if edge_len>0
            distance=abs(edge_dx*(point[2]-previous[2])-
                       edge_dy*(point[1]-previous[1]))/edge_len
            if distance<=edge_tol &&
                    min(previous[1],current[1])-edge_tol<=
                        point[1]<=max(previous[1],current[1])+edge_tol &&
                    min(previous[2],current[2])-edge_tol<=
                        point[2]<=max(previous[2],current[2])+edge_tol
                return 2
            end
        end
        upward=previous[2]<=point[2]<current[2] && orientation>0
        downward=current[2]<=point[2]<previous[2] && orientation<0
        (upward || downward) && (inside=!inside)
        previous=current
    end
    return inside ? 1 : 0
end

function _model_surface_contains2(point,polygons)
    outer=_model_loop_position2(point,first(polygons))
    outer==0 && return false
    outer==2 && return true
    for hole in Iterators.drop(polygons,1)
        position=_model_loop_position2(point,hole)
        position==2 && return true
        position==1 && return false
    end
    return true
end

@inline function _model_mesh_coordinate(mesh,node::Integer)
    return (mesh.coords[1,node],mesh.coords[2,node],mesh.coords[3,node])
end

@inline function _model_mean3(first::Float64,second::Float64,third::Float64)
    scale=max(abs(first),abs(second),abs(third))
    scale==0 && return 0.0
    value=scale*((first/scale+second/scale+third/scale)/3)
    return _model_projection_coordinate_key(value)
end

# All six ways four positions split into two triangles sharing an edge —
# the shared pair is a candidate quad diagonal. Only the split matching the
# generated triangulation registers, because a side-sharing half describes
# a triangle outside the face that the sheet cannot contain.
const _CURVED_BOUNDARY_QUAD_HALVES=(
    ((1,2,3),(1,2,4)),((1,2,3),(1,3,4)),((1,2,4),(1,3,4)),
    ((1,2,3),(2,3,4)),((1,2,4),(2,3,4)),((1,3,4),(2,3,4)))

# A ruled or triangulated boundary patch interpolates its curved wires; its
# volume-cell faces cannot be certified against one fitted plane. Recover
# them through the surface's own generated mesh instead — the same
# generated-triangulation transport `_model_projection_volume_surface_faces!`
# applies to embedded sheets, tightened to boundary-face incidence: every
# generated cell must land on a boundary face of the volume mesh, and its
# winding carries the surface's intrinsic orientation.
function _model_curved_boundary_surface_faces!(
        claimed_faces,mesh_boundary_faces,
        m::GeoModel,mesh,surface::Int,caller::AbstractString)
    generated=mesh_model_surface(m,surface;_boundary_regrade=false)
    # Generated rows and the volume's boundary faces share producer
    # arithmetic; snap keys to the same fifteen-digit store canonicalization
    # so only genuine evaluation noise welds.
    index=Dict{NTuple{3,Float64},Int32}()
    for node in axes(generated.coords,2)
        get!(index,_model_occ_snap_coord.(
            _model_mesh_coordinate(generated,node)),Int32(node))
    end
    cells=Dict{NTuple{N,Int32} where N,NTuple{N,Int32} where N}()
    used=Set{NTuple{N,Int32} where N}()
    ncells=0
    function register!(vertices::NTuple{N,Int32}) where N
        ncells+=1
        key=_model_projection_face_key(vertices)
        haskey(cells,key) && throw(ArgumentError(
            "$caller: boundary Surface[$surface] generated mesh repeats " *
            "cell $key"))
        cells[key]=vertices
        return nothing
    end
    if generated isa Mesh
        for cell in 1:ntris(generated)
            register!(ntuple(slot->generated.tris[slot,cell],3))
        end
    else
        for block in generated.blocks
            block isa ElementBlock || continue
            block.msh in (2,3) || continue
            for column in axes(block.nodes,2)
                # `block.msh` is the MSH element-type code (2 = triangle,
                # 3 = quadrilateral), not the node count — the row count
                # carries the arity.
                register!(ntuple(slot->block.nodes[slot,column],
                                 size(block.nodes,1)))
            end
        end
    end
    output=(NTuple{N,Int32} where N)[]
    function generated_index(coordinate)
        return get(index,_model_occ_snap_coord.(coordinate),Int32(0))
    end
    # Emit the face's own nodes in the generated cell's winding — the
    # surface's intrinsic orientation.
    face_node(face,vertices,g) =
        face[findfirst(vertex->vertex==g,vertices)]
    for key in sort!(collect(mesh_boundary_faces))
        face=key
        vertices=ntuple(slot->generated_index(
            _model_mesh_coordinate(mesh,face[slot])),length(face))
        any(==(Int32(0)),vertices) && continue
        if length(face)==3
            gkey=_model_projection_face_key(vertices)
            order=get(cells,gkey,nothing)
            order===nothing && continue
            push!(used,gkey)
            oriented=ntuple(slot->face_node(face,vertices,order[slot]),3)
        else
            gkey=_model_projection_face_key(vertices)
            order=get(cells,gkey,nothing)
            if order!==nothing && length(order)==4
                push!(used,gkey)
                oriented=ntuple(slot->face_node(face,vertices,order[slot]),4)
            else
                # A quadrilateral face may be tiled by two generated
                # triangles sharing one of its diagonals. Only the genuine
                # diagonal's split can register both halves: a split whose
                # shared edge is a side of the quad describes a triangle
                # extending outside the face, which the generated sheet
                # cannot contain.
                oriented=nothing
                for halves in _CURVED_BOUNDARY_QUAD_HALVES
                    first_key=_model_projection_face_key(
                        ntuple(i->vertices[halves[1][i]],3))
                    second_key=_model_projection_face_key(
                        ntuple(i->vertices[halves[2][i]],3))
                    first_order=get(cells,first_key,nothing)
                    second_order=get(cells,second_key,nothing)
                    (first_order===nothing || second_order===nothing ||
                     length(first_order)!=3 || length(second_order)!=3) &&
                        continue
                    shared=Tuple(g for g in first_order if g in second_order)
                    length(shared)==2 || continue
                    outer1=only(g for g in first_order if !(g in shared))
                    outer2=only(g for g in second_order if !(g in shared))
                    # Rotate the first generated triangle so its unique
                    # vertex sits second: (d1, u1, d2). The quad's cyclic
                    # order then appends the second triangle's unique
                    # vertex: (d1, u1, d2, u2).
                    rotation=findfirst(g->g==outer1,first_order)
                    quad_order=(first_order[mod1(rotation-1,3)],outer1,
                                first_order[mod1(rotation+1,3)],outer2)
                    all(g->g in vertices,quad_order) || continue
                    push!(used,first_key);push!(used,second_key)
                    oriented=ntuple(slot->face_node(face,vertices,
                        quad_order[slot]),4)
                    break
                end
                oriented===nothing && continue
            end
        end
        key in claimed_faces && throw(ArgumentError(
            "$caller: mesh face $key belongs to multiple model surfaces"))
        push!(claimed_faces,key)
        push!(output,oriented)
    end
    isempty(output) && throw(ArgumentError(
        "$caller: boundary Surface[$surface] has no volume-cell faces"))
    length(used)==ncells || throw(ArgumentError(
        "$caller: boundary Surface[$surface] generated mesh is not covered " *
        "by volume boundary faces ($(length(used)) of $ncells cells)"))
    return output
end

# Whether any boundary wire of the surface is a genuinely curved entity —
# an arc, spline, Bézier, ellipse, or OCC curve rather than a `Line`. A
# non-`Line` curve bulges off its chord inside the surface, so chord facets
# never cover the modeled region. Loops are validated by the caller's chain
# build before this runs.
function _model_surface_curved_wire(m::GeoModel,surface::Int)
    for loop in m.surfaces[surface],signed in m.loops[loop]
        _curve_type(m,abs(signed))===:line || return true
    end
    return false
end

function _model_projection_boundary_surface_faces!(
    claimed_faces,mesh_boundary_faces,
    m::GeoModel,mesh,surface::Int,caller::AbstractString;
    face_orders::Union{Nothing,AbstractDict}=nothing)
    # A surface whose boundary cannot certify a plane — a ruled patch or a
    # three-sided fill interpolating curved wires — cannot be recovered
    # through the planar PSLG below; classify it against its generated mesh.
    _model_surface_plane_admission(m,surface,caller)===nothing &&
        return _model_curved_boundary_surface_faces!(
            claimed_faces,mesh_boundary_faces,m,mesh,surface,caller)
    chains=Vector{NTuple{3,Float64}}[]
    coordinates=NTuple{3,Float64}[]
    point_tags=Int[]
    sampled=NTuple{3,Float64}[]
    sampled_tags=Int[]
    for loop in m.surfaces[surface]
        chain,tags,endpoints=_surface_loop_vertex_chain(m,loop,caller)
        push!(chains,chain)
        for i in eachindex(chain)
            if endpoints[i]
                push!(coordinates,chain[i]);push!(point_tags,tags[i])
            else
                push!(sampled,chain[i]);push!(sampled_tags,tags[i])
            end
        end
    end
    # A ruled or triangulated patch bounded by curved wires meshes as the
    # swept/filled chord grid — extruded laterals are the common case — so
    # its volume-cell faces are chords of the modeled wires. The planar
    # certificate below compares covered facet area against the wire-following
    # PSLG area, which no chord-facet covering can reach: the chord hull is
    # strictly inside the curved boundary. Route those patches through the
    # same generated-mesh transport non-planar ruled surfaces already use —
    # the volume's boundary faces coincide cell-wise with `mesh_model_surface`
    # output because upstream derives swept surface meshes from the volume's
    # own side faces (`MeshExtrudedSurface`/`copyMesh`). Polygonal-wired
    # patches keep the planar path: their chords are the true boundary and
    # the area certificate stays exact (shared-diagonal subdivision faces
    # rely on that freedom).
    (_surface_type(m,surface) in (:ruled,:tric) &&
     _model_surface_curved_wire(m,surface)) &&
        return _model_curved_boundary_surface_faces!(
            claimed_faces,mesh_boundary_faces,m,mesh,surface,caller)
    # The exact fit prefers declared model points; evaluated samples join only
    # when the declared set cannot fit a plane (a closed-curve loop declares a
    # single distinct endpoint). Evaluated coordinates are coplanar modulo
    # evaluator noise, so the strict predicate may still reject a genuinely
    # tilted closed-loop boundary — the same residual gap as
    # `_model_surface_plane`.
    anchor,second,third,projection=try
        _model_surface_projection(coordinates,point_tags,surface,caller)
    catch err
        err isa InterruptException && rethrow()
        err isa ArgumentError || rethrow()
        isempty(sampled) && rethrow()
        append!(coordinates,sampled);append!(point_tags,sampled_tags)
        _model_surface_projection(coordinates,point_tags,surface,caller)
    end
    first_axis,second_axis=projection
    polygons=Vector{NTuple{2,Float64}}[]
    for chain in chains
        polygon=NTuple{2,Float64}[]
        for coordinate in chain
            push!(polygon,
                (_model_projection_coordinate_key(coordinate[first_axis]),
                 _model_projection_coordinate_key(coordinate[second_axis])))
        end
        push!(polygons,polygon)
    end
    # The face winds like its outer loop, as the generated surface mesh does
    # (Gmsh 4.15.2 meshes an L-shaped plane +z along its counter-clockwise
    # loop). An anchor triple taken for its projected area turns against the
    # loop on a non-convex face, so the signed shoelace area of the projected
    # outer polygon decides; `Reverse Surface` then flips it, as upstream's
    # orientMeshGFace applies `reverseMesh` to every face.
    outer=first(polygons)
    origin=first(outer)
    winding=0.0
    for (index,current) in pairs(outer)
        following=outer[index==length(outer) ? 1 : index+1]
        winding+=(current[1]-origin[1])*(following[2]-origin[2])-
                 (following[1]-origin[1])*(current[2]-origin[2])
    end
    (isfinite(winding) && winding!=0) || throw(ErrorException(
        "$caller: Surface[$surface] projection lost its plane orientation"))
    target_orientation=winding>0 ? 1 : -1
    get(m.meshing.reverse,(2,surface),false) &&
        (target_orientation=-target_orientation)
    # Boundary-face ownership is geometric: a face belongs to this surface
    # when every vertex is on the model plane. `orient3` is exact — copied
    # periodic nodes carry ~ulp-level transform noise — so a scale-relative
    # plane offset is accepted alongside exact coplanarity.
    normal_u=(second[1]-anchor[1],second[2]-anchor[2],second[3]-anchor[3])
    normal_v=(third[1]-anchor[1],third[2]-anchor[2],third[3]-anchor[3])
    plane_normal=(normal_u[2]*normal_v[3]-normal_u[3]*normal_v[2],
                  normal_u[3]*normal_v[1]-normal_u[1]*normal_v[3],
                  normal_u[1]*normal_v[2]-normal_u[2]*normal_v[1])
    plane_norm=sqrt(plane_normal[1]^2+plane_normal[2]^2+plane_normal[3]^2)
    extent=0.0
    for chain in chains, coordinate in chain
        extent=max(extent,hypot(coordinate[1]-anchor[1],
            coordinate[2]-anchor[2],coordinate[3]-anchor[3]))
    end
    plane_tolerance=1e-9*extent
    function _on_surface_plane(coordinate)
        orient3(anchor,second,third,coordinate)==0 && return true
        offset=(plane_normal[1]*(coordinate[1]-anchor[1])+
                plane_normal[2]*(coordinate[2]-anchor[2])+
                plane_normal[3]*(coordinate[3]-anchor[3]))/plane_norm
        return abs(offset)<=plane_tolerance
    end
    surface_mesh=_model_planar_surface_mesh(
        m,surface,caller;include_embeddings=true)
    target_area=sum(triangle_area(
        _model_mesh_coordinate(surface_mesh,surface_mesh.tris[1,cell]),
        _model_mesh_coordinate(surface_mesh,surface_mesh.tris[2,cell]),
        _model_mesh_coordinate(surface_mesh,surface_mesh.tris[3,cell]))
        for cell in 1:ntris(surface_mesh))
    (isfinite(target_area) && target_area>0) || throw(ArgumentError(
        "$caller: Surface[$surface] has no finite positive area"))

    _projection_vertex(coordinate)=
        (_model_projection_coordinate_key(coordinate[first_axis]),
         _model_projection_coordinate_key(coordinate[second_axis]))
    output=(NTuple{N,Int32} where N)[]
    covered_area=0.0
    # `mesh_boundary_faces` holds canonical sorted keys; `face_orders` maps a
    # key back to one incident cell's cyclic order, which quad cells need — a
    # sorted quadruple is not necessarily a valid cyclic winding.
    for key in sort!(collect(mesh_boundary_faces))
        face=face_orders===nothing ? key : get(face_orders,key,key)
        if length(face)==3
            p1=_model_mesh_coordinate(mesh,face[1])
            p2=_model_mesh_coordinate(mesh,face[2])
            p3=_model_mesh_coordinate(mesh,face[3])
            (_on_surface_plane(p1) && _on_surface_plane(p2) &&
             _on_surface_plane(p3)) || continue
            projected_vertices=(_projection_vertex(p1),_projection_vertex(p2),
                                _projection_vertex(p3))
            all(vertex->_model_surface_contains2(vertex,polygons),
                projected_vertices) || continue
            centroid=(_model_mean3(projected_vertices[1][1],
                                   projected_vertices[2][1],
                                   projected_vertices[3][1]),
                      _model_mean3(projected_vertices[1][2],
                                   projected_vertices[2][2],
                                   projected_vertices[3][2]))
            _model_surface_contains2(centroid,polygons) || continue
            face_orientation=orient2(projected_vertices...)
            face_orientation!=0 || throw(ArgumentError(
                "$caller: boundary Surface[$surface] contains degenerate " *
                "projected mesh face $key"))
            oriented=face_orientation==target_orientation ? face :
                     (face[1],face[3],face[2])
            face_area=triangle_area(p1,p2,p3)
        else
            p1=_model_mesh_coordinate(mesh,face[1])
            p2=_model_mesh_coordinate(mesh,face[2])
            p3=_model_mesh_coordinate(mesh,face[3])
            p4=_model_mesh_coordinate(mesh,face[4])
            (_on_surface_plane(p1) && _on_surface_plane(p2) &&
             _on_surface_plane(p3) && _on_surface_plane(p4)) || continue
            projected_vertices=(_projection_vertex(p1),_projection_vertex(p2),
                                _projection_vertex(p3),_projection_vertex(p4))
            all(vertex->_model_surface_contains2(vertex,polygons),
                projected_vertices) || continue
            centroid=((projected_vertices[1][1]+projected_vertices[2][1]+
                       projected_vertices[3][1]+projected_vertices[4][1])/4,
                      (projected_vertices[1][2]+projected_vertices[2][2]+
                       projected_vertices[3][2]+projected_vertices[4][2])/4)
            _model_surface_contains2(centroid,polygons) || continue
            # Both fan halves must wind identically — a nonconvex or
            # self-crossing quad has no single orientation to emit.
            first_half=orient2(projected_vertices[1],projected_vertices[2],
                               projected_vertices[3])
            second_half=orient2(projected_vertices[1],projected_vertices[3],
                                projected_vertices[4])
            (first_half==second_half && first_half!=0) || throw(ArgumentError(
                "$caller: boundary Surface[$surface] contains degenerate or " *
                "nonconvex projected mesh face $key"))
            oriented=first_half==target_orientation ? face :
                     (face[1],face[4],face[3],face[2])
            face_area=triangle_area(p1,p2,p3)+triangle_area(p1,p3,p4)
        end
        key in claimed_faces && throw(ArgumentError(
            "$caller: mesh face $key belongs to multiple model surfaces"))
        push!(claimed_faces,key)
        push!(output,oriented)
        covered_area+=face_area
    end
    isempty(output) && throw(ArgumentError(
        "$caller: boundary Surface[$surface] has no volume-cell faces"))
    (isfinite(covered_area) &&
     abs(covered_area-target_area)<=1e-6*target_area) || throw(ArgumentError(
        "$caller: boundary Surface[$surface] mesh area $covered_area does not " *
        "match modeled area $target_area"))
    return output
end

# The coordinate axis along which `nodes` spread the most.
function _model_longest_node_axis(coords,nodes)
    isempty(nodes) && return 1
    best=1;longest=-Inf
    for axis in 1:3
        low=Inf;high=-Inf
        for node in nodes
            value=Float64(coords[axis,node])
            low=min(low,value);high=max(high,value)
        end
        high-low>longest && (longest=high-low;best=axis)
    end
    return best
end

function _model_affine_node_pairs(
    m::GeoModel,mesh,constraint::ModelPeriodicConstraint,master_nodes_raw,
    slave_nodes_raw,caller::AbstractString)
    master_nodes=sort!(unique!(Int[Int(node) for node in master_nodes_raw]))
    slave_nodes=unique!(sort!(Int[Int(node) for node in slave_nodes_raw]))
    length(master_nodes)==length(slave_nodes) || throw(ArgumentError(
        "$caller: periodic $(_model_periodic_entity_label(constraint.dim))" *
        "[$(constraint.slave_entity)] and " *
        "$(_model_periodic_entity_label(constraint.dim))" *
        "[$(constraint.master_entity)] node counts differ"))
    coefficients,translation=_periodic_affine_3x4(constraint.affine)
    # Native slave copies reparametrize on their own geometry — pair within
    # the projection residual, not the declaring `atol` alone.
    tolerance=_periodic_coordinate_tolerance(m,constraint.atol)
    # Search along the slave nodes' longest extent: a face normal to x has
    # one x for all of its nodes, and searching there compared every master
    # with every slave.
    axis=_model_longest_node_axis(mesh.coords,slave_nodes)
    sort!(slave_nodes;by=node->(mesh.coords[axis,node],node))
    slave_x=Float64[mesh.coords[axis,node] for node in slave_nodes]
    used=falses(length(slave_nodes))
    matched=0
    mapped_slaves=Vector{Int32}(undef,length(master_nodes))
    mapped_masters=Vector{Int32}(undef,length(master_nodes))
    for (index,master_node) in pairs(master_nodes)
        master=_model_mesh_coordinate(mesh,master_node)
        expected=_model_affine_point(
            coefficients,translation,master,caller,master_node)
        first_candidate=searchsortedfirst(
            slave_x,expected[axis]-tolerance)
        last_candidate=searchsortedlast(
            slave_x,expected[axis]+tolerance)
        found=0;count=0
        for position in max(first_candidate,1):min(last_candidate,length(slave_nodes))
            used[position] && continue
            _model_point_distance(
                _model_mesh_coordinate(mesh,slave_nodes[position]),expected)<=
                tolerance && (found=position;count+=1)
        end
        count==1 || throw(ArgumentError(
            "$caller: affine image of master node $master_node matches " *
            "$count unused slave nodes; expected one"))
        used[found]=true;matched+=1
        mapped_masters[index]=Int32(master_node)
        mapped_slaves[index]=Int32(slave_nodes[found])
    end
    matched==length(slave_nodes) || throw(ErrorException(
        "$caller: internal periodic node matching was incomplete"))
    return (master_entity=Int(constraint.master_entity),
            slave_nodes=mapped_slaves,master_nodes=mapped_masters,
            affine=constraint.affine)
end

function _model_periodic_surface_nodes(
    m::GeoModel,mesh,constraint::ModelPeriodicConstraint)
    caller="model_periodic_nodes"
    slave=Int(constraint.slave_entity)
    master=Int(constraint.master_entity)
    boundary,face_orders=_volume_cell_boundary_faces(mesh)
    isempty(boundary) && throw(ArgumentError(
        "$caller: periodic Surface mapping requires a volume mesh"))
    slave_faces=_model_projection_boundary_surface_faces!(
        Set{NTuple{N,Int32} where N}(),boundary,m,mesh,slave,caller;
        face_orders=face_orders)
    master_faces=_model_projection_boundary_surface_faces!(
        Set{NTuple{N,Int32} where N}(),boundary,m,mesh,master,caller;
        face_orders=face_orders)
    slave_nodes,_=_model_projection_face_topology(slave_faces)
    master_nodes,_=_model_projection_face_topology(master_faces)
    mapping=_model_affine_node_pairs(
        m,mesh,constraint,master_nodes,slave_nodes,caller)
    node_map=Dict(master_node=>slave_node for (master_node,slave_node) in
        zip(mapping.master_nodes,mapping.slave_nodes))
    mapped_master_faces=Set{NTuple{N,Int32} where N}()
    for face in master_faces
        mapped=ntuple(slot->node_map[face[slot]],Val(length(face)))
        push!(mapped_master_faces,_model_projection_face_key(mapped))
    end
    slave_face_keys=Set{NTuple{N,Int32} where N}(
        _model_projection_face_key(face) for face in slave_faces)
    mapped_master_faces==slave_face_keys || throw(ArgumentError(
        "$caller: periodic Surface[$slave]/Surface[$master] face topology " *
        "does not match under the affine node map"))
    return mapping
end

function _model_projection_volume_surface_faces!(
    claimed_faces,m::GeoModel,mesh,
    surface::Int,caller::AbstractString;
    targets::Union{Nothing,AbstractVector{NTuple{3,NTuple{3,Float64}}}}=nothing)
    if targets===nothing
        # Embedded surfaces are recovered through their GENERATED mesh —
        # upstream `allEmbeddedFaces` maps every sheet triangle onto a chain
        # of tetrahedron faces — so the audit replays that same
        # triangulation rather than an unrelated coarse CDT whose internal
        # edges need not exist in the volume face complex. `model_to_mixed`
        # remeshes surfaces without a size field, matching this call;
        # `mesh_model_volume` passes the recovered triangles explicitly.
        # In-assembly produce: boundary Curve products are live transport
        # sources, so the metric producer may not regrade them here.
        generated=mesh_model_surface(m,surface;_boundary_regrade=false)
        targets=[ntuple(slot->_model_mesh_coordinate(
                     generated,generated.tris[slot,cell]),3)
                 for cell in 1:ntris(generated)]
    end
    local_faces=Set{NTuple{3,Int32}}()
    output=NTuple{3,Int32}[]
    for (index,(first_coordinate,second_coordinate,third_coordinate)) in
            pairs(targets)
        faces,target,covered=_mesh_covering_faces3(
            mesh,first_coordinate,second_coordinate,third_coordinate)
        (isfinite(target) && target>0 && isfinite(covered) &&
         abs(covered-target)<=1e-6*target) || throw(ArgumentError(
            "$caller: Surface[$surface] triangle $index " *
            "is not represented by tetrahedron faces"))
        for face in faces
            key=_model_projection_face_key(face)
            key in local_faces && throw(ArgumentError(
                "$caller: Surface[$surface] triangles overlap " *
                "on mesh face $key"))
            key in claimed_faces && throw(ArgumentError(
                "$caller: mesh face $key belongs to multiple model surfaces"))
            push!(local_faces,key)
            push!(claimed_faces,key)
            push!(output,face)
        end
    end
    isempty(output) && throw(ArgumentError(
        "$caller: Surface[$surface] has no tetrahedron faces"))
    return output
end

function _model_volume_boundary_surfaces(
    m::GeoModel,volume::Int,caller::AbstractString;
    orient_cavities::Bool=true,certify_shells::Bool=true)
    boundaries=Int[]
    seen=Set{Int}()
    # Unmerged (Geometry.AutoCoherence=0) sweeps own their copied Curves once
    # per surface, so a valid volume's literal shell cannot satisfy the merged
    # incidence certificate. The unmerged-sweep admission certifies it instead.
    unmerged=false
    for (shell_index,shell) in pairs(m.volumes[volume])
        haskey(m.surface_loops,shell) || throw(ArgumentError(
            "$caller: Volume[$volume] references unknown Surface Loop[$shell]"))
        surfaces=m.surface_loops[shell]
        if certify_shells && !unmerged
            try
                _validate_surface_loop(m,surfaces,caller)
            catch error
                error isa ArgumentError || rethrow()
                # Infer the sweep admission only when a stored shell fails;
                # ordinary boundary queries do not need its meshing graph.
                Base.invokelatest(_extrude_nonew_unmerged_b4_admission,
                    m,volume,caller) || rethrow()
                unmerged=true
            end
        end
        shell_sign=orient_cavities && shell_index>1 ? -1 : 1
        for signed_surface in surfaces
            surface=abs(signed_surface)
            (haskey(m.surfaces,surface) || haskey(m.discrete,(2,surface))) ||
                throw(ArgumentError(
                    "$caller: Surface Loop[$shell] references unknown Surface[$surface]"))
            certify_shells && !unmerged && surface in seen && throw(ArgumentError(
                "$caller: Surface[$surface] belongs to multiple Volume[$volume] shells"))
            push!(seen,surface)
            push!(boundaries,shell_sign*signed_surface)
        end
    end
    return boundaries
end

function _model_volume_embedding_inventory(
    m::GeoModel,volume::Int,caller::AbstractString)
    point_tags=Int[];curve_tags=Int[];surface_tags=Int[]
    surface_embedded_points=Dict{Int,Vector{Int}}()
    surface_embedded_curves=Dict{Int,Vector{Int}}()
    real_boundaries=_model_volume_boundary_surfaces(m,volume,caller)
    boundary_set=Set(abs.(real_boundaries))
    # A materialized curved primitive keeps its boundary entities for queries
    # but meshes through the analytic encoding: the boundary's curves and
    # surfaces are not classified into the tetrahedron mesh. Embedded entities
    # on those surfaces need curved-surface meshing — fail rather than drop.
    # A Layers-extruded volume sweeps through its boundary products instead —
    # the ordinary classification needs them registered like an explicit shell.
    boundary_surfaces=if _implicit_volume_surface(m,volume) &&
                         !_model_volume_uses_meshadapt(m,volume,caller) &&
                         _extrude_gate(m,3,volume)===nothing
        for surface in boundary_set
            nested_points,nested_curves=
                _model_surface_embedding_tags(m,surface,caller)
            (isempty(nested_points) && isempty(nested_curves)) ||
                throw(ArgumentError(
                    "$caller: Surface[$surface] bounds primitive " *
                    "Volume[$volume] and carries embedded entities; non-" *
                    "planar surface meshing is unsupported"))
        end
        Int[]
    else
        real_boundaries
    end
    function register_surface!(surface::Int)
        native=haskey(m.surfaces,surface)
        (native || haskey(m.discrete,(2,surface))) || throw(ArgumentError(
            "$caller: unknown Surface[$surface]"))
        nested_points,nested_curves=
            _model_surface_embedding_tags(m,surface,caller)
        # Discrete surfaces declare their boundary curves on the record.
        boundary_curves=native ? _model_projection_surface_curves(m,surface) :
            Int[abs(t) for (d,t) in m.discrete[(2,surface)].boundary if d==1]
        overlap=sort!(collect(intersect(Set(boundary_curves),Set(nested_curves))))
        isempty(overlap) || throw(ArgumentError(
            "$caller: Surface[$surface] Curve tags $overlap cannot be both " *
            "bounding and embedded"))
        surface_embedded_points[surface]=nested_points
        surface_embedded_curves[surface]=nested_curves
        push!(surface_tags,surface)
        append!(point_tags,nested_points)
        append!(curve_tags,boundary_curves)
        append!(curve_tags,nested_curves)
        return nothing
    end
    for signed_surface in boundary_surfaces
        register_surface!(abs(signed_surface))
    end
    for (embedded_dim,embedded_tag) in
            get(m.embeds,(3,volume),NTuple{2,Int}[])
        if embedded_dim==0
            haskey(m.points,embedded_tag) || throw(ArgumentError(
                "$caller: unknown embedded Point[$embedded_tag]"))
            push!(point_tags,embedded_tag)
        elseif embedded_dim==1
            haskey(m.curves,embedded_tag) || throw(ArgumentError(
                "$caller: unknown embedded Curve[$embedded_tag]"))
            push!(curve_tags,embedded_tag)
        elseif embedded_dim==2
            embedded_tag in boundary_set && throw(ArgumentError(
                "$caller: boundary Surface[$embedded_tag] cannot also be " *
                "embedded in Volume[$volume]"))
            embedded_tag in surface_tags && throw(ArgumentError(
                "$caller: Volume[$volume] repeats embedded Surface[$embedded_tag]"))
            haskey(m.surfaces,embedded_tag) || throw(ArgumentError(
                "$caller: unknown embedded Surface[$embedded_tag]"))
            register_surface!(embedded_tag)
        else
            throw(ArgumentError(
                "$caller: unsupported Volume[$volume] embedding dimension $embedded_dim"))
        end
    end
    sort!(unique!(curve_tags));sort!(unique!(surface_tags))
    for curve in curve_tags
        if haskey(m.curves,curve)
            start_point,stop_point=m.curves[curve]
            push!(point_tags,start_point);push!(point_tags,stop_point)
        elseif haskey(m.discrete,(1,curve))
            # Discrete curves declare their endpoint Points on the record.
            for (bdim,btag) in m.discrete[(1,curve)].boundary
                bdim==0 && push!(point_tags,abs(btag))
            end
        else
            throw(ArgumentError("$caller: unknown Curve[$curve]"))
        end
    end
    sort!(unique!(point_tags))
    return point_tags,curve_tags,surface_tags,
           surface_embedded_points,surface_embedded_curves,boundary_surfaces
end

function _model_projection_face_topology(faces)
    nodes=Set{Int32}()
    edges=Set{NTuple{2,Int32}}()
    if faces isa AbstractVector || faces isa Tuple
        capacity=0
        for face in faces
            capacity=Base.checked_add(capacity,length(face))
        end
        sizehint!(nodes,capacity);sizehint!(edges,capacity)
    end
    for face in faces
        n=length(face)
        for i in 1:n
            push!(nodes,face[i])
            a=face[i];b=face[i==n ? 1 : i+1]
            push!(edges,a<b ? (a,b) : (b,a))
        end
    end
    return nodes,edges
end

function _model_projection_validate_nested_surface(
    surface::Int,nodes,edges,point_nodes,curve_entries,
    nested_points,nested_curves,caller::AbstractString)
    for point in nested_points
        node=point_nodes[point]
        node in nodes || throw(ArgumentError(
            "$caller: nested Point[$point] is not a node of embedded " *
            "Surface[$surface]"))
    end
    for curve in nested_curves
        entries=curve_entries[curve]
        for index in 1:(length(entries)-1)
            first_node=Int32(entries[index][2])
            second_node=Int32(entries[index+1][2])
            edge=first_node<second_node ? (first_node,second_node) :
                                          (second_node,first_node)
            edge in edges || throw(ArgumentError(
                "$caller: nested Curve[$curve] edge $edge is not an edge of " *
                "embedded Surface[$surface]"))
        end
    end
    return nothing
end

function _model_periodic_curve_entry_mapping(
    m::GeoModel,mesh,slave::Int,master::Int,affine,atol::Float64,
    slave_entries,master_entries,caller::AbstractString;
    reversed::Bool=false)
    constraint=ModelPeriodicConstraint(
        1,Int32(slave),Int32(master),affine,reversed,atol)
    mapping=if affine===nothing
        # Orientation-only relations pair nodes by parametric order, exactly
        # like upstream's zero-row-affine curve links.
        ordered_slave=reversed ? reverse(slave_entries) : slave_entries
        length(master_entries)==length(ordered_slave) || throw(ArgumentError(
            "$caller: periodic Curve[$slave]/Curve[$master] node counts differ"))
        # Native parameter frames, as the copy maps them (an OCC edge keeps
        # its own range, [0,2] for a rectangle side of length 2).
        s0,_=_model_curve_param_bounds(m,slave,caller)
        m0,m1=_model_curve_param_bounds(m,master,caller)
        for (master_entry,slave_entry) in zip(master_entries,ordered_slave)
            mapped=reversed ? m1-(slave_entry[1]-s0) : slave_entry[1]-s0+m0
            abs(master_entry[1]-mapped)<=atol || throw(ArgumentError(
                "$caller: periodic Curve[$slave]/Curve[$master] parameters " *
                "differ"))
        end
        (master_entity=master,
         slave_nodes=Int32[Int32(entry[2]) for entry in ordered_slave],
         master_nodes=Int32[Int32(entry[2]) for entry in master_entries],
         affine=nothing)
    else
        _model_affine_node_pairs(
            m,mesh,constraint,last.(master_entries),last.(slave_entries),caller)
    end
    node_map=Dict(master_node=>slave_node for (master_node,slave_node) in
        zip(mapping.master_nodes,mapping.slave_nodes))
    function edge_set(entries,map)
        edges=Set{NTuple{2,Int32}}()
        for index in 1:(length(entries)-1)
            first_node=map[Int32(entries[index][2])]
            second_node=map[Int32(entries[index+1][2])]
            push!(edges,first_node<second_node ?
                        (first_node,second_node) :
                        (second_node,first_node))
        end
        return edges
    end
    identity_map=Dict(Int32(entry[2])=>Int32(entry[2])
                      for entry in slave_entries)
    edge_set(master_entries,node_map)==edge_set(slave_entries,identity_map) ||
        throw(ArgumentError(
            "$caller: periodic Curve[$slave]/Curve[$master] edge topology " *
            "does not match under the affine node map"))
    return mapping
end

# A projected surface part's dim-2 cells — triangles, then quadrangles of a
# recombined part — in the numbering of the mesh the surface maps read.
const _ModelProjectionSurfaceCells=
    Tuple{Vector{NTuple{3,Int32}},Vector{NTuple{4,Int32}}}

function _model_periodic_surface_nodes_2d(
    m::GeoModel,mesh::Mesh,constraint::ModelPeriodicConstraint,
    surface_nodes,surface_cells::Dict{Int,_ModelProjectionSurfaceCells},
    caller::AbstractString)
    slave=Int(constraint.slave_entity);master=Int(constraint.master_entity)
    mapping=_model_affine_node_pairs(
        m,mesh,constraint,surface_nodes[master],surface_nodes[slave],caller)
    node_map=Dict(master_node=>slave_node for (master_node,slave_node) in
        zip(mapping.master_nodes,mapping.slave_nodes))
    function matches(master_cells::Vector{NTuple{N,Int32}},
                     slave_cells::Vector{NTuple{N,Int32}}) where N
        mapped_master_faces=Set{NTuple{N,Int32}}()
        for face in master_cells
            mapped=ntuple(slot->node_map[face[slot]],Val(N))
            push!(mapped_master_faces,_model_projection_face_key(mapped))
        end
        slave_face_keys=Set{NTuple{N,Int32}}(
            _model_projection_face_key(face) for face in slave_cells)
        return mapped_master_faces==slave_face_keys
    end
    master_triangles,master_quadrangles=surface_cells[master]
    slave_triangles,slave_quadrangles=surface_cells[slave]
    (matches(master_triangles,slave_triangles) &&
     matches(master_quadrangles,slave_quadrangles)) || throw(ArgumentError(
        "$caller: periodic Surface[$slave]/Surface[$master] face topology " *
        "does not match under the affine node map"))
    return mapping
end

function _model_projection_periodic_surface_links(
    m::GeoModel,mesh,constraints,point_nodes,curve_entries,
    surface_nodes,caller::AbstractString;
    curves=Set{Int}(keys(curve_entries)),
    surface_cells::Union{Nothing,Dict{Int,_ModelProjectionSurfaceCells}}=nothing)
    # Upstream serializes each slave GEdge's master — the relation its last
    # `GEdge::setMeshMaster` call installed, declared or induced inside
    # `GFace::setMeshMaster`, which is the stored dim-1 relation — and each
    # GVertex's master, set by those same calls (last wins,
    # `_model_periodic_endpoint_relations`). Emit both for the relations
    # between curves of this projection, one record per slave entity as MSH
    # requires; the surface pairs below only add their dim-2 maps.
    relations=ModelPeriodicConstraint[]
    for constraint in _model_all_periodic_constraints(m)
        constraint.dim==1 || continue
        Int(constraint.slave_entity) in curves &&
            Int(constraint.master_entity) in curves || continue
        push!(relations,constraint)
    end
    sort!(relations;by=constraint->Int(constraint.slave_entity))
    links=MixedPeriodicLink[]
    endpoints=_model_periodic_endpoint_relations(m,relations)
    for slave in sort!(collect(keys(endpoints)))
        master,relation=endpoints[slave]
        haskey(point_nodes,slave) && haskey(point_nodes,master) ||
            throw(ErrorException(
                "$caller: periodic point entity is absent from projection"))
        constraint=ModelPeriodicConstraint(
            0,Int32(slave),Int32(master),relation.affine,false,relation.atol)
        mapping=(master_entity=master,
                 slave_nodes=Int32[point_nodes[slave]],
                 master_nodes=Int32[point_nodes[master]],affine=relation.affine)
        _model_mapping_matches(m,mesh,constraint,mapping,caller;exact=false)
        push!(links,MixedPeriodicLink(
            0,slave,master,mapping.slave_nodes,mapping.master_nodes;
            affine=relation.affine))
    end
    # A relation cycle's members can legitimately be absent from the mesh —
    # upstream's deferred copy starves them and still serializes the link with
    # an empty node list.
    starved_curves=_model_periodic_starved(
        Iterators.filter(
            constraint->constraint.dim==1,_model_all_periodic_constraints(m)))
    for relation in relations
        slave=Int(relation.slave_entity);master=Int(relation.master_entity)
        if !(haskey(curve_entries,slave) && haskey(curve_entries,master))
            slave in starved_curves || throw(ErrorException(
                "$caller: periodic curve entity is absent from projection"))
            push!(links,MixedPeriodicLink(
                1,slave,master,Int32[],Int32[];affine=relation.affine))
            continue
        end
        # `reversed` orders a transform-free pair's parameters; a transform
        # pairs the nodes geometrically.
        mapping=_model_periodic_curve_entry_mapping(
            m,mesh,slave,master,relation.affine,relation.atol,
            curve_entries[slave],curve_entries[master],caller;
            reversed=relation.affine===nothing && relation.reversed)
        push!(links,MixedPeriodicLink(
            1,slave,master,mapping.slave_nodes,mapping.master_nodes;
            affine=relation.affine))
    end
    for constraint in constraints
        slave=Int(constraint.slave_entity)
        master=Int(constraint.master_entity)
        mapping=surface_cells===nothing ?
            _model_periodic_surface_nodes(m,mesh,constraint) :
            _model_periodic_surface_nodes_2d(
                m,mesh,constraint,surface_nodes,surface_cells,caller)
        Set(mapping.slave_nodes)==surface_nodes[slave] || throw(ErrorException(
            "$caller: periodic Surface[$slave] mapping omits classified nodes"))
        Set(mapping.master_nodes)==surface_nodes[master] || throw(ErrorException(
            "$caller: periodic Surface[$master] mapping omits classified nodes"))
        _model_mapping_matches(m,mesh,constraint,mapping,caller;exact=false)
        push!(links,MixedPeriodicLink(
            2,constraint.slave_entity,constraint.master_entity,
            mapping.slave_nodes,mapping.master_nodes;
            affine=constraint.affine))
    end
    return links
end

# Classified volume projection input contract. A `Mesh` must be pure
# tetrahedra; a `MixedMesh` (e.g. a recombined transfinite part) carries
# tetrahedron/hexahedron/prism `ElementBlock`s only — every cell untagged,
# positively oriented, and of a supported linear MSH type. Both return the
# volume-cell count.
function _volume_projection_contract(mesh::Mesh,caller::AbstractString)
    nsegs(mesh)==0 || throw(ArgumentError(
        "$caller: volume input must not contain explicit segment cells"))
    ntris(mesh)==0 || throw(ArgumentError(
        "$caller: volume input must not contain explicit triangle cells"))
    ntets(mesh)>0 || throw(ArgumentError(
        "$caller: volume input must contain tetrahedron cells"))
    all(iszero,mesh.tet_tag) || throw(ArgumentError(
        "$caller: input tetrahedron tags must be zero; physical ownership comes from the model"))
    return ntets(mesh)
end

function _volume_projection_contract(mesh::MixedMesh,caller::AbstractString)
    cell_count=0
    for block in mesh.blocks
        block isa ElementBlock || throw(ArgumentError(
            "$caller: volume input must not contain non-element cell blocks"))
        dim=msh_dimension(Int(block.msh))
        dim==0 && throw(ArgumentError(
            "$caller: volume input must not contain explicit point cells"))
        dim==1 && throw(ArgumentError(
            "$caller: volume input must not contain explicit segment cells"))
        dim==2 && throw(ArgumentError(
            "$caller: volume input must not contain explicit surface cells"))
        haskey(_VOLUME_CELL_FACES,Int(block.msh)) || throw(ArgumentError(
            "$caller: MSH $(block.msh) volume cells are unsupported"))
        all(iszero,block.tags) || throw(ArgumentError(
            "$caller: input volume cell tags must be zero; physical " *
            "ownership comes from the model"))
        # Flat cells pass (`_model_input_diagnostic`); inverted ones do not.
        @inbounds for cell in axes(block.nodes,2)
            _volume_cell_signed_volume(
                mesh.coords,block.nodes,cell,Int(block.msh))>=0 ||
                throw(ArgumentError(
                    "$caller: MSH $(block.msh) cell $cell has invalid " *
                    "cell topology or winding (inverted)"))
        end
        cell_count+=size(block.nodes,2)
    end
    cell_count>0 || throw(ArgumentError(
        "$caller: volume input must contain volume cells"))
    return cell_count
end

function _model_volume_to_mixed(m::GeoModel,mesh,volume::Int;
    _extrude_scope=nothing,_mesh_input=nothing)
    caller="model_to_mixed"
    haskey(m.volumes,volume) || throw(ArgumentError(
        "$caller: unknown Volume[$volume]"))
    diagnostic=_model_input_diagnostic(mesh)
    diagnostic.ok || throw(ArgumentError(
        "$caller: input mesh is invalid — "*join(diagnostic.messages,"; ")))
    actual=_model_mesh_actual_projection(m,mesh,3,volume,caller)
    actual===nothing || return actual
    authority=m.meshing.mesh_authority
    emitted=authority===nothing ? nothing : _model_mesh_emitted_projection(
        m,mesh,3,volume,authority.emitted_geometry,caller)
    emitted===nothing || return emitted
    volume_cell_count=_volume_projection_contract(mesh,caller)
    nonew=_extrude_is_nonew(_extrude_gate(m,3,volume)) ?
        _extrude_nonew_projection_context(m,mesh,volume,caller;scope=_extrude_scope) :
        nothing

    explicit_geometry=(nonew!==nothing || isempty(m.volumes[volume]) ||
        (_implicit_volume_surface(m,volume) &&
         !_model_volume_uses_meshadapt(m,volume,caller))) ? nothing :
        _model_explicit_volume_geometry(m,volume,caller;_mesh_input,
            _boundary_regrade=false,_extrude_scope)
    if nonew===nothing
        domain_surface=explicit_geometry===nothing ?
            _volume_surface(m,volume,caller) : explicit_geometry.surface
        # A geometry-receipt input carries the carrier's coordinate convention
        # — emitter arithmetics can differ by an ulp from a fresh boundary
        # re-mesh on slanted model edges — so certify against the carrier's
        # own typed boundary when one exists.
        domain_surface=_model_carrier_domain_surface(m,volume,domain_surface,caller)
        fills_volume,fill_reason=_certify_surface_fill(domain_surface,mesh)
        fills_volume || throw(ArgumentError(
            "$caller: input volume mesh does not fill Volume[$volume] — $fill_reason"))
    end
    explicit_geometry===nothing || _model_certify_explicit_volume_semantics(
        mesh,volume,explicit_geometry.expected_volume,
        explicit_geometry.comparison_scale,caller)

    point_tags,curve_tags,surface_tags,
    surface_embedded_points,surface_embedded_curves,boundary_surfaces=
        _model_volume_embedding_inventory(m,volume,caller)
    periodic_surfaces=
        _model_volume_periodic_surface_constraints(m,volume,caller)
    boundary_surface_tags=abs.(boundary_surfaces)
    boundary_surface_set=Set(boundary_surface_tags)
    projection_surface_tags=vcat(
        boundary_surface_tags,
        Int[surface for surface in surface_tags
            if !(surface in boundary_surface_set)])
    cell_edges=nonew===nothing ? _volume_edge_set(mesh) : nonew.edges
    point_nodes=Dict{Int,Int32}()
    node_points=Dict{Int32,Int}()
    curve_entries=Dict{Int,Vector{Tuple{Float64,Int}}}()
    line_cells=NTuple{2,Int32}[]
    line_entities=Int32[]
    claimed_edges=Set{NTuple{2,Int32}}()
    # A closed two-node loop emits the same edge from both its links — only
    # an edge owned by a *different* curve conflicts.
    edge_owners=Dict{NTuple{2,Int32},Int32}()
    # Foreign-curve-owned vertices are not chain candidates — two distinct
    # curves can pinch within the chain audit's projection tolerance.
    curve_owned=nonew===nothing ? _curve_owned_coordinates(m,curve_tags,caller) : nothing
    function classify_curve!(curve,chain_edges)
        entries=nonew===nothing ? _model_projection_tet_curve_nodes(
            m,mesh,curve,cell_edges,caller;
            owned=curve_owned,edges=chain_edges) : nonew.curves[curve]
        closed=m.curves[curve][1]==m.curves[curve][2]
        # Resolve the whole edge list and audit foreign ownership before
        # committing anything — a nested curve retries on the tet-edge
        # complex when its sheet chain does not conform, and a mid-loop
        # throw must not leave this curve's cells half-committed.
        cells=NTuple{2,Int32}[]
        # A self-overlapping curve (coincident links, digon close) covers the
        # same edge twice parametrically — it is still one element.
        seen=Set{NTuple{2,Int32}}()
        for index in 1:(closed ? length(entries) : length(entries)-1)
            first_node=Int32(entries[index][2])
            second_node=Int32(entries[index<length(entries) ?
                                          index+1 : 1][2])
            edge=first_node<second_node ? (first_node,second_node) :
                                          (second_node,first_node)
            edge in seen && continue
            owner=get(edge_owners,edge,Int32(0))
            (owner==Int32(0) || owner==Int32(curve)) ||
                throw(ArgumentError(
                    "$caller: mesh edge $edge belongs to multiple model curves"))
            push!(seen,edge)
            owner==Int32(0) && push!(cells,(first_node,second_node))
        end
        curve_entries[curve]=entries
        start_point,stop_point=m.curves[curve]
        _model_projection_point!(
            point_nodes,node_points,start_point,entries[1][2],caller)
        closed || _model_projection_point!(
            point_nodes,node_points,stop_point,entries[end][2],caller)
        for edge_cell in cells
            edge=edge_cell[1]<edge_cell[2] ? edge_cell :
                                           (edge_cell[2],edge_cell[1])
            edge_owners[edge]=Int32(curve)
            push!(claimed_edges,edge)
            push!(line_cells,edge_cell)
            push!(line_entities,Int32(curve))
        end
        return nothing
    end
    # Curves nested in an embedded surface defer until that sheet's faces are
    # classified — their realized chain must follow the sheet's own edges.
    nested_in=Dict{Int,Int}()
    deferred_curves=Int[]
    for surface in surface_tags, curve in surface_embedded_curves[surface]
        nested_in[curve]=surface
    end
    for curve in curve_tags
        haskey(nested_in,curve) && (push!(deferred_curves,curve); continue)
        classify_curve!(curve,cell_edges)
    end
    for point in point_tags
        haskey(point_nodes,point) && continue
        node=_model_projection_embedded_point_node(m,mesh,point,1e-12,caller)
        _model_projection_point!(point_nodes,node_points,point,node,caller)
    end

    claimed_faces=Set{NTuple{N,Int32} where N}()
    nonew===nothing || sizehint!(claimed_faces,length(nonew.boundary))
    surface_cells=(NTuple{N,Int32} where N)[]
    surface_entities=Int32[]
    surface_nodes=Dict{Int,Set{Int32}}()
    surface_edges=Dict{Int,Set{NTuple{2,Int32}}}()
    mesh_boundary_faces,face_orders=nonew===nothing ?
        _volume_cell_boundary_faces(mesh) :
        (nonew.boundary,Dict{NTuple{N,Int32} where N,NTuple{N,Int32} where N}())
    claimed_boundary_faces=Set{NTuple{N,Int32} where N}()
    nonew===nothing || sizehint!(claimed_boundary_faces,length(nonew.boundary))
    for surface in projection_surface_tags
        faces=if nonew!==nothing
            faces=nonew.surfaces[surface]
            for face in faces
                key=_model_projection_face_key(face)
                key in claimed_faces && throw(ArgumentError(
                    "$caller: mesh face $key belongs to multiple model surfaces"))
                push!(claimed_faces,key)
            end
            faces
        elseif surface in boundary_surface_set
            _model_projection_boundary_surface_faces!(
                claimed_faces,mesh_boundary_faces,m,mesh,surface,caller;
                face_orders=face_orders)
        else
            _model_projection_volume_surface_faces!(
                claimed_faces,m,mesh,surface,caller)
        end
        nodes,edges=_model_projection_face_topology(faces)
        surface_nodes[surface]=nodes
        surface_edges[surface]=edges
        for face in faces
            key=_model_projection_face_key(face)
            if surface in boundary_surface_set
                key in mesh_boundary_faces || throw(ArgumentError(
                    "$caller: boundary Surface[$surface] contains internal " *
                    "tetrahedron face $key"))
                push!(claimed_boundary_faces,key)
            end
            push!(surface_cells,face)
            push!(surface_entities,Int32(surface))
        end
    end
    if !isempty(boundary_surfaces) && claimed_boundary_faces!=mesh_boundary_faces
        missing=sort!(collect(setdiff(mesh_boundary_faces,claimed_boundary_faces)))
        extra=sort!(collect(setdiff(claimed_boundary_faces,mesh_boundary_faces)))
        detail=!isempty(missing) ? "unclassified boundary face $(first(missing))" :
                                  "non-boundary face $(first(extra)) was classified"
        throw(ArgumentError(
            "$caller: explicit Volume[$volume] shell does not exactly cover " *
            "the tetrahedron boundary — $detail"))
    end
    for curve in deferred_curves
        sheet=nested_in[curve]
        haskey(surface_edges,sheet) || throw(ArgumentError(
            "$caller: embedded Surface[$sheet] carrying Curve[$curve] is " *
            "not classified"))
        sheet_edges=surface_edges[sheet]
        # Prefer a chain realized through the sheet's own face edges — the
        # strict upstream embedding topology. Sheet recovery only preserves
        # face coverage, so an unconforming chord falls back to the volume's
        # edge complex and its edges are registered into the sheet complex.
        try
            classify_curve!(curve,sheet_edges)
        catch err
            err isa InterruptException && rethrow()
            (err isa ArgumentError || err isa ErrorException) || rethrow()
            classify_curve!(curve,cell_edges)
        end
        entries=curve_entries[curve]
        closed=m.curves[curve][1]==m.curves[curve][2]
        for index in 1:(closed ? length(entries) : length(entries)-1)
            first_node=Int32(entries[index][2])
            second_node=Int32(entries[index<length(entries) ?
                                          index+1 : 1][2])
            push!(sheet_edges,first_node<second_node ?
                  (first_node,second_node) : (second_node,first_node))
        end
    end
    for surface in surface_tags
        _model_projection_validate_nested_surface(
            surface,surface_nodes[surface],surface_edges[surface],
            point_nodes,curve_entries,surface_embedded_points[surface],
            surface_embedded_curves[surface],caller)
    end
    # A relation emits local node links only when both endpoint surfaces are
    # classified in this Region's projection; a cross-Region master's rows
    # live on its own Region and the assembled output publishes the relation
    # from the produced surface parts.
    periodic_links=_model_projection_periodic_surface_links(
        m,mesh,[constraint for constraint in periodic_surfaces
            if haskey(surface_nodes,Int(constraint.master_entity))],
        point_nodes,curve_entries,surface_nodes,caller)

    node_entities=fill((3,Int32(volume)),nnodes(mesh))
    for (point,node) in point_nodes
        node_entities[node]=(0,Int32(point))
    end
    for curve in curve_tags
        for (_,node) in curve_entries[curve]
            owner=node_entities[node]
            if owner[1]==3
                node_entities[node]=(1,Int32(curve))
            elseif owner[1]==0 || owner==(1,Int32(curve))
                continue
            else
                throw(ArgumentError(
                    "$caller: mesh node $node belongs to Curves[$(owner[2])] and [$curve]"))
            end
        end
    end
    for (cell,surface) in zip(surface_cells,surface_entities),node in cell
        owner=node_entities[node]
        if owner[1]==3
            node_entities[node]=(2,surface)
        elseif owner[1] in (0,1) || owner==(2,surface)
            continue
        else
            throw(ArgumentError(
                "$caller: mesh node $node belongs to Surfaces[$(owner[2])] and [$surface]"))
        end
    end

    total_elements=0
    for count in (length(point_tags),length(line_cells),
                  length(surface_cells),volume_cell_count)
        total_elements=try Base.checked_add(total_elements,count) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("$caller: projected element count overflows Int"))
        end
    end
    total_elements<=typemax(Int32) || throw(ArgumentError(
        "$caller: projected element count exceeds the Int32 MSH limit"))

    entities=Dict{Tuple{Int,Int},MixedEntity}()
    projected_groups=Set{Tuple{Int,Int}}()
    point_physical=Vector{Int32}(undef,length(point_tags))
    for (index,point) in pairs(point_tags)
        tags=_model_projection_physical_tags(m,0,point)
        point_physical[index]=_model_projection_legacy_tag(tags)
        union!(projected_groups,((0,Int(tag)) for tag in tags))
        node=point_nodes[point]
        coordinate=(mesh.coords[1,node],mesh.coords[2,node],mesh.coords[3,node])
        entities[(0,point)]=_model_mesh_entity_metadata(m,
            0,point,coordinate;physical_tags=tags)
    end

    line_matrix=Matrix{Int32}(undef,2,length(line_cells))
    line_physical=Vector{Int32}(undef,length(line_cells))
    curve_physical=Dict{Int,Vector{Int32}}()
    for curve in curve_tags
        tags=_model_projection_physical_tags(m,1,curve)
        curve_physical[curve]=tags
        union!(projected_groups,((1,Int(tag)) for tag in tags))
        nodes=Int32[entry[2] for entry in curve_entries[curve]]
        start_point,stop_point=m.curves[curve]
        entities[(1,curve)]=_model_mesh_entity_metadata(m,
            1,curve,_model_projection_bbox(mesh,nodes,caller);
            physical_tags=tags,
            boundaries=Int32[Int32(start_point),-Int32(stop_point)])
    end
    for (cell,(first_node,second_node)) in pairs(line_cells)
        line_matrix[1,cell]=first_node;line_matrix[2,cell]=second_node
        line_physical[cell]=_model_projection_legacy_tag(
            curve_physical[Int(line_entities[cell])])
    end

    surface_tri_indices=Int[]
    surface_quad_indices=Int[]
    for (index,cell) in pairs(surface_cells)
        length(cell)==3 ? push!(surface_tri_indices,index) :
                          push!(surface_quad_indices,index)
    end
    surface_memberships=Dict{Int,Vector{Int32}}()
    for surface in surface_tags
        tags=_model_projection_physical_tags(m,2,surface)
        surface_memberships[surface]=tags
        union!(projected_groups,((2,Int(tag)) for tag in tags))
        nodes=sort!(collect(surface_nodes[surface]))
        entities[(2,surface)]=MixedEntity(
            2,surface,_model_projection_bbox(mesh,nodes,caller);
            physical_tags=tags,
            boundaries=_model_projection_surface_boundaries(m,surface),
            embedded_curves=surface_embedded_curves[surface])
    end

    volume_tags=_model_projection_physical_tags(m,3,volume)
    union!(projected_groups,((3,Int(tag)) for tag in volume_tags))
    entities[(3,volume)]=_model_mesh_entity_metadata(m,
        3,volume,_model_projection_bbox(mesh,axes(mesh.coords,2),caller);
        physical_tags=volume_tags,boundaries=Int32.(boundary_surfaces))
    volume_physical=_model_projection_legacy_tag(volume_tags)

    blocks=ElementBlock[]
    block_entities=Vector{Int32}[]
    if !isempty(point_tags)
        point_matrix=reshape(Int32[point_nodes[tag] for tag in point_tags],1,:)
        push!(blocks,ElementBlock(15,point_matrix,point_physical))
        push!(block_entities,Int32.(point_tags))
    end
    if !isempty(line_cells)
        push!(blocks,ElementBlock(1,line_matrix,line_physical))
        push!(block_entities,line_entities)
    end
    for (indices,msh_type) in
            ((surface_tri_indices,2),(surface_quad_indices,3))
        isempty(indices) && continue
        arity=msh_type==2 ? 3 : 4
        cell_matrix=Matrix{Int32}(undef,arity,length(indices))
        cell_physical=Vector{Int32}(undef,length(indices))
        cell_entities=Int32[]
        for (index,cell_index) in pairs(indices)
            face=surface_cells[cell_index]
            for slot in 1:arity
                cell_matrix[slot,index]=face[slot]
            end
            entity=surface_entities[cell_index]
            cell_physical[index]=_model_projection_legacy_tag(
                surface_memberships[Int(entity)])
            push!(cell_entities,entity)
        end
        push!(blocks,ElementBlock(msh_type,cell_matrix,cell_physical))
        push!(block_entities,cell_entities)
    end
    if mesh isa Mesh
        push!(blocks,ElementBlock(4,mesh.tets,
                                  fill(volume_physical,ntets(mesh))))
        push!(block_entities,fill(Int32(volume),ntets(mesh)))
    else
        # Volume blocks keep the input's native cell families (tet/hex/prism).
        for block in mesh.blocks
            ncells=size(block.nodes,2)
            push!(blocks,ElementBlock(Int(block.msh),block.nodes,
                                      fill(volume_physical,ncells)))
            push!(block_entities,fill(Int32(volume),ncells))
        end
    end

    external_node_tags=UInt64.(1:nnodes(mesh))
    external_element_tags=_model_projection_external_elements(blocks)
    node_parametric=Union{Nothing,NodeParameter}[
        nothing for _ in 1:nnodes(mesh)]
    data=Elements._native_mixed_entity_data(
        entities;node_entities=node_entities,node_parametric=node_parametric,
        external_node_tags=external_node_tags,block_entities=block_entities,
        external_element_tags=external_element_tags)
    names=Dict{Tuple{Int,Int},String}()
    for key in sort!(collect(projected_groups))
        haskey(m.physical_names,key) && (names[key]=m.physical_names[key])
    end
    output=MixedMesh(
        mesh.coords,blocks;physical_names=names,entity_data=data,
        elementary_entities=block_entities,periodic_links=periodic_links)
    output_diagnostic=validate(output)
    output_diagnostic.ok || throw(ErrorException(
        "$caller: invalid projected mixed mesh — " *
        join(output_diagnostic.messages,"; ")))
    nonew===nothing || (m.curve_params=nonew.curve_params)
    return output
end

"""
    model_to_mixed(model, mesh, entity_dim, entity_tag) -> MixedMesh

Project a validated native surface (`entity_dim=2`) or volume (`entity_dim=3`)
simplex mesh into classified MSH2/MSH4 cells. The three-argument method remains
the surface convenience form. Volume projection first certifies that the tetrahedron
boundary fills the selected native solid. Explicit volumes additionally require
their modeled surfaces to classify every tetrahedron boundary face exactly once.
The result emits boundary and embedded point/curve/surface cells and their entity
hierarchy, including nested Point/Line-In-Surface constraints. Periodic explicit
volume boundaries retain their surface maps and induced boundary point/curve forest.
Gmsh 4.15.2 has no
serialized volume-embedding relation; MSH4 classification, signed volume boundaries,
its Curve-In-Surface relation, and MSH2 cell ownership remain available.
"""
function model_to_mixed(
    m::GeoModel,mesh::Union{Mesh,MixedMesh},entity_dim::Integer,
    entity_tag::Integer;_extrude_scope=nothing,_mesh_input=nothing)
    caller="model_to_mixed"
    dim=_dimension(entity_dim,caller)
    dim in (2,3) || throw(ArgumentError(
        "$caller: classified projection supports only surface or volume entities"))
    tag=_tag(entity_tag,caller,dim)
    return dim==2 ? model_to_mixed(m,mesh,tag;_extrude_scope=_extrude_scope) :
                    _model_volume_to_mixed(m,mesh,tag;_extrude_scope=_extrude_scope,_mesh_input)
end

function _node_at(mesh, p; atol=1e-12)
    @inbounds for i in 1:nnodes(mesh)
        hypot(mesh.coords[1,i]-p[1],mesh.coords[2,i]-p[2],mesh.coords[3,i]-p[3])<=atol && return i
    end
    return 0
end

# Full-3D point-to-segment test: the squared cross-product magnitude measures
# the off-line distance, so no projection-axis choice is needed and the check is
# correct on any coordinate plane or embedded chord.
function _on_segment(x, p, q; atol=1e-12)
    vx=q[1]-p[1];vy=q[2]-p[2];vz=q[3]-p[3]
    wx=x[1]-p[1];wy=x[2]-p[2];wz=x[3]-p[3]
    L2=muladd(vx,vx,muladd(vy,vy,vz*vz))
    L2>0 || return hypot(wx,wy,wz)<=atol
    cx=vy*wz-vz*wy;cy=vz*wx-vx*wz;cz=vx*wy-vy*wx
    muladd(cx,cx,muladd(cy,cy,cz*cz))<=(atol*sqrt(L2))^2 || return false
    t=muladd(wx,vx,muladd(wy,vy,wz*vz))/L2
    return -atol<=t<=1+atol
end

function _mesh_covers_segment(mesh::Union{Mesh,MixedMesh}, p, q; atol=1e-12)
    a=_node_at(mesh,p; atol=atol); b=_node_at(mesh,q; atol=atol)
    a==0 && return false; b==0 && return false
    a==b && return true
    adj=Dict{Int,Vector{Int}}()
    # Recombined Surfaces contain triangle and quadrangle blocks. Only the
    # actual cell perimeters certify an embedded chain: a quad's absorbed
    # diagonal cannot stand in for a retained Curve cell.
    @inbounds for (first,last) in _model_projection_triangle_edges(mesh)
        i=Int(first); j=Int(last)
        pi=(mesh.coords[1,i],mesh.coords[2,i],mesh.coords[3,i])
        pj=(mesh.coords[1,j],mesh.coords[2,j],mesh.coords[3,j])
        (_on_segment(pi,p,q; atol=atol) &&
         _on_segment(pj,p,q; atol=atol)) || continue
        push!(get!(Vector{Int}, adj, i), j)
        push!(get!(Vector{Int}, adj, j), i)
    end
    seen=falses(nnodes(mesh)); qn=Int[a]; seen[a]=true; head=1
    while head<=length(qn)
        v=qn[head]; head+=1
        v==b && return true
        for u in get(adj, v, Int[])
            seen[u] && continue
            seen[u]=true; push!(qn,u)
        end
    end
    return false
end

include("ModelMesh1D.jl")
include("ModelGmshCurvePointStorage.jl")
include("ModelGmshCurveIntegration.jl")
include("ModelNativeArcMesh.jl")
include("SurfacePointSizing.jl")
include("ModelSurfaceAlgorithms.jl")
include("ModelGmshSurfaceProducer.jl")
include("ModelMetricSurfaceProducer.jl")
include("ModelGmshSurfaceRecombine.jl")
include("ModelDiscreteFaceParam.jl")
include("ModelGmshFullQuad.jl")
include("ModelGmshBipartite.jl")
include("ModelTransfiniteSurfaceProducer.jl")
include("ModelTransfiniteRuledSurface.jl")
include("ModelNativeInitialTet.jl")
include("ModelNativeHybridQuad.jl")
include("ModelNativeTetgenArena.jl")
include("ModelNativeHybridRecovery.jl")
include("ModelNativeHybridLawson.jl")
include("ModelNativeHybridCarve.jl")
include("ModelNativeHybridUnflip.jl")
include("ModelNativeHybridInterior.jl")
include("ModelNativeHybridInsertion.jl")
include("ModelNativeHybridRelocate.jl")
include("ModelNativeHybridWinslow.jl")
include("ModelNativeHybridSizing.jl")
include("ModelNativeHybridEmbeddedPoint.jl")
include("ModelNativeHybridEmbeddedCurve.jl")
include("ModelNativeHybridEmbeddedSurface.jl")
include("ModelNativeHybridEmbeddedConstraints.jl")
include("ModelNativeHybridVolume.jl")
include("ModelNativeHybridComponents.jl")
include("ModelNativeHybridBatch.jl")
include("ModelVolumeAlgorithms.jl")
include("ModelHxtVolume.jl")

function _surface_recombine_physical_coords(mesh,frame,canonical)
    coords=Matrix{Float64}(undef,3,size(mesh.coords,2))
    for node in axes(mesh.coords,2)
        u=mesh.coords[1,node];v=mesh.coords[2,node]
        lifted=get(canonical,(u==0 ? 0.0 : u,v==0 ? 0.0 : v),nothing)
        if lifted===nothing
            point=_surface_metric_lift(frame,u,v)
            coords[1,node]=point[1]
            coords[2,node]=point[2]
            coords[3,node]=point[3]
        else
            coords[1,node]=lifted[1]
            coords[2,node]=lifted[2]
            coords[3,node]=lifted[3]
        end
    end
    return coords
end

function _mesh_model_surface_once(m::GeoModel,t::Int,forced,min_angle_deg,
                                  caller::AbstractString;
                                  size_field::Union{Nothing,AbstractSizeField}=
                                      nothing,
                                  _mesh1d_options=nothing,
                                  _mesh_input=nothing,
                                  _mesh_node_high_water=nothing,
                                  _mesh_element_high_water=UInt64(0),
                                  _return_surface_production=false,
                                  _geometry_points=nothing,
                                  _boundary_regrade::Bool=true,
                                  param_sizes::Dict{Tuple{Int,Float64},
                                                   Float64}=
                                      Dict{Tuple{Int,Float64},Float64}(),
                                  _periodic_positions=nothing)
    if haskey(m.meshing.transfinite_surfaces,t) &&
       _model_transfinite_source_admitted(m,t,_mesh_input,caller)
        return _transfinite_surface_mesh(
            m,t,param_sizes,caller;size_field,_mesh_input,_mesh_node_high_water,
            _return_surface_production,_geometry_points),NTuple{2,Int}[]
    end
    # Compile an unstructured producer only after transfinite admission fails.
    (Base.inferencebarrier(_mesh_model_surface_unstructured_once)(m,t,forced,min_angle_deg,caller;
        size_field,_mesh1d_options,_mesh_input,_mesh_node_high_water,_mesh_element_high_water,
        _return_surface_production,_geometry_points,_boundary_regrade,param_sizes,_periodic_positions))::Tuple{Union{Mesh,MixedMesh,_ModelSurfaceProduction},Vector{NTuple{2,Int}}}
end

function _mesh_model_surface_unstructured_once(m::GeoModel,t::Int,forced,min_angle_deg,
                                  caller::AbstractString;
                                  size_field::Union{Nothing,AbstractSizeField}=
                                      nothing,
                                  _mesh1d_options=nothing,
                                  _mesh_input=nothing,
                                  _mesh_node_high_water=nothing,
                                  _mesh_element_high_water=UInt64(0),
                                  _return_surface_production=false,
                                  _geometry_points=nothing,
                                  _boundary_regrade::Bool=true,
                                  param_sizes::Dict{Tuple{Int,Float64},
                                                   Float64}=
                                      Dict{Tuple{Int,Float64},Float64}(),
                                  _periodic_positions=nothing)
    algorithm=_normal_surface_mesh_algorithm(m,t,caller;metric=true)
    # Every built-in Plane producer below emits its mean-plane frame's
    # winding; `_gmsh_native_builtin_plane_orientation` is orientMeshGFace.
    if algorithm==1 && (_return_surface_production || _mesh_input!==nothing) &&
       _gmsh_native_meshadapt_admitted(m,t)
        options=_model_algorithm_size_options(m,_mesh1d_options,caller)
        production=_gmsh_native_meshadapt_surface(m,t,options,_mesh_input,
            _mesh_node_high_water,caller;size_field,
            element_high_water=_mesh_element_high_water,forced,
            _periodic_positions)
        return _gmsh_native_builtin_plane_orientation(m,t,production,caller),
            get(m.embeds,(2,t),NTuple{2,Int}[])
    end
    algorithm==1 && return _gmsh_native_builtin_plane_orientation(m,t,
        ((Base.inferencebarrier(_meshadapt_surface_algorithm_mesh)(m,t,caller;
        size_field,_mesh_input,_mesh1d_options,_mesh_node_high_water,
        _mesh_element_high_water,_boundary_regrade))::_ModelSurfaceProduction),caller),
        get(m.embeds,(2,t),NTuple{2,Int}[])
    # Upstream's algorithm 7 (BAMG) selects the native metric-driven surface
    # construction: the conforming tensor-bisection producer, fed by the
    # selected tensor background field or the isotropic scalar-context metric.
    # Non-planar and other unsupported Surface contexts reject through its
    # admission contract rather than being silently substituted.
    algorithm==7 && return _gmsh_native_builtin_plane_orientation(m,t,
        ((Base.inferencebarrier(_metric_surface_algorithm_mesh)(m,t,caller;
        size_field=size_field,_mesh_input=_mesh_input,
        _mesh1d_options=_mesh1d_options,
        _mesh_node_high_water=_mesh_node_high_water,
        _mesh_element_high_water=_mesh_element_high_water,
        _boundary_regrade=_boundary_regrade))::_ModelSurfaceProduction),caller),
        get(m.embeds,(2,t),NTuple{2,Int}[])
    geometry=get(m.surface_geometry,t,nothing)
    builtin_plane=_surface_type(m,t)===:plane &&
        (geometry===nothing || !hasproperty(geometry,:occ))
    native_plane=builtin_plane || (_surface_type(m,t)===:plane &&
        geometry!==nothing && hasproperty(geometry,:occ) && geometry.occ===:plane)
    # Every caller — the plain surface pass, a structured region meshing its
    # source (`_mesh_input`) and a naked model call, whose producer meshes
    # its own Points and Curves — gets the same native producer, so a
    # surface is the mesh Gmsh gives it whichever path asks.
    # A ruled patch keeps its own chart for the initial mesh too: the plane
    # producer needs a Plane parametrization.
    ruled_initial=algorithm==3 && _surface_type(m,t) in (:ruled,:tric) &&
        _gmsh_native_ruled_admitted(m,t,algorithm)
    if (algorithm==3 && !ruled_initial) || native_plane
        options=_model_algorithm_size_options(m,_mesh1d_options,caller)
        production=_gmsh_native_initial_surface(m,t,options,_mesh_input,
            _mesh_node_high_water,caller;algorithm,size_field,
            element_high_water=_mesh_element_high_water,forced,
            _periodic_positions)
        return _gmsh_native_builtin_plane_orientation(m,t,production,caller),
            get(m.embeds,(2,t),NTuple{2,Int}[])
    end
    # A declared `Surface` is a `RuledSurface` GFace in Gmsh whether or not its
    # boundary is coplanar: `meshGenerator` meshes its own ruled parameters.
    if _surface_type(m,t) in (:ruled,:tric) &&
       _gmsh_native_ruled_admitted(m,t,algorithm)
        options=_model_algorithm_size_options(m,_mesh1d_options,caller)
        production=_gmsh_native_ruled_surface(m,t,options,_mesh_input,
            _mesh_node_high_water,caller;algorithm,size_field,
            element_high_water=_mesh_element_high_water,forced,
            _periodic_positions)
        return production,get(m.embeds,(2,t),NTuple{2,Int}[])
    end
    plane=_model_surface_plane_admission(m,t,caller)
    # A genuinely warped ruled patch has no planar projection: mesh its own
    # parameter domain with the ruled lift and metric, the way upstream's
    # `RuledSurface` GFace triangulates inside `parBounds`.
    if plane===nothing
        return _model_ruled_surface_mesh(m,t,forced,caller;
            size_field=size_field,_mesh1d_options=_mesh1d_options,
            param_sizes=param_sizes,_periodic_positions=_periodic_positions,
            algorithm=algorithm)
    end
    frame=_surface_metric_frame(plane)
    raw_xs,raw_ys,markers,segs,embedded,internal,index,raw_canonical=
        _surface_pslg(m,t,forced,caller;param_sizes=param_sizes,plane=plane,
            _periodic_positions)
    xs,ys,canonical=_surface_metric_pslg(
        frame,raw_xs,raw_ys,raw_canonical,caller,t)
    T=constrained_delaunay(xs,ys,segs; internal_segments=internal)
    options=_model_algorithm_size_options(m,_mesh1d_options,caller)
    interior=if algorithm==6 && _model_factory_surface_encoding(m,t)
        _model_factory_surface_refine!(m,T,xs,ys,segs,markers,embedded,index,
                                       plane,size_field,t,caller)
    else
        bgm_size=_ModelSurfaceBackgroundSize(frame,
            _ModelAlgorithmBackgroundSize(m,2,t,options,size_field,caller))
        _surface_algorithm_refine!(m,T,xs,ys,segs,markers,embedded,index,
                                   bgm_size,algorithm,t,caller)
    end
    mesh=to_mesh(T; interior=interior)
    # Upstream `meshGFace` recombination ordering: recombine the freshly
    # generated triangles into quadrangles before per-entity smoothing and
    # reverse run. Embedded-curve chain segments are protected edges — a
    # recombined quad may never absorb them, the same contract upstream's
    # embedded-edge bookkeeping enforces.
    if _model_surface_recombined(m,t)
        algo=m.meshing.recombine_algo
        # Upstream `algoRecombine` (0 simple, 1 blossom — the default) is a
        # triangle-pairing pass; 2/3 run the full-quad pipelines that turn
        # leftover triangles into quadrangles with fresh Steiner nodes
        # (algo 2 additionally halves the 1-D mesh first) — a stage this
        # kernel does not implement, so those values fail explicitly.
        algo>=2 && throw(ArgumentError(
            "$caller: Mesh.RecombinationAlgorithm=$algo requests the " *
            "full-quad subdivision pipeline on Surface[$t], which is not " *
            "implemented — supported values are 0 (simple) and 1 " *
            "(blossom)"))
        angle=get(m.meshing.recombine,(2,t),45.0)
        # Native candidate priority and angle admission both use the world
        # coordinates published by the final lift, including interior nodes.
        physical_coords=_surface_recombine_physical_coords(mesh,frame,canonical)
        mesh=recombine_triangles(
            mesh;
            algorithm=algo==0 ? :greedy : :blossom,
            recombine_angle=angle,
            recombine_angle_coords=physical_coords,
            recombine_priority_coords=physical_coords,
            protected_edges=_embedded_protected_edges(mesh,xs,ys,internal))
    end
    mesh=_consume_surface_attributes(m,t,mesh,caller)
    # `to_mesh` packs the projected (u,v) coordinates into rows 1,2; scatter
    # them onto the kept axes and solve the dropped coordinate on the plane.
    @inbounds for node in axes(mesh.coords,2)
        u=mesh.coords[1,node];v=mesh.coords[2,node]
        # Entity-derived vertices keep their canonical 3-D coordinates —
        # upstream's GEdge/GVertex mesh vertices are shared objects, so the
        # two faces adjacent to a curve emit bitwise-identical nodes. Solving
        # the dropped axis through each face's own plane instead would leave
        # ~ulp mismatches that crack the shared boundary in a volume PLC.
        lifted=get(canonical,(u==0 ? 0.0 : u,v==0 ? 0.0 : v),nothing)
        if lifted===nothing
            point=_surface_metric_lift(frame,u,v)
            mesh.coords[1,node]=point[1]
            mesh.coords[2,node]=point[2]
            mesh.coords[3,node]=point[3]
        else
            mesh.coords[1,node]=lifted[1]
            mesh.coords[2,node]=lifted[2]
            mesh.coords[3,node]=lifted[3]
        end
    end
    diag=validate(mesh)
    diag.ok || throw(ErrorException("$caller: invalid mesh — "*join(diag.messages,"; ")))
    _surface_cell_count(mesh)>0 || throw(ErrorException(
        "$caller: Surface[$t] produced no cells"))
    return mesh,embedded
end

# Dim-2 cell count on either surface representation — triangles for a
# simplex part, all dim-2 blocks for a recombined `MixedMesh`.
_surface_cell_count(mesh::Mesh)=ntris(mesh)
function _surface_cell_count(mesh::MixedMesh)
    total=0
    for block in mesh.blocks
        block isa ElementBlock && msh_dimension(block.msh)==2 ||
            continue
        total+=size(block.nodes,2)
    end
    return total
end

# `(msh_type, connectivity)` pairs for the dim-2 cells of either surface
# representation — one triangle pair for a simplex part, one entry per dim-2
# block for a recombined `MixedMesh` (block order preserved).
function _surface_dim2_blocks(mesh::Mesh)
    ntris(mesh)>0 ? Tuple{Int,Matrix{Int32}}[(2,mesh.tris)] :
                    Tuple{Int,Matrix{Int32}}[]
end
function _surface_dim2_blocks(mesh::MixedMesh)
    out=Tuple{Int,Matrix{Int32}}[]
    for block in mesh.blocks
        block isa ElementBlock && msh_dimension(block.msh)==2 ||
            continue
        push!(out,(block.msh,block.nodes))
    end
    return out
end

# Dim-3 cell count on either volume representation — tetrahedra for a
# simplex part, every dim-3 block for a recombined `MixedMesh`.
_volume_cell_count(mesh::Mesh)=ntets(mesh)
function _volume_cell_count(mesh::MixedMesh)
    total=0
    for block in mesh.blocks
        block isa ElementBlock && msh_dimension(block.msh)==3 ||
            continue
        total+=size(block.nodes,2)
    end
    return total
end

# The transfinite volume kernels emit their boundary sheets alongside the
# volume cells; a model part keeps only the volume cells because the boundary
# entities' own parts serialize the surface elements (and `model_to_mixed`
# re-derives boundary faces from the volume topology). A simplex part drops
# its `tris`; a recombined `MixedMesh` drops its dim-2 blocks, keeping the
# node list — including the compact layout's orphan nodes — so shared
# boundary nodes still deduplicate bitwise in the entity merge.
_volume_part_strip(mesh::Mesh)=Mesh(mesh.coords;tets=mesh.tets)
function _volume_part_strip(mesh::MixedMesh)
    blocks=MixedElementBlock[]
    for block in mesh.blocks
        block isa ElementBlock && msh_dimension(block.msh)==3 ||
            continue
        # Fresh block — the kernel's `volume_tag` is an entity label, not a
        # physical tag; the simplex strip likewise drops `tet_tag`.
        push!(blocks,ElementBlock(block.msh,block.nodes))
    end
    return MixedMesh(mesh.coords,blocks)
end

# `_volume_part_strip` of a kernel product nothing else holds: its volume
# cells and coordinates are handed over instead of copied (the kernel
# certified them), with fresh zero tags as above.
function _volume_part_strip_owned(mesh::MixedMesh)
    blocks=MixedElementBlock[]
    for block in mesh.blocks
        block isa ElementBlock && msh_dimension(block.msh)==3 || continue
        push!(blocks,ElementBlock(Elements._TRUSTED_MIXED_STORAGE,block.msh,block.nodes,
            zeros(Int32,size(block.nodes,2))))
    end
    return _model_transfinite_owned_mixed(mesh.coords,blocks)
end

# Embedded-curve constraint edges keyed by mesh node indices — recombination
# must not pair the two triangles sharing such an edge, because upstream
# keeps embedded chains visible as face-internal line edges. `internal`
# carries PSLG vertex pairs; `to_mesh` preserves the (u,v) coordinates
# bitwise, so a coordinate lookup resolves each endpoint's mesh node.
function _embedded_protected_edges(mesh,xs,ys,internal)
    isempty(internal) && return nothing
    loc=Dict{NTuple{2,Float64},Int32}()
    for node in 1:nnodes(mesh)
        loc[(mesh.coords[1,node],mesh.coords[2,node])]=Int32(node)
    end
    protected=Set{NTuple{2,Int32}}()
    for (a,b) in internal
        na=get(loc,(xs[a],ys[a]),nothing)
        nb=get(loc,(xs[b],ys[b]),nothing)
        na===nothing || nb===nothing ||
            push!(protected,_edge_key(na,nb))
    end
    return protected
end

# `GFace::getMeshSizeFromBoundary` (geo/GFace.cpp): a stored per-entity int
# attribute `>= 0` wins; absent or negative falls back to the global
# `lc_extend_from_boundary` (upstream's `-1` unset default). Upstream's signed
# enable rules then apply — `Extend1dMeshIn2dSurfaces` is on for a resolved
# value `> 0` or `== -2`, `Extend2dMeshIn3dVolumes` for `> 0` or `== -3`; mode
# 2 selects the smallest-incident-edge variant on the volume side.
function _resolved_extend_from_boundary(m::GeoModel,dim::Int,t::Int)
    stored=get(m.meshing.size_from_boundary,(dim,t),nothing)
    return stored===nothing || stored<0 ?
        m.meshing.lc_extend_from_boundary : stored
end

# Uniform fallback size for the extension-disabled surface path: the
# surface's PSLG characteristic length, matching the model-scale default
# Gmsh falls back to.
function _pslg_default_size(xs,ys,caller::AbstractString,t::Int)
    isempty(xs) && throw(ArgumentError(
        "$caller: Surface[$t] has no boundary points"))
    dx=maximum(xs)-minimum(xs);dy=maximum(ys)-minimum(ys)
    lc=hypot(dx,dy)
    (isfinite(lc) && lc>0) || throw(ArgumentError(
        "$caller: Surface[$t] has a degenerate bounding box"))
    return lc
end

# BGM_MeshSizeWithoutScaling assigns the callback's returned scalar directly.
# Its caller then applies CTX::lc, Min/Max, the nonpositive fallback and factors.
function _apply_size_callback(callback,dim::Int,tag::Int,x::Float64,
                              y::Float64,z::Float64,lc::Float64,
                              caller::AbstractString)
    h=try
        callback(dim,tag,x,y,z,lc)
    catch err
        err isa InterruptException && rethrow()
        throw(ErrorException(
            "$caller: mesh size callback failed for ($dim,$tag) at " *
            "($x,$y,$z): $(sprint(showerror,err))"))
    end
    h isa Real || throw(ErrorException(
        "$caller: mesh size callback returned a non-numeric value " *
        "$(repr(h)) for ($dim,$tag)"))
    h isa Bool && throw(ErrorException(
        "$caller: mesh size callback returned Bool for ($dim,$tag)"))
    return Float64(h)
end

# Post-refinement attribute passes for a surface mesh: the canonical plane
# orientation, then `reverse` flips the cell orientation, matching Gmsh's
# `setReverse` semantics. The per-Surface `Smoother`/`setSmoothing` count is
# not consumed here: upstream reads `transfiniteSmoothing` only in
# `meshGFaceTransfinite` (meshGFaceTransfinite.cpp 677-685), as the elliptic
# sweeps over a transfinite grid's (u,v) chart that Tessella's transfinite
# kernels run themselves (`_transfinite_surface_smoothing`). Gmsh documents
# the attribute as transfinite-only, and an unstructured surface meshes the
# same with or without it.
function _consume_surface_attributes(m::GeoModel,t::Int,mesh,
                                     caller::AbstractString)
    mesh=_model_orientation_canonical_plane(m,t,mesh,caller)
    get(m.meshing.reverse,(2,t),false) &&
        (mesh=_reversed_surface_mesh(mesh,caller,t))
    return mesh
end

# `GEntity::reverse` per family: a triangle swaps its last two vertices, a
# quadrangle swaps the second and fourth (the `(a,b,c,d) -> (a,d,c,b)` flip).
# Non-2-D blocks are untouched — curve reversal is a separate attribute.
function _reversed_surface_mesh(mesh::Mesh,caller::AbstractString,t::Int)
    tris=Matrix{Int32}(mesh.tris)
    @inbounds for cell in axes(tris,2)
        tris[2,cell],tris[3,cell]=tris[3,cell],tris[2,cell]
    end
    return Mesh(mesh.coords;segs=mesh.segs,tris=tris,tets=mesh.tets,
                seg_tag=mesh.seg_tag,tri_tag=mesh.tri_tag,
                tet_tag=mesh.tet_tag)
end

function _reversed_surface_mesh(mesh::MixedMesh,caller::AbstractString,t::Int)
    blocks=map(mesh.blocks) do block
        if block isa ElementBlock && msh_dimension(block.msh)==2
            width=msh_num_nodes(block.msh)
            width in (3,4) || throw(ArgumentError(
                "$caller: Reverse Surface[$t] does not support MSH type " *
                "$(block.msh)"))
            nodes=Matrix{Int32}(block.nodes)
            second=2;fourth=width==3 ? 3 : 4
            @inbounds for cell in axes(nodes,2)
                nodes[second,cell],nodes[fourth,cell]=
                    nodes[fourth,cell],nodes[second,cell]
            end
            ElementBlock(block.msh,nodes,copy(block.tags))
        else
            block
        end
    end
    return MixedMesh(mesh.coords,blocks;
                     physical_names=mesh.physical_names,
                     entity_data=mesh.entity_data,
                     elementary_entities=mesh.elementary_entities,
                     periodic_links=mesh.periodic_links,
                     ancillary_sections=mesh.ancillary_sections,
                     data_sections=mesh.data_sections,
                     partition_data=mesh.partition_data)
end

# Post-generation attribute passes for a volume mesh: `smoothing` runs that
# many boundary-preserving Laplacian iterations over the tetrahedron edge
# graph; `reverse` flips tetrahedron orientation, matching Gmsh's
# `setReverse`/`setSmoothing` semantics on dim-3 entities.
function _consume_volume_attributes(m::GeoModel,t::Int,mesh,
                                    caller::AbstractString)
    iterations=get(m.meshing.smoothing,(3,t),0)
    iterations>0 &&
        (mesh=_laplacian_smooth_volume(mesh,iterations,caller,t))
    get(m.meshing.reverse,(3,t),false) &&
        (mesh=_reversed_volume_mesh(mesh,caller,t))
    return mesh
end

function _laplacian_smooth_volume(mesh::Mesh,iterations::Int,
                                  caller::AbstractString,t::Int)
    boundary=falses(nnodes(mesh))
    @inbounds for face in _single_tet_faces(mesh.tets),node in face
        boundary[node]=true
    end
    neighbors=[Int32[] for _ in 1:nnodes(mesh)]
    @inbounds for cell in axes(mesh.tets,2),
            edge in ((1,2),(1,3),(1,4),(2,3),(2,4),(3,4))
        a=mesh.tets[edge[1],cell];b=mesh.tets[edge[2],cell]
        push!(neighbors[a],b);push!(neighbors[b],a)
    end
    for list in neighbors
        sort!(unique!(list))
    end
    coords=Matrix{Float64}(mesh.coords)
    for _ in 1:iterations
        next=copy(coords)
        @inbounds for node in axes(coords,2)
            boundary[node] && continue
            list=neighbors[node]
            isempty(list) && continue
            sx=0.0;sy=0.0;sz=0.0
            for other in list
                sx+=coords[1,other];sy+=coords[2,other];sz+=coords[3,other]
            end
            next[1,node]=sx/length(list)
            next[2,node]=sy/length(list)
            next[3,node]=sz/length(list)
        end
        coords=next
    end
    return Mesh(coords;segs=mesh.segs,tris=mesh.tris,tets=mesh.tets,
                seg_tag=mesh.seg_tag,tri_tag=mesh.tri_tag,
                tet_tag=mesh.tet_tag)
end

function _reversed_volume_mesh(mesh::Mesh,caller::AbstractString,t::Int)
    tets=Matrix{Int32}(mesh.tets)
    @inbounds for cell in axes(tets,2)
        tets[1,cell],tets[2,cell]=tets[2,cell],tets[1,cell]
    end
    return Mesh(mesh.coords;segs=mesh.segs,tris=mesh.tris,tets=tets,
                seg_tag=mesh.seg_tag,tri_tag=mesh.tri_tag,
                tet_tag=mesh.tet_tag)
end

# Linear dim-3 cell edge/face topology lives in Elements.jl as
# `_VOLUME_CELL_EDGES`/`_VOLUME_CELL_FACES` (imported above) so the meshing
# kernel and this module share one table.

# Reverse per `MElement::reverse`: tet swaps the first two vertices, a prism
# the first two of each triangular end, a hexahedron the third vertex of each
# quadrilateral end.
const _VOLUME_REVERSE_SWAPS = Dict{Int,Vector{NTuple{2,Int}}}(
    4=>[(1,2)], 5=>[(1,3),(5,7)], 6=>[(1,2),(4,5)], 7=>[(1,3)],
    140=>[(2,4)])

# Boundary nodes of a dim-3 cell set: nodes incident to faces carrying a
# single incident volume cell. Quads count with their four-corner canonical
# key so a recombined face needs no diagonal split to classify.
function _volume_boundary_mask(mesh::MixedMesh,caller::AbstractString)
    face_counts=Dict{NTuple{4,Int32},Int}()
    for block in mesh.blocks
        block isa ElementBlock || continue
        faces=get(_VOLUME_CELL_FACES,Int(block.msh),nothing)
        faces===nothing && continue
        @inbounds for cell in axes(block.nodes,2),face in faces
            nodes=sort!(Int32[block.nodes[face[slot],cell]
                              for slot in 1:length(face)])
            key=length(nodes)==3 ?
                (nodes[1],nodes[2],nodes[3],Int32(0)) :
                (nodes[1],nodes[2],nodes[3],nodes[4])
            face_counts[key]=get(face_counts,key,0)+1
        end
    end
    boundary=falses(nnodes(mesh))
    for (key,count) in face_counts
        count==1 || continue
        for node in key
            node==0 && continue
            boundary[node]=true
        end
    end
    return boundary
end

function _laplacian_smooth_volume(mesh::MixedMesh,iterations::Int,
                                  caller::AbstractString,t::Int)
    boundary=_volume_boundary_mask(mesh,caller)
    neighbors=[Int32[] for _ in 1:nnodes(mesh)]
    for block in mesh.blocks
        block isa ElementBlock || continue
        edges=get(_VOLUME_CELL_EDGES,Int(block.msh),nothing)
        edges===nothing && continue
        @inbounds for cell in axes(block.nodes,2),e in edges
            a=block.nodes[e[1],cell];b=block.nodes[e[2],cell]
            push!(neighbors[a],b);push!(neighbors[b],a)
        end
    end
    for list in neighbors
        sort!(unique!(list))
    end
    coords=Matrix{Float64}(mesh.coords)
    for _ in 1:iterations
        next=copy(coords)
        @inbounds for node in axes(coords,2)
            boundary[node] && continue
            list=neighbors[node]
            isempty(list) && continue
            sx=0.0;sy=0.0;sz=0.0
            for other in list
                sx+=coords[1,other];sy+=coords[2,other];sz+=coords[3,other]
            end
            next[1,node]=sx/length(list)
            next[2,node]=sy/length(list)
            next[3,node]=sz/length(list)
        end
        coords=next
    end
    return MixedMesh(coords,mesh.blocks;
                     physical_names=mesh.physical_names,
                     entity_data=mesh.entity_data,
                     elementary_entities=mesh.elementary_entities,
                     periodic_links=mesh.periodic_links,
                     ancillary_sections=mesh.ancillary_sections,
                     data_sections=mesh.data_sections,
                     partition_data=mesh.partition_data)
end

function _reversed_volume_mesh(mesh::MixedMesh,caller::AbstractString,t::Int)
    blocks=map(mesh.blocks) do block
        swaps=block isa ElementBlock ?
            get(_VOLUME_REVERSE_SWAPS,Int(block.msh),nothing) : nothing
        swaps===nothing && return block
        nodes=Matrix{Int32}(block.nodes)
        @inbounds for cell in axes(nodes,2),(a,b) in swaps
            nodes[a,cell],nodes[b,cell]=nodes[b,cell],nodes[a,cell]
        end
        ElementBlock(block.msh,nodes,copy(block.tags))
    end
    return MixedMesh(mesh.coords,blocks;
                     physical_names=mesh.physical_names,
                     entity_data=mesh.entity_data,
                     elementary_entities=mesh.elementary_entities,
                     periodic_links=mesh.periodic_links,
                     ancillary_sections=mesh.ancillary_sections,
                     data_sections=mesh.data_sections,
                     partition_data=mesh.partition_data)
end

# Transfinite volume fill for an explicit six-surface volume — Gmsh's
# `setTransfiniteVolume`. The 12 boundary edges must all carry transfinite
# curve specs; the 8 corner vertices (points incident to exactly 3 boundary
# edges) are ordered in Gmsh's canonical (s0..s7) order, either from the
# stored corner list or automatically from the boundary edge graph.
# The canonical face slots of a hexahedral transfinite volume in Gmsh's
# `meshGRegionTransfinite.cpp` order — each entry lists the slot's four corner
# positions (1-based indices into the ordered corner tuple) in the slot's
# canonical parametric order: `(u,w)` on the v-faces, `(v,w)` on the u-faces,
# `(u,v)` on the w-faces.
const _VOLUME_FACE_SLOTS =
    ((1, 2, 6, 5),   # vmin
     (2, 3, 7, 6),   # umax
     (4, 3, 7, 8),   # vmax
     (1, 4, 8, 5),   # umin
     (1, 2, 3, 4),   # wmin
     (5, 6, 7, 8))   # wmax

# Gmsh's eight dihedral corner permutations (its `permutations` table, 1-based
# here): for permutation p, canonical slot corner k coincides with the face
# mesh's `_VOLUME_FACE_PERMS[p][k]`-th grid corner.
const _VOLUME_FACE_PERMS =
    ((1, 2, 3, 4), (2, 3, 4, 1), (3, 4, 1, 2), (4, 1, 2, 3),
     (4, 3, 2, 1), (3, 2, 1, 4), (2, 1, 4, 3), (1, 4, 3, 2))

# Maps a face-grid node's local (i,j) ∈ 0:L×0:H to the canonical slot
# coordinates (m,n), where the slot grid is (L+1)×(H+1) for odd permutations
# and transposed (H+1)×(L+1) for even ones — Gmsh's `getVertex` cases.
@inline function _volume_face_canonical_coords(p::Int, i::Int, j::Int,
                                               L::Int, H::Int)
    p == 1 && return i, j
    p == 2 && return j, L - i
    p == 3 && return L - i, H - j
    p == 4 && return H - j, i
    p == 5 && return i, H - j
    p == 6 && return H - j, L - i
    p == 7 && return L - i, j
    return j, i
end

# One boundary surface of a transfinite volume, remeshed with the four-sided
# transfinite patch kernel and reindexed onto its canonical face slot.
# Returns (slot, points, tris) where `points` is the slot-ordered 3×(M·N)
# matrix the volume kernel consumes and `tris` the face triangulation
# reindexed into the same numbering. Surfaces that are not transfinite, not
# four-sided, or whose corners cannot occupy any volume slot throw the same
# "Incompatible surface" blocker Gmsh reports.
include("ModelTransfiniteVolumeProducer.jl")

function _transfinite_volume_face_grid(m::GeoModel, volume::Int, surf::Int,
                                       ordered, caller::AbstractString;
                                       _mesh_input=nothing,_geometry_points=nothing)
    haskey(m.meshing.transfinite_surfaces, surf) || throw(ArgumentError(
        "$caller: Incompatible surface $surf in transfinite volume $volume"))
    spec,signed_curves,curve_points,nside,allow_warped,junctions,
        project_plane,sphere_center,_,composite=
            _transfinite_surface_sides(m,surf,caller;_mesh_input)
    nside==4 || throw(ArgumentError(
        "$caller: Incompatible surface $surf in transfinite volume $volume"))
    composite===nothing || throw(ArgumentError(
        "$caller: transfinite Volume[$volume] face Surface[$surf] chains " *
        "several curves on one side, which volume faces do not support"))
    # With the surface pass's products at hand the face is read from them,
    # as Gmsh's MeshTransfiniteVolume reads each face's transfinite_vertices:
    # every grid point is overwritten from the actual product below, and the
    # triangles are the grid's own arrangement. Only a naked model call
    # (no lower products) runs the patch kernel again, and it runs it as
    # `_transfinite_surface_mesh` does — the unpinned GEdgeLoop frame, the
    # surface's own S(u,v) and its elliptic smoothing — so the block reads
    # the grid its face mesh carries.
    # `_transfinite_surface_sides` already welds every chain end to the
    # shared vertex coordinates — the volume kernel's bitwise shared-edge
    # certification relies on the same weld.
    grid_junctions,grid_sides=_mesh_input===nothing && isempty(spec.corners) ?
        _transfinite_chained_tri(m,signed_curves,curve_points,surf,caller) :
        (junctions,curve_points)
    L=length(grid_sides[1])-1
    H=length(grid_sides[2])-1
    kernel=if _mesh_input===nothing
        interpolate=_model_transfinite_ruled_grid(m,surf,signed_curves,
            grid_junctions,grid_sides,nothing,caller;curved=sphere_center!==nothing)
        interpolate===nothing && sphere_center!==nothing &&
            (interpolate=_transfinite_quad_sphere_eval(m,surf,signed_curves,
                grid_junctions,sphere_center,caller))
        mesh_transfinite_patch(grid_sides[1],grid_sides[2],
                               grid_sides[3],grid_sides[4];
                               arrangement=spec.arrangement,
                               allow_warped=allow_warped,
                               project_plane=project_plane,
                               interpolate=interpolate,
                               smoothing=_transfinite_surface_smoothing(m,surf))
    else
        length(curve_points[3])==L+1 && length(curve_points[4])==H+1 ||
            throw(ArgumentError(
                "$caller: Incompatible surface $surf in transfinite volume $volume"))
        grid_tris=Matrix{Int32}(undef,3,2*L*H)
        Transfinite._fill_triangles!(grid_tris,L+1,L,H,
            Transfinite._arrangement(spec.arrangement))
        (coords=Matrix{Float64}(undef,3,(L+1)*(H+1)),tris=grid_tris)
    end
    found=0; slot=0
    for p in 1:8
        perm=_VOLUME_FACE_PERMS[p]
        for f in 1:6
            corners=_VOLUME_FACE_SLOTS[f]
            all(k->ordered[corners[k]]==grid_junctions[perm[k]],1:4) || continue
            found==0 || throw(ArgumentError(
                "$caller: Incompatible surface $surf in transfinite " *
                "volume $volume (ambiguous slot orientation)"))
            found=p; slot=f
            break
        end
    end
    found==0 && throw(ArgumentError(
        "$caller: Incompatible surface $surf in transfinite volume $volume"))
    M=iseven(found) ? H+1 : L+1
    points=Matrix{Float64}(undef,3,size(kernel.coords,2))
    L1=L+1
    @inbounds for column in axes(kernel.coords,2)
        local_index=column-1
        i=local_index%L1
        j=local_index÷L1
        mcoord,ncoord=_volume_face_canonical_coords(found,i,j,L,H)
        target=mcoord+1+ncoord*M
        points[1,target]=kernel.coords[1,column]
        points[2,target]=kernel.coords[2,column]
        points[3,target]=kernel.coords[3,column]
    end
    tris=Matrix{Int32}(undef,3,size(kernel.tris,2))
    @inbounds for tri in axes(kernel.tris,2),row in 1:3
        local_index=Int(kernel.tris[row,tri])-1
        i=local_index%L1
        j=local_index÷L1
        mcoord,ncoord=_volume_face_canonical_coords(found,i,j,L,H)
        tris[row,tri]=Int32(mcoord+1+ncoord*M)
    end
    ids=_model_transfinite_quad_face_source!(points,m,surf,ordered,spec,
        signed_curves,curve_points,junctions,_mesh_input,_geometry_points,slot,caller)
    return slot,points,tris,ids
end

# Upstream `findTransfiniteCorners(GRegion*)` without explicit corners: the
# bottom corners are the first bounding face's corners — its explicit
# `Transfinite Surface` corners, else `GEdgeLoop` order (first curve taken
# with sign +1, then chained by connectivity) — and each top corner is the
# other end of the one remaining region curve at that bottom corner. The
# (i,j,k) tab, hence the tetrahedron split, follows this order. Returns
# `(corners, mirror)`: a left-handed upstream frame comes back relabelled
# right-handed (u and v swapped) with `mirror=true`, so the kernel emits the
# upstream templates with the axes exchanged. `nothing` when the boundary is
# not a usable cube labelling; the caller then keeps its canonical fallback.
function _transfinite_volume_gmsh_corners(m::GeoModel,boundaries,neighbors)
    isempty(boundaries) && return nothing
    face=abs(first(boundaries))
    loops=m.surfaces[face]
    length(loops)==1 || return nothing
    edges=Int[abs(c) for c in m.loops[only(loops)]]
    length(edges)==4 || return nothing
    spec=get(m.meshing.transfinite_surfaces,face,nothing)
    bottom=if spec!==nothing && length(spec.corners)==4
        copy(spec.corners)
    else
        a,b=m.curves[edges[1]]
        found=[a,b]
        rest=edges[2:end]
        while length(found)<4
            k=findfirst(e->found[end] in m.curves[e],rest)
            k===nothing && return nothing
            x,y=m.curves[rest[k]]
            deleteat!(rest,k)
            push!(found,x==found[end] ? y : x)
        end
        found
    end
    allunique(bottom) || return nothing
    face_points=Set{Int}()
    for e in edges
        union!(face_points,m.curves[e])
    end
    top=Int[]
    for c in bottom
        haskey(neighbors,c) || return nothing
        up=setdiff(neighbors[c],face_points)
        length(up)==1 || return nothing
        push!(top,only(up))
    end
    s=(bottom...,top...)
    allunique(s) || return nothing
    sign=orient3(m.points[s[1]],m.points[s[2]],m.points[s[4]],m.points[s[5]])
    sign<0 && return (s,false)
    sign>0 || return nothing
    return ((s[1],s[4],s[3],s[2],s[5],s[8],s[7],s[6]),true)
end

# An explicit `Transfinite Volume{t} = {s0,…,s7}` list is upstream's
# `findTransfiniteCorners` explicit branch: the (i,j,k) tab follows the list
# in whatever handedness it has, and `GModel::setAllVolumesPositive` orients
# the elements afterwards (meshGRegionTransfinite.cpp, Generator.cpp). A
# left-handed list therefore comes back relabelled right-handed with
# `mirror=true`, exactly as a left-handed automatic frame does. A coplanar
# frame stays as given; the kernel rejects it.
function _transfinite_volume_explicit_corners(m::GeoModel,t::Int,stored,
                                              corners,caller::AbstractString)
    length(stored)==8 || throw(ArgumentError(
        "$caller: transfinite Volume[$t] supports only 8-corner blocks"))
    Set(stored)==Set(corners) || throw(ArgumentError(
        "$caller: transfinite Volume[$t] corners must be its 8 " *
        "boundary corner Points"))
    s=Tuple(stored)
    orient3(m.points[s[1]],m.points[s[2]],m.points[s[4]],m.points[s[5]])>0 ||
        return (s,false)
    return ((s[1],s[4],s[3],s[2],s[5],s[8],s[7],s[6]),true)
end

function _transfinite_volume_mesh(m::GeoModel,t::Int,caller::AbstractString;
    _mesh_input=nothing,_geometry_points=nothing,_return_bindings=false)
    get(m.embeds,(3,t),NTuple{2,Int}[]) |> isempty || throw(ArgumentError(
        "$caller: transfinite Volume[$t] cannot carry embedded entities"))
    quadtri=t in m.meshing.quad_tri
    boundaries=_model_volume_boundary_surfaces(m,t,caller)
    # Gmsh `MeshTransfiniteVolume` also accepts a five-face prism boundary —
    # a degenerate hexahedron with s3≡s0 and s7≡s4 — dispatched separately.
    if length(boundaries)==5
        return _transfinite_prism_volume_mesh(m,t,boundaries,caller;
            _mesh_input,_geometry_points,_return_bindings)
    end
    length(boundaries)==6 || throw(ArgumentError(
        "$caller: transfinite Volume[$t] requires exactly 5 (prism) or 6 " *
        "(hexahedron) boundary surfaces; found $(length(boundaries))"))
    s,mirror,us,vs,ws=_transfinite_volume_frame(m,t,boundaries,caller)
    faces,slot_tags,face_ids=_transfinite_volume_faces(m,t,boundaries,s,caller;
        _mesh_input,_geometry_points)
    # Gmsh's `MeshTransfiniteVolume` derives `recombined[i]` from each face's
    # `GFace::recombined()` flag in canonical slot order — `Recombine Surface`
    # attributes and `Mesh.RecombineAll`, never `Recombine Volume`.
    recombined=quadtri ? true : Tuple(
        _model_surface_recombined(m,Int(slot_tags[i])) for i in 1:6)
    mesh=mesh_transfinite_volume(
        NTuple{3,Float64}[m.points[p] for p in s],
        (us[1],vs[1],ws[1]);volume_tag=t,faces=Tuple(faces),
        face_tags=Tuple(slot_tags),recombine=recombined,
        mirror=mirror && recombined isa Tuple && !any(recombined))
    mesh=quadtri ? _model_transfinite_quadtri(m,t,mesh,boundaries,caller;_mesh_input) : mesh
    # The face grids ride with the bindings: the kernel is a function of
    # them and of model data, which lets the producer tell when a standalone
    # geometry rerun would repeat this mesh bit for bit.
    return _return_bindings ? (mesh,(_model_transfinite_volume_boundary(
        mesh,face_ids,(us[1],vs[1],ws[1]),caller;input=_mesh_input,face_tags=slot_tags,
        mirror)...,quadtri ? nothing : Tuple(faces))) : mesh
end

# Canonical corner order `s`, the left-handed-frame flag and the per-
# direction edge counts of a six-face transfinite Volume (model data only).
function _transfinite_volume_frame(m::GeoModel,t::Int,boundaries,caller::AbstractString)
    edge_curve=Dict{NTuple{2,Int},Int}()
    neighbors=Dict{Int,Set{Int}}()
    for signed_surface in boundaries
        for loop in m.surfaces[abs(signed_surface)]
            for signed in m.loops[loop]
                curve=abs(signed)
                a,b=m.curves[curve]
                key=a<b ? (a,b) : (b,a)
                if !haskey(edge_curve,key)
                    edge_curve[key]=curve
                    push!(get!(neighbors,a,Set{Int}()),b)
                    push!(get!(neighbors,b,Set{Int}()),a)
                end
            end
        end
    end
    corners=sort!(collect(p for (p,adj) in pairs(neighbors) if
                          length(adj)>=3))
    length(corners)==8 || throw(ArgumentError(
        "$caller: transfinite Volume[$t] requires a hexahedral boundary " *
        "topology (8 corner Points); found $(length(corners))"))
    length(edge_curve)==12 || throw(ArgumentError(
        "$caller: transfinite Volume[$t] requires 12 boundary Curves; " *
        "found $(length(edge_curve))"))
    stored=m.meshing.transfinite_volumes[t]
    gmsh_order=isempty(stored) ?
        _transfinite_volume_gmsh_corners(m,boundaries,neighbors) :
        _transfinite_volume_explicit_corners(m,t,stored,corners,caller)
    mirror=gmsh_order!==nothing && gmsh_order[2]
    ordered=if gmsh_order!==nothing
        gmsh_order[1]
    else
        s0=corners[1]
        near=sort!(collect(neighbors[s0]))
        length(near)==3 || throw(ArgumentError(
            "$caller: transfinite Volume[$t] boundary is not a cube " *
            "edge graph"))
        s1,s3,s4=near
        # The kernel requires orient3(s0,s1,s3,s4) < 0 (positive canonical
        # Gmsh order); swapping the u/v neighbors flips the orientation.
        if orient3(m.points[s0],m.points[s1],m.points[s3],
                   m.points[s4])>0
            s1,s3=s3,s1
        end
        function common(x,y)
            shared=setdiff(neighbors[x]∩neighbors[y],(s0,))
            length(shared)==1 || throw(ArgumentError(
                "$caller: transfinite Volume[$t] boundary is not a cube " *
                "edge graph"))
            return only(shared)
        end
        s2=common(s1,s3);s5=common(s1,s4);s7=common(s3,s4)
        remaining=setdiff(corners,(s0,s1,s2,s3,s4,s5,s7))
        length(remaining)==1 || throw(ArgumentError(
            "$caller: transfinite Volume[$t] boundary is not a cube " *
            "edge graph"))
        (s0,s1,s2,s3,s4,s5,only(remaining),s7)
    end
    s=ordered
    function edge_count(a,b)
        curve=get(edge_curve,a<b ? (a,b) : (b,a),0)
        curve==0 && throw(ArgumentError(
            "$caller: transfinite Volume[$t] corner pair ($a,$b) is not " *
            "a boundary edge"))
        spec=get(m.meshing.transfinite_curves,curve,nothing)
        if spec===nothing
            # Gmsh counts the nodes the curve actually carries.
            haskey(m.curve_params,curve) || _model_surface_mesh_curves!(m,[curve],caller)
            return length(m.curve_params[curve])-1
        end
        # Same `Mesh.FlexibleTransfinite` count adjustment the curve
        # parameter path applies — the volume grid is sized by the meshed
        # edge counts, not the stored declaration.
        return _flexible_transfinite_nodes(m,spec.num_nodes,curve,caller)-1
    end
    us=(edge_count(s[1],s[2]),edge_count(s[4],s[3]),
        edge_count(s[5],s[6]),edge_count(s[8],s[7]))
    vs=(edge_count(s[1],s[4]),edge_count(s[2],s[3]),
        edge_count(s[5],s[8]),edge_count(s[6],s[7]))
    ws=(edge_count(s[1],s[5]),edge_count(s[2],s[6]),
        edge_count(s[4],s[8]),edge_count(s[3],s[7]))
    for (direction,family) in (("u",us),("v",vs),("w",ws))
        allequal(family) || throw(ArgumentError(
            "$caller: transfinite Volume[$t] $direction-direction edges " *
            "have non-matching node counts $family"))
    end
    return s,mirror,us,vs,ws
end

# The six face grids of a transfinite Volume in canonical slot order, read
# from the actual lower products (`_mesh_input`) or from the model.
function _transfinite_volume_faces(m::GeoModel,t::Int,boundaries,s,caller::AbstractString;
                                   _mesh_input=nothing,_geometry_points=nothing)
    # Gmsh requires every boundary face to carry a transfinite surface mesh;
    # each face grid is reindexed into its canonical slot here so the volume
    # kernel can interpolate the full Coons transfiniteHex interior — warped
    # and non-affine faces included. The affine fast path (faces=nothing)
    # only remains for the kernel's own direct callers.
    faces=Vector{Tuple{Matrix{Float64},Matrix{Int32},Vector{Int32}}}(undef,6)
    slot_tags=Vector{Int32}(undef,6)
    seen=falses(6)
    face_ids=Vector{Union{Nothing,Vector{UInt64}}}(nothing,6)
    for signed_surface in boundaries
        surf=abs(signed_surface)
        slot,points,tris,ids=_transfinite_volume_face_grid(
            m,t,surf,s,caller;_mesh_input,_geometry_points)
        seen[slot] && throw(ArgumentError(
            "$caller: Incompatible surface $surf in transfinite volume $t " *
            "(duplicate face slot $slot)"))
        seen[slot]=true
        faces[slot]=(points,tris,fill(Int32(surf),size(tris,2)))
        slot_tags[slot]=Int32(surf)
        face_ids[slot]=ids
    end
    all(seen) || throw(ErrorException(
        "$caller: transfinite Volume[$t] boundary faces do not cover the " *
        "canonical six-slot layout"))
    return faces,slot_tags,face_ids
end

# Resolve the actual boundary cells after their independent surface kernels
# have applied each face's arrangement and recombination flags. QuadTri
# preserves those faces exactly instead of selecting a volume-local diagonal.
function _model_transfinite_quadtri(m::GeoModel,t::Int,mesh::MixedMesh,
                                    boundaries,caller::AbstractString;_mesh_input=nothing)
    parts=[(abs(s),mesh_model_surface(m,abs(s);_mesh_input,
        _boundary_regrade=false)) for s in boundaries]
    return _transfinite_quadtri(mesh,parts;caller="$caller: TransfQuadTri Volume[$t]")
end

# One triangular boundary face of a five-face transfinite volume, meshed with
# the collapsed-grid kernel and expanded onto its canonical slot — the
# degenerate-hexahedron f4 (wmin) or f5 (wmax) slot of Gmsh's prism map. The
# kernel's deduplicated node numbering expands to the full (L+1)×(H+1)
# transfinite_vertices layout whose i=0 column repeats the collapsed apex
# bitwise; `ordered` is the volume's eight degenerate-hex corner slots
# (s0,s1,s2,s0,s4,s5,s6,s4) and `apex_position` the index of the collapsed
# corner inside `junctions` (detected from the kernel output upstream so the
# kernel's own node-count corner rotation is honored).
# Gmsh's `findTransfiniteCorners` canonicalizes an unpinned boundary through
# `GEdgeLoop`: the loop's unsigned curves are chained geometrically starting
# from the first curve's *storage* direction, ignoring the declared loop
# signs. Returns `(junctions, sides)` in chain order — every side's point
# list runs in its chain direction — so the kernel's corner order and grid
# match Gmsh's regardless of how the curve loop was signed.
# Next edge in the geometric chain: the index inside `pending` of the curve
# touching `vend`, or `nothing` when no pending curve connects.
function _chained_tri_next(m::GeoModel,signed_curves,pending,vend::Int)
    for (idx,q) in pairs(pending)
        ea,eb=m.curves[abs(signed_curves[q])]
        (ea==vend || eb==vend) && return idx
    end
    return nothing
end

function _transfinite_chained_tri(m::GeoModel,signed_curves,curve_points,
                                  surf::Int,caller::AbstractString)
    nside=length(signed_curves)
    pending=collect(1:nside)
    p0=popfirst!(pending)
    a0,b0=m.curves[abs(signed_curves[p0])]
    junctions=Vector{Int}(undef,nside)
    sides=Vector{Vector{NTuple{3,Float64}}}(undef,nside)
    junctions[1]=a0
    sides[1]=signed_curves[p0]>0 ? curve_points[p0] :
        reverse(curve_points[p0])
    vend=b0
    for position in 2:nside
        idx=_chained_tri_next(m,signed_curves,pending,vend)
        idx===nothing && throw(ArgumentError(
            "$caller: transfinite Surface[$surf] boundary is not a single " *
            "closed chain"))
        q=pending[idx]
        deleteat!(pending,idx)
        aq,bq=m.curves[abs(signed_curves[q])]
        forward=aq==vend
        junctions[position]=vend
        storage_direction=signed_curves[q]>0 ? curve_points[q] :
            reverse(curve_points[q])
        sides[position]=forward ? storage_direction :
            reverse(storage_direction)
        vend=forward ? bq : aq
    end
    vend==junctions[1] || throw(ArgumentError(
        "$caller: transfinite Surface[$surf] boundary is not a closed chain"))
    return junctions,sides
end

function _transfinite_prism_tri_face_grid(m::GeoModel,volume::Int,surf::Int,
                                          ordered,kernel,r::Int,junctions,
                                          curve_points,
                                          caller::AbstractString;
                                          compact::Bool=false,_mesh_input=nothing,
                                          _geometry_points=nothing)
    if compact
        apex=junctions[1]
        b=junctions[2]
        c=junctions[3]
    else
        apex=junctions[r]
        b=junctions[mod1(r+1,3)]
        c=junctions[mod1(r+2,3)]
    end
    corners4=(apex,b,c,apex)
    found=0; slot=0
    for p in 1:8
        perm=_VOLUME_FACE_PERMS[p]
        for f in 1:6
            slot_corners=_VOLUME_FACE_SLOTS[f]
            all(k->ordered[slot_corners[k]]==corners4[perm[k]],1:4) ||
                continue
            found==0 || throw(ArgumentError(
                "$caller: Incompatible surface $surf in transfinite " *
                "volume $volume (ambiguous slot orientation)"))
            found=p; slot=f
            break
        end
    end
    found==0 && throw(ArgumentError(
        "$caller: Incompatible surface $surf in transfinite volume $volume"))
    # Kernel grid extents follow the rotated side order: the collapsed side1
    # is the apex-incident chain starting at corner r; the compact kernel's
    # sides already run in chained order.
    L=length(curve_points[compact ? 1 : r])-1
    H=length(curve_points[compact ? 2 : mod1(r+1,3)])-1
    if compact
        L==H || throw(ArgumentError(
            "$caller: Incompatible surface $surf in transfinite volume " *
            "$volume (compact triangles require equal side divisions)"))
        size(kernel.coords,2)==(L+1)*(L+2)÷2 || throw(ErrorException(
            "$caller: transfinite Surface[$surf] compact node count is not " *
            "consistent with its boundary sides"))
    else
        size(kernel.coords,2)==1+L*(H+1) || throw(ErrorException(
            "$caller: transfinite Surface[$surf] collapsed node count is " *
            "not consistent with its boundary sides"))
    end
    M=iseven(found) ? H+1 : L+1
    points=Matrix{Float64}(undef,3,(L+1)*(H+1))
    actual=_model_transfinite_prism_face_source(_mesh_input,surf,kernel,caller)
    ids=actual===nothing ? nothing : Vector{UInt64}(undef,(L+1)*(H+1))
    @inbounds for j in 0:H, i in 0:L
        source=compact ? Int(_node(i,min(j,i))) :
            Int(_collapsed_node(i,j,H))
        mcoord,ncoord=_volume_face_canonical_coords(found,i,j,L,H)
        target=mcoord+1+ncoord*M
        points[1,target]=kernel.coords[1,source]
        points[2,target]=kernel.coords[2,source]
        points[3,target]=kernel.coords[3,source]
        if actual!==nothing
            point=_model_transfinite_source_point(actual,source,_geometry_points)
            points[:,target].=point
            ids[target]=actual.entity_data.external_node_tags[source]
        end
    end
    # The face's own triangulation, reindexed onto the canonical grid —
    # deduplicated kernel vertices map to their first grid position (the apex
    # to (0,0)); slot order is preserved for the kernel's structural checks.
    tris=Matrix{Int32}(undef,3,size(kernel.tris,2))
    H1=H+1
    @inbounds for tri in axes(kernel.tris,2),row in 1:3
        vertex=Int(kernel.tris[row,tri])
        local_i,local_j=if compact
            i=(isqrt(8*vertex-7)-1)÷2
            i,vertex-(i*(i+1)÷2)-1
        else
            vertex==1 ? (0,0) : ((vertex-2)÷H1+1,(vertex-2)%H1)
        end
        mcoord,ncoord=_volume_face_canonical_coords(found,local_i,local_j,
                                                  L,H)
        tris[row,tri]=Int32(mcoord+1+ncoord*M)
    end
    return slot,points,tris,ids
end

# The x/y exchange that carries a left-handed transfinite frame onto its
# right-handed mirror image: an exact reflection (no coordinate bit changes,
# and every sum, difference and chord length of the component-wise kernels
# evaluates identically on the exchanged axes).
function _transfinite_exchange_xy(points::AbstractMatrix{Float64})
    exchanged=Matrix{Float64}(undef,3,size(points,2))
    @inbounds for column in axes(points,2)
        exchanged[1,column]=points[2,column]
        exchanged[2,column]=points[1,column]
        exchanged[3,column]=points[3,column]
    end
    return exchanged
end

# Upstream's element `reverse()` orders (MTriangle, MQuadrangle,
# MTetrahedron, MHexahedron, MPrism), keyed by linear MSH type.
const _GMSH_REVERSED_ORDER=Dict{Int,Vector{Int}}(
    2=>[1,3,2],3=>[1,4,3,2],4=>[2,1,3,4],5=>[3,2,1,4,7,6,5,8],6=>[2,1,3,5,4,6])

# A kernel mesh of the mirror image carried back: the axes exchanged again
# and every cell reversed — each one was positive in the mirror, so it is
# positive again, in the vertex order upstream's setAllVolumesPositive gives
# the template cell.
function _transfinite_mirrored_back(mesh::Mesh,caller::AbstractString,t::Int)
    order(cells,width)=size(cells,2)==0 ? copy(cells) :
        cells[_GMSH_REVERSED_ORDER[width==3 ? 2 : 4],:]
    return Mesh(_transfinite_exchange_xy(mesh.coords);segs=mesh.segs,
                tris=order(mesh.tris,3),tets=order(mesh.tets,4),
                seg_tag=mesh.seg_tag,tri_tag=mesh.tri_tag,tet_tag=mesh.tet_tag)
end

function _transfinite_mirrored_back(mesh::MixedMesh,caller::AbstractString,t::Int)
    blocks=map(mesh.blocks) do block
        block isa ElementBlock || throw(ArgumentError(
            "$caller: transfinite Volume[$t] mirror carries an unsupported block"))
        dimension=msh_dimension(block.msh)
        dimension<=1 && return block
        reversed=get(_GMSH_REVERSED_ORDER,Int(block.msh),nothing)
        reversed===nothing && throw(ArgumentError(
            "$caller: transfinite Volume[$t] mirror cannot reverse MSH type $(block.msh)"))
        ElementBlock(block.msh,block.nodes[reversed,:],copy(block.tags))
    end
    return MixedMesh(_transfinite_exchange_xy(mesh.coords),blocks;
                     physical_names=mesh.physical_names,
                     entity_data=mesh.entity_data,
                     elementary_entities=mesh.elementary_entities,
                     periodic_links=mesh.periodic_links,
                     ancillary_sections=mesh.ancillary_sections,
                     data_sections=mesh.data_sections,
                     partition_data=mesh.partition_data)
end

# Transfinite volume fill for a five-face prism — Gmsh's second
# `MeshTransfiniteVolume` branch. Six corners map onto the degenerate
# hexahedral layout (s3≡s0, s7≡s4): the two three-sided boundary faces are
# meshed with the collapsed-grid triangle kernel (`Mesh.TransfiniteTri = 0`)
# or the equal-sided compact kernel (`Mesh.TransfiniteTri = 1`, upstream's
# `transfinite3` branch), the three axial quadrilaterals with the four-sided
# patch kernel, then every face grid is reindexed onto its canonical slot
# and `mesh_transfinite_prism` interpolates the interior through
# `transfiniteHex`.
function _transfinite_prism_volume_mesh(m::GeoModel,t::Int,boundaries,
                                        caller::AbstractString;_mesh_input=nothing,
                                        _geometry_points=nothing,_return_bindings=false)
    compact=m.meshing.transfinite_tri==1
    # Upstream's compact transfinite3 branch uses its ordinary prism
    # subdivision even with QuadTri set; centroid transitions belong to the
    # collapsed-grid branch, where each logical cell is a prism or hex.
    quadtri=t in m.meshing.quad_tri && !compact
    edge_curve=Dict{NTuple{2,Int},Int}()
    neighbors=Dict{Int,Set{Int}}()
    for signed_surface in boundaries
        for loop in m.surfaces[abs(signed_surface)]
            for signed in m.loops[loop]
                curve=abs(signed)
                a,b=m.curves[curve]
                key=a<b ? (a,b) : (b,a)
                if !haskey(edge_curve,key)
                    edge_curve[key]=curve
                    push!(get!(neighbors,a,Set{Int}()),b)
                    push!(get!(neighbors,b,Set{Int}()),a)
                end
            end
        end
    end
    corners=sort!(collect(p for (p,adj) in pairs(neighbors) if
                          length(adj)>=3))
    length(corners)==6 || throw(ArgumentError(
        "$caller: transfinite Volume[$t] requires a prismatic boundary " *
        "topology (6 corner Points); found $(length(corners))"))
    length(edge_curve)==9 || throw(ArgumentError(
        "$caller: transfinite Volume[$t] requires 9 boundary Curves; " *
        "found $(length(edge_curve))"))

    # Boundary surface side chains. Each face must be transfinite; the two
    # three-sided faces carry the collapsed apex and the quadrilaterals the
    # usual four-side topology.
    faces_data=Vector{NamedTuple{(:surf,:spec,:signed_curves,:curve_points,
                                  :nside,:junctions,:ruled_tri)}}(undef,5)
    tri_faces=Int[]
    for (index,signed_surface) in enumerate(boundaries)
        surf=abs(signed_surface)
        haskey(m.meshing.transfinite_surfaces,surf) || throw(ArgumentError(
            "$caller: Incompatible surface $surf in transfinite volume $t"))
        spec,signed_curves,curve_points,nside,_,junctions,_,_,ruled_tri,composite=
            _transfinite_surface_sides(m,surf,caller;_mesh_input)
        nside==3 || nside==4 || throw(ArgumentError(
            "$caller: Incompatible surface $surf in transfinite volume $t"))
        composite===nothing || throw(ArgumentError(
            "$caller: transfinite Volume[$t] face Surface[$surf] chains " *
            "several curves on one side, which volume faces do not support"))
        faces_data[index]=(;surf,spec,signed_curves,curve_points,nside,
                           junctions,ruled_tri)
        nside==3 && push!(tri_faces,index)
    end
    length(tri_faces)==2 || throw(ArgumentError(
        "$caller: transfinite Volume[$t] requires a prism boundary " *
        "(exactly two three-sided surfaces); found $(length(tri_faces))"))

    # Gmsh's `GEdgeLoop` chains each triangular boundary geometrically
    # (unsigned, from the first loop curve's storage direction) and the
    # chained corner order is the face's canonical orientation, as on the
    # public surface path. The collapsed apex of each triangular face is its
    # first node — the kernel's `allow_corner_rotation` may shift which
    # junction it is. The compact kernel has no apex.
    apex_junction=Dict{Int,NTuple{3,Int}}()
    tri_kernels=Dict{Int,Tuple{Mesh,Int}}()
    chained=Dict{Int,Tuple{Vector{Int},Vector{Vector{NTuple{3,Float64}}}}}()
    for index in tri_faces
        face=faces_data[index]
        # Explicit `Transfinite Surface … {corners}` pins replace the
        # geometric chaining (upstream's explicit-corners branch).
        face_junctions,face_sides=isempty(face.spec.corners) ?
            _transfinite_chained_tri(m,face.signed_curves,
                                     face.curve_points,
                                     face.surf,caller) :
            (face.junctions,face.curve_points)
        chained[face.surf]=(face_junctions,face_sides)
        if compact
            kernel=mesh_transfinite_triangle(
                face_sides[1],face_sides[2],face_sides[3];
                arrangement=face.spec.arrangement,
                smoothing=_transfinite_surface_smoothing(m,face.surf),
                project=face.ruled_tri ?
                    _transfinite_ruled_tri_project(m,face.surf,caller) :
                    nothing)
            apex_junction[face.surf]=(face_junctions[1],
                face_junctions[2],face_junctions[3])
            tri_kernels[face.surf]=(kernel,0)
        else
            kernel=mesh_transfinite_triangle_collapsed(
                face_sides[1],face_sides[2],face_sides[3];
                arrangement=face.spec.arrangement,
                allow_corner_rotation=isempty(face.spec.corners),
                project=face.ruled_tri ?
                    _transfinite_ruled_tri_project(m,face.surf,caller) :
                    nothing)
            apex=(kernel.coords[1,1],kernel.coords[2,1],kernel.coords[3,1])
            r=findfirst(j->m.points[j]==apex,face_junctions)
            r===nothing && throw(ErrorException(
                "$caller: transfinite Surface[$(face.surf)] collapsed " *
                "apex is not a boundary junction"))
            apex_junction[face.surf]=(face_junctions[r],
                face_junctions[mod1(r+1,3)],face_junctions[mod1(r+2,3)])
            tri_kernels[face.surf]=(kernel,r)
        end
    end

    stored=m.meshing.transfinite_volumes[t]
    ordered=if isempty(stored)
        # The first three-sided boundary face seeds the canonical order —
        # upstream's `findTransfiniteCorners` likewise starts from a
        # triangular face: (apex, next, previous) in its own corner cycle,
        # then the axial counterparts.
        lower=faces_data[tri_faces[1]]
        s0,s1,s2=apex_junction[lower.surf]
        s4set=setdiff(neighbors[s0],(s1,s2))
        s5set=setdiff(neighbors[s1],(s0,s2))
        s6set=setdiff(neighbors[s2],(s0,s1))
        (length(s4set)==1 && length(s5set)==1 && length(s6set)==1) ||
            throw(ArgumentError(
                "$caller: transfinite Volume[$t] boundary is not a prism " *
                "edge graph"))
        s4=only(s4set); s5=only(s5set); s6=only(s6set)
        (s0,s1,s2,s4,s5,s6)
    else
        length(stored)==6 || throw(ArgumentError(
            "$caller: transfinite Volume[$t] supports only 6-corner prism " *
            "blocks"))
        Set(stored)==Set(corners) || throw(ArgumentError(
            "$caller: transfinite Volume[$t] corners must be its 6 " *
            "boundary corner Points"))
        Tuple(stored)
    end
    # Degenerate hexahedral corner table for slot matching: s3≡s0, s7≡s4.
    s8=(ordered[1],ordered[2],ordered[3],ordered[1],
        ordered[4],ordered[5],ordered[6],ordered[4])
    function edge_count(a,b)
        curve=get(edge_curve,a<b ? (a,b) : (b,a),0)
        curve==0 && throw(ArgumentError(
            "$caller: transfinite Volume[$t] corner pair ($a,$b) is not " *
            "a boundary edge"))
        spec=get(m.meshing.transfinite_curves,curve,nothing)
        if spec===nothing
            # Gmsh counts the nodes the curve actually carries.
            haskey(m.curve_params,curve) || _model_surface_mesh_curves!(m,[curve],caller)
            return length(m.curve_params[curve])-1
        end
        return _flexible_transfinite_nodes(m,spec.num_nodes,curve,caller)-1
    end
    s0,s1,s2,s4,s5,s6=ordered
    us=(edge_count(s0,s1),edge_count(s0,s2),edge_count(s4,s5),
        edge_count(s4,s6))
    vs=(edge_count(s1,s2),edge_count(s5,s6))
    ws=(edge_count(s0,s4),edge_count(s1,s5),edge_count(s2,s6))
    for (direction,family) in (("u",us),("v",vs),("w",ws))
        allequal(family) || throw(ArgumentError(
            "$caller: transfinite Volume[$t] $direction-direction edges " *
            "have non-matching node counts $family"))
    end
    faces=Vector{Tuple{Matrix{Float64},Matrix{Int32},Vector{Int32}}}(undef,6)
    slot_tags=Vector{Int32}(undef,6)
    seen=falses(6)
    face_ids=Vector{Union{Nothing,Vector{UInt64}}}(nothing,6)
    for face in faces_data
        slot,points,tris,ids=if face.nside==4
            _transfinite_volume_face_grid(m,t,face.surf,s8,caller;_mesh_input,_geometry_points)
        else
            kernel,r=tri_kernels[face.surf]
            face_junctions,face_sides=chained[face.surf]
            _transfinite_prism_tri_face_grid(
                m,t,face.surf,s8,kernel,r,face_junctions,face_sides,
                caller;compact,_mesh_input,_geometry_points)
        end
        seen[slot] && throw(ArgumentError(
            "$caller: Incompatible surface $(face.surf) in transfinite " *
            "volume $t (duplicate face slot $slot)"))
        seen[slot]=true
        faces[slot]=(points,tris,fill(Int32(face.surf),size(tris,2)))
        slot_tags[slot]=Int32(face.surf)
        face_ids[slot]=ids
    end
    count(seen)==5 || throw(ErrorException(
        "$caller: transfinite Volume[$t] boundary faces do not cover the " *
        "canonical prism slot layout"))
    # Same face-flag rule as the six-face path: `recombined[i]` follows each
    # boundary surface's `Recombine Surface`/`Mesh.RecombineAll` state in the
    # kernel's (f0,f1,f2,f4,f5) slot order — f4/f5 are the two triangular
    # faces. Their stored `arrangement` steers the compact layout's
    # recombined triangular boundary sheets.
    face_spec=Dict(face.surf=>face.spec for face in faces_data)
    # Upstream builds the (i,j,k) tab on its corner frame in whatever
    # handedness the frame has and makes the elements positive afterwards
    # (GModel::setAllVolumesPositive); the kernel takes right-handed frames
    # only. Relabelling a left-handed frame right-handed changes the
    # tetrahedra (the collapsed wedge and the SIM templates are not symmetric
    # in j), so a left-handed frame is instead meshed in its mirror image,
    # with x and y exchanged — exact in every coordinate bit — and mirrored
    # back with each element reversed as upstream reverses it.
    corners=NTuple{3,Float64}[m.points[p] for p in ordered]
    left_handed=orient3(corners[1],corners[2],corners[3],corners[4])>0
    slots=(faces[1],faces[2],faces[3],faces[5],faces[6])
    if left_handed
        corners=NTuple{3,Float64}[(p[2],p[1],p[3]) for p in corners]
        slots=map(face->(_transfinite_exchange_xy(face[1]),face[2],face[3]),slots)
    end
    mesh=mesh_transfinite_prism(
        corners,
        (us[1],vs[1],ws[1]);volume_tag=t,
        faces=slots,
        face_tags=(slot_tags[1],slot_tags[2],slot_tags[3],slot_tags[5],
                   slot_tags[6]),
        compact=compact,
        recombine=quadtri ? true : (
            _model_surface_recombined(m,Int(slot_tags[1])),
            _model_surface_recombined(m,Int(slot_tags[2])),
            _model_surface_recombined(m,Int(slot_tags[3])),
            _model_surface_recombined(m,Int(slot_tags[5])),
            _model_surface_recombined(m,Int(slot_tags[6]))),
        arrangement=(face_spec[Int(slot_tags[5])].arrangement,
                     face_spec[Int(slot_tags[6])].arrangement))
    left_handed && (mesh=_transfinite_mirrored_back(mesh,caller,t))
    mesh=quadtri ? _model_transfinite_quadtri(m,t,mesh,boundaries,caller;_mesh_input) : mesh
    return _return_bindings ? (mesh,_model_transfinite_volume_boundary(
        mesh,face_ids,(us[1],vs[1],ws[1]),caller;prism=true,compact,input=_mesh_input,
        face_tags=ntuple(slot->face_ids[slot]===nothing ? Int32(0) : slot_tags[slot],6),
        compact_triangles=compact ? ntuple(slot->slot in (5,6) ? faces[slot][2] : nothing,6) :
            nothing)) : mesh
end
# generated boundary mesh (meshGRegionDelaunayInsertion.cpp): every boundary
# vertex carries an incident face-triangle edge length — the LARGEST when
# `Mesh.MeshSizeExtendFromBoundary` is 1 (the default), the smallest for
# mode 2 — and those sizes extend into the volume through the field.
# Upstream's `Extend2dMeshIn3dVolumes` enables extension for a resolved mode
# `> 0` or `== -3` (a per-entity `size_from_boundary[(3,t)]` record overrides
# the global, mirroring the surface attribute — a Tessella extension since
# upstream has no dim-3 attribute). Embedded entity sizes upstream apply to
# interior vertices only; on this boundary-node field nothing caps them —
# prescribed Point sizes reach the field through the boundary mesh density
# itself.
struct _VolumeBoundarySizeCache
    view::PostViewField
    values::Dict{NTuple{3,Float64},Float64}
    lock::ReentrantLock
end

function (field::_VolumeBoundarySizeCache)(x,y,z)
    # The private view is immutable during a fill. An edge's endpoints are
    # queried repeatedly by adjacent tetrahedra; retain exact query results
    # without memoizing the independently evaluated user fields or callback.
    (x isa Float64 && y isa Float64 && z isa Float64) ||
        return field_value(field.view,x,y,z)
    point=(x,y,z)
    return lock(field.lock) do
        value=get(field.values,point,NaN)
        isnan(value) || return value
        value=field_value(field.view,x,y,z)
        # Bound scratch storage independently of mesh size. Clearing affects
        # only reuse: every miss still evaluates the unchanged view operator.
        length(field.values)<4096 || empty!(field.values)
        field.values[point]=value
        return value
    end
end

function _volume_boundary_size_field(m::GeoModel,t::Int,surface::Mesh,
                                     caller::AbstractString)
    mode=_resolved_extend_from_boundary(m,3,t)
    (mode>0 || mode==-3) || return nothing
    nnodes(surface)==0 && return nothing
    minimize=mode==2
    values=fill(minimize ? Inf : -Inf,nnodes(surface))
    @inbounds for cell in axes(surface.tris,2),edge in ((1,2),(2,3),(3,1))
        a=surface.tris[edge[1],cell];b=surface.tris[edge[2],cell]
        dx=surface.coords[1,b]-surface.coords[1,a]
        dy=surface.coords[2,b]-surface.coords[2,a]
        dz=surface.coords[3,b]-surface.coords[3,a]
        len=hypot(dx,dy,dz)
        if minimize
            len<values[a] && (values[a]=len)
            len<values[b] && (values[b]=len)
        else
            len>values[a] && (values[a]=len)
            len>values[b] && (values[b]=len)
        end
    end
    # An isolated boundary vertex with no incident triangle edge falls back
    # to the surface's bounding scale.
    scale=hypot(maximum(surface.coords[1,:])-minimum(surface.coords[1,:]),
                maximum(surface.coords[2,:])-minimum(surface.coords[2,:]),
                maximum(surface.coords[3,:])-minimum(surface.coords[3,:]))
    fallback=(isfinite(scale) && scale>0) ? scale : 1.0
    @inbounds for node in 1:nnodes(surface)
        isfinite(values[node]) || (values[node]=fallback)
    end
    # PostViewField is an AbstractField; the refiner wants an
    # AbstractSizeField, so adapt through FunctionSize. Interior queries miss
    # every triangle and take the closest boundary node's value — the
    # extension of boundary sizes into the volume.
    view=PostViewField(surface.coords,values;triangles=surface.tris,
                       crop_negative=false)
    return FunctionSize(_VolumeBoundarySizeCache(
        view,Dict{NTuple{3,Float64},Float64}(),ReentrantLock()))
end

# Compose the effective 3-D size source for `mesh_model_volume`: an explicit
# `size_field`, boundary-derived sizes, and the stored size callback wrap in
# that order (callback sees the incoming `lc` and may tighten it).
function _volume_size_field(m::GeoModel,t::Int,surface::Mesh,
                            size_field::Union{Nothing,AbstractSizeField},
                            caller::AbstractString)
    fields=AbstractSizeField[]
    boundary=_volume_boundary_size_field(m,t,surface,caller)
    boundary===nothing || push!(fields,boundary)
    size_field===nothing || push!(fields,size_field)
    callback=m.meshing.size_callback
    if callback===nothing
        isempty(fields) && return nothing
        return length(fields)==1 ? fields[1] : MinSize(Tuple(fields))
    end
    base=if isempty(fields)
        scale=hypot(maximum(surface.coords[1,:])-minimum(surface.coords[1,:]),
                    maximum(surface.coords[2,:])-minimum(surface.coords[2,:]),
                    maximum(surface.coords[3,:])-minimum(surface.coords[3,:]))
        ConstantSize((isfinite(scale) && scale>0) ? scale : 1.0)
    elseif length(fields)==1
        fields[1]
    else
        MinSize(Tuple(fields))
    end
    return FunctionSize(function(x,y,z)
        _apply_size_callback(callback,3,t,x,y,z,
                             size_at(base,x,y,z),caller)
    end)
end

# `refine_to_size`'s unit bound on `metric_edge_length` restates the scalar
# arm's `edge ≤ _GMSH_TET_EDGE_OVER_RADIUS·lc` criterion in metric space:
# scaling the resolved metric by 1/OVER_RADIUS² makes `√(dᵀ(M/c²)d) ≤ 1`
# equivalent to `√(dᵀMd) ≤ c`. For an isotropic input `I/h²` this is
# bit-identical to the scalar `FunctionSize` target `c·h`.
const _VOLUME_METRIC_EDGE_SCALE=inv(_GMSH_TET_EDGE_OVER_RADIUS^2)

# Applies the fixed edge-bound scale to a resolved volume metric. Scalar
# consumers (`size_at`, the scalar certificate paths) observe
# `metric_size` of the scaled metric — the same `OVER_RADIUS·h` target the
# scalar edge field carries — while `metric_edge_length` receives the full
# tensor contraction.
struct _VolumeMetricEdgeField{F<:AbstractAnisoField} <: AbstractAnisoField
    input::F
end

function _volume_edge_metric(field::_VolumeMetricEdgeField,x,y,z,entity)
    m=metric_at(field.input,x,y,z,entity)
    m isa Metric3 || throw(ArgumentError(
        "mesh_model_volume metric edge field: metric_at returned " *
        "$(typeof(m)), not Metric3"))
    return _metric_scale(m,_VOLUME_METRIC_EDGE_SCALE)
end
metric_at(field::_VolumeMetricEdgeField,x,y,z)=
    _volume_edge_metric(field,x,y,z,nothing)
metric_at(field::_VolumeMetricEdgeField,x,y,z,entity::Tuple{T,U}) where
        {T<:Integer,U<:Integer}=_volume_edge_metric(field,x,y,z,entity)
field_value(field::_VolumeMetricEdgeField,x,y,z)=metric_size(metric_at(field,x,y,z))

# Tensor sizing source for `mesh_model_volume`, the anisotropic counterpart
# of `_volume_size_field` for the conforming edge-bisection fill. Engages
# only when the selected field is tensor-valued: an `AbstractAnisoField`
# `size_field`, or an anisotropic session background field in
# `options.inner_field` when `size_field` is scalar or absent (the same
# shadowing `_ModelAlgorithmBackgroundSize` and the surface metric producer
# use). The boundary-derived extension field and a scalar `size_field`
# shadowed by an anisotropic `inner_field` still bound the fill
# isotropically through `MinAnisoField` — the Loewner minimum is the
# anisotropic analogue of `MinSize`, so boundary-adapted sizes cap every
# direction. An installed `size_callback` keeps the scalar path: its
# contract is scalar `lc` in/out and cannot be transported as a tensor.
# Returns `nothing` when no tensor is selected, leaving the established
# scalar composition unchanged.
function _volume_metric_edge_field(m::GeoModel,t::Int,surface::Mesh,
                                   size_field,options,caller::AbstractString)
    m.meshing.size_callback===nothing || return nothing
    inner=options.inner_field
    raw=size_field isa AbstractAnisoField ? size_field :
        inner isa AbstractAnisoField ? inner : nothing
    raw===nothing && return nothing
    fields=AbstractField[]
    boundary=_volume_boundary_size_field(m,t,surface,caller)
    boundary===nothing || push!(fields,boundary)
    (size_field===nothing || size_field===raw) || push!(fields,size_field)
    push!(fields,raw)
    return _VolumeMetricEdgeField(
        length(fields)==1 ? raw : MinAnisoField(Tuple(fields)))
end

# Unscaled tensor sizing source for metric adaptation and hybrid insertion — the
# `_volume_metric_edge_field` counterpart for cavity insertion. The
# inserter's normalized queue radius reads `sqrt(RᵀMR)` against the raw
# resolved metric (the `radius/lc` restatement), so the metric must NOT
# carry `_VOLUME_METRIC_EDGE_SCALE`. The resolved field is the same source
# `_ModelAlgorithmBackgroundSize` consults — `options.inner_field` when
# installed, else `size_field` — kept tensor-valued, with the 2-D
# `_GmshSurfaceMetricCarrier` arm's global policy applied per direction
# through `BoundedSize`: [lcMin,lcMax] ∩ CTX::lc plus lcFactor. The
# boundary-derived extension field is intentionally absent: the inserter's
# propagated per-vertex `sizes` already deliver that bound through the
# `extend_boundary` metric floor. An installed `size_callback` keeps the
# scalar path — its contract is scalar `lc` in/out and cannot be
# transported as a tensor. Returns `nothing` for scalar or absent
# selections, leaving the established scalar insertion unchanged.
function _volume_metric_insertion_field(m::GeoModel,size_field,options,
                                        caller::AbstractString)
    m.meshing.size_callback===nothing || return nothing
    raw=options.inner_field===nothing ? size_field : options.inner_field
    raw isa AbstractAnisoField || return nothing
    lc_min=isnan(options.lc_min) ? 0.0 : options.lc_min
    lc_max=isnan(options.lc_max) ? GMSH_MAX_SIZE : options.lc_max
    lo=min(lc_min,lc_max)
    hi=max(lo,min(lc_max,options.ctx_lc))
    return BoundedSize(raw;size_min=lo,size_max=hi,factor=options.lc_factor)
end

# Rotate/reverse a transfinite surface's discretized side chains so the first
# pinned corner leads the boundary walk — the model-level half of Gmsh's
# `findTransfiniteCorners` explicit-corner branch. `corners` must contain
# exactly the loop's junction Point tags in forward or reversed cyclic order;
# a reversed order flips the walk as Gmsh's m_vertices reversal does.
function _apply_pinned_surface_corners(m::GeoModel,t::Int,
                                       signed_curves,curve_points,
                                       corners,nside,caller)
    length(corners)==nside || throw(ArgumentError(
        "$caller: transfinite Surface[$t] corner list has $(length(corners)) " *
        "entries for a $nside-curve boundary"))
    junctions=Int[signed>0 ? m.curves[signed][1] : m.curves[-signed][2]
                  for signed in signed_curves]
    sort(corners)==sort(junctions) || throw(ArgumentError(
        "$caller: transfinite Surface[$t] corner list must be the boundary " *
        "junction Points $junctions (got $corners)"))
    start=findfirst(==(corners[1]),junctions)::Int
    if all(i->corners[i]==junctions[mod1(start+i-1,nside)],1:nside)
        return [curve_points[mod1(start+i-1,nside)] for i in 1:nside]
    end
    all(i->corners[i]==junctions[mod1(start-i+1,nside)],1:nside) ||
        throw(ArgumentError(
            "$caller: transfinite Surface[$t] corner list order is " *
            "inconsistent with the curve loop orientation"))
    return [reverse(curve_points[mod1(start-i,nside)]) for i in 1:nside]
end

# Transfinite interpolation for a planar surface whose boundary curves are all
# transfinite — Gmsh's `setTransfiniteSurface`. A 4-sided loop routes through
# `mesh_transfinite_patch`, the structured Coons grid triangulated per quad
# cell with Gmsh's arrangement parity; a 3-sided loop routes through
# `mesh_transfinite_triangle_collapsed` (the legacy `Mesh.TransfiniteTri=0`
# collapsed-quadrilateral algorithm, the default) or `mesh_transfinite_triangle`
# (the compact `TransfiniteTri=1` algorithm, selected by `set_transfinite_tri!`
# and requiring equal node counts on all three sides).
# The `Plane Surface` mean plane under upstream `GFace::computeMeanPlane`
# semantics: two on-curve samples per boundary edge at 1/3 and 2/3 of the
# edge's parameter bounds — curve control points never enter — then the
# plane through the first two samples and the first later sample not
# collinear with them. A loop whose leading straight edges span a plane
# keeps it regardless of off-plane curved samples later in the loop.
# A sample triple spans the plane when its cross product is longer than
# `sqrt(Geometry.Tolerance)·lc` — upstream's absolute bound in the model's
# characteristic length (GFace.cpp, `computeMeanPlane`), which does not
# depend on where the model sits.
# Without such a triple the least-squares mean plane of the samples and the
# vertices stands in, as upstream. Returns `(anchor, normal)` with an
# unnormalized `normal`, or `nothing` for fewer than three samples.
function _transfinite_declared_plane(m::GeoModel,signed_curves,
                                     caller::AbstractString)
    samples=NTuple{3,Float64}[]
    for signed in signed_curves
        t0,t1=_model_curve_param_bounds(m,abs(signed),caller)
        push!(samples,_periodic_curve_point(
            m,abs(signed),t0+(t1-t0)*0.333,caller))
        push!(samples,_periodic_curve_point(
            m,abs(signed),t0+(t1-t0)*0.666,caller))
    end
    length(samples)>=3 || return nothing
    anchor=samples[1]
    u=(samples[2][1]-anchor[1],samples[2][2]-anchor[2],
       samples[2][3]-anchor[3])
    # `Geometry.Tolerance` keeps its 1e-8 default on the model path, as the
    # model's curve options do (`_model_default_mesh1d_options`).
    threshold=sqrt(1e-8)*_model_lc(m)
    for i in 3:length(samples)
        v=(samples[i][1]-anchor[1],samples[i][2]-anchor[2],
           samples[i][3]-anchor[3])
        normal=(u[2]*v[3]-u[3]*v[2],u[3]*v[1]-u[1]*v[3],
                u[1]*v[2]-u[2]*v[1])
        norm=sqrt(normal[1]^2+normal[2]^2+normal[3]^2)
        (isfinite(norm)&&norm>threshold) && return (anchor,normal)
    end
    # No triple clears the bound — a model whose extent is small against it:
    # upstream then fits the least-squares mean plane of those samples and
    # the surface's vertices (`computeMeanPlane(pts)`, its SVD branch), as
    # the native Plane producer does (`_gmsh_native_plane_fit`).
    points=copy(samples)
    for point in sort!(unique!(Int[point for signed in signed_curves
                                   for point in m.curves[abs(signed)]]))
        push!(points,m.points[point])
    end
    frame=_gmsh_native_plane_small_svd_frame(points)
    return (frame.origin,frame.normal)
end

# The audited boundary side chains of a transfinite surface: the loop's
# non-degenerate signed curves discretized by their transfinite parameters,
# optionally reordered by pinned corners, with the surface-filling gate
# (planar, or ruled-without-auxiliary-geometry warping, or a `Plane
# Surface` boundary projected onto its declared mean plane) applied.
# Returns the surface spec, the signed curves, the side chains, the side
# count, the warped flag, each side's start-junction vertex tag in final
# chain order, and the optional `(anchor, normal)` projection plane.
# Corners are audited for consistency, then welded to the shared vertex
# coordinates so every consumer sees bitwise-identical chain endpoints.
function _transfinite_surface_sides(m::GeoModel,t::Int,
                                    caller::AbstractString;_mesh_input=nothing,
                                    _geometry_points=nothing)
    spec=m.meshing.transfinite_surfaces[t]
    get(m.embeds,(2,t),NTuple{2,Int}[]) |> isempty || throw(ArgumentError(
        "$caller: transfinite Surface[$t] cannot carry embedded entities"))
    loops=m.surfaces[t]
    length(loops)==1 || throw(ArgumentError(
        "$caller: transfinite Surface[$t] requires exactly one curve loop"))
    # `findVertices` skips `degenerate(0)` curves entirely — a `Degenerated`
    # boundary curve drops out of the side chain, so the surface meshes as
    # `nboundary - ndegenerated`-sided.
    signed_curves=[s for s in m.loops[only(loops)]
                   if !(abs(s) in m.meshing.degenerated)]
    nside=length(signed_curves)
    # Upstream `MeshTransfiniteSurface` walks the boundary vertices and cuts
    # the loop at the 3 or 4 explicit corners, so a side may chain several
    # curves (tutorial t6: `Transfinite Surface{1} = {1,2,3,4}` on a
    # six-curve loop).
    composite_sides=nside>4 || (nside==4 && length(spec.corners)==3)
    composite_sides && !(length(spec.corners) in (3,4)) && throw(ArgumentError(
        "$caller: transfinite Surface[$t] with $nside boundary curves requires " *
        "3 or 4 explicit corners"))
    nside in (3,4) || composite_sides || throw(ArgumentError(
        "$caller: transfinite Surface[$t] requires a 3- or 4-curve boundary " *
        "after skipping degenerated curves (got $nside)"))
    curve_points=Vector{Vector{NTuple{3,Float64}}}(undef,nside)
    for (position,signed) in enumerate(signed_curves)
        curve=abs(signed)
        cspec=get(m.meshing.transfinite_curves,curve,nothing)
        # Gmsh's MeshTransfiniteSurface takes whatever nodes the bounding
        # curves carry (examples/api/square.geo: a Transfinite Surface on
        # four ordinarily meshed curves), so a curve without a transfinite
        # record is meshed by the 1-D mesher first.
        if cspec===nothing && !haskey(m.curve_params,curve) &&
                _model_mesh_curve_births(_mesh_input,m,curve,caller)===nothing
            _model_surface_mesh_curves!(m,[curve],caller)
        end
        # The side chain evaluates the same parameters the stored curve
        # discretization carries — `meshGFace` consumes `mesh_vertices`
        # verbatim, so every part emits bitwise-identical boundary nodes.
        # Recomputing can diverge bitwise when the dim-1 producer's law
        # differs (native arcs integrate the derivative primitive), which
        # cracks the shared boundary against the emitted curve rows.
        stored_params=get(m.curve_params,curve,nothing)
        params=if stored_params===nothing && cspec===nothing
            source_rows=_model_mesh_curve_births(_mesh_input,m,curve,caller)
            source_rows===nothing && throw(ArgumentError(
                "$caller: transfinite Surface[$t] boundary Curve[$curve] has no mesh"))
            Float64[]
        elseif stored_params===nothing
            t0,t1=_model_curve_param_bounds(m,curve,caller)
            _model_curve_transfinite_native_params(m,curve,t0,t1,cspec,
                                                   caller)
        else
            Float64.(stored_params)
        end
        source=_model_mesh_curve_births(_mesh_input,m,curve,caller)
        points=if source===nothing
            [_periodic_curve_point(m,curve,u,caller) for u in params]
        elseif _geometry_points===nothing
            NTuple{3,Float64}[ntuple(axis->source.mesh.coords[axis,row],3) for row in source.rows]
        else
            NTuple{3,Float64}[get(_geometry_points,source.mesh.entity_data.external_node_tags[row],
                ntuple(axis->source.mesh.coords[axis,row],3)) for row in source.rows]
        end
        signed<0 && reverse!(points)
        curve_points[position]=points
    end
    junctions=Int[signed>0 ? m.curves[signed][1] : m.curves[-signed][2]
                  for signed in signed_curves]
    composite=nothing
    if composite_sides
        curve_points,composite=_transfinite_composite_sides(
            m,t,signed_curves,curve_points,spec.corners,caller)
        nside=length(spec.corners)
        junctions=collect(Int,spec.corners)
    elseif !isempty(spec.corners)
        curve_points=_apply_pinned_surface_corners(
            m,t,signed_curves,curve_points,spec.corners,nside,caller)
        junctions=collect(Int,spec.corners)
    end
    kind=_surface_type(m,t)
    occ_curved=_model_transfinite_occ_record(m,t)!==nothing
    (nside!=4 || kind in (:plane,:ruled) || occ_curved) || throw(ArgumentError(
        "$caller: transfinite Surface[$t] requires a planar or ruled " *
        "surface-filling kind"))
    nside==3 && occ_curved && throw(ArgumentError(
        "$caller: a three-sided transfinite grid on the curved OpenCASCADE " *
        "Surface[$t] is not yet supported"))
    # A three-sided `Surface` (Gmsh `MSH_SURF_TRIC` — geomType RuledSurface)
    # interpolates its interior in real space (`TRAN_TRI` on the boundary
    # nodes) and projects the result back through `XYZtoUV -> point(Up,Vp)`
    # — `TransfiniteTriB` plus `TransfiniteSph` when the generatrices describe
    # a sphere. The ruled parametrization owns the interior, so neither the
    # coplanarity gate nor the planar fallback applies.
    ruled_tri=nside==3 && kind in (:ruled,:tric)
    # A ruled surface with sphere geometry — `Surface … In Sphere` or four
    # concentric arc generatrices — keeps its own parametrization: interior
    # nodes evaluate `S(u,v)` (the `TransfiniteQua` generatrix blend plus
    # `TransfiniteSph` projection), not Coons. The evaluation consumes the
    # loop generatrices in stored order, so a degenerated skip or a corner
    # reorder would desynchronize the grid frame — reject both (a pinned
    # corner list matching the natural junction order is a no-op and stays
    # supported).
    sphere_center=nothing
    if nside==4 && kind==:ruled && composite===nothing
        gens=m.loops[only(loops)]
        sphere_center=_ruled_sphere_center(m,t,gens,caller)
        if sphere_center!==nothing
            length(gens)==4 || throw(ArgumentError(
                "$caller: transfinite Surface[$t] `In Sphere` requires an " *
                "undegenerated four-curve boundary"))
            isempty(spec.corners) || spec.corners==Int[
                signed>0 ? m.curves[signed][1] : m.curves[-signed][2]
                for signed in gens] || throw(ArgumentError(
                    "$caller: transfinite Surface[$t] `In Sphere` does not " *
                    "support a reordered pinned corner list"))
        end
    end
    # A ruled surface with a genuinely non-coplanar boundary meshes as a
    # warped transfinite patch (3-D Coons interpolation). Surfaces carrying
    # auxiliary filling geometry — `Surface … In Sphere` — keep their own
    # parameterization and cannot use the Coons analogue.
    allow_warped=occ_curved || (nside==4 && kind==:ruled && sphere_center===nothing &&
                 !haskey(m.surface_geometry,t))
    project_plane=nothing
    if !allow_warped && sphere_center===nothing && !ruled_tri
        # `Plane Surface` treats a non-coplanar boundary as Gmsh's
        # `planeSurface` does: the declared plane comes from on-curve
        # boundary samples — off-plane control points do not veto it — and
        # the kernel reparametrizes the projected boundary onto it so the
        # interior interpolates exactly planar while emitted boundary
        # nodes keep their true positions. The strict vertex/control-point
        # coplanarity audit still decides whether the ordinary planar path
        # applies.
        plane_error=nothing
        plane=try
            _model_surface_plane(m,t,caller)
        catch err
            err isa InterruptException && rethrow()
            err isa ArgumentError || rethrow()
            plane_error=err
            nothing
        end
        coplanar=plane!==nothing
        if coplanar
            for p in Iterators.flatten(curve_points)
                scale=max(1.0,hypot(p...))
                abs(_plane_offset(plane,p))<=1e-12*scale ||
                    (coplanar=false;break)
            end
        end
        if !coplanar
            rejected=plane_error===nothing ? ArgumentError(
                "$caller: transfinite Surface[$t] boundary is not " *
                "coplanar") : plane_error
            (nside==4 && kind==:plane && !haskey(m.surface_geometry,t)) ||
                throw(rejected)
            project_plane=_transfinite_declared_plane(
                m,signed_curves,caller)
            project_plane===nothing && throw(rejected)
        end
    end
    # Corner consistency: each side ends where the next begins. The kernels
    # require bitwise-identical shared corners, while `_periodic_curve_point`
    # may differ from the vertex coordinate by an ulp at parameter 1
    # (`p + (q - p)` need not equal `q` exactly) — weld after auditing.
    tolerance=1e-9*max(1.0,maximum(
        p->maximum(abs,p),Iterators.flatten(curve_points)))
    for position in 1:nside
        _points_close(curve_points[position][end],
                      curve_points[mod1(position+1,nside)][1],
                      tolerance) || throw(ArgumentError(
            "$caller: transfinite Surface[$t] boundary corner $position is " *
            "inconsistent"))
    end
    # Weld both ends of every side to the shared corner vertex coordinates:
    # every consumer must see bitwise-identical corners (the raw bound
    # evaluation can sit an ulp off the vertex — `cos(pi/2)` does not return
    # zero — and a welded corner's residue would propagate through the Coons
    # interior and crack the merge against sibling parts).
    for position in 1:nside
        for vertex in (junctions[position],
                       junctions[mod1(position+1,nside)])
            haskey(m.points,vertex) || throw(ErrorException(
                "$caller: transfinite Surface[$t] junction $vertex is not " *
                "a model point"))
        end
        if _mesh_input===nothing
            curve_points[position][1]=m.points[junctions[position]]
            curve_points[position][end]=m.points[junctions[mod1(position+1,nside)]]
        end
    end
    return spec,signed_curves,curve_points,nside,allow_warped,junctions,
           project_plane,sphere_center,ruled_tri,composite
end

# Sides of a transfinite boundary cut at explicit corners: each side chains
# the loop curves from one corner to the next, traversed forward or backward
# around the loop as the corner order requires. Returns the side point chains
# and `(curves, reversed)`: per side the curves oriented along the side, and
# whether the corner frame runs against the loop.
function _transfinite_composite_sides(m::GeoModel,t::Int,signed_curves,
                                      curve_points,corners,caller)
    n=length(signed_curves)
    starts=Int[signed>0 ? m.curves[signed][1] : m.curves[-signed][2]
               for signed in signed_curves]
    allunique(corners) && all(c->c in starts,corners) || throw(ArgumentError(
        "$caller: transfinite Surface[$t] corners $corners must be boundary " *
        "junction Points $starts"))
    position=Dict(p=>k for (k,p) in enumerate(starts))
    offsets=[mod(position[c]-position[corners[1]],n) for c in corners]
    forward=issorted(offsets)
    backward=offsets[1]==0 && issorted(offsets[2:end];rev=true)
    forward || backward || throw(ArgumentError(
        "$caller: transfinite Surface[$t] corner list order is inconsistent " *
        "with the curve loop orientation"))
    # Backward traversal walks reversed curves: curve k ends at starts[k].
    order=forward ? [mod1(position[corners[1]]+i,n) for i in 0:n-1] :
        [mod1(position[corners[1]]-1-i,n) for i in 0:n-1]
    sides=Vector{Vector{NTuple{3,Float64}}}()
    side_curves=Vector{Vector{Int}}()
    side_counts=Vector{Vector{Int}}()
    corner_set=Set(corners)
    for k in order
        signed=forward ? signed_curves[k] : -signed_curves[k]
        points=forward ? curve_points[k] : reverse(curve_points[k])
        head=signed>0 ? m.curves[signed][1] : m.curves[-signed][2]
        if head in corner_set
            push!(sides,copy(points));push!(side_curves,[signed])
            push!(side_counts,[length(points)])
        else
            append!(sides[end],points[2:end]);push!(side_curves[end],signed)
            push!(side_counts[end],length(points))
        end
    end
    length(sides)==length(corners) || throw(ErrorException(
        "$caller: transfinite Surface[$t] composite sides lost a corner"))
    return sides,(curves=side_curves,counts=side_counts,reversed=!forward)
end

# Retag the kernel's boundary segments of a composite transfinite face by the
# curve each segment lies on (the kernels tag one curve per side).
function _transfinite_composite_retag!(kernel,m::GeoModel,curve_points,composite)
    owner=Dict{Tuple{NTuple{3,Float64},NTuple{3,Float64}},Int32}()
    for (side,curves) in enumerate(composite.curves)
        chain=curve_points[side];k=1
        for (signed,count) in zip(curves,composite.counts[side])
            curve=abs(signed)
            for i in k:k+count-2
                owner[(chain[i],chain[i+1])]=Int32(curve)
                owner[(chain[i+1],chain[i])]=Int32(curve)
            end
            k+=count-1
        end
    end
    retag!(nodes,tags,coords)=for column in axes(nodes,2)
        a=Int(nodes[1,column]);b=Int(nodes[2,column])
        pa=(coords[1,a],coords[2,a],coords[3,a]);pb=(coords[1,b],coords[2,b],coords[3,b])
        tags[column]=owner[(pa,pb)]
    end
    if kernel isa Mesh
        retag!(kernel.segs,kernel.seg_tag,kernel.coords)
    else
        for block in kernel.blocks
            block.msh==1 && retag!(block.nodes,block.tags,kernel.coords)
        end
    end
    return kernel
end

# Keeps only the dim-2 cell blocks of a transfinite surface kernel result —
# boundary strips and helper blocks never enter a surface part, matching the
# `Mesh(coords; tris=...)` stripping the simplex path performs.
function _surface_part_strip(kernel::MixedMesh,caller::AbstractString,
                             t::Int)
    blocks=ElementBlock[]
    for block in kernel.blocks
        block isa ElementBlock && msh_dimension(block.msh)==2 ||
            continue
        push!(blocks,ElementBlock(block.msh,block.nodes,
                                  zeros(Int32,size(block.nodes,2))))
    end
    isempty(blocks) && throw(ErrorException(
        "$caller: Transfinite Surface[$t] produced no cells"))
    return MixedMesh(kernel.coords,blocks)
end

# Gmsh's unsigned GEdgeLoop corner frame determines the compact lattice, while
# Generator::orientMeshGFace subsequently orients emitted cells to the CAD
# surface before applying the user's Reverse constraint. Keep the interpolation
# frame (also consumed by transfinite volumes) and compare only its topological
# cycle with the signed exterior loop. No floating normal or centroid is needed.
function _transfinite_tri_frame_reversed(m::GeoModel,signed_curves,frame,
                                          caller::AbstractString,t::Int)
    junctions=ntuple(3) do k
        signed=signed_curves[k]
        signed>0 ? m.curves[signed][1] : m.curves[-signed][2]
    end
    start=findfirst(==(frame[1]),junctions)
    start===nothing && throw(ErrorException(
        "$caller: Transfinite Surface[$t] frame is outside its boundary"))
    all(k->frame[k]==junctions[mod1(start+k-1,3)],1:3) && return false
    all(k->frame[k]==junctions[mod1(start-k+1,3)],1:3) && return true
    throw(ErrorException(
        "$caller: Transfinite Surface[$t] frame is not a boundary cycle"))
end

# Four-sided faces use the same unsigned GEdgeLoop interpolation frame as
# three-sided faces. The explicit corner frame can also oppose the CAD loop;
# orient the emitted cells after interpolation, before the user's Reverse.
function _transfinite_quad_frame_reversed(m::GeoModel,signed_curves,frame,
                                           caller::AbstractString,t::Int)
    junctions=ntuple(4) do k
        signed=signed_curves[k]
        signed>0 ? m.curves[signed][1] : m.curves[-signed][2]
    end
    start=findfirst(==(frame[1]),junctions)
    start===nothing && throw(ErrorException(
        "$caller: Transfinite Surface[$t] frame is outside its boundary"))
    all(k->frame[k]==junctions[mod1(start+k-1,4)],1:4) && return false
    all(k->frame[k]==junctions[mod1(start-k+1,4)],1:4) && return true
    throw(ErrorException(
        "$caller: Transfinite Surface[$t] frame is not a boundary cycle"))
end

# A ruled sphere's radius belongs to the original CAD generatrix frame
# (TransfiniteSph uses its first corner), even when the meshing frame rotates
# or reverses. Preserve S(u,v) and map the grid parameters by that D4 symmetry.
@inline _transfinite_quad_corner_uv(k::Int)=
    (k in (2,3) ? 1.0 : 0.0,k in (3,4) ? 1.0 : 0.0)

@inline function _transfinite_quad_frame_parameter(du,dv,u,v)
    return du==1.0 ? u : du==-1.0 ? 1.0-u : dv==1.0 ? v : 1.0-v
end

function _transfinite_quad_sphere_eval(m::GeoModel,t::Int,signed_curves,frame,
                                       center::NTuple{3,Float64},
                                       caller::AbstractString)
    interpolate=_transfinite_sphere_eval(m,t,signed_curves,center,caller)
    original=ntuple(4) do k
        signed=signed_curves[k]
        signed>0 ? m.curves[signed][1] : m.curves[-signed][2]
    end
    Tuple(frame)==original && return interpolate
    slots=ntuple(4) do k
        slot=findfirst(==(frame[k]),original)
        slot===nothing && throw(ErrorException(
            "$caller: Transfinite Surface[$t] frame is outside its boundary"))
        slot
    end
    a=_transfinite_quad_corner_uv(slots[1])
    b=_transfinite_quad_corner_uv(slots[2])
    d=_transfinite_quad_corner_uv(slots[4])
    du=(b[1]-a[1],b[2]-a[2]);dv=(d[1]-a[1],d[2]-a[2])
    return (u,v)->interpolate(
        _transfinite_quad_frame_parameter(du[1],dv[1],u,v),
        _transfinite_quad_frame_parameter(du[2],dv[2],u,v))
end

# Upstream `meshGFaceTransfinite` elliptic-smoothing count: the surface's
# `Smoother`/`setSmoothing` value when set, else `Mesh.Smoothing - 1` (the
# default `Mesh.Smoothing = 1` applies none).
function _transfinite_surface_smoothing(m::GeoModel,t::Int)
    stored=get(m.meshing.smoothing,(2,t),nothing)
    stored===nothing || return max(Int(stored),0)
    return max(Int(m.meshing.native_smoothing)-1,0)
end

# Side tags/keys of a transfinite face: one curve per side, or every curve of
# a composite side in traversal order (`_transfinite_composite_sides`).
_transfinite_side_tags(m,signed_curves,junctions,composite,caller)=
    composite===nothing ? _model_transfinite_side_tags(m,signed_curves,junctions,caller) :
        Tuple(abs(first(curves)) for curves in composite.curves)
_transfinite_side_keys(m,signed_curves,junctions,composite,caller)=
    composite===nothing ? _model_transfinite_side_keys(m,signed_curves,junctions,caller) :
        Tuple(vcat(composite.curves...))

function _transfinite_surface_mesh(m::GeoModel,t::Int,
                                   param_sizes::Dict{Tuple{Int,Float64},
                                                    Float64},
                                   caller::AbstractString;
                                   size_field::Union{Nothing,
                                                     AbstractSizeField}=
                                       nothing,_mesh_input=nothing,
                                    _mesh_node_high_water=nothing,
                                    _return_surface_production=false,
                                    _geometry_points=nothing)
    spec,signed_curves,curve_points,nside,allow_warped,junctions,project_plane,
        sphere_center,ruled_tri,composite=_transfinite_surface_sides(m,t,caller;_mesh_input,
            _geometry_points=_return_surface_production ? nothing : _geometry_points)
    if nside==3
        # `findTransfiniteCorners` canonicalizes an unpinned boundary through
        # `GEdgeLoop` for both triangle algorithms, so the lattice — the
        # collapsed apex included — is independent of declared signs and
        # welds bitwise onto a prism volume's canonical face grid. Emitted
        # surface winding is reconciled below, without changing that
        # interpolation frame.
        if isempty(spec.corners)
            junctions,curve_points=_transfinite_chained_tri(
                m,signed_curves,curve_points,t,caller)
        end
        s1,s2,s3=curve_points
        project=ruled_tri ? _transfinite_ruled_tri_project(m,t,caller) :
            nothing
        recombined=_model_surface_recombined(m,t)
        kernel=if m.meshing.transfinite_tri==1
            (length(s1)==length(s2) && length(s1)==length(s3)) ||
                throw(ArgumentError(
                    "$caller: transfinite Surface[$t] has mismatched " *
                    "boundary curve node counts ($(length(s1)), " *
                    "$(length(s2)), $(length(s3)))"))
            # `Recombine Surface` selects the `_patch` variant, which emits
            # quadrangle blocks where the arrangement pairs base triangles.
            if recombined
                mesh_transfinite_triangle_patch(
                    s1,s2,s3;arrangement=spec.arrangement,
                    smoothing=_transfinite_surface_smoothing(m,t),
                    side_tags=_transfinite_side_tags(m,signed_curves,junctions,composite,caller),
                    project=project)
            else
                mesh_transfinite_triangle(
                    s1,s2,s3;arrangement=spec.arrangement,
                    smoothing=_transfinite_surface_smoothing(m,t),
                    side_tags=_transfinite_side_tags(m,signed_curves,junctions,composite,caller),
                    project=project)
            end
        else
            if recombined
                mesh_transfinite_triangle_collapsed_patch(
                    s1,s2,s3;arrangement=spec.arrangement,
                    side_tags=_transfinite_side_tags(m,signed_curves,junctions,composite,caller),
                    allow_corner_rotation=isempty(spec.corners),
                    project=project)
            else
                mesh_transfinite_triangle_collapsed(
                    s1,s2,s3;arrangement=spec.arrangement,
                    side_tags=_transfinite_side_tags(m,signed_curves,junctions,composite,caller),
                    allow_corner_rotation=isempty(spec.corners),
                    project=project)
            end
        end
        composite===nothing || _transfinite_composite_retag!(kernel,m,curve_points,composite)
        # The entity cache stores the untagged cell complex; boundary
        # curves are not meshed by generate(2).
        mesh=kernel isa MixedMesh ?
            _surface_part_strip(kernel,caller,t) :
            Mesh(kernel.coords;tris=kernel.tris)
        (composite===nothing ? _transfinite_tri_frame_reversed(m,signed_curves,junctions,caller,t) : composite.reversed) &&
            (mesh=_reversed_surface_mesh(mesh,caller,t))
        # Compact triangles have already been smoothed in lattice order;
        # upstream smooths no collapsed grid.
        mesh=_consume_surface_attributes(m,t,_model_orientation_canonical_occ(m,t,mesh,caller),caller)
        return _return_surface_production && _mesh_input!==nothing ?
            _model_transfinite_surface_production(m,t,kernel,mesh,_mesh_input,
                _mesh_node_high_water,param_sizes,caller;size_field,_geometry_points,
                side_keys=_transfinite_side_keys(m,signed_curves,junctions,composite,caller),
                producer_parameters=_model_transfinite_projection_parameters(project,mesh,caller)) : mesh
    end
    if isempty(spec.corners)
        # The chaining helper is generic in side count; only this public
        # surface path changes its frame. Volume-grid consumers keep theirs.
        junctions,curve_points=_transfinite_chained_tri(
            m,signed_curves,curve_points,t,caller)
    end
    interpolate=_model_transfinite_ruled_grid(m,t,signed_curves,junctions,curve_points,_mesh_input,caller;
        curved=sphere_center!==nothing,composite)
    interpolate===nothing && sphere_center!==nothing &&
        (interpolate=_transfinite_quad_sphere_eval(m,t,signed_curves,junctions,sphere_center,caller))
    bottom,right,top,left=curve_points
    smoothing=_transfinite_surface_smoothing(m,t)
    kernel=if _model_surface_recombined(m,t)
        mesh_transfinite_quad_patch(bottom,right,top,left;
                                     side_tags=_transfinite_side_tags(m,signed_curves,junctions,composite,caller),
                                    arrangement=spec.arrangement,
                                    allow_warped=allow_warped,
                                    project_plane=project_plane,
                                    interpolate=interpolate,
                                    smoothing=smoothing)
    else
        mesh_transfinite_patch(bottom,right,top,left;
                                     side_tags=_transfinite_side_tags(m,signed_curves,junctions,composite,caller),
                               arrangement=spec.arrangement,
                               allow_warped=allow_warped,
                               project_plane=project_plane,
                               interpolate=interpolate,
                               smoothing=smoothing)
    end
    composite===nothing || _transfinite_composite_retag!(kernel,m,curve_points,composite)
    mesh=kernel isa MixedMesh ?
        _surface_part_strip(kernel,caller,t) :
        Mesh(kernel.coords;tris=kernel.tris)
    (composite===nothing ? _transfinite_quad_frame_reversed(m,signed_curves,junctions,caller,t) : composite.reversed) &&
        (mesh=_reversed_surface_mesh(mesh,caller,t))
    mesh=_consume_surface_attributes(m,t,_model_orientation_canonical_occ(m,t,mesh,caller),caller)
    L=length(bottom)-1;H=length(right)-1
    birth_rows=Int32[i+1+j*(L+1) for i in 0:L for j in 0:H]
    producer_parameters=_model_transfinite_ruled_parameters(interpolate,mesh,L,H,caller)
    return _return_surface_production && _mesh_input!==nothing ?
        _model_transfinite_surface_production(m,t,kernel,mesh,_mesh_input,
            _mesh_node_high_water,param_sizes,caller;size_field,_geometry_points,
            side_keys=_transfinite_side_keys(m,signed_curves,junctions,composite,caller),
            birth_rows,producer_parameters) : mesh
end

# Continuous `S(u,v)` interior evaluation for a transfinite `In Sphere`
# ruled patch — gmsh's `meshGFaceTransfinite` evaluates the surface's own
# parametrization on the averaged-chord grid (the `TransfiniteQua`
# generatrix blend plus `TransfiniteSph` projection). Generatrices and
# corner vertices are resolved once so per-node evaluation does not
# re-read the loop or re-detect the sphere. Boundary nodes stay on their
# discretized side chains.
function _transfinite_sphere_eval(m::GeoModel,t::Int,gens::Vector{Int},
                                  center::NTuple{3,Float64},
                                  caller::AbstractString)
    S=ntuple(4) do i
        signed=gens[i]
        endpoints=m.curves[abs(signed)]
        m.points[signed>0 ? endpoints[1] : endpoints[2]]
    end
    return (u,v)->_ruled_qua_point(m,gens,S,u,v,center,caller)
end

# Interior evaluation for a three-sided ruled transfinite fill — gmsh's
# `meshGFaceTransfinite` interpolates the boundary vertices in real space
# (`TRAN_TRI`) on `RuledSurface` faces, inverts the interpolated point through
# `GFace::XYZtoUV` with its loose off-surface settings (relax=1,
# `onSurface=false`: `Precision=1e-3`, `MaxIter=10`, silent last-iterate
# fallback), then re-evaluates `point(Up,Vp)` — `TransfiniteTriB` plus any
# `TransfiniteSph` sphere projection. The physical interpolation itself stays
# in the kernel; this callback is the projection half.
function _transfinite_ruled_tri_project(m::GeoModel,t::Int,
                                        caller::AbstractString)
    return _ModelTransfiniteRuledTriProjection(m,t,_model_lc(m),String(caller),
        Dict{Int32,NTuple{2,Float64}}())
end

@inline function _points_close(p,q,tolerance)
    return abs(p[1]-q[1])<=tolerance && abs(p[2]-q[2])<=tolerance &&
           abs(p[3]-q[3])<=tolerance
end

function _validate_surface_embeddings(m::GeoModel,mesh,embedded,
                                      caller::AbstractString;
                                      surface::Int=0)
    owned=nothing
    if surface!=0 && any(pair->pair[1]==1 &&
                         _curve_type(m,pair[2])!==:line,embedded)
        # Curved embedded curves audit against foreign-owned vertices — the
        # map needs the surface's boundary curves alongside the embedded set.
        owned=_curve_owned_coordinates(
            m,Iterators.flatten(
                ((abs(signed) for loop in m.surfaces[surface] for
                  signed in m.loops[loop]),
                 (etag for (edim,etag) in embedded if edim==1))),
            caller)
    end
    _validate_surface_embeddings_owned(m,mesh,embedded,caller,owned)
end

function _validate_surface_embeddings_owned(m::GeoModel,mesh,embedded,
                                            caller::AbstractString,owned)
    for (edim,etag) in embedded
        if edim==0
            p=m.points[etag]
            _node_at(mesh,p)==0 && throw(ErrorException(
                "$caller: embedded Point[$etag] at $p is not a mesh node"))
        elseif edim==1
            if _curve_type(m,etag)===:line
                a,b=m.curves[etag]
                _mesh_covers_segment(mesh, m.points[a], m.points[b]) ||
                    throw(ErrorException(
                        "$caller: embedded Curve[$etag] is not a chain of " *
                        "mesh edges"))
            else
                chain=try
                    _periodic_curve_parameter_nodes(
                        m,mesh,etag,_model_projection_triangle_edges(mesh),
                        0.0,caller;owned=owned)
                catch err
                    err isa InterruptException && rethrow()
                    (err isa ArgumentError || err isa ErrorException) ||
                        rethrow()
                    nothing
                end
                chain===nothing && throw(ErrorException(
                    "$caller: embedded Curve[$etag] is not a chain of " *
                    "mesh edges"))
            end
        end
    end
    return nothing
end

"""
    mesh_model_surface(model, tag; min_angle_deg=25.0,
                       max_periodic_passes=8) -> Mesh

Mesh a native planar surface in `z=0`, including holes and embedded points or
curves. Point characteristic lengths are linearly interpolated over the
deterministic initial constrained triangulation and drive refinement. Coincident
PSLG inputs use the smaller constraint. Stored
straight or curved periodic relations synchronize boundary or embedded curve subdivisions
across each dependency graph, including cycles. Bounded remeshing propagates
new subdivisions to linked curves. Native copies keep their evaluated CAD
coordinates and satisfy the affine tolerance of [`model_periodic_nodes`](@ref).
The triangle mesh is validated against its CAD boundary. When loops meet at
a declared Point, each incident sector must form a distinct open triangle fan.
Such a mesh needs the CAD context for validation. A standalone `validate(mesh)`
still requires a single connected fan at every point. A slave surface copies its
master's mesh; a cyclic surface dependency is rejected explicitly rather than
recursing.
"""
function mesh_model_surface(m::GeoModel,tag::Integer;min_angle_deg::Real=25.0,
                            max_periodic_passes=8,
                            size_field::Union{Nothing,AbstractSizeField}=nothing,
                            _extrude_edges=nothing,_extrude_scope=nothing,
                            _mesh_input=nothing,
                            _mesh_node_high_water=nothing,
                            _mesh_element_high_water=UInt64(0),
                            _return_surface_production=false,
                            _geometry_points=nothing,
                            _boundary_regrade::Bool=true,
                            _mesh1d_options::Union{Nothing,_ModelMesh1DOptions}=nothing)
    caller="mesh_model_surface"
    options=_model_algorithm_size_options(m,_mesh1d_options,caller)
    t=_tag(tag,caller,2)
    # discreteFace::mesh on a stored parametrization (ModelDiscreteFaceParam.jl).
    !haskey(m.surfaces,t) && _discrete_face_param(m,t)!==nothing &&
        return _discrete_face_mesh_model_surface(m,t,caller;size_field,
            _mesh_input,_mesh_node_high_water,_mesh_element_high_water,
            _mesh1d_options,_return_surface_production)
    haskey(m.surfaces,t) || throw(ArgumentError(
        "$caller: unknown Surface[$t]"))
    _mesh_input===nothing && _model_require_point_mesh_geometry(m,caller)
    if _mesh_input!==nothing
        retained=_model_mesh_product(_mesh_input,2,t;caller)
        retained!==nothing && any(block->!isempty(block.nodes),retained.blocks) && return retained
    end
    max_periodic_passes isa Bool && throw(ArgumentError(
        "$caller: max_periodic_passes must not be Bool"))
    max_periodic_passes isa Integer || throw(ArgumentError(
        "$caller: max_periodic_passes must be an integer"))
    1<=max_periodic_passes<=64 || throw(ArgumentError(
        "$caller: max_periodic_passes must be in 1:64"))
    npasses=Int(max_periodic_passes)
    # `meshGFace::operator()` tries `MeshTransfiniteSurface` before
    # `MeshExtrudedSurface`: a `Transfinite Surface` on a swept cap keeps its
    # transfinite mesh, which the QuadTri region then has to follow. A
    # lateral is re-triangulated afterwards by QuadToTriLateralRemesh with
    # the Region's diagonals, so the planned wall stands.
    planned=haskey(m.meshing.transfinite_surfaces,t) &&
        get(m.meshing.extrude_sources,(2,t),(0,0))[1]==2 ? nothing :
        _extrude_nonew_surface_mesh(m,t,caller;scope=_extrude_scope,
            min_angle_deg=min_angle_deg,max_periodic_passes=npasses,
            size_field=size_field,_mesh_input=_mesh_input)
    planned===nothing || return _recombine3d_fold_surface_part(m,t,planned)
    # A periodic curve relation whose far endpoint lives on a surface paired
    # with this one by a dim-2 relation needs no local synchronization — the
    # slave-copy path reproduces the master's boundary nodes by construction.
    partner_curves=Set{Int}()
    for constraint in model_periodic_constraints(m)
        constraint.dim==2 || continue
        partner=Int(constraint.slave_entity)==t ? Int(constraint.master_entity) :
                Int(constraint.master_entity)==t ? Int(constraint.slave_entity) :
                0
        (partner!=0 && haskey(m.surfaces,partner)) || continue
        for loop in m.surfaces[partner],signed in m.loops[loop]
            push!(partner_curves,abs(signed))
        end
        _,partner_embedded=_model_surface_embedding_tags(m,partner,caller)
        union!(partner_curves,Set{Int}(partner_embedded))
    end
    constraints=_surface_periodic_constraints(
        m,t,caller;external_curves=partner_curves)
    # `meshGFace::operator()`: `MeshTransfiniteSurface` runs first, then
    # `MeshExtrudedSurface`, then the mesh-master (periodic) copy — a
    # `Layers` extrusion sweeps its lateral/top surfaces before the slave
    # path is ever consulted.
    haskey(m.meshing.transfinite_surfaces,t) || begin
        swept=_extrude_surface_mesh(
            m,t,caller;min_angle_deg=min_angle_deg,
            max_periodic_passes=max_periodic_passes,size_field=size_field,
            edges=_extrude_edges,scope=_extrude_scope,_mesh_input,
            _return_production=_return_surface_production,_options=options)
        swept===nothing || return _recombine3d_fold_surface_part(m,t,swept)
    end
    # A slave surface takes its master's mesh verbatim, like upstream's
    # meshGFace copy path — the master is meshed on demand so the relation
    # holds even when the caller never meshed it directly. Upstream defers a
    # slave whose master is still pending, starving a dependency cycle —
    # here the copy is recursive, so the cycle is rejected explicitly instead.
    surface_constraint=nothing
    for constraint in model_periodic_constraints(m)
        constraint.dim==2 && Int(constraint.slave_entity)==t || continue
        surface_constraint=constraint
        break
    end
    if surface_constraint!==nothing && !(haskey(m.meshing.transfinite_surfaces,t) &&
            _mesh_input!==nothing && _return_surface_production)
        chain=Int[t]
        current=Int(surface_constraint.master_entity)
        while haskey(m.periodic,(2,current))
            current in chain && throw(ArgumentError(
                "$caller: cyclic periodic dependency " * join((
                    "Surface[$entity]" for entity in vcat(chain,current)),
                    " -> ")))
            push!(chain,current)
            current=Int(m.periodic[(2,current)].master_entity)
        end
        if _mesh_input!==nothing && _return_surface_production
            return _recombine3d_fold_surface_part(m,t,
                _model_periodic_surface_production(m,surface_constraint,
                _mesh_input,_mesh_node_high_water,_mesh_element_high_water,caller))
        end
        master_mesh=mesh_model_surface(
            m,Int(surface_constraint.master_entity);
            min_angle_deg=min_angle_deg,
            max_periodic_passes=max_periodic_passes,size_field=size_field,
            _extrude_scope=_extrude_scope,_mesh1d_options=options,
            _boundary_regrade=_boundary_regrade)
        output=_model_periodic_surface_mesh(
            m,master_mesh,surface_constraint,caller)
        return _recombine3d_fold_surface_part(m,t,
            _model_surface_boundary_writeback!(m,t,output,caller))
    end
    # Parametric OCC faces — analytic Cylinder/Sphere/Cone/Torus records and
    # tensor patches carrying edge pcurves (trimmed NURBS surfaces, lofts and
    # materialized primitive shells) — tessellate their (u,v) domain through
    # the same kernel `_model_volume_surface_mesh` applies inside a volume
    # PLC. Upstream `meshGFace` takes this parametric path on OCC faces even
    # outside a volume, so a standalone curved face must not fall through to
    # the planar gate. As in meshGFace, ordinary Delaunay and Frontal
    # producers smooth in UV with Mesh.Smoothing before the final CAD lift.
    # The per-face Smoother attribute belongs to transfinite construction. A
    # `Transfinite Surface` whose sides do not match is meshed here as well.
    if _model_occ_curved_surface(m,t) && !(haskey(m.meshing.transfinite_surfaces,t) &&
            _model_transfinite_source_admitted(m,t,_mesh_input,caller))
        embeds=get(m.embeds,(2,t),NTuple{2,Int}[])
        recombine=_model_surface_recombined(m,t)
        fullquad=recombine && m.meshing.recombine_algo in (2,3)
        recombine && !(m.meshing.recombine_algo in (0,1,2,3)) && throw(ArgumentError(
            "$caller: Mesh.RecombinationAlgorithm=$(m.meshing.recombine_algo) " *
            "is unsupported on curved Surface[$t]"))
        # Same admission `_model_volume_surface_mesh` applies: the parametric
        # kernel is the supported native producer for the Delaunay-family
        # policies 3/5/6 — AUTO resolves to MeshAdapt off-plane and the
        # remaining selectors keep the loud not-implemented rejection. The
        # `metric=true` extension additionally admits upstream's BAMG
        # selector, which `_model_occ_metric_surface_mesh` implements on the
        # face's own (u,v) chart.
        algorithm=_normal_surface_mesh_algorithm(m,t,caller;metric=true)
        # A full-quad chart consumes a temporary half-resolution Curve mesh.
        # Embedded constraints need the actual lower products even for a
        # direct mesh_model_surface call. Neither may use the welded fallback.
        constrained_chart=fullquad || !isempty(embeds)
        if constrained_chart
            _gmsh_native_occ_admitted(m,t,algorithm) || throw(ArgumentError(
                "$caller: " * (fullquad ? "Mesh.RecombinationAlgorithm=$(m.meshing.recombine_algo)" :
                "embedded entities") * " on curved Surface[$t] require a nonperiodic " *
                "B-spline or Bezier patch with a boundary wire"))
        end
        if _return_surface_production && _gmsh_native_periodic_admitted(m,t,algorithm)
            production=_gmsh_native_periodic_surface(m,t,options,_mesh_input,
                _mesh_node_high_water,caller;algorithm,size_field,
                element_high_water=_mesh_element_high_water)
            # meshGFace (Mesh.AlgorithmSwitchOnFailure): a non-planar OCC face
            # whose Delaunay-family mesh fails isMeshValid is remeshed with
            # MeshAdapt. The previous producer folded such faces (a cone with
            # top radius 1e-3: 11 triangles reversed, then a failed volume).
            if production===:invalid
                algorithm=1
            elseif production!==nothing
                return _finish_occ_surface(m,t,production,options,caller,true)
            end
        end
        if algorithm in (1,7)
            producer=algorithm==1 ? _model_occ_meshadapt_surface_mesh : _model_occ_metric_surface_mesh
            production=((Base.inferencebarrier(producer)(m,t,caller;
                size_field=size_field,_mesh_input=_mesh_input,
                _constrained_chart=constrained_chart,
                _mesh1d_options=options,
                _mesh_node_high_water=_mesh_node_high_water,
                _mesh_element_high_water=_mesh_element_high_water,
                _boundary_regrade=_boundary_regrade))::_ModelSurfaceProduction)
            mesh=production.mesh
            diag=validate(mesh)
            diag.ok || throw(ErrorException(
                "$caller: invalid mesh — "*join(diag.messages,"; ")))
            _surface_cell_count(mesh)>0 || throw(ErrorException(
                "$caller: Surface[$t] produced no cells"))
            if get(m.meshing.reverse,(2,t),false)
                mesh=_reversed_surface_mesh(mesh,caller,t)
                production=_ModelSurfaceProduction(mesh,production.node_tags,
                    production.node_owners,production.node_parameters,
                    production.retained_nodes,production.node_high_water,
                    production.element_tags,production.element_high_water,
                    production.birth_rows,production.constructor_mesh,
                    production.source_node_updates,
                    production.native_recombine_events,production.curve_chains)
            end
            return _finish_occ_surface(m,t,production,options,caller,
                _return_surface_production)
        end
        if constrained_chart || (_return_surface_production && algorithm!=3 &&
                _gmsh_native_occ_admitted(m,t,algorithm))
            production=_gmsh_native_occ_surface(m,t,options,_mesh_input,
                _mesh_node_high_water,caller;algorithm,size_field,
                element_high_water=_mesh_element_high_water)
            return _finish_occ_surface(m,t,production,options,caller,_return_surface_production)
        end
        if _return_surface_production || recombine
            # meshGFace consumes the actual lower-dimensional products, so
            # the detached Point/Curve producer supplies the boundary
            # vertices' real identities — retained bitwise, like the planar
            # native path — while interior vertices mint fresh labels.
            lower_input,lower_limit=_return_surface_production ?
                _gmsh_native_surface_lower_input(m,options,_mesh_input,
                    _mesh_node_high_water,caller) : (nothing,UInt64(0))
            mesh,owners,params,_=((Base.inferencebarrier(_model_occ_curved_surface_mesh_tracked)(
                m,t,caller;initial_only=algorithm==3,sized_algorithm=algorithm,
                size_field,_mesh1d_options=options))::Tuple{Mesh, Vector{Tuple{Int, Int32}}, NodeParameterColumn, NamedTuple})
            diag=validate(mesh)
            diag.ok || throw(ErrorException(
                "$caller: invalid mesh — "*join(diag.messages,"; ")))
            _surface_cell_count(mesh)>0 || throw(ErrorException(
                "$caller: Surface[$t] produced no cells"))
            get(m.meshing.reverse,(2,t),false) &&
                (mesh=_reversed_surface_mesh(mesh,caller,t))
            production=_occ_curved_surface_production(m,t,mesh,owners,params,
                lower_input,lower_limit,caller)
            return _finish_occ_surface(m,t,production,options,caller,
                _return_surface_production)
        end
        mesh=((Base.inferencebarrier(_model_occ_curved_surface_mesh)(m,t,caller;
            initial_only=algorithm==3,sized_algorithm=algorithm,size_field,
            _mesh1d_options=options))::Mesh)
        diag=validate(mesh)
        diag.ok || throw(ErrorException(
            "$caller: invalid mesh — "*join(diag.messages,"; ")))
        _surface_cell_count(mesh)>0 || throw(ErrorException(
            "$caller: Surface[$t] produced no cells"))
        get(m.meshing.reverse,(2,t),false) &&
            (mesh=_reversed_surface_mesh(mesh,caller,t))
        # No boundary writeback here: the kernel's boundary vertices are the
        # canonical `_periodic_curve_point` evaluations shared bitwise with
        # every sibling face, and the welded 3-D mesh carries no dedicated
        # boundary-edge chain for seam edges to recover against.
        return _recombine3d_fold_surface_part(m,t,mesh)
    end
    # Gate the CDT path before lazy boundary-curve grading touches curve
    # evaluators — a curved or geometrically inconsistent surface must reject
    # through the planar-surface contract, not a downstream evaluator error.
    # Transfinite surfaces grade their boundary laws directly instead.
    # An OpenCASCADE plane carries its own frame: Gmsh never asks whether
    # its boundary is coplanar (STEP vertices are not to 1e-12), and the
    # native producer meshes it in that frame.
    occ_plane=let geometry=get(m.surface_geometry,t,nothing)
        geometry!==nothing && hasproperty(geometry,:occ) && geometry.occ===:plane
    end
    if !haskey(m.meshing.transfinite_surfaces,t) && _surface_mesh_algorithm(m,t)!=3 &&
       !(occ_plane && (_return_surface_production || _mesh_input!==nothing))
        _model_surface_plane_admission(m,t,caller)
    end
    bl_plan=_model_surface_bl_specs(m,t;report_error=options.report_error)
    forced=Dict{Int,Vector{Float64}}()
    param_sizes=if bl_plan===nothing && !haskey(m.meshing.transfinite_surfaces,t) &&
                   _surface_mesh_algorithm(m,t)==3
        # The actual Point/Curve producer has already applied its grading
        # policy, or the detached direct-Model adapter will run it once.
        Dict{Tuple{Int,Float64},Float64}()
    else
        _attribute_forced_parameters(m,t,forced,caller;_mesh1d_options=options)
    end
    mesh=nothing;embedded=NTuple{2,Int}[];production=nothing
    # Synced periodic parameters propagated across a relation carry their
    # paired node's coordinates through the transform — see
    # `_synchronize_periodic_parameters!`/`_periodic_forced_curve_point`.
    periodic_positions=Dict{Int,Dict{Float64,NTuple{3,Float64}}}()
    # `BoundaryLayer Field =` wall-offset pass — upstream's
    # `Mesh2DWithBoundaryLayers` grows vertex columns off the face's
    # field-listed boundary edges and re-fills the shrunken domain before the
    # ordinary mesher runs. Bounded to the plane CDT path: transfinite,
    # extruded, periodic-slave and parametric faces keep their producers
    # (the early returns above already claimed them). A periodic curve
    # keeps its grading and correspondence through the strip and fill.
    if bl_plan!==nothing && !haskey(m.meshing.transfinite_surfaces,t)
        bl_specs,bl_dropped=bl_plan
        plane=_model_surface_plane(m,t,caller;allow_ruled=true)
        # Upstream `Mesh2DWithBoundaryLayers` works on the face's own
        # parametrization — ruled/tric patches take their `(u,v)` chart
        # (every generatrix edge is straight there, including curved
        # boundaries the plane projection cannot represent); plane surfaces
        # keep the identical plane frame.
        uv=_surface_type(m,t) in (:ruled,:tric)
        local lower_input,lower_limit
        use_source=_mesh_input!==nothing || _return_surface_production
        if use_source
            lower_input,lower_limit=_gmsh_native_surface_lower_input(
                m,options,_mesh_input,_mesh_node_high_water,caller)
            isempty(constraints) || _bl_periodic_source_positions!(
                periodic_positions,m,constraints,lower_input,caller)
        end
        local bl_owners,bl_params
        for pass in 1:npasses
            mesh,bl_owners,bl_params=((Base.inferencebarrier(_model_bl_surface_mesh)(
                m,t,bl_specs,forced,param_sizes,plane,caller;
                _periodic_positions=periodic_positions,uv=uv,
                dropped_curves=bl_dropped,size_field,options,
                algorithm=_surface_mesh_algorithm(m,t)))::Tuple{Union{Mesh, MixedMesh}, Vector{Tuple{Int, Int32}}, NodeParameterColumn})
            isempty(constraints) && break
            _synchronize_periodic_parameters!(
                forced,m,mesh,constraints,t,periodic_positions) || break
            pass<npasses || throw(ErrorException(
                "$caller: periodic curve synchronization did not converge " *
                "within $npasses passes"))
        end
        if !use_source && !isempty(constraints)
            mesh=_snap_surface_periodic(m,mesh,constraints,caller)
        end
        get(m.meshing.reverse,(2,t),false) &&
            (mesh=_reversed_surface_mesh(mesh,caller,t))
        mesh=_model_surface_boundary_writeback!(m,t,mesh,caller)
        _validate_surface_embeddings(m,mesh,
            get(m.embeds,(2,t),NTuple{2,Int}[]),caller;surface=t)
        diagnostic=validate(mesh)
        diagnostic.ok || throw(ErrorException(
            "$caller: invalid final mesh — "*join(diagnostic.messages,"; ")))
        if use_source
            # The actual lower-dimension producer has already minted the
            # boundary vertices' real identities — retained bitwise, like
            # the planar native path — while strip/fill vertices mint fresh
            # labels off the authority's high water.
            product=_bl_surface_production(m,t,mesh,bl_owners,bl_params,
                                            lower_input,lower_limit,caller)
            isempty(constraints) || _bl_periodic_curve_chains!(product,m,constraints,caller)
            return _recombine3d_fold_surface_part(m,t,product)
        end
        return _recombine3d_fold_surface_part(m,t,mesh)
    end
    for pass in 1:npasses
        mesh,embedded=_mesh_model_surface_once(
            m,t,forced,min_angle_deg,caller;size_field=size_field,
            param_sizes=param_sizes,_mesh1d_options=options,_mesh_input,
            _mesh_node_high_water,_mesh_element_high_water,
            _return_surface_production,_geometry_points,
            _boundary_regrade,_periodic_positions=periodic_positions)
        if mesh isa _ModelSurfaceGeometryProduction
            production=mesh;mesh=production.production.mesh
        elseif mesh isa _ModelSurfaceProduction
            production=mesh;mesh=production.mesh
        end
        isempty(constraints) && break
        changed=_synchronize_periodic_parameters!(
            forced,m,mesh,constraints,t,periodic_positions)
        if changed
            pass<npasses || throw(ErrorException(
                "$caller: periodic curve synchronization did not converge " *
                "within $npasses passes"))
            continue
        end
        if production===nothing
            mesh=_snap_surface_periodic(m,mesh,constraints,caller)
        else
            # Actual lower-source Curve vertices keep their own CAD-evaluated
            # coordinates. Native periodic copies reparametrize on the slave
            # curve; their stored XYZ need not equal affine(master) bitwise.
            # Validate the existing relation tolerance without moving them.
            for constraint in _model_periodic_constraint_order(constraints,caller)
                mapping=_model_periodic_snap_mapping(m,mesh,constraint)
                _model_mapping_matches(m,mesh,constraint,mapping,caller;exact=false)
            end
        end
        break
    end
    (mesh isa Mesh || mesh isa MixedMesh) || throw(ErrorException(
        "$caller: internal surface meshing pass produced no mesh"))
    # Write the refined boundary subdivision back onto the curves — upstream
    # `meshGFace` updates each `GEdge`'s mesh with face-refinement splits, so
    # the emitted line elements share the face's vertices.
    # The native producer consumes actual lower-dimensional cells and never
    # splits their constraints. Retained Curve points must remain those exact
    # source objects rather than be projected and re-evaluated afterward.
    production===nothing && (mesh=_model_surface_boundary_writeback!(m,t,mesh,caller))
    _validate_surface_embeddings(m,mesh,embedded,caller;surface=t)
    point_owners=production isa _ModelSurfaceProduction ? production.node_owners : nothing
    diagnostic=_model_validate_surface(m,t,mesh,point_owners)
    diagnostic.ok || throw(ErrorException(
        "$caller: invalid final mesh — "*join(diagnostic.messages,"; ")))
    production===nothing || !_return_surface_production || begin
        actual=production isa _ModelSurfaceGeometryProduction ? production.production : production
        result=_ModelSurfaceProduction(mesh,actual.node_tags,actual.node_owners,
            actual.node_parameters,actual.retained_nodes,actual.node_high_water,
            actual.element_tags,actual.element_high_water,actual.birth_rows,
            actual.constructor_mesh,actual.source_node_updates,
            actual.native_recombine_events,actual.curve_chains)
        return _recombine3d_fold_surface_part(m,t,
            production isa _ModelSurfaceGeometryProduction ?
            _ModelSurfaceGeometryProduction(result,production.geometry) : result)
    end
    return _recombine3d_fold_surface_part(m,t,mesh)
end

@inline function _model_compensated_add(
    total::Float64,correction::Float64,value::Float64)
    adjusted=value-correction
    updated=total+adjusted
    return updated,(updated-total)-adjusted
end

function _model_oriented_shell_volume(
    coordinates::Vector{NTuple{3,Float64}},
    faces::Vector{NTuple{3,Int32}},shell::Int,caller::AbstractString)
    isempty(faces) && throw(ArgumentError(
        "$caller: Surface Loop[$shell] has no triangles"))
    # The incidences of every edge, as (edge, order of incidence) keys sorted
    # into edge order: the runs are the edges in sorted order and each run
    # keeps its incidences in face order, as a table of edge lists would.
    # Each cell has three incidences, so its neighbours fill three slots.
    count=length(faces)
    records=Vector{Tuple{UInt64,Int32}}(undef,3count)
    @inbounds for (cell,(first_node,second_node,third_node)) in pairs(faces)
        corner=0
        for (start_node,stop_node) in
                ((first_node,second_node),(second_node,third_node),
                 (third_node,first_node))
            low,high=minmax(start_node,stop_node)
            key=(UInt64(reinterpret(UInt32,low))<<32)|UInt64(reinterpret(UInt32,high))
            corner+=1
            records[3(cell-1)+corner]=(key,Int32(3(cell-1)+corner-1))
        end
    end
    sort!(records)
    direction(incidence)=begin
        cell=incidence÷3+1;face=faces[cell];corner=incidence%3+1
        start_node=face[corner];stop_node=face[corner%3+1]
        (Int32(cell),start_node<stop_node)
    end
    neighbors=Vector{Tuple{Int32,Bool}}(undef,3count)
    filled=zeros(UInt8,count)
    position=1
    @inbounds while position<=length(records)
        key=records[position][1];stop=position
        while stop<length(records) && records[stop+1][1]==key
            stop+=1
        end
        if stop-position+1!=2
            edge=(reinterpret(Int32,UInt32(key>>32)),reinterpret(Int32,UInt32(key&0xffffffff)))
            throw(ArgumentError(
                "$caller: Surface Loop[$shell] triangle edge $edge has " *
                "incidence $(stop-position+1); expected 2"))
        end
        first_cell,first_direction=direction(Int(records[position][2]))
        second_cell,second_direction=direction(Int(records[stop][2]))
        same_direction=first_direction==second_direction
        neighbors[3(first_cell-1)+(filled[first_cell]+=0x01)]=(second_cell,same_direction)
        neighbors[3(second_cell-1)+(filled[second_cell]+=0x01)]=(first_cell,same_direction)
        position=stop+1
    end
    adjacency(cell)=view(neighbors,3(cell-1)+1:3(cell-1)+Int(filled[cell]))
    seen=falses(length(faces));flipped=falses(length(faces))
    seen[1]=true;stack=Int32[1];visited=0
    while !isempty(stack)
        cell=pop!(stack);visited+=1
        for (neighbor,same_direction) in adjacency(cell)
            required_flip=xor(flipped[cell],same_direction)
            if seen[neighbor]
                flipped[neighbor]==required_flip || throw(ArgumentError(
                    "$caller: Surface Loop[$shell] triangle winding is " *
                    "non-orientable"))
            else
                seen[neighbor]=true
                flipped[neighbor]=required_flip
                push!(stack,neighbor)
            end
        end
    end
    visited==length(faces) || throw(ArgumentError(
        "$caller: Surface Loop[$shell] triangle mesh is disconnected"))

    anchor=coordinates[faces[1][1]]
    signed_total=0.0;signed_correction=0.0
    magnitude_total=0.0;magnitude_correction=0.0
    for (cell,(first_node,second_node,third_node)) in pairs(faces)
        flipped[cell] && ((second_node,third_node)=(third_node,second_node))
        value=tet_signed_volume(
            anchor,coordinates[first_node],coordinates[second_node],
            coordinates[third_node])
        isfinite(value) || throw(ArgumentError(
            "$caller: Surface Loop[$shell] volume is not finite"))
        signed_total,signed_correction=_model_compensated_add(
            signed_total,signed_correction,value)
        magnitude_total,magnitude_correction=_model_compensated_add(
            magnitude_total,magnitude_correction,abs(value))
    end
    volume=abs(signed_total)
    volume>0 || throw(ArgumentError(
        "$caller: Surface Loop[$shell] encloses zero represented volume"))
    return volume,magnitude_total
end

function _model_mesh_volume(mesh::Mesh,caller::AbstractString)
    total=0.0;correction=0.0
    for cell in 1:ntets(mesh)
        value=tet_volume(
            _model_mesh_coordinate(mesh,mesh.tets[1,cell]),
            _model_mesh_coordinate(mesh,mesh.tets[2,cell]),
            _model_mesh_coordinate(mesh,mesh.tets[3,cell]),
            _model_mesh_coordinate(mesh,mesh.tets[4,cell]))
        isfinite(value) || throw(ArgumentError(
            "$caller: tetrahedron $cell has non-finite volume"))
        total,correction=_model_compensated_add(total,correction,value)
    end
    (isfinite(total) && total>0) || throw(ArgumentError(
        "$caller: tetrahedron mesh has no finite positive volume"))
    return total
end

# Signed boundary volume with each cyclic face split from its first vertex.
# `_VOLUME_CELL_FACES` stores incidence cycles, so the bottom caps and two tet
# faces need their reference winding reversed. Anchor every determinant at an
# actual corner: origin-based products lose local volume under translation,
# and a rounded centroid can lie on a face of a thin represented cell. This
# signed sum is not a whole-domain Jacobian certificate for a warped cell.
# `_VOLUME_CELL_FACES` with every face as four slots (0 for the fourth corner
# of a triangle): one concrete element type, so a pass over the cells of a mesh
# reads them without a boxed tuple per face.
const _VOLUME_CELL_FACE_SLOTS=Dict{Int,Vector{NTuple{4,Int}}}(msh=>
    NTuple{4,Int}[length(f)==3 ? (f[1],f[2],f[3],0) : f for f in faces]
    for (msh,faces) in _VOLUME_CELL_FACES)

# The two faces of each volume cell that `_VOLUME_CELL_FACES` stores as
# incidence cycles winding into the cell.
@inline _volume_cell_face_reversed(msh::Int,face_index::Int)=
    msh==4 ? (face_index==1 || face_index==3) :
             ((msh==5 || msh==6) && face_index==1)

function _volume_cell_signed_volume(coords::AbstractMatrix{Float64},
                                    nodes::AbstractMatrix{Int32},
                                    cell::Int,msh::Int)
    @inbounds first_node=nodes[1,cell]
    @inbounds anchor=(coords[1,first_node],coords[2,first_node],coords[3,first_node])
    total=0.0;correction=0.0
    @inbounds for (face_index,f) in pairs(_VOLUME_CELL_FACE_SLOTS[msh])
        reverse_face=_volume_cell_face_reversed(msh,face_index)
        a1=nodes[f[1],cell]
        pa=(coords[1,a1],coords[2,a1],coords[3,a1])
        for k in 2:(f[4]==0 ? 2 : 3)
            a2=nodes[f[k],cell];a3=nodes[f[k+1],cell]
            pb=(coords[1,a2],coords[2,a2],coords[3,a2])
            pc=(coords[1,a3],coords[2,a3],coords[3,a3])
            # A fan triangle through the anchor spans an exactly zero volume;
            # answering it directly skips the exact fallback the degenerate
            # determinant would take, with the same value.
            value=(a1==first_node || a2==first_node || a3==first_node) ? 0.0 :
                tet_signed_volume(anchor,pa,pb,pc)
            total,correction=_model_compensated_add(
                total,correction,reverse_face ? -value : value)
        end
    end
    return total
end

# The outward corners of face `f` (slots of `_VOLUME_CELL_FACE_SLOTS`) of cell
# `cell`; the fourth is 0 for a triangle.
@inline function _volume_cell_face_corners(nodes,cell,f,reversed::Bool)
    a=nodes[f[1],cell];b=nodes[f[2],cell];c=nodes[f[3],cell]
    f[4]==0 && return reversed ? (a,c,b,Int32(0)) : (a,b,c,Int32(0))
    d=nodes[f[4],cell]
    return reversed ? (a,d,c,b) : (a,b,c,d)
end

function _count_volume_cell_faces!(triangles::Dict{NTuple{3,Int32},Int32},
        quads::Dict{NTuple{4,Int32},Int32},coords::Matrix{Float64},
        nodes::Matrix{Int32},msh::Int,caller::AbstractString)
    faces=_VOLUME_CELL_FACE_SLOTS[msh]
    sizehint!(any(f->f[4]==0,faces) ? triangles : quads,
              length(triangles)+3*size(nodes,2))
    @inbounds for cell in axes(nodes,2)
        value=_volume_cell_signed_volume(coords,nodes,cell,msh)
        isfinite(value) || throw(ArgumentError(
            "$caller: MSH $msh cell $cell has non-finite volume"))
        for (face_index,f) in pairs(faces)
            corners=_volume_cell_face_corners(nodes,cell,f,
                _volume_cell_face_reversed(msh,face_index))
            if corners[4]==0
                key=_model_projection_face_key((corners[1],corners[2],corners[3]))
                triangles[key]=get(triangles,key,Int32(0))+Int32(1)
            else
                key=_model_projection_face_key(corners)
                quads[key]=get(quads,key,Int32(0))+Int32(1)
            end
        end
    end
    return nothing
end

function _boundary_volume_sum(triangles,quads,coords::Matrix{Float64},
        nodes::Matrix{Int32},msh::Int,anchor,total::Float64,correction::Float64,
        caller::AbstractString)
    faces=_VOLUME_CELL_FACE_SLOTS[msh]
    @inbounds for cell in axes(nodes,2)
        for (face_index,f) in pairs(faces)
            corners=_volume_cell_face_corners(nodes,cell,f,
                _volume_cell_face_reversed(msh,face_index))
            count=corners[4]==0 ? triangles[_model_projection_face_key(
                    (corners[1],corners[2],corners[3]))] :
                quads[_model_projection_face_key(corners)]
            count==1 || continue
            pa=(coords[1,corners[1]],coords[2,corners[1]],coords[3,corners[1]])
            anchor===nothing && (anchor=pa)
            for k in 2:(corners[4]==0 ? 2 : 3)
                b=corners[k];c=corners[k+1]
                pb=(coords[1,b],coords[2,b],coords[3,b])
                pc=(coords[1,c],coords[2,c],coords[3,c])
                value=tet_signed_volume(anchor,pa,pb,pc)
                isfinite(value) || throw(ArgumentError(
                    "$caller: boundary mesh face $(corners[1:(corners[4]==0 ? 3 : 4)]) " *
                    "has non-finite volume"))
                total,correction=_model_compensated_add(total,correction,value)
            end
        end
    end
    return anchor,total,correction
end

function _model_mesh_volume(mesh::MixedMesh,caller::AbstractString)
    # The represented volume is the divergence sum over the cell complex's
    # boundary. A per-cell corner fan is not a valid substitute: two cells
    # sharing a warped quadrilateral fan its interior on opposite diagonals,
    # so those interior contributions never cancel. Boundary faces are
    # stored once each in their outward cyclic order, which also reproduces
    # the emitted surface winding's own diagonal split.
    triangles=Dict{NTuple{3,Int32},Int32}()
    quads=Dict{NTuple{4,Int32},Int32}()
    for block in mesh.blocks
        block isa ElementBlock || continue
        msh=Int(block.msh)
        haskey(_VOLUME_CELL_FACE_SLOTS,msh) || continue
        _count_volume_cell_faces!(triangles,quads,mesh.coords,
            block.nodes,msh,caller)
    end
    isempty(triangles) && isempty(quads) && throw(ArgumentError(
        "$caller: volume mesh has no finite positive volume"))
    anchor=nothing;total=0.0;correction=0.0
    for block in mesh.blocks
        block isa ElementBlock || continue
        msh=Int(block.msh)
        haskey(_VOLUME_CELL_FACE_SLOTS,msh) || continue
        anchor,total,correction=_boundary_volume_sum(triangles,quads,mesh.coords,
            block.nodes,msh,anchor,total,correction,caller)
    end
    (isfinite(total) && total!=0) || throw(ArgumentError(
        "$caller: volume mesh has no finite positive volume"))
    return abs(total)
end

function _model_certify_explicit_volume_semantics(
    mesh,volume::Int,expected_volume::Float64,
    comparison_scale::Float64,caller::AbstractString)
    actual_volume=_model_mesh_volume(mesh,caller)
    tolerance=128eps(Float64)*max(comparison_scale,actual_volume)
    abs(actual_volume-expected_volume)<=tolerance || throw(ArgumentError(
        "$caller: Volume[$volume] surface loops do not form disjoint cavity " *
        "shells inside the exterior (mesh volume $actual_volume; " *
        "exterior-minus-cavities volume $expected_volume)"))
    return nothing
end

function _model_explicit_volume_fill(
    surface::Mesh,volume::Int,caller::AbstractString;
    interior_points=nothing)
    try
        return interior_points===nothing ? tetrahedralize(surface) :
               tetrahedralize(surface;interior_points=interior_points)
    catch err
        err isa InterruptException && rethrow()
        (err isa ArgumentError || err isa ErrorException) || rethrow()
        throw(ArgumentError(
            "$caller: explicit Volume[$volume] shell geometry cannot be " *
            "tetrahedralized — $(sprint(showerror,err))"))
    end
end

function _model_volume_periodic_surface_constraints(
    m::GeoModel,volume::Int,caller::AbstractString)
    _,curve_tags,surface_tags,_,_,boundary_surfaces=
        _model_volume_embedding_inventory(m,volume,caller)
    curve_set=Set(curve_tags)
    surface_set=Set(surface_tags)
    boundary_set=Set(abs.(boundary_surfaces))
    constraints=ModelPeriodicConstraint[]
    for constraint in model_periodic_constraints(m)
        slave=Int(constraint.slave_entity)
        master=Int(constraint.master_entity)
        if constraint.dim==1
            continue
        elseif constraint.dim==2
            slave_present=slave in surface_set
            master_present=master in surface_set
            (slave_present || master_present) || continue
            # The copy relation is a per-slave-`GFace` record upstream: a
            # Region the relation reaches only through its master does not
            # carry the constraint. A slave on this boundary is enforced
            # against its actual produced copy even when the master bounds a
            # different Region (cross-Region pair) or several (shared wall).
            slave_present || continue
            slave in boundary_set || throw(ArgumentError(
                "$caller: periodic Surface[$slave] must bound explicit " *
                "Volume[$volume]"))
            push!(constraints,constraint)
        elseif constraint.dim==3
            continue
        else
            throw(ArgumentError(
                "$caller: unsupported periodic dimension $(constraint.dim)"))
        end
    end
    # Dim-1 relations derived from a boundary surface pair are enforced by
    # the slave-face copy (upstream `GEdge::setMeshMaster` inside
    # `GFace::setMeshMaster`). An independent curve relation between this
    # Region's curves is enforced by the curve copy its boundary surfaces
    # already carry, as upstream's own `GEdge::setMeshMaster` is, and the
    # projection serializes it with the other stored relations; only a
    # relation with one entity on this Region remains a blocker.
    implied=Set{NTuple{2,Int}}()
    for constraint in constraints
        _,pairs,_=_model_periodic_surface_edge_map(
            m,Int(constraint.slave_entity),Int(constraint.master_entity),
            constraint.affine,constraint.atol,caller)
        for (slave_curve,master_curve) in pairs
            push!(implied,(slave_curve,master_curve))
        end
    end
    for constraint in model_periodic_constraints(m)
        constraint.dim==1 || continue
        slave=Int(constraint.slave_entity)
        master=Int(constraint.master_entity)
        slave_present=slave in curve_set
        master_present=master in curve_set
        (slave_present || master_present) || continue
        (slave,master) in implied && continue
        # A relation this Region reaches only through its master certifies on
        # the slave's own Region — same per-`GEdge` record ownership as the
        # surface case above.
        slave_present || continue
        slave_present==master_present || throw(ArgumentError(
            "$caller: periodic Curve[$slave]/Curve[$master] relation " *
            "has only one entity on Volume[$volume]"))
    end
    return _model_periodic_constraint_order(constraints,caller)
end

# Boundary facets of a generated surface part as `(n1,n2,n3)` local-node
# triangles — the PLC the volume tetrahedralizer sees. Quadrangle blocks fold
# back along the 1-3 diagonal, the split `_certify_recombined_boundary` and
# upstream's quad-to-triangle boundary transfer both use.
_volume_boundary_faces(mesh::Mesh)=
    ((mesh.tris[1,cell],mesh.tris[2,cell],mesh.tris[3,cell])
     for cell in axes(mesh.tris,2))
function _volume_boundary_faces(mesh::MixedMesh)
    faces=NTuple{3,Int32}[]
    for block in mesh.blocks
        block isa ElementBlock && msh_dimension(block.msh)==2 || continue
        width=size(block.nodes,1)
        if width==3
            @inbounds for cell in axes(block.nodes,2)
                push!(faces,(block.nodes[1,cell],block.nodes[2,cell],
                             block.nodes[3,cell]))
            end
        elseif width==4
            @inbounds for cell in axes(block.nodes,2)
                a=block.nodes[1,cell];b=block.nodes[2,cell]
                c=block.nodes[3,cell];d=block.nodes[4,cell]
                push!(faces,(a,b,c));push!(faces,(a,c,d))
            end
        end
    end
    return faces
end

# The fill certificate compares exact coordinates, so its domain must share
# the input's evaluation convention. When the authority retains a distinct
# bare geometry carrier — the merged per-entity coordinate view receipt parts
# are cut from — that carrier is the boundary realization the input claims to
# fill. Rebuild the domain from the carrier's own typed surface cells;
# anything the carrier cannot attest keeps the caller's domain.
function _model_carrier_domain_surface(m::GeoModel,volume::Int,fallback,caller::AbstractString)
    authority=m.meshing.mesh_authority
    authority===nothing && return fallback
    carrier=authority.carrier
    carrier isa MixedMesh && carrier.entity_data===nothing &&
        carrier!==authority.mesh || return fallback
    actual=authority.mesh
    actual isa MixedMesh && actual.entity_data!==nothing || return fallback
    length(authority.carrier_cells)==length(carrier.blocks) || return fallback
    data=actual.entity_data
    cell_owner=Dict{UInt64,Tuple{Int,Int32}}()
    for (block,owners,uids) in zip(actual.blocks,data.block_entities,
                                   data.external_element_tags)
        block isa ElementBlock || continue
        for column in axes(block.nodes,2)
            cell_owner[uids[column]]=(msh_dimension(Int(block.msh)),owners[column])
        end
    end
    boundary=Set{Tuple{Int,Int32}}(
        (2,Int32(abs(surface))) for surface in
        _model_volume_boundary_surfaces(m,volume,caller))
    remap=Dict{Int32,Int32}()
    local_rows=Int32[]
    function local_row(row)
        return get!(remap,row) do
            push!(local_rows,row);Int32(length(local_rows))
        end
    end
    faces=NTuple{3,Int32}[]
    for (block,cell_uids) in zip(carrier.blocks,authority.carrier_cells)
        block isa ElementBlock || continue
        msh_dimension(Int(block.msh))==2 || continue
        width=size(block.nodes,1)
        width in (3,4) || return fallback
        for column in axes(block.nodes,2)
            uid=cell_uids[column]
            uid===nothing && return fallback
            owner=get(cell_owner,uid,nothing)
            owner===nothing && return fallback
            owner in boundary || continue
            a=local_row(block.nodes[1,column])
            b=local_row(block.nodes[2,column])
            c=local_row(block.nodes[3,column])
            push!(faces,(a,b,c))
            if width==4
                # Same 1-3 fold `_volume_boundary_faces` uses — both triangles
                # stay coplanar so the diagonal is a region-internal edge.
                d=local_row(block.nodes[4,column])
                push!(faces,(a,c,d))
            end
        end
    end
    isempty(faces) && return fallback
    coords=Matrix{Float64}(undef,3,length(local_rows))
    for (index,row) in enumerate(local_rows)
        coords[:,index].=carrier.coords[:,row]
    end
    tris=Matrix{Int32}(undef,3,length(faces))
    for (cell,face) in enumerate(faces)
        tris[:,cell].=face
    end
    return Mesh(coords;tris=tris)
end

# Per-face meshing inside a volume PLC: planar (and ruled/tric) faces go
# through `mesh_model_surface`; OCC curved faces (typed Cylinder/Sphere/Cone/
# Torus records carrying pcurves) tessellate their (u,v) domain instead —
# `_model_occ_curved_surface_mesh` shares the planar path's boundary curve
# discretization, so adjacent faces still weld shared-edge nodes bitwise.
_model_occ_curved_surface(m::GeoModel,surface::Int) =
    (sg=get(m.surface_geometry,surface,nothing);
     sg!==nothing &&
     (hasproperty(sg,:natural_bounds) ||
      get(sg,:occ,nothing) in (:cylinder,:sphere,:cone,:torus) ||
      # Lofted (`addThruSections`) tensor faces carry edge pcurves, so they
      # tessellate their (u,v) domain exactly like the analytic kinds.
      (get(sg,:occ,nothing) in (:tensor_bspline,:tensor_bezier) &&
       hasproperty(sg,:pcurves))))

# Resolve a CAD target for both GEO and the session field builder.
# Interior nodes of a meshed curve are already attractors. Fill the rest
# of the sampling budget on its parameter interval, excluding endpoints.
function _model_field_curve_points(m,tag,caller,sampling,limit)
    lo,hi=_model_curve_param_bounds(m,tag,caller)
    params=get(m.curve_params,tag,nothing)
    count_nodes=params===nothing ? 0 : count(t->lo<t<hi,params)
    count_nodes<=limit && max(0,sampling-2)<=limit || throw(ArgumentError(
        "build_geo_size_field: curve sampling exceeds remaining max_distance_samples=$limit"))
    points=NTuple{3,Float64}[]
    sizehint!(points,max(count_nodes,sampling-2))
    if params!==nothing
        for u in params
            lo<u<hi || continue
            push!(points,_model_curve_part_point(m,tag,Float64(u),caller))
        end
    end
    n=sampling-count_nodes
    for i in 1:n-2
        u=lo+(hi-lo)*(i/(n-1))
        push!(points,_model_curve_part_point(m,tag,u,caller))
    end
    return points
end

function _model_field_entity_mesh(m::GeoModel,dim::Int,name::AbstractString,
                                caller::AbstractString)
    tag=tryparse(Int,String(name))
    if tag===nothing
        numeric=tryparse(Float64,String(name))
        (numeric===nothing || !isinteger(numeric) ||
         numeric<typemin(Int) || numeric>typemax(Int)) && return nothing
        tag=Int(numeric)
    end
    if dim==0
        haskey(m.points,tag) || return nothing
        return Mesh(reshape(collect(Float64.(m.points[tag])),3,1))
    elseif dim==1
        haskey(m.curves,tag) || return nothing
        return _DistanceCurve((sampling,limit)->
            _model_field_curve_points(m,tag,caller,sampling,limit))
    elseif dim==2
        haskey(m.surfaces,tag) || return nothing
        if _model_occ_curved_surface(m,tag)
            return _model_occ_curved_surface_mesh(m,tag,caller)
        end
        return _model_planar_surface_mesh(m,tag,caller;include_embeddings=false)
    end
    return nothing
end

function _model_volume_surface_mesh(m::GeoModel,surface::Int,
                                    caller::AbstractString;kwargs...)
    if _model_occ_curved_surface(m,surface)
        # `meshGFace` resolves `meshAttributes.algorithm`/`Mesh.Algorithm` on
        # parametric OCC faces through the same admission as planar faces, so
        # the selector may not be silently substituted for this kernel's own
        # construction. The kernel is the supported native producer for the
        # Delaunay-family policies 3/5/6 — initial-only suppresses its
        # interior (u,v) lattice seeds below, matching upstream's
        # boundary-vertices-only initial mesh. Algorithm 1 and off-plane
        # AUTO use the local-adaptation chart; 8/9/10/11 keep the loud
        # not-implemented rejection. `metric=true` additionally admits
        # upstream's BAMG selector: `_model_occ_metric_surface_mesh` runs the
        # certified parametric refinement on the face's own (u,v) chart and
        # returns a production record, of which the PLC consumes the mesh.
        algorithm=_normal_surface_mesh_algorithm(m,surface,caller;metric=true)
        producer=algorithm==1 ? _model_occ_meshadapt_surface_mesh : _model_occ_metric_surface_mesh
        algorithm in (1,7) && return producer(m,surface,
            caller;size_field=get(kwargs,:size_field,nothing),
            _mesh_input=get(kwargs,:_mesh_input,nothing),
            _mesh1d_options=get(kwargs,:_mesh1d_options,nothing),
            _boundary_regrade=get(kwargs,:_boundary_regrade,true)).mesh
        return _model_occ_curved_surface_mesh(m,surface,caller;
            initial_only=algorithm==3,sized_algorithm=algorithm,
            size_field=get(kwargs,:size_field,nothing),
            _mesh1d_options=get(kwargs,:_mesh1d_options,nothing))
    end
    return mesh_model_surface(m,surface;kwargs...)
end

function _model_explicit_volume_geometry(
    m::GeoModel,t::Int,caller::AbstractString;
    size_field::Union{Nothing,AbstractSizeField}=nothing,
    _mesh_input=nothing,_mesh1d_options=nothing,_boundary_regrade::Bool=true,
    _extrude_scope=nothing)
    boundaries=_model_volume_boundary_surfaces(m,t,caller)
    isempty(boundaries) && throw(ArgumentError(
        "$caller: Volume[$t] has no explicit boundary surfaces"))
    local_meshes=Dict{Int,Union{Mesh,MixedMesh}}()
    # The volume PLC carries the GENERATED boundary mesh — upstream
    # `meshGRegion` tetrahedralizes against each boundary GFace's
    # triangles, so point sizes, curve grading and embedded constraints
    # already resolved on the faces reach the volume verbatim. A periodic
    # master bounding a different Region fetches its produced product
    # through the same channel — the copy certifies its actual source,
    # never re-derives it.
    function fetch_surface!(surface)
        get!(local_meshes,surface) do
            produced=_mesh_input isa _ModelMeshAuthority ?
                _model_mesh_product(_mesh_input,2,surface;caller,producer_order=true,shared=true) : nothing
            # A lateral planned with a NoNewVerts Region is in the plan of this pass.
            produced===nothing && _extrude_scope!==nothing &&
                (produced=get(_extrude_scope.surfaces,surface,nothing))
            produced===nothing ?
                _model_volume_surface_mesh(m,surface,caller;size_field=size_field,
                    _mesh_input,_mesh1d_options,
                    _boundary_regrade=_boundary_regrade) : produced
        end
    end
    for signed_surface in boundaries
        fetch_surface!(abs(signed_surface))
    end
    for constraint in _model_volume_periodic_surface_constraints(m,t,caller)
        slave=Int(constraint.slave_entity)
        master=Int(constraint.master_entity)
        # The actual slave producer already applied this periodic copy and
        # retains its own born vertex identities.
        local_meshes[slave] isa MixedMesh &&
            local_meshes[slave].entity_data!==nothing && continue
        master_mesh=fetch_surface!(master)
        local_meshes[slave]=_model_periodic_surface_mesh(
            m,master_mesh,constraint,caller;
            neighbours=[local_meshes[abs(signed)] for signed in boundaries
                        if abs(signed)!=slave])
    end
    coordinates=NTuple{3,Float64}[]
    node_index=Dict{NTuple{3,Float64},Int32}()
    native_identity=all(mesh->mesh isa MixedMesh && mesh.entity_data!==nothing,
                        values(local_meshes))
    native_nodes=UInt64[]
    native_index=Dict{UInt64,Int32}()
    triangles=NTuple{3,Int32}[]
    tetgen_flip=Bool[]
    # the Surface of each triangle: TetGen receives the faces in tag order
    tetgen_surface=Int[]
    seen_faces=Set{NTuple{3,Int32}}()
    shell_faces=Vector{NTuple{3,Int32}}[]
    function global_node(coordinate)
        key=ntuple(axis->_model_projection_coordinate_key(coordinate[axis]),3)
        return get!(node_index,key) do
            length(coordinates)<typemax(Int32) || throw(ArgumentError(
                "$caller: explicit Volume[$t] boundary exceeds the Int32 node limit"))
            push!(coordinates,key)
            Int32(length(coordinates))
        end
    end
    for shell in m.volumes[t]
        faces=NTuple{3,Int32}[]
        for signed_surface in m.surface_loops[shell]
            surface=abs(signed_surface)
            local_mesh=local_meshes[surface]
            local_nodes=Vector{Int32}(undef,nnodes(local_mesh))
            for node in 1:nnodes(local_mesh)
                coordinate=(local_mesh.coords[1,node],local_mesh.coords[2,node],
                            local_mesh.coords[3,node])
                if native_identity
                    uid=local_mesh.entity_data.external_node_tags[node]
                    row=get(native_index,uid,Int32(0))
                    if row==0
                        length(coordinates)<typemax(Int32) || throw(ArgumentError(
                            "$caller: explicit Volume[$t] boundary exceeds the Int32 node limit"))
                        push!(coordinates,coordinate)
                        push!(native_nodes,uid)
                        row=Int32(length(coordinates));native_index[uid]=row
                    else
                        coordinates[row]==coordinate || throw(ArgumentError(
                            "$caller: actual boundary vertex $uid has conflicting coordinates"))
                    end
                    local_nodes[node]=row
                else
                    local_nodes[node]=global_node(coordinate)
                end
            end
            flipped=_model_orientation_flipped(m,surface)
            for local_face in _volume_boundary_faces(local_mesh)
                push!(tetgen_flip,flipped);push!(tetgen_surface,surface)
                face=(local_nodes[local_face[1]],
                      local_nodes[local_face[2]],
                      local_nodes[local_face[3]])
                key=_model_projection_face_key(face)
                key in seen_faces && throw(ArgumentError(
                    "$caller: explicit Volume[$t] surfaces overlap on " *
                    "triangle $key"))
                push!(seen_faces,key)
                push!(triangles,face)
                push!(faces,face)
            end
        end
        push!(shell_faces,faces)
    end
    isempty(triangles) && throw(ArgumentError(
        "$caller: explicit Volume[$t] boundary has no triangles"))
    length(triangles)<=typemax(Int32) || throw(ArgumentError(
        "$caller: explicit Volume[$t] boundary exceeds the Int32 triangle limit"))
    coordinate_matrix=Matrix{Float64}(undef,3,length(coordinates))
    for (node,coordinate) in pairs(coordinates)
        coordinate_matrix[:,node].=coordinate
    end
    triangle_matrix=Matrix{Int32}(undef,3,length(triangles))
    for (cell,face) in pairs(triangles)
        triangle_matrix[:,cell].=face
    end
    output=Mesh(coordinate_matrix;tris=triangle_matrix)
    diagnostic=validate(output)
    diagnostic.ok || throw(ArgumentError(
        "$caller: explicit Volume[$t] boundary mesh is invalid — " *
        join(diagnostic.messages,"; ")))
    shell_volumes=Float64[]
    comparison_scale=0.0
    for (index,faces) in pairs(shell_faces)
        shell=m.volumes[t][index]
        volume,scale=_model_oriented_shell_volume(
            coordinates,faces,shell,caller)
        push!(shell_volumes,volume)
        comparison_scale+=scale
    end
    isfinite(comparison_scale) || throw(ArgumentError(
        "$caller: Volume[$t] shell-volume scale is not finite"))
    cavity_volume=0.0;cavity_correction=0.0
    for volume in Iterators.drop(shell_volumes,1)
        cavity_volume,cavity_correction=_model_compensated_add(
            cavity_volume,cavity_correction,volume)
    end
    expected_volume=first(shell_volumes)-cavity_volume
    expected_volume>0 || throw(ArgumentError(
        "$caller: Volume[$t] exterior volume $(first(shell_volumes)) is not " *
        "larger than its total cavity volume " *
        "$cavity_volume"))
    return (surface=output,expected_volume=expected_volume,
            comparison_scale=comparison_scale,
            native_node_tags=native_identity ? native_nodes : nothing,
            native_order=native_identity ? sortperm(native_nodes) : nothing,
            tetgen_flip=tetgen_flip,tetgen_surface=tetgen_surface)
end

# A volume carrying a native curved-solid encoding normally meshes through the
# analytic tessellation even though its OCC topology is materialized. MeshAdapt
# consumes the actual adapted boundary products instead, including a Box's
# planar faces. Boolean results
# likewise keep their materialized boundary for queries but mesh through the
# operand snapshot (`m.booleans`/`m.boolean_operands`). Round polyline
# sweeps need their shared miter and cap curves even on the direct API.
_implicit_volume_surface(m::GeoModel,t::Int) =
    !m.meshing.conforming_solids &&
    (haskey(m.cylinders,t) || haskey(m.spheres,t) || haskey(m.cones,t) ||
     (haskey(m.booleans,t) && !get(m.booleans[t],:swept_tube,false)))

function _model_volume_faces_use_meshadapt(m::GeoModel,t::Int,caller)
    any(_model_volume_boundary_surfaces(m,t,caller;certify_shells=false)) do signed
        face=abs(signed)
        _normal_surface_mesh_algorithm(m,face,caller;metric=true)==1
    end
end

function _model_volume_uses_meshadapt(m::GeoModel,t::Int,caller)
    _model_volume_faces_use_meshadapt(m,t,caller)
end

# Primitive factories retain their established deterministic geometry encoding.
# This provenance is independent of ordinary explicitly assembled CAD PLCs.
function _model_factory_surface_encoding(m::GeoModel,t::Int)
    geometry=get(m.surface_geometry,t,nothing)
    return geometry!==nothing && hasproperty(geometry,:primitive) && geometry.primitive===:box
end

# A Volume whose boundary is tessellated analytically instead of being read
# from its Surfaces: a curved primitive or a Boolean snapshot outside
# conforming-solids mode. A Box is not one. Its six faces are ordinary plane
# Surfaces with their own meshes, and the Region is filled from them like any
# explicit Volume. It used to be filled by bisecting edges down to the size
# field, which gave about six times Gmsh's tetrahedra (29,120 against 4,979 on
# a unit Box at size 0.1) in a hundred times the time.
function _model_factory_volume_encoding(m::GeoModel,t::Int)
    _model_volume_uses_meshadapt(m,t,"factory volume encoding") && return false
    return _implicit_volume_surface(m,t)
end

function _volume_surface(m::GeoModel,t::Int,caller::AbstractString="mesh_model_volume")
    if (haskey(m.box_extents,t) || _implicit_volume_surface(m,t)) &&
            _model_volume_uses_meshadapt(m,t,caller)
        return _model_explicit_volume_geometry(m,t,caller).surface
    end
    if haskey(m.box_extents,t) || _implicit_volume_surface(m,t)
        # Primitive factory volumes tessellate their boundary analytically
        # (box_surface/cylinder_surface/...), bypassing the per-face
        # `_model_volume_surface_mesh` dispatch — but the materialized
        # Surface records still carry `Mesh.Algorithm`/`set_algorithm!`
        # requests that upstream `meshGFace` resolves on every GFace. The
        # deterministic analytic boundary is the native product for the
        # Delaunay-family admission set (3/5/6); selectors naming machinery
        # without a native producer keep the ordinary surface mesher's loud
        # rejection instead of silently substituting the canned mesh.
        for signed_surface in _model_volume_boundary_surfaces(m,t,caller;
                certify_shells=false)
            _normal_surface_mesh_algorithm(m,abs(signed_surface),caller)
        end
    end
    if haskey(m.box_extents,t)
        x0,y0,z0,dx,dy,dz=m.box_extents[t]
        return box_surface(x0,x0+dx,y0,y0+dy,z0,z0+dz)
    elseif haskey(m.cylinders,t)
        c=m.cylinders[t]
        return cylinder_surface(c.center,c.axis,c.radius,c.height)
    elseif haskey(m.spheres,t)
        s=m.spheres[t]
        return sphere_surface(s.center,s.radius)
    elseif haskey(m.cones,t)
        c=m.cones[t]
        return cone_surface(c.center,c.axis,c.r1,c.r2,c.height)
    elseif haskey(m.booleans,t)
        haskey(m.boolean_operands,t) || throw(ArgumentError(
            "$caller: Boolean Volume[$t] has no owned operand snapshot; " *
            "recreate the Boolean in a fresh GeoModel"))
        return _boolean_result_surface(m,t,caller)
    elseif !isempty(m.volumes[t])
        geometry=_model_explicit_volume_geometry(m,t,caller;
            _boundary_regrade=false)
        probe=_model_explicit_volume_fill(geometry.surface,t,caller)
        _model_certify_explicit_volume_semantics(
            probe,t,geometry.expected_volume,geometry.comparison_scale,caller)
        return geometry.surface
    end
    throw(ArgumentError("$caller: Volume[$t] has no native solid encoding"))
end

"""
    mesh_model_volume(model, tag) -> Mesh

Mesh a native primitive, Boolean, or explicitly modeled planar-surface volume,
recovering supported embedded points, curves, and planar sheets with optional holes,
including nested points and curves constrained to those sheets. The returned
tetrahedral mesh is validated before it is returned. For an explicit volume, stored
planar boundary-surface relations synchronize the slave facets from their masters and
certify their affine tetrahedron-boundary node maps. Unsupported solid encodings
raise an explicit error.

A tensor-valued `size_field` (`AbstractAnisoField`, or an anisotropic session
background field) drives the factory-volume edge-bisection fill through its
metric: every tetrahedron edge's `metric_edge_length` is bounded by
`_GMSH_TET_EDGE_OVER_RADIUS` metric units, the anisotropic form of the scalar
`edge ≤ 2·lc` criterion, while boundary-derived sizes cap every direction
through the Loewner minimum. Ordinary Delaunay insertion keeps the scalar
`size_at` contract — it does not yet consume metric tensors, so anisotropy on
explicit (non-factory) volumes still collapses to the smallest directional
size. Set `model.meshing.algorithm_3d = 7` for metric adaptation with
fixed boundary triangles and directional interior edge selection.
An installed `size_callback` keeps the scalar path.
"""
function mesh_model_volume(m::GeoModel, tag::Integer;
                           size_field::Union{Nothing,AbstractSizeField}=nothing,
                           _extrude_scope=nothing,
                           _extrude_working_model::Bool=false,_mesh_input=nothing,
                           _mesh1d_options::Union{Nothing,_ModelMesh1DOptions}=nothing,
                           _return_volume_production::Bool=false,
                           _mesh_node_high_water::UInt64=UInt64(0),
                           _mesh_element_high_water::UInt64=UInt64(0),
                           _periodic_surface_pairs=nothing,
                           _optimize_pyramids::Float64=0.0,
                           _geometry_points=nothing,
                           _boundary_regrade::Bool=true)
    # The task-local protected-cell registry is a session record of cells
    # recovered so far, shared by the segment/sheet recovery calls below and
    # consulted by every cavity refill (including refinement-time Steiner
    # splits). It must be empty at both ends of this driver: a stale registry
    # left by an earlier call in the same task would inject foreign keep
    # constraints into refinement and recovery, changing the emitted mesh.
    protected_faces,protected_edges=_protected_cells!()
    empty!(protected_faces); empty!(protected_edges)
    # The surface product of this pass, for size fields that read the
    # boundary mesh of the volume being meshed (Extend's SurfacesList). It is
    # the record of this pass only: the caller's own (none at the top) comes
    # back when the pass ends, so the session does not keep a surface mesh.
    outer_input=get(task_local_storage(),:tessella_volume_mesh_input,nothing)
    task_local_storage(:tessella_volume_mesh_input,_mesh_input)
    births=_return_volume_production ?
        _ModelNativeVolumeBirths(_mesh_node_high_water,_mesh_element_high_water) : nothing
    # One Region asks for the face table and the topology certificate of each
    # of its few successive complexes many times; keep them while it is meshed.
    tables_began=_tet_tables_begin!()
    try
        mesh=_mesh_model_volume(m,tag;size_field=size_field,
                                  _extrude_scope=_extrude_scope,
                                  _extrude_working_model=_extrude_working_model,_mesh_input,
                                  _native_initial_births=births,_geometry_points,
                                  _periodic_surface_pairs,_optimize_pyramids,
                                  _boundary_regrade=_boundary_regrade,
                                  _mesh1d_options=_model_algorithm_size_options(
                                      m,_mesh1d_options,"mesh_model_volume"))
        return _return_volume_production ?
            (mesh isa Union{_ModelTransfiniteVolumeProduction,_ModelNativeHybridVolumeProduction} ? mesh :
             _model_volume_geometry_production(mesh,births,"mesh_model_volume")) : mesh
    finally
        _tet_tables_end!(tables_began)
        empty!(protected_faces); empty!(protected_edges)
        if outer_input===nothing
            delete!(task_local_storage(),:tessella_volume_mesh_input)
        else
            task_local_storage(:tessella_volume_mesh_input,outer_input)
        end
    end
end

# Ensure an embedded curve carries the stored `curve_params` discretization.
# Upstream's `Mesh 3` runs the 1-D pass over embedded edges first; a direct
# `mesh_model_volume` call grades lazily with the same model-API defaults the
# surface path uses, resolving periodic masters through the bounded retry.
function _volume_embedded_curve_params!(m::GeoModel,curve::Int,
                                        caller::AbstractString)
    params=get(m.curve_params,curve,nothing)
    params===nothing || return params
    options=_model_default_mesh1d_options(m,caller)
    pending=Set{Int}((curve,))
    dependency=get(m.periodic,(1,curve),nothing)
    while dependency!==nothing
        master=abs(dependency.master_entity)
        push!(pending,master)
        dependency=get(m.periodic,(1,master),nothing)
    end
    for _ in 1:options.max_retries
        isempty(pending) && break
        for candidate in sort!(collect(pending))
            result=_model_mesh_curve!(m,candidate,options,caller)
            result===:pending && continue
            result===:keep || (m.curve_params[candidate]=result)
            delete!(pending,candidate)
        end
    end
    params=get(m.curve_params,curve,nothing)
    params===nothing && throw(ArgumentError(
        "$caller: embedded Curve[$curve] could not be meshed"))
    return params
end

# Ordered coordinates of an embedded curve's recovered chain: the endpoints
# weld to the model vertices and interior nodes evaluate through
# `_periodic_curve_point` — the same evaluator the surface PSLG and the
# `owned` vertex map use — so seeded interior nodes and later classification
# name the identical coordinates bitwise. `Line` curves stay endpoint-only:
# seeding interior nodes would change the established line-embedding output.
function _volume_embedded_curve_chain(m::GeoModel,curve::Int,
                                      caller::AbstractString)
    a,b=m.curves[curve]
    p,q=m.points[a],m.points[b]
    _curve_type(m,curve)===:line && return NTuple{3,Float64}[p,q]
    params=_volume_embedded_curve_params!(m,curve,caller)
    us=Float64.(params)
    if a==b && length(us)>1
        # A closed stored discretization may keep the duplicated hi endpoint
        # (transfinite/periodic copies span the bounds inclusive); the loop
        # closes through the shared vertex instead of a separate `t1` node.
        _,hi=_model_curve_param_bounds(m,curve,caller)
        us[end]>=hi && (us=us[1:end-1])
    end
    length(us)>=2 || throw(ErrorException(
        "$caller: embedded Curve[$curve] has no usable discretization"))
    chain=[_periodic_curve_point(m,curve,u,caller) for u in us]
    chain[1]=p
    # Open curves weld the far endpoint; closed loops append the shared
    # vertex so the final link returns to the start.
    a==b ? push!(chain,p) : (chain[end]=q)
    return chain
end

# A fallback which tetrahedralizes only the outer PLC can return a perfectly
# valid boundary with no rows for the embedded products. In particular a new
# Steiner vertex can occupy a row reserved for a sheet vertex. Restore the
# constructor's original row prefix before the first constraint lookup. Use
# exact coordinates only, since two nearby input vertices can have distinct
# UIDs, and retain any additional Steiner vertices after that prefix.
function _model_restore_embedded_rows(mesh::Mesh,boundary::Mesh,source::Mesh,caller)
    nnodes(source)>nnodes(boundary) || return mesh
    _model_mesh_rows_prefix(mesh,source) && return mesh

    point(m,i)=ntuple(d->m.coords[d,i]+0.0,3) # normalize signed zero
    rows=Dict(point(mesh,i)=>Int32(i) for i in 1:nnodes(mesh))
    length(rows)==nnodes(mesh) || throw(ArgumentError(
        "$caller: ambiguous duplicate vertices in the recovered volume"))
    missing=NTuple{3,Float64}[]
    for i in 1:nnodes(source)
        p=point(source,i)
        haskey(rows,p) && continue
        i>nnodes(boundary) || throw(ArgumentError(
            "$caller: boundary recovery omitted surface vertex $i"))
        push!(missing,p)
    end
    before=nnodes(mesh)
    mesh=_finish_interior(mesh,missing)
    for i in before+1:nnodes(mesh)
        rows[point(mesh,i)]=Int32(i)
    end

    # A point insertion can reuse an existing vertex. Check exact identity
    # and the one-to-one binding before assigning a published row number.
    order=Int32[]
    used=falses(nnodes(mesh))
    for i in 1:nnodes(source)
        old=get(rows,point(source,i),Int32(0))
        old>0 && !used[old] || throw(ArgumentError(
            "$caller: cannot restore embedded vertex $i after boundary recovery"))
        push!(order,old)
        used[old]=true
    end
    append!(order,findall(!,used))
    all(i->order[i]==i,eachindex(order)) && return mesh
    remap=invperm(order)
    return Mesh(mesh.coords[:,order];segs=remap[mesh.segs],tris=remap[mesh.tris],
                tets=remap[mesh.tets],seg_tag=mesh.seg_tag,tri_tag=mesh.tri_tag,
                tet_tag=mesh.tet_tag)
end

# The bounded native arena recovers the boundary PLC only; an interior
# embedded facet is realized here through mesh-level passes driven by the
# actual constraint rows, since the downstream certification checks those
# exact incidences rather than a tolerance-derived covering. Each missing
# face edge is joined through the bounded sheet-plane tube refill — pure
# flips, so no on-edge vertex can ever make the exact incidence unrealizable
# afterwards — then `_graft_sheet_face3` retriangulates the covered patch
# onto the actual cell's exact vertex triple, with `recover_triangle3` held
# as the last-resort covering for a facet the patch cavity cannot carry.
# One graft can disturb a neighbour's patch, so pass until every facet is
# an interior face or a pass changes nothing.
# The sorted corners of tetrahedron `cell`'s face opposite its slot `skip`.
@inline function _tet_face_key(tets,cell,skip::Int)
    @inbounds skip==1 && return _sorted_face3(tets[2,cell],tets[3,cell],tets[4,cell])
    @inbounds skip==2 && return _sorted_face3(tets[1,cell],tets[3,cell],tets[4,cell])
    @inbounds skip==3 && return _sorted_face3(tets[1,cell],tets[2,cell],tets[4,cell])
    return @inbounds _sorted_face3(tets[1,cell],tets[2,cell],tets[3,cell])
end

# How many tetrahedra have each of `faces` as a face (2 for a realized
# interior face); only those faces are kept, not every face of the mesh.
function _tet_face_incidence(tets,faces)
    counts=Dict{NTuple{3,Int32},Int}(face=>0 for face in faces)
    for cell in axes(tets,2),skip in 1:4
        key=_tet_face_key(tets,cell,skip)
        count=get(counts,key,-1)
        count<0 || (counts[key]=count+1)
    end
    return counts
end

function _model_native_embedded_face_graft(mesh,native_constraints,
                                           initial_geometry)
    isempty(native_constraints.embedded_faces) && return mesh
    # The task-local protected registry is emptied by the driver before this
    # pass runs; faces and edges recovered here are registered as they become
    # real so a later cavity fill inside the same pass cannot silently erase
    # them — unprotected multi-facet sheets (holed, subdivided, several
    # sheets) otherwise trade pockets across iterations and exhaust the pass
    # bound. `recover_triangle3` does the same for its coverage loop.
    protected_faces,protected_edges=_protected_cells!()
    keys_of=[_sorted_face3(face...) for (_,_,face) in native_constraints.embedded_faces]
    for _pass in 1:6
        counts=_tet_face_incidence(mesh.tets,keys_of)
        changed=false; complete=true
        edges=nothing
        for (index,(_,label,face)) in enumerate(native_constraints.embedded_faces)
            key=keys_of[index]
            if counts[key]==2
                push!(protected_faces,key)
                continue
            end
            complete=false
            edges===nothing && (edges=_tet_edge_set(mesh))
            for (u,v,x) in ((face[1],face[2],face[3]),
                            (face[2],face[3],face[1]),
                            (face[3],face[1],face[2]))
                minmax(u,v) in edges && continue
                out=_recover_sheet_edge3(mesh,
                    Int32(u),Int32(v),Int32(x))
                out===nothing && continue
                mesh=out; changed=true; edges=_tet_edge_set(mesh)
                push!(protected_edges,minmax(Int32(u),Int32(v)))
            end
            grafted=_graft_sheet_face3(mesh,
                Int32(face[1]),Int32(face[2]),Int32(face[3]))
            if grafted===nothing
                a=_model_mesh_coordinate(initial_geometry.surface,face[1])
                b=_model_mesh_coordinate(initial_geometry.surface,face[2])
                c=_model_mesh_coordinate(initial_geometry.surface,face[3])
                if !mesh_covers_triangle3(mesh,a,b,c)
                    mesh=recover_triangle3(mesh,a,b,c); changed=true
                    edges=_tet_edge_set(mesh)
                    grafted=_graft_sheet_face3(mesh,
                        Int32(face[1]),Int32(face[2]),Int32(face[3]))
                end
            end
            grafted===nothing || (mesh=grafted; changed=true)
            # The pass-opening count is stale after any splice — recount this
            # face and protect whatever interior realization now exists.
            incidence=0
            tets=mesh.tets
            for cell in axes(tets,2),skip in 1:4
                _tet_face_key(tets,cell,skip)==key && (incidence+=1)
            end
            incidence==2 && push!(protected_faces,key)
        end
        (complete || !changed) && break
    end
    return mesh
end

function _mesh_model_volume(m::GeoModel, tag::Integer;
                            size_field::Union{Nothing,AbstractSizeField}=nothing,
                            _extrude_scope=nothing,
                            _extrude_working_model::Bool=false,
                            _mesh_input=nothing,_mesh1d_options=nothing,
                            _periodic_surface_pairs=nothing,
                            _optimize_pyramids::Float64=0.0,
                            _boundary_regrade::Bool=true,
                            _native_initial_births=nothing,_geometry_points=nothing)
    caller="mesh_model_volume"
    options=_model_algorithm_size_options(m,_mesh1d_options,caller)
    t=_tag(tag,caller,3)
    haskey(m.volumes,t) || throw(ArgumentError("$caller: unknown Volume[$t]"))
    _mesh_input===nothing && _model_require_point_mesh_geometry(m,caller)
    # `GenerateMesh` runs `meshGRegionExtruded` for every `Layers`-marked
    # volume ahead of `meshGRegion` — the sweep wins over even an attached
    # transfinite attribute (`meshGRegion::operator()` returns early on
    # `ExtrudeMesh` before `MeshTransfiniteVolume`).
    swept=_extrude_volume_mesh(m,t,caller;scope=_extrude_scope,size_field=size_field,
                               _working_model=_extrude_working_model,_mesh_input)
    swept===nothing || return swept
    if haskey(m.meshing.transfinite_volumes,t)
        fill=((Base.inferencebarrier(_transfinite_volume_mesh))(
            m,t,caller;_mesh_input,
            _return_bindings=_mesh_input!==nothing))::Union{
                Mesh,MixedMesh,
                Tuple{Union{Mesh,MixedMesh},
                    Tuple{Vector{UInt64},BitVector,
                        Union{
                            _ModelTransfiniteVolumeLayout{_ModelTransfiniteCubeIndex},
                            _ModelTransfiniteVolumeLayout{_ModelTransfinitePrismIndex},
                            _ModelTransfiniteVolumeLayout{_ModelTransfiniteCompactIndex}},
                        Vararg{Any}}}}
        mesh,bindings=_mesh_input===nothing ? (fill,nothing) : fill
        kernel=mesh
        mesh=_consume_volume_attributes(m,t,mesh,caller)
        # The six-face kernel validated its own output with these options
        # (and the strip below only drops blocks); a mesh nothing smoothed or
        # reversed afterwards needs no second validation.
        validated=mesh===kernel && bindings!==nothing && length(bindings)>=4 &&
            bindings[4]!==nothing
        # model_to_mixed expects an untagged pure volume complex — boundary
        # faces are re-derived from volume-cell faces downstream (or emitted
        # by the boundary-surface parts) and ownership comes from the model,
        # like `tetrahedralize` output. A recombined part keeps only its
        # dim-3 blocks (tetrahedra/hexahedra/prisms) for the same reason.
        mesh=mesh===kernel && mesh isa MixedMesh ? _volume_part_strip_owned(mesh) :
            _volume_part_strip(mesh)
        reversed=get(m.meshing.reverse,(3,t),false)
        if !validated
            diagnostic=mesh isa Mesh ?
                validate(mesh;require_positive_tets=!reversed) : validate(mesh)
            diagnostic.ok || throw(ErrorException(
                "$caller: transfinite Volume[$t] produced an invalid mesh — " *
                join(diagnostic.messages,"; ")))
        end
        _volume_cell_count(mesh)>0 || throw(ErrorException(
            "$caller: Volume[$t] produced no volume cells"))
        return _native_initial_births!==nothing && bindings!==nothing ?
            _model_transfinite_volume_production(m,t,mesh,bindings,_mesh_input,_geometry_points,
                _native_initial_births.node_high_water,
                _native_initial_births.element_high_water,caller) : mesh
    end
    if m.meshing.algorithm_3d==10 && !isempty(m.volumes[t])
        mesh=_model_hxt_volume(m,t,caller;size_field,_mesh_input,options,
            births=_native_initial_births)
        # Gmsh checks nothing here; the kernel's cells are face-connected by
        # construction, so the certificate is the cheap one: structure,
        # finite positive volumes, no duplicate cells (no face-topology pass).
        diag=validate(mesh;require_tet_topology=false)
        diag.ok || throw(ErrorException("$caller: invalid HXT mesh — "*join(diag.messages,"; ")))
        if _native_initial_births!==nothing
            _native_initial_births.topology_certified=true
            _native_initial_births.boundary_certified=true
        end
        return mesh
    end
    m.meshing.algorithm_3d in (1,3,4,7,9) || throw(ArgumentError(
        "$caller: Mesh.Algorithm3D=$(m.meshing.algorithm_3d) is not " *
        "implemented for ordinary native Volume[$t]; supported: " *
        "1 (Delaunay), 3 (initial only), 4 (frontal), 7 (metric adaptation), " *
        "9 (RTREE hex-combining fill), 10 (HXT)"))
    if !isempty(m.volumes[t]) && !_model_factory_volume_encoding(m,t)
        hybrid=_model_native_hybrid_volume_input(m,t,_mesh_input,caller)
        if hybrid!==nothing
            production=_model_native_hybrid_volume_production(m,t,hybrid,options,
                _native_initial_births,caller;size_field,periodic_surface_pairs=_periodic_surface_pairs,
                optimize_pyramids=_optimize_pyramids)
            return _native_initial_births===nothing ? production.mesh : production
        end
    end
    explicit_geometry=(isempty(m.volumes[t]) ||
        (_implicit_volume_surface(m,t) &&
         !_model_volume_uses_meshadapt(m,t,caller))) ? nothing :
        _model_explicit_volume_geometry(m,t,caller;size_field=size_field,
                                       _mesh_input,_mesh1d_options=options,
                                       _boundary_regrade=_boundary_regrade)
    periodic_surfaces=explicit_geometry===nothing ? ModelPeriodicConstraint[] :
        _model_volume_periodic_surface_constraints(m,t,caller)
    surface=explicit_geometry===nothing ? _volume_surface(m,t) :
                                         explicit_geometry.surface
    extra=NTuple{3,Float64}[]
    line_tags=Int[]
    sheets=Tuple{Int,NTuple{3,Float64},NTuple{3,Float64},
                       NTuple{3,Float64}}[]
    point_tags,_,surface_tags,surface_embedded_points,surface_embedded_curves,
    boundary_surfaces=
        _model_volume_embedding_inventory(m,t,caller)
    boundary_surface_set=Set(abs.(boundary_surfaces))
    for (edim,etag) in get(m.embeds,(3,t),NTuple{2,Int}[])
        if edim==0
            haskey(m.points,etag) || throw(ArgumentError("$caller: unknown embedded Point[$etag]"))
            push!(extra, m.points[etag])
        elseif edim==1
            haskey(m.curves,etag) || throw(ArgumentError("$caller: unknown embedded Curve[$etag]"))
            a,b=m.curves[etag]
            push!(line_tags,etag)
            push!(extra, m.points[a]); push!(extra, m.points[b])
            if _curve_type(m,etag)!==:line
                # Upstream's `restoreEmbeddedEdges` inserts the curve's whole
                # 1-D mesh — every graded chain node is a real vertex upfront,
                # like the embedded-face vertices below. A closed curve's
                # last stored parameter is interior, not the far endpoint;
                # only a stored `t1` (the duplicated closed endpoint, kept by
                # transfinite/periodic copies) is skipped.
                params=_volume_embedded_curve_params!(m,etag,caller)
                _,hi=_model_curve_param_bounds(m,etag,caller)
                closed=a==b
                for i in 2:length(params)
                    (closed ? params[i]>=hi : i==length(params)) && continue
                    push!(extra,_periodic_curve_point(
                        m,etag,params[i],caller))
                end
            end
        elseif edim==2
            for point in surface_embedded_points[etag]
                push!(extra,m.points[point])
            end
            for curve in surface_embedded_curves[etag]
                push!(line_tags,curve)
                a,b=m.curves[curve]
                push!(extra,m.points[a]);push!(extra,m.points[b])
            end
            # Upstream recovers embedded faces through their generated mesh
            # (`allEmbeddedFaces`) — every sheet triangle is a face triangle,
            # so the volume keeps the embedded surface's full triangulation.
            # The sheet's vertices are forced into the volume mesh through
            # `extra` so face recovery never has to invent them (upstream's
            # embedded-face vertices are real mesh vertices upfront).
            sheet_mesh=mesh_model_surface(m,etag;size_field=size_field,
                                         _mesh_input,_mesh1d_options=options,
                                         _boundary_regrade=false)
            for node in 1:nnodes(sheet_mesh)
                push!(extra,(sheet_mesh.coords[1,node],
                             sheet_mesh.coords[2,node],
                             sheet_mesh.coords[3,node]))
            end
            # A recombined sheet carries quadrangles — face recovery needs
            # the folded triangles, the same 1-3 split the PLC boundary
            # sees.
            for face in _volume_boundary_faces(sheet_mesh)
                points=ntuple(slot->_model_mesh_coordinate(
                    sheet_mesh,face[slot]),3)
                push!(sheets,(etag,points...))
            end
        else
            throw(ArgumentError("$caller: unsupported embedding dimension $edim"))
        end
    end
    # A factory carrying actual Surface products must consume the same PLC
    # as an ordinary explicit Volume. Its analytic fill/refinement would split
    # the retained lower cells without replacing their published connectivity.
    factory_encoding=_model_factory_volume_encoding(m,t)
    # Preserve the established unembedded factory carrier. Its actual embedded
    # products require the constrained native PLC route.
    factory_constraints=!isempty(get(m.embeds,(3,t),NTuple{2,Int}[])) ||
        any(surface->!isempty(surface_embedded_points[surface]) ||
                     !isempty(surface_embedded_curves[surface]),surface_tags)
    native_input=explicit_geometry!==nothing && _mesh_input isa _ModelMeshAuthority &&
        explicit_geometry.native_node_tags!==nothing && (!factory_encoding || factory_constraints)
    legacy_factory=factory_encoding && !native_input
    initial_geometry=explicit_geometry
    if explicit_geometry!==nothing && !legacy_factory
        initial_geometry=_model_native_initial_embedded_input(m,t,explicit_geometry,
                                                              _mesh_input,caller)
        if _native_initial_births!==nothing && initial_geometry.native_node_tags!==nothing
            _native_initial_births.source=initial_geometry.surface
            _native_initial_births.node_tags=copy(initial_geometry.native_node_tags)
            _native_initial_births.node_high_water=max(_native_initial_births.node_high_water,
                maximum(_native_initial_births.node_tags;init=UInt64(0)))
        end
    end
    native_constraints=native_input ? _model_native_volume_input_constraints(
        m,t,initial_geometry,_mesh_input,caller) : nothing
    native_point_bindings=native_input ? _model_native_volume_point_bindings(
        _mesh_input,initial_geometry,point_tags,caller) : nothing
    # Actual embedded Point/Curve/Surface products are already in the native
    # input. CAD-derived extra seeds would create a second unrelated geometry.
    native_input && empty!(extra)
    fill_validated=Ref(false)
    mesh=if explicit_geometry===nothing
        isempty(extra) ? tetrahedralize(surface) :
                         tetrahedralize(surface;interior_points=extra)
    else
        if legacy_factory
            _model_explicit_volume_fill(surface,t,caller;
                interior_points=isempty(extra) ? nothing : extra)
        else
            group_fill=if native_input
                _model_native_group_fill(m,t,caller;_mesh_input,options,
                    births=_native_initial_births,initial_geometry)
            elseif _mesh_input===nothing && !isempty(sheets) && isempty(line_tags) &&
                    _model_volume_embeds_only_faces(m,t)
                _model_direct_sheet_fill(surface,extra,sheets)
            end
            _model_native_initial_volume_fill(surface,t,caller;
                interior_points=isempty(extra) ? nothing : extra,group_fill,
                node_order=initial_geometry.native_order,initial_surface=initial_geometry.surface,
                tetgen_flip=hasproperty(initial_geometry,:tetgen_flip) ? initial_geometry.tetgen_flip : nothing,
                tetgen_surface=hasproperty(initial_geometry,:tetgen_surface) ? initial_geometry.tetgen_surface : nothing,
                options,births=_native_initial_births,
                protected_facets=native_constraints===nothing ? nothing :
                    [constraint[3] for constraint in native_constraints.embedded_faces],
                validated=fill_validated)
        end
    end
    if legacy_factory && m.meshing.algorithm_3d in (1,9)
        metric_field=_volume_metric_edge_field(m,t,surface,size_field,options,caller)
        if metric_field!==nothing
            mesh=refine_to_size(mesh,metric_field;entity=(3,t),best_effort=true)
        else
            effective_field=_volume_size_field(m,t,surface,size_field,caller)
            if effective_field!==nothing
                edge_field=FunctionSize(function(x,y,z)
                    _GMSH_TET_EDGE_OVER_RADIUS*size_at(effective_field,x,y,z)
                end)
                mesh=refine_to_size(mesh,edge_field;entity=(3,t),best_effort=true)
            end
        end
    end
    if native_input
        mesh=_model_restore_embedded_rows(mesh,surface,initial_geometry.surface,caller)
    end
    sort!(unique!(line_tags))
    # The native fill was validated in full (`_certify_surface_fill`) before it
    # was returned; see `topology_certified` below.
    filled=explicit_geometry!==nothing && !legacy_factory ? mesh : nothing
    protected_faces,protected_edges=_protected_cells!()
    empty!(protected_faces); empty!(protected_edges)
    if native_constraints!==nothing
        mesh=_model_native_embedded_face_graft(mesh,native_constraints,
                                               initial_geometry)
        # These are actual row/UID incidences, not a tolerance-derived chain or
        # an arbitrary triangulation covering the same geometric sheet. The
        # grafted sheet faces join the protected set before edge recovery so a
        # later cavity fill cannot silently drop them.
        for (_,_,face) in native_constraints.embedded_faces
            push!(protected_faces,_sorted_face3(face...))
        end
        # A curve cell whose two rows are joined by a tetrahedron edge is
        # covered by that edge. The edge table is built once per mesh; only a
        # cell without its own edge takes the geometric chain search, and
        # only a recovery replaces the mesh the table describes.
        source=initial_geometry.surface
        tabled=nothing;table=nothing;bound=false
        for (curve,_,edge) in native_constraints.edges
            if tabled!==mesh
                tabled=mesh
                bound=_model_mesh_rows_prefix(mesh,source)
                table=bound ? _tet_edge_set(mesh) : nothing
            end
            first_row=Int32(edge[1]);second_row=Int32(edge[2])
            covered=bound && (first_row<second_row ? (first_row,second_row) :
                                                      (second_row,first_row)) in table
            if !covered
                p=_model_mesh_coordinate(source,edge[1])
                q=_model_mesh_coordinate(source,edge[2])
                mesh_covers_segment3(mesh,p,q) ||
                    (mesh=recover_segment3(mesh,p,q))
            end
            # Register the recovered chain so a later cavity fill cannot drop
            # it, mirroring the generic embedded-curve ordering below.
            push!(protected_edges,minmax(edge...))
        end
        # Constrained recovery may subdivide declared boundary cells with
        # Steiner vertices. Derive the write-back constraints for the literal
        # audit without consuming allocator labels — refinement can split the
        # boundary again, and the final audit below mints the real receipt
        # from the *declared* constraints.
        writeback_constraints,_=_model_native_volume_boundary_writeback!(m,t,mesh,
            native_constraints,initial_geometry,_mesh_input,
            _native_initial_births,caller;persist=false)
        _model_certify_native_volume_constraints(mesh,writeback_constraints,t,caller)
    else
        # Sheets recover first: a curve nested in an embedded surface already
        # owns its chain links as sheet edges (bitwise-identical evaluator
        # nodes), so face recovery realizes them without inventing chord-
        # subdivision Steiner nodes that could land on sheet edges and split
        # them into degenerate stubs.
        for (sheet,a,b,c) in sheets
            covfaces,target,covered=_mesh_covering_faces3(mesh,a,b,c)
            if !(target>0 && abs(covered-target)<=1e-6*target)
                mesh=recover_triangle3(mesh,a,b,c)
                mesh_covers_triangle3(mesh,a,b,c) || throw(ErrorException(
                    "$caller: embedded Surface[$sheet] is not a union of tetrahedron faces"))
                covfaces,_,_=_mesh_covering_faces3(mesh,a,b,c)
            end
            for f in covfaces
                push!(protected_faces,_sorted_face3(f...))
            end
        end
        for curve in line_tags
            # Each stored chain link recovers as a straight segment; a `Line`
            # degrades to its single chord like before. A sheet-nested curve's
            # links are already covered, so this is a coverage audit there.
            chain=_volume_embedded_curve_chain(m,curve,caller)
            for i in 1:(length(chain)-1)
                p=chain[i];q=chain[i+1]
                # A link already realized as a tet-edge chain (sheet-nested
                # curves arrive that way) needs no recovery — `recover_segment3`
                # would still insert endpoint Steiner vertices and perturb the
                # protected sheet faces around them.
                mesh_covers_segment3(mesh,p,q) ||
                    (mesh=recover_segment3(mesh,p,q))
                # Register the recovered chain so a later cavity fill cannot drop
                # it: the fill carries protected edges/faces as keep constraints.
                for (u,v) in _tet_edge_set(mesh)
                    (_on_segment3(_pt3(mesh,u),p,q;atol=1e-9) &&
                     _on_segment3(_pt3(mesh,v),p,q;atol=1e-9)) || continue
                    push!(protected_edges,u<v ? (u,v) : (v,u))
                end
                if !mesh_covers_segment3(mesh,p,q)
                    throw(ErrorException(
                        "$caller: embedded Curve[$curve] is not a chain of tetrahedron edges"))
                end
            end
        end
    end
    # The graft/recovery passes above splice a new tetrahedron complex in
    # place of the initial fill; re-bind the birth receipt so refinement and
    # the volume production below still observe a complete row/cell binding.
    _model_native_volume_rebind!(_native_initial_births,mesh)
    # Delaunay and initial fills retain the topology certificate across
    # certified cavity insertions and edge swaps. Frontal generation and
    # metric adaptation get a fresh topology check after optimization.
    topology_certified=mesh===filled && m.meshing.algorithm_3d in (1,3,9)
    # Boundary/embedded recovery precedes insertion in meshGRegion. The
    # frontal path advances from the recovered faces, while the Delaunay
    # path selects cells by normalized circumradius. Algorithm 3 retains
    # the recovered initial complex.
    if m.meshing.algorithm_3d==7
        # The metric remesher freezes the entire input prefix. The final
        # interior rows and cells therefore bind in one production step.
        mode=_resolved_extend_from_boundary(m,3,t)
        metric=_volume_metric_insertion_field(m,size_field,options,caller)
        field=metric===nothing ?
            FunctionSize(_ModelAlgorithmBackgroundSize(m,3,t,options,size_field,caller)) : metric
        mesh,_=_refine_metric3(mesh,field;entity=(3,t),extend_boundary=mode>0 || mode==-3,
            protected_faces,protected_edges)
        _model_native_volume_rebind!(_native_initial_births,mesh)
    elseif m.meshing.algorithm_3d==4 || (m.meshing.algorithm_3d in (1,9) && !legacy_factory)
        mode=_resolved_extend_from_boundary(m,3,t)
        receipt=_native_initial_births!==nothing &&
            _native_initial_births.cell_source===mesh ? _native_initial_births : nothing
        background=_ModelAlgorithmBackgroundSize(m,3,t,options,size_field,caller)
        settings=(;
            extend_boundary=mode>0 || mode==-3,minimize_boundary=mode==2,
            embedded_sizes=_model_volume_embedded_sizes(
                m,t,mesh,line_tags,options,caller),
            protected_faces=protected_faces,protected_edges=protected_edges,
            element_numbers=receipt===nothing ? nothing : receipt.element_tags,
            element_high_water=receipt===nothing ? nothing : receipt.element_high_water,
            node_numbers=receipt===nothing ? nothing : receipt.node_tags,
            node_high_water=receipt===nothing ? nothing : receipt.node_high_water,
            return_numbers=receipt!==nothing,
            # The complete structural audit runs once, on the finished Region
            # below; here it would only repeat on an intermediate mesh. Nor is
            # the fill validated again when no recovery pass replaced it.
            audit=false,validated=mesh===filled && fill_validated[],
            model_face_sizes=receipt===nothing ? nothing :
                _model_volume_model_face_sizes(m,t,mesh,receipt.node_tags,_mesh_input,
                    mode==2,caller))
        refined=m.meshing.algorithm_3d==4 ?
            _refine_frontal3(mesh,background;settings...) :
            _refine_gmsh_delaunay3(mesh,background;settings...,native_storage_order=receipt!==nothing,
                smoothing=max(0,m.meshing.native_smoothing),
                max_iter_delaunay3d=m.meshing.native_max_iter_delaunay3d)
        if receipt===nothing
            mesh=refined
        else
            mesh=refined.mesh
            receipt.cell_source=mesh
            receipt.element_tags=refined.element_numbers
            receipt.element_high_water=refined.element_high_water
            receipt.node_tags=refined.node_numbers
            receipt.node_high_water=refined.node_high_water
        end
    end
    iterations=get(m.meshing.smoothing,(3,t),0)
    iterations>0 &&
        (mesh=_laplacian_smooth_volume(mesh,iterations,caller,t))
    # Factory fills have no native node birth binding. Preserve their CAD
    # point constraints explicitly before the volume optimizer moves vertices.
    protected_nodes=Int[]
    native_point_nodes=native_point_bindings===nothing ? nothing :
        _model_native_volume_point_nodes(mesh,native_point_bindings,_native_initial_births,caller)
    for point in point_tags
        push!(protected_nodes,native_point_bindings===nothing ?
            _model_projection_embedded_point_node(m,mesh,point,1e-12,caller) :
            native_point_nodes[point])
    end
    mesh=_model_native_optimize_volume(mesh,options,_native_initial_births,
        _mesh_input,protected_faces,protected_edges,caller;protected_nodes)
    native_point_bindings===nothing || (native_point_nodes=
        _model_native_volume_point_nodes(mesh,native_point_bindings,_native_initial_births,caller))
    for curve in line_tags
        chain=_volume_embedded_curve_chain(m,curve,caller)
        for i in 1:(length(chain)-1)
            mesh_covers_segment3(mesh,chain[i],chain[i+1]) ||
                throw(ErrorException(
                    "$caller: embedded Curve[$curve] is absent from the " *
                    "final tetrahedron edge complex"))
        end
    end
    for (sheet,a,b,c) in sheets
        mesh_covers_triangle3(mesh,a,b,c) || throw(ErrorException(
            "$caller: embedded Surface[$sheet] is absent from the final " *
            "tetrahedron face complex"))
    end
    if native_constraints!==nothing
        # The final boundary commits its subdivision write-back: fresh labels
        # through the births high-water, node ownership/parameters, and the
        # receipt `_higher_volume_phase!` uses to replace the written-back
        # Surface/Curve products atomically.
        writeback_constraints,_=_model_native_volume_boundary_writeback!(m,t,mesh,
            native_constraints,initial_geometry,_mesh_input,
            _native_initial_births,caller;persist=true)
        _model_certify_native_volume_constraints(mesh,writeback_constraints,t,caller)
        _native_initial_births===nothing || (_native_initial_births.boundary_certified=true)
    end
    for constraint in periodic_surfaces
        # A cross-Region master has no classified vertices in this Region's
        # own fill — the copy events already certified against the produced
        # surface products, so the local transport check only runs when both
        # endpoint meshes are classified here.
        Int(constraint.master_entity) in boundary_surface_set || continue
        mapping=_model_periodic_surface_nodes(m,mesh,constraint)
        _model_mapping_matches(m,mesh,constraint,mapping,caller;exact=false)
    end
    # Both tables below describe every edge and every boundary face of the
    # finished Region and are read only for a Surface that carries nested
    # points or curves: built on first use, not for every Region.
    tet_edges=nothing
    point_nodes=Dict{Int,Int32}()
    curve_entries=Dict{Int,Vector{Tuple{Float64,Int}}}()
    final_boundary_faces=nothing
    sheet_targets=Dict{Int,Vector{NTuple{3,NTuple{3,Float64}}}}()
    for (sheet,a,b,c) in sheets
        push!(get!(sheet_targets,sheet,NTuple{3,NTuple{3,Float64}}[]),
              (a,b,c))
    end
    for surface_tag in surface_tags
        nested_points=surface_embedded_points[surface_tag]
        nested_curves=surface_embedded_curves[surface_tag]
        isempty(nested_points) && isempty(nested_curves) && continue
        tet_edges===nothing && (tet_edges=_tet_edge_set(mesh))
        final_boundary_faces===nothing &&
            (final_boundary_faces=Set(first(boundary_faces(mesh.tets))))
        faces=if surface_tag in boundary_surface_set
            _model_projection_boundary_surface_faces!(
                Set{NTuple{3,Int32}}(),final_boundary_faces,
                m,mesh,surface_tag,caller)
        else
            _model_projection_volume_surface_faces!(
                Set{NTuple{3,Int32}}(),m,mesh,surface_tag,caller;
                targets=get(sheet_targets,surface_tag,nothing))
        end
        nodes,edges=_model_projection_face_topology(faces)
        for point in nested_points
            point_nodes[point]=native_point_bindings===nothing ?
                _model_projection_embedded_point_node(m,mesh,point,1e-12,caller) :
                native_point_nodes[point]
        end
        # The sheet's own boundary curves can pinch against nested ones;
        # their owned vertices must not become nested-chain candidates.
        nested_owned=_curve_owned_coordinates(
            m,Iterators.flatten(
                (_model_projection_surface_curves(m,surface_tag),
                 nested_curves)),caller)
        for curve in nested_curves
            # Prefer a chain through the sheet's own face edges; an
            # unconforming chord falls back to the volume's edge complex and
            # its realized edges join the sheet's constraint complex.
            try
                curve_entries[curve]=_model_projection_tet_curve_nodes(
                    m,mesh,curve,tet_edges,caller;
                    owned=nested_owned,edges=edges)
            catch err
                err isa InterruptException && rethrow()
                (err isa ArgumentError || err isa ErrorException) || rethrow()
                curve_entries[curve]=_model_projection_tet_curve_nodes(
                    m,mesh,curve,tet_edges,caller;
                    owned=nested_owned,edges=tet_edges)
            end
            entries=curve_entries[curve]
            closed=m.curves[curve][1]==m.curves[curve][2]
            for index in 1:(closed ? length(entries) :
                                    length(entries)-1)
                first_node=Int32(entries[index][2])
                second_node=Int32(entries[index<length(entries) ?
                                              index+1 : 1][2])
                push!(edges,first_node<second_node ?
                      (first_node,second_node) : (second_node,first_node))
            end
        end
        _model_projection_validate_nested_surface(
            surface_tag,nodes,edges,point_nodes,curve_entries,
            nested_points,nested_curves,caller)
    end
    # Upstream `meshGRegion` combines the final tetrahedral fill into a
    # hex-dominant complex for `Recombine Volume`/`Mesh.Recombine3DAll`
    # regions — the reachable arm is gated on `Mesh.Algorithm3D=RTREE(9)`
    # (`Generator.cpp`: `algo3d == ALGO_3D_RTREE && Filler3D::treat_region`
    # before `meshCombine3D`). Greedy compatible candidate selection,
    # boundary quadrangles transported onto their owning Surface through
    # the write-back receipt, hanging interior faces conformalized by
    # type-140 trihedra.
    if m.meshing.algorithm_3d==9 && _model_volume_recombine3d(m,t) && mesh isa Mesh
        effective=native_constraints===nothing ? nothing :
            (_native_initial_births!==nothing &&
             _native_initial_births.boundary_writeback!==nothing ?
             _native_initial_births.boundary_writeback.constraints :
             native_constraints)
        mesh=_model_volume_combine3d!(m,t,mesh,native_constraints,effective,
            initial_geometry,_mesh_input,_native_initial_births,caller)
        topology_certified=false
    end
    reversed=get(m.meshing.reverse,(3,t),false)
    # Every cell is still checked (finite, non-flat, positive, no duplicate);
    # the vertex-link topology certificate is not proved a second time for a
    # complex that carries it from its fill (a tenth of generate(3) on a box).
    diag=topology_certified && mesh isa Mesh ? validate(mesh;require_tet_topology=false) :
        validate(mesh)
    diag.ok || throw(ErrorException("$caller: invalid mesh — "*join(diag.messages,"; ")))
    # Either way the face topology of these tetrahedra is now proved (carried
    # from the fill, or by the full check just above); reversing below keeps it.
    _native_initial_births===nothing ||
        (_native_initial_births.topology_certified=mesh isa Mesh)
    _volume_cell_count(mesh)>0 || throw(ErrorException(
        "$caller: Volume[$t] produced no volume cells"))
    explicit_geometry===nothing || _model_certify_explicit_volume_semantics(
        mesh,t,explicit_geometry.expected_volume,
        explicit_geometry.comparison_scale,caller)
    # `setReverse` flips orientation last so all certifications above run on
    # the positively-oriented complex; structural checks still apply after.
    reversed || return mesh
    mesh=_reversed_volume_mesh(mesh,caller,t)
    post=mesh isa Mesh ? validate(mesh;require_positive_tets=false) : validate(mesh)
    post.ok || throw(ErrorException(
        "$caller: reversed mesh is structurally invalid — " *
        join(post.messages,"; ")))
    return mesh
end

# Mesh a dimension-2 compound as a single patch, Gmsh `setCompound` semantics:
# curves shared by two member surfaces become internal constraints rather than
# boundaries, the union is triangulated once, and each resulting triangle is
# attributed back to its member surface by point-in-polygon on that member's
# own boundary. Returns `(member_tag, Mesh)` pairs in member order.
function _compound_surface_meshes(m::GeoModel,members::Vector{Int},
                                  caller::AbstractString;
                                  size_field::Union{Nothing,AbstractSizeField}=
                                      nothing,
                                  _mesh1d_options::Union{Nothing,_ModelMesh1DOptions}=nothing)
    options=_model_algorithm_size_options(m,_mesh1d_options,caller)
    for tag in members
        haskey(m.meshing.transfinite_surfaces,tag) && throw(ArgumentError(
            "$caller: transfinite Surface[$tag] cannot join a compound"))
    end
    counts=Dict{Int,Int}()
    for tag in members,loop_id in m.surfaces[tag],signed in m.loops[loop_id]
        curve=abs(signed)
        counts[curve]=get(counts,curve,0)+1
    end
    any(>(2),values(counts)) && throw(ArgumentError(
        "$caller: compound surfaces $members share a curve more than twice"))
    forced=Dict{Int,Vector{Float64}}()
    param_sizes=Dict{Tuple{Int,Float64},Float64}()
    for (key,specs) in m.meshing.size_at_params
        key[1]==1 || continue
        etag=key[2]
        etag in keys(counts) || continue
        # Normalized [0,1] entries map into each member curve's native frame,
        # matching `_attribute_forced_parameters`.
        s0,s1=_model_curve_param_bounds(m,etag,caller)
        for (params,value) in specs
            for parameter in params
                param_sizes[(etag,s0+parameter*(s1-s0))]=value
            end
        end
    end
    # Same `Mesh1D`-before-`Mesh2D` contract as `_attribute_forced_parameters`:
    # member boundary curves reuse their stored `GEdge::mesh_vertices`
    # discretizations (shared member edges included — they are ordinary
    # compound edges upstream), grading any curve still missing them.
    _model_surface_mesh_curves!(m,keys(counts),caller;_mesh1d_options=options)
    for curve in keys(counts)
        params=get(m.curve_params,curve,nothing)
        params===nothing && continue
        forced[curve]=Float64.(params)
    end
    xs=Float64[];ys=Float64[];mesh_sizes=Float64[]
    boundary_segs=Tuple{Int,Int}[]
    internal_segs=Tuple{Int,Int}[]
    index=Dict{Int,Int}()
    canonical=Dict{Tuple{Float64,Float64},NTuple{3,Float64}}()
    member_polygons=Dict{Int,Vector{Vector{Int}}}()
    # Compound members must share one plane; the first member's plane is the
    # reference every other point is checked against. Upstream remeshes any
    # other compound on a parametrization of the members' union mesh.
    _model_surface_plane_admission(m,first(members),caller)===nothing &&
        throw(ArgumentError(
            "$caller: Compound Surface $members: Surface[$(first(members))] " *
            "is not planar; only coplanar members are meshed as a compound"))
    plane=_model_surface_plane(m,first(members),caller;allow_ruled=true)
    for tag in members
        member_polygons[tag]=Vector{Int}[]
        _surface_type(m,tag) in (:plane,:ruled,:tric) ||
            _model_require_plane_surface(m,tag,caller,
                                         "compound surface meshing")
        for loop_id in m.surfaces[tag]
            _verify_loop_closed(m,loop_id,caller,"Surface[$tag]")
            loop_idx=Int[]
            for signed in m.loops[loop_id]
                curve=abs(signed);a,b=m.curves[curve]
                t0,t1=_model_curve_param_bounds(m,curve,caller)
                cspec=get(m.meshing.transfinite_curves,curve,nothing)
                (cspec===nothing || curve in m.meshing.degenerated) ||
                    (forced[curve]=_model_curve_transfinite_native_params(
                        m,curve,t0,t1,cspec,caller))
                loop_segment=Int[]
                for parameter in _surface_curve_parameters(
                        m,forced,curve,signed,caller)
                    vertex=if parameter==t0
                        _add_surface_point!(
                            xs,ys,mesh_sizes,index,canonical,m,a,caller,plane)
                    elseif parameter==t1
                        _add_surface_point!(
                            xs,ys,mesh_sizes,index,canonical,m,b,caller,plane)
                    else
                        point=_periodic_curve_point(
                            m,curve,parameter,caller)
                        scale=max(1.0,hypot(point...))
                        abs(_plane_offset(plane,point))<=1e-12*scale ||
                            throw(ArgumentError(
                                "$caller: compound Curve[$curve] subdivision " *
                                "is not coplanar with Surface[" *
                                "$(first(members))]"))
                        _add_surface_curve_point!(
                            xs,ys,mesh_sizes,index,canonical,m,point,
                            get(param_sizes,(curve,parameter),
                                _surface_curve_mesh_size(
                                    m,curve,parameter,caller)),
                            curve,caller,plane)
                    end
                    push!(loop_idx,vertex)
                    push!(loop_segment,vertex)
                end
                # Ordinary loop assembly emits the final endpoint as the
                # next curve's first vertex. These per-curve segment lists
                # need that endpoint themselves to close the constraint.
                if !(curve in m.meshing.degenerated)
                    endpoint=signed>0 ? b : a
                    push!(loop_segment,_add_surface_point!(
                        xs,ys,mesh_sizes,index,canonical,m,endpoint,caller,plane))
                end
                for k in 1:(length(loop_segment)-1)
                    pair=(loop_segment[k],loop_segment[k+1])
                    pair[1]==pair[2] && throw(ArgumentError(
                        "$caller: compound Loop[$loop_id] has coincident " *
                        "consecutive vertices"))
                    if get(counts,curve,0)>1
                        push!(internal_segs,pair)
                    else
                        push!(boundary_segs,pair)
                    end
                end
            end
            push!(member_polygons[tag],loop_idx)
        end
    end
    frame=_surface_metric_frame(plane)
    metric_xs,metric_ys,metric_canonical=_surface_metric_pslg(
        frame,xs,ys,canonical,caller,first(members))
    T=constrained_delaunay(
        metric_xs,metric_ys,boundary_segs;internal_segments=internal_segs)
    # Shared member boundaries are compound edges upstream, so the seg/2
    # floor covers both the outer boundary and the internal chains.
    vSizes=_surface_vertex_sizes(
        T,metric_xs,metric_ys,Iterators.flatten((boundary_segs,internal_segs)),
        mesh_sizes,Int[])
    bgm_size=_ModelSurfaceBackgroundSize(frame,
        _ModelAlgorithmBackgroundSize(m,2,first(members),options,size_field,caller))
    # Same propagated-vertex `vSizes`, R/lc < sqrt(2)/2 bound, and
    # `insertVertexB` rules as `_mesh_model_surface_once` (upstream
    # `meshGFace` insertion applies no angle bound). The compound entity
    # carries no Tessella per-entity attribute, so the global
    # `lc_extend_from_boundary` resolves the extension gate — as upstream's
    # compoundSurface falls back to `lcExtendFromBoundary`.
    extend=m.meshing.lc_extend_from_boundary
    interior=if extend>0 || extend==-2
        refine!(T;min_angle_deg=0,gmsh_insertion=true,
                vertex_sizes=vSizes,bgm_size=bgm_size)
    else
        refine!(T;min_angle_deg=0,size_radius=bgm_size,gmsh_insertion=true)
    end
    mesh=to_mesh(T;interior=interior)
    diag=validate(mesh)
    diag.ok || throw(ErrorException(
        "$caller: invalid compound mesh — "*join(diag.messages,"; ")))
    ntris(mesh)>0 || throw(ErrorException(
        "$caller: compound surfaces $members produced no triangles"))
    # Attribute each triangle to the member surface whose boundary polygon
    # contains its centroid.
    member_tris=Dict{Int,Vector{Int}}(tag=>Int[] for tag in members)
    for cell in axes(mesh.tris,2)
        cx=(mesh.coords[1,mesh.tris[1,cell]]+mesh.coords[1,mesh.tris[2,cell]]+
            mesh.coords[1,mesh.tris[3,cell]])/3
        cy=(mesh.coords[2,mesh.tris[1,cell]]+mesh.coords[2,mesh.tris[2,cell]]+
            mesh.coords[2,mesh.tris[3,cell]])/3
        owner=0
        for tag in members
            inside=false
            for polygon in member_polygons[tag]
                _point_in_polygon(cx,cy,metric_xs,metric_ys,polygon) && (inside=!inside)
            end
            inside && (owner=tag;break)
        end
        owner==0 && throw(ErrorException(
            "$caller: compound triangle $cell is outside every member " *
            "surface polygon"))
        push!(member_tris[owner],cell)
    end
    parts=Tuple{Int,Mesh}[]
    world_coordinates=Matrix{Float64}(undef,3,nnodes(mesh))
    for node in 1:nnodes(mesh)
        x=mesh.coords[1,node];y=mesh.coords[2,node]
        key=_surface_size_key(x,y)
        point=get(metric_canonical,key,nothing)
        point===nothing && (point=_surface_metric_lift(frame,x,y))
        world_coordinates[1,node]=point[1]
        world_coordinates[2,node]=point[2]
        world_coordinates[3,node]=point[3]
    end
    for tag in members
        cells=member_tris[tag]
        isempty(cells) && throw(ErrorException(
            "$caller: compound member Surface[$tag] received no triangles"))
        tris=Matrix{Int32}(mesh.tris[:,cells])
        referenced=falses(nnodes(mesh))
        @inbounds for column in axes(tris,2),slot in 1:3
            referenced[tris[slot,column]]=true
        end
        remap=zeros(Int32,nnodes(mesh))
        next=Int32(0)
        for node in 1:nnodes(mesh)
            referenced[node] || continue
            next+=Int32(1);remap[node]=next
        end
        @inbounds for column in axes(tris,2),slot in 1:3
            tris[slot,column]=remap[tris[slot,column]]
        end
        coordinates=Matrix{Float64}(undef,3,Int(next))
        for node in 1:nnodes(mesh)
            referenced[node] || continue
            coordinates[:,remap[node]].=@view world_coordinates[:,node]
        end
        # A pure triangle part, as every other Surface producer returns: the
        # merge classifies it from the member's Curves, and segment cells
        # made that classification fail ("no ownership metadata"). Each member
        # winds by its own Curve Loops and Reverse, as it does alone.
        push!(parts,(tag,_gmsh_native_builtin_plane_orientation(m,tag,
            Mesh(coordinates;tris=tris),caller)))
    end
    return parts
end

# Ray-cast point-in-polygon over the PSLG vertex list `polygon` (indices into
# `xs`/`ys`).
function _point_in_polygon(x,y,xs,ys,polygon)
    inside=false
    n=length(polygon)
    j=n
    for i in 1:n
        xi=xs[polygon[i]];yi=ys[polygon[i]]
        xj=xs[polygon[j]];yj=ys[polygon[j]]
        if (yi>y)!=(yj>y) && x<(xj-xi)*(y-yi)/(yj-yi)+xi
            inside=!inside
        end
        j=i
    end
    return inside
end

include("ModelBoundaryLayerField.jl")
include("ModelExtrude.jl")
include("ModelNativeGeoKernel.jl")

end # module
