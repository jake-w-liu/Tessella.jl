"""
    API

Gmsh-style model/mesh/option façade over Tessella's native kernels, including
deterministic entity-topology, analytical spatial, native type/partition metadata,
native Point/Line/Plane evaluation and reparametrization, entity presentation and
attribute state, finite Point-coordinate updates, and Physical-group queries,
entity-name, atomic-tag, and dependency-safe removal mutations, Physical-group
mutations, point-local mesh-size constraints, explicit planar surface-loop volumes,
operation-time Boolean operand ownership, and persistent affine relations between
straight or curved periodic boundary or embedded curves and planar periodic volume boundaries.
The session owns atomic uniform refinement, affine coordinate transformation,
complete clearing, and detached Gmsh-shaped bulk node/element retrieval for its
linear-simplex mesh cache, plus deterministic global edge and triangular or
quadrangular face catalogs, fixed-family actual- and explicit-order nodal
reference functions, order-one H1 bases over simplex, Point, Quadrangle,
Hexahedron, and Prism reference families with lowest-order H(curl) bases over
simplexes, orientations,
and node/edge keys. It also
owns a reusable robust AABB locator for
dense element-by-coordinate and reference-coordinate queries, plus scale-robust
named quality queries and Gmsh-shaped forward maps/Jacobians over dense cached
elements. Element type/property lookup and bounded fixed-family reference
quadrature are available without a session. Production meshing is never delegated
to Gmsh.
"""
module API
import ..FilePublish

# Keep the session filename endpoint local; binary view writers still use
# ordinary Base stream writes through this scoped forwarding method.
function write end
write(stream::Base.IO,values...)=Base.write(stream,values...)

# The filename importer has its own binding; stream I/O remains Base.open.
function open end

# Model-file merge is local; existing NamedTuple/Dict merges retain Base behavior.
function merge end
merge(values...)=Base.merge(values...)

using ..Predicates: orient3, O3DERRBOUND_A
using ..Recombine: recombine_triangles, _recombine_triangles
using ..Elements: ElementBlock, msh_family, msh_dimension, msh_spec, NodeParameter, NodeParameterColumn
using ..Model: GeoModel, add_point!, add_line!, add_curve_loop!, add_plane_surface!
using ..Mesh3D: _gopt_gamma
import ..MeshTypes, ..Mesh3D
using ..Model: add_bezier_surface!, add_bspline_surface!
using ..Model: add_surface_loop!, add_volume!
using ..Model: add_box!, add_cylinder!, add_sphere!, add_cone!, boolean_volumes!
using ..Model: _remove_volume_entity!
using ..Model: embed!, remove_embedded!, set_point_mesh_size!
using ..Model: add_physical_group!, set_physical_name!, remove_physical_groups!
using ..Model: remove_physical_name!, model_physical_groups
using ..Model: model_physical_groups_entities, model_entities_for_physical_group
using ..Model: model_entities_for_physical_name, model_physical_groups_for_entity
using ..Model: model_physical_name
using ..Model: model_entities, model_dimension, model_boundary, model_adjacencies
using ..Model: model_bounding_box, model_entities_in_bounding_box
using ..Model: model_entity_type, model_entity_properties, model_parent,
               model_number_of_partitions, model_partitions
using ..Model: model_value, model_derivative, model_second_derivative,
               model_curvature, model_principal_curvatures, model_normal
using ..Model: _model_native_curve_evaluate, _model_native_curve_parametrization
using ..Model: model_parametrization, model_parametrization_bounds,
               model_is_inside, model_closest_point, model_distance,
               model_reparametrize_on_surface
using ..Model: set_entity_visibility!, model_entity_visibility
using ..Model: set_entity_color!, model_entity_color, set_point_coordinates!
using ..Model: set_model_attribute!, model_attribute, model_attribute_names,
               remove_model_attribute!
using ..Model: set_entity_name!, remove_entity_name!, model_entity_name, model_set_tag!
using ..Model: remove_entities!
using ..Model: set_periodic!, model_periodic_nodes, _model_affine_point,
              _model_cross3
using ..Transform: _transform_homogeneous, _periodic_affine_3x4
using ..Model: mesh_model_surface, mesh_model_volume, model_to_mixed,
              _model_field_entity_mesh, _automatic_context_field
using ..Model: _model_entity_known, _model_fresh_element_tag,
              _record_append_node!, _record_append_element!,
              set_transfinite_curve!,
              set_transfinite_surface!, set_transfinite_volume!,
              set_transfinite_automatic!, set_recombine!, set_smoothing!,
              set_reverse!, set_algorithm!, set_size_at_parametric_points!,
              set_size_from_boundary!, set_size_callback!, set_compound!,
              set_outward_orientation!, set_order!, remove_constraints!,
              add_discrete_entity!, add_discrete_nodes!, add_discrete_elements!,
              add_homology_request!, clear_homology_requests!,
              model_discrete_entity, model_discrete_entities, DiscreteEntity,
              classify_surfaces!, compute_homology!, create_geometry!,
              create_topology!
using ..MeshTypes: Mesh, _tet_topology, node, nnodes, nsegs, ntris, ntets, validate,
                   boundary_edges, boundary_faces
using ..IO: read_stl, GeoParams, GeoFieldSpec, _geo_split_list_or_argerr,
            _geo_signed_gmsh_int_value, _geo_option_store_value
using ..SizeField: AbstractSizeField, build_geo_size_field, _build_geo_field, PostViewField
using ..MeshEntityTopology: MeshEdgeTopology, MeshFaceTopology,
                            _mesh_edge_topology, _mesh_face_topology,
                            _mesh_edge_topology_for_cells,
                            _mesh_face_topology_for_cells,
                            _mesh_add_edges, _mesh_add_faces,
                            _mesh_edges, _mesh_faces, _triangle_key,
                            _mesh_all_edges, _mesh_all_faces,
                            _simplex_edge_patterns, _simplex_face_patterns
using ..MeshPointLocation: SimplexLocator, mesh_element_offsets,
                           mesh_element_block, mesh_element_record,
                           _local_coordinates, _locate_elements,
                           _require_local_coordinates
using ..MeshElementQuality: mesh_element_qualities
using ..MeshQuadrature: mesh_integration_points
using ..MeshReferenceGeometry: mesh_jacobian, mesh_jacobians
using ..MeshFunctionSpaces: MeshFunctionSpaces, mesh_basis_functions,
                            mesh_basis_orientation,
                            mesh_basis_orientations, mesh_key_dimension,
                            mesh_keys, mesh_keys_for_element,
                            mesh_keys_information, mesh_number_of_keys,
                            mesh_number_of_orientations
using ..Elements: msh_spec, msh_type, msh_properties, MixedMesh,
                  MixedElementBlock, ElementBlock, SpecialElementBlock,
                  msh_dimension, MSH_CATALOG, _tri_monomials, _qua_monomials
using ..Refine: Refine, refine_uniform
using ..Transform: affine_transform, _transform_gmsh_affine, _determinant_sign
using ..Optimize: _laplacian_smooth_tri_cache
using ..HighOrder: HighOrder, P2Mesh, P2TriMesh, p2_trimesh, p2_tetmesh
using ..Model: _compound_surface_meshes
import ..GeoExec
using ..GeoExec: execute_geo
using ..Post: Post

export initialize, finalize, clear, option, model, mesh, open_geo!, write, open, merge,
    get_time, plugin, onelab

const _SESSION_START_TIME = Ref{Float64}(time())

__init__() = (_SESSION_START_TIME[] = time(); nothing)

"""Return the wall-clock seconds elapsed since `initialize()` (or session start)."""
function get_time()
    return time()-_SESSION_START_TIME[]
end

# Entity classification snapshot for the session mesh cache, derived from the
# canonical `model_to_mixed` projection at generation time. `mesh` is the exact
# cache object the record describes so a cache replaced outside
# `_replace_mesh_cache_locked!` cannot accidentally reuse a stale record.
# `node_entities[i]` is the lowest-dimension entity owning node `i`;
# `seg/tri/tet_entities[c]` is the entity tag owning cell column `c`;
# `boundaries[(dim,tag)]` lists the entity's boundary tags one dimension down.
include("APITaggedCache.jl")
include("APINativeMeshTags.jl")
include("APIPartitionNative.jl")
include("APIPartitionProducer.jl")
include("APIPartitionBRep.jl")
include("APIPartitionGmsh.jl")
include("APIMetisGmsh.jl")
include("APIGmshWriters.jl")
include("APIPlugins.jl")
include("APIOnelab.jl")

# The edge support table of a classification, built when it is first read.
# Only order elevation, refinement and a few metadata queries read edge
# owners; an order-1 generate publishes the classification without one. The
# builder is a callable returning the table the eager construction would
# have held (same keys and owners); it runs once.
mutable struct _LazySupportTable <: AbstractDict{NTuple{2,Int32},Tuple{Int,Int32}}
    table::Union{Nothing,Dict{NTuple{2,Int32},Tuple{Int,Int32}}}
    build::Any
end

const _EdgeSupports=Union{Dict{NTuple{2,Int32},Tuple{Int,Int32}},_LazySupportTable}

_LazySupportTable(build)=_LazySupportTable(nothing,build)

_support_table(table::Dict{NTuple{2,Int32},Tuple{Int,Int32}})=table
function _support_table(lazy::_LazySupportTable)
    if lazy.table===nothing
        built=lazy.build()::Dict{NTuple{2,Int32},Tuple{Int,Int32}}
        lazy.table=built;lazy.build=nothing
    end
    return lazy.table::Dict{NTuple{2,Int32},Tuple{Int,Int32}}
end
_support_unbuilt(table)=table isa _LazySupportTable && table.table===nothing

Base.length(lazy::_LazySupportTable)=length(_support_table(lazy))
Base.isempty(lazy::_LazySupportTable)=isempty(_support_table(lazy))
Base.iterate(lazy::_LazySupportTable,state...)=iterate(_support_table(lazy),state...)
Base.get(lazy::_LazySupportTable,key,default)=get(_support_table(lazy),key,default)
Base.haskey(lazy::_LazySupportTable,key)=haskey(_support_table(lazy),key)
Base.getindex(lazy::_LazySupportTable,key)=_support_table(lazy)[key]
Base.keys(lazy::_LazySupportTable)=keys(_support_table(lazy))
Base.values(lazy::_LazySupportTable)=values(_support_table(lazy))
Base.copy(lazy::_LazySupportTable)=copy(_support_table(lazy))

struct _MeshClassification
    mesh::Union{Mesh,MixedMesh}
    entity::Tuple{Int,Int32}
    entities::Vector{Tuple{Int,Int32}}
    node_entities::Vector{Tuple{Int,Int32}}
    boundaries::Dict{Tuple{Int,Int32},Vector{Int32}}
    seg_entities::Vector{Int32}
    tri_entities::Vector{Int32}
    tet_entities::Vector{Int32}
    cell_entities::Dict{Int,Vector{Int32}}
    public_tags::Union{Nothing,_CachePublicTags}
    # Exact support identities from the classified lower-dimensional cells.
    # These maps are read-only once the classification is published.
    edge_entities::_EdgeSupports
    face_entities::Dict{NTuple{3,Int32},Tuple{Int,Int32}}
    quad_entities::Dict{NTuple{4,Int32},Tuple{Int,Int32}}
    node_parametric::NodeParameterColumn
    mid_parametric::Dict{NTuple{2,Int32},Union{Nothing,NodeParameter}}
    mid_keys::Dict{Int32,NTuple{2,Int32}}
end

_MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
                    cells,tags,edges,faces,quads,parameters,mids)=
    _MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
        cells,tags,edges,faces,quads,parameters,mids,Dict{Int32,NTuple{2,Int32}}())

_MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
                    cells,tags,edges,faces,quads,parameters)=
    _MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
        cells,tags,edges,faces,quads,parameters,
        Dict{NTuple{2,Int32},Union{Nothing,NodeParameter}}())

_MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
                    cells,tags,edges,faces,quads)=
    _MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
        cells,tags,edges,faces,quads,
        Union{Nothing,NodeParameter}[nothing for _ in node_entities])

_MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
                    cells,tags,edges,faces)=
    _MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
        cells,tags,edges,faces,Dict{NTuple{4,Int32},Tuple{Int,Int32}}())

_MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
                    cells,tags)=
    _MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
        cells,tags,Dict{NTuple{2,Int32},Tuple{Int,Int32}}(),
        Dict{NTuple{3,Int32},Tuple{Int,Int32}}())

_MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,cells)=
    _MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
                        cells,nothing)

_MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets)=
    _MeshClassification(mesh,entity,entities,node_entities,boundaries,segs,tris,tets,
                        Dict{Int,Vector{Int32}}(1=>segs,2=>tris,4=>tets))

const CURRENT = Ref{Union{Nothing,GeoModel}}(nothing)
const DEFAULT_OPTIONS = Dict{String,Float64}(
    "General.AbortOnError"=>2.0,
    "General.Terminal"=>1.0,
    "General.Verbosity"=>5.0,
    "General.NumThreads"=>1.0,
    "Mesh.Algorithm"=>6.0,
    "Mesh.Algorithm3D"=>1.0,
    "Mesh.AlgorithmSwitchOnFailure"=>1.0,
    "Mesh.Optimize"=>1.0,
    "Mesh.OptimizeThreshold"=>0.3,
    "Mesh.OptimizeNetgen"=>0.0,
    "Mesh.OptimizePyramids"=>0.0,
    # Gmsh's default: partitioning builds the partition entities' topology.
    "Mesh.PartitionCreateTopology"=>1.0,
    "Mesh.PartitionTopologyFile"=>0.0,
    # Upstream `partitionCreatePhysicals` defaults on: partition entities gain
    # `_part{..}_physical{X}_dim{d}` named groups (see `_partition_create_physicals!`).
    "Mesh.PartitionCreatePhysicals"=>1.0,
    "Mesh.PartitionCreateGhostCells"=>0.0,
    # Upstream METIS option surface (DefaultOptions.h / MeshOptions_Number):
    # `metisAlgorithm` 1=recursive bisection, 2=k-way; the Tessella extension
    # value -1 selects the legacy linear-time BFS partitioner.
    "Mesh.NbPartitions"=>0.0,
    "Mesh.MetisAlgorithm"=>1.0,
    "Mesh.MetisEdgeMatching"=>2.0,
    "Mesh.MetisMaxLoadImbalance"=>-1.0,
    "Mesh.MetisMinConn"=>-1.0,
    "Mesh.MetisObjective"=>1.0,
    "Mesh.MetisRefinementAlgorithm"=>2.0,
    "Mesh.PartitionTriWeight"=>-1.0,
    "Mesh.PartitionQuadWeight"=>-1.0,
    "Mesh.PartitionTetWeight"=>-1.0,
    "Mesh.PartitionHexWeight"=>-1.0,
    "Mesh.PartitionPrismWeight"=>-1.0,
    "Mesh.PartitionPyramidWeight"=>-1.0,
    "Mesh.PartitionLineWeight"=>-1.0,
    "Mesh.PartitionTrihedronWeight"=>0.0,
    "Mesh.MeshSizeMin"=>0.0,
    "Mesh.MeshSizeMax"=>1.0e22,
    "Mesh.MeshSizeFactor"=>1.0,
    # `Mesh.CharacteristicLengthFactor` is the same upstream option as
    # `Mesh.MeshSizeFactor` (`opt_mesh_lc_factor`); both write one value.
    "Mesh.CharacteristicLengthFactor"=>1.0,
    # `Mesh.AnisoMax` bounds the BGM metric aspect ratio at mesh time;
    # 1e33 is the upstream unbounded default.
    "Mesh.AnisoMax"=>1e33,
    "Mesh.BoundaryLayerFanElements"=>5.0,
    "Solver.AlwaysListen"=>0.0,
    "Mesh.FlexibleTransfinite"=>0.0,
    "Mesh.RecombineAll"=>0.0,
    "Mesh.RecombinationAlgorithm"=>1.0,
    # Upstream `mesh.recombine3DAll/Level/Conformity` — all stored `(int)`,
    # default 0 (DefaultOptions.h). The native RTREE producer consumes
    # these values when it constructs recombined volume products.
    "Mesh.Recombine3DAll"=>0.0,
    "Mesh.Recombine3DLevel"=>0.0,
    "Mesh.Recombine3DConformity"=>0.0,
    "Mesh.RecombineOptimizeTopology"=>5.0,
    "Mesh.RecombineNodeRepositioning"=>1.0,
    "Mesh.RecombineMinimumQuality"=>0.01,
    "Mesh.Smoothing"=>1.0,
    "Mesh.MaxIterDelaunay3D"=>0.0,
    "Mesh.MeshSizeExtendFromBoundary"=>1.0,
    "Mesh.TransfiniteTri"=>0.0,
    "Mesh.MeshSizeFromPoints"=>1.0,
    "Mesh.MeshSizeFromCurvature"=>0.0,
    "Mesh.LcIntegrationPrecision"=>1.0e-9,
    "Mesh.MinLineNodes"=>2.0,
    "Mesh.MinCircleNodes"=>7.0,
    "Mesh.MinCurveNodes"=>3.0,
    "Mesh.ToleranceEdgeLength"=>0.0,
    "Geometry.Tolerance"=>1.0e-8,
    "Geometry.OldRuledSurface"=>0.0,
    # `GeomMeshMatcher::match` — graft an opened MSH onto the current model's
    # entities (upstream `matchGeomAndMesh`/`matchMeshScaleFactor`/
    # `matchMeshTolerance` defaults in DefaultOptions.h).
    "Geometry.MatchGeomAndMesh"=>0.0,
    # Gmsh skips an MSH 2.2 `$Periodic` section unless this is cleared.
    "Mesh.IgnorePeriodicity"=>1.0,
    "Mesh.SwitchElementTags"=>0.0,
    "Mesh.PreserveNumberingMsh2"=>0.0,
    # MED import can expose groups of nodes as point elements.
    "Mesh.MedImportGroupsOfNodes"=>0.0,
    "Geometry.MatchMeshScaleFactor"=>1.0,
    "Geometry.MatchMeshTolerance"=>1.0e-6,
    "Mesh.MeshOnlyEmpty"=>0.0,
    "Mesh.MeshOnlyVisible"=>0.0,
    "Mesh.MaxRetries"=>10.0,
    "Mesh.RandomSeed"=>1.0,
    "Mesh.RandomFactor3D"=>1e-12,
    "Mesh.Renumber"=>1.0,
    "Mesh.SaveAll"=>0.0,
    "Mesh.ReadGroupsOfElements"=>1.0,
    "Mesh.SaveGroupsOfElements"=>1.0,
    "Mesh.SaveGroupsOfNodes"=>0.0,
    "Mesh.StlOneSolidPerSurface"=>0.0,
    "Mesh.MshFileVersion"=>4.1,
    "Mesh.Binary"=>0.0,
    # Multiplies serialized vertex coordinates at export (upstream passes it
    # to every mesh writer; applied at the shared export projection).
    "Mesh.ScalingFactor"=>1.0,
    # The other export options `API.write` reads (`_MODEL_EXPORT_OPTIONS`),
    # with Gmsh 4.15.2's defaults.
    "Mesh.SaveParametric"=>0.0,
    "Mesh.SaveTopology"=>0.0,
    "Mesh.SaveElementTagType"=>1.0,
    "Mesh.BdfFieldFormat"=>1.0,
    "Mesh.UnvStrictFormat"=>1.0,
    "Print.PostElementary"=>1.0,
    "Print.PostElement"=>0.0,
    "Print.PostSICN"=>0.0,
    "Print.PostSIGE"=>0.0,
    "Print.PostGamma"=>0.0,
    "Print.PostDisto"=>0.0,
    "PostProcessing.Binary"=>0.0,
    "PostProcessing.SaveMesh"=>1.0,
    "PostProcessing.SaveInterpolationMatrices"=>1.0,
    "Print.X3dSurfaces"=>1.0,
    "Print.X3dEdges"=>0.0,
    "Print.X3dVertices"=>0.0,
    "Mesh.ElementOrder"=>1.0,
    # 1 splits a surface mesh into quadrangles, 2 a volume mesh into
    # hexahedra, after generate(2) / generate(3) and in refine() (meshRefine.cpp).
    "Mesh.SubdivisionAlgorithm"=>0.0,
    "Mesh.SecondOrderLinear"=>0.0,
    "Mesh.SecondOrderIncomplete"=>0.0,
    # High-order mesh optimization controls (upstream gmsh option surface).
    # `HighOrderOptimize`: -1 elastic smoothing, 0 none, 1 relocation
    # optimization, 2 both;
    # `HighOrderPoissonRatio` controls the native Navier FEM elastic stage.
    "Mesh.HighOrderOptimize"=>0.0,
    "Mesh.HighOrderIterMax"=>100.0,
    "Mesh.HighOrderPassMax"=>25.0,
    "Mesh.HighOrderThresholdMin"=>0.1,
    "Mesh.HighOrderThresholdMax"=>2.0,
    "Mesh.HighOrderPoissonRatio"=>0.33)
const _OPTION_ALIASES=Dict{String,String}(
    "Mesh.CharacteristicLengthMin"=>"Mesh.MeshSizeMin",
    "Mesh.CharacteristicLengthMax"=>"Mesh.MeshSizeMax",
    "Mesh.CharacteristicLengthFromPoints"=>"Mesh.MeshSizeFromPoints",
    "Mesh.CharacteristicLengthFromCurvature"=>"Mesh.MeshSizeFromCurvature",
    "Mesh.CharacteristicLengthExtendFromBoundary"=>"Mesh.MeshSizeExtendFromBoundary",
    "Mesh.MinimumLineNodes"=>"Mesh.MinLineNodes",
    "Mesh.MinimumCircleNodes"=>"Mesh.MinCircleNodes",
    "Mesh.MinimumCurveNodes"=>"Mesh.MinCurveNodes")
const OPTIONS = copy(DEFAULT_OPTIONS)
const LAST_MESH = Ref{Union{Nothing,Mesh,MixedMesh}}(nothing)
const LAST_MESH_CLASS = Ref{Union{Nothing,_MeshClassification}}(nothing)
const LAST_MESH_LOCATOR = Ref{Union{Nothing,SimplexLocator}}(nothing)
const LAST_MESH_EDGES = Ref{Union{Nothing,MeshEdgeTopology}}(nothing)
const LAST_MESH_FACES = Ref{Union{Nothing,MeshFaceTopology}}(nothing)
const MODEL_NAME = Ref{String}("")
const MODEL_FILE_NAME = Ref{String}("")
const ELEMENT_VISIBILITY = Ref{Dict{UInt64,Int32}}(Dict{UInt64,Int32}())
const STATE_LOCK = ReentrantLock()

# Session size fields (`model.mesh.field`): each entry owns its kind and its
# Gmsh `Field[tag].Option` values as strings, in first-set order — the same
# representation `GeoFieldSpec` carries, so generation can build them through
# `build_geo_size_field` with no format translation.
mutable struct _ApiField
    kind::String
    options::Dict{String,String}
    order::Vector{String}
end

const FIELD_SPECS = Ref{Dict{Int,_ApiField}}(Dict{Int,_ApiField}())
const FIELD_TAG_MAX = Ref(0)
const NODE_TAG_MAX = Ref{UInt64}(0)
const ELEMENT_TAG_MAX = Ref{UInt64}(0)
# Producer-owned wrap events, persisted per model. They do not follow live UID maxima.
const NODE_COUNTER_WRAPPED = Ref(false)
const ELEMENT_COUNTER_WRAPPED = Ref(false)
const BACKGROUND_FIELD = Ref(0)
const BOUNDARY_LAYER_FIELDS = Ref{Vector{Int}}(Int[])

# Partition state attached to a cached mesh: `element_partitions[tag]` is the
# 1-based partition of dense element `tag`. The `mesh` identity anchors the
# record to the cache it describes, mirroring `_MeshClassification`.
struct _MeshPartition
    mesh::Union{Mesh,MixedMesh}
    num_partitions::Int
    element_partitions::Vector{Int32}
end

const LAST_MESH_PARTITION = Ref{Union{Nothing,_MeshPartition}}(nothing)
const LAST_MESH_HIGH_ORDER = Ref{Union{Nothing,P2Mesh,P2TriMesh}}(nothing)
const LAST_MESH_HIGH_ORDER_MIDS = Ref{Vector{Tuple{Int,Int32}}}(Tuple{Int,Int32}[])
# The exact cache `Mesh` the overlay was elevated from — queries only trust
# the overlay while it describes the live cache object.
const LAST_MESH_HIGH_ORDER_MESH = Ref{Union{Nothing,Mesh}}(nothing)

# Each `_ModelSlot` owns one model in the session model list: its geometry, its
# mesh cache and derived caches, and its element visibility state. The global
# Refs above always mirror the *current* slot; `model.add`/`set_current`/
# `remove` capture and restore them so switching models preserves each model's
# mesh, matching Gmsh's multi-model list semantics (duplicate names allowed).
mutable struct _ModelSlot
    name::String
    file_name::String
    model::GeoModel
    mesh::Union{Nothing,Mesh,MixedMesh}
    class::Union{Nothing,_MeshClassification}
    locator::Union{Nothing,SimplexLocator}
    edges::Union{Nothing,MeshEdgeTopology}
    faces::Union{Nothing,MeshFaceTopology}
    visibility::Dict{UInt64,Int32}
    window_visibility::Dict{Int,Int32}
    window_element_visibility::Dict{Int,Dict{UInt64,Int32}}
    partition::Union{Nothing,_MeshPartition}
    high_order::Union{Nothing,P2Mesh,P2TriMesh}
    high_order_mids::Vector{Tuple{Int,Int32}}
    fields::Dict{Int,_ApiField}
    field_tag_max::Int
    background_field::Int
    boundary_layer_fields::Vector{Int}
    node_tag_max::UInt64
    element_tag_max::UInt64
    node_counter_wrapped::Bool
    element_counter_wrapped::Bool
end

const MODEL_SLOTS = _ModelSlot[]

# Recoverable `Error   :` diagnostics produced while input files are opened
# or merged into the session, accumulated in statement order — the
# session-level mirror of upstream's process-global `Msg::GetErrorCount` /
# `_atLeastOneErrorInRun` channel for file inputs. Under General.AbortOnError
# >= 2 (the API default) `API.open`/`API.merge` stop on that diagnostic
# before publishing the model. The CLI batch driver keeps
# going and converts a nonempty accumulation into its nonzero-exit failure.
# `initialize`/`finalize` reset it with the rest of the session state.
const SESSION_INPUT_ERRORS=Ref{Vector{String}}(String[])

function _new_slot(name::AbstractString)
    model=GeoModel()
    model.meshing.transfinite_tri=Int(OPTIONS["Mesh.TransfiniteTri"])
    return _ModelSlot(String(name),"",model,nothing,nothing,nothing,
                      nothing,nothing,Dict{UInt64,Int32}(),Dict{Int,Int32}(),
                      Dict{Int,Dict{UInt64,Int32}}(),nothing,nothing,
                      Tuple{Int,Int32}[],
                      Dict{Int,_ApiField}(),0,0,Int[],UInt64(0),UInt64(0),false,false)
end

function _current_slot_index_locked()
    model=CURRENT[]
    model===nothing && return 0
    index=findfirst(slot->slot.model===model,MODEL_SLOTS)
    index===nothing && return 0
    return index
end

# Copy the live globals back into the current slot before a switch.
function _slot_capture_locked!()
    index=_current_slot_index_locked()
    index==0 && return nothing
    slot=MODEL_SLOTS[index]
    slot.name=MODEL_NAME[]
    slot.file_name=MODEL_FILE_NAME[]
    slot.model=CURRENT[]
    slot.mesh=LAST_MESH[]
    slot.class=LAST_MESH_CLASS[]
    slot.locator=LAST_MESH_LOCATOR[]
    slot.edges=LAST_MESH_EDGES[]
    slot.faces=LAST_MESH_FACES[]
    slot.partition=LAST_MESH_PARTITION[]
    slot.high_order=LAST_MESH_HIGH_ORDER[]
    slot.high_order_mids=LAST_MESH_HIGH_ORDER_MIDS[]
    slot.fields=FIELD_SPECS[]
    slot.field_tag_max=FIELD_TAG_MAX[]
    slot.background_field=BACKGROUND_FIELD[]
    slot.boundary_layer_fields=BOUNDARY_LAYER_FIELDS[]
    slot.node_tag_max=NODE_TAG_MAX[]
    slot.element_tag_max=ELEMENT_TAG_MAX[]
    slot.node_counter_wrapped=NODE_COUNTER_WRAPPED[]
    slot.element_counter_wrapped=ELEMENT_COUNTER_WRAPPED[]
    # `visibility` is a shared Dict object; its contents need no copy.
    return nothing
end

function _slot_load_locked!(slot::_ModelSlot)
    CURRENT[]=slot.model
    MODEL_NAME[]=slot.name
    MODEL_FILE_NAME[]=slot.file_name
    LAST_MESH[]=slot.mesh
    LAST_MESH_CLASS[]=slot.class
    LAST_MESH_LOCATOR[]=slot.locator
    isdefined(@__MODULE__,:LAST_MIXED_MESH_LOCATOR) &&
        (LAST_MIXED_MESH_LOCATOR[]=nothing)
    LAST_MESH_EDGES[]=slot.edges
    LAST_MESH_FACES[]=slot.faces
    LAST_MESH_PARTITION[]=slot.partition
    LAST_MESH_HIGH_ORDER[]=slot.high_order
    LAST_MESH_HIGH_ORDER_MESH[]=slot.high_order===nothing ? nothing : slot.mesh
    LAST_MESH_HIGH_ORDER_MIDS[]=slot.high_order_mids
    ELEMENT_VISIBILITY[]=slot.visibility
    FIELD_SPECS[]=slot.fields
    FIELD_TAG_MAX[]=slot.field_tag_max
    BACKGROUND_FIELD[]=slot.background_field
    BOUNDARY_LAYER_FIELDS[]=slot.boundary_layer_fields
    NODE_TAG_MAX[]=slot.node_tag_max
    ELEMENT_TAG_MAX[]=slot.element_tag_max
    NODE_COUNTER_WRAPPED[]=slot.node_counter_wrapped
    ELEMENT_COUNTER_WRAPPED[]=slot.element_counter_wrapped
    return nothing
end

# Run `change` on the live mesh. If it throws, the session is as it was before:
# mesh plans work on a copy of the model, so its references, counters and
# visibility tables are all there is to put back.
function _mesh_change_locked(change::F) where {F}
    index=_current_slot_index_locked()
    index==0 && return change()
    _slot_capture_locked!()
    slot=MODEL_SLOTS[index]
    saved=map(name->getfield(slot,name),fieldnames(_ModelSlot))
    visibility=copy(slot.visibility)
    windows=Dict(window=>copy(flags) for (window,flags) in slot.window_element_visibility)
    partitions=slot.model.meshing.imported_num_partitions
    try
        return change()
    catch
        foreach((name,value)->setfield!(slot,name,value),fieldnames(_ModelSlot),saved)
        slot.visibility=visibility
        slot.window_element_visibility=windows
        slot.model.meshing.imported_num_partitions=partitions
        _slot_load_locked!(slot)
        _native_lookup_invalidate_locked!()
        rethrow()
    end
end

function _slot_clear_globals_locked!()
    CURRENT[]=nothing
    MODEL_NAME[]=""
    MODEL_FILE_NAME[]=""
    LAST_MESH[]=nothing
    LAST_MESH_CLASS[]=nothing
    LAST_MESH_LOCATOR[]=nothing
    isdefined(@__MODULE__,:LAST_MIXED_MESH_LOCATOR) &&
        (LAST_MIXED_MESH_LOCATOR[]=nothing)
    LAST_MESH_EDGES[]=nothing
    LAST_MESH_FACES[]=nothing
    LAST_MESH_PARTITION[]=nothing
    LAST_MESH_HIGH_ORDER[]=nothing
    LAST_MESH_HIGH_ORDER_MESH[]=nothing
    LAST_MESH_HIGH_ORDER_MIDS[]=Tuple{Int,Int32}[]
    ELEMENT_VISIBILITY[]=Dict{UInt64,Int32}()
    FIELD_SPECS[]=Dict{Int,_ApiField}()
    FIELD_TAG_MAX[]=0
    BACKGROUND_FIELD[]=0
    BOUNDARY_LAYER_FIELDS[]=Int[]
    NODE_TAG_MAX[]=0
    ELEMENT_TAG_MAX[]=0
    NODE_COUNTER_WRAPPED[]=false
    ELEMENT_COUNTER_WRAPPED[]=false
    return nothing
end

function _replace_mesh_cache_locked!(mesh::Union{Nothing,Mesh,MixedMesh},
                                     class::Union{Nothing,_MeshClassification}=
                                         nothing;preserve_visibility::Bool=false,
                                         preserve_source_inputs::Bool=false,
                                         reconcile_records::Bool=true)
    class!==nothing && class.mesh!==mesh && throw(ArgumentError(
        "API: internal classification record does not match the cached mesh"))
    current=CURRENT[]
    if current!==nothing && current.meshing.mesh_authority!==nothing
        previous_authority=current.meshing.mesh_authority
        current.meshing.mesh_authority=mesh===nothing ?
            (preserve_source_inputs ? previous_authority : nothing) :
            previous_authority.mesh===mesh ? previous_authority :
            preserve_source_inputs && previous_authority.mesh===nothing ? previous_authority :
            previous_authority.mesh!==nothing && mesh isa MixedMesh && mesh.entity_data!==nothing ?
                Model._model_mesh_rebind_authority(previous_authority,mesh) :
                Model._ModelMeshAuthority(nothing,
                    Dict{Tuple{Int,Int32},Model._ModelMeshProduct}(),previous_authority.done,UInt64[])
    end
    if reconcile_records && class!==nothing && class.public_tags!==nothing && mesh isa MixedMesh &&
            !isempty(class.public_tags.authority)
        m=CURRENT[]
        if m!==nothing
            uncovered=_cache_uncovered_records(m,_mesh_public_tags(LAST_MESH[]),class.public_tags)
            identity=Dict(tag=>tag for tag in class.public_tags.node_tags)
            _dim01_reconcile_records!(m,collect(class.public_tags.authority),mesh,identity;
                runtime_parameters=class.node_parametric)
            _restore_cache_uncovered_records!(m,uncovered,class.public_tags)
        end
    end
    LAST_MESH[]=mesh
    LAST_MESH_CLASS[]=class
    if mesh!==nothing
        table=class===nothing ? nothing : class.public_tags
        NODE_COUNTER_WRAPPED[] || (NODE_TAG_MAX[]=max(NODE_TAG_MAX[],
            table===nothing ? UInt64(nnodes(mesh)) : maximum(table.node_tags;init=UInt64(0))))
        _,_,total=_mesh_element_offsets(mesh)
        ELEMENT_COUNTER_WRAPPED[] || (ELEMENT_TAG_MAX[]=max(ELEMENT_TAG_MAX[],
            table===nothing ? UInt64(total) : maximum(table.element_tags;init=UInt64(0))))
    end
    LAST_MESH_LOCATOR[]=nothing
    isdefined(@__MODULE__,:LAST_MIXED_MESH_LOCATOR) &&
        (LAST_MIXED_MESH_LOCATOR[]=nothing)
    LAST_MESH_EDGES[]=nothing
    LAST_MESH_FACES[]=nothing
    LAST_MESH_PARTITION[]=nothing
    LAST_MESH_HIGH_ORDER[]=nothing
    LAST_MESH_HIGH_ORDER_MESH[]=nothing
    LAST_MESH_HIGH_ORDER_MIDS[]=Tuple{Int,Int32}[]
    if !preserve_visibility
        empty!(ELEMENT_VISIBILITY[])
        index=_current_slot_index_locked()
        index!=0 && empty!(MODEL_SLOTS[index].window_element_visibility)
    else
        model=_model_locked()
        filter!(pair->_mesh_has_public_element(model,mesh,first(pair)),ELEMENT_VISIBILITY[])
        index=_current_slot_index_locked()
        if index!=0
            for window_flags in values(MODEL_SLOTS[index].window_element_visibility)
                filter!(pair->_mesh_has_public_element(model,mesh,first(pair)),window_flags)
            end
        end
    end
    return mesh
end

# Construct a new straight order-2 map after a geometry-changing operation.
function _prepare_high_order_overlay(cache::Mesh,class,caller::AbstractString;
                                     certify::Bool=true)
    dimension=ntets(cache)>0 ? 3 : ntris(cache)>0 ? 2 : 0
    dimension==0 && return nothing
    p2=try
        dimension==2 ? p2_trimesh(cache) :
            p2_tetmesh(cache;require_positive_tets=false)
    catch err
        err isa InterruptException && rethrow()
        throw(ErrorException(
            "$caller: order-2 re-elevation failed — "*sprint(showerror,err)))
    end
    entities=class===nothing ? Tuple{Int,Int32}[(dimension,Int32(0))] :
        class.entities
    certify && _api_p2_overlay_certify(p2,caller)
    return (p2,_p2_mid_owners(p2,cache,class,dimension,Int.(last.(entities))))
end

# Rebind retained actual quadratic geometry by primary-node identity. Neither
# endpoint coordinates nor a reconstructed straight midpoint identifies an
# edge: coincident independent entities can carry different curved maps.
function _prepare_preserved_high_order_geometry(cache::Mesh,source::Mesh,
        overlay,caller::AbstractString;primary_map=nothing,
        mid_coordinates=overlay.coords,certify::Bool=false)
    dimension=ntets(cache)>0 ? 3 : ntris(cache)>0 ? 2 : 0
    dimension==0 && return nothing
    old_count=nnodes(source)
    count=nnodes(cache)
    if primary_map===nothing
        old_count==count || throw(ArgumentError(
            "$caller: quadratic rebinding requires an explicit primary-node map"))
    else
        length(primary_map)==old_count || throw(ArgumentError(
            "$caller: quadratic primary-node map length does not match the source"))
        all(index->0<=index<=count,primary_map) || throw(ArgumentError(
            "$caller: quadratic primary-node map contains an invalid target"))
    end
    size(mid_coordinates)==size(overlay.coords) || throw(ArgumentError(
        "$caller: quadratic midpoint coordinates do not match the source"))
    skeleton=dimension==2 ? cache.tris : cache.tets
    slots=dimension==2 ? HighOrder._P2TRI_EDGE_SLOTS : HighOrder._P2_EDGE_SLOTS
    width=dimension==2 ? 6 : 10
    cells=Matrix{Int32}(undef,width,size(skeleton,2))
    edge_nodes=Dict{Tuple{Int32,Int32},Int32}()
    edge_bound=min(Base.checked_mul(length(slots),size(skeleton,2)),
                   Int(typemax(Int32))-count)
    sizehint!(edge_nodes,edge_bound)
    for column in axes(skeleton,2)
        for row in axes(skeleton,1)
            cells[row,column]=skeleton[row,column]
        end
        for (slot,i,j) in slots
            edge=minmax(skeleton[i,column],skeleton[j,column])
            mid=get(edge_nodes,edge,Int32(0))
            if mid==0
                count+length(edge_nodes)<typemax(Int32) || throw(ArgumentError(
                    "$caller: quadratic node count exceeds the Int32 indexing limit"))
                mid=Int32(count+length(edge_nodes)+1)
                edge_nodes[edge]=mid
            end
            cells[slot,column]=mid
        end
    end
    coordinates=Matrix{Float64}(undef,3,count+length(edge_nodes))
    copyto!(@view(coordinates[:,1:count]),cache.coords)
    assigned=falses(length(edge_nodes))
    old_cells=_p2_cells(overlay)
    for column in axes(old_cells,2),(slot,i,j) in _p2_edge_slots(overlay)
        a,b=old_cells[i,column],old_cells[j,column]
        1<=a<=old_count && 1<=b<=old_count || throw(ArgumentError(
            "$caller: quadratic source primary node is outside its cache"))
        if primary_map!==nothing
            a,b=Int32(primary_map[a]),Int32(primary_map[b])
        end
        (a==0 || b==0) && continue
        edge=minmax(a,b)
        target=get(edge_nodes,edge,Int32(0))
        target==0 && continue
        old_mid=old_cells[slot,column]
        point=(mid_coordinates[1,old_mid],mid_coordinates[2,old_mid],
               mid_coordinates[3,old_mid])
        if assigned[target-count]
            existing=(coordinates[1,target],coordinates[2,target],coordinates[3,target])
            point==existing || throw(ArgumentError(
                "$caller: merging primary edge $edge conflicts with existing " *
                "quadratic midpoint geometry"))
        else
            coordinates[1,target]=point[1]
            coordinates[2,target]=point[2]
            coordinates[3,target]=point[3]
            assigned[target-count]=true
        end
    end
    all(assigned) || throw(ArgumentError(
        "$caller: quadratic rebinding cannot construct a new edge without " *
        "retained midpoint geometry"))
    p2=dimension==2 ? P2TriMesh(coordinates,cells;tri_tag=cache.tri_tag,
        _check_geometry=false) : P2Mesh(coordinates,cells;tet_tag=cache.tet_tag,
        require_positive_tets=false,_check_geometry=false)
    certify && _api_p2_overlay_certify(p2,caller)
    return p2
end

function _prepare_preserved_high_order_overlay(cache::Mesh,class,source::Mesh,
        overlay,caller::AbstractString;primary_map=nothing,
        mid_coordinates=overlay.coords,certify::Bool=false)
    p2=_prepare_preserved_high_order_geometry(cache,source,overlay,caller;
        primary_map,mid_coordinates,certify)
    p2===nothing && return nothing
    dimension=ntets(cache)>0 ? 3 : 2
    entities=class===nothing ? Tuple{Int,Int32}[(dimension,Int32(0))] : class.entities
    return (p2,_p2_mid_owners(p2,cache,class,dimension,Int.(last.(entities))))
end

function _high_order_overlay_is_straight(overlay)
    cells=_p2_cells(overlay)
    for column in axes(cells,2),(slot,i,j) in _p2_edge_slots(overlay)
        a,b,mid=cells[i,column],cells[j,column],cells[slot,column]
        for axis in 1:3
            expected=HighOrder._midpoint_coordinate(
                overlay.coords[axis,a],overlay.coords[axis,b])
            overlay.coords[axis,mid]==expected || return false
        end
    end
    return true
end

function _rebind_high_order!(cache::Mesh,class,caller::AbstractString)
    prepared=_prepare_high_order_overlay(cache,class,caller)
    prepared===nothing || _set_high_order_overlay(prepared[1],cache,prepared[2])
    return nothing
end

# Prepare rejecting geometry before replacing the cache or model. Pure cell/
# label permutations and exact selections retain the actual quadratic map,
# including user-edited midpoints, without requiring a new Jacobian proof.
function _replace_mesh_cache_with_overlay_locked!(cache,class,caller;
        overlay=nothing,certify::Bool=true,preserve_visibility::Bool=false,
        staged_model=nothing,primary_map=nothing,prepared_overlay=nothing)
    prepared=prepared_overlay!==nothing ? prepared_overlay :
        (overlay===nothing || cache===nothing) ? nothing : certify ?
        _prepare_high_order_overlay(cache,class,caller;certify) :
        _prepare_preserved_high_order_overlay(cache,class,LAST_MESH[],overlay,
            caller;primary_map)
    mid_parameters=prepared===nothing || class===nothing ? nothing :
        _relocation_prepare_mid_parameters(staged_model===nothing ? _model_locked() : staged_model,
            cache,class,prepared[1],prepared[2])
    if staged_model!==nothing
        staged_model.meshing.size_callback=_model_locked().meshing.size_callback
        index=_current_slot_index_locked()
        index!=0 && (MODEL_SLOTS[index].model=staged_model)
        CURRENT[]=staged_model
    end
    _replace_mesh_cache_locked!(cache,class;preserve_visibility)
    prepared===nothing || _set_high_order_overlay(prepared[1],cache,prepared[2];mid_parameters)
    return cache
end

function _cached_classification_locked(mesh::Union{Mesh,MixedMesh})
    class=LAST_MESH_CLASS[]
    (class===nothing || class.mesh!==mesh) && return nothing
    return class
end

include("APINativeContext.jl")
include("APINativeLookup.jl")

"""
    initialize()

Start a fresh process-global API session, discarding any prior model or cached
mesh and restoring supported options to their defaults.
"""
initialize()=_initialize_session(false)

# The session is process-global, like Gmsh's. Each initialize or finalize
# starts a new generation, and the task that called initialize remembers it.
# Such a task must not keep working on a session another task has reset since:
# its model or mesh calls would silently mix the two sessions. Tasks that never
# called initialize (workers, servers, callbacks) use whatever session is open.
const SESSION_GENERATION=Ref{UInt64}(0)
const _SESSION_GENERATION_KEY=:tessella_api_session_generation

function _session_generation_check_locked(caller::AbstractString)
    # Read the task's storage without creating it on every API call.
    storage=current_task().storage
    owned=storage===nothing ? nothing : get(storage,_SESSION_GENERATION_KEY,nothing)
    owned===nothing || owned==SESSION_GENERATION[] || throw(ArgumentError(
        "$caller: the API session this task initialized was reset or finalized " *
        "by another task; the API is one process-global session, so serialize " *
        "sessions across tasks or call initialize() again in this task"))
    return nothing
end

function _session_generation_advance_locked!(owner::Bool)
    SESSION_GENERATION[]+=1
    storage=task_local_storage()
    owner ? (storage[_SESSION_GENERATION_KEY]=SESSION_GENERATION[]) :
        delete!(storage,_SESSION_GENERATION_KEY)
    return nothing
end

function _initialize_session(reuse::Bool)
    # Only a reset cancels running clients. Cancellation can wait for workers
    # that need STATE_LOCK, so it must happen outside the critical section.
    reuse || _onelab_cancel_session_runs!()
    lock(STATE_LOCK) do
        reuse && CURRENT[]!==nothing && return nothing
        _session_generation_advance_locked!(true)
        empty!(OPTIONS);merge!(OPTIONS,DEFAULT_OPTIONS)
        _reset_native_context_locked!()
        _native_lookup_reset_locked!()
        empty!(MODEL_SLOTS)
        push!(MODEL_SLOTS,_new_slot(""))
        _slot_load_locked!(MODEL_SLOTS[1])
        FIELD_TAG_MAX[]=0
        empty!(SESSION_VIEWS)   # the view tag counter survives initialize, as PView::_globalTag
        empty!(SESSION_PLUGINS)
        empty!(SESSION_ONELAB);empty!(SESSION_ONELAB_CHANGED)
        _onelab_reset_server_state!()
        _parser_reset_session!()
        empty!(SESSION_INPUT_ERRORS[])
        _SESSION_START_TIME[]=time()
    end
    return nothing
end

"""End the API session, discard its model and cached mesh, and restore option defaults."""
function finalize()
    generation,epoch=lock(STATE_LOCK) do
        _session_generation_check_locked("API.finalize")
        (SESSION_GENERATION[],_ONELAB_SESSION_EPOCH[])
    end
    # Cancellation can block outside STATE_LOCK. A replacement session owns
    # its own clients and must survive the old owner's return from this wait.
    _onelab_cancel_session_runs!(epoch)
    lock(STATE_LOCK) do
        generation==SESSION_GENERATION[] || throw(ArgumentError(
            "API.finalize: the API session was reset or finalized by another task"))
        _session_generation_advance_locked!(false)
        _native_lookup_reset_locked!()
        empty!(MODEL_SLOTS)
        _slot_clear_globals_locked!()
        empty!(OPTIONS);merge!(OPTIONS,DEFAULT_OPTIONS)
        FIELD_TAG_MAX[]=0
        empty!(SESSION_VIEWS);VIEW_TAG_MAX[]=-1
        empty!(SESSION_PLUGINS)
        empty!(SESSION_ONELAB);empty!(SESSION_ONELAB_CHANGED)
        _onelab_reset_server_state!()
        _parser_reset_session!()
        empty!(SESSION_INPUT_ERRORS[])
    end
    return nothing
end

"""Remove all models and views while retaining session and plugin options, native bounding-box context and the ONELAB parameter space (upstream `gmsh.clear` is a model/view-only reset)."""
function clear()
    return lock(STATE_LOCK) do
        _model_locked()
        for slot in MODEL_SLOTS
            _native_lookup_remove_slot_locked!(slot)
        end
        empty!(MODEL_SLOTS);push!(MODEL_SLOTS,_new_slot(""))
        _slot_load_locked!(MODEL_SLOTS[1])
        empty!(SESSION_VIEWS);VIEW_TAG_MAX[]=-1
        # `ClearProject` ends with `Msg::ResetErrorCounter()`: an error left in
        # the session no longer makes `set_order`, `optimize` or `recombine`
        # return early under General.AbortOnError.
        NATIVE_LOOKUP_QUERY_ERRORS[]=0;NATIVE_MSG_LAST_ERROR[]=""
        return nothing
    end
end

# Every call that uses the current model counts here. What is kept between two
# calls and depends on the model is compared with it again when others came
# in between.
const MODEL_ACCESSES=Ref(0)

function _model_locked()
    _session_generation_check_locked("API")
    CURRENT[]===nothing && throw(ArgumentError(
        "API: no current model; call initialize() or model.add(name) first"))
    MODEL_ACCESSES[]+=1
    return CURRENT[]
end

include("APINativeDiagnostics.jl")

"""Diagnostics from the native mesh/query Msg paths implemented by this API."""
module logger
using ..API: _native_mesh_last_error,_native_logger_start,_native_logger_stop,_native_logger_get
using ..API: _native_logger_write
"""Emit a session diagnostic. The `"error"` level honors General.AbortOnError."""
write(message,level="info")=_native_logger_write(message,level)
get_last_error()=_native_mesh_last_error()
start()=_native_logger_start()
stop()=_native_logger_stop()
get()=_native_logger_get()
end

function _with_model(f::Function;invalidate::Bool=false,preserve_source_inputs::Bool=false,
                     synchronize_geometry::Bool=false)
    return lock(STATE_LOCK) do
        current=_model_locked()
        result=f(current)
        # Immediate model factories update the live model. Only explicit GEO
        # synchronization replays its declarations and resets meshing laws.
        synchronize_geometry && _synchronize_native_context_locked!(current)
        invalidate && _replace_mesh_cache_locked!(nothing;preserve_source_inputs)
        result
    end
end
# A change of the physical groups, which the mesh keeps copies of.
_with_groups(f::Function)=_with_model() do current
    result=f(current)
    _renew_mesh_groups_locked!()
    result
end


function _copy_mesh(mesh::Mesh)
    return Mesh(mesh.coords;segs=mesh.segs,tris=mesh.tris,tets=mesh.tets,
                seg_tag=mesh.seg_tag,tri_tag=mesh.tri_tag,tet_tag=mesh.tet_tag)
end

# Recombined/mixed products keep their own container — the constructor copies
# blocks and metadata, so this is the deep copy the cache needs.
_copy_mesh(mesh::MixedMesh)=_canonical_mixed_copy(mesh)

"""
    option(name) -> Float64
    option(name, value) -> Float64

Get or set one supported process-global option in an initialized session.
`MeshSizeMin` is nonnegative; `MeshSizeMax`, `MeshSizeFactor`, and its alias
`CharacteristicLengthFactor` (one upstream `lcFactor` value) are positive;
the minimum may not exceed the maximum. `Mesh.TransfiniteTri` is 0 or 1 and
selects the three-sided transfinite surface algorithm. `Mesh.FlexibleTransfinite`,
`Mesh.RecombineAll`, and `Mesh.MeshSizeExtendFromBoundary` store truncated integer
flags. `Mesh.RecombinationAlgorithm` truncates to 0–4 (out-of-range resets to 0).
`Geometry.OldRuledSurface` selects the legacy triangular ruled evaluator for
geometry and computed native node-parameter queries. The mesh options feed
meshing policies at `generate` time. Boolean and
nonfinite values are rejected, and a failed update leaves all options unchanged.
"""
function option(name::AbstractString)
    key=get(_OPTION_ALIASES,String(name),String(name))
    return lock(STATE_LOCK) do
        _model_locked()
        key=="General.BoundingBoxSize" && return NATIVE_CONTEXT_LC[]
        haskey(OPTIONS,key) || throw(ArgumentError("API.option: unknown option $name"))
        OPTIONS[key]
    end
end
function option(name::AbstractString, value::Real)
    key=get(_OPTION_ALIASES,String(name),String(name))
    return lock(STATE_LOCK) do
        _model_locked()
        key=="General.BoundingBoxSize" && return NATIVE_CONTEXT_LC[]
        haskey(OPTIONS,key) || throw(ArgumentError("API.option: unknown option $name"))
        value isa Bool && throw(ArgumentError("API.option: value must not be Bool"))
        v=try
            Float64(value)
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError("API.option: value must be Float64-representable"))
        end
        isfinite(v) || throw(ArgumentError("API.option: value must be finite"))
        if key=="Mesh.MeshSizeMin"
            v>=0 || throw(ArgumentError("API.option: MeshSizeMin must be nonnegative"))
            v<=OPTIONS["Mesh.MeshSizeMax"] || throw(ArgumentError(
                "API.option: MeshSizeMin must not exceed MeshSizeMax"))
        elseif key=="Mesh.MeshSizeMax"
            v>0 || throw(ArgumentError("API.option: MeshSizeMax must be positive"))
            v>=OPTIONS["Mesh.MeshSizeMin"] || throw(ArgumentError(
                "API.option: MeshSizeMax must not be below MeshSizeMin"))
        elseif key=="Mesh.TransfiniteTri"
            (v==0.0 || v==1.0) || throw(ArgumentError(
                "API.option: TransfiniteTri must be 0 or 1"))
        elseif key in ("Mesh.FlexibleTransfinite","Mesh.RecombineAll",
                        "Mesh.MeshSizeExtendFromBoundary","Mesh.MeshSizeFromPoints",
                        "Mesh.MeshSizeFromCurvature","Mesh.MeshOnlyEmpty",
                        "Mesh.MeshOnlyVisible","Mesh.MaxRetries","Mesh.Renumber",
                        "Mesh.ElementOrder","Mesh.SaveAll","Geometry.OldRuledSurface",
                        "Mesh.ReadGroupsOfElements","Mesh.SaveGroupsOfElements",
                        "Mesh.SaveGroupsOfNodes","Mesh.StlOneSolidPerSurface",
                        "Mesh.Algorithm","Mesh.Algorithm3D","Mesh.SecondOrderLinear",
                        "Mesh.AlgorithmSwitchOnFailure",
                        "Mesh.SubdivisionAlgorithm",
                        "Mesh.SecondOrderIncomplete","Mesh.RecombineOptimizeTopology",
                        "Mesh.Recombine3DAll","Mesh.Recombine3DLevel",
                        "Mesh.Recombine3DConformity",
                        "Mesh.RecombineNodeRepositioning","Mesh.Smoothing","General.AbortOnError",
                        "Mesh.MaxIterDelaunay3D",
                        "Mesh.Optimize","Mesh.OptimizeNetgen",
                        "Mesh.PartitionCreateTopology","Mesh.PartitionCreateGhostCells",
                        "Mesh.PartitionCreatePhysicals","Mesh.NbPartitions",
                        "Mesh.MetisAlgorithm","Mesh.MetisEdgeMatching",
                        "Mesh.MetisMaxLoadImbalance","Mesh.MetisMinConn",
                        "Mesh.MetisObjective","Mesh.MetisRefinementAlgorithm",
                        "Mesh.PartitionTriWeight","Mesh.PartitionQuadWeight",
                        "Mesh.PartitionTetWeight","Mesh.PartitionHexWeight",
                        "Mesh.PartitionPrismWeight","Mesh.PartitionPyramidWeight",
                        "Mesh.PartitionLineWeight","Mesh.PartitionTrihedronWeight",
                        "Mesh.Binary","PostProcessing.Binary",
                        "PostProcessing.SaveMesh","PostProcessing.SaveInterpolationMatrices",
                        "Print.X3dSurfaces","Print.X3dEdges","Print.X3dVertices",
                        "General.Terminal","General.Verbosity","General.NumThreads",
                        # Flags whose default is 0 (`opt_geometry_match_geom_and_mesh`,
                        # `opt_mesh_partition_topology_file` store `(int)val`).
                        "Geometry.MatchGeomAndMesh","Mesh.PartitionTopologyFile")
            # Gmsh stores `(int)val` — truncation, not a 0/1 restriction.
            v=Float64(_geo_signed_gmsh_int_value(v,"API.option"))
            key=="Mesh.Algorithm3D" && v==2 && (v=1.0)
        elseif key in ("Mesh.MinLineNodes","Mesh.MinCircleNodes","Mesh.MinCurveNodes")
            minimum=key=="Mesh.MinCurveNodes" ? 1 : 2
            v=Float64(max(minimum,_geo_signed_gmsh_int_value(v,"API.option")))
        elseif key=="Mesh.BoundaryLayerFanElements"
            v=_geo_option_store_value("Mesh","BoundaryLayerFanElements",v,"API.option")
        elseif key=="Solver.AlwaysListen"
            v=_geo_option_store_value("Solver","AlwaysListen",v,"API.option")
        elseif key in ("Mesh.SaveParametric","Mesh.SaveTopology",
                       "Mesh.SaveElementTagType","Mesh.BdfFieldFormat","Mesh.UnvStrictFormat",
                       "Print.PostElementary","Print.PostElement","Print.PostSICN",
                       "Print.PostSIGE","Print.PostGamma","Print.PostDisto")
            # `val ? 1 : 0` for SaveParametric/SaveTopology, `(int)val` for the
            # rest; BdfFieldFormat returns to 1 outside 0:2.
            family,member=split(key,'.';limit=2)
            v=_geo_option_store_value(String(family),String(member),v,"API.option")
        elseif key=="Mesh.HighOrderOptimize"
            # Upstream signed-int semantics: 1 optimization, 2 elastic
            # smoothing then optimization, 3 elastic smoothing, 4 fast
            # curving (not implemented), anything else off.
            v=Float64(_geo_signed_gmsh_int_value(v,"API.option"))
        elseif key in ("Mesh.HighOrderIterMax","Mesh.HighOrderPassMax")
            v=Float64(max(0,_geo_signed_gmsh_int_value(v,"API.option")))
        elseif key=="Mesh.HighOrderPoissonRatio"
            # Geo table clamps to (-0.999, 0.499).
            v=_geo_option_store_value("Mesh","HighOrderPoissonRatio",v,"API.option")
        elseif key in ("Mesh.HighOrderThresholdMin","Mesh.HighOrderThresholdMax")
            # Free finite doubles — the relocation band requires min < max,
            # enforced where the pass runs.
            v=_geo_option_store_value("Mesh",String(last(split(key,'.'))),v,"API.option")
        elseif key=="Mesh.RandomSeed"
            v=_geo_option_store_value("Mesh","RandomSeed",v,"API.option")
        elseif key=="Mesh.RandomFactor3D"
            # Native storage retains this finite double, including zero.
        elseif key=="Mesh.OptimizePyramids"
            # Native storage retains this finite double; negative values select
            # normal-offset Pyramid births instead of Pyramid relocation.
        elseif key=="Mesh.ToleranceEdgeLength"
            v>=0 || throw(ArgumentError(
                "API.option: ToleranceEdgeLength must be nonnegative"))
        elseif key=="Mesh.RecombinationAlgorithm"
            # `opt_mesh_algo_recombine` truncates and resets out-of-[0,4] to 0.
            v=Float64((i=_geo_signed_gmsh_int_value(v,"API.option");
                       (i<0 || i>4) ? 0 : i))
        elseif key=="Mesh.RecombineMinimumQuality"
            # opt_mesh_recombine_minimum_quality stores the supplied double.
        elseif key=="Mesh.SwitchElementTags"
            v=_geo_option_store_value("Mesh","SwitchElementTags",v,"API.option")
        elseif key in ("Mesh.IgnorePeriodicity","Mesh.MedImportGroupsOfNodes",
                        "Mesh.PreserveNumberingMsh2")
            # `opt_mesh_ignore_periodicity` stores `(int)val`.
            v=Float64(_geo_signed_gmsh_int_value(v,"API.option"))
        else
            v>0 || throw(ArgumentError(
                "API.option: $key must be positive"))
        end
        OPTIONS[key]=v
        if key in ("Mesh.MeshSizeFactor","Mesh.CharacteristicLengthFactor")
            # One upstream option (`lcFactor`) under two names.
            OPTIONS[key=="Mesh.MeshSizeFactor" ?
                "Mesh.CharacteristicLengthFactor" : "Mesh.MeshSizeFactor"]=v
        end
        if key=="Mesh.TransfiniteTri"
            model=CURRENT[]
            model===nothing || (model.meshing.transfinite_tri=Int(v))
        end
        v
    end
end

_get_physical_groups(dim=-1)=_with_model() do current
    model_physical_groups(current,dim)
end

_get_entities(dim=-1)=_with_model() do current
    model_entities(current,dim)
end

_get_dimension()=_with_model() do current
    model_dimension(current)
end

# Multi-model session state: the session owns an ordered list of model slots
# (duplicate names are permitted, as in Gmsh). `add` always appends a fresh
# model and selects it; `set_current` selects the last slot with a matching
# name (`GModel::findByName` searches from the back); `remove` deletes the
# current slot and selects the slot that takes its position in the list, or
# the last one when it was the last (`GModel::current` keeps its index).
# `get_file_name`/`set_file_name` track the current model's associated file.
function _model_add(name)
    caller="API.model.add"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    return lock(STATE_LOCK) do
        # A model call like any other: a task whose session was reset by
        # another task must not append to (and switch) that session.
        _session_generation_check_locked(caller)
        _slot_capture_locked!()
        slot=_new_slot(name)
        push!(MODEL_SLOTS,slot)
        _slot_load_locked!(slot)
        return nothing
    end
end

function _model_remove(;keep_empty=false)
    return lock(STATE_LOCK) do
        _model_locked()
        index=_current_slot_index_locked()
        index!=0 || throw(ArgumentError(
            "API.model.remove: the current model is not in the model list"))
        _native_lookup_remove_slot_locked!(MODEL_SLOTS[index])
        deleteat!(MODEL_SLOTS,index)
        keep_empty && isempty(MODEL_SLOTS) && push!(MODEL_SLOTS,_new_slot(""))
        if isempty(MODEL_SLOTS)
            _slot_clear_globals_locked!()
        else
            # Gmsh keeps the current index: the model after the removed one
            # becomes current, or the last model when none follows.
            _slot_load_locked!(MODEL_SLOTS[min(index,length(MODEL_SLOTS))])
        end
        return nothing
    end
end

function _model_list()
    return lock(STATE_LOCK) do
        _session_generation_check_locked("API.model.list")
        return String[slot.name for slot in MODEL_SLOTS]
    end
end

function _get_current()
    return lock(STATE_LOCK) do
        _model_locked()
        return MODEL_NAME[]
    end
end

function _set_current(name)
    caller="API.model.set_current"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    return lock(STATE_LOCK) do
        _model_locked()
        target=String(name)
        # `GModel::findByName` returns the last model with the name.
        index=findlast(slot->slot.name==target,MODEL_SLOTS)
        index===nothing && throw(ArgumentError(
            "$caller: unknown model \"$target\""))
        _slot_capture_locked!()
        _slot_load_locked!(MODEL_SLOTS[index])
        return nothing
    end
end

function _get_file_name()
    return lock(STATE_LOCK) do
        _model_locked()
        return MODEL_FILE_NAME[]
    end
end

function _set_file_name(name)
    caller="API.model.set_file_name"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    return lock(STATE_LOCK) do
        _model_locked()
        MODEL_FILE_NAME[]=String(name)
        return nothing
    end
end

# `model.set_visibility_per_window` is the global per-window flag — display
# state only, stored on the current slot so it survives model switches.
function _set_visibility_per_window(value,window_index)
    caller="API.model.set_visibility_per_window"
    flag=_mesh_query_integer(value,caller,"value")
    typemin(Int32)<=flag<=typemax(Int32) || throw(ArgumentError(
        "$caller: value $value is out of range"))
    window=_mesh_query_integer(window_index,caller,"window_index")
    window>=0 || throw(ArgumentError(
        "$caller: window_index must be non-negative"))
    return lock(STATE_LOCK) do
        _model_locked()
        index=_current_slot_index_locked()
        index==0 && throw(ArgumentError(
            "$caller: the current model is not in the model list"))
        MODEL_SLOTS[index].window_visibility[window]=Int32(flag)
        return nothing
    end
end

function _add_discrete_entity(dim,tag=0,boundary=())
    caller="API.model.add_discrete_entity"
    dimension=_mesh_query_integer(dim,caller,"dim")
    (boundary isa AbstractVector || boundary isa Tuple) || throw(ArgumentError(
        "$caller: boundary must be a vector or tuple of entity tags or " *
        "(dimension, tag) pairs"))
    pairs=map(boundary) do entry
        if entry isa Integer
            # Gmsh parity: bare tags refer to entities of dimension dim-1.
            return (dimension-1,Int(entry))
        elseif (entry isa Tuple || entry isa AbstractVector ||
                entry isa Pair) && length(entry)==2
            return (Int(first(entry)),Int(last(entry)))
        end
        throw(ArgumentError(
            "$caller: each boundary entry must be an entity tag or a " *
            "(dimension, tag) pair"))
    end
    return lock(STATE_LOCK) do
        model=_model_locked()
        if dimension==1 && all(entry->entry isa Integer,boundary)
            # `gmsh::model::addDiscreteEntity` keeps `boundary[0]` as the begin
            # Point and `boundary[1]` as the end Point. An entry naming no
            # Point (a negative tag never does) is dropped without error, and
            # so is every further entry. The record keeps the MSH `$Entities`
            # form: begin Point positive, end Point negative.
            known(point)=point>0 && _model_entity_known(model,0,Int(point))
            pairs=NTuple{2,Int}[]
            length(boundary)>=1 && known(boundary[1]) && push!(pairs,(0,Int(boundary[1])))
            length(boundary)>=2 && known(boundary[2]) && push!(pairs,(0,-Int(boundary[2])))
        end
        assigned=add_discrete_entity!(model,dim,tag,pairs)
        Model._native_geo_reserve_tag!(model.meshing.native_geo_kernel,dimension,assigned)
        return assigned
    end
end

# `GModel::getBoundaryTags` of Gmsh 4.15.2. A Curve lists its begin and end
# Points, never signed, and both of them when the Curve is closed; a negative
# Curve tag swaps the two. Surface and Volume tags are taken by magnitude. A
# recursive query on a Surface or Volume returns its Points as a tag-ordered
# set. A Point contributes itself to a recursive query and nothing otherwise,
# and an unknown Point is not an error. The stored records keep their signs
# (see `model_boundary`); only this result drops them.
function _get_boundary(dim_tags,combined=true,oriented=false,recursive=false)
    caller="API.model.get_boundary"
    combined isa Bool || throw(ArgumentError("$caller: combined must be Bool"))
    oriented isa Bool || throw(ArgumentError("$caller: oriented must be Bool"))
    recursive isa Bool || throw(ArgumentError("$caller: recursive must be Bool"))
    return _with_model() do current
        boundaries=Tuple{Int,Int}[]
        for (dimension,signed_tag) in Model._model_topology_dim_tags(dim_tags,caller,current)
            tag=abs(signed_tag)
            if dimension==0
                recursive && _model_entity_known(current,0,tag) && push!(boundaries,(0,tag))
            elseif dimension==1
                for (_,point) in Model._model_direct_boundary(
                        current,1,signed_tag,caller;canonical_orientation=true)
                    push!(boundaries,(0,abs(point)))
                end
            elseif recursive
                points=Int[abs(point) for (_,point) in
                    Model._model_recursive_boundary(current,dimension,tag,caller)]
                for point in sort!(unique!(points))
                    push!(boundaries,(0,point))
                end
            else
                for (child_dimension,child) in Model._model_direct_boundary(
                        current,dimension,tag,caller;canonical_orientation=true)
                    push!(boundaries,(child_dimension,oriented ? child : abs(child)))
                end
            end
        end
        combined ? Model._model_combined_boundary(boundaries) : boundaries
    end
end

_get_adjacencies(dim,tag)=_with_model() do current
    model_adjacencies(current,dim,tag)
end

# `isEntityOrphan` connectivity is the transitive downward boundary closure of
# every entity at the model's highest dimension; embeddings do not connect.
# Classified entities (including implicit primitive or Boolean subentities)
# expand through the classification boundary map; anything else expands through
# explicit model topology, where primitive volumes contribute no children.
function _orphan_boundary_children(model,class,key::Tuple{Int,Int32})
    key[1]==0 && return Int32[]
    if class!==nothing && haskey(class.boundaries,key)
        return class.boundaries[key]
    end
    if haskey(model.discrete,key)
        return Int32[abs(pair[2]) for pair in
            model.discrete[key].boundary if pair[1]==key[1]-1]
    end
    dictionary=_mesh_entity_dictionary(model,key[1])
    haskey(dictionary,Int(key[2])) || return Int32[]
    (key[1]==3 && isempty(dictionary[Int(key[2])])) && return Int32[]
    return Int32[abs(boundary) for (_,boundary) in model_boundary(
        model,[(key[1],Int(key[2]))],false,false,false)]
end

function _is_entity_orphan(dim,tag)
    caller="API.model.is_entity_orphan"
    return lock(STATE_LOCK) do
        model=_model_locked()
        dimension=_mesh_query_integer(dim,caller,"dim")
        dimension in 0:3 || throw(ArgumentError(
            "$caller: dim must be in 0:3"))
        entity=_mesh_query_integer(tag,caller,"tag")
        1<=entity<=typemax(Int32) || throw(ArgumentError(
            "$caller: unknown $(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
        cached=LAST_MESH[]
        class=cached===nothing ? nothing :
              _cached_classification_locked(cached)
        known=_model_entity_known(model,dimension,entity) ||
              (class!==nothing &&
               haskey(class.boundaries,(dimension,Int32(entity))))
        known || throw(ArgumentError(
            "$caller: unknown $(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
        highest=model_dimension(model)
        connected=Set{Tuple{Int,Int32}}()
        queue=Tuple{Int,Int32}[(highest,Int32(top)) for top in
            keys(_mesh_entity_dictionary(model,highest))]
        for (edim,etag) in keys(model.discrete)
            edim==highest && push!(queue,(edim,Int32(etag)))
        end
        if class!==nothing
            for key in keys(class.boundaries)
                key[1]==highest && push!(queue,key)
            end
        end
        while !isempty(queue)
            key=popfirst!(queue)
            key in connected && continue
            push!(connected,key)
            for child in _orphan_boundary_children(model,class,key)
                push!(queue,(key[1]-1,child))
            end
        end
        return !((dimension,Int32(entity)) in connected)
    end
end

_get_bounding_box(dim,tag)=_with_model() do current
    model_bounding_box(current,dim,tag)
end

_get_entities_in_bounding_box(xmin,ymin,zmin,xmax,ymax,zmax,dim=-1)=
    _with_model() do current
        model_entities_in_bounding_box(
            current,xmin,ymin,zmin,xmax,ymax,zmax,dim)
    end

_get_entity_type(dim,tag)=_with_model() do current
    model_entity_type(current,dim,tag)
end

_get_entity_properties(dim,tag)=_with_model() do current
    model_entity_properties(current,dim,tag)
end

_get_value(dim,tag,parametric_coord)=_with_model() do current
    native=_model_native_curve_evaluate(current,dim,tag,parametric_coord,:value)
    native===nothing || return native
    model_value(current,dim,tag,parametric_coord;
        old_ruled_surface=!iszero(OPTIONS["Geometry.OldRuledSurface"]))
end

_get_derivative(dim,tag,parametric_coord)=_with_model() do current
    native=_model_native_curve_evaluate(current,dim,tag,parametric_coord,:derivative)
    native===nothing || return native
    model_derivative(current,dim,tag,parametric_coord;
        old_ruled_surface=!iszero(OPTIONS["Geometry.OldRuledSurface"]))
end

_get_second_derivative(dim,tag,parametric_coord)=_with_model() do current
    native=_model_native_curve_evaluate(current,dim,tag,parametric_coord,:second_derivative)
    native===nothing || return native
    model_second_derivative(current,dim,tag,parametric_coord;
        old_ruled_surface=!iszero(OPTIONS["Geometry.OldRuledSurface"]))
end

_get_curvature(dim,tag,parametric_coord)=_with_model() do current
    native=_model_native_curve_evaluate(current,dim,tag,parametric_coord,:curvature)
    native===nothing || return native
    model_curvature(current,dim,tag,parametric_coord)
end

_get_principal_curvatures(tag,parametric_coord)=_with_model() do current
    model_principal_curvatures(current,tag,parametric_coord)
end

_get_normal(tag,parametric_coord)=_with_model() do current
    model_normal(current,tag,parametric_coord;
        old_ruled_surface=!iszero(OPTIONS["Geometry.OldRuledSurface"]))
end

function _api_model_parametrization(current,dim,tag,coord)
    native=_model_native_curve_parametrization(current,dim,tag,coord)
    native===nothing || return native
    return model_parametrization(current,dim,tag,coord;
        old_ruled_surface=!iszero(OPTIONS["Geometry.OldRuledSurface"]))
end

_get_parametrization(dim,tag,coord)=_with_model() do current
    _api_model_parametrization(current,dim,tag,coord)
end

_get_parametrization_bounds(dim,tag)=_with_model() do current
    model_parametrization_bounds(current,dim,tag)
end

_is_inside(dim,tag,coord,parametric=false)=_with_model() do current
    model_is_inside(current,dim,tag,coord,parametric)
end

_get_closest_point(dim,tag,coord)=_with_model() do current
    model_closest_point(current,dim,tag,coord)
end

_get_distance(dim1,tag1,dim2,tag2)=_with_model() do current
    model_distance(current,dim1,tag1,dim2,tag2)
end

_reparametrize_on_surface(dim,tag,parametric_coord,surface_tag,which=0)=
    _with_model() do current
        model_reparametrize_on_surface(
            current,dim,tag,parametric_coord,surface_tag,which;
            old_ruled_surface=!iszero(OPTIONS["Geometry.OldRuledSurface"]))
    end

_set_visibility(dim_tags,value,recursive=false)=_with_model() do current
    set_entity_visibility!(current,dim_tags,value,recursive)
end

_get_visibility(dim,tag)=_with_model() do current
    model_entity_visibility(current,dim,tag)
end

_set_color(dim_tags,r,g,b,a=255,recursive=false)=_with_model() do current
    set_entity_color!(current,dim_tags,r,g,b,a,recursive)
end

_get_color(dim,tag)=_with_model() do current
    model_entity_color(current,dim,tag)
end

function _set_coordinates(tag,x,y,z)
    return lock(STATE_LOCK) do
        current=_model_locked()
        _,point_tag=Model._model_metadata_entity(current,0,tag,"set_point_coordinates!")
        cached=LAST_MESH[]
        class=cached===nothing ? nothing : _cached_classification_locked(cached)
        position=class===nothing ? nothing : findfirst(==((0,Int32(point_tag))),class.node_entities)
        first_node=position===nothing ? nothing : _cache_node_tag(class.public_tags,position)
        plan=Model._model_point_position_plan(current,point_tag,x,y,z;first_node)
        if position!==nothing
            Model._model_point_position_update!(plan.updates,cached.coords,position,
                "set_point_coordinates!")
            overlay=_high_order_overlay(cached)
            overlay===nothing || Model._model_point_position_update!(plan.updates,
                overlay.coords,position,"set_point_coordinates!")
        end
        Model._model_commit_point_position!(current,plan)
        LAST_MESH_LOCATOR[]=nothing
        LAST_MIXED_MESH_LOCATOR[]=nothing
        return nothing
    end
end

_set_attribute(name,values)=_with_model() do current
    set_model_attribute!(current,name,values)
end

_get_attribute(name)=_with_model() do current
    model_attribute(current,name)
end

_get_attribute_names()=_with_model() do current
    model_attribute_names(current)
end

_remove_attribute(name)=_with_model() do current
    remove_model_attribute!(current,name)
    nothing
end

_get_parent(dim,tag)=_with_model() do current
    model_parent(current,dim,tag)
end

_get_number_of_partitions()=_with_model() do current
    partition=LAST_MESH_PARTITION[]
    (partition===nothing || partition.mesh!==LAST_MESH[]) &&
        return model_number_of_partitions(current)
    return partition.num_partitions
end

_get_partitions(dim,tag)=_with_model() do current
    imported=model_partitions(current,dim,tag)
    partition=LAST_MESH_PARTITION[]
    cached=LAST_MESH[]
    if partition!==nothing && partition.mesh===cached
        class=LAST_MESH_CLASS[]
        (class===nothing || class.mesh!==partition.mesh) && return Int[]
        entity=_mesh_query_integer(tag,"API.model.get_partitions","tag")
        dimension=_mesh_query_integer(dim,"API.model.get_partitions","dim")
        result=Int[]
        for element_tag in _mesh_entity_element_tags(
                class,current,dimension,entity,cached)
            p=Int(partition.element_partitions[element_tag])
            p in result || push!(result,p)
        end
        return sort!(result)
    end
    isempty(imported) || return imported
    # `createNewEntities`/`PartitionMesh` move each owned cell to a
    # same-dimension partition child; the parent's public partition list folds
    # those children back (each child's own `getPartitions` answer). Interface
    # children parent a lower-dimension entity across partitions, so only
    # same-dimension children aggregate onto the parent here. The fold applies
    # when this session produced the cache (`partition` record present) or the
    # model carries partition entities it does not natively number. Imported
    # partitioned MSH4 files are excluded: native keeps the file-declared
    # parents unlabelled (verified against gmsh 4.15.2, 2026-10-26 — parents
    # (0,1),(0,2),(1,11) of partition_ascii4.msh report no partitions while
    # only partition/ghost children carry file membership).
    if cached isa MixedMesh && cached.partition_data!==nothing &&
            (partition!==nothing || model_number_of_partitions(current)==0)
        entity=_mesh_query_integer(tag,"API.model.get_partitions","tag")
        dimension=_mesh_query_integer(dim,"API.model.get_partitions","dim")
        result=Int[]
        for ((child_dim,_),entity_data) in cached.partition_data.entities
            child_dim==dimension || continue
            entity_data.parent==(dimension,entity) || continue
            for part in entity_data.partitions
                Int(part) in result || push!(result,Int(part))
            end
        end
        return sort!(result)
    end
    return imported
end

_get_entity_name(dim,tag)=_with_model() do current
    model_entity_name(current,dim,tag)
end

function _set_entity_name(dim,tag,name)
    name isa AbstractString || throw(ArgumentError(
        "API.model.set_entity_name: name must be a string"))
    return lock(STATE_LOCK) do
        current=_model_locked()
        set_entity_name!(current,dim,tag,name)
        nothing
    end
end

function _remove_entity_name(name)
    name isa AbstractString || throw(ArgumentError(
        "API.model.remove_entity_name: name must be a string"))
    return lock(STATE_LOCK) do
        current=_model_locked()
        remove_entity_name!(current,name)
        nothing
    end
end

_set_tag(dim,tag,new_tag)=_with_model() do current
    before=current.meshing.mesh_authority
    renamed=model_set_tag!(current,dim,tag,new_tag)
    _rename_mesh_entity_locked!(before,Int(dim),Int(tag),Int(renamed))
    nothing
end

function _remove_entities(dim_tags,recursive=false)
    return lock(STATE_LOCK) do
        current=_model_locked()
        remove_entities!(current,dim_tags,recursive)>0 && _drop_removed_entities_locked!()
        nothing
    end
end

_get_physical_groups_entities(dim=-1)=_with_model() do current
    model_physical_groups_entities(current,dim)
end

_get_entities_for_physical_group(dim,tag)=_with_model() do current
    model_entities_for_physical_group(current,dim,tag)
end

_get_entities_for_physical_name(name)=_with_model() do current
    name isa AbstractString || throw(ArgumentError(
        "API.model.get_entities_for_physical_name: name must be a string"))
    model_entities_for_physical_name(current,name)
end

_get_physical_groups_for_entity(dim,tag)=_with_model() do current
    model_physical_groups_for_entity(current,dim,tag)
end

_get_physical_name(dim,tag)=_with_model() do current
    model_physical_name(current,dim,tag)
end

function _set_physical_name(dim,tag,name)
    name isa AbstractString || throw(ArgumentError(
        "API.model.set_physical_name: name must be a string"))
    return lock(STATE_LOCK) do
        current=_model_locked()
        before=model_physical_name(current,dim,tag)
        after=set_physical_name!(current,dim,tag,name)
        after==before || _renew_mesh_groups_locked!()
        nothing
    end
end

function _remove_physical_name(name)
    name isa AbstractString || throw(ArgumentError(
        "API.model.remove_physical_name: name must be a string"))
    return lock(STATE_LOCK) do
        current=_model_locked()
        remove_physical_name!(current,name)>0 && _renew_mesh_groups_locked!()
        nothing
    end
end

function _remove_physical_groups(dim_tags=();geo=false)
    return lock(STATE_LOCK) do
        current=_model_locked()
        kernel=current.meshing.native_geo_kernel
        selected=Model._physical_dim_tags(dim_tags,"API.model.remove_physical_groups")
        if isempty(selected)
            empty!(kernel.pending_physicals)
            empty!(kernel.cleared_physicals)
            if geo
                union!(kernel.cleared_physicals,keys(current.physical))
                return nothing
            end
        else
            for key in selected
                delete!(kernel.pending_physicals,key)
                delete!(kernel.cleared_physicals,key)
            end
        end
        remove_physical_groups!(current,dim_tags)>0 && _renew_mesh_groups_locked!()
        nothing
    end
end

"""Gmsh-style geometry-model, topology, and Physical-group operations for the active [`Tessella.API`](@ref) session."""
module model
import ...Model
using ..API: _with_model, _with_groups, add_point!, add_line!, add_curve_loop!, add_plane_surface!
using ..API: add_bezier_surface!, add_bspline_surface!
using ..API: add_surface_loop!, add_volume!
using ..API: add_box!, add_cylinder!, add_sphere!, add_cone!, boolean_volumes!, embed!, add_physical_group!
using ..API: _remove_volume_entity!
using ..API: _get_physical_groups, _get_physical_groups_entities
using ..API: _get_entities_for_physical_group, _get_entities_for_physical_name
using ..API: _get_physical_groups_for_entity, _get_physical_name
using ..API: _set_physical_name, _remove_physical_name, _remove_physical_groups
using ..API: _get_entities, _get_dimension, _get_boundary, _get_adjacencies,
             _is_entity_orphan
using ..API: _get_bounding_box, _get_entities_in_bounding_box
using ..API: _get_entity_type, _get_entity_properties, _get_parent,
             _get_number_of_partitions, _get_partitions
using ..API: _get_value, _get_derivative, _get_second_derivative, _get_curvature
using ..API: _get_principal_curvatures, _get_normal, _get_parametrization,
             _get_parametrization_bounds, _is_inside, _get_closest_point,
             _get_distance
using ..API: _reparametrize_on_surface
using ..API: _set_visibility, _get_visibility, _set_color, _get_color
using ..API: _set_coordinates, _set_attribute, _get_attribute,
             _get_attribute_names, _remove_attribute
using ..API: _get_entity_name, _set_entity_name, _remove_entity_name, _set_tag
using ..API: _synchronize_native_context
using ..API: _remove_entities
using ..API: _get_current, _set_current, _get_file_name, _set_file_name,
             _model_add, _model_remove, _model_list, _set_visibility_per_window,
             _add_discrete_entity
include("APIOCCShapeRegistry.jl")

function add_point(x,y,z;tag=0,meshSize=1.0)::Int
    lc=try
        Float64(meshSize)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("API.model.add_point: meshSize must be Float64-representable"))
    end
    isfinite(lc) || throw(ArgumentError(
        "API.model.add_point: meshSize must be finite"))
    # Collection constructors infer their generators even with minimal
    # compilation. Keep that inference from traversing session cache and
    # geometry synchronization machinery for every Point expression.
    return Base.inferencebarrier(_with_model)(;invalidate=true,preserve_source_inputs=true,
        synchronize_geometry=true) do m
        # `gmshVertex` keeps the `lc` component verbatim — `lc <= 0` is the
        # unset default (`point_size` reads fall back to 0), matching
        # `model.geo.add_point` and the `Point` statement parser.
        result=add_point!(m,x,y,z;tag=tag,mesh_size=lc>0 ? lc : 1.0)
        lc<=0 && (m.point_size[result]=lc)
        Model._native_geo_kernel_admit_point!(m,result)
        result
    end
end
add_line(a,b;tag=0)=_with_model(invalidate=true,synchronize_geometry=true) do m
    result=add_line!(m,a,b;tag=tag)
    Model._native_geo_kernel_admit_curve!(m,result)
    result
end
add_curve_loop(curves;tag=0)=_with_model(invalidate=true,synchronize_geometry=true) do m
    add_curve_loop!(m,curves;tag=tag)
end
add_plane_surface(loops;tag=0)=_with_model(invalidate=true,synchronize_geometry=true) do m
    add_plane_surface!(m,loops;tag=tag)
end
add_bezier_surface(points,num_points_u;kwargs...)=_with_model(invalidate=true,
    synchronize_geometry=true) do m
    add_bezier_surface!(m,points,num_points_u;kwargs...)
end
add_bspline_surface(points,num_points_u;kwargs...)=_with_model(invalidate=true,
    synchronize_geometry=true) do m
    add_bspline_surface!(m,points,num_points_u;kwargs...)
end
"""Add a connected closed planar-surface shell to the active model."""
add_surface_loop(surfaces;tag=0)=_with_model(invalidate=true,synchronize_geometry=true) do m
    add_surface_loop!(m,surfaces;tag=tag)
end
"""Add a volume from an exterior surface loop and optional cavity loops."""
add_volume(surface_loops;tag=0)=_with_model(invalidate=true,synchronize_geometry=true) do m
    add_volume!(m,surface_loops;tag=tag)
end
add_box(x,y,z,dx,dy,dz;tag=0)=_with_model(invalidate=true,synchronize_geometry=true) do m
    add_box!(m,x,y,z,dx,dy,dz;tag=tag,builtin=true)
end
add_cylinder(x,y,z,dx,dy,dz,r;tag=0)=_with_model(invalidate=true,synchronize_geometry=true) do m
    add_cylinder!(m,x,y,z,dx,dy,dz,r;tag=tag)
end
add_sphere(x,y,z,r;tag=0)=_with_model(invalidate=true,synchronize_geometry=true) do m
    add_sphere!(m,x,y,z,r;tag=tag)
end
add_cone(x,y,z,dx,dy,dz,r1,r2;tag=0)=_with_model(invalidate=true,synchronize_geometry=true) do m
    add_cone!(m,x,y,z,dx,dy,dz,r1,r2;tag=tag)
end
embed(dim,tags,target_dim,target_tag)=_with_model() do m
    embed!(m,dim,tags,target_dim,target_tag)
end
function _boolean(op,a,b; tag=0)
    return _with_model(invalidate=true) do m
        t=boolean_volumes!(m,op,a,b;tag=tag)
        # OCC cut/fuse/common remove object and tool by default.
        _remove_volume_entity!(m,Int(a))
        _remove_volume_entity!(m,Int(b))
        t
    end
end
boolean_difference(a,b; tag=0)=_boolean(:difference,a,b; tag=tag)
boolean_union(a,b; tag=0)=_boolean(:union,a,b; tag=tag)
boolean_intersection(a,b; tag=0)=_boolean(:intersection,a,b; tag=tag)

"""Return an existing entity's name, or an empty string when it is unnamed or missing."""
get_entity_name(dim,tag)=_get_entity_name(dim,tag)

"""
    set_entity_name(dim, tag, name)

Set or replace the name of an existing positive-tag entity. An empty name removes
the current name; a missing entity is unchanged.
"""
set_entity_name(dim,tag,name)=_set_entity_name(dim,tag,name)

"""Remove `name` from every model entity carrying it."""
remove_entity_name(name)=_remove_entity_name(name)

"""
    set_tag(dim, tag, new_tag)

Atomically move an existing entity to an unused positive tag in the same dimension,
including all live model references, its name, visibility, and color.
"""
set_tag(dim,tag,new_tag)=_set_tag(dim,tag,new_tag)

"""
    remove_entities(dim_tags, recursive=false)

Remove ordered positive `(dimension, entity_tag)` pairs when they are not used by a
surviving boundary or embedding owner. With `recursive=true`, also process explicit
boundary entities down to Points. Missing and still-owned entities are unchanged;
removed presentation state is cleaned.
"""
remove_entities(dim_tags,recursive=false)=
    _remove_entities(dim_tags,recursive)

"""
    add_physical_group(dim, tags; tag=0, name="") -> tag

Add a Physical group. `tag=0` — or, as in Gmsh, a negative tag — allocates one
more than the larger of the largest physical tag of dimension `dim` and the
largest tag given to a group through this function or a `.geo` script, as
`gmsh::model::addPhysicalGroup` does: groups read from a mesh file count for
their own dimension only.
"""
add_physical_group(dim,tags;tag=0,name="")=_add_physical_group(dim,tags,tag,name,false)
_gmsh_add_physical_group(dim,tags;tag=-1,name="")=_add_physical_group(dim,tags,tag,name,true)

function _add_physical_group(dim,tags,tag,name,zero_literal)
    return _with_groups() do m
        automatic=tag isa Integer && !(tag isa Bool) && (tag<0 || (!zero_literal && tag==0))
        !automatic && haskey(m.meshing.native_geo_kernel.pending_physicals,(dim,tag)) &&
            throw(ArgumentError("API.model.add_physical_group: Physical($dim,$tag) already exists"))
        if zero_literal && tag isa Integer && !(tag isa Bool) && tag==0
            # The SDK accepts group 0, but its name setter auto-allocates
            # a name tag when given 0. Membership keeps the supplied tag.
            name isa AbstractString || throw(ArgumentError("API.model.add_physical_group: name must be a string"))
            id=add_physical_group!(m,dim,tags;tag=0,_literal_tag=true)
            isempty(name) || Model.set_physical_name!(m,dim,id,name)
            return id
        end
        add_physical_group!(m,dim,tags;tag=automatic ? 0 : tag,name=name)
    end
end

"""Refresh the session geometry context from the current synchronized model."""
synchronize()=_synchronize_native_context()

"""Built-in geometry synchronization for the live model."""
module geo
import ....Model
using ...API: _with_model,_remove_physical_groups
using ...API: _synchronize_native_context,_add_native_geo_point,_add_native_geo_line,
    _add_native_geo_circle_arc,_add_native_geo_curve_loop,_add_native_geo_plane_surface,_native_geo_sweep,
    _native_geo_extrude_boundary_layer,_native_geo_copy,_native_geo_remove,_native_geo_edit
# Gmsh's `addPoint(x, y, z, meshSize=0., tag=-1)` order also works positionally.
add_point(x,y,z,size=0.0,id=-1;meshSize=size,tag=id)=
    _add_native_geo_point(x,y,z;meshSize,tag)
add_line(first,last,id=-1;tag=id)=_add_native_geo_line(first,last;tag)
"""
    add_circle_arc(startTag, centerTag, endTag, tag=-1, nx=0, ny=0, nz=0)

Built-in `geo.addCircleArc`: the arc of `Circle(tag) = {start, center, end}`
(at most π); a nonzero `(nx, ny, nz)` is the plane normal used when the three
Points are collinear. Returns the Curve tag.
"""
add_circle_arc(first,center,last,id=-1,x=0.0,y=0.0,z=0.0;tag=id,nx=x,ny=y,nz=z)=
    _add_native_geo_circle_arc(first,center,last;tag,normal=(nx,ny,nz))
"""Declare an ellipse arc from start to end, with a center and a point on the major axis."""
add_ellipse_arc(first,center,major,last,id=-1,x=0.0,y=0.0,z=0.0;tag=id,nx=x,ny=y,nz=z)=
    _with_model(m->Model._native_geo_kernel_add_control_curve!(m,
        (first,center,major,last),:ellipse,tag,"API.model.geo.add_ellipse_arc";normal=(nx,ny,nz)))
"""Declare a Catmull-Rom spline through the given GEO points. Equal endpoints close the curve."""
add_spline(points,id=-1;tag=id)=_with_model(m->Model._native_geo_kernel_add_control_curve!(
    m,points,:spline,tag,"API.model.geo.add_spline"))
"""Declare a cubic B-spline with the given GEO control points."""
add_bspline(points,id=-1;tag=id)=_with_model(m->Model._native_geo_kernel_add_control_curve!(
    m,points,:bspline,tag,"API.model.geo.add_bspline"))
"""Declare a Bézier curve with the given GEO control points."""
add_bezier(points,id=-1;tag=id)=_with_model(m->Model._native_geo_kernel_add_control_curve!(
    m,points,:bezier,tag,"API.model.geo.add_bezier"))
"""Order signed curves into a closed loop, reversing curves when `reorient` is true."""
add_curve_loop(curves,id=-1,orient=false;tag=id,reorient=orient)=
    _add_native_geo_curve_loop(curves;tag,reorient)
"""Declare one curve loop per closed component. Ignore open chains and reject branches."""
add_curve_loops(curves)=_with_model(m->Model._native_geo_kernel_add_curve_loops!(m,curves))
add_plane_surface(loops,id=-1;tag=id)=_add_native_geo_plane_surface(loops;tag)
"""Fill a three- or four-sided GEO boundary, optionally constrained by a sphere center point."""
add_surface_filling(loops,id=-1,center=-1;tag=id,sphereCenterTag=center)=
    _with_model(m->Model._native_geo_kernel_add_surface!(m,loops,tag;
        filling=true,sphere_center=sphereCenterTag))
"""Declare a shell of signed surfaces. Its tag belongs to the Surface Loop namespace."""
add_surface_loop(surfaces,id=-1;tag=id)=
    _with_model(m->Model._native_geo_kernel_add_surface_loop!(m,surfaces,tag))
"""Declare a volume with an exterior shell followed by any cavity shells."""
add_volume(shells,id=-1;tag=id)=
    _with_model(m->Model._native_geo_kernel_add_volume!(m,shells,tag))
"""Reserve a Physical group now and publish its members at `synchronize()`."""
add_physical_group(dim,tags,id=-1,label="";tag=id,name=label)=
    _with_model(m->Model._native_geo_kernel_add_physical!(m,dim,tags,tag,name))
"""Remove selected Physical groups or clear the built-in declarations when empty."""
remove_physical_groups(dim_tags=())=_remove_physical_groups(dim_tags;geo=true)
"""Return the current built-in tag counter. Dimensions -2 and -1 denote surface and curve loops."""
get_max_tag(dim)=_with_model(m->Model._native_geo_counter(m,dim))
"""Set the tag counter used by the next automatic built-in entity declaration."""
set_max_tag(dim,value::Integer)=_with_model(m->Model._native_geo_counter(m,dim,value))
"""Duplicate built-in points, curves and surfaces. Publish the copies at `synchronize()`."""
copy(dim_tags)=_native_geo_copy(dim_tags)
"""Remove built-in entities that bound nothing else, with `recursive` also their boundary."""
remove(dim_tags,recursive=false)=_native_geo_remove(dim_tags,recursive)
"""Merge coincident built-in points, curves and surfaces."""
remove_all_duplicates()=_native_geo_edit(Model.coherence!)
synchronize()=_synchronize_native_context()
"""
    extrude(dimTags, dx, dy, dz; numElements=[], heights=[], recombine=false)

Built-in `geo.extrude`: translate-extrude the entities and return Gmsh's
`outDimTags` (`[top, body, laterals...]` per input). `numElements`/`heights`
attach structured layers.
"""
extrude(dimTags,dx,dy,dz;numElements=Int[],heights=Float64[],recombine=false)=
    _native_geo_sweep(:translate,dimTags,(dx,dy,dz);numElements,heights,
        recombine,caller="API.model.geo.extrude")
"""
    revolve(dimTags, x, y, z, ax, ay, az, angle; numElements=[], heights=[], recombine=false)

Built-in `geo.revolve` about the axis through `(x,y,z)` with direction
`(ax,ay,az)`; returns `outDimTags`.
"""
revolve(dimTags,x,y,z,ax,ay,az,angle;numElements=Int[],heights=Float64[],recombine=false)=
    _native_geo_sweep(:rotate,dimTags,(x,y,z,ax,ay,az,angle);numElements,heights,
        recombine,caller="API.model.geo.revolve")
"""
    twist(dimTags, x, y, z, dx, dy, dz, ax, ay, az, angle; numElements=[], heights=[], recombine=false)

Built-in `geo.twist`: translate by `(dx,dy,dz)` while rotating about the axis
through `(x,y,z)`; returns `outDimTags`.
"""
twist(dimTags,x,y,z,dx,dy,dz,ax,ay,az,angle;numElements=Int[],heights=Float64[],
      recombine=false)=
    _native_geo_sweep(:twist,dimTags,(x,y,z,dx,dy,dz,ax,ay,az,angle);numElements,
        heights,recombine,caller="API.model.geo.twist")
"""
    extrude_boundary_layer(dimTags, numElements=[1], heights=[], recombine=false,
                           second=false, viewIndex=-1)

Built-in `geo.extrudeBoundaryLayer`: extrude along the smoothed boundary
normals; `heights` are the cumulative layer thicknesses.
"""
extrude_boundary_layer(dimTags,numElements=[1],heights=Float64[],recombine=false,
                       second=false,viewIndex=-1)=
    _native_geo_extrude_boundary_layer(dimTags,numElements,heights,recombine,
        second,viewIndex)
module mesh
using ....API: _set_native_geo_transfinite_curve,_native_geo_mesh_attribute,
    _native_geo_set_size
using ....Model
set_transfinite_curve(tag,num_nodes,mesh_type="Progression",coef=1.0)=
    _set_native_geo_transfinite_curve(tag,num_nodes,mesh_type,coef)
"Built-in `geo.mesh.setTransfiniteSurface`."
set_transfinite_surface(tag,arrangement="Left",cornerTags=Int[])=
    _native_geo_mesh_attribute(m->Model.set_transfinite_surface!(m,tag,arrangement,cornerTags))
"Built-in `geo.mesh.setTransfiniteVolume`."
set_transfinite_volume(tag,cornerTags=Int[])=
    _native_geo_mesh_attribute(m->Model.set_transfinite_volume!(m,tag,cornerTags))
"Built-in `geo.mesh.setRecombine`."
set_recombine(dim,tag,angle=45.0)=
    _native_geo_mesh_attribute(m->Model.set_recombine!(m,dim,tag,angle))
"Built-in `geo.mesh.setSmoothing`."
set_smoothing(dim,tag,val)=
    _native_geo_mesh_attribute(m->Model.set_smoothing!(m,dim,tag,val))
"Built-in `geo.mesh.setReverse`."
set_reverse(dim,tag,val=true)=
    _native_geo_mesh_attribute(m->Model.set_reverse!(m,dim,tag,val))
"""Select a meshing algorithm for a built-in surface."""
set_algorithm(dim,tag,val)=_native_geo_mesh_attribute(m->Model.set_algorithm!(m,dim,tag,val))
"""Control extension of boundary mesh sizes on a built-in surface."""
set_size_from_boundary(dim,tag,val)=
    _native_geo_mesh_attribute(m->Model.set_size_from_boundary!(m,dim,tag,val))
"Built-in `geo.mesh.setSize` on Points not yet synchronized."
set_size(dimTags,size)=_native_geo_set_size(dimTags,size)
end
end

"""Return detached, sorted native model `(dimension, tag)` pairs."""
get_entities(dim=-1)=_get_entities(dim)

"""Return the greatest model-entity dimension, or `-1` for an empty model."""
get_dimension()=_get_dimension()

"""Return the name of the session's current model."""
get_current()=_get_current()

"""
    add(name)

Append a new empty model named `name` to the session's model list and make it
current, matching Gmsh's `model.add`. The previously current model keeps its
geometry, mesh, and visibility state; duplicate names are permitted.
"""
add(name)=_model_add(name)

"""
Remove the session's current model from the model list. As in Gmsh, the model
that followed it in the list becomes current, or the last model when it was
the last one. Removing the final model leaves the session model-less until
`add` is called.
"""
remove()=_model_remove()

"""Return the session's model names in insertion order."""
list()=_model_list()

"""
    set_current(name)

Make the model named `name` current; with duplicate names, the last one, as
Gmsh's `GModel::findByName` does. Its geometry, mesh cache, and element
visibility state are restored exactly as it was left; unknown names throw.
"""
set_current(name)=_set_current(name)

"""Return the file name associated with the current model, or `""` when unset."""
get_file_name()=_get_file_name()

"""Associate `name` with the current model as its file name."""
set_file_name(name)=_set_file_name(name)

"""
    set_visibility_per_window(value, window_index=0)

Store the global display visibility flag for window `window_index`, matching
Gmsh's `model.setVisibilityPerWindow`. This is display state only — there is no
corresponding getter.
"""
set_visibility_per_window(value,window_index=0)=
    _set_visibility_per_window(value,window_index)

"""
    add_discrete_entity(dim, tag=0, boundary=[]) -> tag

Create a parametrization-free entity of dimension `dim`, matching Gmsh's
`model.addDiscreteEntity`. `tag=0` allocates the next tag in `dim`; `boundary`
lists the declared boundary entities used by topology queries. Signed Curve and
Surface boundary tags retain their incidence orientation. A Curve takes its
begin Point from `boundary[1]` and its end Point from `boundary[2]`; as in Gmsh
4.15.2 an entry that names no Point (any negative tag) is dropped, so
`add_discrete_entity(1, 41, [1, -3])` bounds the Curve by Point 1 alone.
Nodes and elements are attached with `mesh.add_nodes`, `mesh.add_elements`, or
`mesh.add_elements_by_type`.
"""
add_discrete_entity(dim,tag=0,boundary=[])=_add_discrete_entity(dim,tag,boundary)

"""
Return explicit entity boundaries. `combined` cancels even incidences, `oriented`
retains signed Curve and Surface tags, and `recursive` returns the Point closure.
As in Gmsh 4.15.2, Point tags are never signed: a Curve lists its begin Point
and then its end Point (swapped for a negative Curve tag, and both listed for a
closed Curve), and a recursive query on a Surface or Volume lists its Points in
tag order. Primitive and Boolean Volume boundaries are unavailable because their
Surface Loop topology is implicit.
"""
get_boundary(dim_tags,combined=true,oriented=false,recursive=false)=
    _get_boundary(dim_tags,combined,oriented,recursive)

"""
Return detached upward and downward topology-only adjacency tags. Downward queries
for primitive and Boolean Volumes are unavailable because their Surface Loop
topology is implicit.
"""
get_adjacencies(dim,tag)=_get_adjacencies(dim,tag)

"""
    is_entity_orphan(dim, tag) -> Bool

Return `true` when the entity is not connected to any entity of the model's
highest dimension, matching Gmsh 4.15.2's `isEntityOrphan`: connectivity is the
transitive downward boundary closure of every highest-dimension entity, and
mesh embeddings do not connect. Implicit primitive or Boolean boundary entities
resolve through the mesh classification snapshot. Unknown entities fail
explicitly.
"""
is_entity_orphan(dim,tag)=_is_entity_orphan(dim,tag)

"""Return one entity's analytical bounding box; `(-1,-1)` selects the whole model."""
get_bounding_box(dim,tag)=_get_bounding_box(dim,tag)

"""
Return detached, sorted entities whose complete analytical bounding box is inside
the supplied finite box. `dim=-1` selects all dimensions.
"""
get_entities_in_bounding_box(xmin,ymin,zmin,xmax,ymax,zmax,dim=-1)=
    _get_entities_in_bounding_box(xmin,ymin,zmin,xmax,ymax,zmax,dim)

"""Return the native type of an existing Point, Line, Plane, or Volume entity."""
get_entity_type(dim,tag)=_get_entity_type(dim,tag)

"""Gmsh-compatible synonym for [`get_entity_type`](@ref)."""
get_type(dim,tag)=_get_entity_type(dim,tag)

"""
Return detached native entity-property vectors. Plane reals are `[a,b,c,d]` for
the unit-normal equation `a*x+b*y+c*z=d`; other visible native types return empty
vectors.
"""
get_entity_properties(dim,tag)=_get_entity_properties(dim,tag)

"""Evaluate an explicit Point, straight Line, or Plane parametrization."""
get_value(dim,tag,parametric_coord)=_get_value(dim,tag,parametric_coord)

"""Evaluate first derivatives for an explicit straight Line or Plane."""
get_derivative(dim,tag,parametric_coord)=
    _get_derivative(dim,tag,parametric_coord)

"""Evaluate second derivatives for an explicit straight Line or Plane."""
get_second_derivative(dim,tag,parametric_coord)=
    _get_second_derivative(dim,tag,parametric_coord)

"""Return zero curvature values for an explicit straight Line or Plane."""
get_curvature(dim,tag,parametric_coord)=
    _get_curvature(dim,tag,parametric_coord)

"""Return zero principal curvatures and tangent directions for an explicit Plane."""
get_principal_curvatures(tag,parametric_coord)=
    _get_principal_curvatures(tag,parametric_coord)

"""Return exterior-loop-oriented unit normals for an explicit Plane."""
get_normal(tag,parametric_coord)=_get_normal(tag,parametric_coord)

"""Return orthogonal native parameters for concatenated 3-D coordinates."""
get_parametrization(dim,tag,coord)=_get_parametrization(dim,tag,coord)

"""Return detached native parametric lower and upper bounds."""
get_parametrization_bounds(dim,tag)=
    _get_parametrization_bounds(dim,tag)

"""Count physical or parametric points inside an explicit native entity."""
is_inside(dim,tag,coord,parametric=false)=
    _is_inside(dim,tag,coord,parametric)

"""Project concatenated 3-D coordinates onto an explicit Line or Plane."""
get_closest_point(dim,tag,coord)=_get_closest_point(dim,tag,coord)

"""
Return `(distance, point1, point2)` — the minimum Euclidean distance between
two entities and one attaining point on each, matching
`gmsh.model.getDistance`.
"""
get_distance(dim1,tag1,dim2,tag2)=_get_distance(dim1,tag1,dim2,tag2)

"""Map Point or straight-Line parameters into an explicit Plane's parameters."""
reparametrize_on_surface(dim,tag,parametric_coord,surface_tag,which=0)=
    _reparametrize_on_surface(dim,tag,parametric_coord,surface_tag,which)

"""Set an `Int32` visibility value on existing native entities."""
set_visibility(dim_tags,value,recursive=false)=
    _set_visibility(dim_tags,value,recursive)

"""Return an existing native entity's visibility, which defaults to `1`."""
get_visibility(dim,tag)=_get_visibility(dim,tag)

"""Set an RGBA color on existing entities, optionally including their boundaries."""
set_color(dim_tags,r,g,b,a=255,recursive=false)=
    _set_color(dim_tags,r,g,b,a,recursive)

"""Return an existing entity's RGBA color, defaulting to `(0,0,255,0)`."""
get_color(dim,tag)=_get_color(dim,tag)

"""Replace an explicit Point's finite coordinates and its classified mesh node; preserve cells."""
set_coordinates(tag,x,y,z)=_set_coordinates(tag,x,y,z)

"""Set detached string values for a global model attribute."""
set_attribute(name,values)=_set_attribute(name,values)

"""Return a detached model-attribute value list, or an empty list if absent."""
get_attribute(name)=_get_attribute(name)

"""Return model-attribute names in deterministic lexical order."""
get_attribute_names()=_get_attribute_names()

"""Remove a model attribute; a missing name is unchanged."""
remove_attribute(name)=_remove_attribute(name)

"""Return `(-1,-1)`, the partition-parent sentinel, for an existing native entity."""
get_parent(dim,tag)=_get_parent(dim,tag)

"""Return zero because the native geometry model does not own mesh partitions."""
get_number_of_partitions()=_get_number_of_partitions()

"""Return an empty detached partition-membership list for an existing native entity."""
get_partitions(dim,tag)=_get_partitions(dim,tag)

"""Return detached, sorted Physical `(dimension, tag)` pairs; `dim=-1` selects all."""
get_physical_groups(dim=-1)=_get_physical_groups(dim)

"""Return sorted Physical groups and detached `(dimension, entity_tag)` memberships."""
get_physical_groups_entities(dim=-1)=_get_physical_groups_entities(dim)

"""Return detached, sorted entity tags for one existing Physical group."""
get_entities_for_physical_group(dim,tag)=
    _get_entities_for_physical_group(dim,tag)

"""Return detached, sorted entities belonging to groups with the given Physical name."""
get_entities_for_physical_name(name)=_get_entities_for_physical_name(name)

"""Return sorted Physical tags containing one existing geometry entity."""
get_physical_groups_for_entity(dim,tag)=
    _get_physical_groups_for_entity(dim,tag)

"""Return a Physical name, or `""` for an unnamed or missing positive group tag."""
get_physical_name(dim,tag)=_get_physical_name(dim,tag)

"""
Assign a name to an unnamed Physical group. Existing, empty, duplicate, and missing
assignments are no-ops; remove the current name before assigning a replacement.
"""
set_physical_name(dim,tag,name)=_set_physical_name(dim,tag,name)

"""Remove a Physical name from every dimension without removing its groups."""
remove_physical_name(name)=_remove_physical_name(name)

"""Remove selected Physical groups, or every group when `dim_tags` is empty."""
remove_physical_groups(dim_tags=())=_remove_physical_groups(dim_tags)
end

# Project `mesh` onto `entity` through `model_to_mixed` and invert the emitted
# block connectivity back into per-cache-cell entity tags. A projection failure
# never fails generation: the record simply stays absent and entity-filtered
# queries keep their explicit blocker.
@inline function _api_support_face(a::Int32,b::Int32,c::Int32)
    a>b && ((a,b)=(b,a))
    b>c && ((b,c)=(c,b))
    a>b && ((a,b)=(b,a))
    return (a,b,c)
end

@inline function _api_support_quad(a::Int32,b::Int32,c::Int32,d::Int32)
    a>b && ((a,b)=(b,a))
    c>d && ((c,d)=(d,c))
    a>c && ((a,c)=(c,a))
    b>d && ((b,d)=(d,b))
    b>c && ((b,c)=(c,b))
    return (a,b,c,d)
end

@inline function _api_support_edges(family::Symbol)
    family===:lin && return ((0,1),)
    family===:tri && return Elements._TRI_EDGES
    family===:qua && return Elements._QUA_EDGES
    family===:tet && return Elements._TET_EDGES
    family===:hex && return Elements._HEX_EDGES
    family===:pri && return Elements._PRI_EDGES
    family===:pyr && return Elements._PYR_EDGES
    # type-140 trihedron: quad perimeter (0,1),(1,2),(2,3),(3,0) plus the
    # (1,3) collapse diagonal — `MTrihedron::getNumEdges` = 5.
    family===:trih && return ((0,1),(1,2),(2,3),(3,0),(1,3))
    return ()
end

@inline function _api_support_faces(family::Symbol)
    family===:tri && return ((1,2,3),)
    family===:tet && return ((1,2,3),(1,2,4),(1,3,4),(2,3,4))
    family===:pri && return ((1,2,3),(4,5,6))
    family===:pyr && return ((1,2,5),(2,3,5),(3,4,5),(4,1,5))
    return ()
end

@inline function _api_support_quads(family::Symbol)
    family===:qua && return ((1,2,3,4),)
    family===:hex && return ((1,2,3,4),(5,6,7,8),(1,2,6,5),
                           (2,3,7,6),(3,4,8,7),(4,1,5,8))
    family===:pri && return ((1,2,5,4),(2,3,6,5),(3,1,4,6))
    family===:pyr && return ((1,2,3,4),)
    return ()
end

# A lower-dimensional actual cell certifies a stronger support than an
# incident higher-dimensional cell. Same-dimension ties remain unresolved
# until all lower-dimensional cells have been visited.
# Nearly every call finds either no entry or the entry it would write (an edge
# of a cell is shared by the cells around it), so the table is probed once:
# `get!` returns what is stored or stores `owner`. A key that was absent
# cannot be in `conflicts`, which only ever holds keys of the table.
function _api_support_insert!(owners::Dict{K,Tuple{Int,Int32}},
                              conflicts::Set{K},key::K,owner) where K
    candidate=(Int(owner[1]),Int32(owner[2]))
    previous=get!(owners,key,candidate)
    if candidate[1]<previous[1]
        owners[key]=candidate
        isempty(conflicts) || delete!(conflicts,key)
    elseif candidate[1]==previous[1] && candidate!=previous
        push!(conflicts,key)
    end
    return nothing
end

function _api_support_cells!(edges,edge_conflicts,faces,face_conflicts,quads,quad_conflicts,
                             msh::Int,cells,owners)
    family=msh_family(msh)
    dimension=msh_dimension(msh)
    dimension==0 && return nothing
    length(owners)==size(cells,2) || throw(ArgumentError(
        "API mesh classification: cell support ownership is incomplete"))
    for column in axes(cells,2)
        owner=(dimension,owners[column])
        for (i,j) in _api_support_edges(family)
            key=minmax(cells[i+1,column],cells[j+1,column])
            _api_support_insert!(edges,edge_conflicts,key,owner)
        end
        if family===:tri
            key=_api_support_face(cells[1,column],cells[2,column],cells[3,column])
            _api_support_insert!(faces,face_conflicts,key,owner)
        elseif family===:qua
            key=_api_support_quad(cells[1,column],cells[2,column],cells[3,column],cells[4,column])
            _api_support_insert!(quads,quad_conflicts,key,owner)
        end
    end
    return nothing
end

# The edges of tetrahedra that all have one owner, into an empty support
# table: every edge once (bucketed by its smaller vertex, a stamp per bucket),
# rather than six hashed probes per cell. The table's content is the one
# `_api_support_cells!` builds; its slot order differs, and support tables
# are only probed by key or merged key by key into other support tables.
function _api_support_uniform_tets!(edges::Dict{NTuple{2,Int32},Tuple{Int,Int32}},
                                    tets::AbstractMatrix{<:Integer},owner::Tuple{Int,Int32},nodes::Int)
    isempty(edges) || throw(ArgumentError("API mesh classification: the tetrahedron supports go first"))
    first=zeros(Int,nodes+1)
    @inbounds for column in axes(tets,2),(i,j) in Elements._TET_EDGES
        a,b=minmax(tets[i+1,column],tets[j+1,column])
        first[Int(a)]+=1
    end
    total=0
    @inbounds for v in 1:nodes
        c=first[v];first[v]=total;total+=c
    end
    first[nodes+1]=total
    other=Vector{Int32}(undef,total);at=copy(first)
    @inbounds for column in axes(tets,2),(i,j) in Elements._TET_EDGES
        a,b=minmax(tets[i+1,column],tets[j+1,column])
        at[Int(a)]+=1;other[at[Int(a)]]=Int32(b)
    end
    stamp=zeros(Int32,nodes)
    # Count the distinct edges first: the table is sized once, exactly.
    distinct=0
    @inbounds for a in 1:nodes,k in first[a]+1:first[a+1]
        b=other[k]
        stamp[b]==a && continue
        stamp[b]=Int32(a);distinct+=1
    end
    fill!(stamp,Int32(0))
    sizehint!(edges,distinct)
    @inbounds for a in 1:nodes,k in first[a]+1:first[a+1]
        b=other[k]
        stamp[b]==a && continue
        stamp[b]=Int32(a)
        edges[(Int32(a),b)]=owner
    end
    return edges
end

function _api_check_support_conflicts(edges,faces,quads)
    (isempty(edges) && isempty(faces) && isempty(quads)) || throw(ArgumentError(
        "API mesh classification: an actual primary support has ambiguous " *
        "entity ownership; a classified lower-dimensional cell is required"))
    return nothing
end

function _api_projected_support_entities(mesh::MixedMesh)
    edges=Dict{NTuple{2,Int32},Tuple{Int,Int32}}()
    faces=Dict{NTuple{3,Int32},Tuple{Int,Int32}}()
    quads=Dict{NTuple{4,Int32},Tuple{Int,Int32}}()
    edge_conflicts=Set{NTuple{2,Int32}}()
    face_conflicts=Set{NTuple{3,Int32}}()
    quad_conflicts=Set{NTuple{4,Int32}}()
    edge_capacity=0;face_capacity=0;quad_capacity=0
    for block in mesh.blocks
        family=msh_family(block.msh)
        edge_capacity+=length(_api_support_edges(family))*size(block.nodes,2)
        family===:tri && (face_capacity+=size(block.nodes,2))
        family===:qua && (quad_capacity+=size(block.nodes,2))
    end
    sizehint!(edges,edge_capacity);sizehint!(faces,face_capacity)
    sizehint!(quads,quad_capacity)
    for (index,block) in enumerate(mesh.blocks)
        _api_support_cells!(edges,edge_conflicts,faces,face_conflicts,quads,quad_conflicts,
            Int(block.msh),block.nodes,mesh.entity_data.block_entities[index])
    end
    _api_check_support_conflicts(edge_conflicts,face_conflicts,quad_conflicts)
    return edges,faces,quads
end

function _api_mesh_support_entities(mesh::Mesh,segs,tris,tets)
    edges=Dict{NTuple{2,Int32},Tuple{Int,Int32}}()
    faces=Dict{NTuple{3,Int32},Tuple{Int,Int32}}()
    quads=Dict{NTuple{4,Int32},Tuple{Int,Int32}}()
    edge_conflicts=Set{NTuple{2,Int32}}()
    face_conflicts=Set{NTuple{3,Int32}}()
    quad_conflicts=Set{NTuple{4,Int32}}()
    sizehint!(edges,nsegs(mesh)+3ntris(mesh)+6ntets(mesh))
    sizehint!(faces,ntris(mesh))
    for (msh,cells,owners) in ((1,mesh.segs,segs),(2,mesh.tris,tris),(4,mesh.tets,tets))
        _api_support_cells!(edges,edge_conflicts,faces,face_conflicts,quads,quad_conflicts,msh,cells,owners)
    end
    _api_check_support_conflicts(edge_conflicts,face_conflicts,quad_conflicts)
    return edges,faces,quads
end

# Remapping uses primary node identities only. Filtering removes supports
# whose actual primary cell no longer survives a selection or compaction.
function _api_remap_support_entities(class,mesh,primary_map=nothing)
    edges_unbuilt=_support_unbuilt(class.edge_entities)
    !edges_unbuilt && isempty(class.edge_entities) && isempty(class.face_entities) &&
        isempty(class.quad_entities) &&
        return class.edge_entities,class.face_entities,class.quad_entities
    face_keys=Set{NTuple{3,Int32}}()
    quad_keys=Set{NTuple{4,Int32}}()
    face_capacity=0;quad_capacity=0
    for (msh,cells,_) in _cache_native_blocks(mesh)
        family=msh_family(msh)
        face_capacity+=length(_api_support_faces(family))*size(cells,2)
        quad_capacity+=length(_api_support_quads(family))*size(cells,2)
    end
    sizehint!(face_keys,face_capacity)
    sizehint!(quad_keys,quad_capacity)
    for (msh,cells,_) in _cache_native_blocks(mesh)
        family=msh_family(msh)
        for column in axes(cells,2)
            for (i,j,k) in _api_support_faces(family)
                push!(face_keys,_api_support_face(cells[i,column],cells[j,column],cells[k,column]))
            end
            for (i,j,k,l) in _api_support_quads(family)
                push!(quad_keys,_api_support_quad(cells[i,column],cells[j,column],cells[k,column],cells[l,column]))
            end
        end
    end
    faces=Dict{NTuple{3,Int32},Tuple{Int,Int32}}()
    quads=Dict{NTuple{4,Int32},Tuple{Int,Int32}}()
    face_conflicts=Set{NTuple{3,Int32}}()
    quad_conflicts=Set{NTuple{4,Int32}}()
    sizehint!(faces,min(length(face_keys),length(class.face_entities)))
    sizehint!(quads,min(length(quad_keys),length(class.quad_entities)))
    # An edge table not yet built stays unbuilt: its remap runs when it is read.
    edges=edges_unbuilt ?
        _LazySupportTable(_RemapEdgeBuild(class.edge_entities,mesh,primary_map)) :
        _api_remap_edge_supports(class.edge_entities,mesh,primary_map)
    for (key,owner) in class.face_entities
        a,b,c=primary_map===nothing ? key :
            (primary_map[key[1]],primary_map[key[2]],primary_map[key[3]])
        (a==0 || b==0 || c==0 || a==b || a==c || b==c) && continue
        mapped=_api_support_face(Int32(a),Int32(b),Int32(c))
        mapped in face_keys || continue
        _api_support_insert!(faces,face_conflicts,mapped,owner)
    end
    for (key,owner) in class.quad_entities
        a,b,c,d=primary_map===nothing ? key :
            (primary_map[key[1]],primary_map[key[2]],primary_map[key[3]],primary_map[key[4]])
        (a==0 || b==0 || c==0 || d==0) && continue
        mapped=_api_support_quad(Int32(a),Int32(b),Int32(c),Int32(d))
        (mapped[1]==mapped[2] || mapped[2]==mapped[3] || mapped[3]==mapped[4]) && continue
        mapped in quad_keys || continue
        _api_support_insert!(quads,quad_conflicts,mapped,owner)
    end
    _api_check_support_conflicts(Set{NTuple{2,Int32}}(),face_conflicts,quad_conflicts)
    return edges,faces,quads
end

# The edge part of `_api_remap_support_entities`.
function _api_remap_edge_supports(table,mesh,primary_map)
    edge_keys=Set{NTuple{2,Int32}}()
    edge_capacity=0
    for (msh,cells,_) in _cache_native_blocks(mesh)
        edge_capacity+=length(_api_support_edges(msh_family(msh)))*size(cells,2)
    end
    sizehint!(edge_keys,edge_capacity)
    for (msh,cells,_) in _cache_native_blocks(mesh)
        family=msh_family(msh)
        for column in axes(cells,2)
            for (i,j) in _api_support_edges(family)
                push!(edge_keys,minmax(cells[i+1,column],cells[j+1,column]))
            end
        end
    end
    edges=Dict{NTuple{2,Int32},Tuple{Int,Int32}}()
    edge_conflicts=Set{NTuple{2,Int32}}()
    sizehint!(edges,min(length(edge_keys),length(table)))
    for (key,owner) in table
        a,b=primary_map===nothing ? key : (primary_map[key[1]],primary_map[key[2]])
        (a==0 || b==0 || a==b) && continue
        mapped=minmax(Int32(a),Int32(b))
        mapped in edge_keys || continue
        _api_support_insert!(edges,edge_conflicts,mapped,owner)
    end
    _api_check_support_conflicts(edge_conflicts,(),())
    return edges
end

struct _RemapEdgeBuild
    table::_LazySupportTable
    mesh::Any
    primary_map::Any
end
(build::_RemapEdgeBuild)()=_api_remap_edge_supports(build.table,build.mesh,build.primary_map)

# The edge table of merged classified parts: part `i`'s edges through
# `remaps[i]`, inserted part by part. Unbuilt when a part's table is.
function _merge_edge_tables(tables,remaps)
    edges=Dict{NTuple{2,Int32},Tuple{Int,Int32}}()
    conflicts=Set{NTuple{2,Int32}}()
    capacity=0
    for table in tables
        capacity=Base.checked_add(capacity,length(table))
    end
    sizehint!(edges,capacity)
    for (table,remap) in zip(tables,remaps)
        for (key,owner) in table
            _api_support_insert!(edges,conflicts,minmax(remap[key[1]],remap[key[2]]),owner)
        end
    end
    _api_check_support_conflicts(conflicts,(),())
    return edges
end

struct _MergedEdgeBuild
    tables::Vector{Any}
    remaps::Vector{Any}
end
(build::_MergedEdgeBuild)()=_merge_edge_tables(build.tables,build.remaps)

function _merged_edge_supports(tables::Vector{Any},remaps::Vector{Any})
    for table in tables
        _support_unbuilt(table) && return _LazySupportTable(_MergedEdgeBuild(tables,remaps))
    end
    return _merge_edge_tables(tables,remaps)
end

function _api_rebind_class(class,mesh::Mesh;
        node_entities=class.node_entities,seg_entities=class.seg_entities,
        tri_entities=class.tri_entities,tet_entities=class.tet_entities,
        primary_map=nothing,selections=nothing,node_parametric=nothing)
    edges,faces,quads=primary_map===nothing && selections===nothing ?
        (class.edge_entities,class.face_entities,class.quad_entities) :
        _api_remap_support_entities(class,mesh,primary_map)
    cells=Dict{Int,Vector{Int32}}(1=>seg_entities,2=>tri_entities,4=>tet_entities)
    parameters=node_parametric===nothing ?
        _relocation_rebind_parameters(class,mesh,primary_map) : node_parametric
    return _MeshClassification(mesh,class.entity,class.entities,node_entities,
        class.boundaries,seg_entities,tri_entities,tet_entities,cells,
        _native_rebind_public_tags(class,mesh;primary_map,selections),edges,faces,quads,
        parameters,_relocation_rebind_mid_parameters(class,primary_map))
end

function _classify_cached_mesh(m::GeoModel,mesh::Mesh,dim::Int,tag::Int,
                               cache::Mesh;_extrude_scope=nothing,_mesh_input=nothing)
    classified=try
        dim==2 ? model_to_mixed(m,mesh,tag;_extrude_scope=_extrude_scope) :
                 model_to_mixed(m,mesh,dim,tag;_extrude_scope=_extrude_scope,_mesh_input)
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
    data=classified.entity_data
    data===nothing && return nothing
    length(data.node_entities)==nnodes(mesh) || return nothing
    boundaries=Dict{Tuple{Int,Int32},Vector{Int32}}()
    for (key,entity) in pairs(data.entities)
        boundaries[(key[1],key[2])]=
            Int32[abs(boundary) for boundary in entity.boundaries]
    end
    owner=Dict{NTuple{4,Int32},Int32}()
    owner_capacity=0
    for block in classified.blocks
        owner_capacity=Base.checked_add(owner_capacity,size(block.nodes,2))
    end
    sizehint!(owner,owner_capacity)
    for (block_index,block) in enumerate(classified.blocks)
        block_entities=data.block_entities[block_index]
        for column in axes(block.nodes,2)
            connectivity=sort!(Int32.(vec(block.nodes[:,column])))
            padded=ntuple(
                slot->slot<=length(connectivity) ? connectivity[slot] :
                    Int32(0),4)
            haskey(owner,padded) && return nothing
            owner[padded]=block_entities[column]
        end
    end
    function cell_entities(cells::AbstractMatrix{Int32})
        result=Vector{Int32}(undef,size(cells,2))
        for column in axes(cells,2)
            connectivity=sort!(Int32.(vec(cells[:,column])))
            padded=ntuple(
                slot->slot<=length(connectivity) ? connectivity[slot] :
                    Int32(0),4)
            value=get(owner,padded,Int32(0))
            value==0 && return nothing
            result[column]=value
        end
        return result
    end
    seg_entities=cell_entities(mesh.segs)
    tri_entities=cell_entities(mesh.tris)
    tet_entities=cell_entities(mesh.tets)
    (seg_entities===nothing || tri_entities===nothing ||
     tet_entities===nothing) && return nothing
    edges,faces,quads=_api_projected_support_entities(classified)
    return _MeshClassification(
        cache,(dim,Int32(tag)),[(dim,Int32(tag))],copy(data.node_entities),
        boundaries,seg_entities,tri_entities,tet_entities,
        Dict{Int,Vector{Int32}}(1=>seg_entities,2=>tri_entities,4=>tet_entities),
        nothing,edges,faces,quads,
        _relocation_legacy_parameters(m,cache,data.node_entities,data.node_parametric))
end

# Classification certifies positive volumes even when the published cache
# intentionally contains reversed tetrahedra. Preserve node/cell identities,
# tags and source winding while orienting only this detached projection copy.
function _classification_skeleton(mesh::Mesh,reversed::Bool)
    (reversed && ntets(mesh)>0) || return mesh
    tets=Matrix{Int32}(mesh.tets)
    @inbounds for cell in axes(tets,2)
        if orient3(node(mesh,tets[1,cell]),node(mesh,tets[2,cell]),
                   node(mesh,tets[3,cell]),node(mesh,tets[4,cell]))>0
            tets[1,cell],tets[2,cell]=tets[2,cell],tets[1,cell]
        end
    end
    return Mesh(mesh.coords;segs=mesh.segs,tris=mesh.tris,tets=tets,
                seg_tag=mesh.seg_tag,tri_tag=mesh.tri_tag,tet_tag=mesh.tet_tag)
end

# Merge per-entity classified meshes into one shared-node mesh plus a merged
# `_MeshClassification`, matching Gmsh's `generate(dim)` semantics of meshing
# every remaining top-level entity into a single node-addressable mesh.
# `parts` holds `(entity_tag, part_mesh, part_class)` triples in sorted tag
# order. Nodes shared across parts (boundary nodes on common curves/points)
# unify by entity ownership and exact coordinates; on conflicting ownership the
# lower-dimension owner wins, matching `model_to_mixed`'s classification rule.
function _merge_classified_parts(parts,remaps,seg_keeps,merged::Mesh,
                                 caller::AbstractString)
    entities=Tuple{Int,Int32}[]
    node_entities=fill((0,Int32(0)),nnodes(merged))
    node_parametric=Union{Nothing,NodeParameter}[nothing for _ in 1:nnodes(merged)]
    boundaries=Dict{Tuple{Int,Int32},Vector{Int32}}()
    seg_entities=Int32[];tri_entities=Int32[];tet_entities=Int32[]
    face_entities=Dict{NTuple{3,Int32},Tuple{Int,Int32}}()
    quad_entities=Dict{NTuple{4,Int32},Tuple{Int,Int32}}()
    edge_conflicts=Set{NTuple{2,Int32}}()
    face_conflicts=Set{NTuple{3,Int32}}()
    quad_conflicts=Set{NTuple{4,Int32}}()
    dim=nothing
    for (tag,_,class) in parts
        class===nothing && return nothing
        dim===nothing && (dim=class.entity[1])
        class.entity[1]==dim || return nothing
        push!(entities,(dim,Int32(tag)))
    end
    face_capacity=0;quad_capacity=0
    edge_tables=Any[];edge_remaps=Any[]
    for (part,(_,_,class)) in enumerate(parts)
        push!(edge_tables,class.edge_entities);push!(edge_remaps,remaps[part])
        face_capacity=Base.checked_add(face_capacity,length(class.face_entities))
        quad_capacity=Base.checked_add(quad_capacity,length(class.quad_entities))
    end
    edge_entities=_merged_edge_supports(edge_tables,edge_remaps)
    sizehint!(face_entities,face_capacity)
    sizehint!(quad_entities,quad_capacity)
    sizehint!(seg_entities,nsegs(merged))
    sizehint!(tri_entities,ntris(merged))
    sizehint!(tet_entities,ntets(merged))
    for (part,(_,part_mesh,class)) in enumerate(parts)
        remap=remaps[part]
        for (key,owner) in class.face_entities
            _api_support_insert!(face_entities,face_conflicts,
                _api_support_face(remap[key[1]],remap[key[2]],remap[key[3]]),owner)
        end
        for (key,owner) in class.quad_entities
            _api_support_insert!(quad_entities,quad_conflicts,
                _api_support_quad(remap[key[1]],remap[key[2]],remap[key[3]],remap[key[4]]),owner)
        end
        for (column,entity) in enumerate(class.node_entities)
            owner=_merged_node_owner(node_entities[remap[column]],entity)
            if owner==entity
                node_parametric[remap[column]]=class.node_parametric[column]
            end
            node_entities[remap[column]]=owner
        end
        for (key,tags) in class.boundaries
            merged_tags=get!(()->Int32[],boundaries,key)
            for boundary in tags
                boundary in merged_tags || push!(merged_tags,boundary)
            end
        end
        append!(seg_entities,
                length(class.seg_entities)==length(seg_keeps[part]) ?
                    class.seg_entities[seg_keeps[part]] :
                    class.seg_entities)
        append!(tri_entities,class.tri_entities)
        append!(tet_entities,class.tet_entities)
    end
    _api_check_support_conflicts(edge_conflicts,face_conflicts,quad_conflicts)
    return _MeshClassification(
        merged,entities[1],entities,node_entities,boundaries,
        seg_entities,tri_entities,tet_entities,
        Dict{Int,Vector{Int32}}(1=>seg_entities,2=>tri_entities,4=>tet_entities),
        nothing,edge_entities,face_entities,quad_entities,node_parametric)
end

@inline function _merged_node_owner(current,next)
    current==(0,Int32(0)) && return next
    next==(0,Int32(0)) && return current
    current[1]!=next[1] && return min(current[1],next[1])==current[1] ?
        current : next
    return min(current,next)
end

# The node rows of one part of `_merge_entity_meshes`, behind a typed mesh:
# the parts are not inferred, and each row was a dynamic call.
function _merge_entity_part_nodes!(index,coordinates,mesh::Mesh,entities,identities,caller)
    remap=Vector{Int32}(undef,nnodes(mesh))
    for node in 1:nnodes(mesh)
        owner=entities===nothing ? (-1,Int32(0)) : entities[node]
        point=ntuple(axis->mesh.coords[axis,node]+0.0,3)
        # A completed producer can bind its own row identities. Distinct
        # caller vertices on the same entity may share coordinates.
        identity=identities===nothing ? nothing : identities[node]
        identity===nothing || identity>0 || throw(ArgumentError(
            "$caller: produced vertex identity must be positive"))
        key=identity===nothing ? (owner[1],owner[2],point) :
            (typemin(Int),Int32(identity),point)
        remap[node]=get!(index,key) do
            length(coordinates)<typemax(Int32) || throw(ArgumentError(
                "$caller: merged mesh exceeds the Int32 node limit"))
            push!(coordinates,(mesh.coords[1,node],mesh.coords[2,node],
                               mesh.coords[3,node]))
            Int32(length(coordinates))
        end
    end
    return remap
end

# Concatenate disjoint per-entity meshes into one shared-node mesh, unifying
# nodes whose ownership and coordinates coincide (boundary nodes on entities
# common to several parts). Columns of `segs`/`tris`/`tets` stay part-ordered so the
# merged per-cell entity vectors remain index-aligned.
function _merge_entity_meshes(parts,caller::AbstractString;
                              require_positive_tets::Bool=true,
                              tet_topology_certified::Bool=false,
                              surface_model=nothing,
                              node_entities=nothing,node_identities=nothing,cell_identities=nothing)
    any(part->part[2] isa MixedMesh,parts) &&
        return _merge_mixed_entity_meshes(parts,caller;node_entities,node_identities,cell_identities)
    index=Dict{Tuple{Int,Int32,NTuple{3,Float64}},Int32}()
    coordinates=NTuple{3,Float64}[]
    node_capacity=0
    for (_,mesh) in parts
        node_capacity=Base.checked_add(node_capacity,nnodes(mesh))
    end
    sizehint!(index,node_capacity)
    sizehint!(coordinates,node_capacity)
    remaps=Vector{Vector{Int32}}(undef,length(parts))
    for (part,(tag,mesh)) in enumerate(parts)
        node_identities===nothing || length(node_identities[part])==nnodes(mesh) ||
            throw(ArgumentError("$caller: produced vertex identities do not align with geometry rows"))
        remaps[part]=_merge_entity_part_nodes!(index,coordinates,mesh::Mesh,
            node_entities===nothing ? nothing : node_entities[part],
            node_identities===nothing ? nothing : node_identities[part],caller)
    end
    length(coordinates)<=typemax(Int32) || throw(ArgumentError(
        "$caller: merged mesh exceeds the Int32 node limit"))
    counts=zeros(Int,3)
    for (_,mesh) in parts
        counts[1]=Base.checked_add(counts[1],nsegs(mesh))
        counts[2]=Base.checked_add(counts[2],ntris(mesh))
        counts[3]=Base.checked_add(counts[3],ntets(mesh))
    end
    segs=Matrix{Int32}(undef,2,counts[1])
    tris=Matrix{Int32}(undef,3,counts[2])
    tets=Matrix{Int32}(undef,4,counts[3])
    seg_tag=Int32[];tri_tag=Int32[];tet_tag=Int32[]
    sizehint!(seg_tag,counts[1])
    sizehint!(tri_tag,counts[2])
    sizehint!(tet_tag,counts[3])
    # Segments on seams shared between parts (e.g. compound members) appear in
    # every part — keep the first occurrence so each curve owns one chain.
    seen_segs=Set{NTuple{2,Int32}}()
    sizehint!(seen_segs,counts[1])
    seg_keeps=[falses(nsegs(mesh)) for (_,mesh) in parts]
    binding_type=Model._model_mesh_cell_binding_type(cell_identities)
    bindings=cell_identities===nothing ? nothing : [binding_type[],binding_type[],binding_type[]]
    segment_slots=cell_identities===nothing ? nothing : Dict{NTuple{2,Int32},Int}()
    seg_count=0
    for (part,(_,mesh)) in enumerate(parts)
        remap=remaps[part]
        if cell_identities!==nothing
            length(cell_identities[part])==3 && all(length(tags)==size(cells,2) for
                (tags,cells) in zip(cell_identities[part],(mesh.segs,mesh.tris,mesh.tets))) ||
                throw(ArgumentError("$caller: produced cell identities do not align with geometry"))
        end
        for cell in axes(mesh.segs,2)
            a=remap[mesh.segs[1,cell]];b=remap[mesh.segs[2,cell]]
            key=a<b ? (a,b) : (b,a)
            if key in seen_segs
                if bindings!==nothing
                    slot=segment_slots[key];tag=cell_identities[part][1][cell]
                    old=bindings[1][slot]
                    Model._model_mesh_missing_cell_binding(old,binding_type) ||
                        Model._model_mesh_missing_cell_binding(tag,binding_type) || old==tag || throw(ArgumentError(
                        "$caller: merged segment has conflicting actual cell identities"))
                    Model._model_mesh_missing_cell_binding(old,binding_type) && (bindings[1][slot]=tag)
                end
                continue
            end
            push!(seen_segs,key)
            seg_keeps[part][cell]=true
            seg_count+=1
            if bindings!==nothing
                segment_slots[key]=seg_count
                push!(bindings[1],cell_identities[part][1][cell])
            end
            segs[1,seg_count]=a;segs[2,seg_count]=b
            push!(seg_tag,mesh.seg_tag[cell])
        end
    end
    tri_count=0;tet_count=0
    total_tris=sum(ntris(mesh) for (_,mesh) in parts)
    tri_owners=Vector{Int32}(undef,total_tris)
    tet_owners=Vector{Int32}(undef,size(tets,2))
    for (part,(_,mesh)) in enumerate(parts)
        remap=remaps[part]
        for cell in axes(mesh.tris,2),slot in 1:3
            tris[slot,tri_count+cell]=remap[mesh.tris[slot,cell]]
        end
        fill!(@view(tri_owners[tri_count+1:tri_count+ntris(mesh)]),Int32(part))
        for cell in axes(mesh.tets,2),slot in 1:4
            tets[slot,tet_count+cell]=remap[mesh.tets[slot,cell]]
        end
        fill!(@view(tet_owners[tet_count+1:tet_count+ntets(mesh)]),Int32(part))
        append!(tri_tag,mesh.tri_tag)
        append!(tet_tag,mesh.tet_tag)
        if bindings!==nothing
            append!(bindings[2],cell_identities[part][2])
            append!(bindings[3],cell_identities[part][3])
        end
        tri_count+=ntris(mesh);tet_count+=ntets(mesh)
    end
    segs=Matrix{Int32}(segs[:,1:seg_count])
    coordinate_matrix=Matrix{Float64}(undef,3,length(coordinates))
    for (node,coordinate) in enumerate(coordinates)
        coordinate_matrix[:,node].=coordinate
    end
    merged=Mesh(coordinate_matrix;segs=segs,tris=tris,tets=tets,
                seg_tag=seg_tag,tri_tag=tri_tag,tet_tag=tet_tag)
    # Regions meet at their shared faces, and also where the domain itself is
    # pinched: two solids touching along an edge or at a point (Gmsh meshes
    # both). The union then has vertices with disconnected links, so the
    # vertex-link certificate is taken Region by Region, and the union is held
    # to the incidence it must keep: no face of more than two tetrahedra.
    volume_parts=count(part->ntets(part[2])>0,parts)
    # Flat tetrahedra stay: Gmsh emits them for a sweep in its source's plane.
    diag=validate(merged;require_positive_tets=require_positive_tets,allow_flat_tets=true,
                  tri_owners=tri_owners,require_tet_topology=volume_parts<=1 && !tet_topology_certified)
    if !diag.ok && volume_parts==0 && surface_model!==nothing && node_entities!==nothing
        # Resolve CAD point contacts in each surface's own vertex numbering
        # before checking the merged, entity-local links.
        fans=Dict{Tuple{Int32,Int32},Int}()
        for (part,(tag,mesh)) in enumerate(parts)
            ntris(mesh)==0 && continue
            Model._model_boundary_fans!(fans,surface_model,tag,node_entities[part],part,remaps[part])
        end
        isempty(fans) || (diag=validate(merged;tri_owners,_tri_boundary_fans=fans))
    end
    diag.ok || throw(ErrorException(
        "$caller: merged mesh is invalid — "*join(diag.messages,"; ")))
    if volume_parts>1
        first_column=0
        for (_,mesh) in parts
            ntets(mesh)==0 && continue
            ok,reason=MeshTypes._tet_topology(tets[:,first_column+1:first_column+ntets(mesh)])
            ok || throw(ErrorException("$caller: merged mesh is invalid — non-manifold tet complex: $reason"))
            first_column+=ntets(mesh)
        end
        faces=Mesh3D._sorted_tet_faces(tets)
        @inbounds for i in 3:length(faces)
            faces[i]==faces[i-2] && throw(ErrorException(
                "$caller: merged mesh is invalid — non-manifold tet complex: a face of more than two tetrahedra"))
        end
    end
    return bindings===nothing ? (merged,remaps,seg_keeps) : (merged,remaps,seg_keeps,bindings)
end

_p2_cells(p::P2TriMesh)=p.tri6
_p2_cells(p::P2Mesh)=p.tet10
_p2_etype(p::P2TriMesh)=Int32(9)
_p2_etype(p::P2Mesh)=Int32(11)
_p2_skeleton_etype(p::P2TriMesh)=Int32(2)
_p2_skeleton_etype(p::P2Mesh)=Int32(4)
_p2_edge_slots(p::P2TriMesh)=HighOrder._P2TRI_EDGE_SLOTS
_p2_edge_slots(p::P2Mesh)=HighOrder._P2_EDGE_SLOTS

# Elevated elements share the linear skeleton's element-tag space — type 9
# triangles use the triangle offset, type 11 tets the tetrahedron offset.
function _p2_tag_offset(mesh::Mesh,p::P2TriMesh)
    tri_offset,_,_=_mesh_element_offsets(mesh)
    return tri_offset
end

function _p2_tag_offset(mesh::Mesh,p::P2Mesh)
    _,tet_offset,_=_mesh_element_offsets(mesh)
    return tet_offset
end

# Overlay midnode indices (tag - linear node count) owned by `(dim, tag)` —
# a preallocation-free two-pass scan over the stored owner table.
function _p2_entity_mids(dim::Int,tag::Int;class=nothing,include_boundary=false)
    mids=LAST_MESH_HIGH_ORDER_MIDS[]
    selected=Set{Tuple{Int,Int32}}([(dim,Int32(tag))])
    if include_boundary && class!==nothing
        queue=Tuple{Int,Int32}[(dim,Int32(tag))]
        position=1
        while position<=length(queue)
            key=queue[position];position+=1
            key[1]>0 || continue
            for boundary in get(class.boundaries,key,Int32[])
                next=(key[1]-1,boundary)
                next in selected && continue
                push!(selected,next);push!(queue,next)
            end
        end
    end
    count=0
    @inbounds for owner in mids
        owner in selected && (count+=1)
    end
    result=Vector{Int}(undef,count)
    position=0
    @inbounds for (index,owner) in enumerate(mids)
        owner in selected && (result[position+=1]=index)
    end
    return result
end

# Append an overlay's midnodes owned by `(dim, tag)` to a node payload,
# evaluating the requested model carrier when `parametric`, as the native
# primary-node query does. This computes UVs rather than returning an imported
# element's optional stored parameter payload.
function _append_p2_midnodes!(node_tags,coordinates,parameters,
                              model::GeoModel,cached::Mesh,dim::Int,tag::Int,
                              parametric::Bool;include_boundary::Bool=false)
    overlay=_high_order_overlay(cached)
    overlay===nothing && return nothing
    mids=_p2_entity_mids(dim,tag;class=_cached_classification_locked(cached),
                         include_boundary)
    isempty(mids) && return nothing
    n0=nnodes(cached)
    for mid in mids
        push!(node_tags,_cache_node_tag(_mesh_public_tags(cached),n0+mid))
        @inbounds for axis in 1:3
            push!(coordinates,overlay.coords[axis,n0+mid])
        end
    end
    if parametric && dim in (1,2)
        class=_cached_classification_locked(cached)
        for mid in mids
            index=n0+mid
            owner=LAST_MESH_HIGH_ORDER_MIDS[][mid]
            if class!==nothing && owner==(dim,Int32(tag))
                value=get(class.mid_parametric,_relocation_mid_key(class,index),nothing)
                value===nothing || append!(parameters,value)
            else
                append!(parameters,_api_model_parametrization(model,dim,tag,
                    collect(@view overlay.coords[:,index])))
            end
        end
    end
    return nothing
end

# A quadratic support belongs to the lowest-dimensional actual classified
# cell containing its primary edge. Endpoints alone cannot certify a carrier:
# two boundary nodes can also span an interior chord.
function _p2_mid_owners(p2,mesh::Mesh,class,dimension::Int,entities)
    conn=_p2_cells(p2)
    skeleton=dimension==2 ? mesh.tris : mesh.tets
    supports=class===nothing ? nothing : class.edge_entities
    if class!==nothing && isempty(supports)
        # Compatibility classes created without a projection can certify
        # only the actual cells they contain, never an endpoint inference.
        supports,_=_api_mesh_support_entities(mesh,class.seg_entities,
                                              class.tri_entities,class.tet_entities)
    end
    fallback=(dimension,Int32(first(entities)))
    owners=fill(fallback,nnodes(p2)-nnodes(mesh))
    @inbounds for cell in axes(conn,2),(slot,i,j) in _p2_edge_slots(p2)
        mid=Int(conn[slot,cell])
        index=mid-nnodes(mesh)
        (index<1 || index>length(owners)) && continue
        key=minmax(skeleton[i,cell],skeleton[j,cell])
        owner=supports===nothing ? fallback : get(supports,key,(4,Int32(0)))
        owner[1]==4 && throw(ArgumentError(
            "API quadratic mesh: actual primary-edge carrier metadata is " *
            "incomplete; midpoint ownership cannot be inferred from endpoints"))
        owners[index]=owner
    end
    return owners
end

# The live order-2 overlay, or `nothing` when the cached mesh is not the
# object the overlay was elevated from — guards every query against a stale
# overlay after an unmanaged cache replacement.
function _high_order_overlay(cached::Union{Nothing,Mesh})
    cached===nothing && return nothing
    overlay=LAST_MESH_HIGH_ORDER[]
    overlay===nothing && return nothing
    LAST_MESH_HIGH_ORDER_MESH[]===cached || return nothing
    return overlay
end

function _set_high_order_overlay(p2,cached::Union{Nothing,Mesh},
                                 mids=Tuple{Int,Int32}[];mid_parameters=nothing)
    if p2!==nothing && cached!==nothing
        class=_cached_classification_locked(cached)
        if class!==nothing
            prepared=mid_parameters===nothing ?
                _relocation_prepare_mid_parameters(_model_locked(),cached,class,p2,mids) : mid_parameters
            _relocation_publish_mid_parameters!(class,prepared)
        end
    elseif p2===nothing
        previous=LAST_MESH[]
        class=previous===nothing ? nothing : _cached_classification_locked(previous)
        class===nothing || empty!(class.mid_parametric)
    end
    LAST_MESH_HIGH_ORDER[]=p2
    LAST_MESH_HIGH_ORDER_MESH[]=p2===nothing ? nothing : cached
    LAST_MESH_HIGH_ORDER_MIDS[]=mids
    p2===nothing || (NODE_TAG_MAX[]=max(NODE_TAG_MAX[],UInt64(nnodes(p2))))
    return nothing
end

# Consume `set_order`: order 1 keeps the linear mesh; order 2 elevates the
# top-dimension element family to Gmsh type 9/11 through `p2_trimesh`/
# `p2_tetmesh`, storing the quadratic mesh as a session overlay. The linear
# skeleton remains the canonical cache for classification and topology.
function _apply_mesh_order(m::GeoModel,cached::Mesh,class,caller)
    order=m.meshing.order
    order in (1,2) || throw(ArgumentError(
        "$caller: mesh order $order is not supported (supported: 1, 2)"))
    if order==1
        _set_high_order_overlay(nothing,nothing)
        return nothing
    end
    # A repeated order request retains the existing actual nodal map, including
    # finite user edits; it is not a request to interpolate from the corners.
    # With Mesh.HighOrderOptimize>=1 the retained overlay still receives the
    # bounded relocation pass — upstream optimizes the quadratic mesh the
    # request leaves published. The live overlay is detached into a copy so a
    # mid-pass failure can never corrupt published session state.
    existing=_high_order_overlay(cached)
    if existing!==nothing
        if existing isa P2Mesh && _high_order_optimize_relocation()
            mids=LAST_MESH_HIGH_ORDER_MIDS[]
            optimized=_high_order_optimize_overlay(existing,mids;fresh=false,class=class)
            optimized===existing ||
                _set_high_order_overlay(optimized,cached,mids)
        end
        return nothing
    end
    dimension=ntets(cached)>0 ? 3 : 2
    p2=try
        dimension==2 ? p2_trimesh(cached) :
            p2_tetmesh(cached;require_positive_tets=false)
    catch err
        err isa InterruptException && rethrow()
        throw(ErrorException(
            "$caller: order-2 elevation failed — "*sprint(showerror,err)))
    end
    entities=class===nothing ? Tuple{Int,Int32}[] : class.entities
    isempty(entities) &&
        (entities=Tuple{Int,Int32}[(dimension,Int32(0))])
    _api_p2_overlay_certify(p2,caller)
    _validate_record_cache_labels(m,cached,class,nnodes(p2),caller)
    mids=_p2_mid_owners(p2,cached,class,dimension,Int.(last.(entities)))
    # Mesh.HighOrderOptimize — the fresh overlay is unpublished, so the
    # certificate-gated interior relocation may update it in place.
    p2 isa P2Mesh && _high_order_optimize_overlay!(p2,mids;class=class)
    _set_high_order_overlay(p2,cached,mids)
    return nothing
end

# Per-entity generate units: compounds of dimension `dim` mesh their member
# entities as one patch, everything else meshes independently. Returns a list
# of `(tags, mesh_parts)` work units in first-member-tag order, where
# `mesh_parts` is the list of `(member_tag, Mesh)` pairs the unit produces.
function _generate_units(m::GeoModel,dimension::Int,entities::Vector{Int})
    live=Set(entities)
    members_of=Dict{Int,Vector{Int}}()
    for (compound_dimension,tags) in m.meshing.compounds
        compound_dimension==dimension || continue
        # Gmsh's synchronize resolves each compound member independently:
        # members that don't resolve (including the negative `MeshAlgorithm`
        # suffix marker) are skipped with a warning, and an entity listed by
        # several specs ends up in the last one that claims it.
        members=sort!(Int[tag for tag in tags
                          if tag>0 && Int(tag) in live])
        for tag in members
            members_of[tag]=members
        end
    end
    groups=Vector{Vector{Int}}()
    seen=Set{Int}()
    for tag in entities
        tag in seen && continue
        members=get(members_of,tag,[tag])
        union!(seen,members)
        push!(groups,members)
    end
    sort!(groups;by=first)
    return groups
end

# Resolve selections before staging; the resulting records are published only
# with a successful generation plan, just like the other meshing settings.
function _generation_boundary_layer_fields()
    resolved=Dict{Int,Model._ModelBoundaryLayerField}()
    fields_mod=getfield(parentmodule(@__MODULE__),:SizeField)
    fan_elements=Int(OPTIONS["Mesh.BoundaryLayerFanElements"])
    for tag in BOUNDARY_LAYER_FIELDS[]
        field=get(FIELD_SPECS[],tag,nothing)
        field===nothing && throw(ArgumentError(
            "API.mesh.generate: BoundaryLayer Field[$tag] is not declared"))
        lowercase(field.kind)=="boundarylayer" || throw(ArgumentError(
            "API.mesh.generate: Field[$tag] has kind $(field.kind), not BoundaryLayer"))
        spec=GeoFieldSpec(tag,field.kind,Dict(field.options),copy(field.order))
        config=fields_mod._geo_boundary_layer_config(spec,fan_elements)
        resolved[tag]=Model._ModelBoundaryLayerField(tag,config,"API.mesh.generate")
    end
    return resolved
end

function _generation_meshing_options(order::Int)
    return (algorithm_2d=Int(OPTIONS["Mesh.Algorithm"]),
        algorithm_3d=Int(OPTIONS["Mesh.Algorithm3D"]),
        algorithm_switch_on_failure=!iszero(OPTIONS["Mesh.AlgorithmSwitchOnFailure"]),
        flexible_transfinite=!iszero(OPTIONS["Mesh.FlexibleTransfinite"]),
        lc_factor=OPTIONS["Mesh.MeshSizeFactor"],
        recombine_all=!iszero(OPTIONS["Mesh.RecombineAll"]),
        recombine_algo=Int(OPTIONS["Mesh.RecombinationAlgorithm"]),
        recombine_3d_all=!iszero(OPTIONS["Mesh.Recombine3DAll"]),
        recombine_3d_level=Int(OPTIONS["Mesh.Recombine3DLevel"]),
        recombine_3d_conformity=Int(OPTIONS["Mesh.Recombine3DConformity"]),
        recombine_topology_passes=Int(OPTIONS["Mesh.RecombineOptimizeTopology"]),
        recombine_node_repositioning=Int(OPTIONS["Mesh.RecombineNodeRepositioning"]),
        recombine_minimum_quality=OPTIONS["Mesh.RecombineMinimumQuality"],
        native_smoothing=Int(OPTIONS["Mesh.Smoothing"]),
        native_max_iter_delaunay3d=Int(OPTIONS["Mesh.MaxIterDelaunay3D"]),
        optimize_pyramids=OPTIONS["Mesh.OptimizePyramids"],
        second_order_linear=!iszero(OPTIONS["Mesh.SecondOrderLinear"]),
        transfinite_tri=Int(OPTIONS["Mesh.TransfiniteTri"]),
        lc_extend_from_boundary=Int(OPTIONS["Mesh.MeshSizeExtendFromBoundary"]),
        aniso_max=OPTIONS["Mesh.AnisoMax"],
        boundary_layer_fields=_generation_boundary_layer_fields(),
        order=order)
end

function _apply_generation_meshing_options!(m::GeoModel,settings)
    m.meshing.algorithm_2d=settings.algorithm_2d
    m.meshing.algorithm_3d=settings.algorithm_3d
    m.meshing.algorithm_switch_on_failure=settings.algorithm_switch_on_failure
    m.meshing.flexible_transfinite=settings.flexible_transfinite
    m.meshing.lc_factor=settings.lc_factor
    m.meshing.recombine_all=settings.recombine_all
    m.meshing.recombine_algo=settings.recombine_algo
    m.meshing.recombine_3d_all=settings.recombine_3d_all
    m.meshing.recombine_3d_level=settings.recombine_3d_level
    m.meshing.recombine_3d_conformity=settings.recombine_3d_conformity
    m.meshing.recombine_topology_passes=settings.recombine_topology_passes
    m.meshing.recombine_node_repositioning=settings.recombine_node_repositioning
    m.meshing.recombine_minimum_quality=settings.recombine_minimum_quality
    m.meshing.native_smoothing=settings.native_smoothing
    m.meshing.native_max_iter_delaunay3d=settings.native_max_iter_delaunay3d
    m.meshing.second_order_linear=settings.second_order_linear
    m.meshing.transfinite_tri=settings.transfinite_tri
    m.meshing.lc_extend_from_boundary=settings.lc_extend_from_boundary
    m.meshing.aniso_max=settings.aniso_max
    m.meshing.order=settings.order
    m.meshing.conforming_solids=true
    hasproperty(settings,:boundary_layer_fields) &&
        (m.meshing.boundary_layer_fields=copy(settings.boundary_layer_fields))
    # `PView::list` for boundary-layer `Extrude` `Using View[i]`: session
    # views in creation order, including explicitly tagged views.
    # A caller that runs its own view
    # store — `.geo` execution's `_GEO_EXEC_VIEWS` — carries it explicitly on
    # the settings bundle; `SESSION_VIEWS` is not populated there.
    post_views=get(settings,:post_views,nothing)
    m.meshing.post_views=post_views===nothing ?
        Any[SESSION_VIEWS[tag] for tag in SESSION_VIEWS.order] :
        Any[view for view in post_views]
    return nothing
end

# Higher-dimensional generation replaces non-Point attachments on its actual
# CAD closure. Point identities are bound first and survive in their records;
# independent discrete and unrelated native records remain available.
function _reconcile_generated_records!(m::GeoModel,cache,class,dimension::Int,
                                       node_count::Int,caller;validate::Bool=true)
    isempty(m.meshing.attached) && isempty(m.discrete) && return Dict{UInt64,Tuple{Int,Int}}()
    class===nothing && throw(ArgumentError(
        "$caller: attached mesh records require generated ownership metadata"))
    covered=Set{Tuple{Int,Int}}((dim,Int(tag)) for (dim,tag) in class.entities)
    for (dim,tag) in class.node_entities
        push!(covered,(dim,Int(tag)))
    end
    for ((dim,tag),children) in class.boundaries
        push!(covered,(dim,Int(tag)))
        for child in children
            push!(covered,(dim-1,Int(child)))
        end
    end
    removed_nodes=Dict{UInt64,Tuple{Int,Int}}()
    for (entity,record) in m.meshing.attached
        entity[1]==0 && continue
        (entity in covered || entity[1]>dimension) || continue
        for tag in record.node_tags
            removed_nodes[tag]=entity
        end
    end
    for entity in collect(keys(m.meshing.attached))
        entity[1]==0 && continue
        (entity in covered || entity[1]>dimension) && delete!(m.meshing.attached,entity)
    end
    validate && _validate_record_cache_labels(m,cache,class,node_count,caller,removed_nodes)
    return removed_nodes
end

# Validate an uncommitted native cache against independent record identities.
# This is also used by immediate order changes, which must never delete records
# or publish a newly allocated support under an unrelated external node label.
function _validate_record_cache_labels(m::GeoModel,cache,class,node_count::Int,
                                       caller,removed_nodes=nothing)
    isempty(m.meshing.attached) && isempty(m.discrete) && return nothing
    cell_count=0
    for (_,_,offset,cells,_) in _cache_catalog(cache,class)
        cell_count=max(cell_count,offset+size(cells,2))
    end
    public=class===nothing ? nothing : class.public_tags
    generated_nodes=public===nothing ? (UInt64(1):UInt64(node_count)) : Set(public.node_tags)
    generated_elements=public===nothing ? (UInt64(1):UInt64(cell_count)) : Set(public.element_tags)
    # Compare actual proposed public labels. Quadratic support rows and sparse
    # identities are independent of dense primary-node storage indices.
    for records in (m.discrete,m.meshing.attached)
        for (entity,record) in sort!(collect(records);by=first)
            class!==nothing && _cache_covers_record(class.public_tags,entity...) && continue
            any(tag->UInt64(tag) in generated_nodes,record.node_tags) && throw(ArgumentError(
                "$caller: untouched entity $entity has node labels that collide " *
                "with the generated native cache; preserving those external labels is not supported"))
            any(tag->UInt64(tag) in generated_elements,record.element_tags) && throw(ArgumentError(
                "$caller: untouched entity $entity has element labels that collide " *
                "with the generated native cache; preserving those external labels is not supported"))
            for nodes in record.element_nodes,tag in nodes
                removed_nodes!==nothing && haskey(removed_nodes,tag) || continue
                throw(ArgumentError(
                    "$caller: untouched entity $entity references node $tag on " *
                    "remeshed entity $(removed_nodes[tag]); preserving that source identity is not supported"))
            end
        end
    end
    return nothing
end

function _generate_native_lookup_live(dim::Integer)
    dim isa Bool && throw(ArgumentError("API.mesh.generate: dim must not be Bool"))
    dimension=try
        Int(dim)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("API.mesh.generate: dim exceeds the platform Int range"))
    end
    return lock(STATE_LOCK) do
        source_model=_model_locked()
        caller="API.mesh.generate"
        dimension in 0:3 || throw(ArgumentError("$caller: dim must be in 0:3"))
        order=Int(OPTIONS["Mesh.ElementOrder"])
        1<=order<=10 ||
            throw(ArgumentError("$caller: unsupported mesh order $order for dimension $dimension"))
        previous=LAST_MESH[]
        if dimension<=1
            cached=LAST_MESH[]
            class=cached===nothing ? nothing : _cached_classification_locked(cached)
            actual,actual_class=(Base.inferencebarrier(_dim01_actual_cache)(cached,class;physical_names=source_model.physical_names))::Tuple{Union{Nothing,Mesh,MixedMesh},Union{Nothing,_MeshClassification}}
            if dimension==1 && actual!==nothing && actual_class!==nothing && actual_class.public_tags===nothing
                actual,actual_class=_dim01_complete_native_cache(source_model,actual,actual_class,caller)
            end
            plan=(Base.inferencebarrier(_generate_dim01_plan)(source_model,actual,actual_class,dimension,
                _session_mesh1d_options(source_model,caller),caller;
                element_order=order,linear=!iszero(OPTIONS["Mesh.SecondOrderLinear"]),
                incomplete=!iszero(OPTIONS["Mesh.SecondOrderIncomplete"]),
                renumber=!iszero(OPTIONS["Mesh.Renumber"]),
                save_all=!iszero(OPTIONS["Mesh.SaveAll"]),
                initial_max_node_tag=NODE_TAG_MAX[],
                initial_max_element_tag=ELEMENT_TAG_MAX[],
                initial_node_counter_wrapped=NODE_COUNTER_WRAPPED[],
                initial_element_counter_wrapped=ELEMENT_COUNTER_WRAPPED[],
                generation_meshing=_generation_meshing_options(order)))::NamedTuple
            Base.inferencebarrier(_higher_capture_dim01_authority!)(plan)
            reconciled=(_dim01_plan_records_reconciled(plan) &&
                !_high_order_optimize_relocation())::Bool
            plan=(Base.inferencebarrier(_high_order_optimize_plan!)(plan,caller))::NamedTuple
            (Base.inferencebarrier(_commit_tagged_plan_locked!)(plan;preserve_visibility=true,
                                       element_tag_map=plan.visibility_tag_map,
                                       reconcile_records=!reconciled))::Nothing
            # Native renumber/completed generation clears lookup state before
            # queued homology can report an error from the published mesh.
            _native_lookup_invalidate_locked!()
            # Native generation runs queued homology after publishing its
            # completed mesh, including the constructor clocks on an error.
            isempty(CURRENT[].meshing.homology_requests) || Base.inferencebarrier(_compute_homology)()
            return (Base.inferencebarrier(_copy_mesh)(plan.geometry_carrier))::Union{Mesh,MixedMesh}
        end
        if dimension==3
            # Nothing to mesh: see `_higher_noop_generate_locked!`.
            shortcut=(Base.inferencebarrier(_higher_noop_generate_locked!)(source_model,previous,order))::Union{Nothing,Mesh,MixedMesh}
            if shortcut!==nothing
                _native_lookup_invalidate_locked!()
                isempty(CURRENT[].meshing.homology_requests) || Base.inferencebarrier(_compute_homology)()
                return shortcut
            end
        end
        class=previous===nothing ? nothing : _cached_classification_locked(previous)
        actual,actual_class=(Base.inferencebarrier(_dim01_actual_cache)(previous,class;
            physical_names=source_model.physical_names))::Tuple{Union{Nothing,Mesh,MixedMesh},Union{Nothing,_MeshClassification}}
        authority=source_model.meshing.mesh_authority
        preserve_geometry=iszero(OPTIONS["Mesh.MeshOnlyEmpty"]) &&
            (previous===nothing || previous isa Mesh ||
             (authority!==nothing && authority.carrier isa Mesh) ||
             # A returned non-simplex geometry carrier copy is still the
             # geometry view; its distinct authority carrier proves origin.
             (authority!==nothing && authority.mesh!==nothing &&
              authority.carrier isa MixedMesh && authority.carrier!==authority.mesh &&
              previous isa MixedMesh && previous.entity_data===nothing &&
              isequal(previous.coords,authority.carrier.coords)))
        # Lower-dimensional generation must not infer the unrelated volume
        # producer tree. Resolve the higher planner only on this executed route.
        plan=(Base.inferencebarrier(_generate_higher_plan)(source_model,actual,actual_class,dimension,
            _session_mesh1d_options(source_model,caller),caller;
            generation_meshing=_generation_meshing_options(order),element_order=order,
            linear=!iszero(OPTIONS["Mesh.SecondOrderLinear"]),
            incomplete=!iszero(OPTIONS["Mesh.SecondOrderIncomplete"]),
            renumber=!iszero(OPTIONS["Mesh.Renumber"]),
            save_all=!iszero(OPTIONS["Mesh.SaveAll"]),
            size_field=_session_size_field_locked(source_model),
            initial_max_node_tag=NODE_TAG_MAX[],initial_max_element_tag=ELEMENT_TAG_MAX[],
            preserve_geometry))::NamedTuple
        reconciled=(_dim01_plan_records_reconciled(plan) &&
            !_high_order_optimize_relocation())::Bool
        plan=(Base.inferencebarrier(_high_order_optimize_plan!)(plan,caller))::NamedTuple
        (Base.inferencebarrier(_commit_tagged_plan_locked!)(plan;preserve_visibility=true,
            element_tag_map=plan.visibility_tag_map,reconcile_records=!reconciled))::Nothing
        for (kind,message) in get(plan,:native_recombine_events,())
            kind===:error ? _native_mesh_input_error_locked(message) :
                _native_diagnostic_emit_locked(kind,message)
        end
        _native_lookup_invalidate_locked!()
        isempty(CURRENT[].meshing.homology_requests) || Base.inferencebarrier(_compute_homology)()
        # GenerateMesh subdivides a surface mesh into quadrangles
        # (SubdivisionAlgorithm 1) or a volume mesh into hexahedra (2) before
        # it raises the order.
        # Gmsh decides by the mesh status (the highest dimension holding
        # elements), not by the requested dimension: generate(3) on a model
        # without volumes still splits its triangles under algorithm 1.
        split=Int(OPTIONS["Mesh.SubdivisionAlgorithm"])
        status=_cache_mesh_status(LAST_MESH[])
        if (split==1 && status==2) || (split==2 && status==3) || (split==3 && status>=2)
            cached=LAST_MESH[]
            if cached isa MixedMesh
                if split==3
                    order>1 && Base.inferencebarrier(_set_order_native_lookup_live)(1)
                    _barycentric_refine_cache_locked!(caller)
                else
                    Base.inferencebarrier(_mixed_refine_locked!)(_model_locked(),cached,
                        typemax(Int32),typemax(Int32);split)
                end
                _native_lookup_invalidate_locked!()
                order>1 && Base.inferencebarrier(_set_order_native_lookup_live)(order)
                return (Base.inferencebarrier(_get_mesh)())::Union{Mesh,MixedMesh}
            end
        end
        (Base.inferencebarrier(_higher_returned_mesh)(plan.model.meshing.mesh_authority))::Union{Mesh,MixedMesh}
    end
end

# Gmsh's `GModel::getMeshStatus()`: the highest dimension holding elements.
function _cache_mesh_status(cached)
    cached===nothing && return -1
    status=-1
    for (_,dim,_,cells,_) in _cache_catalog(cached)
        size(cells,2)>0 && (status=max(status,dim))
    end
    return status
end

# Gmsh's `BarycentricRefineMesh` (Mesh.SubdivisionAlgorithm 3): every linear
# simplex at the model dimension splits at its barycenter, as the CLI's
# `-barycentric_refine` does with `Elements.barycentric_refine`. The refined
# cache is published with the classification of its own entity metadata.
function _barycentric_refine_check(cached,caller)
    cached isa MixedMesh && cached.entity_data!==nothing || throw(ArgumentError(
        "$caller: Mesh.SubdivisionAlgorithm 3 requires a classified mixed mesh"))
    # Gmsh splits a high-order element into linear children and keeps its
    # other nodes unconnected; Elements.barycentric_refine splits linear
    # simplices only, and would leave such a mesh unchanged without a word.
    any(block->block isa ElementBlock && size(block.nodes,2)>0 && msh_spec(block.msh).order>1,
        cached.blocks) && throw(ArgumentError(
        "$caller: Mesh.SubdivisionAlgorithm 3 subdivides a linear mesh; " *
        "call API.mesh.set_order(1) first"))
    return nothing
end

function _barycentric_refine_cache_locked!(caller)
    cached=LAST_MESH[]
    _barycentric_refine_check(cached,caller)
    refined=Elements.barycentric_refine(cached)
    refined===cached && return nothing
    class=_higher_classification_from_data(refined,caller)
    class=_mixed_rebind_class(class,refined;node_parametric=refined.entity_data.node_parametric)
    _replace_mesh_cache_locked!(refined,class)
    return nothing
end

function _cached_mesh_locked(caller::AbstractString)
    _model_locked()
    cached=LAST_MESH[]
    cached===nothing && throw(ArgumentError(
        "$caller: no mesh; call API.mesh.generate first"))
    return cached
end

function _cached_mesh_locator_locked(mesh::Mesh)
    locator=LAST_MESH_LOCATOR[]
    if locator===nothing || locator.mesh!==mesh
        replacement=SimplexLocator(mesh)
        LAST_MESH_LOCATOR[]=replacement
        return replacement
    end
    return locator
end

function _get_mesh()
    return lock(STATE_LOCK) do
        cached=_cached_mesh_locked("API.mesh.get")
        model=_model_locked()
        authority=model.meshing.mesh_authority
        if authority!==nothing && authority.mesh===cached
            # The detached simplex view uses the same public row order as
            # generate, even if its internal producers visited nodes differently.
            authority.carrier isa Mesh && return _higher_returned_mesh(authority)
            authority.carrier isa MixedMesh && return _copy_mesh(
                _higher_mixed_geometry_view(authority,"API.mesh.get";model))
        end
        _copy_mesh(cached)
    end
end

function _mesh_query_integer(value,caller::AbstractString,name::AbstractString)
    value isa Integer || throw(ArgumentError("$caller: $name must be an integer"))
    value isa Bool && throw(ArgumentError("$caller: $name must not be Bool"))
    return try
        Int(value)
    catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: $name exceeds the platform Int range"))
    end
end

function _mesh_query_dimension(value,caller::AbstractString)
    dimension=_mesh_query_integer(value,caller,"dim")
    dimension in -1:3 || throw(ArgumentError(
        "$caller: dim must be -1 or in 0:3"))
    return dimension
end

@inline function _mesh_query_bool(value,caller::AbstractString,
                                  name::AbstractString)
    value isa Bool || throw(ArgumentError("$caller: $name must be Bool"))
    return value
end

function _mesh_element_offsets(mesh::Mesh)
    return mesh_element_offsets(mesh)
end

function _mesh_dense_tags(offset::Int,count::Int)
    count==0 && return UInt64[]
    stop=Base.checked_add(offset,count)
    return UInt64.(offset+1:stop)
end

function _mesh_element_block(mesh::Mesh,element_type::Int)
    return mesh_element_block(mesh,element_type)
end

const _MESH_ENTITY_LABELS=("Point","Curve","Surface","Volume")

@inline function _mesh_entity_dictionary(m::GeoModel,dim::Int)
    return dim==0 ? m.points : dim==1 ? m.curves :
           dim==2 ? m.surfaces : m.volumes
end

# An entity exists when the model knows it or when the canonical
# `model_to_mixed` projection classified nodes/elements on it — the projection
# also enumerates boundary entities the `GeoModel` dictionaries never
# materialize (e.g. `add_box!` stores only the volume).
function _mesh_classified_entity(m::GeoModel,class::_MeshClassification,
                                 dim::Int,tag::Int,caller::AbstractString)
    typemin(Int32)<=tag<=typemax(Int32) || throw(ArgumentError(
        "$caller: unknown $(_MESH_ENTITY_LABELS[dim+1])[$tag]"))
    haskey(class.boundaries,(dim,Int32(tag))) ||
        haskey(_mesh_entity_dictionary(m,dim),tag) ||
        haskey(m.discrete,(dim,tag)) ||
        haskey(m.meshing.attached,(dim,tag)) || throw(ArgumentError(
            "$caller: unknown $(_MESH_ENTITY_LABELS[dim+1])[$tag]"))
    return nothing
end

# Parses a Gmsh-style `dimTags` selection into concrete `(dim, tag)` pairs.
function _mesh_parse_dim_tags(dim_tags,caller::AbstractString)
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dim_tags must be a vector or tuple of (dimension, tag) pairs"))
    parsed=Tuple{Int,Int}[]
    for entry in dim_tags
        pair=if entry isa Pair
            (first(entry),last(entry))
        elseif entry isa Tuple && length(entry)==2
            entry
        else
            throw(ArgumentError(
                "$caller: each dim_tags entry must be a (dimension, tag) pair"))
        end
        dimension,tag=pair
        dimension isa Integer || throw(ArgumentError(
            "$caller: entity dimensions must be integers"))
        dimension isa Bool && throw(ArgumentError(
            "$caller: entity dimensions must not be Bool"))
        0<=dimension<=3 || throw(ArgumentError(
            "$caller: entity dimension $dimension is out of range"))
        tag isa Integer || throw(ArgumentError(
            "$caller: entity tags must be integers"))
        tag isa Bool && throw(ArgumentError(
            "$caller: entity tags must not be Bool"))
        typemin(Int32)<=tag<=typemax(Int32) || throw(ArgumentError(
            "$caller: entity tag $tag is out of range"))
        push!(parsed,(Int(dimension),Int(tag)))
    end
    return parsed
end

# Validates a parsed selection against the classified entity set and returns it
# as a set of `(dim, tag)` pairs. Unknown entities fail explicitly, matching
# Gmsh's "entity does not exist" error.
function _mesh_selected_entities(m::GeoModel,class::_MeshClassification,
                                 pairs,caller::AbstractString)
    selected=Set{Tuple{Int,Int32}}()
    for (dim,tag) in pairs
        _mesh_classified_entity(m,class,dim,tag,caller)
        push!(selected,(dim,Int32(tag)))
    end
    return selected
end

# Entity-filtered cell positions, or `Int[]` for cells of `msh` types that
# cannot exist in the simplex cache.
function _mesh_entity_cell_positions(class::_MeshClassification,msh::Int,
                                     entity::Int)
    class.mesh isa MixedMesh &&
        return _public_bulk_family_positions(_model_locked(),class,msh,entity)
    cell_entities=msh==1 ? class.seg_entities :
                  msh==2 ? class.tri_entities :
                  msh==4 ? class.tet_entities : Int32[]
    return findall(==(Int32(entity)),cell_entities)
end

# Returns `(msh_type, (offset, cells) or nothing, positions)`. `positions` is
# `nothing` for the complete block and otherwise the 1-based column indices of
# the cells classified on the requested entity.
function _mesh_query_type_block(mesh::Union{Mesh,MixedMesh},element_type,tag,
                                caller::AbstractString;classification=_cached_classification_locked(mesh))
    msh=_mesh_query_integer(element_type,caller,"element_type")
    spec=msh_spec(msh)
    entity=_mesh_query_integer(tag,caller,"tag")
    if entity<0
        model=_model_locked()
        positions=mesh isa MixedMesh && classification!==nothing &&
            _native_has_ghost_entities(model) ?
            _public_bulk_family_positions(model,classification,msh,entity) : nothing
        return msh,_mesh_element_block(mesh,msh),positions
    end
    class=classification
    class===nothing && throw(ArgumentError(
        "$caller: entity-specific data require mesh classification metadata; " *
        "use a negative tag to query the complete cache"))
    _mesh_classified_entity(_model_locked(),class,spec.dim,entity,caller)
    block=_mesh_element_block(mesh,msh)
    positions=block===nothing ? Int[] :
        _mesh_entity_cell_positions(class,msh,entity)
    return msh,block,positions
end

# Query the actually published family, while using primary classification only
# to select its entity columns. The replaced top-dimensional linear block is
# absent; lower-dimensional linear cells retain their original representation.
function _published_mesh_query_type_block(cached,element_type,tag,caller;
        classification=_cached_classification_locked(cached))
    overlay=_high_order_overlay(cached)
    if overlay!==nothing
        msh=_mesh_query_integer(element_type,caller,"element_type")
        if msh==_p2_etype(overlay)
            _,_,positions=_mesh_query_type_block(cached,
                Int(_p2_skeleton_etype(overlay)),tag,caller;classification)
            return overlay,msh,(_p2_tag_offset(cached,overlay),_p2_cells(overlay)),positions
        elseif msh==_p2_skeleton_etype(overlay)
            _mesh_query_type_block(cached,msh,tag,caller;classification)
            return cached,msh,nothing,Int[]
        end
    end
    msh,block,positions=_mesh_query_type_block(cached,element_type,tag,caller;classification)
    return cached,msh,block,positions
end

@inline function _mesh_selected_columns(cells::AbstractMatrix{Int32},
                                        positions)
    return positions===nothing ? axes(cells,2) : positions
end

function _mesh_query_tasks(task,num_tasks,caller::AbstractString)
    task_index=_mesh_query_integer(task,caller,"task")
    task_count=_mesh_query_integer(num_tasks,caller,"num_tasks")
    task_index>=0 || throw(ArgumentError(
        "$caller: task must be nonnegative"))
    task_count>=1 || throw(ArgumentError(
        "$caller: num_tasks must be positive"))
    return task_index,task_count
end

# Gmsh 4.15.2 contiguous-block partition
# (src/common/gmsh.cpp: `begin=(task*count)/numTasks`,
# `end=((task+1)*count)/numTasks` with truncating division). Positions are
# 0-based element slots; the returned 1-based `UnitRange` is already
# intersected with the populated prefix, so `task>=num_tasks` yields `1:0`
# exactly as Gmsh's empty `[begin,end)` range does. Products use `Int128` so
# adversarial task counts cannot wrap before the truncating division.
function _mesh_task_range(count::Int,task_index::Int,task_count::Int)
    (count<=0 || task_index>=task_count) && return 1:0
    first_element=
        Int(div(Int128(task_index)*Int128(count),Int128(task_count)))+1
    last_element=
        Int(div(Int128(task_index+1)*Int128(count),Int128(task_count)))
    last_element=min(last_element,count)
    first_element>last_element && return 1:0
    return first_element:last_element
end

# Select the caller-visible input-tag slice for quality queries, which Gmsh
# partitions over the requested tag vector rather than over cached positions.
# The container contract is checked here with the core message so invalid
# containers fail identically; tag contents are validated by
# `mesh_element_qualities` on the selected slice only, matching Gmsh, which
# leaves entries outside `[begin,end)` untouched.
function _mesh_task_tags(values,task_index::Int,task_count::Int,
                         caller::AbstractString)
    (values isa AbstractVector || values isa Tuple) || throw(ArgumentError(
        "$caller: element_tags must be a vector or tuple of integers"))
    values isa AbstractArray && Base.require_one_based_indexing(values)
    return values[_mesh_task_range(length(values),task_index,task_count)]
end

function _mesh_element_family(value,caller::AbstractString;unknown=:throw)
    value isa AbstractString || throw(ArgumentError(
        "$caller: family_name must be a string"))
    name=String(value)
    occursin('\0',name) && throw(ArgumentError(
        "$caller: family_name must not contain NUL"))
    normalized=lowercase(name)
    normalized=="point" && return :pnt
    normalized=="line" && return :lin
    normalized=="triangle" && return :tri
    normalized=="quadrangle" && return :qua
    normalized=="tetrahedron" && return :tet
    normalized=="hexahedron" && return :hex
    normalized=="prism" && return :pri
    normalized=="pyramid" && return :pyr
    normalized=="trihedron" && return :trih
    unknown===:throw || return unknown
    throw(ArgumentError(
        "$caller: unknown family_name $(repr(name)); expected Point, Line, " *
        "Triangle, Quadrangle, Tetrahedron, Hexahedron, Prism, Pyramid, or " *
        "Trihedron"))
end

function _get_element_type(family_name,order,serendip=false)
    caller="API.mesh.get_element_type"
    polynomial_order=_mesh_query_integer(order,caller,"order")
    incomplete=_mesh_query_bool(serendip,caller,"serendip")
    # `ElementType::getType` answers 0, with a warning, for a family name it
    # does not know ("Quadrilateral" is the name in the element properties,
    # "Quadrangle" the family).
    family=_mesh_element_family(family_name,caller;unknown=nothing)
    family===nothing && return Int32(0)
    return Int32(msh_type(
        family,polynomial_order;serendipity=incomplete))
end

function _get_element_properties(element_type)
    caller="API.mesh.get_element_properties"
    msh=_mesh_query_integer(element_type,caller,"element_type")
    properties=msh_properties(msh)
    return properties.name,Int32(properties.dim),Int32(properties.order),
           Int32(properties.num_nodes),properties.local_node_coordinates,
           Int32(properties.num_primary_nodes)
end

function _get_integration_points(element_type,integration_type)
    return mesh_integration_points(
        element_type,integration_type;
        caller="API.mesh.get_integration_points")
end

function _mesh_query_coordinate(value,caller::AbstractString,
                                name::AbstractString)
    value isa Real || throw(ArgumentError(
        "$caller: $name must be a real number"))
    value isa Bool && throw(ArgumentError(
        "$caller: $name must not be Bool"))
    converted=try
        Float64(value)
    catch err
        err isa InterruptException && rethrow()
        (err isa InexactError || err isa OverflowError || err isa MethodError) ||
            rethrow()
        throw(ArgumentError(
            "$caller: $name must be Float64-representable"))
    end
    isfinite(converted) || throw(ArgumentError(
        "$caller: $name must be finite"))
    return converted
end

function _mesh_query_point(x,y,z,caller::AbstractString)
    return (_mesh_query_coordinate(x,caller,"x"),
            _mesh_query_coordinate(y,caller,"y"),
            _mesh_query_coordinate(z,caller,"z"))
end

function _mesh_query_element_tag(mesh::Union{Mesh,MixedMesh},value,caller::AbstractString)
    tag=_mesh_query_integer(value,caller,"element_tag")
    _,_,total=_mesh_element_offsets(mesh)
    1<=tag<=total || throw(ArgumentError(
        "$caller: unknown element tag $value; expected a dense tag in 1:$total"))
    return tag
end

function _no_element_at_coordinates(caller::AbstractString,p)
    throw(ArgumentError(
        "$caller: no element found at ($(p[1]), $(p[2]), $(p[3]))"))
end

function _legacy_p2_local_coordinates(cached,overlay,tag::Int,p,caller;
                                      location=false)
    offset=_p2_tag_offset(cached,overlay)
    if offset<tag<=offset+size(_p2_cells(overlay),2)
        dimension=overlay isa P2TriMesh ? 2 : 3
        return _mixed_local_coordinates(overlay,_p2_cells(overlay),tag-offset,
            Int(_p2_etype(overlay)),dimension,dimension==2 ? :tri : :tet,
            tag,p,caller;location=location)
    end
    return _local_coordinates(cached,tag,p,caller)
end

function _legacy_p2_matching_tags!(matches,cached,overlay,p,dimension,tolerance,caller)
    empty!(matches)
    offset=_p2_tag_offset(cached,overlay)
    top_dimension=overlay isa P2TriMesh ? 2 : 3
    for (msh,dim,block_offset,cells,_) in _cache_catalog(cached)
        (dimension<0 || dim==dimension) || continue
        for cell in axes(cells,2)
            element=block_offset+cell
            coordinates,residual,_=_legacy_p2_local_coordinates(
                cached,overlay,element,p,caller;location=true)
            coordinates===nothing && continue
            family=offset<element<=offset+size(_p2_cells(overlay),2) ?
                (top_dimension==2 ? :tri : :tet) : msh_spec(msh).family
            _mixed_inside_reference(coordinates,residual,family,tolerance) &&
                push!(matches,element)
        end
    end
    return matches
end

function _legacy_p2_locate_elements(cached,overlay,p,dimension,strict,caller)
    matches=Int[]
    _legacy_p2_matching_tags!(matches,cached,overlay,p,dimension,
        MeshPointLocation.STRICT_REFERENCE_TOLERANCE,caller)
    if isempty(matches) && !strict
        for tolerance in MeshPointLocation.RELAXED_REFERENCE_TOLERANCES
            _legacy_p2_matching_tags!(matches,cached,overlay,p,dimension,tolerance,caller)
            isempty(matches) || break
        end
    end
    sort!(matches;by=element->(-Int(msh_dimension(
        mesh_element_record(cached,element).element_type)),element))
    return UInt64.(matches)
end

function _legacy_p2_element_record(cached,overlay,tag::Int)
    offset=_p2_tag_offset(cached,overlay)
    if offset<tag<=offset+size(_p2_cells(overlay),2)
        return (element_type=_p2_etype(overlay),
                node_tags=@view(_p2_cells(overlay)[:,tag-offset]))
    end
    return mesh_element_record(cached,tag)
end

function _get_element_by_coordinates(x,y,z,dim=-1,strict=false)
    caller="API.mesh.get_element_by_coordinates"
    return lock(STATE_LOCK) do
        cached,class=_mesh_query_pair_locked(caller)
        p=_mesh_query_point(x,y,z,caller)
        dimension=_mesh_query_dimension(dim,caller)
        strict_mode=_mesh_query_bool(strict,caller,"strict")
        overlay=_high_order_overlay(cached)
        if overlay===nothing
            # Gmsh's own search: the element `MElementOctree::find` returns and
            # the reference coordinates `MElement::xyz2uvw` gives for it.
            tree=_location_octree_locked(cached,class,caller)
            found=_location_find(tree,p,dimension,strict_mode,caller)
            if found!=0
                dense=tree.elements.dense[found]
                public=class===nothing ? nothing : class.public_tags
                located=mesh_element_record(cached,dense)
                return _cache_element_tag(public,dense),located.element_type,
                    _cache_node_tags(public,located.node_tags),
                    _location_uvw(tree.elements,found,p,caller)...
            end
        end
        if dimension==0
            point_mesh,point_tags=_public_point_locations(_model_locked(),cached,p,strict_mode,caller)
            if !isempty(point_tags)
                position=first(point_tags)
                coordinates,_,_=_local_coordinates(point_mesh,position,p,caller)
                return _cache_element_tag(point_mesh,position),Int32(15),
                    [_cache_node_tag(point_mesh,point_mesh.blocks[1].nodes[1,position])],coordinates...
            end
        end
        tags=overlay===nothing ? UInt64[] :
            _legacy_p2_locate_elements(cached,overlay,p,dimension,strict_mode,caller)
        if isempty(tags) && dimension<0
            point_mesh,point_tags=_public_point_locations(_model_locked(),cached,p,strict_mode,caller)
            if !isempty(point_tags)
                position=first(point_tags)
                coordinates,_,_=_local_coordinates(point_mesh,position,p,caller)
                return _cache_element_tag(point_mesh,position),Int32(15),
                    [_cache_node_tag(point_mesh,point_mesh.blocks[1].nodes[1,position])],coordinates...
            end
        end
        isempty(tags) && _no_element_at_coordinates(caller,p)
        table=class===nothing ? nothing : class.public_tags
        ordered=_mesh_public_location_order(cached,tags,table)
        element_tag=first(ordered)
        record=overlay===nothing ? mesh_element_record(cached,element_tag) :
            _legacy_p2_element_record(cached,overlay,Int(element_tag))
        coordinates,_,_=overlay===nothing ?
            _local_coordinates(cached,Int(element_tag),p,caller) :
            _legacy_p2_local_coordinates(cached,overlay,Int(element_tag),p,caller)
        return _cache_element_tag(table,element_tag),record.element_type,
            _cache_node_tags(table,record.node_tags),coordinates...
    end
end

function _get_elements_by_coordinates(x,y,z,dim=-1,strict=false)
    caller="API.mesh.get_elements_by_coordinates"
    return lock(STATE_LOCK) do
        cached,class=_mesh_query_pair_locked(caller)
        p=_mesh_query_point(x,y,z,caller)
        dimension=_mesh_query_dimension(dim,caller)
        strict_mode=_mesh_query_bool(strict,caller,"strict")
        overlay=_high_order_overlay(cached)
        table=class===nothing ? nothing : class.public_tags
        if overlay===nothing
            # `MElementOctree::findAll`, in the order it lists the elements.
            tree=_location_octree_locked(cached,class,caller)
            tags=UInt64[tree.elements.dense[found] for found in
                _location_find_all(tree,p,dimension,strict_mode,caller)]
            result=_cache_element_tags(table,tags)
        else
            tags=_legacy_p2_locate_elements(cached,overlay,p,dimension,strict_mode,caller)
            result=_cache_element_tags(table,_mesh_public_location_order(cached,tags,table))
        end
        if dimension in (-1,0)
            point_mesh,point_tags=_public_point_locations(_model_locked(),cached,p,strict_mode,caller)
            if point_mesh!==nothing && overlay===nothing
                for position in point_tags
                    tag=_cache_element_tag(point_mesh,position)
                    tag in result || push!(result,tag)
                end
            elseif point_mesh!==nothing
                append!(result,[_cache_element_tag(point_mesh,position) for position in point_tags])
                unique!(result)
                dimensions=Dict{UInt64,Int}()
                for element in tags
                    dimensions[_cache_element_tag(table,element)]=Int(msh_dimension(
                        mesh_element_record(cached,element).element_type))
                end
                for position in point_tags
                    get!(dimensions,_cache_element_tag(point_mesh,position),0)
                end
                sort!(result;by=tag->(-dimensions[tag],tag))
            end
        end
        isempty(result) && _no_element_at_coordinates(caller,p)
        return result
    end
end

function _mesh_public_location_order(mesh,tags,table=_mesh_public_tags(mesh))
    table===nothing && return tags
    return sort(tags;by=tag->(-Int(msh_dimension(mesh_element_record(mesh,tag).element_type)),
                             _cache_element_tag(table,tag)))
end

function _mesh_public_element_index(mesh,value,caller,
                                    class=_cached_classification_locked(mesh))
    _,_,total=_mesh_element_offsets(mesh)
    table=class===nothing ? nothing : class.public_tags
    return _cache_element_index(table,value,total,caller)
end

# `_mesh_public_element_index` of every tag of a list. The element count is
# taken once, and a tag that follows its predecessor in the mesh's tag table —
# the usual case for tags returned by `get_elements` — needs no search: the
# table holds each tag once, so the next position is the position.
function _mesh_public_element_indices(mesh,values,caller,
                                      class=_cached_classification_locked(mesh))
    _,_,total=_mesh_element_offsets(mesh)
    table=class===nothing ? nothing : class.public_tags
    indices=Vector{Int}(undef,length(values))
    if table isa _CachePublicTags
        tags=table.element_tags
        position=0
        for (slot,value) in enumerate(values)
            tag=_cache_checked_public_tag(value,caller,"element")
            next=position+1
            position=next<=length(tags) && tags[next]==tag ? next :
                _cache_element_index(table,value,total,caller)
            indices[slot]=position
        end
    else
        for (slot,value) in enumerate(values)
            indices[slot]=_cache_element_index(table,value,total,caller)
        end
    end
    return indices
end

function _get_local_coordinates_in_element(element_tag,x,y,z)
    caller="API.mesh.get_local_coordinates_in_element"
    return lock(STATE_LOCK) do
        public_tag=_mesh_query_uid(element_tag,caller,"element_tag")
        _native_lookup_require_element_locked(public_tag,caller)===nothing &&
            return (0.0,0.0,0.0)
        cached,class=_mesh_query_pair_locked(caller)
        p=_mesh_query_point(x,y,z,caller)
        point_mesh=_record_point_mesh(_model_locked(),cached,element_tag,caller)
        if point_mesh!==nothing
            coordinates,_,_=_local_coordinates(point_mesh,1,p,caller)
            return _require_local_coordinates(coordinates,caller,element_tag)
        end
        tag=_mesh_public_element_index(cached,element_tag,caller,class)
        overlay=_high_order_overlay(cached)
        # `MElement::xyz2uvw`, including what it leaves in the coordinates a
        # Curve or Surface element does not span.
        overlay===nothing && return _location_element_uvw(cached,tag,p,caller)
        coordinates,_,_=_legacy_p2_local_coordinates(cached,overlay,tag,p,caller)
        return _require_local_coordinates(coordinates,caller,tag)
    end
end

function _get_element_qualities(element_tags,quality_name="minSICN",
                                task=0,num_tasks=1)
    caller="API.mesh.get_element_qualities"
    return lock(STATE_LOCK) do
        cached,class=_mesh_query_pair_locked(caller)
        task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
        selected=_mesh_task_tags(element_tags,task_index,task_count,caller)
        present=_native_lookup_require_elements_locked(selected,caller)
        if !all(present)
            result=zeros(Float64,length(selected))
            for index in eachindex(selected)
                present[index] || continue
                result[index]=only(_get_element_qualities((selected[index],),quality_name))
            end
            return result
        end
        overlay=_high_order_overlay(cached)
        if overlay!==nothing
            name=MeshElementQuality._quality_name(quality_name,caller)
            offset=_p2_tag_offset(cached,overlay)
            result=Vector{Float64}(undef,length(selected))
            for (index,element) in enumerate(selected)
                position=_mesh_public_element_index(cached,element,caller,class)
                result[index]=offset<position<=offset+size(_p2_cells(overlay),2) ?
                    _legacy_p2_quality(overlay,position-offset,name,caller) :
                    only(mesh_element_qualities(cached,(position,),name))
            end
            return result
        end
        mesh_element_qualities(cached,
            _mesh_public_element_indices(cached,selected,caller,class),quality_name)
    end
end

# Evaluate a retained legacy overlay directly. The shared mixed-cell writer
# needs only its actual coordinates/connectivity, so no copied cache is needed.
function _legacy_p2_jacobians(overlay,local_coord,positions,offset::Int,caller)
    local_coordinates,point_count=
        MeshReferenceGeometry._checked_local_coordinates(local_coord,caller)
    cells=_p2_cells(overlay)
    selected=if positions isa UnitRange{Int}
        MeshReferenceGeometry._checked_element_range(positions,size(cells,2),caller)
        positions
    else
        MeshReferenceGeometry._checked_element_positions(positions,size(cells,2),caller)
    end
    (point_count==0 || isempty(selected)) && return Float64[],Float64[],Float64[]
    results=MeshReferenceGeometry._allocate_results(length(selected),point_count,caller)
    _mixed_write_jacobians!(results...,overlay,cells,selected,offset,
        Int(_p2_etype(overlay)),local_coordinates,point_count,caller)
    return results
end

function _get_jacobians(element_type,local_coord,tag=-1,task=0,num_tasks=1)
    caller="API.mesh.get_jacobians"
    return lock(STATE_LOCK) do
        cached,class=_mesh_query_pair_locked(caller)
        if _mesh_query_integer(element_type,caller,"element_type")==15
            point_mesh=_public_point_query_mesh(_model_locked(),cached,
                _mesh_query_integer(tag,caller,"tag"),caller)
            task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
            if point_mesh!==nothing
                return mesh_jacobians(point_mesh,15,local_coord,
                    _mesh_task_range(length(point_mesh.blocks[1].tags),task_index,task_count))
            end
        end
        overlay=_high_order_overlay(cached)
        if overlay!==nothing
            requested=_mesh_query_integer(element_type,caller,"element_type")
            if requested==_p2_etype(overlay)
                _,_,positions=_mesh_query_type_block(cached,
                    Int(_p2_skeleton_etype(overlay)),tag,caller;classification=class)
                task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
                selected=positions===nothing ? _mesh_task_range(
                    size(_p2_cells(overlay),2),task_index,task_count) :
                    positions[_mesh_task_range(length(positions),task_index,task_count)]
                return _legacy_p2_jacobians(overlay,local_coord,selected,
                    _p2_tag_offset(cached,overlay),caller)
            elseif requested==_p2_skeleton_etype(overlay)
                # This family is replaced in the public element product.
                _mesh_query_type_block(cached,requested,tag,caller;classification=class)
                _mesh_query_tasks(task,num_tasks,caller)
                return _legacy_p2_jacobians(overlay,local_coord,1:0,
                    _p2_tag_offset(cached,overlay),caller)
            end
        end
        msh,block,positions=_mesh_query_type_block(
            cached,element_type,tag,caller;classification=class)
        task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
        if positions!==nothing
            selected=_mesh_task_range(
                length(positions),task_index,task_count)
            composed=_mesh_query_composed_jacobians(cached,class,msh,local_coord,positions[selected],caller)
            composed===nothing || return composed
            return mesh_jacobians(
                cached,msh,local_coord,positions[selected])
        end
        count=block===nothing ? 0 : size(block[2],2)
        selected=_mesh_task_range(count,task_index,task_count)
        composed=_mesh_query_composed_jacobians(cached,class,msh,local_coord,selected,caller)
        composed===nothing || return composed
        mesh_jacobians(
            cached,msh,local_coord,selected)
    end
end

function _get_jacobian(element_tag,local_coord)
    caller="API.mesh.get_jacobian"
    return lock(STATE_LOCK) do
        public_tag=_mesh_query_uid(element_tag,caller,"element_tag")
        _native_lookup_require_element_locked(public_tag,caller)===nothing &&
            return Float64[],Float64[],Float64[]
        cached,class=_mesh_query_pair_locked(caller)
        point_mesh=_record_point_mesh(_model_locked(),cached,element_tag,caller)
        point_mesh===nothing || return mesh_jacobian(point_mesh,1,local_coord)
        tag=_mesh_public_element_index(cached,element_tag,caller,class)
        composed=_mesh_query_composed_jacobian(cached,class,tag,local_coord,caller)
        composed===nothing || return composed
        overlay=_high_order_overlay(cached)
        if overlay!==nothing
            offset=_p2_tag_offset(cached,overlay)
            if offset<tag<=offset+size(_p2_cells(overlay),2)
                cell=tag-offset
                return _legacy_p2_jacobians(overlay,local_coord,cell:cell,offset,caller)
            end
        end
        mesh_jacobian(cached,tag,local_coord)
    end
end

function _get_basis_functions(element_type,local_coord,function_space_type,
                              wanted_orientations=Int32[])
    native=_native_cell_basis_functions(element_type,local_coord,function_space_type,
                                        wanted_orientations)
    native===nothing || return native
    return mesh_basis_functions(
        element_type,local_coord,function_space_type,wanted_orientations;
        caller="API.mesh.get_basis_functions")
end

function _get_number_of_orientations(element_type,function_space_type)
    return mesh_number_of_orientations(
        element_type,function_space_type;
        caller="API.mesh.get_number_of_orientations")
end

function _get_basis_functions_orientation(element_type,function_space_type,
                                          tag=-1,task=0,num_tasks=1)
    caller="API.mesh.get_basis_functions_orientation"
    return lock(STATE_LOCK) do
        cached,class=_mesh_query_pair_locked(caller)
        if _mesh_query_integer(element_type,caller,"element_type")==15
            point_mesh=_public_point_query_mesh(_model_locked(),cached,
                _mesh_query_integer(tag,caller,"tag"),caller)
            task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
            if point_mesh!==nothing
                return mesh_basis_orientations(point_mesh,15,function_space_type,
                    _mesh_task_range(length(point_mesh.blocks[1].tags),task_index,task_count);caller)
            end
        end
        query_mesh,msh,block,positions=_published_mesh_query_type_block(
            cached,element_type,tag,caller;classification=class)
        task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
        if query_mesh isa Union{P2TriMesh,P2Mesh}
            count=positions===nothing ? size(block[2],2) : length(positions)
            task_columns=_mesh_task_range(count,task_index,task_count)
            selected=positions===nothing ? task_columns : positions[task_columns]
            return _legacy_p2_basis_orientations(query_mesh,selected,
                function_space_type;caller=caller)
        end
        public=_mesh_query_detached_public(cached,class)
        if public!==nothing
            query_space=MeshFunctionSpaces._function_space(function_space_type,caller)
            _,query_family,_,_=MeshFunctionSpaces._orientation_element_contract(msh,query_space,caller)
            block===nothing && return Int32[]
            query_count=positions===nothing ? size(block[2],2) : length(positions)
            query_columns=_mesh_task_range(query_count,task_index,task_count)
            query_selected=positions===nothing ? query_columns : positions[query_columns]
            return Int32[_mixed_cell_orientation(cached,block[2],cell,query_space,query_family,public) for cell in query_selected]
        end
        if cached isa Mesh && _mesh_public_tags(cached)!==nothing
            space=MeshFunctionSpaces._function_space(function_space_type,caller)
            _,family,_,_=MeshFunctionSpaces._orientation_element_contract(msh,space,caller)
            block===nothing && return Int32[]
            count=positions===nothing ? size(block[2],2) : length(positions)
            task_columns=_mesh_task_range(count,task_index,task_count)
            selected=positions===nothing ? task_columns : positions[task_columns]
            return Int32[_mixed_cell_orientation(cached,block[2],cell,space,family) for cell in selected]
        end
        if positions!==nothing
            selected=_mesh_task_range(
                length(positions),task_index,task_count)
            return mesh_basis_orientations(
                cached,msh,function_space_type,
                positions[selected];caller=caller)
        end
        count=block===nothing ? 0 : size(block[2],2)
        mesh_basis_orientations(
            cached,msh,function_space_type,
            _mesh_task_range(count,task_index,task_count);caller=caller)
    end
end

function _get_basis_functions_orientation_for_element(
    element_tag,function_space_type)
    caller="API.mesh.get_basis_functions_orientation_for_element"
    return lock(STATE_LOCK) do
        cached,class=_mesh_query_pair_locked(caller)
        point_mesh=_record_point_mesh(_model_locked(),cached,element_tag,caller)
        point_mesh===nothing || return mesh_basis_orientation(point_mesh,1,function_space_type;caller)
        tag=_mesh_public_element_index(cached,element_tag,caller,class)
        overlay=_high_order_overlay(cached)
        if overlay!==nothing
            offset=_p2_tag_offset(cached,overlay)
            if offset<tag<=offset+size(_p2_cells(overlay),2)
                return only(_legacy_p2_basis_orientations(overlay,
                    tag-offset:tag-offset,function_space_type;caller=caller))
            end
        end
        public=_mesh_query_detached_public(cached,class)
        if public!==nothing
            query_msh,_,query_cells,query_cell,_=_mixed_query_reference(cached,tag,caller;
                require_reference=false)
            query_space=MeshFunctionSpaces._function_space(function_space_type,caller)
            _,query_family,_,_=MeshFunctionSpaces._orientation_element_contract(query_msh,query_space,caller)
            return _mixed_cell_orientation(cached,query_cells,query_cell,query_space,query_family,public)
        end
        if cached isa Mesh && _mesh_public_tags(cached)!==nothing
            record=mesh_element_record(cached,tag)
            space=MeshFunctionSpaces._function_space(function_space_type,caller)
            _,family,_,_=MeshFunctionSpaces._orientation_element_contract(Int(record.element_type),space,caller)
            cells=reshape(Int32.(record.node_tags),length(record.node_tags),1)
            return _mixed_cell_orientation(cached,cells,1,space,family)
        end
        return mesh_basis_orientation(cached,tag,function_space_type;caller=caller)
    end
end

function _get_number_of_keys(element_type,function_space_type)
    return mesh_number_of_keys(
        element_type,function_space_type;
        caller="API.mesh.get_number_of_keys")
end

# Hierarchical key queries need the edge catalog whenever the basis owns edge
# functions and the face catalog whenever it owns face functions; both are
# populated incrementally exactly like Gmsh's addMEdge/addMFace calls inside
# getKeys.
function _hierarchical_key_catalog_needs(function_space_type,family::Symbol)
    space=MeshFunctionSpaces._function_space(
        function_space_type,"API.mesh key query")
    space.hierarchical || return false,false
    counts=space.key_dimension==0 ?
        MeshFunctionSpaces._h1_counts(family,space.key_order) :
        MeshFunctionSpaces._hcurl_counts(family,space.key_order)
    return counts.edge>0,counts.face>0
end

function _get_keys(element_type,function_space_type,tag=-1,
                   return_coord=true)
    caller="API.mesh.get_keys"
    return lock(STATE_LOCK) do
        cached,class=_mesh_query_pair_locked(caller)
        if _mesh_query_integer(element_type,caller,"element_type")==15
            point_mesh=_public_point_query_mesh(_model_locked(),cached,
                _mesh_query_integer(tag,caller,"tag"),caller)
            point_mesh===nothing || return mesh_keys(point_mesh,15,function_space_type,
                LAST_MESH_EDGES[],LAST_MESH_FACES[];return_coord,caller)
        end
        query_mesh,msh,block,positions=_published_mesh_query_type_block(
            cached,element_type,tag,caller;classification=class)
        needs_edges,needs_faces=_hierarchical_key_catalog_needs(
            function_space_type,msh_spec(msh).family)
        edge_replacement,face_replacement=_mesh_query_key_catalogs(cached,class)
        selected_cells=nothing
        if block!==nothing
            _,cells=block
            selected_cells=positions===nothing ? cells :
                cells[:,positions]
            if needs_edges
                edge_replacement=_mesh_edge_topology_for_cells(
                    cached,edge_replacement,selected_cells,msh)
            end
            if needs_faces
                face_replacement=_mesh_face_topology_for_key_cells(
                    cached,face_replacement,selected_cells,msh,function_space_type)
            end
        end
        result=if query_mesh isa Union{P2TriMesh,P2Mesh}
            _legacy_p2_keys(query_mesh,
                _mesh_selected_columns(block[2],positions),block[1],
                function_space_type,edge_replacement,face_replacement;
                return_coord=return_coord,caller=caller)
        elseif positions===nothing
            mesh_keys(
                cached,msh,function_space_type,edge_replacement,
                face_replacement;
                return_coord=return_coord,caller=caller)
        else
            mesh_keys(
                cached,msh,function_space_type,positions,edge_replacement,
                face_replacement;
                return_coord=return_coord,caller=caller)
        end
        block!==nothing || return result
        cached===LAST_MESH[] && needs_edges && (LAST_MESH_EDGES[]=edge_replacement)
        cached===LAST_MESH[] && needs_faces && (LAST_MESH_FACES[]=face_replacement)
        public=_mesh_query_detached_public(cached,class)
        return public!==nothing ? _native_public_keys(cached,result,msh,function_space_type,public) :
            cached isa Mesh && query_mesh===cached ?
                _native_public_keys(cached,result,msh,function_space_type) : result
    end
end

function _get_keys_for_element(element_tag,function_space_type,
                               return_coord=true)
    caller="API.mesh.get_keys_for_element"
    return lock(STATE_LOCK) do
        public_tag=_mesh_query_uid(element_tag,caller,"element_tag")
        _native_lookup_require_element_locked(public_tag,caller)===nothing &&
            return Int32[],UInt64[],Float64[]
        cached,class=_mesh_query_pair_locked(caller)
        point_mesh=_record_point_mesh(_model_locked(),cached,element_tag,caller)
        point_mesh===nothing || return mesh_keys_for_element(point_mesh,1,function_space_type,
            LAST_MESH_EDGES[],LAST_MESH_FACES[];return_coord,caller)
        tag=_mesh_public_element_index(cached,element_tag,caller,class)
        overlay=_high_order_overlay(cached)
        record=overlay===nothing ? mesh_element_record(cached,tag) :
            _legacy_p2_element_record(cached,overlay,tag)
        needs_edges,needs_faces=_hierarchical_key_catalog_needs(
            function_space_type,msh_spec(Int(record.element_type)).family)
        edge_replacement,face_replacement=_mesh_query_key_catalogs(cached,class)
        cells=reshape(Int32.(record.node_tags),length(record.node_tags),1)
        if needs_edges
            edge_replacement=_mesh_edge_topology_for_cells(
                cached,edge_replacement,cells,Int(record.element_type))
        end
        if needs_faces
            face_replacement=_mesh_face_topology_for_key_cells(
                cached,face_replacement,cells,Int(record.element_type),function_space_type)
        end
        result=if overlay!==nothing && record.element_type==_p2_etype(overlay)
            offset=_p2_tag_offset(cached,overlay)
            _legacy_p2_keys(overlay,tag-offset:tag-offset,offset,
                function_space_type,edge_replacement,face_replacement;
                return_coord=return_coord,caller=caller)
        else
            mesh_keys_for_element(
                cached,tag,function_space_type,edge_replacement,face_replacement;
                return_coord=return_coord,caller=caller)
        end
        cached===LAST_MESH[] && needs_edges && (LAST_MESH_EDGES[]=edge_replacement)
        cached===LAST_MESH[] && needs_faces && (LAST_MESH_FACES[]=face_replacement)
        public=_mesh_query_detached_public(cached,class)
        return public!==nothing ?
            _native_public_keys(cached,result,Int(record.element_type),function_space_type,public) :
            cached isa Mesh && (overlay===nothing || record.element_type!=_p2_etype(overlay)) ?
                _native_public_keys(cached,result,Int(record.element_type),function_space_type) : result
    end
end

function _get_keys_information(type_keys,entity_keys,element_type,
                               function_space_type)
    return mesh_keys_information(
        type_keys,entity_keys,element_type,function_space_type;
        caller="API.mesh.get_keys_information")
end

function _create_edges(dim_tags=())
    caller="API.mesh.create_edges"
    return _joined_mesh_change(caller) do
        cached=_cached_mesh_locked(caller)
        pairs=_mesh_parse_dim_tags(dim_tags,caller)
        class=_cached_classification_locked(cached)
        if isempty(pairs)
            # Edges are numbered at their first use while walking the entities
            # by dimension and tag, as `createEdges` does.
            LAST_MESH_EDGES[]=_mesh_edge_topology_in_entity_order(
                cached,class,LAST_MESH_EDGES[])
            return nothing
        end
        class===nothing && throw(ArgumentError(
            "$caller: entity-selective topology creation requires mesh " *
            "classification metadata; pass an empty collection for the " *
            "complete cache"))
        _mesh_selected_entities(_model_locked(),class,pairs,caller)
        LAST_MESH_EDGES[]=_mesh_edge_topology_in_entity_order(
            cached,class,LAST_MESH_EDGES[];selected=pairs)
        nothing
    end
end

function _create_faces(dim_tags=())
    caller="API.mesh.create_faces"
    return _joined_mesh_change(caller) do
        cached=_cached_mesh_locked(caller)
        pairs=_mesh_parse_dim_tags(dim_tags,caller)
        class=_cached_classification_locked(cached)
        if isempty(pairs)
            LAST_MESH_FACES[]=_mesh_face_topology_in_entity_order(
                cached,class,LAST_MESH_FACES[])
            return nothing
        end
        class===nothing && throw(ArgumentError(
            "$caller: entity-selective topology creation requires mesh " *
            "classification metadata; pass an empty collection for the " *
            "complete cache"))
        _mesh_selected_entities(_model_locked(),class,pairs,caller)
        LAST_MESH_FACES[]=_mesh_face_topology_in_entity_order(
            cached,class,LAST_MESH_FACES[];selected=pairs)
        nothing
    end
end

function _mesh_public_node_indices(cached,values,caller)
    table=_mesh_public_tags(cached)
    table===nothing && return values
    (values isa AbstractVector || values isa Tuple) || throw(ArgumentError(
        "$caller: node tags must be a vector or tuple"))
    return [_cache_node_index(table,value,nnodes(cached),caller) for value in values]
end

function _add_edges(edge_tags,edge_nodes)
    caller="API.mesh.add_edges"
    return lock(STATE_LOCK) do
        cached=_cached_mesh_locked(caller)
        replacement=_mesh_add_edges(
            LAST_MESH_EDGES[],cached,edge_tags,
            _mesh_public_node_indices(cached,edge_nodes,caller),caller)
        LAST_MESH_EDGES[]=replacement
        nothing
    end
end

function _add_faces(face_type,face_tags,face_nodes)
    caller="API.mesh.add_faces"
    return lock(STATE_LOCK) do
        cached=_cached_mesh_locked(caller)
        replacement=_mesh_add_faces(
            LAST_MESH_FACES[],cached,face_type,face_tags,
            _mesh_public_node_indices(cached,face_nodes,caller),caller)
        LAST_MESH_FACES[]=replacement
        nothing
    end
end

function _get_edges(node_tags)
    caller="API.mesh.get_edges"
    return lock(STATE_LOCK) do
        cached=_cached_mesh_locked(caller)
        nodes=_mesh_public_node_indices(cached,node_tags,caller)
        tags,orientation=_mesh_edges(LAST_MESH_EDGES[],cached,nodes,caller)
        if _mesh_public_tags(cached)!==nothing
            for index in eachindex(orientation)
                orientation[index]=node_tags[2index-1]<node_tags[2index] ? Int32(1) : Int32(-1)
            end
        end
        return tags,orientation
    end
end

function _get_faces(face_type,node_tags)
    caller="API.mesh.get_faces"
    return lock(STATE_LOCK) do
        cached=_cached_mesh_locked(caller)
        _mesh_faces(LAST_MESH_FACES[],cached,face_type,
            _mesh_public_node_indices(cached,node_tags,caller),caller)
    end
end

function _get_all_edges()
    return lock(STATE_LOCK) do
        cached=_cached_mesh_locked("API.mesh.get_all_edges")
        tags,nodes=_mesh_all_edges(LAST_MESH_EDGES[])
        return tags,_cache_node_tags(_mesh_public_tags(cached),nodes)
    end
end

function _get_all_faces(face_type)
    return lock(STATE_LOCK) do
        cached=_cached_mesh_locked("API.mesh.get_all_faces")
        tags,nodes=_mesh_all_faces(
            LAST_MESH_FACES[],face_type,"API.mesh.get_all_faces")
        return tags,_cache_node_tags(_mesh_public_tags(cached),nodes)
    end
end

function _mesh_nodes_for_cells(mesh::Union{Mesh,MixedMesh,P2TriMesh,P2Mesh},cells::Matrix{Int32})
    count=length(cells)
    coordinate_count=Base.checked_mul(3,count)
    node_tags=Vector{UInt64}(undef,count)
    coordinates=Vector{Float64}(undef,coordinate_count)
    cursor=0
    @inbounds for cell in axes(cells,2),local_node in axes(cells,1)
        cursor+=1
        node_index=Int(cells[local_node,cell])
        node_tags[cursor]=UInt64(node_index)
        offset=3cursor-3
        coordinates[offset+1]=mesh.coords[1,node_index]
        coordinates[offset+2]=mesh.coords[2,node_index]
        coordinates[offset+3]=mesh.coords[3,node_index]
    end
    return node_tags,coordinates
end

function _mesh_barycenters(mesh::Union{Mesh,MixedMesh,P2TriMesh,P2Mesh},cells::AbstractMatrix{Int32},fast::Bool,
                           caller::AbstractString)
    nodes_per_element=size(cells,1)
    count=size(cells,2)
    result=Vector{Float64}(undef,Base.checked_mul(3,count))
    weight=fast ? 1.0 : inv(Float64(nodes_per_element))
    @inbounds for cell in 1:count,axis in 1:3
        value=0.0
        for local_node in 1:nodes_per_element
            value=muladd(weight,
                         mesh.coords[axis,Int(cells[local_node,cell])],value)
        end
        isfinite(value) || throw(ArgumentError(
            "$caller: element $cell coordinate sum is not Float64-representable"))
        result[3cell-3+axis]=value
    end
    return result
end

function _mesh_pattern_nodes(cells::AbstractMatrix{Int32},patterns)
    isempty(patterns) && return UInt64[]
    pattern_width=length(first(patterns))
    per_element=Base.checked_mul(length(patterns),pattern_width)
    count=Base.checked_mul(size(cells,2),per_element)
    result=Vector{UInt64}(undef,count)
    cursor=0
    @inbounds for cell in axes(cells,2),pattern in patterns,
                  local_node in pattern
        cursor+=1
        result[cursor]=UInt64(cells[local_node,cell])
    end
    return result
end

function _mesh_element_data(mesh::Mesh,dimension::Int)
    triangle_offset,tetrahedron_offset,_=_mesh_element_offsets(mesh)
    blocks=((Int32(1),1,0,mesh.segs),
            (Int32(2),2,triangle_offset,mesh.tris),
            (Int32(4),3,tetrahedron_offset,mesh.tets))
    element_types=Int32[]
    element_tags=Vector{Vector{UInt64}}()
    node_tags=Vector{Vector{UInt64}}()
    for (element_type,block_dimension,offset,cells) in blocks
        (dimension<0 || dimension==block_dimension) || continue
        count=size(cells,2)
        count==0 && continue
        push!(element_types,element_type)
        push!(element_tags,_mesh_dense_tags(offset,count))
        push!(node_tags,UInt64.(vec(cells)))
    end
    return element_types,element_tags,node_tags
end

function _mesh_element_types(mesh::Mesh,dimension::Int)
    result=Int32[]
    (dimension<0 || dimension==1) && nsegs(mesh)>0 && push!(result,Int32(1))
    (dimension<0 || dimension==2) && ntris(mesh)>0 && push!(result,Int32(2))
    (dimension<0 || dimension==3) && ntets(mesh)>0 && push!(result,Int32(4))
    return result
end

# The node rows of every owner in one pass over an owner column: `rows` holds
# each owner's rows in increasing order, owner `id` at `start[id]:start[id+1]-1`.
# Queries that visit many entities (or one entity and its boundary closure)
# read rows here instead of scanning the column once per entity, which made
# them cost the node count times the entity count. Built per query from the
# current column; generated columns hold an entity's rows in runs, so the
# owner table is consulted once per run.
struct _OwnerRowIndex{K}
    ids::Dict{K,Int}
    start::Vector{Int}
    rows::Vector{Int}
    # `false` when built for selected owners only: others are not listed.
    complete::Bool
end

function _owner_row_index(owners::AbstractVector{K}) where K
    ids=Dict{K,Int}()
    counts=Int[]
    slots=Vector{Int32}(undef,length(owners))
    previous=nothing;id=0
    @inbounds for row in eachindex(owners)
        owner=owners[row]
        if previous===nothing || owner!=previous
            id=get!(ids,owner,length(ids)+1)
            id>length(counts) && push!(counts,0)
            previous=owner
        end
        counts[id]+=1;slots[row]=Int32(id)
    end
    start=Vector{Int}(undef,length(counts)+1);start[1]=1
    for id in eachindex(counts);start[id+1]=start[id]+counts[id];end
    rows=Vector{Int}(undef,length(owners))
    next=start[1:end-1]
    @inbounds for row in eachindex(owners)
        id=slots[row];rows[next[id]]=row;next[id]+=1
    end
    return _OwnerRowIndex{K}(ids,start,rows,true)
end

# The same index restricted to the owners in `wanted` (one entity and its
# boundary closure): one pass, storage for their rows only.
function _owner_row_index(owners::AbstractVector{K},wanted) where K
    ids=Dict{K,Int}()
    for owner in wanted
        haskey(ids,owner) || (ids[owner]=length(ids)+1)
    end
    buckets=[Int[] for _ in 1:length(ids)]
    previous=nothing;bucket=0
    @inbounds for row in eachindex(owners)
        owner=owners[row]
        if previous===nothing || owner!=previous
            bucket=get(ids,owner,0);previous=owner
        end
        bucket==0 || push!(buckets[bucket],row)
    end
    start=Vector{Int}(undef,length(buckets)+1);start[1]=1
    for id in eachindex(buckets);start[id+1]=start[id]+length(buckets[id]);end
    return _OwnerRowIndex{K}(ids,start,reduce(vcat,buckets;init=Int[]),false)
end

# The rows of `owner` as a new vector (callers append to it).
function _owner_rows(index::_OwnerRowIndex,owner)
    id=get(index.ids,owner,0)
    id==0 && return Int[]
    return index.rows[index.start[id]:index.start[id+1]-1]
end

_entity_node_index(class::_MeshClassification)=_owner_row_index(class.node_entities)

# The node rows of `(dim, tag)` and of its boundary closure in the classification.
function _entity_closure_node_index(class::_MeshClassification,dim::Int,tag::Int32)
    surfaces,curves,points=_boundary_entities_gmsh_order(dim,tag) do child_dim,child
        get(class.boundaries,(child_dim,Int32(child)),Int32[])
    end
    wanted=Tuple{Int,Int32}[(dim,tag)]
    for (child_dim,tags) in ((2,surfaces),(1,curves),(0,points)),child in tags
        push!(wanted,(child_dim,Int32(child)))
    end
    return _owner_row_index(class.node_entities,wanted)
end

# Node indices classified on `(dim, tag)`, in node-tag order.
function _mesh_entity_node_positions(class::_MeshClassification,
                                     key::Tuple{Int,Int32};node_index=nothing)
    node_index!==nothing && (node_index.complete || haskey(node_index.ids,key)) &&
        return _owner_rows(node_index,key)
    return findall(==(key),class.node_entities)
end

# Boundary entities whose nodes Gmsh's `_getAdditionalNodesOnBoundary` appends
# after an entity's own nodes, in its order: the Surfaces of a Volume as
# listed; then the Curves — as listed for a Surface, in first-use order across
# the Surfaces for a Volume (`GRegion::edges`); then the Points — begin and end
# for a Curve (both, even when they coincide), and for a Surface or Volume the
# tag-ordered set of its Curves' Points (`GFace::vertices`, `GRegion::vertices`).
# `children(dim, tag)` returns the unsigned boundary tags of one entity.
function _boundary_entities_gmsh_order(children::F,dim::Int,tag::Integer) where F
    surfaces=dim==3 ? collect(Int,children(3,tag)) : Int[]
    curves=Int[]
    if dim==2
        append!(curves,children(2,tag))
    elseif dim==3
        for surface in surfaces, curve in children(2,surface)
            curve in curves || push!(curves,curve)
        end
    end
    points=Int[]
    if dim==1
        append!(points,children(1,tag))
    else
        for curve in curves
            append!(points,children(1,curve))
        end
        sort!(unique!(points))
    end
    return surfaces,curves,points
end

# Ordered node indices for one entity: its own classified nodes first, then
# its boundary entities' nodes in Gmsh's `includeBoundary` emission order.
function _mesh_entity_nodes_with_boundary(class::_MeshClassification,
                                          dim::Int,tag::Int32;node_index=nothing)
    order=_mesh_entity_node_positions(class,(dim,tag);node_index)
    surfaces,curves,points=_boundary_entities_gmsh_order(dim,tag) do child_dim,child
        get(class.boundaries,(child_dim,Int32(child)),Int32[])
    end
    for (child_dim,tags) in ((2,surfaces),(1,curves),(0,points)), child in tags
        append!(order,_mesh_entity_node_positions(class,(child_dim,Int32(child));node_index))
    end
    return order
end

# Parametric value Gmsh reports for a boundary node of a discrete Curve that
# has no geometry (`reparamMeshVertexOnEdge` with `discreteEdge::parBounds`):
# the begin Point's node is at 0 and the end Point's node at the upper bound,
# which for an empty discretization is `double(size_t(0) - 1)`.
const _DISCRETE_CURVE_END_PARAMETER=Float64(typemax(UInt64))
function _discrete_curve_end_points(model::GeoModel,tag::Integer)
    record=get(model.discrete,(1,Int(tag)),nothing)
    record===nothing && return 0,0
    points=Int[bound[2] for bound in record.boundary if bound[1]==0]
    length(points)>=2 && return abs(points[1]),abs(points[2])
    length(points)==1 || return 0,0
    return points[1]>0 ? (points[1],0) : (0,-points[1])
end

# Parameters Gmsh reports for a node of the boundary entity `owner` when the
# queried discrete Curve or Surface `(dim, tag)` has no geometry: a Surface
# answers `(-1, -1)` (`discreteFace::parFromPoint` finds no parametrization),
# a Curve answers the bound of the end the node sits on, begin first.
function _append_discrete_boundary_parameter!(values::Vector{Float64},model::GeoModel,
                                              dim::Int,tag::Integer,owner)
    record=get(model.discrete,(dim,Int(tag)),nothing)
    (record===nothing || record.geometry_parametrized) && return values
    if dim==2
        push!(values,-1.0,-1.0)
    elseif dim==1 && owner[1]==0
        begin_point,end_point=_discrete_curve_end_points(model,tag)
        owner[2]==begin_point ? push!(values,0.0) :
            owner[2]==end_point && push!(values,_DISCRETE_CURVE_END_PARAMETER)
    end
    return values
end

# Entities of `dimension` known to the classification: any entity that owns
# nodes or appears in the boundary map.
function _mesh_classified_entities(class::_MeshClassification,dimension::Int;node_index=nothing)
    tags=Set{Int32}()
    if node_index===nothing || !node_index.complete
        # An entity's rows form runs: insert once per run.
        previous=nothing
        for key in class.node_entities
            key===previous && continue
            previous=key
            key[1]==dimension && push!(tags,key[2])
        end
    else
        for (entity_dim,entity_tag) in keys(node_index.ids)
            entity_dim==dimension && push!(tags,entity_tag)
        end
    end
    for (entity_dim,entity_tag) in keys(class.boundaries)
        entity_dim==dimension && push!(tags,entity_tag)
    end
    return sort!(collect(tags))
end

function _mesh_nodes_payload(mesh::Union{Mesh,MixedMesh},indices::Vector{Int})
    count=length(indices)
    node_tags=_cache_node_tags(_mesh_public_tags(mesh),indices)
    coordinates=Vector{Float64}(undef,Base.checked_mul(3,count))
    @inbounds for position in 1:count,axis in 1:3
        coordinates[3position-3+axis]=mesh.coords[axis,indices[position]]
    end
    return node_tags,coordinates
end

# The parameters on the native carrier `(dim, tag)` of the nodes in `indices`
# it does not own, in order, from one parametrization call (`dim` values per
# node); `nothing` when there are none or the call fails, so the caller's
# per-node route reproduces the first error exactly.
function _mesh_batched_parameters(model::GeoModel,mesh,class,dim::Int,tag::Int,
                                  indices::Vector{Int})
    isempty(indices) && return nothing
    key=(dim,Int32(tag))
    count=0
    for index in indices
        class.node_entities[index]==key || (count+=1)
    end
    count==0 && return nothing
    coordinates=Vector{Float64}(undef,Base.checked_mul(3,count))
    position=0
    for index in indices
        class.node_entities[index]==key && continue
        for axis in 1:3
            coordinates[position+axis]=mesh.coords[axis,index]
        end
        position+=3
    end
    result=try
        _api_model_parametrization(model,dim,tag,coordinates)
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
    length(result)==dim*count || return nothing
    return result
end

# Flat parametric coordinates of the node positions in `indices` on the entity
# `(dim, tag)`, matching Gmsh's `returnParametricCoord` output: one `u` per node
# on a Curve, `(u, v)` per node on a Surface, and nothing for Points, Volumes, or
# all-dimension queries since they own no parametrization. Tagged caches retain
# their stored parameters; legacy native caches compute the owning entity's
# inverse, including the ruled evaluator used by extruded laterals.
function _mesh_entity_parameters(model::GeoModel,mesh::Union{Mesh,MixedMesh,P2TriMesh,P2Mesh},dim::Int,tag::Int,
                                 indices::Vector{Int})
    (dim==1 || dim==2) || return Float64[]
    class=mesh isa Union{Mesh,MixedMesh} ? _cached_classification_locked(mesh) : nothing
    if class!==nothing
        values=Float64[]
        # Nodes of other entities on a native carrier take parameters computed
        # on it. The parametrization is per point, so one call for all of them
        # gives each node's parameters; a call per node resolved the carrier's
        # geometry again each time (about 2 us and 5 KiB per boundary node).
        computed=haskey(model.discrete,(dim,tag)) ? nothing :
            _mesh_batched_parameters(model,mesh,class,dim,tag,indices)
        position=0
        for index in indices
            if class.node_entities[index]==(dim,Int32(tag))
                parameter=class.node_parametric[index]
                parameter===nothing || append!(values,@view parameter[1:min(dim,length(parameter))])
            elseif !haskey(model.discrete,(dim,tag))
                if computed===nothing
                    append!(values,_api_model_parametrization(model,dim,tag,
                        collect(@view mesh.coords[:,index])))
                else
                    append!(values,@view computed[position+1:position+dim])
                    position+=dim
                end
            else
                _append_discrete_boundary_parameter!(values,model,dim,tag,
                    class.node_entities[index])
            end
        end
        return values
    end
    if mesh isa Mesh
        class=_cached_classification_locked(mesh)
        if class!==nothing
            values=Float64[]
            for index in indices
                if class.node_entities[index]==(dim,Int32(tag))
                    parameter=class.node_parametric[index]
                    parameter!==nothing && length(parameter)==dim && append!(values,parameter)
                else
                    append!(values,_api_model_parametrization(model,dim,tag,
                        collect(@view mesh.coords[:,index])))
                end
            end
            return values
        end
    end
    if mesh isa MixedMesh && mesh.entity_data!==nothing
        stored=mesh.entity_data.node_parametric
        table=_mesh_public_tags(mesh)
        if table!==nothing
            values=Float64[]
            for index in indices
                parameter=stored[index]
                if mesh.entity_data.node_entities[index]==(dim,Int32(tag))
                    parameter!==nothing && length(parameter)==dim && append!(values,parameter)
                elseif !haskey(model.discrete,(dim,tag))
                    append!(values,_api_model_parametrization(model,dim,tag,collect(@view mesh.coords[:,index])))
                end
            end
            return values
        end
        if all(index->stored[index]!==nothing && length(stored[index])==dim,indices)
            return reduce(vcat,(stored[index] for index in indices);init=Float64[])
        end
        haskey(model.discrete,(dim,tag)) && return Float64[]
    end
    coordinates=Vector{Float64}(undef,Base.checked_mul(3,length(indices)))
    @inbounds for position in eachindex(indices),axis in 1:3
        coordinates[3position-3+axis]=mesh.coords[axis,indices[position]]
    end
    return _api_model_parametrization(model,dim,tag,coordinates)
end

# --- Discrete/attached mesh data -------------------------------------------
# Nodes and elements added through `add_nodes`/`add_elements` live on the model
# (the entity's own record for discrete entities, `meshing.attached` for native
# entities) with caller-assigned — possibly sparse — tags. Queries below merge
# those records with the generated mesh cache; records answer entity-scoped
# queries even when no generated mesh exists, matching Gmsh's behavior on
# discrete models.

"""The [`DiscreteEntity`](@ref) record for `(dim, tag)`, or `nothing`."""
_raw_model_mesh_record(m::GeoModel,dim::Int,tag::Int)=
    get(m.discrete,(dim,tag),get(m.meshing.attached,(dim,tag),nothing))

function _mesh_public_tags(mesh)
    mesh===nothing && return nothing
    class=_cached_classification_locked(mesh)
    return class===nothing ? nothing : class.public_tags
end

# A record on an authority-covered entity holds both cache-mirrored entries
# (rebuilt from generated cells) and caller-owned entries. Reads must see only
# the caller-owned ones: any tag published by the cache is answered there.
function _record_uncovered_view(public::_CachePublicTags,record::DiscreteEntity,
                                also::Union{Nothing,_CachePublicTags}=nothing)
    node_positions=Int[]
    for (index,tag) in enumerate(record.node_tags)
        haskey(public.node_indices,UInt64(tag)) && continue
        also!==nothing && haskey(also.node_indices,UInt64(tag)) && continue
        push!(node_positions,index)
    end
    element_positions=Int[]
    for (index,tag) in enumerate(record.element_tags)
        haskey(public.element_indices,UInt64(tag)) && continue
        also!==nothing && haskey(also.element_indices,UInt64(tag)) && continue
        push!(element_positions,index)
    end
    (isempty(node_positions) && isempty(element_positions)) && return nothing
    kept=Set{UInt64}(record.node_tags[node_positions])
    filtered=DiscreteEntity(copy(record.boundary),record.node_tags[node_positions],
        record.node_coords[:,node_positions],
        size(record.node_params,2)==length(record.node_tags) ?
            record.node_params[:,node_positions] : copy(record.node_params),
        record.element_types[element_positions],
        record.element_tags[element_positions],
        record.element_nodes[element_positions],
        Dict{UInt64,Vector{Float64}}(tag=>params for (tag,params) in record.aux_params if tag in kept),
        Dict{UInt64,NodeParameter}(tag=>params for (tag,params) in record.node_native_params if tag in kept),
        record.geometry_parametrized)
    return filtered
end

# `upcoming` are the labels of the cache about to be published. The restore
# below drops every saved entry those labels cover, so such entries (after a
# higher-dimensional pass: the whole new mesh) are not saved in the first
# place.
function _cache_uncovered_records(model,public,upcoming=nothing)
    records=Dict{Tuple{Int,Int},DiscreteEntity}()
    public===nothing && return records
    for (owner,record) in Model._discrete_mesh_records_model(model)
        _cache_covers_record(public,owner...) || continue
        uncovered=_record_uncovered_view(public,record,upcoming)
        uncovered===nothing || (records[owner]=deepcopy(uncovered))
    end
    return records
end

# Cache publication refreshes its mirrored rows without deleting separate
# caller-owned entries on the same entity. Recheck the new cache labels: a
# completed operation may have incorporated those entries into its product.
function _restore_cache_uncovered_records!(model,records,public)
    for (owner,saved) in records
        uncovered=_record_uncovered_view(public,saved)
        uncovered===nothing && continue
        target=_raw_model_mesh_record(model,owner...)
        target===nothing && throw(ArgumentError(
            "API mesh publication: caller-owned record loses entity $owner"))
        for record in (target,uncovered),position in eachindex(record.node_tags)
            tag=record.node_tags[position]
            parameter=Model._model_mesh_node_parameters(record,position)
            target.node_native_params[tag]=parameter===nothing ? Float64[] : copy(parameter)
        end
        append!(target.node_tags,uncovered.node_tags)
        target.node_coords=hcat(target.node_coords,uncovered.node_coords)
        target.node_params=size(target.node_params,1)==size(uncovered.node_params,1) ?
            hcat(target.node_params,uncovered.node_params) : zeros(0,length(target.node_tags))
        append!(target.element_types,uncovered.element_types)
        append!(target.element_tags,uncovered.element_tags)
        append!(target.element_nodes,deepcopy(uncovered.element_nodes))
        merge!(target.aux_params,deepcopy(uncovered.aux_params))
    end
    return nothing
end

function _model_mesh_record(m::GeoModel,dim::Int,tag::Int)
    public=_mesh_public_tags(LAST_MESH[])
    record=_raw_model_mesh_record(m,dim,tag)
    record===nothing && return nothing
    _cache_covers_record(public,dim,tag) || return record
    return _record_uncovered_view(public,record)
end

# A cache-only node reference in a surviving record has no record coordinate
# authority after higher-dimensional regeneration. Fresh labels prevent a
# collision, but cannot establish a retained-node identity for that reference.
function _validate_generated_cache_references(model,previous,caller;retained_nodes=Set{UInt64}())
    previous===nothing && return nothing
    public=_mesh_public_tags(previous)
    if public===nothing
        overlay=_high_order_overlay(previous)
        count=overlay===nothing ? nnodes(previous) : nnodes(overlay)
        public=_cache_public_tags(previous;node_count=count)
    end
    records=Model._discrete_mesh_records_model(model)
    # Only tags owned by a record outright survive a regeneration. Record
    # entries that merely mirror cache-published labels do not establish
    # record identity, and elements already mirrored in the cache are
    # rebuilt from the new cells rather than validated as raw records.
    owned=Set{UInt64}()
    for (_,record) in records, tag in record.node_tags
        external=UInt64(tag)
        haskey(public.node_indices,external) || push!(owned,external)
    end
    for ((dim,tag),record) in records,position in eachindex(record.element_nodes)
        haskey(public.element_indices,UInt64(record.element_tags[position])) && continue
        for node in record.element_nodes[position]
            external=UInt64(node)
            external in owned && continue
            external in retained_nodes && continue
            haskey(public.node_indices,external) || continue
            throw(ArgumentError(
                "$caller: surviving record ($dim,$tag) references prior cache-only " *
                "node tag $node; regeneration has no retained-node identity for it"))
        end
    end
    return nothing
end

# Removing a cache row must not leave a surviving raw cell without coordinates.
# Record-owned nodes retain their own identity independently of the cache.
function _validate_retained_cache_references(model,previous,proposed_class,caller)
    previous===nothing && return nothing
    old_public=_mesh_public_tags(previous)
    old_public===nothing && return nothing
    proposed_class===nothing && return nothing
    public=proposed_class.public_tags
    public===nothing && return nothing
    records=Model._discrete_mesh_records_model(model)
    owned=Set{UInt64}()
    for (_,record) in records, tag in record.node_tags
        external=UInt64(tag)
        haskey(old_public.node_indices,external) || push!(owned,external)
    end
    for ((dim,tag),record) in records,position in eachindex(record.element_nodes)
        haskey(old_public.element_indices,UInt64(record.element_tags[position])) && continue
        for node in record.element_nodes[position]
            external=UInt64(node)
            external in owned && continue
            haskey(old_public.node_indices,external) || continue
            haskey(public.node_indices,external) && continue
            throw(ArgumentError(
                "$caller: surviving record ($dim,$tag) references removed cache-only node tag $node"))
        end
    end
    return nothing
end

function _cache_classifies_entity(dim,tag)
    cached=LAST_MESH[]
    class=cached===nothing ? nothing : _cached_classification_locked(cached)
    class===nothing && return false
    key=(Int(dim),Int32(tag))
    return key in class.entities || key in class.node_entities || haskey(class.boundaries,key)
end

"""(dim, tag, record)` triples in sorted order for every record holding data.
Records on authority-covered entities answer only their caller-owned entries
(cache-mirrored entries are read through the generated cache); with
`include_authoritative` every stored record is returned verbatim."""
function _discrete_mesh_records(m::GeoModel;include_authoritative=false,dim=nothing)
    public=include_authoritative ? nothing : _mesh_public_tags(LAST_MESH[])
    pairs=Tuple{Int,Int,DiscreteEntity}[]
    for (key,record) in m.discrete
        # `dim` lists one dimension's records without building the others' views.
        dim===nothing || key[1]==dim || continue
        if !include_authoritative && _cache_covers_record(public,key...)
            record=_record_uncovered_view(public,record)
            record===nothing && continue
        end
        push!(pairs,(key[1],key[2],record))
    end
    for (key,record) in m.meshing.attached
        dim===nothing || key[1]==dim || continue
        if !include_authoritative && _cache_covers_record(public,key...)
            record=_record_uncovered_view(public,record)
            record===nothing && continue
        end
        push!(pairs,(key[1],key[2],record))
    end
    return sort!(pairs;by=entry->(entry[1],entry[2]))
end

# The record that `_discrete_mesh_records` lists first among those whose
# caller-owned entries hold node (`elements=false`) or element tag `tag`, as
# `(dim, entity_tag, record, position)` with `position` indexing the stored
# record, or `nothing`. The same answer without building the views: a record
# on an authority-covered entity mirrors the cache, and its entries with a tag
# the cache publishes are never its own, so a published tag skips such a
# record before its tags are scanned. A single-tag lookup then costs the
# number of records, not the size of the mesh they mirror.
function _record_entry_owner(m::GeoModel,tag::UInt64;elements::Bool=false)
    public=_mesh_public_tags(LAST_MESH[])
    published=public!==nothing &&
        haskey(elements ? public.element_indices : public.node_indices,tag)
    best=nothing
    # Listing order: (dim, tag) ascending, a discrete record before an
    # attached record of the same entity (the listing sort is stable).
    for records in (m.discrete,m.meshing.attached),(key,record) in records
        best!==nothing && (key[1],key[2])>=(best[1],best[2]) && continue
        published && _cache_covers_record(public,key...) && continue
        position=findfirst(==(tag),elements ? record.element_tags : record.node_tags)
        position===nothing || (best=(key[1],key[2],record,position))
    end
    return best
end

# `_public_point_record_mesh` when a caller-owned record entry holds
# `element_tag`. Without one (the tag is the cache's) it has nothing to find,
# and its listing of every record view (the whole mesh) is skipped.
function _record_point_mesh(model,cached,element_tag,caller)
    tag=_mesh_query_uid(element_tag,caller,"element_tag")
    _record_entry_owner(model,tag;elements=true)===nothing && return nothing
    return _public_point_record_mesh(model,cached,element_tag,caller)
end

# Global node-tag → (record, position) index across every discrete and
# attached record. Record node tags are globally unique, so connectivity may
# reference nodes owned by a different (boundary) entity's record.
function _record_node_index(m::GeoModel)
    index=Dict{UInt64,Tuple{DiscreteEntity,Int}}()
    for (_,_,record) in _discrete_mesh_records(m;include_authoritative=true)
        for (i,tag) in enumerate(record.node_tags)
            index[tag]=(record,i)
        end
    end
    return index
end

# Append a record's nodes to running tag/coordinate/parametric arrays.
function _append_record_nodes!(tags,coordinates,parameters,record,
                               parametric::Bool;query_dim=size(record.node_params,1))
    for i in eachindex(record.node_tags)
        push!(tags,UInt64(record.node_tags[i]))
        append!(coordinates,@view(record.node_coords[:,i]))
    end
    if parametric && query_dim>0
        for position in eachindex(record.node_tags)
            stored=Model._model_mesh_node_parameters(record,position)
            stored===nothing || append!(parameters,@view stored[1:min(query_dim,length(stored))])
        end
    end
    return nothing
end

# Append the nodes of the declared boundary entities of the discrete entity
# `(query_dim, entity)` in Gmsh's `_getAdditionalNodesOnBoundary` order (see
# `_boundary_entities_gmsh_order`). A Surface query pads each of them with
# `(-1, -1)` and a Curve query reports its end bounds (see
# `_append_discrete_boundary_parameter!`); a Volume query has no parameters.
function _append_record_boundary_nodes!(tags,coordinates,parameters,
                                        m::GeoModel,query_dim::Int,entity::Integer,
                                        parametric::Bool)
    surfaces,curves,points=_boundary_entities_gmsh_order(query_dim,entity) do dim,tag
        declared=get(m.discrete,(dim,Int(tag)),nothing)
        declared===nothing ? Int[] :
            Int[abs(bound[2]) for bound in declared.boundary if bound[1]==dim-1]
    end
    for (dim,children) in ((2,surfaces),(1,curves),(0,points)), child in children
        boundary_record=_model_mesh_record(m,dim,child)
        boundary_record===nothing && continue
        for i in eachindex(boundary_record.node_tags)
            push!(tags,UInt64(boundary_record.node_tags[i]))
            append!(coordinates,@view(boundary_record.node_coords[:,i]))
            parametric && _append_discrete_boundary_parameter!(
                parameters,m,query_dim,entity,(dim,child))
        end
    end
    return nothing
end

# Attached records on native entities have no declared discrete boundary. Use
# the CAD topology even when an intermediate face or curve has no owned nodes.
# Curve/Surface boundary parameters belong to the queried carrier, as in
# gmsh.cpp _getAdditionalNodesOnBoundary; Volume queries have no parameters.
function _append_native_boundary_nodes!(tags,coordinates,parameters,
                                        m::GeoModel,cached,dim::Int,entity::Int,
                                        parametric::Bool;node_index=nothing)
    dim==0 && return nothing
    cached===nothing && isempty(m.meshing.attached) && isempty(m.discrete) && return nothing
    children=Tuple{Int,Int}[]
    seen=Set{Tuple{Int,Int}}()
    # A Curve has two endpoint incidences even when both refer to one vertex.
    # GFace/GRegion vertices instead form a set sorted by vertex tag.
    pending=dim==1 ? Tuple{Int,Int}[] : Tuple{Int,Int}[(dim,entity)]
    dim==1 && append!(children,model_boundary(m,[(dim,entity)],false,false,false))
    while !isempty(pending)
        current=popfirst!(pending)
        current[1]==0 && continue
        for child in model_boundary(m,[current],false,false,false)
            child in seen && continue
            push!(seen,child);push!(children,child);push!(pending,child)
        end
    end
    if dim>1
        vertices=sort!([child for child in children if child[1]==0];by=last)
        filter!(child->child[1]>0,children)
        append!(children,vertices)
    end
    known=Set(tags)
    endpoint_counts=Dict{UInt64,Int}()
    class=cached===nothing ? nothing : _cached_classification_locked(cached)
    for child in children
        if class!==nothing
            indices=_mesh_entity_node_positions(class,(child[1],Int32(child[2]));node_index)
            node_tags,points=_mesh_nodes_payload(cached,indices)
            for (index,tag) in enumerate(node_tags)
                if dim==1
                    needed=get(endpoint_counts,tag,0)+1
                    endpoint_counts[tag]=needed
                    count(==(tag),tags)>=needed && continue
                else
                    tag in known && continue
                end
                push!(known,tag);push!(tags,tag)
                point=@view points[3index-2:3index]
                append!(coordinates,point)
                parametric && dim in (1,2) && append!(parameters,
                    _api_model_parametrization(m,dim,entity,collect(point)))
            end
        end
        record=_model_mesh_record(m,child...)
        record===nothing && continue
        for index in eachindex(record.node_tags)
            tag=UInt64(record.node_tags[index])
            if dim==1
                needed=get(endpoint_counts,tag,0)+1
                endpoint_counts[tag]=needed
                count(==(tag),tags)>=needed && continue
            else
                tag in known && continue
            end
            push!(known,tag);push!(tags,tag)
            point=@view record.node_coords[:,index]
            append!(coordinates,point)
            parametric && dim in (1,2) && append!(parameters,
                _api_model_parametrization(m,dim,entity,collect(point)))
        end
    end
    return nothing
end

# Group a record's elements into `(element_types, element_tags, node_tags)` in
# first-seen type order, matching Gmsh's per-type emission.
function _record_element_blocks(record)
    order=Int32[]
    buckets=Dict{Int32,Tuple{Vector{UInt64},Vector{UInt64}}}()
    for i in eachindex(record.element_tags)
        element_type=record.element_types[i]
        bucket=get!(buckets,element_type,(UInt64[],UInt64[]))
        isempty(bucket[1]) && push!(order,element_type)
        push!(bucket[1],UInt64(record.element_tags[i]))
        append!(bucket[2],UInt64.(record.element_nodes[i]))
    end
    element_types=Int32[]
    element_tags=Vector{UInt64}[]
    node_tags=Vector{UInt64}[]
    for element_type in sort!(order)
        push!(element_types,element_type)
        push!(element_tags,buckets[element_type][1])
        push!(node_tags,buckets[element_type][2])
    end
    return element_types,element_tags,node_tags
end

# Append the public labels of the cells `positions` of a block at dense
# `offset` (element tags) and of their connectivity columns (node tags).
function _append_cell_labels!(tags_out::Vector{UInt64},nodes_out::Vector{UInt64},
                              public,offset::Int,cells::AbstractMatrix{Int32},positions)
    width=size(cells,1)
    first_tag=length(tags_out);first_node=length(nodes_out)
    resize!(tags_out,first_tag+length(positions))
    resize!(nodes_out,first_node+width*length(positions))
    for (k,position) in enumerate(positions)
        tags_out[first_tag+k]=_cache_element_tag(public,offset+position)
        base=first_node+width*(k-1)
        for row in 1:width
            nodes_out[base+row]=_cache_node_tag(public,cells[row,position])
        end
    end
    return nothing
end

# The classified branch of `_merged_element_data` for a model without Ghost
# entities, emitting the same blocks in the same order. The catalog, the
# record listing and the classified entity set are read once per query, each
# block's cells are grouped by owner in one pass, and the first Line type of
# every Curve (`_mesh_curve_first_type`) comes from one pass over the Line
# blocks: the per-entity scans of every block cost the cell count times the
# entity count.
function _merged_classified_element_data!(emit!,bucket!,m::GeoModel,cached,class,overlay,dimension::Int)
    catalog=_cache_catalog(cached,class)
    block_rows=Vector{Union{Nothing,_OwnerRowIndex{Int32}}}(nothing,length(catalog))
    curve_blocks=false
    first_curve=Dict{Int32,Int32}()
    for (etype,dim,_,_,owners) in catalog
        dim==1 || continue
        curve_blocks=true
        previous=nothing
        for owner in owners
            owner===previous && continue
            previous=owner
            haskey(first_curve,owner) || (first_curve[owner]=Int32(etype))
        end
    end
    records=_discrete_mesh_records(m;dim=dimension<0 ? nothing : dimension)
    for dim in (dimension<0 ? (0:3) : (dimension:dimension))
        tags=Int.(_mesh_classified_entities(class,dim))
        for (edim,etag,_) in records
            edim==dim && push!(tags,etag)
        end
        sort!(unique!(tags))
        for etag in tags
            _public_bulk_entity_visible(m,dim,etag) || continue
            curve_type=nothing
            if dim==1
                curve_blocks && (curve_type=get(first_curve,Int32(etag),nothing))
                if curve_type===nothing
                    record=_dim01_record(m,(1,Int(etag)))
                    curve_type=record===nothing || isempty(record.element_types) ?
                        nothing : first(record.element_types)
                end
            end
            for (block,(etype,_,offset,cells,cell_owners)) in enumerate(catalog)
                Int(msh_spec(etype).dim)==dim || continue
                dim==1 && etype!=curve_type && continue
                positions=if etag<0
                    collect(1:length(cell_owners))
                elseif typemin(Int32)<=etag<=typemax(Int32)
                    rows=block_rows[block]
                    rows===nothing && (rows=block_rows[block]=_owner_row_index(cell_owners))
                    _owner_rows(rows,Int32(etag))
                else
                    Int[]
                end
                isempty(positions) && continue
                # The labels go straight into the type's bucket.
                overlaid=overlay!==nothing && _p2_skeleton_etype(overlay)==etype
                tags_out,nodes_out=bucket!(overlaid ? _p2_etype(overlay) : etype)
                _append_cell_labels!(tags_out,nodes_out,class.public_tags,offset,
                    overlaid ? _p2_cells(overlay) : cells,positions)
            end
            record=_model_mesh_record(m,dim,etag)
            if record!==nothing
                rtypes,rtags,rnodes=_record_bulk_element_blocks(record,dim)
                for i in eachindex(rtypes)
                    dim==1 && rtypes[i]!=curve_type && continue
                    emit!(rtypes[i],rtags[i],rnodes[i])
                end
            end
        end
    end
    return nothing
end

# Merge cache and record elements into per-type blocks in Gmsh's emission
# order: entities iterate in (dim, tag) order; each entity's elements join the
# global bucket of their type (first-appearance type ordering).
function _merged_element_data(m::GeoModel,cached,dimension::Int)
    order=Int32[]
    buckets=Dict{Int32,Tuple{Vector{UInt64},Vector{UInt64}}}()
    bucket! = function (etype::Int32)
        return get!(buckets,etype) do
            push!(order,etype)
            (UInt64[],UInt64[])
        end
    end
    emit! = function (etype::Int32,tags,nodes)
        bucket=bucket!(etype)
        append!(bucket[1],tags)
        append!(bucket[2],nodes)
        return nothing
    end
    overlay=_high_order_overlay(cached)
    class=cached===nothing ? nothing : _cached_classification_locked(cached)
    ghost_positions=class!==nothing && _native_has_ghost_entities(m) ?
        _public_bulk_ghost_positions(m) : nothing
    if class===nothing
        # Unclassified cache: flat type blocks first, then record blocks.
        if cached!==nothing
            skeleton_etype=overlay===nothing ? Int32(-1) :
                _p2_skeleton_etype(overlay)
            etypes,etags,enodes=_mesh_element_data(cached,dimension)
            for i in eachindex(etypes)
                etypes[i]==skeleton_etype && continue
                emit!(etypes[i],etags[i],enodes[i])
            end
            if overlay!==nothing &&
                    (dimension<0 || dimension==msh_dimension(skeleton_etype))
                conn=_p2_cells(overlay)
                offset=_p2_tag_offset(cached,overlay)
                emit!(_p2_etype(overlay),
                      UInt64.(offset .+ (1:size(conn,2))),
                      UInt64.(vec(conn)))
            end
        end
        for (edim,etag,record) in _discrete_mesh_records(m)
            (dimension<0 || edim==dimension) || continue
            rtypes,rtags,rnodes=_record_bulk_element_blocks(record,edim)
            for i in eachindex(rtypes)
                emit!(rtypes[i],rtags[i],rnodes[i])
            end
        end
    elseif ghost_positions===nothing
        _merged_classified_element_data!(emit!,bucket!,m,cached,class,overlay,dimension)
    else
        for dim in (dimension<0 ? (0:3) : (dimension:dimension))
            tags=Int.(_mesh_classified_entities(class,dim))
            for (edim,etag,_) in _discrete_mesh_records(m)
                edim==dim && push!(tags,etag)
            end
            sort!(unique!(tags))
            for etag in tags
                _public_bulk_entity_visible(m,dim,etag;ghost_positions) || continue
                curve_type=dim==1 ? _mesh_curve_first_type(m,cached,class,etag;ghost_positions) : nothing
                for (etype,_,offset,cells,cell_owners) in _cache_catalog(cached,class)
                    Int(msh_spec(etype).dim)==dim || continue
                    dim==1 && etype!=curve_type && continue
                    positions=_public_bulk_cell_positions(m,dim,cell_owners,etag;offset,ghost_positions)
                    isempty(positions) && continue
                    if overlay!==nothing &&
                            _p2_skeleton_etype(overlay)==etype
                        emit!(_p2_etype(overlay),
                              _cache_element_tags(class.public_tags,offset .+ positions),
                              _cache_node_tags(class.public_tags,vec(@view _p2_cells(overlay)[
                                  :,positions])))
                    else
                        emit!(etype,_cache_element_tags(class.public_tags,offset .+ positions),
                              _cache_node_tags(class.public_tags,vec(@view cells[:,positions])))
                    end
                end
                record=_model_mesh_record(m,dim,etag)
                if record!==nothing
                    rtypes,rtags,rnodes=_record_bulk_element_blocks(record,dim)
                    for i in eachindex(rtypes)
                        dim==1 && rtypes[i]!=curve_type && continue
                        emit!(rtypes[i],rtags[i],rnodes[i])
                    end
                end
            end
        end
    end
    element_tags=Vector{UInt64}[]
    node_tags=Vector{UInt64}[]
    sort!(order)
    for etype in order
        push!(element_tags,buckets[etype][1])
        push!(node_tags,buckets[etype][2])
    end
    return order,element_tags,node_tags
end

function _get_nodes(dim=-1,tag=-1,include_boundary=false,
                    return_parametric_coord=true)
    caller="API.mesh.get_nodes"
    return lock(STATE_LOCK) do
        model=_model_locked()
        dimension=_mesh_query_dimension(dim,caller)
        entity=_mesh_query_integer(tag,caller,"tag")
        boundary=_mesh_query_bool(include_boundary,caller,"include_boundary")
        parametric=_mesh_query_bool(
            return_parametric_coord,caller,"return_parametric_coord")
        _get_nodes_locked(model,dimension,entity,boundary,parametric,caller)
    end
end

# `_get_nodes` on checked arguments. A query that visits several entities (a
# dimension, a boundary closure, every entity) reads each entity's node rows
# from one `_entity_node_index` built for the whole query.
function _get_nodes_locked(model,dimension::Int,entity::Int,boundary::Bool,
                           parametric::Bool,caller;node_index=nothing)
    cached=LAST_MESH[]
    begin
        if dimension<0
            # Gmsh returns empty arrays when the model holds no mesh rather
            # than erroring — `clear` and unmeshed models behave the same.
            node_tags=UInt64[]
            coordinates=Float64[]
            parameters=Float64[]
            class=cached===nothing ? nothing : _cached_classification_locked(cached)
            if boundary && (cached===nothing || class!==nothing)
                # Aggregate boundary queries emit each entity's closure. Shared
                # vertices intentionally occur once per incident entity, as in
                # Gmsh, including native entities with no owned record nodes.
                index=class===nothing ? nothing : _entity_node_index(class)
                for (entity_dim,entity_tag) in model_entities(model)
                    nt,co,_=_get_nodes_locked(model,entity_dim,Int(entity_tag),true,false,
                        caller;node_index=index)
                    append!(node_tags,nt);append!(coordinates,co)
                end
                return node_tags,coordinates,parameters
            end
            if cached!==nothing
                append!(node_tags,_cache_node_tags(_mesh_public_tags(cached),1:nnodes(cached)))
                append!(coordinates,vec(cached.coords))
                overlay=_high_order_overlay(cached)
                if overlay!==nothing
                    n0=nnodes(cached)
                    append!(node_tags,_cache_node_tags(_mesh_public_tags(cached),n0+1:nnodes(overlay)))
                    append!(coordinates,
                            vec(@view overlay.coords[:,n0+1:end]))
                end
            end
            # Gmsh never returns parameters on the aggregate (-1,-1) query.
            for (edim,etag,record) in _discrete_mesh_records(model)
                _append_record_nodes!(
                    node_tags,coordinates,parameters,record,false)
            end
            return node_tags,coordinates,parameters
        end
        if entity>=0
            record=_model_mesh_record(model,dimension,entity)
            if haskey(model.discrete,(dimension,entity)) && record!==nothing &&
                    !_cache_classifies_entity(dimension,entity)
                node_tags=UInt64[]
                coordinates=Float64[]
                parameters=Float64[]
                _append_record_nodes!(
                    node_tags,coordinates,parameters,record,parametric;query_dim=dimension)
                boundary && _append_record_boundary_nodes!(
                    node_tags,coordinates,parameters,model,
                    dimension,entity,parametric)
                return node_tags,coordinates,parameters
            end
            if cached===nothing
                # Unmeshed model: Gmsh answers known entities with empty
                # arrays and rejects unknown tags. Attached records still
                # own their caller-assigned nodes without a cache.
                haskey(_mesh_entity_dictionary(model,dimension),entity) ||
                    haskey(model.meshing.attached,(dimension,entity)) ||
                    throw(ArgumentError(
                        "$caller: unknown " *
                        "$(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
                node_tags=UInt64[];coordinates=Float64[]
                parameters=Float64[]
                record===nothing || _append_record_nodes!(
                    node_tags,coordinates,parameters,record,parametric;query_dim=dimension)
                boundary && _append_native_boundary_nodes!(
                    node_tags,coordinates,parameters,model,cached,dimension,entity,parametric)
                return node_tags,coordinates,parameters
            end
            class=_cached_classification_locked(cached)
            class===nothing && throw(ArgumentError(
                "$caller: dimension-specific nodes require mesh " *
                "classification metadata; use dim=-1 for all cached nodes"))
            _mesh_classified_entity(model,class,dimension,entity,caller)
            # The boundary closure reads a row list per closure entity, twice:
            # read them in one pass (a closure entity the model's topology adds
            # beyond the classification's is still found by its own scan).
            boundary && node_index===nothing &&
                (node_index=_entity_closure_node_index(class,dimension,Int32(entity)))
            indices=boundary ?
                _mesh_entity_nodes_with_boundary(
                    class,dimension,Int32(entity);node_index) :
                _mesh_entity_node_positions(
                    class,(dimension,Int32(entity));node_index)
            node_tags,coordinates=_mesh_nodes_payload(cached,indices)
            parameters=parametric ?
                _mesh_entity_parameters(model,cached,dimension,entity,indices) :
                Float64[]
            if record!==nothing
                _append_record_nodes!(
                    node_tags,coordinates,parameters,record,parametric;query_dim=dimension)
            end
            boundary && !haskey(model.discrete,(dimension,entity)) &&
                _append_native_boundary_nodes!(node_tags,coordinates,parameters,
                    model,cached,dimension,entity,parametric;node_index)
            _append_p2_midnodes!(node_tags,coordinates,parameters,
                                 model,cached,dimension,entity,parametric;
                                 include_boundary=boundary)
            return node_tags,coordinates,parameters
        end
        # All entities of `dimension`: classified entities first, then records.
        class=nothing
        node_tags=UInt64[]
        coordinates=Float64[]
        parameters=Float64[]
        if boundary
            class=cached===nothing ? nothing : _cached_classification_locked(cached)
            index=class===nothing ? nothing : _entity_node_index(class)
            for (_,entity_tag) in model_entities(model,dimension)
                nt,co,uv=_get_nodes_locked(model,dimension,Int(entity_tag),true,parametric,
                    caller;node_index=index)
                append!(node_tags,nt);append!(coordinates,co);append!(parameters,uv)
            end
            return node_tags,coordinates,parameters
        end
        if cached!==nothing
            class=_cached_classification_locked(cached)
            class===nothing && throw(ArgumentError(
                "$caller: dimension-specific nodes require mesh " *
                "classification metadata; use dim=-1 for all cached nodes"))
            index=_entity_node_index(class)
            for entity_tag in _mesh_classified_entities(class,dimension;node_index=index)
                group=_mesh_entity_node_positions(class,(dimension,entity_tag);node_index=index)
                nt,co=_mesh_nodes_payload(cached,group)
                append!(node_tags,nt)
                append!(coordinates,co)
                parametric && append!(parameters,_mesh_entity_parameters(
                    model,cached,dimension,Int(entity_tag),group))
                _append_p2_midnodes!(node_tags,coordinates,parameters,
                                     model,cached,dimension,
                                     Int(entity_tag),parametric;
                                     include_boundary=boundary)
            end
        end
        for (edim,etag,record) in _discrete_mesh_records(model;dim=dimension)
            edim==dimension || continue
            _append_record_nodes!(
                node_tags,coordinates,parameters,record,parametric;query_dim=dimension)
            if boundary
                haskey(model.discrete,(edim,etag)) ?
                    _append_record_boundary_nodes!(node_tags,coordinates,parameters,model,dimension,etag,parametric) :
                    _append_native_boundary_nodes!(node_tags,coordinates,parameters,model,cached,dimension,etag,parametric)
            end
        end
        return node_tags,coordinates,parameters
    end
end

function _get_node_native_lookup_live(node_tag)
    caller="API.mesh.get_node"
    return lock(STATE_LOCK) do
        model=_model_locked()
        tag=_mesh_query_uid(node_tag,caller,"node_tag")
        # Discrete and attached records carry caller-assigned tags — check them
        # first so a sparse tag resolves even without a generated mesh.
        owned=_record_entry_owner(model,UInt64(tag))
        if owned!==nothing
            edim,etag,record,position=owned
            stored=Model._model_mesh_node_parameters(record,position)
            parameters=stored===nothing ? Float64[] : copy(stored)
            return vec(record.node_coords[:,position]),parameters,edim,etag
        end
        cached=_cached_mesh_locked(caller)
        overlay=_high_order_overlay(cached)
        total=overlay===nothing ? nnodes(cached) : nnodes(overlay)
        tag=_cache_node_index(_mesh_public_tags(cached),tag,total,caller)
        (tag>=1 && tag<=total) || throw(ArgumentError(
            "$caller: unknown node $tag"))
        class=_cached_classification_locked(cached)
        class===nothing && throw(ArgumentError(
            "$caller: node ownership requires mesh classification " *
            "metadata; generate a mesh so the cache owns entity ownership"))
        if tag>nnodes(cached)
            dimension,entity=LAST_MESH_HIGH_ORDER_MIDS[][tag-nnodes(cached)]
            key=_relocation_mid_key(class,tag)
            stored=get(class.mid_parametric,key,nothing)
            parameters=stored===nothing ? Float64[] : copy(stored)
            return vec(overlay.coords[:,tag]),parameters,dimension,Int(entity)
        end
        dimension,entity=class.node_entities[tag]
        stored=class.node_parametric[tag]
        parameters=stored===nothing ? Float64[] : copy(stored)
        return cached.coords[:,tag],parameters,dimension,Int(entity)
    end
end

# Sorted unique node indices on every member entity of Physical(dim, tag):
# each entity's own classified nodes, its transitive boundary entities' nodes,
# and any transitively embedded entities' nodes — matching Gmsh's per-group
# emission, which is a deduplicated ascending tag set.
function _mesh_physical_group_nodes(class::_MeshClassification,model::GeoModel,
                                    dimension::Int,entities;entity_set=nothing)
    indices=Int[]
    seen_nodes=Set{Int}()
    seen_entities=Set{Tuple{Int,Int32}}()
    # One row index for the whole closure walk (an entity per visit).
    node_index=_entity_node_index(class)
    for entity_tag in entities
        queue=Tuple{Int,Int32}[(dimension,Int32(entity_tag))]
        while !isempty(queue)
            key=popfirst!(queue)
            key in seen_entities && continue
            push!(seen_entities,key)
            for node in _mesh_entity_node_positions(class,key;node_index)
                node in seen_nodes && continue
                push!(seen_nodes,node)
                push!(indices,node)
            end
            if key[1]>0
                for boundary in get(class.boundaries,key,Int32[])
                    push!(queue,(key[1]-1,boundary))
                end
            end
            for embedded in get(model.embeds,(key[1],Int(key[2])),
                                NTuple{2,Int}[])
                push!(queue,(embedded[1],Int32(embedded[2])))
            end
        end
    end
    entity_set===nothing || union!(entity_set,seen_entities)
    return sort!(indices)
end

function _get_nodes_for_physical_group(dim,tag)
    caller="API.mesh.get_nodes_for_physical_group"
    return lock(STATE_LOCK) do
        model=_model_locked()
        cached=LAST_MESH[]
        dimension=_mesh_query_integer(dim,caller,"dim")
        dimension in 0:3 || throw(ArgumentError(
            "$caller: dim must be in 0:3"))
        group=_mesh_query_integer(tag,caller,"tag")
        typemin(Int32)<=group<=typemax(Int32) || return UInt64[],Float64[]
        entities=get(model.physical,(dimension,group),Int[])
        isempty(entities) && return UInt64[],Float64[]
        node_tags=UInt64[]
        coordinates=Float64[]
        if cached!==nothing
            class=_cached_classification_locked(cached)
            class===nothing && throw(ArgumentError(
                "$caller: physical-group nodes require mesh classification " *
                "metadata; generate a mesh so the cache owns entity ownership"))
            owner_set=Set{Tuple{Int,Int32}}()
            indices=_mesh_physical_group_nodes(
                class,model,dimension,entities;entity_set=owner_set)
            node_tags,coordinates=_mesh_nodes_payload(cached,indices)
            overlay=_high_order_overlay(cached)
            if overlay!==nothing
                for (mid,owner) in enumerate(LAST_MESH_HIGH_ORDER_MIDS[])
                    owner in owner_set || continue
                    node=nnodes(cached)+mid
                    push!(node_tags,_cache_node_tag(class.public_tags,node))
                    append!(coordinates,@view overlay.coords[:,node])
                end
            end
        end
        # Discrete member entities contribute their caller-tagged nodes along
        # with their declared boundary closure, sorted-unique with the
        # classified set.
        merged=Dict{UInt64,NTuple{3,Float64}}()
        for i in eachindex(node_tags)
            merged[node_tags[i]]=(
                coordinates[3i-2],coordinates[3i-1],coordinates[3i])
        end
        seen=Set{Tuple{Int,Int}}()
        queue=Tuple{Int,Int}[(dimension,entity) for entity in entities]
        while !isempty(queue)
            key=popfirst!(queue)
            key in seen && continue
            push!(seen,key)
            record=get(model.discrete,key,nothing)
            record===nothing && continue
            for i in eachindex(record.node_tags)
                merged[UInt64(record.node_tags[i])]=(
                    record.node_coords[1,i],record.node_coords[2,i],
                    record.node_coords[3,i])
            end
            append!(queue,Tuple{Int,Int}[
                (pair[1],abs(pair[2])) for pair in record.boundary])
        end
        ordered=sort!(collect(keys(merged)))
        return ordered,
               Float64[c for node in ordered for c in merged[node]]
    end
end

function _get_embedded(dim,tag)
    caller="API.mesh.get_embedded"
    return lock(STATE_LOCK) do
        model=_model_locked()
        dimension=_mesh_query_integer(dim,caller,"dim")
        dimension in 0:3 || throw(ArgumentError(
            "$caller: dim must be in 0:3"))
        entity=_mesh_query_integer(tag,caller,"tag")
        typemin(Int32)<=entity<=typemax(Int32) || throw(ArgumentError(
            "$caller: unknown $(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
        # `gmsh::model::mesh::getEmbedded` looks the entity up only for a
        # Surface or a Volume: a Point or a Curve embeds nothing, known or not.
        dimension<2 && return Tuple{Int32,Int32}[]
        # Like _mesh_classified_entity, entities materialized only through the
        # classification snapshot (implicit primitive boundaries) also resolve,
        # and so do discrete entities and entities that only carry a mesh.
        known=haskey(_mesh_entity_dictionary(model,dimension),entity) ||
              haskey(model.discrete,(dimension,entity)) ||
              haskey(model.meshing.attached,(dimension,entity))
        if !known
            cached=LAST_MESH[]
            class=cached===nothing ? nothing :
                  _cached_classification_locked(cached)
            known=class!==nothing &&
                  haskey(class.boundaries,(dimension,Int32(entity)))
        end
        known || throw(ArgumentError(
            "$caller: unknown $(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
        # Gmsh lists the embedded Points (a set ordered by tag), then the
        # Curves and the Surfaces in the order they were embedded.
        embedded=get(model.embeds,(dimension,entity),NTuple{2,Int}[])
        points=sort!(Int[tag for (child,tag) in embedded if child==0])
        return Tuple{Int32,Int32}[
            (Tuple{Int32,Int32}((0,tag)) for tag in points)...,
            (Tuple{Int32,Int32}(pair) for pair in embedded if pair[1]==1)...,
            (Tuple{Int32,Int32}(pair) for pair in embedded if pair[1]==2)...]
    end
end

# `getSizes`-style lenient pair parsing: well-formedness (pair shape, integer,
# non-Bool members) is still validated, but out-of-range dimensions and tags
# simply report `0.0`, matching Gmsh 4.15.2's silent zeros.
function _mesh_parse_dim_tags_lenient(dim_tags,caller::AbstractString)
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dim_tags must be a vector or tuple of (dimension, tag) pairs"))
    parsed=Tuple{Integer,Integer}[]
    for entry in dim_tags
        pair=entry isa Pair ? (first(entry),last(entry)) :
             (entry isa Tuple && length(entry)==2) ? entry :
             throw(ArgumentError(
                 "$caller: each dim_tags entry must be a (dimension, tag) pair"))
        pair[1] isa Integer || throw(ArgumentError(
            "$caller: entity dimensions must be integers"))
        pair[1] isa Bool && throw(ArgumentError(
            "$caller: entity dimensions must not be Bool"))
        pair[2] isa Integer || throw(ArgumentError(
            "$caller: entity tags must be integers"))
        pair[2] isa Bool && throw(ArgumentError(
            "$caller: entity tags must not be Bool"))
        push!(parsed,pair)
    end
    return parsed
end

function _get_sizes(dim_tags)
    caller="API.mesh.get_sizes"
    return lock(STATE_LOCK) do
        model=_model_locked()
        pairs=_mesh_parse_dim_tags_lenient(dim_tags,caller)
        return Float64[pair[1]==0 ? get(model.point_size,pair[2],0.0) : 0.0
                       for pair in pairs]
    end
end

function _get_elements(dim=-1,tag=-1)
    caller="API.mesh.get_elements"
    return lock(STATE_LOCK) do
        model=_model_locked()
        dimension=_mesh_query_dimension(dim,caller)
        entity=_mesh_query_integer(tag,caller,"tag")
        if entity>=0 && dimension>=0 &&
                haskey(model.discrete,(dimension,entity)) &&
                _model_mesh_record(model,dimension,entity)!==nothing &&
                !_cache_classifies_entity(dimension,entity)
            return _record_bulk_element_blocks(model.discrete[(dimension,entity)],dimension)
        end
        cached=LAST_MESH[]
        (dimension<0 || entity<0) &&
            return _merged_element_data(model,cached,dimension)
        if cached===nothing
            # Unmeshed model: Gmsh answers known entities with empty arrays
            # and rejects unknown tags; attached records still own their
            # caller-assigned elements.
            haskey(_mesh_entity_dictionary(model,dimension),entity) ||
                haskey(model.meshing.attached,(dimension,entity)) ||
                throw(ArgumentError(
                    "$caller: unknown " *
                    "$(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
            attached=_model_mesh_record(model,dimension,entity)
            return attached===nothing ?
                (Int32[],Vector{UInt64}[],Vector{UInt64}[]) :
                _record_bulk_element_blocks(attached,dimension)
        end
        class=_cached_classification_locked(cached)
        class===nothing && throw(ArgumentError(
            "$caller: entity-specific elements require mesh classification " *
            "metadata; use a negative tag to query a complete dimension"))
        _mesh_classified_entity(model,class,dimension,entity,caller)
        _public_bulk_entity_visible(model,dimension,entity) ||
            return (Int32[],Vector{UInt64}[],Vector{UInt64}[])
        blocks=_cache_catalog(cached,class)
        element_types=Int32[]
        element_tags=Vector{Vector{UInt64}}()
        node_tags=Vector{Vector{UInt64}}()
        overlay=_high_order_overlay(cached)
        curve_type=dimension==1 ? _mesh_curve_first_type(model,cached,class,entity) : nothing
        for (element_type,block_dimension,offset,cells,owners) in blocks
            block_dimension==dimension || continue
            dimension==1 && element_type!=curve_type && continue
            positions=_public_bulk_cell_positions(model,dimension,owners,entity;offset)
            isempty(positions) && continue
            if overlay!==nothing && _p2_skeleton_etype(overlay)==element_type
                push!(element_types,_p2_etype(overlay))
                push!(node_tags,_cache_node_tags(class.public_tags,vec(@view _p2_cells(overlay)[:,positions])))
            else
                push!(element_types,element_type)
                push!(node_tags,_cache_node_tags(class.public_tags,vec(@view cells[:,positions])))
            end
            push!(element_tags,_cache_element_tags(class.public_tags,offset .+ positions))
        end
        attached=_model_mesh_record(model,dimension,entity)
        if attached!==nothing
            rtypes,rtags,rnodes=_record_bulk_element_blocks(attached,dimension)
            for i in eachindex(rtypes)
                dimension==1 && rtypes[i]!=curve_type && continue
                merge_into=findfirst(==(rtypes[i]),element_types)
                if merge_into===nothing
                    push!(element_types,rtypes[i])
                    push!(element_tags,rtags[i])
                    push!(node_tags,rnodes[i])
                else
                    append!(element_tags[merge_into],rtags[i])
                    append!(node_tags[merge_into],rnodes[i])
                end
            end
        end
        return _cache_grouped_element_data(element_types,element_tags,node_tags)
    end
end

function _get_element_types(dim=-1,tag=-1)
    caller="API.mesh.get_element_types"
    return lock(STATE_LOCK) do
        model=_model_locked()
        dimension=_mesh_query_dimension(dim,caller)
        entity=_mesh_query_integer(tag,caller,"tag")
        if entity>=0 && dimension>=0 &&
                haskey(model.discrete,(dimension,entity)) &&
                _model_mesh_record(model,dimension,entity)!==nothing &&
                !_cache_classifies_entity(dimension,entity)
            types,_,_=_record_bulk_element_blocks(model.discrete[(dimension,entity)],dimension)
            return types
        end
        cached=LAST_MESH[]
        if dimension<0 || entity<0
            if _native_has_ghost_entities(model)
                types,_,_=_merged_element_data(model,LAST_MESH[],dimension)
                return types
            end
            result=cached===nothing ? Int32[] :
                _mesh_element_types(cached,dimension)
            cache_class=cached===nothing ? nothing : _cached_classification_locked(cached)
            if cached isa MixedMesh && cache_class!==nothing
                first_curve_types=Dict{Int32,Int32}()
                for (msh,dim,_,cells,owners) in _cache_catalog(cached,cache_class)
                    dim==1 || continue
                    for owner in owners
                        get!(first_curve_types,owner,Int32(msh))
                    end
                end
                advertised=Set(values(first_curve_types))
                filter!(msh->msh_family(msh)!==:lin || msh in advertised,result)
            end
            overlay=_high_order_overlay(cached)
            if overlay!==nothing
                skeleton=_p2_skeleton_etype(overlay)
                for (i,element_type) in enumerate(result)
                    element_type==skeleton &&
                        (result[i]=_p2_etype(overlay))
                end
            end
            for (edim,etag,record) in _discrete_mesh_records(model)
                (dimension<0 || dimension==edim) || continue
                types=edim==1 && !isempty(record.element_types) ?
                    (first(record.element_types),) : record.element_types
                for element_type in types
                    element_type in result || push!(result,element_type)
                end
            end
            return sort!(result)
        end
        if cached===nothing
            haskey(_mesh_entity_dictionary(model,dimension),entity) ||
                haskey(model.meshing.attached,(dimension,entity)) ||
                throw(ArgumentError(
                    "$caller: unknown " *
                    "$(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
            attached=_model_mesh_record(model,dimension,entity)
            return attached===nothing ? Int32[] :
                _record_bulk_element_blocks(attached,dimension)[1]
        end
        class=_cached_classification_locked(cached)
        class===nothing && throw(ArgumentError(
            "$caller: entity-specific element types require mesh " *
            "classification metadata; use a negative tag to query a complete " *
            "dimension"))
        _mesh_classified_entity(model,class,dimension,entity,caller)
        _public_bulk_entity_visible(model,dimension,entity) || return Int32[]
        result=Int32[]
        if cached isa MixedMesh
            curve_type=dimension==1 ? _mesh_curve_first_type(model,cached,class,entity) : nothing
            for (msh,dim,offset,cells,owners) in _cache_catalog(cached,class)
                dim==dimension || continue
                dimension==1 && msh!=curve_type && continue
                isempty(_public_bulk_cell_positions(model,dim,owners,entity;offset)) || push!(result,msh)
            end
            attached=_model_mesh_record(model,dimension,entity)
            if attached!==nothing
                for msh in attached.element_types
                    dimension==1 && msh!=curve_type && continue
                    push!(result,msh)
                end
            end
            return sort!(unique!(result))
        end
        overlay=_high_order_overlay(cached)
        tri_etype=overlay isa P2TriMesh ? Int32(9) : Int32(2)
        tet_etype=overlay isa P2Mesh ? Int32(11) : Int32(4)
        dimension==1 && any(==(Int32(entity)),class.seg_entities) &&
            push!(result,Int32(1))
        dimension==2 && any(==(Int32(entity)),class.tri_entities) &&
            push!(result,tri_etype)
        dimension==3 && any(==(Int32(entity)),class.tet_entities) &&
            push!(result,tet_etype)
        attached=_model_mesh_record(model,dimension,entity)
        if attached!==nothing
            for element_type in attached.element_types
                element_type in result || push!(result,element_type)
            end
        end
        return sort!(result)
    end
end

function _get_element_native_lookup_live(element_tag)
    caller="API.mesh.get_element"
    return lock(STATE_LOCK) do
        model=_model_locked()
        tag=_mesh_query_uid(element_tag,caller,"element_tag")
        # Discrete/attached element tags are caller-assigned and sparse —
        # resolve them before the dense generated range.
        owned=_record_entry_owner(model,UInt64(tag);elements=true)
        if owned!==nothing
            edim,etag,record,position=owned
            return record.element_types[position],
                UInt64.(record.element_nodes[position]),edim,etag
        end
        cached=_cached_mesh_locked(caller)
        triangle_offset,tetrahedron_offset,total=_mesh_element_offsets(cached)
        class=_cached_classification_locked(cached)
        class===nothing && throw(ArgumentError(
            "$caller: element classification requires mesh classification " *
            "metadata; generate a mesh so the cache owns entity ownership"))
        if cached isa MixedMesh
            tag=_cache_element_index(class.public_tags,tag,total,caller)
            msh,nodes,dim,entity=_mixed_element_record(cached,class,tag)
            return msh,_cache_node_tags(class.public_tags,nodes),dim,entity
        end
        tag=_cache_element_index(class.public_tags,tag,total,caller)
        if tag<=triangle_offset
            return Int32(1),_cache_node_tags(class.public_tags,vec(cached.segs[:,tag])),1,
                Int(class.seg_entities[tag])
        elseif tag<=tetrahedron_offset
            position=tag-triangle_offset
            overlay=_high_order_overlay(cached)
            overlay isa P2TriMesh && return Int32(9),
                _cache_node_tags(class.public_tags,vec(overlay.tri6[:,position])),2,
                Int(class.tri_entities[position])
            return Int32(2),_cache_node_tags(class.public_tags,vec(cached.tris[:,position])),2,
                Int(class.tri_entities[position])
        end
        position=tag-tetrahedron_offset
        overlay=_high_order_overlay(cached)
        overlay isa P2Mesh && return Int32(11),
            _cache_node_tags(class.public_tags,vec(overlay.tet10[:,position])),3,
            Int(class.tet_entities[position])
        return Int32(4),_cache_node_tags(class.public_tags,vec(cached.tets[:,position])),3,
            Int(class.tet_entities[position])
    end
end

# Element tags and flattened node tags of record elements matching `msh`,
# restricted to entity `tag` when nonnegative (any record dim — Gmsh permits
# elements of arbitrary type on any entity).
function _record_elements_of_type(m::GeoModel,msh::Int32,tag::Int)
    element_tags=UInt64[]
    node_tags=UInt64[]
    edim_filter=tag<0 ? -1 : Int(msh_spec(msh).dim)
    for (edim,etag,record) in _discrete_mesh_records(m)
        (tag<0 || (etag==tag && edim==edim_filter)) || continue
        for i in eachindex(record.element_tags)
            record.element_types[i]==msh || continue
            push!(element_tags,UInt64(record.element_tags[i]))
            append!(node_tags,UInt64.(record.element_nodes[i]))
        end
    end
    return element_tags,node_tags
end

function _get_elements_by_type(element_type,tag=-1,task=0,num_tasks=1)
    caller="API.mesh.get_elements_by_type"
    return lock(STATE_LOCK) do
        model=_model_locked()
        entity=_mesh_query_integer(tag,caller,"tag")
        msh=_mesh_query_integer(element_type,caller,"element_type")
        msh32=try Int32(msh) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "$caller: element_type exceeds the Int32 range"))
        end
        spec=msh_spec(msh) # validates the type exists
        task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
        if entity>=0
            found=false
            for dimension in 0:3
                _model_entity_known(model,dimension,entity) &&
                    (found=true;break)
            end
            found || throw(ArgumentError(
                "$caller: unknown entity tag $entity"))
        end
        # Cache columns stay virtual until the task slice is known so a
        # partition only materializes its own share of the data.
        cached=LAST_MESH[]
        cells=nothing
        positions=nothing
        offset=0
        ncache=0
        cache_spans=nothing
        if cached!==nothing
            class=_cached_classification_locked(cached)
            overlay=_high_order_overlay(cached)
            if overlay!==nothing && Int32(msh)==_p2_etype(overlay)
                offset=_p2_tag_offset(cached,overlay)
                cells=_p2_cells(overlay)
                if entity<0
                    ncache=size(cells,2)
                else
                    class===nothing && throw(ArgumentError(
                        "$caller: entity-specific data require mesh " *
                        "classification metadata; use a negative tag to " *
                        "query the complete cache"))
                    _mesh_classified_entity(
                        model,class,spec.dim,entity,caller)
                    positions=_mesh_entity_cell_positions(
                        class,Int(_p2_skeleton_etype(overlay)),entity)
                    ncache=length(positions)
                end
            elseif cached isa MixedMesh
                entity<0 || begin
                    class===nothing && throw(ArgumentError(
                        "$caller: entity-specific data require mesh classification metadata"))
                    haskey(model.discrete,(spec.dim,entity)) ||
                        _mesh_classified_entity(model,class,spec.dim,entity,caller)
                end
                cache_spans=Tuple{Int,Matrix{Int32},Union{Nothing,Vector{Int}}}[]
                for (kind,_,block_offset,block_cells,owners) in _cache_catalog(cached,class)
                    kind==msh32 || continue
                    columns=_native_has_ghost_entities(model) ?
                        _public_bulk_cell_positions(model,spec.dim,owners,entity;offset=block_offset) :
                        entity<0 ? nothing : findall(==(Int32(entity)),owners)
                    count=columns===nothing ? size(block_cells,2) : length(columns)
                    count==0 && continue
                    push!(cache_spans,(block_offset,block_cells,columns))
                    ncache=Base.checked_add(ncache,count)
                end
            elseif overlay===nothing || Int32(msh)!=_p2_skeleton_etype(overlay)
                block=_mesh_element_block(cached,msh)
                if block!==nothing
                    offset,cells=block
                    if entity<0
                        ncache=size(cells,2)
                    else
                        class===nothing && throw(ArgumentError(
                            "$caller: entity-specific data require mesh " *
                            "classification metadata; use a negative tag to " *
                            "query the complete cache"))
                        haskey(model.discrete,(spec.dim,entity)) ||
                            _mesh_classified_entity(
                                model,class,spec.dim,entity,caller)
                        positions=_mesh_entity_cell_positions(class,msh,entity)
                        ncache=length(positions)
                    end
                end
            end
        end
        rtags,rnodes=_record_elements_of_type(model,msh32,entity)
        total=ncache+length(rtags)
        total==0 && return UInt64[],UInt64[]
        selected=_mesh_task_range(total,task_index,task_count)
        isempty(selected) && return UInt64[],UInt64[]
        first_selected,last_selected=first(selected),last(selected)
        nodes_per=Int(spec.nnodes)
        tags=UInt64[]
        node_tags=UInt64[]
        if first_selected<=ncache
            cache_end=min(last_selected,ncache)
            if cache_spans!==nothing
                preceding=0
                public=_mesh_public_tags(cached)
                for (block_offset,block_cells,block_positions) in cache_spans
                    count=block_positions===nothing ? size(block_cells,2) : length(block_positions)
                    left=max(first_selected,preceding+1)-preceding
                    right=min(cache_end,preceding+count)-preceding
                    if left<=right
                        chosen=block_positions===nothing ? (left:right) :
                            @view block_positions[left:right]
                        append!(tags,_cache_element_tags(public,block_offset .+ chosen))
                        append!(node_tags,_cache_node_tags(public,vec(@view block_cells[:,chosen])))
                    end
                    preceding+=count
                    preceding>=cache_end && break
                end
            elseif positions===nothing
                columns=first_selected:cache_end
                append!(tags,_cache_element_tags(_mesh_public_tags(cached),offset .+ columns))
                append!(node_tags,_cache_node_tags(_mesh_public_tags(cached),vec(@view cells[:,columns])))
            else
                chosen=@view positions[first_selected:cache_end]
                append!(tags,_cache_element_tags(_mesh_public_tags(cached),offset .+ chosen))
                append!(node_tags,_cache_node_tags(_mesh_public_tags(cached),vec(@view cells[:,chosen])))
            end
        end
        if last_selected>ncache
            record_first=max(first_selected,ncache+1)-ncache
            record_last=last_selected-ncache
            append!(tags,@view rtags[record_first:record_last])
            append!(node_tags,@view rnodes[
                (record_first-1)*nodes_per+1:record_last*nodes_per])
        end
        return tags,node_tags
    end
end

# Nodes (tags, flat coords, flat params) used by record elements of type `msh`
# on entity `tag` — or every record when `tag` is negative. `msh` is a valid
# Int32 MSH type.
function _record_nodes_of_type(m::GeoModel,msh::Int32,tag::Int,
                               parametric::Bool)
    node_tags=UInt64[]
    coordinates=Float64[]
    parameters=Float64[]
    spec=msh_spec(msh)
    edim_filter=tag<0 ? -1 : Int(spec.dim)
    index_of=_record_node_index(m)
    for (edim,etag,record) in _discrete_mesh_records(m)
        (tag<0 || (etag==tag && edim==edim_filter)) || continue
        for i in eachindex(record.element_tags)
            msh_spec(record.element_types[i]).family==spec.family || continue
            for node in record.element_nodes[i]
                owned=get(index_of,node,nothing)
                push!(node_tags,UInt64(node))
                coordinate=_mesh_public_node_coords(m,LAST_MESH[],node)
                coordinate===nothing && throw(ArgumentError(
                    "API.mesh.get_nodes_by_element_type: node tag $node has no coordinates"))
                append!(coordinates,coordinate)
                if parametric
                    # Params are reported at the element entity's dimension;
                    # a node owned by a different-dim record contributes a
                    # resized (zero-padded) parameter column.
                    column=if owned===nothing
                        _get_node_native_lookup_live(node)[2]
                    else
                        owner,position=owned
                        size(owner.node_params,2)==length(owner.node_tags) ?
                            owner.node_params[:,position] : Float64[]
                    end
                    if length(column)==edim
                        append!(parameters,column)
                    else
                        for row in 1:edim
                            push!(parameters,
                                  row<=length(column) ?
                                      column[row] : 0.0)
                        end
                    end
                end
            end
        end
    end
    return node_tags,coordinates,parameters
end

function _get_nodes_by_element_type(element_type,tag=-1,
                                    return_parametric_coord=true)
    caller="API.mesh.get_nodes_by_element_type"
    return lock(STATE_LOCK) do
        model=_model_locked()
        parametric=_mesh_query_bool(
            return_parametric_coord,caller,"return_parametric_coord")
        entity=_mesh_query_integer(tag,caller,"tag")
        msh32=try
            Int32(_mesh_query_integer(element_type,caller,"element_type"))
        catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "$caller: element_type exceeds the Int32 range"))
        end
        cached=LAST_MESH[]
        node_tags=UInt64[]
        coordinates=Float64[]
        parameters=Float64[]
        if cached!==nothing
            # Gmsh selects the parent element family here, independently of
            # the requested order, and emits every actual interpolation node.
            requested_spec=msh_spec(msh32)
            _mesh_query_type_block(cached,element_type,tag,caller)
            overlay=_high_order_overlay(cached)
            class=_cached_classification_locked(cached)
            for (stored_msh,stored_dim,stored_offset,stored_cells,stored_owners) in _cache_catalog(cached,class)
                msh_spec(stored_msh).family==requested_spec.family || continue
                published_msh=overlay!==nothing && stored_msh==_p2_skeleton_etype(overlay) ?
                    Int(_p2_etype(overlay)) : Int(stored_msh)
                if cached isa MixedMesh
                    # Parent-family node queries follow actual element order,
                    # including interleaved polynomial orders on one entity.
                    query_mesh=cached
                    block=(0,stored_cells)
                    positions=entity<0 && !_native_has_ghost_entities(model) ? nothing :
                        _public_bulk_cell_positions(model,Int(stored_dim),stored_owners,entity;offset=stored_offset)
                else
                    query_mesh,_,block,positions=_published_mesh_query_type_block(
                        cached,published_msh,tag,caller)
                end
                if block!==nothing
                    _,cells=block
                    # Read a whole block in place; label the node rows in
                    # place; adopt the first block's arrays as the result.
                    selected=positions===nothing ? cells :
                        cells[:,_mesh_selected_columns(cells,positions)]
                    nt,co=_mesh_nodes_for_cells(query_mesh,selected)
                    public=_mesh_public_tags(cached)
                    if public!==nothing
                        for i in eachindex(nt)
                            nt[i]=_cache_node_tag(public,Int(nt[i]))
                        end
                    end
                    isempty(node_tags) ? (node_tags=nt) : append!(node_tags,nt)
                    isempty(coordinates) ? (coordinates=co) : append!(coordinates,co)
                    if parametric
                        class=_cached_classification_locked(cached)
                        if class!==nothing && class.public_tags!==nothing && cached isa MixedMesh
                            # A tagged cache stores every node's parameters on
                            # its owner: read them in entry order (what the
                            # grouped route below returns for such a cache,
                            # without a lookup table and vector per node).
                            _mesh_append_stored_parameters!(parameters,class,selected)
                        elseif class!==nothing
                            # Gmsh packs each repeated node's parameters on its
                            # owning entity — one `u` for Line owners, `(u, v)`
                            # for Plane owners, and nothing for Point or Volume
                            # owners — in entry order.
                            node_list=Int.(vec(selected))
                            groups=Dict{Tuple{Int,Int32},Vector{Int}}()
                            for node in unique(node_list)
                                owner=node<=length(class.node_entities) ?
                                    class.node_entities[node] :
                                    LAST_MESH_HIGH_ORDER_MIDS[][node-length(class.node_entities)]
                                owner[1] in (1,2) || continue
                                push!(get!(groups,owner,Int[]),node)
                            end
                            node_parameters=Dict{Int,Vector{Float64}}()
                            for ((owner_dim,owner_tag),members) in groups
                                if class.public_tags!==nothing && cached isa MixedMesh
                                    for node in members
                                        node_parameters[node]=_mesh_entity_parameters(
                                            model,cached,owner_dim,Int(owner_tag),[node])
                                    end
                                    continue
                                end
                                values=_mesh_entity_parameters(
                                    model,query_mesh,owner_dim,Int(owner_tag),members)
                                length(values)==length(members)*owner_dim || continue
                                for (index,node) in enumerate(members)
                                    node_parameters[node]=values[
                                        (index-1)*owner_dim+1:index*owner_dim]
                                end
                            end
                            for node in node_list
                                append!(parameters,get(
                                    node_parameters,node,Float64[]))
                            end
                        end
                    end
                end
            end
        end
        rtags,rcoords,rparams=_record_nodes_of_type(
            model,msh32,entity,parametric)
        append!(node_tags,rtags)
        append!(coordinates,rcoords)
        append!(parameters,rparams)
        return node_tags,coordinates,parameters
    end
end

# Each node's stored parameters on its Curve or Surface owner, in entry order
# (none for Point and Volume owners), sized once.
function _mesh_append_stored_parameters!(parameters::Vector{Float64},class,nodes)
    width(node)=(owner=class.node_entities[node];stored=class.node_parametric[node];
        owner[1] in (1,2) && stored!==nothing ? min(owner[1],length(stored)) : 0)
    sizehint!(parameters,length(parameters)+sum(width,nodes;init=0))
    for node in nodes
        count=width(node)
        count==0 || append!(parameters,@view class.node_parametric[node][1:count])
    end
    return parameters
end

# Node-tag lists of record elements of type `msh` on entity `tag` (all records
# when `tag` is negative).
function _record_cells_of_type(m::GeoModel,msh::Int32,tag::Int)
    cells=Vector{UInt64}[]
    edim_filter=tag<0 ? -1 : Int(msh_spec(msh).dim)
    for (edim,etag,record) in _discrete_mesh_records(m)
        (tag<0 || (etag==tag && edim==edim_filter)) || continue
        for i in eachindex(record.element_tags)
            record.element_types[i]==msh && push!(cells,record.element_nodes[i])
        end
    end
    return cells
end

function _get_barycenters(element_type,tag,fast,primary,task=0,num_tasks=1)
    caller="API.mesh.get_barycenters"
    return lock(STATE_LOCK) do
        model=_model_locked()
        entity=_mesh_query_integer(tag,caller,"tag")
        msh=_mesh_query_integer(element_type,caller,"element_type")
        msh_spec(msh)
        msh32=try Int32(msh) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "$caller: element_type exceeds the Int32 range"))
        end
        fast_mode=_mesh_query_bool(fast,caller,"fast")
        primary_mode=_mesh_query_bool(primary,caller,"primary")
        primary_count=msh_properties(msh).num_primary_nodes
        task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
        if entity>=0
            known=any(dimension->_model_entity_known(
                          model,dimension,entity),0:3)
            known || throw(ArgumentError(
                "$caller: unknown entity tag $entity"))
        end
        # Count cache and record elements before the task slice so only the
        # selected elements' barycenters are ever computed.
        cached=LAST_MESH[]
        query_mesh=cached
        cells=nothing
        columns=nothing
        ncache=0
        if cached!==nothing
            query_mesh,_,block,positions=_published_mesh_query_type_block(
                cached,element_type,tag,caller)
            if block!==nothing
                _,cells=block
                columns=_mesh_selected_columns(cells,positions)
                ncache=length(columns)
            end
        end
        record_dim=entity<0 ? -1 : Int(msh_spec(msh).dim)
        record_count=0
        for (edim,etag,record) in _discrete_mesh_records(model)
            (entity<0 || (etag==entity && edim==record_dim)) || continue
            record_count+=count(==(msh32),record.element_types)
        end
        selected=_mesh_task_range(
            ncache+record_count,task_index,task_count)
        isempty(selected) && return Float64[]
        first_selected,last_selected=first(selected),last(selected)
        result=Float64[]
        if first_selected<=ncache
            chosen=@view columns[first_selected:min(last_selected,ncache)]
            node_count=primary_mode ? primary_count : size(cells,1)
            append!(result,_mesh_barycenters(
                query_mesh,@view(cells[1:node_count,chosen]),fast_mode,caller))
        end
        if last_selected>ncache
            record_first=max(first_selected,ncache+1)-ncache
            record_last=last_selected-ncache
            seen=0
            for (edim,etag,record) in _discrete_mesh_records(model)
                (entity<0 || (etag==entity && edim==record_dim)) ||
                    continue
                matching=findall(==(msh32),record.element_types)
                lo=max(1,record_first-seen)
                hi=min(record_last-seen,length(matching))
                if lo>hi
                    seen+=length(matching)
                    continue
                end
                for i in @view matching[lo:hi]
                    nodes=record.element_nodes[i]
                    node_count=primary_mode ? primary_count : length(nodes)
                    weight=fast_mode ? 1.0 :
                           inv(Float64(node_count))
                    bx=by=bz=0.0
                    for local_node in 1:node_count
                        node=nodes[local_node]
                        coordinate=_mesh_public_node_coords(model,cached,node)
                        coordinate===nothing && throw(ArgumentError(
                            "$caller: node tag $node has no coordinates"))
                        bx+=weight*coordinate[1]
                        by+=weight*coordinate[2]
                        bz+=weight*coordinate[3]
                    end
                    all(isfinite,(bx,by,bz)) || throw(ArgumentError(
                        "$caller: element coordinate sum is not " *
                        "Float64-representable"))
                    append!(result,(bx,by,bz))
                end
                seen+=length(matching)
                seen>=record_last && break
            end
        end
        return result
    end
end

# `patterns` applied to record-element node-tag lists — the record equivalent
# of `_mesh_pattern_nodes`.
function _record_pattern_nodes(cells::Vector{Vector{UInt64}},patterns)
    isempty(patterns) && return UInt64[]
    result=UInt64[]
    for cell in cells,pattern in patterns,local_node in pattern
        push!(result,UInt64(cell[local_node]))
    end
    return result
end

function _get_element_edge_nodes(element_type,tag=-1,primary=false,
                                 task=0,num_tasks=1)
    caller="API.mesh.get_element_edge_nodes"
    return lock(STATE_LOCK) do
        model=_model_locked()
        entity=_mesh_query_integer(tag,caller,"tag")
        msh=_mesh_query_integer(element_type,caller,"element_type")
        msh32=try Int32(msh) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "$caller: element_type exceeds the Int32 range"))
        end
        _mesh_query_bool(primary,caller,"primary")
        task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
        patterns=_mesh_query_edge_patterns(msh,primary,caller)
        cached=LAST_MESH[]
        cache_columns=0:-1
        cells=nothing
        if cached!==nothing
            _,_,block,positions=_published_mesh_query_type_block(
                cached,element_type,tag,caller)
            if block!==nothing
                _,cells=block
                cache_columns=_mesh_selected_columns(cells,positions)
            end
        end
        record_cells=_record_cells_of_type(model,msh32,entity)
        count=length(cache_columns)+length(record_cells)
        isempty(patterns) && return UInt64[]
        selected=_mesh_task_range(count,task_index,task_count)
        isempty(selected) && return UInt64[]
        output=UInt64[]
        cache_count=length(cache_columns)
        cache_selected=selected[1]:min(selected[end],cache_count)
        if !isempty(cache_selected) && cache_selected[1]<=cache_count
            append!(output,_cache_node_tags(_mesh_public_tags(cached),_mesh_pattern_nodes(
                @view(cells[:,cache_columns[cache_selected]]),patterns)))
        end
        record_first=max(selected[1],cache_count+1)
        record_first<=selected[end] && append!(output,_record_pattern_nodes(
            record_cells[record_first-cache_count:selected[end]-cache_count],
            patterns))
        return output
    end
end

function _get_element_face_nodes(element_type,face_type,tag=-1,primary=false,
                                 task=0,num_tasks=1)
    caller="API.mesh.get_element_face_nodes"
    return lock(STATE_LOCK) do
        model=_model_locked()
        entity=_mesh_query_integer(tag,caller,"tag")
        msh=_mesh_query_integer(element_type,caller,"element_type")
        msh32=try Int32(msh) catch err
            err isa InterruptException && rethrow()
            throw(ArgumentError(
                "$caller: element_type exceeds the Int32 range"))
        end
        face=_mesh_query_integer(face_type,caller,"face_type")
        face in (3,4) || throw(ArgumentError(
            "$caller: face_type must be 3 (triangle) or 4 (quadrangle)"))
        _mesh_query_bool(primary,caller,"primary")
        task_index,task_count=_mesh_query_tasks(task,num_tasks,caller)
        patterns=_mesh_query_face_patterns(msh,face,primary,caller)
        cached=LAST_MESH[]
        cache_columns=0:-1
        cells=nothing
        if cached!==nothing
            _,_,block,positions=_published_mesh_query_type_block(
                cached,element_type,tag,caller)
            if block!==nothing
                _,cells=block
                cache_columns=_mesh_selected_columns(cells,positions)
            end
        end
        record_cells=_record_cells_of_type(model,msh32,entity)
        count=length(cache_columns)+length(record_cells)
        isempty(patterns) && return UInt64[]
        selected=_mesh_task_range(count,task_index,task_count)
        isempty(selected) && return UInt64[]
        output=UInt64[]
        cache_count=length(cache_columns)
        cache_selected=selected[1]:min(selected[end],cache_count)
        if !isempty(cache_selected) && cache_selected[1]<=cache_count
            append!(output,_cache_node_tags(_mesh_public_tags(cached),_mesh_pattern_nodes(
                @view(cells[:,cache_columns[cache_selected]]),patterns)))
        end
        record_first=max(selected[1],cache_count+1)
        record_first<=selected[end] && append!(output,_record_pattern_nodes(
            record_cells[record_first-cache_count:selected[end]-cache_count],
            patterns))
        return output
    end
end

function _get_max_node_tag()
    return lock(STATE_LOCK) do
        model=_model_locked()
        NODE_COUNTER_WRAPPED[] && return NODE_TAG_MAX[]
        cached=LAST_MESH[]
        overlay=_high_order_overlay(cached)
        maximum_tag=overlay===nothing ?
            (cached===nothing ? 0 : nnodes(cached)) : nnodes(overlay)
        table=_mesh_public_tags(cached)
        table===nothing || (maximum_tag=maximum(table.node_tags;init=UInt64(0)))
        # Every record entry, not only the caller-owned ones: an entry a
        # covered record mirrors from the cache is a cache tag, already in the
        # maximum, so the result is the same without filtering the mirrors.
        for records in (model.discrete,model.meshing.attached),record in values(records)
            maximum_tag=max(maximum_tag,maximum(record.node_tags;init=UInt64(0)))
        end
        return max(UInt64(maximum_tag),NODE_TAG_MAX[])
    end
end

function _get_max_element_tag()
    return lock(STATE_LOCK) do
        model=_model_locked()
        ELEMENT_COUNTER_WRAPPED[] && return ELEMENT_TAG_MAX[]
        cached=LAST_MESH[]
        _,_,total=cached===nothing ? (0,0,0) : _mesh_element_offsets(cached)
        maximum_tag=total
        table=_mesh_public_tags(cached)
        table===nothing || (maximum_tag=maximum(table.element_tags;init=UInt64(0)))
        # As in `_get_max_node_tag`: mirrored entries are cache tags.
        for records in (model.discrete,model.meshing.attached),record in values(records)
            maximum_tag=max(maximum_tag,maximum(record.element_tags;init=UInt64(0)))
        end
        return max(UInt64(maximum_tag),ELEMENT_TAG_MAX[])
    end
end

# Re-derive the classification after uniform refinement without a geometric
# re-projection: each refined cell inherits its parent cell's owner (children
# are emitted in fixed groups of 2/4/8 per parent), kept nodes keep their
# owner, and each new edge-midpoint node takes its certified primary-edge
# carrier. Actual parent boundary triangles also certify the newly introduced
# interior edges of their four child faces.
function _inherit_refined_classification(class::_MeshClassification,
                                         refined::Mesh,cache::Mesh,model::GeoModel)
    mesh=class.mesh
    function inherit(cells::AbstractMatrix{Int32},entities,fanout)
        isempty(entities) && return entities
        result=Vector{Int32}(undef,size(cells,2))
        for cell in axes(cells,2)
            result[cell]=entities[(cell-1)÷fanout+1]
        end
        return result
    end
    seg_entities=inherit(refined.segs,class.seg_entities,2)
    tri_entities=inherit(refined.tris,class.tri_entities,4)
    tet_entities=inherit(refined.tets,class.tet_entities,8)
    # Reuse the refiner's node compaction and edge ordering. Coordinates are
    # not identities: distinct nodes may coincide, and any fixed rounding
    # scale would collapse small meshes or overflow on large coordinates.
    used=falses(nnodes(mesh))
    Refine._mark_referenced!(used,mesh)
    remap,compact_nodes=Refine._compact_map(used)
    edge_count=nsegs(mesh)+3ntris(mesh)+6ntets(mesh)
    edges=Refine._edge_records(mesh,remap,edge_count)
    node_entities=fill((0,Int32(0)),nnodes(refined))
    for old in eachindex(used)
        used[old] || continue
        node_entities[remap[old]]=class.node_entities[old]
    end
    midpoint_ids=Dict(edge=>Int32(compact_nodes+index) for (index,edge) in pairs(edges))
    parent_edges,parent_faces,parent_quads=isempty(class.edge_entities) ?
        _api_mesh_support_entities(mesh,class.seg_entities,class.tri_entities,class.tet_entities) :
        (class.edge_entities,class.face_entities,class.quad_entities)
    edge_entities=Dict{NTuple{2,Int32},Tuple{Int,Int32}}()
    face_entities=Dict{NTuple{3,Int32},Tuple{Int,Int32}}()
    quad_entities=Dict{NTuple{4,Int32},Tuple{Int,Int32}}()
    edge_conflicts=Set{NTuple{2,Int32}}()
    face_conflicts=Set{NTuple{3,Int32}}()
    quad_conflicts=Set{NTuple{4,Int32}}()
    for (msh,cells,owners) in ((1,refined.segs,seg_entities),
                             (2,refined.tris,tri_entities),
                             (4,refined.tets,tet_entities))
        _api_support_cells!(edge_entities,edge_conflicts,face_entities,
                            face_conflicts,quad_entities,quad_conflicts,msh,cells,owners)
    end
    for (key,owner) in parent_edges
        a,b=remap[key[1]],remap[key[2]]
        (a==0 || b==0) && continue
        midpoint=get(midpoint_ids,minmax(a,b),Int32(0))
        midpoint==0 && continue
        node_entities[midpoint]=owner
        _api_support_insert!(edge_entities,edge_conflicts,minmax(a,midpoint),owner)
        _api_support_insert!(edge_entities,edge_conflicts,minmax(midpoint,b),owner)
    end
    for (key,owner) in parent_faces
        a,b,c=remap[key[1]],remap[key[2]],remap[key[3]]
        (a==0 || b==0 || c==0) && continue
        mab=get(midpoint_ids,minmax(a,b),Int32(0))
        mbc=get(midpoint_ids,minmax(b,c),Int32(0))
        mca=get(midpoint_ids,minmax(c,a),Int32(0))
        (mab==0 || mbc==0 || mca==0) && continue
        for face in ((a,mab,mca),(mab,mbc,mca),(mab,b,mbc),(mca,mbc,c))
            _api_support_insert!(face_entities,face_conflicts,
                _api_support_face(face...),owner)
            for (i,j) in ((1,2),(2,3),(3,1))
                _api_support_insert!(edge_entities,edge_conflicts,minmax(face[i],face[j]),owner)
            end
        end
    end
    _api_check_support_conflicts(edge_conflicts,face_conflicts,quad_conflicts)
    all(owner->owner!=(0,Int32(0)),node_entities) || throw(ArgumentError(
        "API.mesh.refine: actual primary-edge carrier metadata is incomplete"))
    parameters=Union{Nothing,NodeParameter}[nothing for _ in 1:nnodes(refined)]
    for old in eachindex(used)
        used[old] || continue
        parameters[remap[old]]=class.node_parametric[old]
    end
    for index in compact_nodes+1:nnodes(refined)
        dim,tag=node_entities[index]
        dim in (1,2) && _relocation_native_entity(model,dim,Int(tag)) || continue
        parameters[index]=_api_model_parametrization(model,dim,Int(tag),
            collect(@view refined.coords[:,index]))
    end
    return _MeshClassification(cache,class.entity,class.entities,
        node_entities,class.boundaries,seg_entities,tri_entities,
        tet_entities,Dict{Int,Vector{Int32}}(1=>seg_entities,2=>tri_entities,4=>tet_entities),
        nothing,edge_entities,face_entities,quad_entities,parameters)
end

function _refine_native_lookup_live(;max_nodes=typemax(Int32),max_cells=typemax(Int32))
    return _joined_mesh_change("API.mesh.refine";need_cache=true) do
        m=_model_locked()
        cached=LAST_MESH[]
        if cached===nothing
            any(entry->!isempty(entry[3].element_tags),
                _discrete_mesh_records(m;include_authoritative=true)) || throw(ArgumentError(
                "API.mesh.refine: no mesh; call API.mesh.generate first"))
            Int(get(OPTIONS,"Mesh.SubdivisionAlgorithm",0.0))==3 ||
                return _mixed_refine_raw_locked!(m,max_nodes,max_cells)
            # Only records hold the mesh (after a synchronize, say): publish
            # them as the cache, as the red refinement's raw route reads them,
            # and split that.
            plan=_reclassify_nodes_plan(m,nothing,nothing,"API.mesh.refine";
                node_max=NODE_TAG_MAX[],element_max=ELEMENT_TAG_MAX[],preserve_mesh_owners=true)
            _barycentric_refine_check(plan.mesh,"API.mesh.refine")
            _commit_tagged_plan_locked!(plan;preserve_visibility=true,reconcile_records=false)
            _barycentric_refine_cache_locked!("API.mesh.refine")
            return _copy_mesh(LAST_MESH[])
        end
        if cached isa MixedMesh && Int(get(OPTIONS,"Mesh.SubdivisionAlgorithm",0.0))==3
            # `GModel::refineMesh(..., barycentric)`: BarycentricRefineMesh.
            _barycentric_refine_cache_locked!("API.mesh.refine")
            return _copy_mesh(LAST_MESH[])
        end
        cached isa MixedMesh && return _mixed_refine_locked!(m,cached,max_nodes,max_cells)
        overlay=_high_order_overlay(cached)
        (overlay===nothing || _high_order_overlay_is_straight(overlay)) ||
            throw(ArgumentError(
                "API.mesh.refine: curved quadratic simplex refinement is not " *
                "implemented; existing actual midpoint geometry is retained"))
        staged_model=overlay===nothing ? nothing : Model._model_mesh_transaction_copy(m)
        # `reverse` may legitimately invert tets; refinement preserves
        # orientation, so an inverted input yields an inverted (but otherwise
        # structurally valid) output — bypass only the orientation check.
        refined=refine_uniform(
            cached;max_nodes=max_nodes,max_cells=max_cells,
            require_positive_tets=false)
        class=_cached_classification_locked(cached)
        cache=_copy_mesh(refined)
        new_class=if class===nothing
            nothing
        else
            # Refinement changes the actual subdivision, including layered
            # source grids. Inherit certified parent supports for single and
            # multiple entities instead of reprojecting onto the old topology.
            _inherit_refined_classification(class,refined,cache,m)
        end
        if class!==nothing && class.public_tags!==nothing
            public=class.public_tags
            used=falses(nnodes(cached));Refine._mark_referenced!(used,cached)
            remap,compact=Refine._compact_map(used)
            edges=Refine._edge_records(cached,remap,nsegs(cached)+3ntris(cached)+6ntets(cached))
            nodes=public.node_tags[findall(used)]
            retained=Dict{NTuple{2,Int32},UInt64}()
            if overlay!==nothing
                for column in axes(_p2_cells(overlay),2),(slot,i,j) in _p2_edge_slots(overlay)
                    a,b=_p2_cells(overlay)[i,column],_p2_cells(overlay)[j,column]
                    retained[minmax(remap[a],remap[b])]=public.node_tags[_p2_cells(overlay)[slot,column]]
                end
            end
            maximum_node=NODE_TAG_MAX[]
            for edge in edges
                label=get(retained,edge,UInt64(0))
                if label==0
                    maximum_node<typemax(Int32) || throw(ArgumentError(
                        "API.mesh.refine: refined public node tags exceed Int32"))
                    maximum_node+=1;label=maximum_node
                end
                push!(nodes,label)
            end
            prepared=overlay===nothing ? nothing : _prepare_high_order_overlay(cache,new_class,"API.mesh.refine")
            if prepared!==nothing
                count=nnodes(prepared[1])-nnodes(cache)
                maximum_node<=typemax(Int32)-count || throw(ArgumentError(
                    "API.mesh.refine: refined public node tags exceed Int32"))
                append!(nodes,maximum_node .+ UInt64.(1:count));maximum_node+=count
            end
            _,_,count=_mesh_element_offsets(cache)
            ELEMENT_TAG_MAX[]<=typemax(Int32)-count || throw(ArgumentError(
                "API.mesh.refine: refined public element tags exceed Int32"))
            tags=ELEMENT_TAG_MAX[] .+ UInt64.(1:count)
            table=_cache_public_tags(cache;authority=public.authority,node_tags=nodes,
                element_tags=tags,node_count=length(nodes))
            new_class=_classification_with_public_tags(new_class,table)
            _validate_retained_cache_references(m,cached,new_class,"API.mesh.refine")
            _replace_mesh_cache_with_overlay_locked!(cache,new_class,"API.mesh.refine";
                prepared_overlay=prepared,staged_model)
            NODE_TAG_MAX[]=max(NODE_TAG_MAX[],maximum_node)
            return refined
        end
        _replace_mesh_cache_with_overlay_locked!(cache,new_class,"API.mesh.refine";
            overlay,staged_model)
        refined
    end
end

# Selective clear on the flat shared-node cache, mirroring Gmsh's per-entity
# mesh ownership: cells classified on a cleared entity are removed; nodes owned
# by such an entity drop when no surviving cell references them and reclassify
# to the lowest-dimension (then lowest-tag) surviving owner otherwise. Entities
# that own no cells in the cache — points, or boundary entities of a higher-
# dimensional generating entity — are no-ops, matching Gmsh 4.15.2's retention
# of boundary meshes and unmeshable vertices.
function _clear_classified_mesh(mesh::Mesh,class::_MeshClassification,
                                cleared::Set{Tuple{Int,Int32}};node_map=nothing)
    cell_blocks=((1,mesh.segs,class.seg_entities),
                 (2,mesh.tris,class.tri_entities),
                 (3,mesh.tets,class.tet_entities))
    cleared_with_cells=Set{Tuple{Int,Int32}}()
    kept_columns=[Vector{Int}() for _ in cell_blocks]
    for (block,(dim,cells,owners)) in enumerate(cell_blocks)
        kept=kept_columns[block]
        sizehint!(kept,size(cells,2))
        for column in axes(cells,2)
            if (dim,owners[column]) in cleared
                push!(cleared_with_cells,(dim,owners[column]))
            else
                push!(kept,column)
            end
        end
    end
    isempty(cleared_with_cells) && return mesh,class
    count=nnodes(mesh)
    # Lowest-dimension (then lowest-tag) surviving owner referencing each node.
    survivors=Vector{Tuple{Int,Int32}}(undef,count)
    fill!(survivors,(4,Int32(0)))
    for (block,(dim,cells,owners)) in enumerate(cell_blocks)
        for column in kept_columns[block]
            owner=(dim,owners[column])
            for row in axes(cells,1)
                node=Int(cells[row,column])
                owner<survivors[node] && (survivors[node]=owner)
            end
        end
    end
    referenced=falses(count)
    for (block,(dim,cells,owners)) in enumerate(cell_blocks)
        for column in kept_columns[block], row in axes(cells,1)
            referenced[Int(cells[row,column])]=true
        end
    end
    keep=falses(count)
    for node in 1:count
        owner=class.node_entities[node]
        if owner in cleared_with_cells
            keep[node]=referenced[node]
        else
            keep[node]=true
        end
    end
    old_to_new=zeros(Int32,count)
    index=0
    for node in 1:count
        keep[node] && (index+=1;old_to_new[node]=index)
    end
    node_map===nothing || (node_map[]=old_to_new)
    index==0 && return nothing,nothing
    coordinates=mesh.coords[:,keep]
    node_entities=Vector{Tuple{Int,Int32}}(undef,index)
    out=0
    for node in 1:count
        keep[node] || continue
        out+=1
        owner=class.node_entities[node]
        node_entities[out]=
            owner in cleared_with_cells ? survivors[node] : owner
    end
    remapped=Vector{Matrix{Int32}}(undef,3)
    cell_entities=Vector{Vector{Int32}}(undef,3)
    for (block,(dim,cells,owners)) in enumerate(cell_blocks)
        kept=kept_columns[block]
        result=Matrix{Int32}(undef,size(cells,1),length(kept))
        for (target,column) in enumerate(kept), row in axes(cells,1)
            result[row,target]=old_to_new[cells[row,column]]
        end
        remapped[block]=result
        cell_entities[block]=owners[kept]
    end
    replacement=Mesh(coordinates;segs=remapped[1],tris=remapped[2],
                     tets=remapped[3],
                     seg_tag=mesh.seg_tag[kept_columns[1]],
                     tri_tag=mesh.tri_tag[kept_columns[2]],
                     tet_tag=mesh.tet_tag[kept_columns[3]])
    record=_api_rebind_class(class,replacement;node_entities,
        seg_entities=cell_entities[1],tri_entities=cell_entities[2],
        tet_entities=cell_entities[3],primary_map=old_to_new,selections=kept_columns)
    return replacement,record
end

# Drop every node and element stored on a discrete/attached record, keeping
# the entity itself (Gmsh's `clear` removes mesh data, not entities).
function _record_clear!(record)
    empty!(record.node_native_params)
    empty!(record.node_tags)
    record.node_coords=Matrix{Float64}(undef,3,0)
    record.node_params=Matrix{Float64}(undef,size(record.node_params,1),0)
    empty!(record.element_types)
    empty!(record.element_tags)
    empty!(record.element_nodes)
    return nothing
end

# GModel::deleteMesh checks each requested entity in declaration order. A
# boundary remains meshed while a direct upward entity still has elements;
# clearing that parent earlier in the selection makes the boundary eligible.
function _mesh_clear_selection(model,cached,class,pairs;upward_override=nothing)
    live=Set{Tuple{Int,Int32}}()
    if cached!==nothing
        for (_,dim,_,cells,owners) in _cache_catalog(cached,class)
            isempty(cells) || union!(live,((dim,owner) for owner in owners))
        end
    end
    for (dim,tag,record) in _discrete_mesh_records(model)
        any(!isempty,record.element_tags) && push!(live,(dim,Int32(tag)))
    end
    upward=Dict{Tuple{Int,Int32},Vector{Tuple{Int,Int32}}}()
    if class!==nothing
        for ((dim,tag),boundaries) in class.boundaries
            dim==0 && continue
            for boundary in boundaries
                push!(get!(()->Tuple{Int,Int32}[],upward,(dim-1,abs(boundary))),
                      (dim,tag))
            end
        end
    elseif upward_override!==nothing
        for (owner,parents) in upward_override
            upward[owner]=copy(parents)
        end
    else
        for (dim,tag) in pairs
            parents,_=model_adjacencies(model,dim,tag)
            upward[(dim,Int32(tag))]=Tuple{Int,Int32}[
                (dim+1,Int32(parent)) for parent in parents]
        end
    end
    # Uncached discrete records can add a parent absent from the cache catalog.
    for ((dim,tag),record) in model.discrete, (bdim,btag) in record.boundary
        push!(get!(()->Tuple{Int,Int32}[],upward,(bdim,Int32(abs(btag)))),
              (dim,Int32(tag)))
    end
    cleared=Set{Tuple{Int,Int32}}()
    for (dim,tag) in pairs
        owner=(dim,Int32(tag))
        parents=get(upward,owner,nothing)
        parents!==nothing && any(parent->parent in live,parents) && continue
        push!(cleared,owner)
        delete!(live,owner)
    end
    return cleared
end

function _clear_mesh_native_lookup_live(dim_tags=();upward_override=nothing)
    caller="API.mesh.clear"
    return lock(STATE_LOCK) do
        model=_model_locked()
        pairs=_mesh_parse_dim_tags(dim_tags,caller)
        if isempty(pairs)
            cleared_authority=Model._model_mesh_cleared_authority(model.meshing.mesh_authority)
            Model._model_periodic_uid_clear!(model.meshing.periodic_uid_history,
                collect(keys(model.meshing.periodic_uid_history)))
            _replace_mesh_cache_locked!(nothing)
            model.meshing.mesh_authority=cleared_authority
            for (_,_,record) in _discrete_mesh_records(model)
                _record_clear!(record)
            end
            # `GModel::clearMesh` demeshes every entity — `deMeshGEdge`
            # drops each curve's stored discretization with it.
            empty!(model.curve_params)
            return nothing
        end
        cached=LAST_MESH[]
        class=cached===nothing ? nothing : _cached_classification_locked(cached)
        cached!==nothing && class===nothing && throw(ArgumentError(
            "$caller: entity-selective clearing requires mesh classification " *
            "metadata; pass an empty collection to clear the complete cache"))
        if class!==nothing
            for (dim,tag) in pairs
                _mesh_classified_entity(model,class,dim,tag,caller)
            end
        end
        cleared=_mesh_clear_selection(model,cached,class,pairs;upward_override)
        isempty(cleared) && return nothing
        staged=Model._model_mesh_transaction_copy(model)
        staged.meshing.size_callback=model.meshing.size_callback
        for (dim,tag) in pairs
            (dim,Int32(tag)) in cleared || continue
            record=_raw_model_mesh_record(staged,dim,tag)
            record===nothing || _record_clear!(record)
            dim==1 && delete!(staged.curve_params,tag)
        end
        if cached===nothing
            _periodic_uid_history_clear!(staged,model,nothing,nothing,nothing,nothing,cleared)
            index=_current_slot_index_locked()
            index!=0 && (MODEL_SLOTS[index].model=staged)
            CURRENT[]=staged
            return nothing
        end
        overlay=_high_order_overlay(cached)
        node_map=Ref{Union{Nothing,Vector{Int32}}}(nothing)
        replacement,record=cached isa Mesh ?
            _clear_classified_mesh(cached,class,cleared;node_map) :
            _clear_classified_mesh(cached,class,cleared)
        _periodic_uid_history_clear!(staged,model,cached,class,replacement,record,cleared)
        if replacement!==cached
            if replacement isa MixedMesh && record.public_tags!==nothing
                replacement,record=_mixed_refresh_periodic_links(staged,replacement,record,caller)
            end
        end
        if replacement!==cached
            _replace_mesh_cache_with_overlay_locked!(replacement,record,caller;
                overlay,certify=false,preserve_visibility=record!==nothing &&
                    record.public_tags!==nothing,
                staged_model=staged,primary_map=node_map[])
        else
            index=_current_slot_index_locked()
            index!=0 && (MODEL_SLOTS[index].model=staged)
            CURRENT[]=staged
        end
        nothing
    end
end

function _affine_transform_mesh(affine,dim_tags=())
    caller="API.mesh.affine_transform"
    return lock(STATE_LOCK) do
        model=_model_locked()
        pairs=_mesh_parse_dim_tags(dim_tags,caller)
        cached=LAST_MESH[]
        staged_model=cached isa Mesh && _high_order_overlay(cached)!==nothing ?
            Model._model_mesh_transaction_copy(model) : nothing
        staged_model===nothing || (model=staged_model)
        cached===nothing && isempty(model.discrete) &&
            isempty(model.meshing.attached) && throw(ArgumentError(
                "$caller: no mesh; call API.mesh.generate first"))
        coefficients,translation,_=_transform_gmsh_affine(affine,caller)
        matrix=reshape(collect(coefficients),3,3)
        # Discrete and attached records transform with (or instead of) the
        # generated cache: all records on the global form, selected entities
        # on the entity-selective form.
        selected_record_keys=nothing
        if !isempty(pairs)
            selected_record_keys=Set{Tuple{Int,Int}}(
                (Int(p[1]),Int(p[2])) for p in pairs)
        end
        orientation=_determinant_sign(coefficients,caller)
        # Authoritative records include covered entities: caller-owned entries
        # on them transform here while mirrored rows are rebuilt from the cache.
        for (edim,etag,record) in _discrete_mesh_records(model;include_authoritative=true)
            (selected_record_keys===nothing ||
             (edim,etag) in selected_record_keys) || continue
            record.node_coords=matrix*record.node_coords .+
                               reshape(collect(translation),3,1)
            if orientation<0
                for i in eachindex(record.element_nodes)
                    _record_reverse_connectivity!(
                        record.element_types[i],record.element_nodes[i])
                end
            end
        end
        cached===nothing && return Mesh(Matrix{Float64}(undef,3,0))
        if isempty(pairs)
            transformed=cached isa MixedMesh ? _mixed_affine_cache(cached,
                _cached_classification_locked(cached),matrix,translation;orientation) :
                affine_transform(cached,matrix;translation=translation)
        else
            class=_cached_classification_locked(cached)
            class===nothing && throw(ArgumentError(
                "$caller: entity-selective transformation requires mesh " *
                "classification metadata; pass an empty collection to " *
                "transform the complete cached mesh"))
            selected=_mesh_selected_entities(model,class,pairs,caller)
            mask=falses(nnodes(cached))
            for node in eachindex(class.node_entities)
                class.node_entities[node] in selected && (mask[node]=true)
            end
            transformed=cached isa MixedMesh ?
                _mixed_affine_cache(cached,class,matrix,translation,mask;orientation) :
                affine_transform(cached,matrix;translation=translation,node_mask=mask)
        end
        # An affine map preserves connectivity, so the classification stays
        # index-aligned; it is rebound to the transformed cache object.
        overlay=_high_order_overlay(cached)
        class=_cached_classification_locked(cached)
        cache=_copy_mesh(transformed)
        new_class=class===nothing ? nothing : cache isa MixedMesh ?
            _mixed_rebind_class(class,cache) : _api_rebind_class(class,cache)
        prepared=nothing
        if overlay!==nothing
            mid_coordinates=copy(overlay.coords)
            count=nnodes(cached)
            moved=matrix*(@view overlay.coords[:,count+1:end]) .+
                reshape(collect(translation),3,1)
            mid_owners=LAST_MESH_HIGH_ORDER_MIDS[]
            for index in axes(moved,2)
                (isempty(pairs) || mid_owners[index] in selected) || continue
                for axis in 1:3
                    mid_coordinates[axis,count+index]=moved[axis,index]
                end
            end
            prepared=_prepare_preserved_high_order_overlay(cache,new_class,cached,
                overlay,caller;mid_coordinates)
        end
        _replace_mesh_cache_with_overlay_locked!(cache,new_class,caller;
            prepared_overlay=prepared,preserve_visibility=true,staged_model)
        # The cache also holds lower-dimensional boundary cells. Return
        # the requested simplex view after rebinding its transformed rows.
        authority=model.meshing.mesh_authority
        if authority!==nothing && authority.mesh===cache && authority.carrier isa Mesh
            return _higher_returned_mesh(authority)
        end
        transformed
    end
end

# Rebuild the cache after dropping whole element columns from one block. Nodes
# and their entity ownership are retained (Gmsh 4.15.2 keeps orphan nodes);
# only the selected block's connectivity, per-cell owners, and tags shrink.
function _remove_element_columns(mesh::Mesh,class::_MeshClassification,
                                 dimension::Int,dropped::AbstractVector{Bool})
    overlay=_high_order_overlay(mesh)
    keep=.!dropped
    replacement=Mesh(mesh.coords;
        segs=dimension==1 ? mesh.segs[:,keep] : mesh.segs,
        tris=dimension==2 ? mesh.tris[:,keep] : mesh.tris,
        tets=dimension==3 ? mesh.tets[:,keep] : mesh.tets,
        seg_tag=dimension==1 ? mesh.seg_tag[keep] : mesh.seg_tag,
        tri_tag=dimension==2 ? mesh.tri_tag[keep] : mesh.tri_tag,
        tet_tag=dimension==3 ? mesh.tet_tag[keep] : mesh.tet_tag)
    record=_api_rebind_class(class,replacement;
        seg_entities=dimension==1 ? class.seg_entities[keep] : class.seg_entities,
        tri_entities=dimension==2 ? class.tri_entities[keep] : class.tri_entities,
        tet_entities=dimension==3 ? class.tet_entities[keep] : class.tet_entities,
        selections=[d==dimension ? findall(keep) : collect(axes(cells,2))
                    for (d,cells) in ((1,mesh.segs),(2,mesh.tris),(3,mesh.tets))])
    _replace_mesh_cache_with_overlay_locked!(replacement,record,"API.mesh.remove_elements";
        overlay,certify=false,preserve_visibility=record.public_tags!==nothing)
    return nothing
end

# Remove caller-tagged elements from a discrete/attached record. An empty
# `element_tags` removes every element on the entity; listed tags must exist.
function _record_remove_elements!(record,element_tags,caller::AbstractString)
    if isempty(element_tags)
        empty!(record.element_types)
        empty!(record.element_tags)
        empty!(record.element_nodes)
        return nothing
    end
    keep=trues(length(record.element_tags))
    for value in element_tags
        entry=_mesh_query_uid(value,caller,"element_tags entry")
        entry32=entry
        position=findfirst(==(entry32),record.element_tags)
        position===nothing && throw(ArgumentError(
            "$caller: element $entry is not classified on this entity"))
        keep[position]=false
    end
    record.element_types=record.element_types[keep]
    record.element_tags=record.element_tags[keep]
    record.element_nodes=record.element_nodes[keep]
    return nothing
end

function _remove_elements_native_lookup_live(dim,tag,element_tags=())
    caller="API.mesh.remove_elements"
    return lock(STATE_LOCK) do
        selected_tags=element_tags
        model=_model_locked()
        dimension=_mesh_query_integer(dim,caller,"dim")
        dimension in 0:3 || throw(ArgumentError(
            "$caller: dim must be in 0:3"))
        entity=_mesh_query_integer(tag,caller,"tag")
        (selected_tags isa AbstractVector || selected_tags isa Tuple) ||
            throw(ArgumentError(
                "$caller: element_tags must be a vector or tuple of " *
                "element tags"))
        cached=LAST_MESH[]
        class=cached===nothing ? nothing : _cached_classification_locked(cached)
        if class!==nothing && class.public_tags!==nothing
            return _remove_public_elements_locked!(model,cached,class,dimension,entity,selected_tags,caller)
        end
        # Discrete records own their full element namespace. Native attached
        # records can coexist with an admitted legacy cache on the same entity.
        record=get(model.discrete,(dimension,entity),nothing)
        if record!==nothing
            _record_remove_elements!(record,selected_tags,caller)
            return nothing
        end
        attached=_model_mesh_record(model,dimension,entity)
        pending_attached_tags=nothing
        if attached!==nothing
            if isempty(selected_tags)
                if cached===nothing
                    _record_remove_elements!(attached,selected_tags,caller)
                    return nothing
                end
                pending_attached_tags=()
            else
                listed=Set{Int32}()
                for value in selected_tags
                    entry=_mesh_query_integer(value,caller,
                                              "element_tags entry")
                    typemin(Int32)<=entry<=typemax(Int32) &&
                        push!(listed,Int32(entry))
                end
                record_listed=intersect(listed,Set(attached.element_tags))
                if !isempty(record_listed)
                    pending_attached_tags=collect(record_listed)
                    selected_tags=Any[v for v in selected_tags
                                     if !(v in record_listed)]
                    # A nonempty selection consumed entirely by record
                    # elements must not fall through to the remove-all
                    # semantics of an empty list.
                    if isempty(selected_tags)
                        _record_remove_elements!(attached,pending_attached_tags,caller)
                        return nothing
                    end
                end
            end
        end
        cached=_cached_mesh_locked(caller)
        class=_cached_classification_locked(cached)
        class===nothing && throw(ArgumentError(
            "$caller: removing elements requires mesh classification " *
            "metadata; generate a mesh so the cache owns entity ownership"))
        _mesh_classified_entity(model,class,dimension,entity,caller)
        if cached isa MixedMesh
            _mixed_remove_elements(cached,class,dimension,entity,selected_tags,caller)
            pending_attached_tags===nothing ||
                _record_remove_elements!(attached,pending_attached_tags,caller)
            return nothing
        end
        triangle_offset,tetrahedron_offset,total=_mesh_element_offsets(cached)
        # The simplex cache owns no dimension-0 cells; a Point selection can
        # only no-op on an empty list or reject tags classified elsewhere.
        cells=dimension==0 ? Matrix{Int32}(undef,2,0) :
              dimension==1 ? cached.segs :
              dimension==2 ? cached.tris : cached.tets
        owners=dimension==0 ? Int32[] :
               dimension==1 ? class.seg_entities :
               dimension==2 ? class.tri_entities : class.tet_entities
        (selected_tags isa AbstractVector || selected_tags isa Tuple) ||
            throw(ArgumentError(
                "$caller: element_tags must be a vector or tuple of " *
                "dense element tags"))
        dropped=falses(size(cells,2))
        if isempty(selected_tags)
            for column in axes(cells,2)
                owners[column]==Int32(entity) && (dropped[column]=true)
            end
        else
            for value in selected_tags
                dense=_cache_element_index(class.public_tags,value,total,caller)
                (1<=dense<=total) || throw(ArgumentError(
                    "$caller: unknown element $dense; expected a dense tag " *
                    "in 1:$total"))
                block_dimension=dense<=triangle_offset ? 1 :
                                dense<=tetrahedron_offset ? 2 : 3
                position=dense<=triangle_offset ? dense :
                         dense<=tetrahedron_offset ? dense-triangle_offset :
                         dense-tetrahedron_offset
                block_owners=block_dimension==1 ? class.seg_entities :
                             block_dimension==2 ? class.tri_entities :
                             class.tet_entities
                (block_dimension==dimension &&
                 block_owners[position]==Int32(entity)) || throw(ArgumentError(
                    "$caller: element $dense is not classified on " *
                    "$(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
                dropped[position]=true
            end
        end
        any(dropped) &&
            _remove_element_columns(cached,class,dimension,dropped)
        # No attached mutation is published until every cache selection and
        # retained-overlay preparation above has completed successfully.
        pending_attached_tags===nothing ||
            _record_remove_elements!(attached,pending_attached_tags,caller)
        return nothing
    end
end

# Reverse one record element's connectivity for `reverse`/`affineTransform`
# with a negative determinant. First-order types follow Gmsh's per-type swaps;
# other types keep the first node and reverse the remainder, which flips the
# orientation of every linear face convention.
function _record_reverse_connectivity!(msh::Int32,nodes::Union{AbstractVector{Int32},AbstractVector{UInt64}})
    n=length(nodes)
    n<2 && return nothing
    if msh_spec(Int(msh)).order>1
        nodes[:]=nodes[_mixed_reverse_permutation(Int(msh))]
        return nothing
    end
    if msh==Int32(1)                      # 2-node line
        nodes[1],nodes[2]=nodes[2],nodes[1]
    elseif msh==Int32(2)                  # triangle
        nodes[2],nodes[3]=nodes[3],nodes[2]
    elseif msh==Int32(3)                  # quadrangle
        nodes[2],nodes[4]=nodes[4],nodes[2]
    elseif msh==Int32(4)                  # tetrahedron
        nodes[1],nodes[2]=nodes[2],nodes[1]
    elseif msh==Int32(5)                  # hexahedron
        nodes[1],nodes[3]=nodes[3],nodes[1]
        nodes[5],nodes[7]=nodes[7],nodes[5]
    elseif msh==Int32(6)                  # prism
        nodes[1],nodes[2]=nodes[2],nodes[1]
        nodes[4],nodes[5]=nodes[5],nodes[4]
    elseif msh==Int32(7)                  # pyramid
        nodes[1],nodes[3]=nodes[3],nodes[1]
    else
        nodes[2:end]=reverse(nodes[2:end])
    end
    return nothing
end

# Gmsh 4.15.2 `reverse` node-order conventions for first-order simplices:
# segments swap both vertices, triangles swap positions 2 and 3, tetrahedra
# swap positions 1 and 2.
function _reverse_simplex_columns!(cells::AbstractMatrix{Int32},positions)
    for position in positions
        if size(cells,1)==2
            cells[1,position],cells[2,position]=
                cells[2,position],cells[1,position]
        elseif size(cells,1)==3
            cells[2,position],cells[3,position]=
                cells[3,position],cells[2,position]
        else
            cells[1,position],cells[2,position]=
                cells[2,position],cells[1,position]
        end
    end
    return nothing
end

function _reverse_mesh_native_lookup_live(dim_tags=())
    caller="API.mesh.reverse"
    return lock(STATE_LOCK) do
        model=_model_locked()
        pairs=_mesh_parse_dim_tags(dim_tags,caller)
        cached=LAST_MESH[]
        class=cached===nothing ? nothing :
            _cached_classification_locked(cached)
        isempty(pairs) || (cached===nothing || class===nothing) &&
            any(pair->!haskey(model.discrete,pair) &&
                      !haskey(model.meshing.attached,pair),pairs) &&
            throw(ArgumentError(
                "$caller: entity-selective reversal requires mesh " *
                "classification metadata; pass an empty collection to " *
                "reverse the complete cache"))
        cached===nothing && isempty(model.discrete) &&
            isempty(model.meshing.attached) && throw(ArgumentError(
                "$caller: no mesh; call API.mesh.generate first"))
        selected=(isempty(pairs) || class===nothing) ? nothing :
                 _mesh_selected_entities(model,class,pairs,caller)
        record_keys=isempty(pairs) ? nothing :
                    Set{Tuple{Int,Int}}(pairs)
        for (edim,etag,record) in _discrete_mesh_records(model;include_authoritative=true)
            (record_keys===nothing || (edim,etag) in record_keys) ||
                continue
            for i in eachindex(record.element_nodes)
                _record_reverse_connectivity!(
                    record.element_types[i],record.element_nodes[i])
            end
        end
        cached===nothing && return nothing
        if cached isa MixedMesh
            replacement,new_class=_mixed_reverse_cache(cached,class;selected=selected)
            _replace_mesh_cache_locked!(replacement,new_class;preserve_visibility=true)
            _record_face_reversals!(model,cached,class;selected)
            return nothing
        end
        replacement=_copy_mesh(cached)
        for (dimension,cells,owners) in (
                (1,replacement.segs,class===nothing ? Int32[] :
                    class.seg_entities),
                (2,replacement.tris,class===nothing ? Int32[] :
                    class.tri_entities),
                (3,replacement.tets,class===nothing ? Int32[] :
                    class.tet_entities))
            positions=Int[]
            for column in axes(cells,2)
                (selected===nothing ||
                 (dimension,owners[column]) in selected) &&
                    push!(positions,column)
            end
            _reverse_simplex_columns!(cells,positions)
        end
        # Connectivity is unchanged as a set, so the classification stays
        # index-aligned and is rebound to the reversed cache object.
        overlay=_high_order_overlay(cached)
        new_class=class===nothing ? nothing : _api_rebind_class(class,replacement)
        _replace_mesh_cache_with_overlay_locked!(replacement,new_class,caller;
            overlay,certify=false,preserve_visibility=class!==nothing && class.public_tags!==nothing)
        _record_face_reversals!(model,cached,class;selected)
        return nothing
    end
end

function _reverse_elements_native_lookup_live(element_tags)
    caller="API.mesh.reverse_elements"
    return lock(STATE_LOCK) do
        model=_model_locked()
        cached=LAST_MESH[]
        (element_tags isa AbstractVector || element_tags isa Tuple) ||
            throw(ArgumentError(
                "$caller: element_tags must be a vector or tuple of " *
                "element tags"))
        pending=UInt64[_mesh_query_uid(value,caller,"element_tags entry")
                    for value in element_tags]
        # Caller-assigned record element tags resolve first. A tag published
        # by the cache is owned there even when a covered record mirrors it.
        if !isempty(pending)
            public=_mesh_public_tags(LAST_MESH[])
            remaining=UInt64[]
            for dense in pending
                found=false
                dense32=dense
                if public===nothing || !haskey(public.element_indices,dense32)
                    for (_,_,record) in _discrete_mesh_records(model;include_authoritative=true)
                        position=findfirst(==(dense32),record.element_tags)
                        position===nothing && continue
                        _record_reverse_connectivity!(
                            record.element_types[position],
                            record.element_nodes[position])
                        found=true
                        break
                    end
                end
                found || push!(remaining,dense)
            end
            pending=remaining
        end
        isempty(pending) && return nothing
        cached===nothing && throw(ArgumentError(
            "$caller: no mesh; call API.mesh.generate first"))
        if cached isa MixedMesh
            _,_,mixed_total=_mesh_element_offsets(cached)
            mixed_class=_cached_classification_locked(cached)
            mixed_pending=[_cache_element_index(mixed_class.public_tags,tag,mixed_total,caller) for tag in pending]
            tags=Set(mixed_pending)
            replacement,new_class=_mixed_reverse_cache(cached,mixed_class;tags)
            _replace_mesh_cache_locked!(replacement,new_class;preserve_visibility=true)
            _record_face_reversals!(model,cached,mixed_class;tags)
            return nothing
        end
        triangle_offset,tetrahedron_offset,total=_mesh_element_offsets(cached)
        class=_cached_classification_locked(cached)
        pending=[_cache_element_index(class===nothing ? nothing : class.public_tags,tag,total,caller)
                 for tag in pending]
        per_block=(Int[],Int[],Int[])
        for dense in pending
            (1<=dense<=total) || throw(ArgumentError(
                "$caller: unknown element $dense; expected a dense tag in " *
                "1:$total"))
            push!(per_block[dense<=triangle_offset ? 1 :
                            dense<=tetrahedron_offset ? 2 : 3],
                  dense<=triangle_offset ? dense :
                  dense<=tetrahedron_offset ? dense-triangle_offset :
                  dense-tetrahedron_offset)
        end
        replacement=_copy_mesh(cached)
        _reverse_simplex_columns!(replacement.segs,per_block[1])
        _reverse_simplex_columns!(replacement.tris,per_block[2])
        _reverse_simplex_columns!(replacement.tets,per_block[3])
        overlay=_high_order_overlay(cached)
        final_class=_cached_classification_locked(cached)
        new_class=final_class===nothing ? nothing : _api_rebind_class(final_class,replacement)
        _replace_mesh_cache_with_overlay_locked!(replacement,new_class,caller;
            overlay,certify=false,preserve_visibility=final_class!==nothing && final_class.public_tags!==nothing)
        _record_face_reversals!(model,cached,final_class;tags=Set(pending))
        return nothing
    end
end

include("APIDuplicateNodes.jl")

# Cache nodes are indexed first because dense cells cannot reference a
# record-only node. Every record maps directly to a surviving tag.
function _record_dedup_nodes!(records,pairs,keepers)
    selected=pairs===nothing ? nothing :
             Set{Tuple{Int,Int}}(pairs)
    remap=Dict{UInt64,UInt64}()
    for (edim,etag,record) in _duplicate_records(records,pairs)
        (selected===nothing || (edim,etag) in selected) || continue
        for i in eachindex(record.node_tags)
            tag=record.node_tags[i]
            target=_node_representative!(keepers,_node_xyz(record.node_coords,i),tag)
            target==tag || (remap[tag]=target)
        end
    end
    isempty(remap) && return false
    deleted=keys(remap)
    for (edim,etag,record) in records
        for connectivity in record.element_nodes
            for i in eachindex(connectivity)
                connectivity[i]=get(remap,connectivity[i],connectivity[i])
            end
        end
        keep=trues(length(record.node_tags))
        for i in eachindex(record.node_tags)
            record.node_tags[i] in deleted && (keep[i]=false)
        end
        all(keep) && continue
        record.node_tags=record.node_tags[keep]
        record.node_coords=record.node_coords[:,keep]
        size(record.node_params,2)==length(keep) &&
            (record.node_params=record.node_params[:,keep])
        filter!(pair->!(first(pair) in deleted),record.aux_params)
        filter!(pair->!(first(pair) in deleted),record.node_native_params)
    end
    return true
end

# Rebuild the cache with compacted node positions and remapped connectivity.
function _remove_duplicate_nodes(dim_tags=())
    caller="API.mesh.remove_duplicate_nodes"
    return lock(STATE_LOCK) do
        model=_model_locked()
        pairs=_mesh_parse_dim_tags(dim_tags,caller)
        cached=LAST_MESH[]
        records=_discrete_mesh_records(model;include_authoritative=true)
        tol=_duplicate_node_tolerance(model,cached,records)
        cached isa MixedMesh && return _mixed_remove_duplicate_nodes!(model,cached,pairs,records,caller,tol)
        if cached===nothing
            isempty(records) && throw(ArgumentError(
                "$caller: no mesh; call API.mesh.generate first"))
            record_pairs=isempty(pairs) ? nothing :
                          collect(Tuple{Int,Int},pairs)
            count=isempty(pairs) ? sum(length(r.node_tags) for (_,_,r) in records) : 0
            return _finish_duplicate_nodes!(_record_dedup_nodes!(records,record_pairs,
                _NodeCoincidences(UInt64,tol,count)),records)
        end
        class=_cached_classification_locked(cached)
        (isempty(pairs) || class!==nothing ||
         all(pair->haskey(model.discrete,pair) ||
                  haskey(model.meshing.attached,pair),pairs)) ||
            throw(ArgumentError(
                "$caller: entity-selective duplicate removal requires mesh " *
                "classification metadata; pass an empty collection to scan " *
                "the complete cache"))
        selected=(isempty(pairs) || class===nothing) ? nothing :
                 _mesh_selected_entities(model,class,pairs,caller)
        # An unclassified cache cannot filter by entity: with a nonempty
        # record-only selection no cache node is admissible.
        scan_cache=class!==nothing || isempty(pairs)
        record_pairs=isempty(pairs) ? nothing :
                      collect(Tuple{Int,Int},pairs)
        count=nnodes(cached)
        replacement=collect(Int32,1:count)
        groups=_NodeCoincidences(Int32,tol)
        candidates=_duplicate_node_rows(class,pairs,count)
        for node in candidates
            (scan_cache && (selected===nothing ||
             class.node_entities[node] in selected)) || continue
            replacement[node]=_node_representative!(groups,_node_xyz(cached.coords,node),Int32(node))
        end
        keep=Bool[replacement[node]==node for node in 1:count]
        _native_dedup_node_identity_check(_high_order_overlay(cached),replacement,
            class,selected,scan_cache,caller,tol,pairs)
        if !all(keep)
            old_to_new=Vector{Int32}(undef,count)
            index=0
            for node in 1:count
                keep[node] && (index+=1;old_to_new[node]=index)
            end
            # Surviving cache nodes keep their new dense tags; coincident
            # record nodes merge onto them (dense positions cannot hold
            # caller-assigned tags, so the cache member must win).
            cache_keepers=_NodeCoincidences(UInt64,tol)
            for node in candidates
                keep[node] && (selected===nothing || class.node_entities[node] in selected) || continue
                public=class===nothing ? nothing : class.public_tags
                _node_representative!(cache_keepers,_node_xyz(cached.coords,node),
                    public===nothing ? UInt64(old_to_new[node]) : _cache_node_tag(public,node))
            end
            coordinates=cached.coords[:,keep]
            blocks=Vector{Matrix{Int32}}(undef,3)
            for (block,cells) in enumerate((
                    cached.segs,cached.tris,cached.tets))
                result=Matrix{Int32}(undef,size(cells,1),size(cells,2))
                for column in axes(cells,2),row in axes(cells,1)
                    result[row,column]=
                        old_to_new[Int(replacement[cells[row,column]])]
                end
                blocks[block]=result
            end
            node_entities=class===nothing ? nothing :
                Tuple{Int,Int32}[class.node_entities[node]
                                 for node in 1:count if keep[node]]
            new_mesh=Mesh(coordinates;segs=blocks[1],tris=blocks[2],
                          tets=blocks[3],seg_tag=cached.seg_tag,
                          tri_tag=cached.tri_tag,tet_tag=cached.tet_tag)
            overlay=_high_order_overlay(cached)
            primary_map=Int32[old_to_new[replacement[node]] for node in 1:count]
            # Coalescing primary edges can conflict with edited midpoint maps.
            # Prove the actual geometry first, then its remapped carriers,
            # before changing any live record or cache.
            geometry=overlay===nothing ? nothing :
                _prepare_preserved_high_order_geometry(new_mesh,cached,
                    overlay,caller;primary_map)
            new_class=class===nothing ? nothing : _api_rebind_class(class,new_mesh;
                node_entities,primary_map)
            prepared=nothing
            if geometry!==nothing
                dimension=ntets(new_mesh)>0 ? 3 : 2
                entities=new_class===nothing ? Tuple{Int,Int32}[(dimension,Int32(0))] :
                    new_class.entities
                prepared=(geometry,_p2_mid_owners(geometry,new_mesh,new_class,
                    dimension,Int.(last.(entities))))
            end
            public_remap=_native_public_node_remap(class,new_class,geometry;primary_map,source_mesh=cached)
            if geometry!==nothing
                for node in nnodes(new_mesh)+1:nnodes(geometry)
                    selected===nothing || prepared[2][node-nnodes(new_mesh)] in selected || continue
                    _node_representative!(cache_keepers,_node_xyz(geometry.coords,node),
                        _cache_node_tag(new_class===nothing ? nothing : new_class.public_tags,node))
                end
            end
            for (_,_,record) in records
                for connectivity in record.element_nodes
                    for i in eachindex(connectivity)
                        tag=connectivity[i]
                        connectivity[i]=get(public_remap,tag,tag)
                    end
                end
            end
            _record_dedup_nodes!(records,record_pairs,cache_keepers)
            _replace_mesh_cache_with_overlay_locked!(new_mesh,new_class,caller;
                prepared_overlay=prepared,preserve_visibility=class!==nothing && class.public_tags!==nothing)
            return _finish_duplicate_nodes!(true)
        end
        # No cache duplicates: still merge records against unchanged cache
        # coordinates when the selection admits both.
        isempty(records) && return nothing
        cache_keepers=_NodeCoincidences(UInt64,tol)
        for node in candidates
            (scan_cache && (selected===nothing ||
             class.node_entities[node] in selected)) || continue
            _node_representative!(cache_keepers,_node_xyz(cached.coords,node),
                _cache_node_tag(class===nothing ? nothing : class.public_tags,node))
        end
        overlay=_high_order_overlay(cached)
        if overlay!==nothing
            for node in count+1:nnodes(overlay)
                owner=LAST_MESH_HIGH_ORDER_MIDS[][node-count]
                (scan_cache && (selected===nothing || owner in selected)) || continue
                _node_representative!(cache_keepers,_node_xyz(overlay.coords,node),
                    _cache_node_tag(class===nothing ? nothing : class.public_tags,node))
            end
        end
        return _finish_duplicate_nodes!(_record_dedup_nodes!(records,record_pairs,cache_keepers))
    end
end

# Drop cells whose sorted connectivity repeats an earlier cell owned by the
# same entity — Gmsh 4.15.2's `removeDuplicateElements` contract.
# Dedup one record's elements by sorted connectivity — the record analogue of
# the per-entity cache pass. `seed` optionally carries connectivity tuples of
# cache cells already owned by the same entity (attached-record case).
function _record_dedup_elements!(record,seed=nothing)
    seen=Set{Vector{UInt64}}()
    seed===nothing || union!(seen,seed)
    keep=trues(length(record.element_tags))
    changed=false
    for i in eachindex(record.element_tags)
        key=sort!(copy(record.element_nodes[i]))
        if key in seen
            keep[i]=false
            changed=true
        else
            push!(seen,key)
        end
    end
    changed || return false
    record.element_types=record.element_types[keep]
    record.element_tags=record.element_tags[keep]
    record.element_nodes=record.element_nodes[keep]
    return true
end

function _remove_duplicate_elements(dim_tags=())
    return _joined_mesh_change("API.mesh.remove_duplicate_elements";need_cache=true) do
        _deduplicate_entity_elements(dim_tags)
        # GModel::removeDuplicateMeshElements renumbers after the scan,
        # including when every element already had unique connectivity.
        iszero(OPTIONS["Mesh.Renumber"]) || _renumber_elements()
        return nothing
    end
end

function _deduplicate_entity_elements(dim_tags)
    caller="API.mesh.remove_duplicate_elements"
    return lock(STATE_LOCK) do
        model=_model_locked()
        pairs=_mesh_parse_dim_tags(dim_tags,caller)
        cached=LAST_MESH[]
        records=_discrete_mesh_records(model;include_authoritative=true)
        cached isa MixedMesh && return _mixed_remove_duplicate_elements!(model,cached,pairs,records,caller)
        if cached===nothing
            isempty(records) && throw(ArgumentError(
                "$caller: no mesh; call API.mesh.generate first"))
            selected=isempty(pairs) ? nothing :
                      Set{Tuple{Int,Int}}(pairs)
            for (edim,etag,record) in records
                (selected===nothing || (edim,etag) in selected) || continue
                _record_dedup_elements!(record) && _native_lookup_invalidate_locked!()
            end
            return nothing
        end
        class=_cached_classification_locked(cached)
        class===nothing && throw(ArgumentError(
            "$caller: duplicate-element removal requires mesh " *
            "classification metadata; generate a mesh so the cache owns " *
            "entity ownership"))
        selected=isempty(pairs) ? nothing :
                 _mesh_selected_entities(model,class,pairs,caller)
        record_selected=isempty(pairs) ? nothing :
                        Set{Tuple{Int,Int}}(pairs)
        changed=false
        new_blocks=Vector{Matrix{Int32}}(undef,3)
        new_owners=Vector{Vector{Int32}}(undef,3)
        new_tags=Vector{Vector{Int32}}(undef,3)
        selections=Vector{Vector{Int}}(undef,3)
        cell_tags=(cached.seg_tag,cached.tri_tag,cached.tet_tag)
        for (block,(dimension,cells,owners)) in enumerate((
                (1,cached.segs,class.seg_entities),
                (2,cached.tris,class.tri_entities),
                (3,cached.tets,class.tet_entities)))
            keep=trues(size(cells,2))
            seen=Dict{Tuple{Int32,NTuple{4,Int32}},Int}()
            for column in axes(cells,2)
                (selected===nothing ||
                 (dimension,owners[column]) in selected) || continue
                connectivity=sort!(vec(cells[:,column]))
                key=(owners[column],ntuple(
                    slot->slot<=length(connectivity) ?
                        connectivity[slot] : Int32(0),4))
                haskey(seen,key) && (keep[column]=false;changed=true)
                seen[key]=column
            end
            new_blocks[block]=cells[:,keep]
            selections[block]=findall(keep)
            new_owners[block]=owners[keep]
            new_tags[block]=cell_tags[block][keep]
        end
        if changed
            replacement=Mesh(cached.coords;segs=new_blocks[1],
                             tris=new_blocks[2],tets=new_blocks[3],
                             seg_tag=new_tags[1],tri_tag=new_tags[2],
                             tet_tag=new_tags[3])
            overlay=_high_order_overlay(cached)
            new_class=_api_rebind_class(class,replacement;
                seg_entities=new_owners[1],tri_entities=new_owners[2],
                tet_entities=new_owners[3],selections)
            _replace_mesh_cache_with_overlay_locked!(replacement,new_class,caller;
                overlay,certify=false,preserve_visibility=class.public_tags!==nothing)
        end
        # Record elements dedup per entity; an attached record on a native
        # entity is additionally seeded with that entity's surviving cache
        # connectivity so mixed duplicates collapse.
        class2=LAST_MESH[]===nothing ? nothing :
               _cached_classification_locked(LAST_MESH[])
        for (edim,etag,record) in records
            (record_selected===nothing ||
             (edim,etag) in record_selected) || continue
            seed=nothing
            if !haskey(model.discrete,(edim,etag)) && class2!==nothing
                seed=Vector{UInt64}[]
                for (dimension,cells,owners) in (
                        (1,LAST_MESH[].segs,class2.seg_entities),
                        (2,LAST_MESH[].tris,class2.tri_entities),
                        (3,LAST_MESH[].tets,class2.tet_entities))
                    dimension==edim || continue
                    for column in axes(cells,2)
                        owners[column]==Int32(etag) && push!(
                            seed,sort!(_cache_node_tags(class2.public_tags,@view cells[:,column])))
                    end
                end
            end
            changed |= _record_dedup_elements!(record,seed)
        end
        changed && _native_lookup_invalidate_locked!()
        return nothing
    end
end

function _get_duplicate_nodes(dim_tags=())
    caller="API.mesh.get_duplicate_nodes"
    return lock(STATE_LOCK) do
        model=_model_locked()
        pairs=_mesh_parse_dim_tags(dim_tags,caller)
        cached=LAST_MESH[]
        class=cached===nothing ? nothing :
            _cached_classification_locked(cached)
        selected=nothing
        selected_records=nothing
        if !isempty(pairs)
            (cached===nothing || class===nothing) &&
                any(pair->!haskey(model.discrete,pair) &&
                          !haskey(model.meshing.attached,pair),pairs) &&
                throw(ArgumentError(
                    "$caller: entity-selective duplicate detection requires " *
                    "mesh classification metadata for generated entities"))
            selected=cached===nothing || class===nothing ? Set{Tuple{Int,Int32}}() :
                _mesh_selected_entities(model,class,pairs,caller)
            selected_records=Set{Tuple{Int,Int}}(
                pair for pair in pairs)
        end
        records=_discrete_mesh_records(model)
        count=isempty(pairs) ? (cached===nothing ? 0 : nnodes(cached)) +
            sum((length(r.node_tags) for (_,_,r) in records);init=0) : 0
        groups=_NodeCoincidences(UInt64,_duplicate_node_tolerance(model,cached,records),count)
        duplicates=Set{UInt64}()
        function visit(point,tag)
            first=_node_representative!(groups,point,tag)
            first==tag || push!(duplicates,first,tag)
        end
        if cached!==nothing
            overlay=_high_order_overlay(cached)
            query_mesh=overlay===nothing ? cached : overlay
            public=_mesh_public_tags(cached)
            candidates=_duplicate_node_rows(class,pairs,size(query_mesh.coords,2);
                classified_order=cached isa MixedMesh && public!==nothing)
            for node in candidates
                owner=node<=nnodes(cached) ? (class===nothing ? nothing : class.node_entities[node]) :
                    LAST_MESH_HIGH_ORDER_MIDS[][node-nnodes(cached)]
                (selected===nothing ||
                 owner in selected) || continue
                visit(_node_xyz(query_mesh.coords,node),_cache_node_tag(public,node))
            end
        end
        for (edim,etag,record) in _duplicate_records(records,pairs)
            (selected_records===nothing || (edim,etag) in selected_records) ||
                continue
            for i in eachindex(record.node_tags)
                visit(_node_xyz(record.node_coords,i),record.node_tags[i])
            end
        end
        return sort!(collect(duplicates))
    end
end

# Set one node's Cartesian coordinates and optional retained native parameters.
# An empty parameter request preserves the original native parametrization.
function _set_node(node_tag,coord,parametric_coord=Float64[])
    caller="API.mesh.set_node"
    return lock(STATE_LOCK) do
        model=_model_locked()
        tag=_mesh_query_uid(node_tag,caller,"node_tag")
        _native_lookup_require_node_locked(tag,caller) || return nothing
        (coord isa AbstractVector || coord isa Tuple) ||
            throw(ArgumentError(
                "$caller: coord must be a vector or tuple of 3 coordinates"))
        length(coord)==3 || throw(ArgumentError(
            "$caller: coord must hold exactly 3 coordinates"))
        values=Float64[Float64(c) for c in coord]
        all(isfinite,values) || throw(ArgumentError(
            "$caller: node coordinates must be finite"))
        (parametric_coord isa AbstractVector ||
         parametric_coord isa Tuple) || throw(ArgumentError(
            "$caller: parametric_coord must be a vector or tuple"))
        # Caller-assigned record nodes resolve before the dense cache so a
        # sparse tag updates its stored coordinate row in place. A tag the
        # cache publishes stays cache-owned even when a covered record
        # mirrors it, so record lookup only considers caller-owned tags.
        tag32=tag
        public=_mesh_public_tags(LAST_MESH[])
        record_owned=public===nothing || !haskey(public.node_indices,tag32)
        if record_owned
            for (_,_,record) in _discrete_mesh_records(model;include_authoritative=true)
                position=findfirst(==(tag32),record.node_tags)
                position===nothing && continue
                params=_mesh_update_node_parameters(Model._model_mesh_node_parameters(record,position),
                    parametric_coord,caller)
                record.node_coords[:,position]=values
                record.node_native_params[tag32]=params===nothing ? Float64[] : params
                params===nothing || size(record.node_params,1)!=length(params) ||
                    (record.node_params[:,position]=params)
                return nothing
            end
        end
        cached=_cached_mesh_locked(caller)
        overlay=_high_order_overlay(cached)
        tag=_cache_node_index(_mesh_public_tags(cached),tag,
            overlay===nothing ? nnodes(cached) : nnodes(overlay),caller)
        if overlay!==nothing && tag>nnodes(cached)
            (tag<=nnodes(overlay)) || throw(ArgumentError(
                "$caller: unknown node $tag; expected a dense tag in " *
                "1:$(nnodes(overlay))"))
            class=_cached_classification_locked(cached)
            if !isempty(parametric_coord)
                class===nothing && throw(ArgumentError("$caller: midpoint has no stored parametrization"))
                key=_relocation_mid_key(class,tag)
                previous=get(class.mid_parametric,key,nothing)
                params=_mesh_update_node_parameters(previous,parametric_coord,caller)
                class.mid_parametric[key]=params
            end
            overlay.coords[:,tag]=values
            return nothing
        end
        count=nnodes(cached)
        (1<=tag<=count) || throw(ArgumentError(
            "$caller: unknown node $tag; expected a dense tag in 1:$count"))
        if cached isa MixedMesh && cached.entity_data!==nothing && _mesh_public_tags(cached)!==nothing
            class=_cached_classification_locked(cached)
            runtime=copy(class.node_parametric)
            runtime[tag]=_mesh_update_node_parameters(runtime[tag],parametric_coord,caller)
            parameters=Union{Nothing,NodeParameter}[
                value!==nothing && length(value)==owner[1] ? value : nothing
                for (owner,value) in zip(class.node_entities,runtime)]
            coordinates=copy(cached.coords)
            coordinates[:,tag]=values
            replacement=_mixed_rebuild_metadata(cached,cached.blocks;
                coords=coordinates,node_parametric=parameters)
            _replace_mesh_cache_locked!(replacement,_mixed_rebind_class(class,replacement;
                node_parametric=runtime);
                                        preserve_visibility=true)
            return nothing
        end
        class=_cached_classification_locked(cached)
        stored_parameters=class===nothing ? nothing : copy(class.node_parametric)
        if !isempty(parametric_coord)
            class===nothing && throw(ArgumentError(
                "$caller: stored node parameters require mesh classification"))
            previous=stored_parameters===nothing ? nothing : stored_parameters[tag]
            parameters=_mesh_update_node_parameters(previous,parametric_coord,caller)
            stored_parameters===nothing || (stored_parameters[tag]=parameters)
        end
        coordinates=copy(cached.coords)
        coordinates[:,tag]=values
        if cached isa MixedMesh
            replacement=_mixed_with_coordinates(cached,coordinates)
            class=_cached_classification_locked(cached)
            _replace_mesh_cache_locked!(replacement,class===nothing ? nothing :
                _mixed_rebind_class(class,replacement;node_parametric=stored_parameters))
            return nothing
        end
        replacement=Mesh(coordinates;segs=cached.segs,tris=cached.tris,
                         tets=cached.tets,seg_tag=cached.seg_tag,
                         tri_tag=cached.tri_tag,tet_tag=cached.tet_tag)
        overlay=_high_order_overlay(cached)
        new_class=class===nothing ? nothing :
            _api_rebind_class(class,replacement;node_parametric=stored_parameters)
        prepared=nothing
        if overlay!==nothing
            edited=deepcopy(overlay)
            edited.coords[:,tag]=values
            prepared=(edited,copy(LAST_MESH_HIGH_ORDER_MIDS[]))
        end
        _replace_mesh_cache_with_overlay_locked!(replacement,new_class,caller;
            prepared_overlay=prepared,preserve_visibility=class!==nothing && class.public_tags!==nothing)
        return nothing
    end
end

# Parses an explicit `old_tags`/`new_tags` renumbering pair list into a dense
# permutation of `1:count`, or `nothing` when both lists are empty (Gmsh's
# "renumber continuously" form, already a no-op on the dense cache).
function _mesh_renumber_permutation(old_tags,new_tags,count,caller,label)
    (old_tags isa AbstractVector || old_tags isa Tuple) ||
        throw(ArgumentError(
            "$caller: old_tags must be a vector or tuple of $label tags"))
    (new_tags isa AbstractVector || new_tags isa Tuple) ||
        throw(ArgumentError(
            "$caller: new_tags must be a vector or tuple of $label tags"))
    length(old_tags)==length(new_tags) || throw(ArgumentError(
        "$caller: old_tags and new_tags must have the same length"))
    isempty(old_tags) && return nothing
    mapping=collect(Int32,1:count)
    seen_new=Set{Int}()
    for (old_value,new_value) in zip(old_tags,new_tags)
        old=_mesh_query_integer(old_value,caller,"old_tags entry")
        new=_mesh_query_integer(new_value,caller,"new_tags entry")
        (1<=old<=count) || throw(ArgumentError(
            "$caller: unknown $label tag $old; expected a dense tag in " *
            "1:$count"))
        new in seen_new && throw(ArgumentError(
            "$caller: new_tags contains tag $new twice"))
        push!(seen_new,new)
        mapping[old]=Int32(new)
    end
    # The flat cache only represents the dense tag space 1:count, so the
    # resulting assignment must stay a permutation of it.
    sort!(collect(Int,mapping))==collect(1:count) || throw(ArgumentError(
        "$caller: renumbering must keep $label tags a permutation of " *
        "1:$count; sparse tags are not representable on the dense cache"))
    return mapping
end

# Validate the whole request before either sparse records or a dense cache is
# changed. A pair list denotes a simultaneous mapping, including swaps/cycles.
function _mesh_renumber_pairs(old_tags,new_tags,caller,label)
    return _tagged_renumber_lists(old_tags,new_tags,caller,label)
end

# Construct the sparse mapping without mutating it so dense validation can
# finish first. New tags must not collide with an unrenamed or reserved tag.
function _record_renumbering(records,old_list,new_list,label,caller,
                            reserved::Int=0)
    record_tags=Dict{UInt64,DiscreteEntity}()
    for record in records
        source=label=="node" ? record.node_tags : record.element_tags
        for tag in source
            haskey(record_tags,tag) && throw(ArgumentError(
                "$caller: $label tag $tag is assigned on more than one " *
                "entity"))
            record_tags[tag]=record
        end
    end
    renames=Dict{UInt64,UInt64}()
    for (old_value,new_value) in zip(old_list,new_list)
        old=_mesh_query_uid(old_value,caller,"old_tags entry")
        new=_mesh_query_uid(new_value,caller,"new_tags entry")
        haskey(record_tags,old) || continue
        new<=reserved && throw(ArgumentError(
            "$caller: new tag $new collides with an existing $label tag"))
        renames[old]=new
    end
    for (old,new) in renames
        haskey(record_tags,new) && !haskey(renames,new) &&
            throw(ArgumentError(
                "$caller: new tag $new collides with an existing $label tag"))
    end
    return renames
end

function _record_renumber!(records,renames,label)
    parameters=label=="node" ? [(Dict{UInt64,NodeParameter}(get(renames,tag,tag)=>value
        for (tag,value) in record.node_native_params),
        Dict(get(renames,tag,tag)=>copy(value) for (tag,value) in record.aux_params))
        for record in records] : nothing
    for (position,record) in enumerate(records)
        tags=label=="node" ? record.node_tags : record.element_tags
        for i in eachindex(tags)
            tags[i]=get(renames,tags[i],tags[i])
        end
        label=="node" || continue
        # Boundary elements may refer to nodes classified on another record.
        for connectivity in record.element_nodes, i in eachindex(connectivity)
            connectivity[i]=get(renames,connectivity[i],connectivity[i])
        end
        record.node_native_params,record.aux_params=parameters[position]
    end
    return nothing
end

function _renumber_nodes_native_lookup_live(old_tags=(),new_tags=())
    caller="API.mesh.renumber_nodes"
    return _joined_mesh_change(caller;need_cache=true) do
        model=_model_locked()
        cached=LAST_MESH[]
        class=cached===nothing ? nothing : _cached_classification_locked(cached)
        if class!==nothing
            plan=_tagged_renumber_plan(model,cached,class,old_tags,new_tags,:node,caller;
                allow_identity=true)
            if plan isa _TaggedRenumberIdentity
                NODE_TAG_MAX[]=plan.max_node_tag;ELEMENT_TAG_MAX[]=plan.max_element_tag
                return nothing
            end
            _commit_renumber_labels_locked!(plan)
            return nothing
        end
        old_list,new_list=_mesh_renumber_pairs(old_tags,new_tags,caller,"node")
        records=[record for (_,_,record) in _discrete_mesh_records(model)]
        cached=LAST_MESH[]
        if cached===nothing
            isempty(records) && throw(ArgumentError(
                "$caller: no mesh; call API.mesh.generate first"))
            return _native_record_renumber_labels_locked!(model,records,old_tags,new_tags,true,caller)
        end
        record_tag_set=Set{UInt64}()
        for record in records, tag in record.node_tags
            push!(record_tag_set,tag)
        end
        cache_old=Int[]
        cache_new=Int[]
        record_old=Int[]
        record_new=Int[]
        for (old,new) in zip(old_list,new_list)
            if old in record_tag_set
                push!(record_old,old)
                push!(record_new,new)
            else
                push!(cache_old,old)
                push!(cache_new,new)
            end
        end
        overlay=_high_order_overlay(cached)
        reserved=overlay===nothing ? nnodes(cached) : nnodes(overlay)
        renames=_record_renumbering(records,record_old,record_new,"node",caller,reserved)
        if isempty(cache_old)
            _record_renumber!(records,renames,"node")
            # Empty-pair form: dense cache tags are already 1:n, so only
            # record nodes compact — to count+1.. in entity order, with
            # record connectivity rewritten through the same mapping.
            isempty(old_list) || return nothing
            mapping32=Dict{UInt64,UInt64}()
            next=Int32(nnodes(cached)+1)
            for record in records, tag in record.node_tags
                mapping32[tag]=next
                next+=Int32(1)
            end
            for record in records
                for i in eachindex(record.node_tags)
                    record.node_tags[i]=mapping32[record.node_tags[i]]
                end
                for connectivity in record.element_nodes
                    for i in eachindex(connectivity)
                        connectivity[i]=get(
                            mapping32,connectivity[i],connectivity[i])
                    end
                end
            end
            return nothing
        end
        mapping=_mesh_renumber_permutation(
            cache_old,cache_new,nnodes(cached),caller,"node")
        mapping===nothing && return nothing
        order=Vector{Int}(undef,nnodes(cached))
        for node in 1:nnodes(cached)
            order[mapping[node]]=node
        end
        coordinates=cached.coords[:,order]
        inverse=Vector{Int32}(undef,nnodes(cached))
        for node in 1:nnodes(cached)
            inverse[node]=Int32(mapping[node])
        end
        if cached isa MixedMesh
            class=_cached_classification_locked(cached)
            selections=[collect(axes(cells,2)) for (_,cells,_) in _cache_native_blocks(cached)]
            new_mesh,new_class=_mixed_select_columns(cached,class,selections;node_order=order)
            for (old,new) in enumerate(mapping)
                renames[UInt64(old)]=UInt64(new)
            end
            _record_renumber!(records,renames,"node")
            _replace_mesh_cache_locked!(new_mesh,new_class)
            return nothing
        end
        blocks=Vector{Matrix{Int32}}(undef,3)
        for (block,cells) in enumerate((
                cached.segs,cached.tris,cached.tets))
            result=Matrix{Int32}(undef,size(cells,1),size(cells,2))
            for column in axes(cells,2),row in axes(cells,1)
                result[row,column]=inverse[cells[row,column]]
            end
            blocks[block]=result
        end
        class=_cached_classification_locked(cached)
        node_entities=class===nothing ? nothing :
            Tuple{Int,Int32}[class.node_entities[node] for node in order]
        new_mesh=Mesh(coordinates;segs=blocks[1],tris=blocks[2],
                      tets=blocks[3],seg_tag=cached.seg_tag,
                      tri_tag=cached.tri_tag,tet_tag=cached.tet_tag)
        overlay=_high_order_overlay(cached)
        new_class=class===nothing ? nothing : _api_rebind_class(class,new_mesh;
            node_entities,primary_map=inverse)
        prepared=overlay===nothing ? nothing :
            _prepare_preserved_high_order_overlay(new_mesh,new_class,cached,
                overlay,caller;primary_map=inverse)
        for (old,new) in enumerate(mapping)
            renames[UInt64(old)]=UInt64(new)
        end
        _record_renumber!(records,renames,"node")
        _replace_mesh_cache_with_overlay_locked!(new_mesh,new_class,caller;
            prepared_overlay=prepared)
        return nothing
    end
end

# Public labels rename cells simultaneously without moving their dense slots.
function _renumber_elements_native_lookup_live(old_tags=(),new_tags=())
    caller="API.mesh.renumber_elements"
    return lock(STATE_LOCK) do
        model=_model_locked()
        cached=LAST_MESH[]
        class=cached===nothing ? nothing : _cached_classification_locked(cached)
        if class!==nothing
            plan=_tagged_renumber_plan(model,cached,class,old_tags,new_tags,:element,caller;
                allow_identity=true)
            if plan isa _TaggedRenumberIdentity
                NODE_TAG_MAX[]=plan.max_node_tag;ELEMENT_TAG_MAX[]=plan.max_element_tag
                return nothing
            end
            _commit_renumber_labels_locked!(plan)
            return nothing
        end
        old_list,new_list=_mesh_renumber_pairs(old_tags,new_tags,caller,"element")
        records=[record for (_,_,record) in _discrete_mesh_records(model)]
        cached=LAST_MESH[]
        if cached===nothing
            isempty(records) && throw(ArgumentError(
                "$caller: no mesh; call API.mesh.generate first"))
            return _native_record_renumber_labels_locked!(model,records,old_tags,new_tags,false,caller)
        end
        triangle_offset,tetrahedron_offset,total=_mesh_element_offsets(cached)
        record_tag_set=Set{UInt64}()
        for record in records, etag in record.element_tags
            push!(record_tag_set,etag)
        end
        cache_old=Int[]
        cache_new=Int[]
        record_old=Int[]
        record_new=Int[]
        for (old,new) in zip(old_list,new_list)
            if old in record_tag_set
                push!(record_old,old)
                push!(record_new,new)
            else
                push!(cache_old,old)
                push!(cache_new,new)
            end
        end
        renames=_record_renumbering(records,record_old,record_new,"element",caller,total)
        if isempty(cache_old)
            _record_renumber!(records,renames,"element")
            # With records present the empty-pair form compacts record
            # element tags to continue the dense sequence in entity order.
            isempty(old_list) || return nothing
            next=Int32(total+1)
            for record in records
                for i in eachindex(record.element_tags)
                    record.element_tags[i]=next
                    next+=Int32(1)
                end
            end
            return nothing
        end
        mapping=_mesh_renumber_permutation(
            cache_old,cache_new,total,caller,"element")
        mapping===nothing && return nothing
        if cached isa MixedMesh
            replacement,new_class=_mixed_renumber_elements(cached,
                _cached_classification_locked(cached),mapping,caller)
            _record_renumber!(records,renames,"element")
            _replace_mesh_cache_locked!(replacement,new_class)
            return nothing
        end
        for position in 1:total
            target=Int(mapping[position])
            block_of=position<=triangle_offset ? 1 :
                     position<=tetrahedron_offset ? 2 : 3
            target_block=target<=triangle_offset ? 1 :
                         target<=tetrahedron_offset ? 2 : 3
            block_of==target_block || throw(ArgumentError(
                "$caller: element $position cannot take tag $target; " *
                "renumbering cannot move elements across element types"))
        end
        class=_cached_classification_locked(cached)
        blocks=Vector{Matrix{Int32}}(undef,3)
        owners_out=Vector{Vector{Int32}}(undef,3)
        tags_out=Vector{Vector{Int32}}(undef,3)
        cell_tags=(cached.seg_tag,cached.tri_tag,cached.tet_tag)
        owners_in=(class===nothing ? Int32[] : class.seg_entities,
                   class===nothing ? Int32[] : class.tri_entities,
                   class===nothing ? Int32[] : class.tet_entities)
        for (block,(cells,offset)) in enumerate(zip(
                (cached.segs,cached.tris,cached.tets),
                (0,triangle_offset,tetrahedron_offset)))
            width=size(cells,2)
            order=Vector{Int}(undef,width)
            for column in 1:width
                order[Int(mapping[offset+column])-offset]=column
            end
            blocks[block]=cells[:,order]
            owners_out[block]=isempty(owners_in[block]) ? Int32[] :
                              owners_in[block][order]
            tags_out[block]=cell_tags[block][order]
        end
        replacement=Mesh(cached.coords;segs=blocks[1],tris=blocks[2],
                         tets=blocks[3],seg_tag=tags_out[1],
                         tri_tag=tags_out[2],tet_tag=tags_out[3])
        overlay=_high_order_overlay(cached)
        new_class=class===nothing ? nothing : _api_rebind_class(class,replacement;
            seg_entities=owners_out[1],tri_entities=owners_out[2],
            tet_entities=owners_out[3])
        _record_renumber!(records,renames,"element")
        _replace_mesh_cache_with_overlay_locked!(replacement,new_class,caller;
            overlay,certify=false)
        return nothing
    end
end

function _remove_public_elements_locked!(model,cached,class,dimension,entity,element_tags,caller)
    _mesh_classified_entity(model,class,dimension,entity,caller)
    public=class.public_tags
    record=_model_mesh_record(model,dimension,entity)
    raw=record===nothing ? Set{UInt64}() : Set(UInt64.(record.element_tags))
    dense=Set{Int}();record_tags=UInt64[]
    catalog=_cache_catalog(cached,class)
    if isempty(element_tags)
        for (_,dim,offset,cells,owners) in catalog
            dim==dimension || continue
            for column in axes(cells,2)
                owners[column]==entity && push!(dense,offset+column)
            end
        end
    else
        for value in element_tags
            label=_cache_checked_public_tag(value,caller,"element")
            if label in raw
                push!(record_tags,label);continue
            end
            index=get(public.element_indices,label,0)
            index!=0 || throw(ArgumentError("$caller: unknown element $label"))
            found=false
            for (_,dim,offset,cells,owners) in catalog
                offset<index<=offset+size(cells,2) || continue
                dim==dimension && owners[index-offset]==entity || throw(ArgumentError(
                    "$caller: element $label is not classified on dimension $dimension entity $entity"))
                found=true;break
            end
            found || throw(ArgumentError("$caller: unknown element $label"))
            push!(dense,index)
        end
    end
    staged=Model._model_mesh_transaction_copy(model)
    if record!==nothing && (isempty(element_tags) || !isempty(record_tags))
        target=_raw_model_mesh_record(staged,dimension,entity)
        _record_remove_elements!(target,isempty(element_tags) ? UInt64[] : record_tags,caller)
    end
    if isempty(dense)
        overlay=_high_order_overlay(cached)
        prepared=overlay===nothing ? nothing : (overlay,LAST_MESH_HIGH_ORDER_MIDS[])
        _replace_mesh_cache_with_overlay_locked!(cached,class,caller;
            prepared_overlay=prepared,preserve_visibility=true,staged_model=staged)
        return nothing
    end
    selections=[findall(column->!(offset+column in dense),axes(cells,2))
                for (_,_,offset,cells,_) in catalog]
    if cached isa MixedMesh
        replacement,new_class=_mixed_select_columns(cached,class,selections)
    else
        replacement=Mesh(cached.coords;segs=cached.segs[:,selections[1]],
            tris=cached.tris[:,selections[2]],tets=cached.tets[:,selections[3]],
            seg_tag=cached.seg_tag[selections[1]],tri_tag=cached.tri_tag[selections[2]],
            tet_tag=cached.tet_tag[selections[3]])
        new_class=_api_rebind_class(class,replacement;
            seg_entities=class.seg_entities[selections[1]],tri_entities=class.tri_entities[selections[2]],
            tet_entities=class.tet_entities[selections[3]],selections)
    end
    _replace_mesh_cache_with_overlay_locked!(replacement,new_class,caller;
        overlay=_high_order_overlay(cached),certify=false,preserve_visibility=true,staged_model=staged)
    return nothing
end

function _native_public_keys(mesh,result,msh,function_space_type,public=_mesh_public_tags(mesh))
    public===nothing && return result
    types,entities,coordinates=result
    space=MeshFunctionSpaces._function_space(function_space_type,"API.mesh key query")
    if !space.hierarchical && space.key_dimension==0
        return types,_cache_node_tags(public,entities),coordinates
    end
    space.hierarchical || return result
    family=msh_spec(msh).family
    counts=space.key_dimension==1 ? MeshFunctionSpaces._hcurl_counts(family,space.key_order) :
        MeshFunctionSpaces._h1_counts(family,space.key_order)
    width=counts.vertex+counts.edge+counts.face+counts.bubble
    width==0 && return result
    labels=copy(entities)
    for start in 1:width:length(labels)
        for index in start:start+counts.vertex-1
            labels[index]=_cache_node_tag(public,entities[index])
        end
        for index in start+width-counts.bubble:start+width-1
            labels[index]=_cache_element_tag(public,entities[index])
        end
    end
    return types,labels,coordinates
end

# All preparation precedes these non-rejecting assignments. In particular, a
# native Mesh keeps the exact overlay object and geometric locator; table
# replacement only changes the inverse used by public scalar queries.
function _commit_renumber_labels_locked!(plan)
    _higher_prepare_api_plan_authority!(plan)
    plan.model.meshing.size_callback=_model_locked().meshing.size_callback
    _validate_retained_cache_references(plan.model,LAST_MESH[],plan.class,"API.mesh label mutation")
    mid_parameters=plan.preserved_overlay===nothing || plan.class===nothing ? nothing :
        _relocation_prepare_mid_parameters(plan.model,plan.mesh,plan.class,
            plan.preserved_overlay,plan.preserved_mid_owners)
    index=_current_slot_index_locked()
    remap(flags)=plan.element_tag_map===nothing ? copy(flags) :
        Dict{UInt64,Int32}(get(plan.element_tag_map,UInt64(tag),UInt64(tag))=>flag
            for (tag,flag) in flags)
    visibility=remap(ELEMENT_VISIBILITY[])
    windows=index==0 ? nothing : Dict(window=>remap(flags)
        for (window,flags) in MODEL_SLOTS[index].window_element_visibility)
    view_plan=_native_recombine_views_plan(plan;renumber=true,
        kind=get(plan,:native_view_kind,nothing))
    if index!=0
        MODEL_SLOTS[index].model=plan.model
        MODEL_SLOTS[index].window_element_visibility=windows
    end
    CURRENT[]=plan.model
    old=LAST_MESH[]
    LAST_MESH[]=plan.mesh
    LAST_MESH_CLASS[]=plan.class
    ELEMENT_VISIBILITY[]=visibility
    if old!==plan.mesh
        LAST_MESH_LOCATOR[]=nothing
        LAST_MIXED_MESH_LOCATOR[]=nothing
    end
    _set_high_order_overlay(plan.preserved_overlay,
        plan.mesh isa Mesh ? plan.mesh : nothing,plan.preserved_mid_owners;mid_parameters)
    NODE_TAG_MAX[]=plan.max_node_tag
    ELEMENT_TAG_MAX[]=plan.max_element_tag
    for (kind,message) in get(plan,:native_renumber_mapping_events,())
        _native_diagnostic_emit_locked(kind,message)
    end
    for (kind,message) in get(plan,:native_uid_data_events,())
        _native_diagnostic_emit_locked(kind,message)
    end
    _native_recombine_views_publish!(view_plan)
    return nothing
end

# Reorder one entity's cells of one element type — Gmsh 4.15.2's
function _reorder_combined_elements_locked!(model,cached,class,msh,entity,ordering,caller)
    staged=Model._model_mesh_transaction_copy(model)
    actual,actual_class=_dim01_actual_cache(cached,class;physical_names=model.physical_names)
    assembly=_Dim01Assembly(_Dim01Node[],_Dim01Cell[],Dict{UInt64,Int32}(),
        NODE_TAG_MAX[],ELEMENT_TAG_MAX[],typemax(Int32),typemax(Int32),String(caller))
    source_nodes=_dim01_ingest!(assembly,staged,actual,actual_class;preserve_source_order=true)
    _dim01_sort_cells!(assembly.cells)
    positions=findall(cell->cell.msh==msh && cell.owner==(Elements.msh_dimension(msh),Int32(entity)),
        assembly.cells)
    (ordering isa AbstractVector || ordering isa Tuple) || throw(ArgumentError(
        "$caller: ordering must be a vector or tuple of 0-based source positions"))
    permutation=Int[_mesh_query_integer(value,caller,"ordering entry") for value in ordering]
    sort(permutation)==collect(0:length(positions)-1) || throw(ArgumentError(
        "$caller: ordering must be a permutation of 0:$(length(positions)-1)"))
    assembly.cells[positions]=assembly.cells[positions[permutation.+1]]
    plan=_dim01_finish!(assembly,staged,model_entities(staged),Set{Tuple{Int,Int32}}(),
        falses(length(assembly.nodes)),false,false;source_mesh=actual,
        source_node_positions=source_nodes)
    if actual isa MixedMesh && (!isempty(actual.ancillary_sections) || !isempty(actual.data_sections) ||
            actual.partition_data!==nothing)
        ancillary=copy(actual.ancillary_sections)
        source_nodes=actual.entity_data.external_node_tags
        source_cells=reduce(vcat,actual.entity_data.external_element_tags;init=UInt64[])
        for section in actual.data_sections
            uid=Elements._msh_uid_from_dense(section;node_tags=source_nodes,
                element_tags=source_cells,initial=section.name=="NodeData" ? length(source_nodes) : length(source_cells))
            push!(ancillary,Elements._msh_uid_ancillary(uid))
        end
        result=plan.mesh
        partition=actual.partition_data
        if partition!==nothing
            destination=Dict(uid=>index for (index,uid) in enumerate(
                reduce(vcat,result.entity_data.external_element_tags;init=UInt64[])))
            ghosts=Elements.MixedGhostElement[Elements.MixedGhostElement(
                destination[source_cells[ghost.element]],ghost.partition,ghost.ghost_partitions)
                for ghost in partition.ghost_elements]
            partition=Elements.MixedPartitionData(partition.num_partitions;
                entities=partition.entities,ghost_entities=partition.ghost_entities,ghost_elements=ghosts)
        end
        result=MixedMesh(result.coords,result.blocks;physical_names=result.physical_names,
            entity_data=result.entity_data,elementary_entities=result.elementary_entities,
            periodic_links=result.periodic_links,ancillary_sections=ancillary,
            partition_data=partition)
        plan=merge(plan,(mesh=result,class=_mixed_rebind_class(plan.class,result),))
    end
    _commit_tagged_plan_locked!(plan;preserve_visibility=true)
    return nothing
end

# `reorderElements`, whose `ordering` holds 0-based source positions:
# `ordering[new_position]` is the column that moves there. Elements keep their
# stored tags and entity ownership.
function _reorder_elements(element_type,tag,ordering)
    caller="API.mesh.reorder_elements"
    return lock(STATE_LOCK) do
        model=_model_locked()
        msh=_mesh_query_integer(element_type,caller,"element_type")
        spec=msh_spec(msh)
        dimension=spec.dim
        entity=_mesh_query_integer(tag,caller,"tag")
        record=_model_mesh_record(model,dimension,entity)
        cached=LAST_MESH[]
        class=cached===nothing ? nothing : _cached_classification_locked(cached)
        if record!==nothing && class!==nothing && class.public_tags!==nothing &&
                _cache_covers_record(class.public_tags,dimension,entity) &&
                any(==(Int32(msh)),record.element_types)
            return _reorder_combined_elements_locked!(model,cached,class,msh,entity,ordering,caller)
        end
        if record!==nothing && haskey(model.discrete,(dimension,entity)) &&
                !_cache_classifies_entity(dimension,entity)
            # Discrete/attached record elements reorder in place: ordering
            # holds 0-based source positions of that type's elements.
            indices=Int[]
            for i in eachindex(record.element_tags)
                record.element_types[i]==Int32(msh) && push!(indices,i)
            end
            (ordering isa AbstractVector || ordering isa Tuple) ||
                throw(ArgumentError(
                    "$caller: ordering must be a vector or tuple of " *
                    "0-based source positions"))
            isempty(indices) && throw(ArgumentError(
                "$caller: no elements of type $msh on " *
                "$(_MESH_ENTITY_LABELS[dimension+1])[$entity] to reorder"))
            length(ordering)==length(indices) || throw(ArgumentError(
                "$caller: ordering must hold $(length(indices)) entries " *
                    "for the elements of type $msh on " *
                    "$(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
            permutation=Int[]
            for value in ordering
                source=_mesh_query_integer(value,caller,"ordering entry")
                (0<=source<length(indices)) || throw(ArgumentError(
                    "$caller: ordering entry $source is out of range; " *
                    "expected 0:$(length(indices)-1)"))
                source in permutation && throw(ArgumentError(
                    "$caller: ordering repeats position $source"))
                push!(permutation,source)
            end
            chosen=indices[permutation .+ 1]
            tags_snapshot=record.element_tags[chosen]
            types_snapshot=record.element_types[chosen]
            nodes_snapshot=record.element_nodes[chosen]
            for (slot,position) in enumerate(indices)
                record.element_tags[position]=tags_snapshot[slot]
                record.element_types[position]=types_snapshot[slot]
                record.element_nodes[position]=nodes_snapshot[slot]
            end
            return nothing
        end
        cached=_cached_mesh_locked(caller)
        class=_cached_classification_locked(cached)
        class===nothing && throw(ArgumentError(
            "$caller: reordering requires mesh classification metadata"))
        _mesh_classified_entity(model,class,dimension,entity,caller)
        cached isa MixedMesh && return _mixed_reorder(cached,class,msh,entity,ordering,caller)
        cells=dimension==1 ? cached.segs :
              dimension==2 ? cached.tris :
              dimension==3 ? cached.tets :
              Matrix{Int32}(undef,spec.nnodes,0)
        owners=dimension==1 ? class.seg_entities :
               dimension==2 ? class.tri_entities :
               dimension==3 ? class.tet_entities : Int32[]
        positions=findall(==(Int32(entity)),owners)
        (ordering isa AbstractVector || ordering isa Tuple) ||
            throw(ArgumentError(
                "$caller: ordering must be a vector or tuple of 0-based " *
                "source positions"))
        isempty(positions) && throw(ArgumentError(
            "$caller: no elements of type $msh classified on " *
            "$(_MESH_ENTITY_LABELS[dimension+1])[$entity] to reorder"))
        length(ordering)==length(positions) || throw(ArgumentError(
            "$caller: ordering must hold $(length(positions)) entries for the " *
            "elements of type $msh on " *
            "$(_MESH_ENTITY_LABELS[dimension+1])[$entity]"))
        permutation=Int[]
        for value in ordering
            source=_mesh_query_integer(value,caller,"ordering entry")
            (0<=source<length(positions)) || throw(ArgumentError(
                "$caller: ordering entry $source is out of range; expected " *
                "0:$(length(positions)-1)"))
            source in permutation && throw(ArgumentError(
                "$caller: ordering repeats position $source"))
            push!(permutation,source)
        end
        reordered=positions[permutation .+ 1]
        blocks=(copy(cached.segs),copy(cached.tris),copy(cached.tets))
        old_tags=(cached.seg_tag,cached.tri_tag,cached.tet_tag)
        cell_tags=(copy(old_tags[1]),copy(old_tags[2]),copy(old_tags[3]))
        replacement_cells=blocks[dimension]
        for (new_slot,column) in enumerate(reordered)
            replacement_cells[:,positions[new_slot]]=cells[:,column]
            cell_tags[dimension][positions[new_slot]]=old_tags[dimension][column]
        end
        replacement=Mesh(cached.coords;segs=blocks[1],tris=blocks[2],
                         tets=blocks[3],seg_tag=cell_tags[1],
                         tri_tag=cell_tags[2],tet_tag=cell_tags[3])
        overlay=_high_order_overlay(cached)
        selections=[collect(axes(block,2)) for block in (cached.segs,cached.tris,cached.tets)]
        selections[dimension][positions]=reordered
        new_class=_api_rebind_class(class,replacement;selections)
        _replace_mesh_cache_with_overlay_locked!(replacement,new_class,caller;
            overlay,certify=false,preserve_visibility=class.public_tags!==nothing)
        return nothing
    end
end

function _remove_embedded(dim_tags,dim=-1)
    caller="API.mesh.remove_embedded"
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dim_tags must be a vector or tuple of (dimension, tag) pairs"))
    return _with_model() do current
        remove_embedded!(current,dim_tags,dim)
    end
end

# Highest caller-assigned tag across every discrete record and attached store.
function _records_max_tag(m::GeoModel,field::Symbol)
    result=0
    for (_,_,record) in _discrete_mesh_records(m)
        values=getfield(record,field)
        isempty(values) || (result=max(result,Int(maximum(values))))
    end
    return result
end

function _import_stl()
    caller="API.mesh.import_stl"
    return lock(STATE_LOCK) do
        m=_model_locked()
        file=MODEL_FILE_NAME[]
        (isempty(file) || !isfile(file)) && return nothing
        lowercase(last(splitext(file)))==".stl" || return nothing
        stl=read_stl(file)
        ntris(stl)==0 && return nothing
        tag=1
        while _model_entity_known(m,2,tag)
            tag+=1
        end
        add_discrete_entity!(m,2,tag)
        cached=LAST_MESH[]
        node_base=cached===nothing ? 0 : nnodes(cached)
        node_base=max(node_base,_records_max_tag(m,:node_tags))
        element_base=0
        if cached!==nothing
            _,_,element_base=_mesh_element_offsets(cached)
        end
        element_base=max(element_base,_records_max_tag(m,:element_tags))
        add_discrete_nodes!(m,2,tag,
                            collect(node_base+1:node_base+nnodes(stl)),
                            vec(stl.coords))
        add_discrete_elements!(m,2,tag,[2],
                               [collect(element_base+1:
                                        element_base+ntris(stl))],
                               [vec(stl.tris) .+ Int32(node_base)])
        return nothing
    end
end

function _create_topology(make_simply_connected=true,export_discrete=true)
    caller="API.mesh.create_topology"
    flag1=_mesh_query_bool(make_simply_connected,caller,"make_simply_connected")
    flag2=_mesh_query_bool(export_discrete,caller,"export_discrete")
    return lock(STATE_LOCK) do
        create_topology!(_model_locked();
                         make_simply_connected=flag1,export_discrete=flag2)
        # The records own the reorganized mesh (see _classify_surfaces).
        _replace_mesh_cache_locked!(nothing;preserve_source_inputs=true)
        return nothing
    end
end

function _classify_surfaces(angle=40*pi/180,boundary=true,
                            for_reparametrization=false,curve_angle=pi,export_discrete=true)
    caller="API.mesh.classify_surfaces"
    for (value,name) in ((angle,"angle"),(curve_angle,"curve_angle"))
        (value isa Real && !(value isa Bool) && isfinite(value)) ||
            throw(ArgumentError("$caller: $name must be a finite real number"))
    end
    flag1=_mesh_query_bool(boundary,caller,"boundary")
    flag2=_mesh_query_bool(for_reparametrization,caller,"for_reparametrization")
    publish=_mesh_query_bool(export_discrete,caller,"export_discrete")
    return lock(STATE_LOCK) do
        current=_model_locked()
        classify_surfaces!(current;angle=Float64(angle),
                         boundary=flag1,for_reparametrization=flag2,
                         curve_angle=Float64(curve_angle))
        if publish
            # Discrete entities are already live. Reserve their tags in the
            # built-in kernel as well, so new GEO records cannot collide.
            kernel=current.meshing.native_geo_kernel
            for (d,t) in keys(current.discrete)
                Model._native_geo_reserve_tag!(kernel,d,t)
            end
        end
        # The classification re-parents elements between discrete records and
        # adds point and line blocks to the retained mesh in place; the cached
        # classification still describes the merged input (get_elements threw
        # a BoundsError on t13_data.stl, and a re-read sphere STL reported
        # every node and triangle twice). The records now own the mesh, as in
        # Gmsh: drop the cache, keep the retained source inputs.
        _replace_mesh_cache_locked!(nothing;preserve_source_inputs=true)
        return nothing
    end
end

function _create_geometry(dim_tags=Tuple{Int,Int}[])
    caller="API.mesh.create_geometry"
    normalized=_mesh_parse_dim_tags(dim_tags,caller)
    return lock(STATE_LOCK) do
        create_geometry!(_model_locked(),
                         isempty(normalized) ? nothing : normalized)
        return nothing
    end
end

function _embed(dim,tags,in_dim,in_tag)
    caller="API.mesh.embed"
    dimension=_mesh_query_integer(dim,caller,"dim")
    target_dim=_mesh_query_integer(in_dim,caller,"inDim")
    target=_mesh_query_integer(in_tag,caller,"inTag")
    (tags isa AbstractVector || tags isa Tuple) || throw(ArgumentError(
        "$caller: tags must be a vector of entity tags"))
    entity_tags=[_mesh_query_integer(entry,caller,"tags") for entry in tags]
    return _with_model() do current
        embed!(current,dimension,entity_tags,target_dim,target)
    end
end

# Default aliases visit native region tetrahedra and retain actual identities.
# Upstream's 2-D methods iterate every model face: `laplaceSmoothing` refuses
# any face whose elements have order > 1 (its error precedes the niter
# early-return), while `RelocateVertices` has no order gate and relocates
# face-owned vertices — corners and face-owned high-order mids — in the
# owning surface's (u,v) parameters. The quadratic-simplex arm routes those
# face-owned mids through the certificate-gated parametric pass of
# APIHighOrderOptimize.jl; "HighOrder"/"HighOrderElastic" route the same
# staged relocation as Mesh.HighOrderOptimize's banded/elastic modes.
function _optimize_mesh(method="",force=false,niter=1,dim_tags=())
    caller="API.mesh.optimize"
    method isa AbstractString || throw(ArgumentError(
        "$caller: method must be a string"))
    method in ("","Gmsh","Optimize","Netgen","Relocate3D","Laplace2D","Relocate2D",
               "HighOrder","HighOrderElastic") ||
        throw(ArgumentError(
            "$caller: unknown or unsupported optimizer \"$method\""))
    force isa Bool || throw(ArgumentError("$caller: force must be Bool"))
    iterations=_mesh_query_integer(niter,caller,"niter")
    native_default=method in ("","Gmsh","Optimize")
    native_netgen=method=="Netgen"
    native_relocate3d=method=="Relocate3D"
    native_high_order=method in ("HighOrder","HighOrderElastic")
    native_tagged=native_default || native_netgen || native_relocate3d || native_high_order
    native_tagged || iterations>=0 || throw(ArgumentError("$caller: niter must be nonnegative"))
    pairs=native_tagged ? _native_optimize_selection(dim_tags,caller) :
                          _mesh_parse_dim_tags(dim_tags,caller)
    return lock(STATE_LOCK) do
        native_default && return _native_default_optimize_locked!(force,pairs,caller)
        native_netgen && return _native_default_optimize_locked!(force,pairs,caller;netgen=true)
        native_relocate3d && return _native_relocate3d_locked!(iterations,pairs,caller)
        _mesh_change_locked() do
            _merge_mesh_records_locked!(caller)
            native_high_order ? _optimize_high_order_locked!(method,pairs,caller) :
                _optimize_surfaces_locked!(method,pairs,iterations,caller)
        end
        (iszero(iterations) && !native_high_order) || iszero(OPTIONS["Mesh.Renumber"]) ||
            (_renumber_nodes();_renumber_elements())
        return nothing
    end
end

function _optimize_surfaces_locked!(method,pairs,iterations,caller)
    model=_model_locked()
    cached=_cached_mesh_locked(caller)
    class=_cached_classification_locked(cached)
    order2=_optimize_order2_surface(cached)
    if method=="Laplace2D" && order2
        # Upstream Msg::Error text — the order gate precedes laplaceSmoothing's
        # `if(!niter) return`, so this fires even at niter=0.
        throw(ArgumentError(
            "$caller: Surface mesh smoothing only valid for first order " *
            "mesh (use the high-order optimization tools for high-order " *
            "meshes)"))
    end
    iterations==0 && return nothing
    for (edim,etag) in pairs
        _model_entity_known(model,edim,etag) || throw(ArgumentError(
            "$caller: unknown " *
            "$(_MESH_ENTITY_LABELS[edim+1])[$etag]"))
    end
    if cached isa MixedMesh
        order2 && return _optimize_relocate2d_mixed!(cached,class,model,
            pairs,iterations,caller)
        return _optimize_surface_mixed_linear!(cached,class,model,
            pairs,iterations,caller,method=="Relocate2D")
    end
    overlay=_high_order_overlay(cached)
    if overlay!==nothing && !_high_order_overlay_is_straight(overlay)
        # `RelocateVertices` has no order gate upstream — the retained
        # quadratic map relocates its face-owned mids parametrically.
        return _optimize_relocate2d_overlay!(cached,class,overlay,pairs,
                                             iterations,caller)
    end
    movable=_optimize_movable_mask(cached,class,pairs)
    smoothed=_laplacian_smooth_tri_cache(cached,iterations,movable)
    overlay=_high_order_overlay(cached)
    new_class=class===nothing ? nothing : _api_rebind_class(class,smoothed)
    _replace_mesh_cache_with_overlay_locked!(smoothed,new_class,caller;overlay)
    return nothing
end

# A node is movable under an entity-scoped `optimize` only when every top-dim
# cell incident to it belongs to the selection, so moves never deform
# unselected elements. An empty selection leaves every node movable.
function _optimize_movable_mask(cached::Mesh,class,pairs)
    isempty(pairs) && return nothing
    selected=Set{Tuple{Int,Int32}}(
        (edim,Int32(etag)) for (edim,etag) in pairs)
    inside=falses(nnodes(cached));outside=falses(nnodes(cached))
    if class!==nothing
        for (cells,owners,edim) in
                ((cached.segs,class.seg_entities,1),
                 (cached.tris,class.tri_entities,2),
                 (cached.tets,class.tet_entities,3))
            for cell in axes(cells,2)
                member=(edim,owners[cell]) in selected
                for slot in axes(cells,1)
                    node=cells[slot,cell]
                    member ? (inside[node]=true) : (outside[node]=true)
                end
            end
        end
    end
    return inside .& .!outside
end

# Per-element visibility is display state only: Gmsh 4.15.2 stores the raw
# value (default 1), accepts unknown tags silently in both directions, and
# reports 0 for them on read.
function _mesh_has_public_element(m,cached,tag::Integer)
    if cached!==nothing
        table=_mesh_public_tags(cached)
        if table===nothing
            1<=tag<=_mesh_element_offsets(cached)[3] && return true
        elseif tag>=0 && haskey(table.element_indices,UInt64(tag))
            return true
        end
    end
    tag>=0 || return false
    return any(entry->UInt64(tag) in entry[3].element_tags,_discrete_mesh_records(m))
end

function _set_mesh_visibility(element_tags,value)
    caller="API.mesh.set_visibility"
    (element_tags isa AbstractVector || element_tags isa Tuple) ||
        throw(ArgumentError(
            "$caller: element_tags must be a vector or tuple of element tags"))
    flag=_mesh_query_integer(value,caller,"value")
    typemin(Int32)<=flag<=typemax(Int32) || throw(ArgumentError(
        "$caller: value $value is out of range"))
    return lock(STATE_LOCK) do
        model=_model_locked()
        cached=LAST_MESH[]
        for raw in element_tags
            tag=_mesh_query_uid(raw,caller,"element_tags entry")
            # Unknown element tags are dropped like Gmsh, so a later
            # `get_visibility` still reports 0 for them.
            _native_lookup_element_locked(tag)!==nothing &&
                (ELEMENT_VISIBILITY[][tag]=Int32(flag))
        end
        return nothing
    end
end

# The mesh-level variant stores per-element flags for one window. It is display
# state only.
function _set_mesh_visibility_per_window(tag,value,window_index)
    caller="API.mesh.set_visibility_per_window"
    element_tag=_mesh_query_uid(tag,caller,"tag")
    flag=_mesh_query_integer(value,caller,"value")
    typemin(Int32)<=flag<=typemax(Int32) || throw(ArgumentError(
        "$caller: value $value is out of range"))
    window=_mesh_query_integer(window_index,caller,"window_index")
    window>=0 || throw(ArgumentError(
        "$caller: window_index must be non-negative"))
    return lock(STATE_LOCK) do
        model=_model_locked()
        cached=LAST_MESH[]
        _native_lookup_element_locked(element_tag)===nothing && return nothing
        index=_current_slot_index_locked()
        index==0 && throw(ArgumentError(
            "$caller: the current model is not in the model list"))
        per_window=get!(Dict{UInt64,Int32},
                        MODEL_SLOTS[index].window_element_visibility,window)
        per_window[element_tag]=Int32(flag)
        return nothing
    end
end

function _get_mesh_visibility(element_tags)
    caller="API.mesh.get_visibility"
    (element_tags isa AbstractVector || element_tags isa Tuple) ||
        throw(ArgumentError(
            "$caller: element_tags must be a vector or tuple of element tags"))
    return lock(STATE_LOCK) do
        model=_model_locked()
        cached=LAST_MESH[]
        values=Int32[]
        for raw in element_tags
            tag=_mesh_query_uid(raw,caller,"element_tags entry")
            present=_native_lookup_element_locked(tag)!==nothing
            push!(values,present ? get(ELEMENT_VISIBILITY[],tag,Int32(1)) : Int32(0))
        end
        return values
    end
end

# `getPeriodic` maps each queried entity to its periodic master tag, or to the
# entity itself when no periodic relation was registered. Unknown entities fail
# like Gmsh's "does not exist" error. Vertex (`dim=0`) masters are never stored
# constraints — upstream fills them inside `GEdge::setMeshMaster`/
# `GFace::setMeshMaster` — so they resolve through the dim-1 endpoint graph,
# using the same deterministic spanning-forest parent that the serialized
# dim-0 periodic links carry.
function _get_periodic(dim,tags)
    caller="API.mesh.get_periodic"
    dimension=_mesh_query_integer(dim,caller,"dim")
    dimension in 0:3 || throw(ArgumentError("$caller: dim must be in 0:3"))
    (tags isa AbstractVector || tags isa Tuple) || throw(ArgumentError(
        "$caller: tags must be a vector or tuple of entity tags"))
    return _with_model() do current
        # A mesh loaded with a `$Periodic` section carries its relations as
        # links of the cache; they answer before the model's own constraints.
        cached=LAST_MESH[]
        links=cached isa MixedMesh ? cached.periodic_links : Elements.MixedPeriodicLink[]
        point_parents=if dimension==0
            Model._model_periodic_endpoint_forest(current,
                [constraint for constraint in
                 Model._model_all_periodic_constraints(current)
                 if constraint.dim==1],caller)
        else
            nothing
        end
        masters=Int32[]
        for tag in tags
            (tag isa Integer && !(tag isa Bool) &&
             typemin(Int32)<=tag<=typemax(Int32) &&
             _model_entity_known(current,dimension,Int(tag))) || throw(ArgumentError(
                "$caller: unknown " *
                "$(_MESH_ENTITY_LABELS[dimension+1])[$tag]"))
            link=findfirst(link->link.dim==dimension && link.slave_entity==tag,links)
            if link!==nothing
                push!(masters,Int32(links[link].master_entity))
            elseif point_parents!==nothing
                relation=get(point_parents,Int(tag),nothing)
                push!(masters,relation===nothing ? Int32(tag) :
                      Int32(relation[1]))
            else
                constraint=get(current.periodic,(dimension,Int(tag)),nothing)
                push!(masters,constraint===nothing ? Int32(tag) :
                      constraint.master_entity)
            end
        end
        return masters
    end
end

# Gmsh's `removeConstraints` clears per-entity meshing attributes (transfinite,
# recombine, smoothing, reverse, algorithm, size channels, compounds, outward
# orientation) for the listed entities — all of them when `dim_tags` is empty;
# periodic relations, embeddings, and Point mesh sizes are retained.
function _remove_constraints(dim_tags=())
    caller="API.mesh.remove_constraints"
    pairs=_mesh_parse_dim_tags(dim_tags,caller)
    return _with_model() do current
        remove_constraints!(current,pairs)
        return nothing
    end
end

# Reverse Cuthill-McKee over the graph of nodes sharing a selected element.
# Components are processed from the minimum-degree unvisited node and each
# breadth-first frontier enqueues neighbors in increasing degree order; the
# reversed traversal assigns the new dense tags.
function _mesh_rcm_node_order(adjacency)
    count=length(adjacency)
    degree=[length(neighbors) for neighbors in adjacency]
    visited=falses(count)
    order=Int[]
    queue=Int[]
    while length(order)<count
        root=0
        best=typemax(Int)
        for node in 1:count
            if !visited[node] && degree[node]<best
                best=degree[node];root=node
            end
        end
        visited[root]=true
        push!(order,root)
        empty!(queue);push!(queue,root)
        head=1
        while head<=length(queue)
            node=queue[head];head+=1
            pending=sort!(Int[neighbor for neighbor in adjacency[node]
                              if !visited[neighbor]];
                          by=neighbor->degree[neighbor])
            for neighbor in pending
                visited[neighbor]=true
                push!(order,neighbor)
                push!(queue,neighbor)
            end
        end
    end
    return reverse!(order)
end

function _compute_renumbering(method="RCMK",element_tags=())
    caller="API.mesh.compute_renumbering"
    method isa AbstractString || throw(ArgumentError(
        "$caller: method must be a string"))
    method in ("RCMK","Hilbert","Metis") || throw(ArgumentError(
        "$caller: unknown renumbering method \"$method\""))
    (element_tags isa AbstractVector || element_tags isa Tuple) ||
        throw(ArgumentError(
            "$caller: element_tags must be a vector or tuple of element tags"))
    return _joined_mesh_change(caller) do
        cached=_cached_mesh_locked(caller)
        _,_,total=_mesh_element_offsets(cached)
        selected=Set{Int}()
        for value in element_tags
            tag=_mesh_public_element_index(cached,value,caller)
            (1<=tag<=total) || throw(ArgumentError(
                "$caller: unknown element $tag"))
            push!(selected,tag)
        end
        isempty(element_tags) &&
            (selected=Set{Int}(1:total))
        cells=Tuple{Int,Matrix{Int32}}[(offset,cells)
            for (_,_,offset,cells,_) in _cache_catalog(cached) if !isempty(cells)]
        involved=Set{Int32}()
        for (offset,block) in cells
            for column in axes(block,2)
                (offset+column) in selected || continue
                for row in axes(block,1)
                    push!(involved,block[row,column])
                end
            end
        end
        table=_mesh_public_tags(cached)
        old_tags=sort!(collect(involved);by=node->_cache_node_tag(table,node))
        local_index=Dict{Int32,Int}(
            node=>index for (index,node) in enumerate(old_tags))
        order=Int[]
        if method=="Hilbert"
            # Space-filling Hilbert order on the selected nodes' physical
            # coordinates plus a deterministic bounded 2-opt locality polish
            # (APIGraphPartition.jl). Index ties resolve by node order.
            positions=Matrix{Float64}(undef,3,length(old_tags))
            for (i,node) in enumerate(old_tags)
                positions[:,i]=cached.coords[:,Int(node)]
            end
            order=_mesh_hilbert_node_order(positions)
        else
            adjacency=[Set{Int}() for _ in old_tags]
            for (offset,block) in cells
                for column in axes(block,2)
                    (offset+column) in selected || continue
                    vertices=[local_index[block[row,column]]
                              for row in axes(block,1)]
                    for a in vertices,b in vertices
                        a!=b && push!(adjacency[a],b)
                    end
                end
            end
            if method=="RCMK"
                order=_mesh_rcm_node_order(adjacency)
            else  # "Metis": native nested dissection on the same node graph
                order=_mesh_node_nd_order(adjacency)
            end
        end
        position=Vector{Int}(undef,length(old_tags))
        for (rank,node) in enumerate(order)
            position[node]=rank
        end
        return _cache_node_tags(table,old_tags),
               UInt64[position[local_index[node]] for node in old_tags]
    end
end

# --- Generation-attribute and discrete-entity internals ---------------------
# Thin locked forwards onto the model-layer records in
# geometry/ModelMeshingAttributes.jl; generation consumes them in `_generate`.

function _set_transfinite_curve(tag,num_nodes,mesh_type="Progression",coef=1.0)
    lock(STATE_LOCK) do
        set_transfinite_curve!(_model_locked(),tag,num_nodes,mesh_type,coef)
    end
    return nothing
end

function _set_transfinite_surface(tag,arrangement="Left",corner_tags=Int[])
    lock(STATE_LOCK) do
        set_transfinite_surface!(_model_locked(),tag,arrangement,corner_tags)
    end
    return nothing
end

function _set_transfinite_volume(tag,corner_tags=Int[])
    lock(STATE_LOCK) do
        set_transfinite_volume!(_model_locked(),tag,corner_tags)
    end
    return nothing
end

function _set_transfinite_automatic(dim_tags=(),corner_angle=2.35,
                                    recombine=true)
    lock(STATE_LOCK) do
        m=_model_locked()
        # Chord node counts follow the current 1-D size settings, like
        # upstream `meshGEdgeTargetNumberOfPoints`.
        set_transfinite_automatic!(m,dim_tags,corner_angle,recombine;
            options=_session_mesh1d_options(m,"API.mesh.set_transfinite_automatic"))
    end
    return nothing
end

function _set_recombine_attribute(dim,tag,angle=45.0)
    lock(STATE_LOCK) do
        set_recombine!(_model_locked(),dim,tag,angle)
    end
    return nothing
end

function _set_smoothing(dim,tag,val)
    lock(STATE_LOCK) do
        current=_model_locked()
        dimension=_mesh_query_integer(dim,"API.mesh.set_smoothing","dim")
        # Native setSmoothing only looks up and changes a GFace. Other
        # integer dimensions ignore both the entity tag and the value.
        dimension==2 || return nothing
        set_smoothing!(current,dimension,tag,val)
    end
    return nothing
end

function _set_reverse_attribute(dim,tag,val=true)
    lock(STATE_LOCK) do
        current=_model_locked()
        dimension=_mesh_query_integer(dim,"API.mesh.set_reverse","dim")
        # Native setReverse changes GEdge/GFace attributes, never GRegion.
        dimension in (1,2) || return nothing
        set_reverse!(current,dimension,tag,val)
    end
    return nothing
end

function _set_algorithm(dim,tag,val)
    lock(STATE_LOCK) do
        set_algorithm!(_model_locked(),dim,tag,val)
    end
    return nothing
end

function _set_size_at_parametric_points(dim,tag,parametric_coord,sizes)
    lock(STATE_LOCK) do
        set_size_at_parametric_points!(_model_locked(),dim,tag,
                                       parametric_coord,sizes)
    end
    return nothing
end

function _set_size_from_boundary(dim,tag,val)
    lock(STATE_LOCK) do
        set_size_from_boundary!(_model_locked(),dim,tag,val)
    end
    return nothing
end

function _set_size_callback(callback)
    lock(STATE_LOCK) do
        set_size_callback!(_model_locked(),callback)
    end
    return nothing
end

function _remove_size_callback()
    lock(STATE_LOCK) do
        set_size_callback!(_model_locked(),nothing)
    end
    return nothing
end

function _set_compound(dim,tags)
    lock(STATE_LOCK) do
        set_compound!(_model_locked(),dim,tags)
    end
    return nothing
end

function _set_outward_orientation(tag)
    return _orient_mesh_outward(tag)
end

# `setOrder` acts on the existing mesh. Mesh.ElementOrder is independent global
# state and controls the postprocessing of the next generation.
function _set_order_native_lookup_live(order)
    lock(STATE_LOCK) do
        model=_model_locked()
        previous_order=model.meshing.order
        set_order!(model,order)
        cached=LAST_MESH[]
        raw_mesh=cached===nothing && any(entry->!isempty(entry[3].node_tags) ||
            !isempty(entry[3].element_tags),_discrete_mesh_records(model;include_authoritative=true))
        if cached===nothing && !raw_mesh
            model.meshing.order=previous_order
            return nothing
        end
        class=cached===nothing ? nothing : _cached_classification_locked(cached)
        if order<=2 && cached isa Mesh && class!==nothing && class.public_tags!==nothing
            model.meshing.order=previous_order
            plan=_native_set_order_labels_plan(model,cached,class,Int(order),"API.mesh.set_order")
            plan=_high_order_optimize_plan!(plan,"API.mesh.set_order")
            _commit_renumber_labels_locked!(plan)
            return nothing
        end
        if order<=2 && cached isa MixedMesh && cached.entity_data===nothing && class!==nothing && class.public_tags!==nothing
            model.meshing.order=previous_order
            plan=_native_mixed_set_order_labels_plan(model,cached,class,Int(order),"API.mesh.set_order")
            plan=_high_order_optimize_plan!(plan,"API.mesh.set_order")
            _commit_renumber_labels_locked!(plan)
            return nothing
        end
        if raw_mesh || (class!==nothing && (class.public_tags!==nothing || order>2))
            model.meshing.order=previous_order
            actual,actual_class=_dim01_actual_cache(cached,class;physical_names=model.physical_names)
            plan=_set_order_dim01_plan(model,actual,actual_class,Int(order),"API.mesh.set_order";
                initial_max_node_tag=NODE_TAG_MAX[],initial_max_element_tag=ELEMENT_TAG_MAX[],
                renumber=!iszero(OPTIONS["Mesh.Renumber"]),
                save_all=!iszero(OPTIONS["Mesh.SaveAll"]),
                only_visible=!iszero(OPTIONS["Mesh.MeshOnlyVisible"]),
                linear=!iszero(OPTIONS["Mesh.SecondOrderLinear"]),
                incomplete=!iszero(OPTIONS["Mesh.SecondOrderIncomplete"]))
            plan.model.meshing.order=Int(order)
            plan=_high_order_optimize_plan!(plan,"API.mesh.set_order")
            _commit_tagged_plan_locked!(plan;
                                       preserve_visibility=true,
                                       element_tag_map=plan.visibility_tag_map)
            return nothing
        end
        try
            _apply_mesh_order(model,cached,
                              _cached_classification_locked(cached),
                              "API.mesh.set_order")
        catch
            model.meshing.order=previous_order
            rethrow()
        end
    end
    return nothing
end

function _native_set_order_labels_plan(model,cached::Mesh,class,order,caller)
    public=class.public_tags
    old_overlay=_high_order_overlay(cached)
    overlay=order==1 ? nothing : old_overlay===nothing ?
        _prepare_high_order_overlay(cached,class,caller)[1] : old_overlay
    mids=overlay===nothing ? Tuple{Int,Int32}[] : old_overlay===nothing ?
        _p2_mid_owners(overlay,cached,class,ntets(cached)>0 ? 3 : 2,Int.(last.(class.entities))) :
        LAST_MESH_HIGH_ORDER_MIDS[]
    nodes=copy(public.node_tags[1:nnodes(cached)])
    max_node=NODE_TAG_MAX[]
    if overlay!==nothing
        if old_overlay!==nothing
            append!(nodes,@view public.node_tags[nnodes(cached)+1:end])
        else
            count=nnodes(overlay)-nnodes(cached)
            UInt64(count)<=typemax(UInt64)-max_node || throw(ArgumentError(
                "$caller: elevated public node tags exceed UInt64"))
            append!(nodes,max_node .+ UInt64.(1:count));max_node+=count
        end
    end
    tags=copy(public.element_tags)
    mapping=nothing
    max_element=ELEMENT_TAG_MAX[]
    if (old_overlay===nothing)!=(overlay===nothing)
        top=ntets(cached)>0 ? 3 : 2
        entries=Tuple{Int32,Int}[]
        for (_,dim,offset,cells,owners) in _cache_catalog(cached,class)
            dim==top || continue
            append!(entries,[(owners[column],offset+column) for column in axes(cells,2)])
        end
        sort!(entries;by=first,alg=Base.Sort.MergeSort)
        UInt64(length(entries))<=typemax(UInt64)-max_element || throw(ArgumentError(
            "$caller: rebuilt public element tags exceed UInt64"))
        mapping=Dict(tag=>tag for tag in tags)
        for (_,index) in entries
            max_element+=1;mapping[tags[index]]=max_element;tags[index]=max_element
        end
    end
    table=_cache_public_tags(cached;authority=public.authority,node_tags=nodes,
        element_tags=tags,node_count=length(nodes),caller)
    staged=Model._model_mesh_transaction_copy(model);staged.meshing.order=order
    return (model=staged,mesh=cached,class=_classification_with_public_tags(class,table),
        element_tag_map=mapping,max_node_tag=max_node,max_element_tag=max_element,
        preserved_overlay=overlay,preserved_mid_owners=mids)
end

function _native_mixed_set_order_labels_plan(model,cached::MixedMesh,class,order,caller)
    mesh=cached;new_class=class;mapping=nothing
    maximum_element=ELEMENT_TAG_MAX[]
    if any(block->msh_spec(block.msh).family!==:pnt && msh_spec(block.msh).order!=order,cached.blocks)
        order==2 && iszero(OPTIONS["Mesh.SecondOrderLinear"]) && _mixed_require_linear_cad(model,class,caller)
        linear,linear_class=_mixed_linear_cache(cached,class)
        mesh,new_class=order==1 ? (linear,linear_class) :
            _mixed_quadratic_cache(linear,linear_class,caller;model,
                linear=!iszero(OPTIONS["Mesh.SecondOrderLinear"]))
        public=new_class.public_tags
        count=sum(length(block.tags) for block in mesh.blocks if block.msh!=15;init=0)
        UInt64(count)<=typemax(UInt64)-maximum_element || throw(ArgumentError(
            "$caller: rebuilt public element tags exceed UInt64"))
        labels=copy(public.element_tags)
        offset=0
        for block in mesh.blocks
            if block.msh!=15
                for column in eachindex(block.tags)
                    maximum_element+=1
                    labels[offset+column]=maximum_element
                end
            end
            offset+=length(block.tags)
        end
        mapping=Dict(old=>new for (old,new) in zip(public.element_tags,labels))
        table=_cache_public_tags(mesh;authority=public.authority,node_tags=public.node_tags,
            element_tags=labels,caller)
        new_class=_classification_with_public_tags(new_class,table)
    end
    staged=Model._model_mesh_transaction_copy(model);staged.meshing.order=order
    return (model=staged,mesh=mesh,class=new_class,element_tag_map=mapping,
        max_node_tag=max(NODE_TAG_MAX[],maximum(new_class.public_tags.node_tags;init=UInt64(0))),
        max_element_tag=maximum_element,preserved_overlay=nothing,
        preserved_mid_owners=Tuple{Int,Int32}[])
end

function _commit_tagged_plan_locked!(plan;authority=plan.authority,
        preserve_visibility::Bool=false,element_tag_map=nothing,
        reconcile_records::Bool=true)
    _higher_prepare_api_plan_authority!(plan)
    plan.model.meshing.size_callback=_model_locked().meshing.size_callback
    class=_classification_with_public_tags(plan.class,
        _cache_public_tags(plan.mesh;authority))
    _validate_retained_cache_references(plan.model,LAST_MESH[],class,"API.mesh tagged mutation")
    views=_native_renumbered_views_plan(plan)
    index=_current_slot_index_locked()
    if preserve_visibility && element_tag_map!==nothing
        function remap_flags!(flags)
            replacement=Dict{UInt64,Int32}(element_tag_map[UInt64(tag)]=>flag
                for (tag,flag) in flags if haskey(element_tag_map,UInt64(tag)))
            empty!(flags)
            merge!(flags,replacement)
        end
        remap_flags!(ELEMENT_VISIBILITY[])
        if index!=0
            for flags in values(MODEL_SLOTS[index].window_element_visibility)
                remap_flags!(flags)
            end
        end
    end
    index!=0 && (MODEL_SLOTS[index].model=plan.model)
    CURRENT[]=plan.model
    _replace_mesh_cache_locked!(plan.mesh,class;preserve_visibility,reconcile_records)
    if hasproperty(plan,:node_counter_wrapped) && plan.node_counter_wrapped
        NODE_TAG_MAX[]=plan.max_node_tag
        NODE_COUNTER_WRAPPED[]=true
    elseif !NODE_COUNTER_WRAPPED[]
        NODE_TAG_MAX[]=max(NODE_TAG_MAX[],plan.max_node_tag)
    end
    if hasproperty(plan,:element_counter_wrapped) && plan.element_counter_wrapped
        ELEMENT_TAG_MAX[]=plan.max_element_tag
        ELEMENT_COUNTER_WRAPPED[]=true
    elseif !ELEMENT_COUNTER_WRAPPED[]
        ELEMENT_TAG_MAX[]=max(ELEMENT_TAG_MAX[],plan.max_element_tag)
    end
    _native_recombine_views_publish!(views)
    return nothing
end

function _edit_mesh_records_locked!(edit)
    model=_model_locked()
    cached=LAST_MESH[]
    class=cached===nothing ? nothing : _cached_classification_locked(cached)
    staged=Model._model_mesh_transaction_copy(model)
    staged.meshing.size_callback=model.meshing.size_callback
    edit(staged)
    proposed_class=class
    if class!==nothing
        overlay=_high_order_overlay(cached)
        public=class.public_tags===nothing ? _cache_public_tags(cached;
            node_count=overlay===nothing ? nnodes(cached) : nnodes(overlay)) : class.public_tags
        for ((dim,tag),record) in Model._discrete_mesh_records_model(staged)
            _cache_covers_record(public,dim,tag) && continue
            any(tag->haskey(public.node_indices,UInt64(tag)),record.node_tags) &&
                throw(ArgumentError("API mesh record edit: public node tag conflicts with the native cache"))
            any(tag->haskey(public.element_indices,UInt64(tag)),record.element_tags) &&
                throw(ArgumentError("API mesh record edit: public element tag conflicts with the native cache"))
        end
        proposed_class=_classification_with_public_tags(class,public)
    end
    index=_current_slot_index_locked()
    index!=0 && (MODEL_SLOTS[index].model=staged)
    CURRENT[]=staged
    LAST_MESH_CLASS[]=proposed_class
    for (_,_,record) in _discrete_mesh_records(staged;include_authoritative=true)
        NODE_COUNTER_WRAPPED[] || (NODE_TAG_MAX[]=max(NODE_TAG_MAX[],
            maximum(record.node_tags;init=UInt64(0))))
        ELEMENT_COUNTER_WRAPPED[] || (ELEMENT_TAG_MAX[]=max(ELEMENT_TAG_MAX[],
            maximum(record.element_tags;init=UInt64(0))))
    end
    return nothing
end

function _add_nodes_native_lookup_live(dim,tag,node_tags,coord,parametric_coord=Float64[])
    caller="API.mesh.add_nodes"
    return lock(STATE_LOCK) do
        # Native addNodes validates the owner and vector lengths before any
        # MVertex constructor can advance the unsigned allocation clock.
        model_caller="add_discrete_nodes!"
        dimension=Model._dimension(dim,model_caller)
        entity=Model._tag(tag,model_caller,dimension)
        Model._model_entity_known(_model_locked(),dimension,entity) ||
            return _native_mesh_input_error_locked(
                "$(_MESH_ENTITY_LABELS[dimension+1]) $entity does not exist")
        (node_tags isa AbstractVector || node_tags isa Tuple) &&
            (coord isa AbstractVector || coord isa Tuple) || throw(ArgumentError(
                "$caller: tags and coordinates must be vectors or tuples"))
        length(coord)%3==0 || return _native_mesh_input_error_locked("Wrong number of coordinates")
        count=length(coord)÷3
        isempty(node_tags) || length(node_tags)==count ||
            return _native_mesh_input_error_locked("Wrong number of coordinates")
        (parametric_coord isa AbstractVector || parametric_coord isa Tuple) ||
            throw(ArgumentError("$model_caller: params must be a flat vector or tuple"))
        isempty(parametric_coord) || length(parametric_coord)==dimension*count ||
            return _native_mesh_input_error_locked("Wrong number of parametric coordinates")
        for value in coord
            Model._mesh_attr_finite(value,model_caller,"coords entry")
        end
        for value in parametric_coord
            Model._mesh_attr_finite(value,model_caller,"params entry")
        end
        requested_tags=UInt64[_mesh_query_uid(value,caller,"node tag") for value in node_tags]
        maximum_tag=NODE_TAG_MAX[]
        tags=Vector{UInt64}(undef,count)
        for index in 1:count
            requested=isempty(requested_tags) ? UInt64(0) : requested_tags[index]
            automatic=iszero(requested)
            uid=automatic ? _native_mesh_next_uid(maximum_tag,caller) : requested
            automatic && iszero(uid) && (NODE_COUNTER_WRAPPED[]=true)
            tags[index]=uid
            maximum_tag=automatic ? uid : max(maximum_tag,uid)
        end
        NODE_TAG_MAX[]=maximum_tag
        _edit_mesh_records_locked!() do model
            add_discrete_nodes!(model,dim,tag,tags,coord,parametric_coord)
        end
        return nothing
    end
end

# Blocks publish in native API order. A failed factory batch still retains
# constructor births that preceded its missing-node error.
function _native_add_element_block_locked!(dim,tag,mtype,requested_tags,nodes,caller)
    (requested_tags isa AbstractVector || requested_tags isa Tuple) &&
        (nodes isa AbstractVector || nodes isa Tuple) || throw(ArgumentError(
            "$caller: element tags and connectivity must be vectors or tuples"))
    width=msh_spec(mtype).nnodes
    length(nodes)%width==0 || throw(ArgumentError("$caller: invalid element connectivity count"))
    count=length(nodes)÷width
    isempty(requested_tags) || length(requested_tags)==count || throw(ArgumentError(
        "$caller: element tag and connectivity counts differ"))
    model=_model_locked()
    Model._discrete_data(model,dim,tag,caller)
    known=Set{UInt64}(_record_edit_cache_nodes())
    seen=Set{UInt64}()
    for (_,record) in Model._discrete_mesh_records_model(model)
        union!(known,record.node_tags);union!(seen,record.element_tags)
    end
    connectivity=UInt64[_mesh_query_uid(node,caller,"node tag") for node in nodes]
    tags=Vector{UInt64}(undef,count)
    for index in 1:count
        for slot in width*(index-1)+1:width*index
            node=connectivity[slot]
            if !(node in known)
                NATIVE_LOOKUP_QUERY_ERRORS[]+=1
                iszero(OPTIONS["General.AbortOnError"]) && return false
                throw(ArgumentError("Unknown node $node"))
            end
        end
        requested=isempty(requested_tags) ? UInt64(0) :
            _mesh_query_uid(requested_tags[index],caller,"element tag")
        converted=_native_element_constructor_uid(requested)
        automatic=iszero(converted)
        uid=automatic ? _native_mesh_next_uid(ELEMENT_TAG_MAX[],caller) : converted
        automatic && iszero(uid) && (ELEMENT_COUNTER_WRAPPED[]=true)
        uid in seen && throw(ArgumentError("$caller: duplicate element tag $uid"))
        push!(seen,uid);tags[index]=uid
        ELEMENT_TAG_MAX[]=automatic ? uid : max(ELEMENT_TAG_MAX[],uid)
    end
    _edit_mesh_records_locked!() do staged
        add_discrete_elements!(staged,dim,tag,[mtype],[tags],[connectivity];
            _known_node_tags=_record_edit_cache_nodes())
    end
    return true
end

function _record_edit_cache_nodes()
    cached=LAST_MESH[]
    cached===nothing && return UInt64[]
    public=_mesh_public_tags(cached)
    public!==nothing && return public.node_tags
    overlay=_high_order_overlay(cached)
    count=overlay===nothing ? nnodes(cached) : nnodes(overlay)
    return _cache_public_tags(cached;node_count=count).node_tags
end

function _add_elements_native_lookup_live(dim,tag,element_types,element_tags,node_tags)
    caller="API.mesh.add_elements"
    return lock(STATE_LOCK) do
        (element_types isa AbstractVector || element_types isa Tuple) &&
            (element_tags isa AbstractVector || element_tags isa Tuple) &&
            (node_tags isa AbstractVector || node_tags isa Tuple) &&
            length(element_types)==length(element_tags)==length(node_tags) ||
            throw(ArgumentError("$caller: block arrays must have equal lengths"))
        dimension=Model._dimension(dim,caller)
        owner=Model._tag(tag,caller,dimension)
        for index in eachindex(element_types)
            kind=_mesh_query_integer(element_types[index],caller,"element type")
            _native_add_element_block_locked!(dimension,owner,kind,
                element_tags[index],node_tags[index],caller) || return nothing
        end
        return nothing
    end
end

function _add_elements_by_type_native_lookup_live(tag,element_type,element_tags,node_tags)
    caller="API.mesh.add_elements_by_type"
    mtype=_mesh_query_integer(element_type,caller,"element_type")
    dim=Int(msh_spec(mtype).dim)
    return lock(STATE_LOCK) do
        current=_model_locked()
        owner=Model._tag(tag,caller,dim)
        _model_entity_known(current,dim,owner) || throw(ArgumentError(
            "$caller: $(_MESH_ENTITY_LABELS[dim+1]) $owner does not exist"))
        _native_add_element_block_locked!(dim,owner,mtype,element_tags,node_tags,caller)
        return nothing
    end
end

function _add_homology_request(kind="Homology",domain_tags=Int[],
                               subdomain_tags=Int[],dims=Int[])
    lock(STATE_LOCK) do
        model=_model_locked();caller="add_homology_request!"
        kind isa AbstractString || throw(ArgumentError("$caller: kind must be a string"))
        domain=Int[Model._mesh_attr_positive_int(t,caller,"domain_tags entry") for t in domain_tags]
        subdomain=Int[Model._mesh_attr_positive_int(t,caller,"subdomain_tags entry") for t in subdomain_tags]
        all(>=(0),Iterators.flatten((domain,subdomain))) || throw(ArgumentError(
            "$caller: entity tags must be non-negative"))
        dimensions=Int[]
        for raw in dims
            value=Model._mesh_attr_positive_int(raw,caller,"dims entry")
            typemin(Cint)<=value<=typemax(Cint) || throw(ArgumentError(
                "$caller: dims entry $value exceeds the native Cint range"))
            push!(dimensions,value)
        end
        # The native API queues kind/dimension words verbatim; computeHomology
        # later filters dimensions and emits Msg diagnostics. The standalone
        # Model builder keeps its stricter supported-kind/dimension guards.
        push!(model.meshing.homology_requests,
            (kind=String(kind),domain=domain,subdomain=subdomain,dims=dimensions))
    end
    return nothing
end

function _clear_homology_requests()
    lock(STATE_LOCK) do
        clear_homology_requests!(_model_locked())
    end
    return nothing
end

# Imported partition entities retain their native parent and Ghost receipts.
function _get_ghost_elements(dim,tag)
    caller="API.mesh.get_ghost_elements"
    return lock(STATE_LOCK) do
        model=_model_locked()
        cached=LAST_MESH[]
        dimension=_mesh_query_integer(dim,caller,"dim")
        dimension in 0:3 || throw(ArgumentError(
            "$caller: dim must be in 0:3"))
        entity=_mesh_query_integer(tag,caller,"tag")
        class=cached===nothing ? nothing : _cached_classification_locked(cached)
        if class===nothing
            Model._model_metadata_entity(model,dimension,entity,caller)
        else
            _mesh_classified_entity(model,class,dimension,entity,caller)
        end
        receipt=get(model.meshing.imported_entities,(dimension,entity),nothing)
        (receipt===nothing || !startswith(receipt.kind,"Ghost ")) &&
            return UInt64[],Int32[]
        cached===nothing && return UInt64[],Int32[]
        tags=UInt64[];partitions=Int32[]
        public=class===nothing ? _cache_public_tags(cached) : class.public_tags
        for (uid,part) in get(model.meshing.imported_ghost_elements,
                (dimension,entity),Tuple{UInt64,Int32}[])
            public!==nothing && haskey(public.element_indices,uid) || continue
            push!(tags,uid);push!(partitions,part)
        end
        return tags,partitions
    end
end

_unpartition()=lock(STATE_LOCK) do
    model=_model_locked()
    cached=LAST_MESH[]
    class=cached===nothing ? nothing : _cached_classification_locked(cached)
    plan=_imported_unpartition_plan(model,cached,class,"API.mesh.unpartition")
    if plan!==nothing
        # Upstream births partition entities at getMaxElementaryNumber+1,
        # which scans live entities only — freed partition entity tags are
        # reused by the next partition round.
        for dim in 0:3
            live=maximum((tag for (entity_dim,tag) in
                model_entities(plan.model) if entity_dim==dim);init=0)
            plan.model.next_tag[dim+1]=min(plan.model.next_tag[dim+1],live)
        end
        _commit_tagged_plan_locked!(plan;preserve_visibility=true,
            element_tag_map=plan.visibility_tag_map)
    end
    model=_model_locked()
    model.meshing.imported_num_partitions=0
    LAST_MESH_PARTITION[]=nothing
    return nothing
end

# Deterministic element partitioner over the cache dual graph (two elements
# are adjacent when they share a node). Each partition grows breadth-first
# from the lowest-tag unassigned element until it reaches its quota; when the
# frontier disconnects, a fresh seed continues the same partition so every
# element is always assigned. This is the linear-time simple tier — the
# multilevel quality tier in APIGraphPartition.jl fronts it through the
# `_partition_elements` dispatcher (`Mesh.MetisAlgorithm=-1` selects this).
function _partition_elements_simple(mesh::Mesh,num_partitions::Int)
    total=nsegs(mesh)+ntris(mesh)+ntets(mesh)
    incidence=[Int[] for _ in 1:nnodes(mesh)]
    tag=0
    for cells in (mesh.segs,mesh.tris,mesh.tets)
        for column in axes(cells,2)
            tag+=1
            for row in axes(cells,1)
                push!(incidence[Int(cells[row,column])],tag)
            end
        end
    end
    assignment=zeros(Int32,total)
    quota=cld(total,num_partitions)
    part=0
    assigned=0
    seed=1
    while assigned<total
        part+=1
        part>num_partitions && (part=num_partitions)
        target=part==num_partitions ? total : min(assigned+quota,total)
        queue=Int[]
        while assigned<target
            empty!(queue)
            while seed<=total && assignment[seed]!=0
                seed+=1
            end
            seed>total && break
            push!(queue,seed);assignment[seed]=Int32(part);assigned+=1
            head=1
            while head<=length(queue) && assigned<target
                element=queue[head];head+=1
                cells=element<=nsegs(mesh) ? mesh.segs[:,element] :
                      element<=nsegs(mesh)+ntris(mesh) ?
                          mesh.tris[:,element-nsegs(mesh)] :
                          mesh.tets[:,element-nsegs(mesh)-ntris(mesh)]
                neighbors=Int[]
                for node in cells
                    append!(neighbors,incidence[Int(node)])
                end
                sort!(unique!(neighbors))
                for neighbor in neighbors
                    assignment[neighbor]==0 || continue
                    assignment[neighbor]=Int32(part);assigned+=1
                    push!(queue,neighbor)
                    assigned<target || break
                end
            end
        end
    end
    return assignment
end

# The last explicit split `_partition` published through Gmsh's topology
# construction, for `Plugin(SimplePartition)` inside a `.geo` run.
const LAST_PARTITION_SPLIT=Ref{Any}(nothing)

function _partition(num_part,element_tags=(),partitions=();strict_brep::Bool=false)
    caller="API.mesh.partition"
    count=_mesh_query_integer(num_part,caller,"num_part")
    # Upstream `partition(num_part)` falls back to `Mesh.NbPartitions` (the
    # value `-part`/the partition dialog store) when num_part is negative.
    count<0 && (count=Int(round(get(OPTIONS,"Mesh.NbPartitions",0.0))))
    count>=0 || throw(ArgumentError("$caller: num_part must be non-negative"))
    (element_tags isa AbstractVector || element_tags isa Tuple) ||
        throw(ArgumentError(
            "$caller: element_tags must be a vector of element tags"))
    (partitions isa AbstractVector || partitions isa Tuple) ||
        throw(ArgumentError(
            "$caller: partitions must be a vector of partition tags"))
    length(element_tags)==length(partitions) || throw(ArgumentError(
        "$caller: element_tags and partitions must have matching lengths"))
    return lock(STATE_LOCK) do
        _mesh_change_locked(()->_partition_locked!(count,element_tags,partitions,caller;strict_brep))
    end
end

function _partition_locked!(count,element_tags,partitions,caller;strict_brep)
    _merge_mesh_records_locked!(caller)
    # The parts of an earlier partition are put together first.
    (count>0 || !isempty(element_tags)) &&
        _model_locked().meshing.imported_num_partitions>0 && _unpartition()
    cached=_cached_mesh_locked(caller)
    _,_,total=_mesh_element_offsets(cached)
    total>0 || throw(ArgumentError("$caller: the mesh has no elements"))
    if isempty(element_tags)
        count>0 || throw(ArgumentError(
            "$caller: num_part must be positive without an explicit " *
            "element partition list"))
        # Upstream assigns only the top-dimension dual; lower cells then
        # inherit an adjacent higher-dimension carrier's partition.
        assignment=if _mg_gmsh_default_options()
            # Gmsh's own METIS run (APIMetisGmsh.jl): every element's
            # partition, lower-dimension cells included.
            parts=_mg_gmsh_partition(Int(count))
            result=zeros(Int32,total)
            for (tag,part) in parts
                result[_mesh_public_element_index(cached,tag,caller)]=Int32(part)
            end
            result
        else
            _partition_lower_inherit(_partition_elements(cached,count),cached)
        end
    else
        assignment=zeros(Int32,total)
        supplied=Dict{Int,Int}()
        for (raw_tag,raw_part) in zip(element_tags,partitions)
            tag=_mesh_public_element_index(cached,raw_tag,caller)
            1<=tag<=total || throw(ArgumentError(
                "$caller: element tag $tag is outside 1:$total"))
            part=_mesh_query_integer(raw_part,caller,"partitions")
            1<=part || throw(ArgumentError(
                "$caller: partition $part must be positive"))
            haskey(supplied,tag) && throw(ArgumentError(
                "$caller: element tag $tag is listed more than once"))
            supplied[tag]=part
        end
        length(supplied)==total || throw(ArgumentError(
            "$caller: all elements are not partitioned"))
        for (tag,part) in supplied
            assignment[tag]=Int32(part)
        end
        effective=count>0 ? count : Int(maximum(assignment))
        any(>(effective),assignment) && throw(ArgumentError(
            "$caller: partition tags exceed num_part $effective"))
        count=effective
    end
    topology=!iszero(OPTIONS["Mesh.PartitionCreateTopology"])
    ghosts=!iszero(OPTIONS["Mesh.PartitionCreateGhostCells"])
    class=_cached_classification_locked(cached)
    # Gmsh's own entity, topology and ghost construction
    # (APIPartitionGmsh.jl) for the cells it covers. A second-order overlay
    # is partitioned as the mesh it stands for.
    actual,actual_class=strict_brep ? (cached,class) :
        _dim01_actual_cache(cached,class;physical_names=_model_locked().physical_names)
    if !strict_brep && _partition_gmsh_supported(actual,actual_class)
        plan=_partition_gmsh_plan(_model_locked(),actual,actual_class,count,assignment,caller;
            topology,ghosts)
        _commit_tagged_plan_locked!(plan;preserve_visibility=true,
            element_tag_map=plan.visibility_tag_map)
        # The `.geo` plugin transport reads the split back from here.
        LAST_PARTITION_SPLIT[]=_MeshPartition(cached,Int(count),assignment)
        return nothing
    end
    if strict_brep || topology || ghosts
        plan=_partition_tet_production_plan(_model_locked(),cached,class,count,
            assignment,caller;topology,ghosts,strict=strict_brep)
        _commit_tagged_plan_locked!(plan;preserve_visibility=true,
            element_tag_map=plan.visibility_tag_map)
        return nothing
    end
    # Upstream `createNewEntities` runs before the topology/ghost gates
    # (meshPartition.cpp): even with both options off the published mesh
    # gains one partition child per (entity, partition) owner — only the
    # interface-connection topology and the ghost layer are skipped.
    if class!==nothing && class.public_tags!==nothing &&
            _high_order_overlay(cached)===nothing &&
            !(cached isa MixedMesh && cached.partition_data!==nothing)
        plan=_partition_assign_production_plan(_model_locked(),cached,class,
            count,assignment,caller)
        _commit_tagged_plan_locked!(plan;preserve_visibility=true,
            element_tag_map=plan.visibility_tag_map)
    end
    # The label record still drives the `Plugin(SimplePartition)` `.geo`
    # transport (`produced.mesh===actual_input[2]`) and covers inputs the
    # production plan cannot publish (unclassified or higher-order caches,
    # re-partitioned meshes).
    LAST_MESH_PARTITION[]=_MeshPartition(
        cached,Int(count),assignment)
    return nothing
end

function _mesh_entity_element_tags(class,model,dimension::Int,entity::Int,
                                   cached::Mesh)
    result=Int[]
    tri_offset,tet_offset,_=_mesh_element_offsets(cached)
    for (owner_dim,cells,owners,offset) in
            ((1,cached.segs,class.seg_entities,0),
             (2,cached.tris,class.tri_entities,tri_offset),
             (3,cached.tets,class.tet_entities,tet_offset))
        owner_dim==dimension || continue
        for (column,owner) in enumerate(owners)
            owner==Int32(entity) && push!(result,offset+column)
        end
    end
    return result
end

_get_last_entity_error()=Tuple{Int32,Int32}[]
_get_last_node_error()=UInt64[]

function _rebuild_node_cache(only_if_necessary=true)
    caller="API.mesh.rebuild_node_cache"
    flag=_mesh_query_bool(only_if_necessary,caller,"only_if_necessary")
    lock(STATE_LOCK) do
        _model_locked()
        _native_lookup_rebuild_nodes_locked!(flag)
    end
    return nothing
end

function _rebuild_element_cache(only_if_necessary=true)
    caller="API.mesh.rebuild_element_cache"
    flag=_mesh_query_bool(only_if_necessary,caller,"only_if_necessary")
    lock(STATE_LOCK) do
        _model_locked()
        _native_lookup_rebuild_elements_locked!(flag)
    end
    return nothing
end

# Node ownership is derived from the generating entity at classification time
# Element-based reclassification remains separate from geometric relocation.
include("APIMeshRelocation.jl")
include("APIMeshOrientation.jl")

include("APIMeshReclassification.jl")

function _set_size(dim_tags,size)
    caller="API.mesh.set_size"
    (dim_tags isa AbstractVector || dim_tags isa Tuple) || throw(ArgumentError(
        "$caller: dim_tags must be a vector or tuple of (dimension, tag) pairs"))
    point_tags=Any[]
    for entry in dim_tags
        pair=if entry isa Pair
            (first(entry),last(entry))
        elseif entry isa Tuple && length(entry)==2
            entry
        else
            throw(ArgumentError(
                "$caller: each dim_tags entry must be a (dimension, tag) pair"))
        end
        dimension=pair[1]
        dimension isa Integer || throw(ArgumentError(
            "$caller: entity dimensions must be integers"))
        dimension isa Bool && throw(ArgumentError(
            "$caller: entity dimensions must not be Bool"))
        dimension==0 || throw(ArgumentError(
            "$caller: only dimension-0 Point entities are supported"))
        push!(point_tags,pair[2])
    end
    return _with_model() do current
        set_point_mesh_size!(current,point_tags,size)
    end
end

function _set_periodic(dim,slave_entities,master_entities,affine;atol=nothing)
    caller="API.mesh.set_periodic"
    return _with_model() do current
        parameters=copy(current.curve_params)
        # `GEdge::setMeshMaster` matches the transformed endpoints within
        # Geometry.Tolerance times the characteristic length (CTX::lc); an
        # absolute 1e-12 rejected rotations of curves far from the origin.
        atol===nothing && (atol=OPTIONS["Geometry.Tolerance"]*NATIVE_CONTEXT_LC[])
        if dim==2
            _mesh_query_integer(dim,caller,"dim")
            staged=Model._model_periodic_surface_native_declaration(
                current,slave_entities,master_entities,affine,atol,caller)
            staged.meshing.size_callback=current.meshing.size_callback
            index=_current_slot_index_locked()
            index!=0 && (MODEL_SLOTS[index].model=staged)
            CURRENT[]=staged
        else
            # A slave declared again replaces its relation, as setMeshMaster does.
            set_periodic!(current,dim,slave_entities,master_entities,affine;atol=atol,overwrite=true)
        end
        _link_periodic_mesh_locked!(parameters,caller)
        nothing
    end
end

# Rows that are not a higher-order node: a row is higher-order when it only
# ever occupies a non-corner slot of a cell (rows no cell references stay primary).
function _mesh_primary_node_mask(mesh::MixedMesh)
    corner=falses(nnodes(mesh));higher=falses(nnodes(mesh))
    for block in mesh.blocks
        block isa ElementBlock || continue
        family=msh_spec(block.msh).family
        corners=family===:pnt ? 1 : family===:lin ? 2 : family===:tri ? 3 :
            family===:qua || family===:tet ? 4 : family===:pyr ? 5 :
            family===:pri ? 6 : family===:hex ? 8 : size(block.nodes,1)
        corners=min(corners,size(block.nodes,1))
        @inbounds for column in axes(block.nodes,2),row in axes(block.nodes,1)
            (row<=corners ? corner : higher)[block.nodes[row,column]]=true
        end
    end
    return .!(higher .& .!corner)
end

function _get_periodic_nodes(dim,slave_entity,include_high_order_nodes=false)
    return lock(STATE_LOCK) do
        current=_model_locked()
        include_high_order=_mesh_query_bool(include_high_order_nodes,
            "API.mesh.get_periodic_nodes","include_high_order_nodes")
        if dim==2
            caller="API.mesh.get_periodic_nodes"
            _mesh_query_integer(dim,caller,"dim")
            slave=_mesh_query_integer(slave_entity,caller,"slave_entity")
            if !_model_entity_known(current,2,slave)
                _native_mesh_input_error_locked("Surface $slave does not exist")
                return (master_entity=Int32(0),slave_nodes=UInt64[],
                    master_nodes=UInt64[],affine=Float64[])
            end
            history=get(current.meshing.periodic_uid_history,(2,slave),nothing)
            history===nothing || return Model._model_periodic_uid_query(history,include_high_order)
        end
        cached=LAST_MESH[]
        if cached isa MixedMesh && !isempty(cached.periodic_links) && dim!=2
            # Relations read from a `$Periodic` section: Gmsh returns every
            # node pair of the section together with its affine transform.
            # A relation the model itself declares is answered from the
            # generated mesh further down, where `includeHighOrderNodes`
            # separates the primary pairs from the high-order ones.
            caller="API.mesh.get_periodic_nodes"
            dimension=_mesh_query_integer(dim,caller,"dim")
            slave=_mesh_query_integer(slave_entity,caller,"slave_entity")
            for link in cached.periodic_links
                link.dim==dimension && link.slave_entity==slave || continue
                haskey(current.periodic,(dimension,slave)) && break
                public=_mesh_public_tags(cached)
                return (master_entity=Int32(link.master_entity),
                    slave_nodes=_cache_node_tags(public,link.slave_nodes),
                    master_nodes=_cache_node_tags(public,link.master_nodes),
                    affine=link.affine===nothing ? Float64[] : collect(link.affine))
            end
        end
        if cached===nothing
            caller="API.mesh.get_periodic_nodes"
            dimension=_mesh_query_integer(dim,caller,"dim")
            0<=dimension<=3 || throw(ArgumentError("$caller: dim is out of range"))
            slave=_mesh_query_integer(slave_entity,caller,"slave_entity")
            _model_entity_known(current,dimension,slave) || throw(ArgumentError(
                "$caller: unknown entity ($dimension,$slave)"))
            if dimension==0
                # Vertex relations derive from the dim-1 endpoint graph —
                # upstream reports the vertex's stored master and affine
                # before meshing, with empty node lists.
                relation=Model._model_periodic_point_relation(
                    current,slave,caller)
                return (master_entity=relation===nothing ? Int32(slave) :
                            Int32(relation.master),
                    slave_nodes=UInt64[],master_nodes=UInt64[],
                    affine=relation===nothing || relation.affine===nothing ?
                        Float64[] : collect(relation.affine))
            end
            constraint=get(current.periodic,(dimension,slave),nothing)
            return (master_entity=constraint===nothing ? Int32(slave) : constraint.master_entity,
                slave_nodes=UInt64[],master_nodes=UInt64[],
                affine=constraint===nothing || constraint.affine===nothing ? Float64[] : collect(constraint.affine))
        end
        if (dim==0 || dim==1) && cached isa MixedMesh && !isempty(cached.periodic_links) &&
                _mesh_public_tags(cached)!==nothing
            # A loaded MSH file declares its Point and Curve correspondences
            # in `$Periodic`; no model constraint exists for them.
            caller="API.mesh.get_periodic_nodes"
            slave=_mesh_query_integer(slave_entity,caller,"slave_entity")
            link=nothing
            for candidate in cached.periodic_links
                candidate.dim==dim && candidate.slave_entity==slave || continue
                link=candidate;break
            end
            if link!==nothing && !haskey(current.periodic,(dim,slave))
                _model_entity_known(current,dim,slave) || throw(ArgumentError(
                    "$caller: unknown entity ($dim,$slave)"))
                public=_mesh_public_tags(cached)
                keep=include_high_order ? trues(length(link.slave_nodes)) :
                    let primary=_mesh_primary_node_mask(cached)
                        [primary[a] && primary[b] for (a,b) in zip(link.slave_nodes,link.master_nodes)]
                    end
                return (master_entity=link.master_entity,
                    slave_nodes=_cache_node_tags(public,link.slave_nodes[keep]),
                    master_nodes=_cache_node_tags(public,link.master_nodes[keep]),
                    affine=link.affine===nothing ? Float64[] : collect(link.affine))
            end
        end
        if dim==1 && cached isa MixedMesh && _mesh_public_tags(cached)!==nothing
            caller="API.mesh.get_periodic_nodes"
            dimension=_mesh_query_integer(dim,caller,"dim")
            slave=_mesh_query_integer(slave_entity,caller,"slave_entity")
            _model_entity_known(current,dimension,slave) || throw(ArgumentError(
                "$caller: unknown Curve[$slave]"))
            class=_cached_classification_locked(cached)
            mapping=_dim01_periodic_nodes(current,cached,class,slave,caller;include_high_order)
            return (master_entity=mapping.master_entity,
                slave_nodes=_cache_node_tags(class.public_tags,mapping.slave_nodes),
                master_nodes=_cache_node_tags(class.public_tags,mapping.master_nodes),
                affine=mapping.affine===nothing ? Float64[] : collect(mapping.affine))
        end
        if dim==2 && cached isa MixedMesh
            caller="API.mesh.get_periodic_nodes"
            slave=_mesh_query_integer(slave_entity,caller,"slave_entity")
            _model_entity_known(current,2,slave) || throw(ArgumentError("$caller: unknown Surface[$slave]"))
            for link in cached.periodic_links
                link.dim==2 && link.slave_entity==slave || continue
                public=_mesh_public_tags(cached)
                keep=if include_high_order
                    trues(length(link.slave_nodes))
                else
                    class=_cached_classification_locked(cached)
                    s=_periodic_surface_catalog(cached,class,slave,caller).primary
                    m=_periodic_surface_catalog(cached,class,link.master_entity,caller).primary
                    # A file saved without the Surface's elements gives no
                    # catalog to tell primary from high-order pairs; the
                    # section's pairs are then returned as read, like Gmsh.
                    isempty(s) || isempty(m) ? trues(length(link.slave_nodes)) :
                        [a in s && b in m for (a,b) in zip(link.slave_nodes,link.master_nodes)]
                end
                return (master_entity=link.master_entity,
                    slave_nodes=_cache_node_tags(public,link.slave_nodes[keep]),
                    master_nodes=_cache_node_tags(public,link.master_nodes[keep]),
                    affine=link.affine===nothing ? Float64[] : collect(link.affine))
            end
            constraint=get(current.periodic,(2,slave),nothing)
            return (master_entity=constraint===nothing ? Int32(slave) : constraint.master_entity,
                slave_nodes=UInt64[],master_nodes=UInt64[],
                affine=constraint===nothing || constraint.affine===nothing ? Float64[] : collect(constraint.affine))
        end
        if dim==0
            caller="API.mesh.get_periodic_nodes"
            slave=_mesh_query_integer(slave_entity,caller,"slave_entity")
            _model_entity_known(current,0,slave) || throw(ArgumentError(
                "$caller: unknown Point[$slave]"))
            # Vertex relations derive from the dim-1 endpoint graph (upstream
            # fills `GVertex::mesh_vertices[0]`'s `correspondingVertices` at
            # `Mesh0D` time). A vertex with no periodic endpoint reports
            # itself with empty correspondence; includeHighOrderNodes adds no
            # rows on a vertex, like upstream.
            Model._model_periodic_point_relation(current,slave,caller)===nothing &&
                return (master_entity=Int32(slave),slave_nodes=UInt64[],
                    master_nodes=UInt64[],affine=Float64[])
            mapping=model_periodic_nodes(current,cached,0,slave)
            public=_mesh_public_tags(cached)
            return (master_entity=Int32(mapping.master_entity),
                slave_nodes=_cache_node_tags(public,mapping.slave_nodes),
                master_nodes=_cache_node_tags(public,mapping.master_nodes),
                affine=mapping.affine===nothing ? Float64[] : collect(mapping.affine))
        end
include("APIMeshAttributes.jl")
        let caller="API.mesh.get_periodic_nodes"
            # An entity that is its own mesh master answers `(tag, [], [], [])`
            # in Gmsh, whatever its dimension or element order.
            dimension=_mesh_query_integer(dim,caller,"dim")
            0<=dimension<=3 || throw(ArgumentError("$caller: dim is out of range"))
            slave=_mesh_query_integer(slave_entity,caller,"slave_entity")
            if !haskey(current.periodic,(dimension,slave))
                _model_entity_known(current,dimension,slave) || throw(ArgumentError(
                    "$caller: unknown entity ($dimension,$slave)"))
                return (master_entity=Int32(slave),slave_nodes=UInt64[],
                    master_nodes=UInt64[],affine=Float64[])
            end
        end
        if include_high_order && (_high_order_overlay(cached)!==nothing ||
                any(block->msh_spec(block[1]).order>1,_cache_native_blocks(cached)))
            throw(ArgumentError(
                "API.mesh.get_periodic_nodes: high-order correspondences require actual classified high-order cells"))
        end
        mapping=model_periodic_nodes(current,cached,dim,slave_entity)
        public=_mesh_public_tags(cached)
        return (master_entity=mapping.master_entity,
            slave_nodes=_cache_node_tags(public,mapping.slave_nodes),
            master_nodes=_cache_node_tags(public,mapping.master_nodes),
            affine=mapping.affine===nothing ? Float64[] : collect(mapping.affine))
    end
end

include("APIMixedCache.jl")
include("APIMixedQueries.jl")
include("APILegacyP2Queries.jl")
include("APILegacyP2QualityBounds.jl")
include("APIMixedAdvanced.jl")
# Native multilevel element-dual graph partitioner (the METIS-quality tier)
# plus Hilbert/nested-dissection renumbering helpers. Fronts the simple BFS
# tier through `_partition_elements` / `_gp_options`.
include("APIGraphPartition.jl")
include("APIMixedRefine.jl")
include("APIGenerate01.jl")
include("APICurveInterpolation.jl")
include("APICurveOrder.jl")
include("APICellPlacement.jl")
include("APICellOrder.jl")
include("APICellReference.jl")
include("APICellInverse.jl")
include("APIEntityOrder.jl")
include("APIPointLocation.jl")
include("APICellQuality.jl")
include("APICellPyramidQuality.jl")
include("APICellBezier.jl")
include("APICellSampleQuality.jl")
include("APICellIsotropy.jl")
include("APIInverseGradientError.jl")
include("APIRawQueries.jl")
include("APIGenerate01Geometry.jl")
include("APITaggedMutations.jl")
include("APIGenerationLabels.jl")
include("APIGenerateHigher.jl")
include("APIParallelSurfaces.jl")
include("APIParallelVolumes.jl")
include("APIParallelCurves.jl")
include("APIMetricSurface.jl")
include("APINativeRecombine.jl")
include("APINativeRecombineViews.jl")
include("APINativeViewPartition.jl")
include("APINativeViewWriter.jl")
include("APIModelExport.jl")
include("APIModelImport.jl")
include("APIModelMerge.jl")
include("APIListViewImport.jl")
include("APINativeOptimize.jl")
include("APINativeRelocate3D.jl")
include("APIMeshHomologyNative.jl")

"""Gmsh-style mesh generation, mutation, bulk retrieval, and periodic operations."""
# Per-entity element list across the simplex cache (dim-matched blocks) and
# the entity's discrete/attached record — the input cells for homology.
function _entity_all_elements(m::GeoModel,cached,class,dim::Int,tag::Int)
    out=Tuple{Int32,Vector{UInt64}}[]
    if cached!==nothing && class!==nothing
        for (msh_type,dimension,_,cells,owners) in _cache_catalog(cached,class)
            dimension==dim || continue
            for column in axes(cells,2)
                owners[column]==tag || continue
                push!(out,(msh_type,UInt64.(_cache_node_tags(class.public_tags,
                                                         @view cells[:,column]))))
            end
        end
    end
    record=_model_mesh_record(m,dim,tag)
    if record!==nothing
        for index in eachindex(record.element_types)
            push!(out,(record.element_types[index],
                       copy(record.element_nodes[index])))
        end
    end
    return out
end

function _compute_homology()
    caller="API.mesh.compute_homology"
    return lock(STATE_LOCK) do
        m=_model_locked()
        isempty(m.meshing.homology_requests) && return Tuple{Int,Int}[]
        cached=LAST_MESH[]
        class=cached===nothing ? nothing :
              _cached_classification_locked(cached)
        cells=Dict{Tuple{Int,Int},Vector{Tuple{Int32,Vector{UInt64}}}}()
        if class!==nothing
            for (_,dim,_,_,owners) in _cache_catalog(cached,class)
                for tag in unique(owners)
                    key=(dim,Int(tag))
                    entries=_entity_all_elements(
                        m,cached,class,dim,Int(tag))
                    isempty(entries) || (cells[key]=entries)
                end
            end
            # Dimension-0 entities own nodes, not elements; their cells come
            # from the closure of incident higher-dimensional cells.
        end
        for (edim,etag,record) in _discrete_mesh_records(m)
            key=(edim,etag)
            haskey(cells,key) && continue
            entries=Tuple{Int32,Vector{UInt64}}[]
            for index in eachindex(record.element_types)
                push!(entries,(record.element_types[index],
                               copy(record.element_nodes[index])))
            end
            isempty(entries) || (cells[key]=entries)
        end
        # Chain storage creates actual cells and changes the priority of
        # their vertex owners. Publish both through the same detached plan
        # used by reclassifyNodes so cached queries immediately see them.
        staged=_reclassify_model_copy(m)
        coordinates=_homology_public_coordinates(m,cached,class)
        element_counter_report=Ref{Tuple{UInt64,Bool}}(
            (ELEMENT_TAG_MAX[],ELEMENT_COUNTER_WRAPPED[]))
        output=Tuple{Int,Int}[pair for pair in
            compute_homology!(staged,cells;
                              requests=staged.meshing.homology_requests,
                              coordinates,
                              initial_max_element_tag=ELEMENT_TAG_MAX[],
                              initial_element_counter_wrapped=ELEMENT_COUNTER_WRAPPED[],
                              element_counter_report,
                              error_callback=_native_mesh_input_error_locked)]
        isempty(output) && return output
        plan=_reclassify_nodes_plan(staged,cached,class,caller;
            node_max=NODE_TAG_MAX[],element_max=ELEMENT_TAG_MAX[])
        # Reclassification preserves UID identities; retain the constructor clock.
        plan=merge(plan,(max_element_tag=element_counter_report[][1],
                         element_counter_wrapped=element_counter_report[][2]))
        _commit_tagged_plan_locked!(plan;preserve_visibility=true,reconcile_records=false)
        return output
    end
end

# `getPeriodicKeys` returns one key pair per element-dof incidence: the slave
# node tag, the master node tag it is periodic with, the function-space type
# index of the dof (0 for nodal spaces), and the incidence coordinates.
# Elements added to the entity through the API follow the generated ones.
function _add_record_periodic_keys(answer,m,cached,table,msh,dimension,entity,pairing,flag)
    record=_model_mesh_record(m,dimension,Int(entity))
    record===nothing && return answer
    nodes=reduce(vcat,(record.element_nodes[index] for index in eachindex(record.element_types)
        if record.element_types[index]==msh);init=UInt64[])
    isempty(nodes) && return answer
    partners=Dict(_cache_node_tag(table,slave)=>_cache_node_tag(table,master) for (slave,master) in pairing)
    masters=UInt64[get(partners,node,node) for node in nodes]
    places(tags)=flag ? reduce(vcat,(collect(_mesh_public_node_coords(m,cached,tag)) for tag in tags)) : Float64[]
    types=zeros(Int32,length(nodes))
    added=(types,types,nodes,masters,places(masters),places(nodes))
    return (answer[1],map(vcat,Base.tail(answer),added)...)
end

function _tagged_periodic_keys(m,cached,class,msh,function_space_type,entity,flag,caller)
    space=MeshFunctionSpaces._function_space(function_space_type,caller)
    space.hierarchical && throw(ArgumentError(
        "$caller: periodic hierarchical keys require edge and face correspondence"))
    mapping=_dim01_periodic_nodes(m,cached,class,entity,caller;include_high_order=true)
    pairing=Dict(zip(mapping.slave_nodes,mapping.master_nodes))
    block=_mesh_element_block(cached,msh)
    nodes=Int32[]
    if block!==nothing
        _,cells=block
        owners=get(class.cell_entities,msh,Int32[])
        for column in axes(cells,2)
            owners[column]==entity && append!(nodes,@view cells[:,column])
        end
    end
    keys=_cache_node_tags(class.public_tags,nodes)
    masters=_cache_node_tags(class.public_tags,[get(pairing,node,node) for node in nodes])
    matched=[get(pairing,node,node) for node in nodes]
    coordinates=flag ? vec(cached.coords[:,matched]) : Float64[]
    slave_coordinates=flag ? vec(cached.coords[:,nodes]) : Float64[]
    types=zeros(Int32,length(nodes))
    answer=(Int32(mapping.master_entity),types,copy(types),keys,masters,coordinates,slave_coordinates)
    return _add_record_periodic_keys(answer,m,cached,class.public_tags,msh,1,entity,pairing,flag)
end

# Periodic keys of an entity whose relation was read from a `$Periodic`
# section. As in `gmsh::model::mesh::getPeriodicKeys`, the master coordinates
# are written into the first coordinate array and the entity's own into the
# second, and a node without a partner keeps its own tag.
function _linked_periodic_keys(m,cached,class,msh,entity,link,flag)
    pairing=Dict(zip(link.slave_nodes,link.master_nodes))
    nodes=Int32[]
    block=_mesh_element_block(cached,msh)
    if block!==nothing
        _,cells=block
        owners=get(class.cell_entities,msh,Int32[])
        for column in axes(cells,2)
            owners[column]==entity && append!(nodes,@view cells[:,column])
        end
    end
    matched=Int32[get(pairing,node,node) for node in nodes]
    types=zeros(Int32,length(nodes))
    answer=(Int32(link.master_entity),types,copy(types),
        _cache_node_tags(class.public_tags,nodes),_cache_node_tags(class.public_tags,matched),
        flag ? vec(cached.coords[:,matched]) : Float64[],
        flag ? vec(cached.coords[:,nodes]) : Float64[])
    return _add_record_periodic_keys(answer,m,cached,class.public_tags,msh,Int(link.dim),entity,pairing,flag)
end

function _get_periodic_keys_native_lookup_live(element_type,function_space_type,tag,
                            return_coord=true)
    caller="API.mesh.get_periodic_keys"
    msh_type=_mesh_query_integer(element_type,caller,"elementType")
    spec=try msh_spec(msh_type) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("$caller: unknown elementType $msh_type"))
    end
    function_space_type isa AbstractString || throw(ArgumentError(
        "$caller: functionSpaceType must be a string"))
    entity_tag=_mesh_query_integer(tag,caller,"tag")
    flag=_mesh_query_bool(return_coord,caller,"return_coord")
    dimension=spec.dim
    return lock(STATE_LOCK) do
        m=_model_locked()
        entity_tag<=typemax(Int32) || throw(ArgumentError(
            "$caller: tag is out of range"))
        _model_entity_known(m,dimension,Int(entity_tag)) || throw(ArgumentError(
            "$caller: unknown entity ($dimension,$entity_tag)"))
        constraint=get(m.periodic,(dimension,Int(entity_tag)),nothing)
        cached=LAST_MESH[]
        class=cached===nothing ? nothing :
              _cached_classification_locked(cached)
        link=cached isa MixedMesh ? findfirst(link->link.dim==dimension &&
            link.slave_entity==entity_tag,cached.periodic_links) : nothing
        # Gmsh answers an entity that is its own mesh master before it looks at
        # the function space; only a periodic entity restricts the space.
        constraint===nothing && link===nothing &&
            return Int32(entity_tag),Int32[],Int32[],UInt64[],UInt64[],Float64[],Float64[]
        function_space_type in ("Lagrange","IsoParametric") || throw(ArgumentError(
            "$caller: periodic keys support Lagrange and IsoParametric function spaces"))
        if link!==nothing && class!==nothing
            return _linked_periodic_keys(m,cached,class,msh_type,Int(entity_tag),
                cached.periodic_links[link],flag)
        end
        if dimension==1 && cached isa MixedMesh && class!==nothing && class.public_tags!==nothing
            return _tagged_periodic_keys(m,cached,class,msh_type,function_space_type,
                entity_tag,flag,caller)
        end
        master_tag=constraint===nothing ? Int32(entity_tag) :
                    Int32(constraint.master_entity)
        pairing=Dict{UInt64,UInt64}()
        if constraint!==nothing && cached!==nothing && class!==nothing
            mapping=model_periodic_nodes(m,cached,dimension,Int(entity_tag))
            for (slave_node,master_node) in zip(mapping.slave_nodes,
                                                mapping.master_nodes)
                public=_mesh_public_tags(cached)
                pairing[_cache_node_tag(public,slave_node)]=_cache_node_tag(public,master_node)
            end
        end
        incidences=Vector{UInt64}[]
        if cached!==nothing && class!==nothing
            block=_mesh_element_block(cached,msh_type)
            if block!==nothing
                _,cells=block
                owners=get(class.cell_entities,msh_type,Int32[])
                if !isempty(owners)
                    for column in axes(cells,2)
                        owners[column]==entity_tag || continue
                        push!(incidences,_cache_node_tags(class.public_tags,cells[:,column]))
                    end
                end
            end
        end
        record=_model_mesh_record(m,dimension,Int(entity_tag))
        if record!==nothing
            for index in eachindex(record.element_types)
                record.element_types[index]==msh_type || continue
                push!(incidences,copy(record.element_nodes[index]))
            end
        end
        if constraint!==nothing && !isempty(incidences)
            master_record=_model_mesh_record(m,dimension,Int(master_tag))
            master_nodes=Dict{NTuple{3,Float64},UInt64}()
            if master_record!==nothing
                for column in eachindex(master_record.node_tags)
                    master_nodes[
                        (master_record.node_coords[1,column],
                         master_record.node_coords[2,column],
                         master_record.node_coords[3,column])]=
                        master_record.node_tags[column]
                end
            elseif cached!==nothing && class!==nothing
                for node in eachindex(class.node_entities)
                    class.node_entities[node]!=(dimension,Int32(master_tag)) &&
                        continue
                    master_nodes[(cached.coords[1,node],
                                  cached.coords[2,node],
                                  cached.coords[3,node])]=_cache_node_tag(class.public_tags,node)
                end
            end
            # An orientation-only curve relation has no transform: the
            # parametric pairing from `model_periodic_nodes` is complete and
            # unpaired incidences fall back to identity keys like upstream.
            if constraint.affine!==nothing
                coefficients,translation=_periodic_affine_3x4(
                    constraint.affine)
                for nodes in incidences
                    for node in nodes
                        haskey(pairing,node) && continue
                        value=_mesh_public_node_coords(m,cached,node)
                        value===nothing && continue
                        mapped=_model_affine_point(
                            coefficients,translation,value,caller,Int(node))
                        best=Int32(0);best_distance=Inf
                        for (mc,mtag) in master_nodes
                            distance=sum(k->(mc[k]-mapped[k])^2,1:3)
                            if distance<best_distance
                                best_distance=distance;best=mtag
                            end
                        end
                        paired=best_distance<=max(constraint.atol^2,1e-18) ?
                               best : nothing
                        pairing[node]=paired===nothing ? node : paired
                    end
                end
            end
        end
        total=sum(length(nodes) for nodes in incidences)
        entity_keys=Vector{UInt64}(undef,total)
        master_keys=Vector{UInt64}(undef,total)
        coordinates=Float64[]
        master_coordinates=Float64[]
        flag && sizehint!(coordinates,3*total)
        cursor=0
        for nodes in incidences
            for node in nodes
                cursor+=1
                entity_keys[cursor]=UInt64(node)
                master_keys[cursor]=UInt64(get(pairing,node,node))
                if flag
                    value=_mesh_public_node_coords(m,cached,node)
                    value===nothing && throw(ArgumentError(
                        "$caller: node $node has no coordinates"))
                    append!(coordinates,value)
                    master_value=_mesh_public_node_coords(m,cached,get(pairing,node,node))
                    master_value===nothing && throw(ArgumentError(
                        "$caller: master node has no coordinates"))
                    append!(master_coordinates,master_value)
                end
            end
        end
        type_keys=zeros(Int32,total)
        return Int32(master_tag),type_keys,copy(type_keys),
               entity_keys,master_keys,master_coordinates,coordinates
    end
end

# ---- recombine / split_quadrangles --------------------------------------
#
# Gmsh's `mesh.recombine()` recombines surface triangles into quadrangles on
# every entity flagged through `mesh.set_recombine`; the stored angle is the
# recombination quality angle. `recombine_triangles` produces a `MixedMesh`;
# resulting quadrangles and leftover triangles are stored on the entity's
# discrete record (created on demand for native entities) while the source
# triangles are dropped from the simplex cache or record they came from.

# Collect the (dim=2) triangle elements of `key` across the cache and the
# entity's record. Returns `(tris, sources)` where `tris` are
# `(element_tag, node_tags)` pairs and `sources` identifies where each entry
# came from (`(:cache, column)` or `(:record, index)`).
function _entity_record(m::GeoModel,dim::Int,tag::Int)
    haskey(m.discrete,(dim,tag)) && return m.discrete[(dim,tag)]
    return get(m.meshing.attached,(dim,tag),nothing)
end

function _entity_tri_elements(m::GeoModel,cached,class,dim::Int,tag::Int)
    entries=Tuple{UInt64,Vector{UInt64}}[]
    cache_cols=Int[]
    # The P2 overlay publishes MSH9; its linear skeleton is not MSH2 input.
    if cached isa Mesh && class!==nothing && _high_order_overlay(cached)===nothing
        triangle_offset,_,_=_mesh_element_offsets(cached)
        for column in eachindex(class.tri_entities)
            class.tri_entities[column]==tag || continue
            element=_cache_element_tag(class.public_tags,triangle_offset+column)
            nodes=_cache_node_tags(class.public_tags,cached.tris[:,column])
            push!(cache_cols,column)
            push!(entries,(element,nodes))
        end
    end
    record=_entity_record(m,dim,tag)
    if record!==nothing
        for index in eachindex(record.element_types)
            record.element_types[index]==2 || continue
            push!(entries,(record.element_tags[index],copy(record.element_nodes[index])))
        end
    end
    return entries,cache_cols,record
end

# Global coordinates for public tag-addressed connectivity, including actual
# native overlay rows and records that reference cache-owned nodes.
function _mesh_node_coords(m::GeoModel,cached,tag::Integer)
    if cached!==nothing
        public=_mesh_public_tags(cached)
        overlay=_high_order_overlay(cached)
        count=overlay===nothing ? nnodes(cached) : nnodes(overlay)
        index=public===nothing ? (1<=tag<=count ? Int(tag) : 0) :
            get(public.node_indices,UInt64(tag),0)
        if index!=0
            geometry=index<=nnodes(cached) ? cached : overlay
            geometry===nothing && return nothing
            return ntuple(axis->geometry.coords[axis,index],3)
        end
    end
    record_index=_record_node_index(m)
    haskey(record_index,tag) || return nothing
    record,column=record_index[tag]
    return (record.node_coords[1,column],record.node_coords[2,column],
            record.node_coords[3,column])
end

function _mesh_public_node_coords(model,cached,tag::Integer)
    return _mesh_node_coords(model,cached,tag)
end

# The pinned GFace pair filter uses actual MLine edge identities, not
# carrier ownership alone: an empty embedded curve excludes no pair.
function _recombine_excluded_edges(model,cached,class,dim::Int,tag::Int;
                                   embedded_only::Bool=false)
    curves=Set{Int32}()
    if !embedded_only
        for (bdim,child) in model_boundary(model,[(dim,tag)],false,false,false)
            bdim==1 && push!(curves,Int32(abs(child)))
        end
    end
    for (bdim,child) in get(model.embeds,(dim,tag),Tuple{Int,Int}[])
        bdim==1 && push!(curves,Int32(abs(child)))
    end
    excluded=Set{NTuple{2,UInt64}}()
    if cached isa Mesh && class!==nothing
        for column in axes(cached.segs,2)
            class.seg_entities[column] in curves || continue
            nodes=_cache_node_tags(class.public_tags,@view cached.segs[:,column])
            push!(excluded,minmax(nodes[1],nodes[2]))
        end
    end
    for curve in sort!(collect(curves))
        record=_entity_record(model,1,Int(curve))
        record===nothing && continue
        for index in eachindex(record.element_types)
            Int(msh_spec(record.element_types[index]).dim)==1 || continue
            nodes=record.element_nodes[index]
            length(nodes)>=2 || throw(ArgumentError(
                "API.mesh.recombine: malformed boundary curve element"))
            push!(excluded,minmax(nodes[1],nodes[2]))
        end
    end
    return excluded
end

function _recombine()
    caller="API.mesh.recombine"
    return lock(STATE_LOCK) do
        original=_model_locked()
        cached=LAST_MESH[]
        class=cached===nothing ? nothing : _cached_classification_locked(cached)
        wall=time_ns();cpu=_native_diagnostic_cpu_time()
        skipped=!iszero(OPTIONS["General.AbortOnError"]) && NATIVE_LOOKUP_QUERY_ERRORS[]>0
        plan=_api_native_recombine_plan(original,cached,class,caller;
            options=OPTIONS,initial_max_node_tag=NODE_TAG_MAX[],
            initial_max_element_tag=ELEMENT_TAG_MAX[],
            node_counter_wrapped=NODE_COUNTER_WRAPPED[],
            element_counter_wrapped=ELEMENT_COUNTER_WRAPPED[],
            boundary_layer_context=!isempty(BOUNDARY_LAYER_FIELDS[]),
            skip_recombination=skipped)
        view_plan=_native_recombine_views_plan(plan;
            renumber=!iszero(OPTIONS["Mesh.Renumber"]))
        skipped || _native_diagnostic_emit_locked(:info,"Recombining 2D mesh...")
        if plan!==nothing && get(plan,:publication_required,true)
            _commit_tagged_plan_locked!(plan;preserve_visibility=true,
                element_tag_map=plan.visibility_tag_map,reconcile_records=false)
        end
        if plan!==nothing
            for (kind,message) in get(plan,:native_recombine_events,())
                if kind===:error
                    _native_mesh_input_error_locked(message)
                elseif kind===:fault
                    # Preserve native failure without performing an invalid
                    # memory access or recording a Msg error that did not occur.
                    throw(ErrorException(message))
                else
                    _native_diagnostic_emit_locked(kind,message)
                end
            end
        end
        skipped || _native_diagnostic_recombine_done_locked(wall,cpu;
            empty=!_api_native_recombine_has_surfaces(original,cached))
        _native_recombine_views_publish!(view_plan)
        # Native automatic numbering clears lookup memo even after a skipped
        # raw stage. With numbering disabled, raw recombination keeps it.
        (iszero(OPTIONS["Mesh.Renumber"]) ||
            (plan!==nothing && !get(plan,:native_recombine_finished,true))) ||
            _native_lookup_invalidate_locked!()
        return nothing
    end
end

# Lowest fresh node tag above the dense cache range and every record tag.
function _model_fresh_node_tag(m::GeoModel,cached)
    result=cached===nothing ? 0 : size(cached.coords,2)
    for (_,_,record) in _discrete_mesh_records(m)
        isempty(record.node_tags) ||
            (result=max(result,maximum(record.node_tags)))
    end
    return _native_mesh_next_uid(UInt64(result),"API node allocator")
end

# Corner-angle quality of a quadrangle in [0,1]: 1 for a rectangle, 0 when a
# corner collapses. Each corner scores min(θ, π-θ)·2/π.
function _quad_quality(coords::NTuple{4,NTuple{3,Float64}})
    worst=1.0
    for k in 1:4
        a=coords[mod1(k-1,4)];b=coords[k];c=coords[mod1(k+1,4)]
        u=(a[1]-b[1],a[2]-b[2],a[3]-b[3])
        v=(c[1]-b[1],c[2]-b[2],c[3]-b[3])
        nu=sqrt(u[1]^2+u[2]^2+u[3]^2);nv=sqrt(v[1]^2+v[2]^2+v[3]^2)
        (nu>0 && nv>0) || return 0.0
        cosine=clamp((u[1]*v[1]+u[2]*v[2]+u[3]*v[3])/(nu*nv),-1.0,1.0)
        theta=acos(cosine)
        worst=min(worst,min(theta,pi-theta)*2/pi)
    end
    return worst
end

include("APIQuadSplit.jl")

function _split_quadrangles(quality=1.0,tag=-1)
    caller="API.mesh.split_quadrangles"
    (quality isa Real && !(quality isa Bool) && isfinite(quality)) ||
        throw(ArgumentError("$caller: quality must be a finite real number"))
    limit=Float64(quality)
    tag_value=_mesh_query_integer(tag,caller,"tag")
    return lock(STATE_LOCK) do
        _native_split_quadrangles(limit,tag_value,caller)
    end
end

# ---- session views --------------------------------------------------------
#
# A session view holds named post-processing data: per-element list data in
# the Gmsh layout (coordinates then components per node), homogeneous
# model data, and numeric/string options. `compute_cross_field` fills three
# views (size H, angle Theta, cross directions); the `view` submodule
# manages them.

mutable struct _SessionView
    name::String
    numbers::Dict{String,Float64}
    strings::Dict{String,String}
    list_types::Vector{String}
    list_counts::Dict{String,Int}
    list_data::Dict{String,Vector{Float64}}
    model_data::Dict{Tuple{Int,String},Tuple{Vector{UInt64},Vector{Float64},Int}}
    model_contexts::Dict{Tuple{Int,String},NamedTuple}
    model_kind::Union{Nothing,String}
    model_step_ranges::Vector{_NativeViewStepRange}
    list_time::Vector{Float64}
    list_string_types::Vector{String}
    list_strings::Dict{String,Vector{String}}
    list_string_coords::Dict{String,Vector{Float64}}
    list_string_counts::Dict{String,Int}
    interp::Dict{Int32,Vector{Matrix{Float64}}}
    alias_of::Union{Nothing,_SessionView}
    probe_cache::Any    # see `_ViewProbeCache` in APIViewProbe.jl
end

_SessionView(name,numbers,strings,list_types,list_counts,list_data,model_data,model_contexts,
        model_kind,model_step_ranges,list_time)=
    _SessionView(name,numbers,strings,list_types,list_counts,list_data,model_data,
        model_contexts,model_kind,model_step_ranges,list_time,
        String[],Dict{String,Vector{String}}(),
        Dict{String,Vector{Float64}}(),Dict{String,Int}(),
        Dict{Int32,Vector{Matrix{Float64}}}(),nothing,nothing)

_SessionView(name,numbers,strings,list_types,list_counts,list_data,model_data,model_contexts,
        model_kind,model_step_ranges)=
    _SessionView(name,numbers,strings,list_types,list_counts,list_data,model_data,
        model_contexts,model_kind,model_step_ranges,Float64[])

_SessionView(name,numbers,strings,list_types,list_counts,list_data,model_data,model_contexts)=
    _SessionView(name,numbers,strings,list_types,list_counts,list_data,model_data,
        model_contexts,nothing,_NativeViewStepRange[])

_SessionView(name,numbers,strings,list_types,list_counts,list_data,model_data)=
    _SessionView(name,numbers,strings,list_types,list_counts,list_data,model_data,
        Dict{Tuple{Int,String},NamedTuple}())

_SessionView(name::AbstractString)=_SessionView(
    String(name),Dict{String,Float64}(),Dict{String,String}(),
    String[],Dict{String,Int}(),Dict{String,Vector{Float64}}(),
    Dict{Tuple{Int,String},Tuple{Vector{UInt64},Vector{Float64},Int}}())

# View tags are stable handles. Plugins and GEO also address views by their
# zero-based position in PView::list. Explicit tags need not be increasing,
# and replacing a tag appends a new view after the surviving ones.
struct _ViewStore <: AbstractDict{Int,_SessionView}
    by_tag::Dict{Int,_SessionView}
    order::Vector{Int}
end
Base.length(store::_ViewStore)=length(store.order)
Base.haskey(store::_ViewStore,tag)=haskey(store.by_tag,tag)
Base.get(store::_ViewStore,tag,default)=get(store.by_tag,tag,default)
Base.getindex(store::_ViewStore,tag)=store.by_tag[tag]
Base.copy(store::_ViewStore)=_ViewStore(copy(store.by_tag),copy(store.order))
function Base.iterate(store::_ViewStore,i=1)
    i>length(store.order) && return nothing
    tag=store.order[i]
    return tag=>store.by_tag[tag],i+1
end
function Base.delete!(store::_ViewStore,tag)
    if haskey(store.by_tag,tag)
        deleteat!(store.order,findfirst(==(tag),store.order))
        delete!(store.by_tag,tag)
    end
    return store
end
function Base.setindex!(store::_ViewStore,view::_SessionView,tag::Integer)
    delete!(store,tag)
    store.by_tag[tag]=view
    push!(store.order,tag)
    return store
end
function Base.empty!(store::_ViewStore)
    empty!(store.by_tag)
    empty!(store.order)
    return store
end
const SESSION_VIEWS = _ViewStore(Dict{Int,_SessionView}(),Int[])
# PView::_globalTag: the next view tag is VIEW_TAG_MAX[]+1. A fresh process
# starts at 1; gmsh.finalize and gmsh.clear (DeleteAllModelsAndViews) set it
# to 0, and gmsh.initialize leaves it alone, so a script that runs
# initialize/finalize twice numbers its views from 0 the second time.
const VIEW_TAG_MAX = Ref(0)
include("APIViewTime.jl")
include("APIViewOptions.jl")
include("APIHighOrderOptimize.jl")

function _fresh_view_tag()
    VIEW_TAG_MAX[]<typemax(Int32) || throw(ArgumentError("view tag is out of range"))
    return VIEW_TAG_MAX[]+=1
end

function _register_view!(view,requested,caller)
    # Views belong to the session: a task whose session another task reset
    # must not add one to the other session.
    _session_generation_check_locked(caller)
    requested<=typemax(Int32) || throw(ArgumentError("$caller: tag is out of range"))
    tag=requested<0 ? _fresh_view_tag() : Int(requested)
    if haskey(SESSION_VIEWS,tag)
        _native_diagnostic_emit_locked(:info,"Removing existing View (tag = $tag)")
    end
    SESSION_VIEWS[tag]=view
    # An explicitly requested tag consumes a counter value even when the
    # next automatic tag already exceeds it (Gmsh 4.15.2 PView::_init).
    requested>=0 && (VIEW_TAG_MAX[]=max(VIEW_TAG_MAX[]+1,tag))
    return tag
end

function _view_add(name,tag=-1)
    caller="API.view.add"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    value=_mesh_query_integer(tag,caller,"tag")
    return lock(STATE_LOCK) do
        return _register_view!(_SessionView(name),value,caller)
    end
end

function _session_view(tag,caller::AbstractString)
    _session_generation_check_locked(caller)
    value=_mesh_query_integer(tag,caller,"tag")
    view=get(SESSION_VIEWS,Int(value),nothing)
    view===nothing && throw(ArgumentError(
        "$caller: unknown view tag $value"))
    return view
end

# An alias shares its reference view's data (list/model payloads, physical
# time, string lists and interpolation matrices). `alias_of` holds the
# canonical data owner directly, so removing the source view leaves the
# shared data reachable through every remaining alias. Alias-of-alias
# creation stores the resolved owner, keeping the chain one level deep.
function _view_data_owner(view::_SessionView)
    while view.alias_of!==nothing;view=view.alias_of;end
    return view
end

# `Delete Empty Views` removes session views with no actual list, model or
# string records. Options, physical times and interpolation matrices alone do
# not make a view nonempty, matching the parsed `PosView` contract.
function _view_data_empty(view::_SessionView)
    owner=_view_data_owner(view)
    any(>(0),values(owner.list_counts)) && return false
    any(entries->!isempty(entries),values(owner.list_data)) && return false
    isempty(owner.model_data) || return false
    any(>(0),values(owner.list_string_counts)) && return false
    any(entries->!isempty(entries),values(owner.list_strings)) && return false
    any(entries->!isempty(entries),values(owner.list_string_coords)) && return false
    return true
end

function _session_view_data(tag,caller::AbstractString)
    return _view_data_owner(_session_view(tag,caller))
end

function _view_remove(tag)
    lock(STATE_LOCK) do
        view=_session_view(tag,"API.view.remove")
        delete!(SESSION_VIEWS,Int(tag))
        return nothing
    end
end

function _view_get_index(tag)
    value=_mesh_query_integer(tag,"API.view.get_index","tag")
    return lock(STATE_LOCK) do
        index=findfirst(==(Int(value)),SESSION_VIEWS.order)
        index===nothing && return Int32(-1)
        return Int32(index-1)
    end
end

_view_get_tags()=lock(STATE_LOCK) do
    Int32.(SESSION_VIEWS.order)
end

# The alias shares the reference view's data; its own name and options start
# from the reference view's (name) or defaults/copies (numbers and strings,
# depending on `copyOptions`). An explicit positive tag replaces the view
# already registered under it, matching upstream `view.addAlias`.
function _view_add_alias(ref_tag,copy_options=false,tag=-1)
    caller="API.view.add_alias"
    copy_options_value=_mesh_query_bool(copy_options,caller,"copyOptions")
    value=_mesh_query_integer(tag,caller,"tag")
    return lock(STATE_LOCK) do
        source=_session_view(ref_tag,caller)
        view=_SessionView(source.name)
        view.alias_of=_view_data_owner(source)
        if copy_options_value
            view.numbers=copy(source.numbers)
            view.strings=copy(source.strings)
        end
        return _register_view!(view,value,caller)
    end
end

function _view_add_list_data(tag,data_type,num_ele,data)
    caller="API.view.add_list_data"
    data_type isa AbstractString || throw(ArgumentError(
        "$caller: dataType must be a string"))
    count=_mesh_query_integer(num_ele,caller,"numEle")
    count<0 && throw(ArgumentError("$caller: numEle must be non-negative"))
    (data isa AbstractVector || data isa Tuple) || throw(ArgumentError(
        "$caller: data must be a vector"))
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        values=Vector{Float64}(undef,length(data))
        for (i,value) in enumerate(data)
            values[i]=_mesh_query_coordinate(value,caller,"data entry")
        end
        type_key=String(data_type)
        reset_model=view.model_kind!==nothing
        time_plan=_view_list_time_plan(view,type_key,Int(count),values;reset_model)
        model_data=reset_model ? empty(view.model_data) : view.model_data
        model_contexts=reset_model ? empty(view.model_contexts) : view.model_contexts
        model_ranges=reset_model ? _NativeViewStepRange[] : view.model_step_ranges
        # Both the incoming payload and replacement storage are prepared before
        # removing any actual held model binding.
        view.list_types=time_plan.types
        view.list_counts=time_plan.counts
        view.list_data=time_plan.data
        view.list_time=time_plan.time
        time_plan.steps===nothing || (view.numbers["NbTimeStep"]=Float64(time_plan.steps))
        view.model_data=model_data;view.model_contexts=model_contexts
        view.model_step_ranges=model_ranges
        reset_model && (view.model_kind=nothing)
        return nothing
    end
end

function _view_get_list_data(tag,return_adaptive=false;with_counts=false)
    caller="API.view.get_list_data"
    _mesh_query_bool(return_adaptive,caller,"returnAdaptive")
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        if view.model_kind!==nothing
            message="View with tag $(Int(tag)) does not contain list data"
            NATIVE_LOOKUP_QUERY_ERRORS[]+=1;NATIVE_MSG_LAST_ERROR[]=message
            _native_diagnostic_emit_locked(:error,message)
            throw(ArgumentError(message))
        end
        types=copy(view.list_types)
        with_counts && filter!(key->view.list_counts[key]>0,types)
        data=[copy(view.list_data[type_key]) for type_key in types]
        with_counts && return types,Int32[view.list_counts[key] for key in types],data
        return types,data
    end
end

function _view_add_model_data(tag,step,model_name,data_type,tags,data,
                              time=0.0,num_components=-1,partition=0)
    caller="API.view.add_model_data"
    data_type isa AbstractString || throw(ArgumentError(
        "$caller: dataType must be a string"))
    model_name isa AbstractString || throw(ArgumentError(
        "$caller: modelName must be a string"))
    step_value=_mesh_query_integer(step,caller,"step")
    _mesh_query_coordinate(time,caller,"time")
    (tags isa AbstractVector || tags isa Tuple) || throw(ArgumentError(
        "$caller: tags must be a vector"))
    (data isa AbstractVector || data isa Tuple) || throw(ArgumentError(
        "$caller: data must be a vector"))
    nested=!isempty(data) && all(row->row isa AbstractVector || row isa Tuple,data)
    length(tags)>0 && (nested ? length(data)==length(tags) : length(data)%length(tags)==0) ||
        throw(ArgumentError("$caller: data rows must align with tags"))
    components=_mesh_query_integer(num_components,caller,"numComponents")
    partition_value=_mesh_query_integer(partition,caller,"partition")
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        entity_tags=Vector{UInt64}(undef,length(tags))
        for (i,value) in enumerate(tags)
            entity_tags[i]=_mesh_query_uid(value,caller,"tags entry")
        end
        flat=nested ? [value for row in data for value in row] : data
        counts=nested ? Int32[length(row) for row in data] :
            fill(Int32(length(data)÷length(tags)),length(tags))
        row_components=_native_view_default_components(String(data_type),components,first(counts))
        values=Vector{Float64}(undef,length(flat))
        for (i,value) in enumerate(flat)
            values[i]=_mesh_query_coordinate(value,caller,"data entry")
        end
        key=(Int(step_value),String(data_type))
        slot=_native_view_model_slot(String(model_name))
        initial=_native_view_model_count(slot,String(data_type))
        if slot===nothing
            message="Unknown model '$(String(model_name))'"
            NATIVE_LOOKUP_QUERY_ERRORS[]+=1
            NATIVE_MSG_LAST_ERROR[]=message
            _native_diagnostic_emit_locked(:error,message)
            throw(ArgumentError(message))
        end
        storage=_native_view_storage(view,String(data_type),slot,Int(step_value),Int(row_components))
        range=_native_view_step_range(storage.ranges,Int(step_value))
        previous=get(storage.contexts,key,nothing)
        partitions=_native_view_partition_plan(previous===nothing ? Set{Int}() : get(previous,:partitions,Set{Int}()),
            Int(partition_value);reset=false)
        old_extent=previous===nothing ? UInt64(0) : previous.extent
        extent=_native_model_view_extent(entity_tags,initial;previous=old_extent)
        old_tags,old_values=previous===nothing ? (UInt64[],Float64[]) : storage.data[key][1:2]
        old_counts=previous===nothing ? Int32[] : previous.counts
        merged=_native_view_merge_rows(old_tags,old_counts,old_values,entity_tags,counts,values;
            one_node_width=String(data_type)=="ElementNodeData" && row_components>0 ? Int(row_components) : nothing)
        warning=String(data_type)=="ElementNodeData" ?
            _native_view_nodal_row_warning(slot,old_tags,entity_tags,counts,Int(row_components)) : nothing
        storage.data[key]=(merged.tags,merged.values,Int(row_components))
        interpolation=_native_view_interpolation_history(storage.contexts)
        interpolation===nothing && (interpolation=_native_view_interpolation_types(view,range.model_slot))
        storage.contexts[key]=(model_slot=range.model_slot,time=Float64(time),counts=merged.counts,extent=extent,partitions=partitions,interpolation_msh=interpolation)
        list_types=String[];list_counts=empty(view.list_counts)
        list_data=empty(view.list_data);list_time=Float64[]
        view.model_data=storage.data
        view.model_contexts=storage.contexts
        view.model_step_ranges=storage.ranges
        view.model_kind=String(data_type)
        view.list_types=list_types;view.list_counts=list_counts
        view.list_data=list_data;view.list_time=list_time
        empty!(view.list_string_types);empty!(view.list_strings)
        empty!(view.list_string_coords);empty!(view.list_string_counts)
        storage.reset && _native_diagnostic_emit_locked(:warning,"Changing type of view to '$(String(data_type))'")
        warning===nothing || _native_diagnostic_emit_locked(:warning,warning)
        return nothing
    end
end

function _view_get_model_data(tag,step)
    caller="API.view.get_model_data"
    step_value=_mesh_query_integer(step,caller,"step")
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        types=String[]
        tags=UInt64[]
        data=Float64[]
        for ((s,data_type),(entity_tags,values,_)) in
                sort!(collect(view.model_data);by=first)
            s==step_value || continue
            push!(types,data_type)
            append!(tags,entity_tags)
            append!(data,values)
        end
        if isempty(types)
            if view.model_kind!==nothing &&
                    _native_view_step_range(view.model_step_ranges,Int(step_value))!==nothing
                push!(types,view.model_kind)
            else
                message="View with tag $(Int(tag)) does not contain model data for step $(Int(step_value))"
                NATIVE_LOOKUP_QUERY_ERRORS[]+=1
                NATIVE_MSG_LAST_ERROR[]=message
                _native_diagnostic_emit_locked(:error,message)
                throw(ArgumentError(message))
            end
        end
        return types,tags,data
    end
end

function _view_get_model_data_full(tag,step;homogeneous=false)
    caller="API.view.get_model_data_full"
    step_value=_mesh_query_integer(step,caller,"step")
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        key=(Int(step_value),view.model_kind)
        if !haskey(view.model_data,key)
            range=_native_view_step_range(view.model_step_ranges,Int(step_value))
            if range===nothing || view.model_kind===nothing
                # Use the same diagnostic as the flat accessor for a missing step.
                _view_get_model_data(tag,step)
            end
            empty_data=homogeneous ? Float64[] : Vector{Float64}[]
            return (view.model_kind,UInt64[],empty_data,0.0,range.components)
        end
        tags,values,components=view.model_data[key]
        context=get(view.model_contexts,key,nothing)
        time=context===nothing ? 0.0 : Float64(context.time)
        counts=context===nothing ? fill(components,length(tags)) : context.counts
        if homogeneous
            # Mixed ElementNodeData rows are zero-padded to the longest row.
            width=maximum(counts;init=0)
            n=Base.checked_mul(Int(width),length(tags))
            if n==length(values)
                flat=copy(values)
            else
                flat=zeros(Float64,n)
                offset=1
                for index in eachindex(tags)
                    count=Int(counts[index])
                    copyto!(flat,1+(index-1)*width,values,offset,count)
                    offset+=count
                end
            end
            return (key[2],copy(tags),flat,time,Int(components))
        end
        data=Vector{Vector{Float64}}(undef,length(tags));offset=0
        for index in eachindex(tags)
            width=Int(counts[index])
            data[index]=values[offset+1:offset+width];offset+=width
        end
        return (key[2],copy(tags),data,time,Int(components))
    end
end

function _view_set_number(tag,name,value)
    caller="API.view.set_number"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    numeric=_mesh_query_coordinate(value,caller,"value")
    return lock(STATE_LOCK) do
        view=_session_view(tag,caller)
        return _view_set_option_number!(view,String(name),numeric,caller)
    end
end

function _view_get_number(tag,name)
    caller="API.view.get_number"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    return lock(STATE_LOCK) do
        _view_option_number(_session_view(tag,caller),String(name),caller)
    end
end

# `setColor`/`getColor` store upstream's packed `A<<24|B<<16|G<<8|R` word
# (little-endian host layout) in the same numeric option table — upstream
# routes through GmshSetOption("View", name, packed, index) too.
function _view_set_color(tag,name,r,g,b,a=255)
    caller="API.view.set_color"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    rgba=(_mesh_query_integer(r,caller,"r"),_mesh_query_integer(g,caller,"g"),
        _mesh_query_integer(b,caller,"b"),_mesh_query_integer(a,caller,"a"))
    all(c->0<=c<=255,rgba) || throw(ArgumentError(
        "$caller: color components must be in [0, 255]"))
    return lock(STATE_LOCK) do
        view=_session_view(tag,caller)
        view.numbers["Color."*_view_color_name(name)]=_view_packed_color(rgba...)
        return nothing
    end
end

function _view_get_color(tag,name)
    caller="API.view.get_color"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    return lock(STATE_LOCK) do
        _view_option_color(_session_view(tag,caller),String(name))
    end
end

function _view_set_string(tag,name,value)
    caller="API.view.set_string"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    value isa AbstractString || throw(ArgumentError(
        "$caller: value must be a string"))
    return lock(STATE_LOCK) do
        view=_session_view(tag,caller)
        if name=="Name"
            view.name=String(value)
        else
            view.strings[String(name)]=String(value)
        end
        return nothing
    end
end

function _view_get_string(tag,name)
    caller="API.view.get_string"
    name isa AbstractString || throw(ArgumentError(
        "$caller: name must be a string"))
    return lock(STATE_LOCK) do
        _view_option_string(_session_view(tag,caller),String(name))
    end
end

# `addListDataString` stores per-element label strings plus a 3-D
# anchor coordinate each — the parser-side counterpart of
# `ViewDataListString` blocks. Each `dataType` block keeps its element
# count so `getListDataStrings` can select by `numEle`.
function _view_add_list_data_string(tag,data_type,data,coord,num_ele=-1)
    caller="API.view.add_list_data_string"
    data_type isa AbstractString || throw(ArgumentError(
        "$caller: dataType must be a string"))
    (data isa AbstractVector || data isa Tuple) || throw(ArgumentError(
        "$caller: data must be a vector"))
    all(x->x isa AbstractString,data) || throw(ArgumentError(
        "$caller: data must contain only strings"))
    (coord isa AbstractVector || coord isa Tuple) || throw(ArgumentError(
        "$caller: coord must be a vector"))
    ne=_mesh_query_integer(num_ele,caller,"numEle")
    ne<0 && (ne=length(data))
    ne==length(data) || throw(ArgumentError(
        "$caller: numEle must match the number of data strings"))
    length(coord)==3*ne || throw(ArgumentError(
        "$caller: coord must hold 3 coordinates per element"))
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        coords=Vector{Float64}(undef,length(coord))
        for (i,value) in enumerate(coord)
            coords[i]=_mesh_query_coordinate(value,caller,"coord entry")
        end
        key=String(data_type)
        key in view.list_string_types ||
            push!(view.list_string_types,key)
        view.list_strings[key]=String[x for x in data]
        view.list_string_coords[key]=coords
        view.list_string_counts[key]=Int(ne)
        return nothing
    end
end

function _view_get_list_data_strings(tag,num_ele,dim=-1,return_coord=false)
    caller="API.view.get_list_data_strings"
    ne=_mesh_query_integer(num_ele,caller,"numEle")
    _mesh_query_integer(dim,caller,"dim")
    _mesh_query_bool(return_coord,caller,"returnCoord")
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        for key in view.list_string_types
            view.list_string_counts[key]==ne || continue
            strings=copy(view.list_strings[key])
            return_coord || return [key],strings
            return [key],strings,copy(view.list_string_coords[key])
        end
        message="$caller: no string list data with $ne elements"
        NATIVE_LOOKUP_QUERY_ERRORS[]+=1;NATIVE_MSG_LAST_ERROR[]=message
        _native_diagnostic_emit_locked(:error,message)
        throw(ArgumentError(message))
    end
end

# SDK text records have one anchor for every sequence of time-step strings.
# Store the same T2/T3 layout used by the POS reader and writer. The existing
# API.view.add_list_data_string endpoint instead replaces a whole label block.
function _view_append_text(tag,coord,data,style)
    caller="gmsh.view.addListDataString"
    (coord isa AbstractVector || coord isa Tuple) && length(coord) in (2,3) ||
        throw(ArgumentError("$caller: expected two or three coordinates"))
    for entries in (data,style)
        (entries isa AbstractVector || entries isa Tuple) &&
            all(s->s isa AbstractString && !occursin('\0',s),entries) ||
            throw(ArgumentError("$caller: data and style must be lists of strings"))
    end
    isempty(data) && throw(ArgumentError("$caller: expected at least one string"))
    iseven(length(style)) || throw(ArgumentError("Number of string style attributes should be even"))
    xyz=Float64[_mesh_query_coordinate(x,caller,"coord") for x in coord]
    key=length(xyz)==2 ? "T2" : "T3"
    length(xyz)==2 && push!(xyz,0.0)
    fontsize=isempty(style) ? 0 : 15
    font=align=0
    for i in 1:2:length(style)
        name,value=style[i],style[i+1]
        if name=="FontSize"
            fontsize=something(tryparse(Int,value),0)
        elseif name=="Font"
            font=something(findfirst(==(value),IO._GEO_FONT_NAMES),5)-1
        elseif name=="Align"
            align=get(IO._GEO_FONT_ALIGNS,value,0)
        end
    end
    push!(xyz,Float64((align<<16)|(font<<8)|fontsize))
    text=join(data,'\0')
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        if view.model_kind!==nothing
            empty!(view.model_data);empty!(view.model_contexts)
            empty!(view.model_step_ranges);view.model_kind=nothing
            view.numbers["NbTimeStep"]=0.0
        end
        count=get(view.list_string_counts,key,0)
        if !haskey(view.list_strings,key)
            push!(view.list_string_types,key)
            view.list_strings[key]=String[]
            view.list_string_coords[key]=Float64[]
        end
        coords=view.list_string_coords[key]
        if count>0 && length(coords)==3count
            # Legacy label blocks omit the style slot.
            resize!(coords,4count)
            for i in count:-1:1
                copyto!(coords,4i-3,coords,3i-2,3)
                coords[4i]=0.0
            end
        end
        push!(view.list_strings[key],text)
        append!(coords,xyz)
        view.list_string_counts[key]=count+1
        return nothing
    end
end

function _view_get_text(tag,dim)
    caller="gmsh.view.getListDataStrings"
    d=_mesh_query_integer(dim,caller,"dim")
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        key="T$d"
        count=get(view.list_string_counts,key,0)
        d in (2,3) && count>0 || return (Float64[],String[],String[])
        # Gmsh 4.15.2 exports the first anchor once per step, then the
        # labels of every record in record-major order. Styles are empty.
        steps=max(1,_view_data_steps(view))
        coords=repeat(view.list_string_coords[key][1:d],steps)
        data=String[]
        for text in view.list_strings[key]
            labels=split(text,'\0')
            for step in 1:steps
                push!(data,labels[step<=length(labels) ? step : 1])
            end
        end
        return coords,data,fill("",length(data))
    end
end

# `copyOptions` replicates the numeric/string option tables (and the
# view name is deliberately not copied — upstream options exclude the
# display name binding).
function _view_copy_options(ref_tag,tag)
    caller="API.view.copy_options"
    return lock(STATE_LOCK) do
        source=_session_view(ref_tag,caller)
        target=_session_view(tag,caller)
        target.numbers=copy(source.numbers)
        target.strings=copy(source.strings)
        return nothing
    end
end

# Per-window visibility is stored as a numbered option row; headless
# sessions accept and retain it without a GUI.
function _view_set_visibility_per_window(tag,value,window_index=0)
    caller="API.view.set_visibility_per_window"
    v=_mesh_query_coordinate(value,caller,"value")
    w=_mesh_query_integer(window_index,caller,"windowIndex")
    return lock(STATE_LOCK) do
        view=_session_view(tag,caller)
        view.numbers["VisibilityPerWindow:$w"]=v
        return nothing
    end
end

# Homogeneous model data is the flat-row variant of `addModelData` —
# the storage is identical, only the argument contract differs.
function _view_add_homogeneous_model_data(tag,step,model_name,data_type,
                                        tags,data,time=0.0,
                                        num_components=-1,partition=0)
    _view_add_model_data(tag,step,model_name,data_type,tags,data,time,
                         num_components,partition)
end

function _view_get_homogeneous_model_data(tag,step,model_name)
    caller="API.view.get_homogeneous_model_data"
    model_name isa AbstractString || throw(ArgumentError(
        "$caller: modelName must be a string"))
    step_value=_mesh_query_integer(step,caller,"step")
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        slot=_native_view_model_slot(String(model_name))
        slot===nothing && throw(ArgumentError(
            "$caller: Unknown model '$(String(model_name))'"))
        types=String[]; tags=UInt64[]; data=Float64[]
        for ((s,data_type),(entity_tags,values,_)) in
                sort!(collect(view.model_data);by=first)
            s==step_value || continue
            ctx=get(view.model_contexts,(s,data_type),nothing)
            ctx===nothing || get(ctx,:model_slot,nothing)===slot ||
                continue
            push!(types,data_type)
            append!(tags,entity_tags)
            append!(data,values)
        end
        isempty(types) && throw(ArgumentError(
            "$caller: view $tag holds no model data for step " *
            "$step_value on model '$model_name'"))
        return types,tags,data
    end
end

include("APIViewProbe.jl")

# ---- view combine / interpolation matrices --------------------------------
#
# `combine` groups session views (`all`, only `Visible` ones, or those sharing
# a name), merges each group of two or more into one new view and optionally
# removes the originals — matching upstream `view.combine`. Merging space
# ("elements") concatenates the element lists of list-based views; merging
# time ("steps") reuses the first view's element geometry and concatenates
# every contributing view's value payload, so the combined view holds the sum
# of the time steps. Model-based views only support the time merge: each
# populated step is renumbered to the next contiguous index.
#
# Per-group failures are reported like the corresponding upstream
# Msg::Error diagnostics: an error event is emitted and the group is skipped,
# leaving the group's views untouched (in particular never removed).

# True when the view owns no element payload and no string data (upstream
# `PViewData::empty`).
_view_list_is_empty(view::_SessionView)=
    all(iszero,values(view.list_counts)) &&
    all(isempty,values(view.list_strings))

function _view_combine_error(message::AbstractString)
    NATIVE_LOOKUP_QUERY_ERRORS[]+=1;NATIVE_MSG_LAST_ERROR[]=message
    _native_diagnostic_emit_locked(:error,message)
    return nothing
end

# Public type order for merged list payloads; types outside the canonical POS
# record table follow in first-seen order.
function _view_combined_types(owners;reference_only=false)
    sources=reference_only ? owners[1:1] : owners
    seen=Set{String}();types=String[]
    for type_key in _LIST_IMPORT_TYPE_ORDER
        any(owner->type_key in owner.list_types,sources) || continue
        push!(seen,type_key);push!(types,type_key)
    end
    for owner in sources,type_key in owner.list_types
        type_key in seen && continue
        push!(seen,type_key);push!(types,type_key)
    end
    return types
end

# combineSpace: concatenate element blocks across views. All non-empty views
# must declare the same number of time steps; the physical-time table of the
# first view is kept.
function _view_combine_list_space(owners,label)
    reference=first(owners)
    steps=_view_data_steps(reference)
    for owner in owners[2:end]
        _view_list_is_empty(owner) && continue
        _view_data_steps(owner)==steps && continue
        return _view_combine_error(
            "Cannot combine views having different number of time steps")
    end
    view=_SessionView(label*"_Combine")
    for type_key in _view_combined_types(owners)
        count=0;data=Float64[]
        for owner in owners
            count+=get(owner.list_counts,type_key,0)
            append!(data,get(owner.list_data,type_key,Float64[]))
        end
        push!(view.list_types,type_key)
        view.list_counts[type_key]=count
        view.list_data[type_key]=data
    end
    view.list_time=copy(reference.list_time)
    for owner in owners,type_key in owner.list_string_types
        if !(type_key in view.list_string_types)
            push!(view.list_string_types,type_key)
            view.list_strings[type_key]=String[]
            view.list_string_coords[type_key]=Float64[]
            view.list_string_counts[type_key]=0
        end
        append!(view.list_strings[type_key],owner.list_strings[type_key])
        append!(view.list_string_coords[type_key],owner.list_string_coords[type_key])
        view.list_string_counts[type_key]+=owner.list_string_counts[type_key]
    end
    for owner in owners,(code,matrices) in owner.interp
        haskey(view.interp,code) ||
            (view.interp[code]=[copy(matrix) for matrix in matrices])
    end
    return view
end

# combineTime: keep the first view's element geometry and append every
# contributing view's per-element value payload — the combined view's step
# count is the sum of the contributing steps. A view only contributes to a
# type when its element count matches the reference's. Each step keeps the time
# of its view; Gmsh 4.15.2 also lists the times of views that contribute
# nothing, which gives the later steps the time of another view.
function _view_combine_list_time(owners,label)
    reference=first(owners)
    view=_SessionView(label*"_Combine")
    times(sources)=Float64[_view_time_at(owner,step) for owner in sources
                           for step in 0:_view_data_steps(owner)-1]
    time=nothing
    for type_key in _view_combined_types(owners;reference_only=true)
        layout=get(Post._POS_RECORD_TYPES,type_key,nothing)
        layout===nothing && return _view_combine_error(
            "Cannot combine list data of unknown element type '$type_key'")
        _,nodes,_=layout
        count=get(reference.list_counts,type_key,0)
        reference_data=reference.list_data[type_key]
        count>0 && length(reference_data)%count!=0 && return _view_combine_error(
            "Cannot combine views: list data do not align with numEle")
        reference_width=count>0 ? div(length(reference_data),count) : 0
        data=Float64[]
        sources=count>0 ? filter(owner->get(owner.list_counts,type_key,0)==count,owners) : ()
        for element in 0:count-1
            base=element*reference_width
            append!(data,@view(reference_data[base+1:base+3nodes]))
            for owner in sources
                owner_data=owner.list_data[type_key]
                length(owner_data)%count==0 || return _view_combine_error(
                    "Cannot combine views: list data do not align with numEle")
                owner_width=div(length(owner_data),count)
                owner_base=element*owner_width
                tail=owner_base+3nodes+1
                append!(data,@view(owner_data[tail:owner_base+owner_width]))
            end
        end
        push!(view.list_types,type_key)
        view.list_counts[type_key]=count
        view.list_data[type_key]=data
        if count>0 # the type with the fewest steps determines those of the view
            type_time=times(sources)
            (time===nothing || length(type_time)<length(time)) && (time=type_time)
        end
    end
    for type_key in reference.list_string_types
        count0=reference.list_string_counts[type_key]
        sources=filter(owner->get(owner.list_string_counts,type_key,0)==count0,owners)
        push!(view.list_string_types,type_key)
        view.list_string_coords[type_key]=copy(reference.list_string_coords[type_key])
        view.list_string_counts[type_key]=count0
        view.list_strings[type_key]=String[
            join((owner.list_strings[type_key][index] for owner in sources),'\0')
            for index in 1:count0]
        time===nothing && (time=times(sources))
    end
    # Equal times mean, as in Gmsh, that the views had none: use the step index.
    time===nothing || length(time)>1 && allequal(time) || (view.list_time=time)
    for (code,matrices) in reference.interp
        view.interp[code]=[copy(matrix) for matrix in matrices]
    end
    return view
end

# Model-data combineTime: deep-copy every populated (step, kind) payload into
# contiguous steps. Each copied step keeps its own model slot in a dedicated
# step range, so multi-mesh combinations remain addressable.
function _view_combine_model_time(owners,label)
    reference=first(owners)
    all(owner->owner.model_kind==reference.model_kind,owners) || return _view_combine_error(
        "Cannot combine views with different types of model data")
    view=_SessionView(label*"_Combine")
    view.model_kind=reference.model_kind
    step=0
    for owner in owners
        for key in sort!(collect(keys(owner.model_data));by=first)
            tags,values,components=owner.model_data[key]
            target=(step,key[2])
            view.model_data[target]=(copy(tags),copy(values),components)
            context=owner.model_contexts[key]
            view.model_contexts[target]=context
            push!(view.model_step_ranges,_NativeViewStepRange(step,step,
                get(context,:model_slot,nothing),components))
            step+=1
        end
    end
    for (code,matrices) in reference.interp
        view.interp[code]=[copy(matrix) for matrix in matrices]
    end
    return view
end

function _view_combine(what,how,remove=true,copy_options=true)
    caller="API.view.combine"
    what isa AbstractString || throw(ArgumentError(
        "$caller: what must be a string"))
    how isa AbstractString || throw(ArgumentError(
        "$caller: how must be a string"))
    what_value=String(what);how_value=String(how)
    what_value in ("elements","steps") || throw(ArgumentError(
        "$caller: what must be \"elements\" or \"steps\""))
    how_value in ("all","visible","name") || throw(ArgumentError(
        "$caller: how must be \"all\", \"visible\" or \"name\""))
    remove_value=_mesh_query_bool(remove,caller,"remove")
    copy_options_value=_mesh_query_bool(copy_options,caller,"copyOptions")
    return lock(STATE_LOCK) do
        labels=String[];groups=Dict{String,Vector{Int}}()
        for tag in SESSION_VIEWS.order
            view=SESSION_VIEWS[tag]
            how_value=="visible" &&
                iszero(get(view.numbers,"Visible",1.0)) && continue
            label=how_value=="name" ? view.name :
                  how_value=="all" ? "all" : "visible"
            if haskey(groups,label)
                push!(groups[label],tag)
            else
                groups[label]=[tag];push!(labels,label)
            end
        end
        for label in labels
            tags=groups[label]
            length(tags)>=2 || continue
            owners=[_view_data_owner(SESSION_VIEWS[tag]) for tag in tags]
            model_based=[owner.model_kind!==nothing for owner in owners]
            merged=nothing
            if all(model_based)
                if what_value=="steps"
                    merged=_view_combine_model_time(owners,label)
                else
                    _view_combine_error("Combine space is not implemented " *
                        "for this type of data")
                    continue
                end
            elseif !any(model_based)
                merged=what_value=="steps" ?
                    _view_combine_list_time(owners,label) :
                    _view_combine_list_space(owners,label)
            else
                _view_combine_error(
                    "Cannot combine hybrid list/mesh-based datasets")
                continue
            end
            merged===nothing && continue
            merged_tag=_fresh_view_tag()
            SESSION_VIEWS[merged_tag]=merged
            VIEW_TAG_MAX[]=max(VIEW_TAG_MAX[],merged_tag)
            if copy_options_value
                first_options=SESSION_VIEWS[first(tags)]
                merged.numbers=copy(first_options.numbers)
                merged.strings=copy(first_options.strings)
            end
            if remove_value
                for tag in tags;delete!(SESSION_VIEWS,tag);end
            end
        end
        return nothing
    end
end

# Per-family interpolation matrices stored on the view's data, matching
# `view.setInterpolationMatrices`: `coef`/`exp` describe the `d` basis
# functions of the field values, `coefGeo`/`expGeo` (when `dGeo` is positive)
# the element geometry. A non-positive `d` removes the family's matrices.
const _VIEW_INTERPOLATION_FAMILIES=Dict{String,Int32}(
    "line"=>Int32(2),"triangle"=>Int32(3),"quadrangle"=>Int32(4),
    "tetrahedron"=>Int32(5),"pyramid"=>Int32(6),"prism"=>Int32(7),
    "hexahedron"=>Int32(8))

function _view_set_interpolation_matrices(tag,type,d,coef,exp,
                                          d_geo=0,coef_geo=[],exp_geo=[])
    caller="API.view.set_interpolation_matrices"
    type isa AbstractString || throw(ArgumentError(
        "$caller: type must be a string"))
    degree=_mesh_query_integer(d,caller,"d")
    degree_geo=_mesh_query_integer(d_geo,caller,"dGeo")
    (coef isa AbstractVector || coef isa Tuple) || throw(ArgumentError(
        "$caller: coef must be a vector"))
    (exp isa AbstractVector || exp isa Tuple) || throw(ArgumentError(
        "$caller: exp must be a vector"))
    (coef_geo isa AbstractVector || coef_geo isa Tuple) || throw(ArgumentError(
        "$caller: coefGeo must be a vector"))
    (exp_geo isa AbstractVector || exp_geo isa Tuple) || throw(ArgumentError(
        "$caller: expGeo must be a vector"))
    return lock(STATE_LOCK) do
        view=_session_view_data(tag,caller)
        # Upstream accepts each family in canonical or all-lowercase spelling.
        family=lowercase(String(type))
        code=get(_VIEW_INTERPOLATION_FAMILIES,family,nothing)
        (code===nothing || (String(type)!=family &&
            String(type)!=uppercasefirst(family))) && throw(ArgumentError(
            "$caller: Unknown element family type '$(String(type))'"))
        delete!(view.interp,code)
        degree<=0 && return nothing
        length(coef)==degree*degree || throw(ArgumentError(
            "$caller: Wrong number of coefficients " *
            "($(length(coef)) != $degree x $degree)"))
        length(exp)==3*degree || throw(ArgumentError(
            "$caller: Wrong number of exponents " *
            "($(length(exp)) != $degree x 3)"))
        coefficients=Matrix{Float64}(undef,degree,degree)
        exponents=Matrix{Float64}(undef,degree,3)
        for row in 1:degree
            for column in 1:degree
                coefficients[row,column]=_mesh_query_coordinate(
                    coef[degree*(row-1)+column],caller,"coef entry")
            end
            for axis in 1:3
                exponents[row,axis]=_mesh_query_coordinate(
                    exp[3*(row-1)+axis],caller,"exp entry")
            end
        end
        matrices=Matrix{Float64}[coefficients,exponents]
        if degree_geo>0
            length(coef_geo)==degree_geo*degree_geo || throw(ArgumentError(
                "$caller: Wrong number of coefficients " *
                "($(length(coef_geo)) != $degree_geo x $degree_geo)"))
            length(exp_geo)==3*degree_geo || throw(ArgumentError(
                "$caller: Wrong number of exponents " *
                "($(length(exp_geo)) != $degree_geo x 3)"))
            geo_coefficients=Matrix{Float64}(undef,degree_geo,degree_geo)
            geo_exponents=Matrix{Float64}(undef,degree_geo,3)
            for row in 1:degree_geo
                for column in 1:degree_geo
                    geo_coefficients[row,column]=_mesh_query_coordinate(
                        coef_geo[degree_geo*(row-1)+column],caller,
                        "coefGeo entry")
                end
                for axis in 1:3
                    geo_exponents[row,axis]=_mesh_query_coordinate(
                        exp_geo[3*(row-1)+axis],caller,"expGeo entry")
                end
            end
            append!(matrices,(geo_coefficients,geo_exponents))
        end
        view.interp[code]=matrices
        return nothing
    end
end

# ---- compute_cross_field --------------------------------------------------
#
# A per-element cross field on the surface mesh: each 2D element's cross is
# the unit direction of its first edge transported across shared edges and
# smoothed by pi/2-symmetric Jacobi relaxation. Three views are created:
# element size H, the angle Theta between the cross and the first edge, and
# the cross direction vectors — matching Gmsh's `mesh.computeCrossField`.

# Tangent-plane unit vector of an element's first edge.
function _crossfield_frame(points)
    a,b,c=points[1],points[2],points[3]
    normal=_model_cross3((b[1]-a[1],b[2]-a[2],b[3]-a[3]),
                         (c[1]-a[1],c[2]-a[2],c[3]-a[3]))
    norm=sqrt(normal[1]^2+normal[2]^2+normal[3]^2)
    norm>0 || return nothing,nothing
    normal=normal./norm
    edge=(b[1]-a[1],b[2]-a[2],b[3]-a[3])
    magnitude=sqrt(edge[1]^2+edge[2]^2+edge[3]^2)
    magnitude>0 || return nothing,nothing
    return [edge[1]/magnitude,edge[2]/magnitude,edge[3]/magnitude],normal
end

# Rotate `direction` into `normal`'s tangent plane, snapped to the pi/2
# representative closest to `reference`.
function _crossfield_transport(direction,normal,reference)
    projected=(direction[1]-normal[1]*(direction[1]*normal[1]+
                                       direction[2]*normal[2]+
                                       direction[3]*normal[3]),
               direction[2]-normal[2]*(direction[1]*normal[1]+
                                       direction[2]*normal[2]+
                                       direction[3]*normal[3]),
               direction[3]-normal[3]*(direction[1]*normal[1]+
                                       direction[2]*normal[2]+
                                       direction[3]*normal[3]))
    magnitude=sqrt(projected[1]^2+projected[2]^2+projected[3]^2)
    magnitude>0 || return copy(reference)
    # explicit arithmetic: closures over the reassigned `projected`/`current`
    # boxed both and allocated on every transported direction
    unit=(projected[1]/magnitude,projected[2]/magnitude,projected[3]/magnitude)
    best=[unit[1],unit[2],unit[3]]
    best_dot=abs(unit[1]*reference[1]+unit[2]*reference[2]+unit[3]*reference[3])
    current=[unit[1],unit[2],unit[3]]
    for _ in 1:3
        rotated=_model_cross3(normal,current)
        rmag=sqrt(rotated[1]^2+rotated[2]^2+rotated[3]^2)
        rmag>0 || break
        current=[rotated[1]/rmag,rotated[2]/rmag,rotated[3]/rmag]
        dot=abs(current[1]*reference[1]+current[2]*reference[2]+
                current[3]*reference[3])
        dot>best_dot && (best=copy(current);best_dot=dot)
    end
    return best
end

function _compute_cross_field()
    caller="API.mesh.compute_cross_field"
    return lock(STATE_LOCK) do
        m=_model_locked()
        cached=LAST_MESH[]
        surface_types=_get_element_types(2,-1)
        all(==(Int32(2)),surface_types) || throw(ArgumentError(
            "$caller: cross fields require linear Tri3 Surface elements"))
        elements=NTuple{3,NTuple{3,Float64}}[]
        element_nodes=NTuple{3,UInt64}[]
        # The public union includes cache cells and only additional caller
        # records. Mirrored cells are not sampled twice, and a record can
        # reference vertices owned by the current cache.
        tags,nodes=_get_elements_by_type(2,-1)
        length(nodes)==3*length(tags) && allunique(tags) || throw(ArgumentError(
            "$caller: Surface triangles have ambiguous public identities"))
        node_tags,coordinates,_=_get_nodes(-1,-1,false,false)
        node_coordinates=Dict(uid=>ntuple(axis->coordinates[3*(index-1)+axis],3)
                              for (index,uid) in enumerate(node_tags))
        for column in eachindex(tags)
            ids=ntuple(k->UInt64(nodes[3*(column-1)+k]),3)
            allunique(ids) || throw(ArgumentError(
                "$caller: Surface triangle $(tags[column]) repeats a node identity"))
            frame=ntuple(3) do k
                coordinate=get(node_coordinates,ids[k],nothing)
                coordinate===nothing && throw(ArgumentError(
                    "$caller: Surface triangle $(tags[column]) references unknown node $(ids[k])"))
                coordinate
            end
            push!(elements,frame);push!(element_nodes,ids)
        end
        # Retain the legacy tetrahedron-only cache fallback. Classified
        # mixed volume products use their explicit Surface Tri3 blocks;
        # lower-dimensional and volume blocks do not enter the field.
        if isempty(elements) && cached isa Mesh && size(cached.tets,2)>0
            _high_order_overlay(cached)===nothing || throw(ArgumentError(
                "$caller: cross fields require a linear tetrahedron boundary"))
            incidence=Dict{NTuple{3,Int32},Int}()
            public=_mesh_public_tags(cached)
            for column in axes(cached.tets,2)
                for pattern in _simplex_face_patterns(4,3)
                    key=_triangle_key(cached.tets[pattern[1],column],
                                      cached.tets[pattern[2],column],
                                      cached.tets[pattern[3],column])
                    incidence[key]=get(incidence,key,0)+1
                end
            end
            boundary=Tuple{NTuple{3,NTuple{3,Float64}},NTuple{3,UInt64}}[]
            for (key,count) in incidence
                count==1 || continue
                ids=ntuple(k->_cache_node_tag(public,key[k]),3)
                frame=ntuple(k->ntuple(axis->cached.coords[axis,key[k]],3),3)
                push!(boundary,(frame,ids))
            end
            sort!(boundary;by=first)
            for (frame,ids) in boundary
                push!(elements,frame);push!(element_nodes,ids)
            end
        end
        isempty(elements) && throw(ArgumentError(
            "$caller: no surface elements to compute a cross field on"))
        normals=Vector{NTuple{3,Float64}}(undef,length(elements))
        directions=Vector{Vector{Float64}}(undef,length(elements))
        edge_lookup=Dict{NTuple{2,UInt64},Vector{Int}}()
        for (i,frame) in enumerate(elements)
            direction,normal=_crossfield_frame(frame)
            (direction===nothing) && throw(ArgumentError(
                "$caller: degenerate surface element $i"))
            normals[i]=normal
            directions[i]=direction
            position=element_nodes[i]
            for k in 1:3
                a=position[k];b=position[mod1(k+1,3)]
                push!(get!(Vector{Int},edge_lookup,
                           a<b ? (a,b) : (b,a)),i)
            end
        end
        # Element adjacency through shared edges.
        adjacency=[Int[] for _ in elements]
        for (_,owners) in edge_lookup
            for x in owners,y in owners
                x!=y && push!(adjacency[x],y)
            end
        end
        # pi/2-symmetric Jacobi smoothing.
        for _ in 1:8
            update=Vector{Vector{Float64}}(undef,length(elements))
            for i in eachindex(elements)
                sumd=copy(directions[i])
                for j in adjacency[i]
                    transported=_crossfield_transport(
                        directions[j],normals[i],directions[i])
                    for k in 1:3
                        sumd[k]+=transported[k]
                    end
                end
                magnitude=sqrt(sumd[1]^2+sumd[2]^2+sumd[3]^2)
                update[i]=magnitude>0 ? sumd./magnitude : directions[i]
            end
            directions=update
        end
        # Emit three views: H (element size), Theta (angle vs first edge),
        # cross (vector per node, replicated element-constant).
        sizes=Float64[];angles=Float64[];vectors=Float64[]
        for (i,frame) in enumerate(elements)
            a,b,c=frame
            lengths=[sqrt((a[1]-b[1])^2+(a[2]-b[2])^2+(a[3]-b[3])^2),
                     sqrt((b[1]-c[1])^2+(b[2]-c[2])^2+(b[3]-c[3])^2),
                     sqrt((c[1]-a[1])^2+(c[2]-a[2])^2+(c[3]-a[3])^2)]
            push!(sizes,sum(lengths)/3)
            direction,normal=_crossfield_frame(frame)
            push!(angles,acos(clamp(
                sum(k->directions[i][k]*direction[k],1:3),-1.0,1.0)))
            for axis in 1:3,node in frame;push!(vectors,node[axis]);end
            for _ in 1:3;append!(vectors,directions[i]);end
        end
        h_tag=_fresh_view_tag()
        SESSION_VIEWS[h_tag]=_SessionView("H")
        _session_view(h_tag,caller).list_types=["ST"]
        _session_view(h_tag,caller).list_counts["ST"]=length(elements)
        h_data=Float64[]
        for (i,frame) in enumerate(elements)
            for axis in 1:3,node in frame;push!(h_data,node[axis]);end
            append!(h_data,fill(sizes[i],3))
        end
        _session_view(h_tag,caller).list_data["ST"]=h_data
        theta_tag=_fresh_view_tag()
        SESSION_VIEWS[theta_tag]=_SessionView("Theta")
        theta_data=Float64[]
        for (i,frame) in enumerate(elements)
            for axis in 1:3,node in frame;push!(theta_data,node[axis]);end
            append!(theta_data,fill(angles[i],3))
        end
        _session_view(theta_tag,caller).list_types=["ST"]
        _session_view(theta_tag,caller).list_counts["ST"]=length(elements)
        _session_view(theta_tag,caller).list_data["ST"]=theta_data
        cross_tag=_fresh_view_tag()
        SESSION_VIEWS[cross_tag]=_SessionView("cross")
        _session_view(cross_tag,caller).list_types=["VT"]
        _session_view(cross_tag,caller).list_counts["VT"]=length(elements)
        _session_view(cross_tag,caller).list_data["VT"]=vectors
        return Int32[h_tag,theta_tag,cross_tag]
    end
end
# ---- session size fields --------------------------------------------------
#
# `model.mesh.field` state lives in the current model slot. Options are kept
# as strings in first-set order — identical to `GeoFieldSpec` — so generation
# builds the background field through `build_geo_size_field` unchanged.

function _session_field(tag,caller::AbstractString)
    value=_mesh_query_integer(tag,caller,"tag")
    field=get(FIELD_SPECS[],Int(value),nothing)
    field===nothing && throw(ArgumentError(
        "$caller: unknown field tag $value"))
    return field
end

function _field_add(field_type,tag=-1)
    caller="API.field.add"
    field_type isa AbstractString || throw(ArgumentError(
        "$caller: fieldType must be a string"))
    isempty(field_type) && throw(ArgumentError(
        "$caller: fieldType must not be empty"))
    value=_mesh_query_integer(tag,caller,"tag")
    return lock(STATE_LOCK) do
        _model_locked()
        allocated=_field_alloc_tag(value)
        allocated<1 && throw(ArgumentError(
            "$caller: tag must be positive"))
        allocated>typemax(Int32) && throw(ArgumentError(
            "$caller: tag is out of range"))
        haskey(FIELD_SPECS[],allocated) && throw(ArgumentError(
            "$caller: field tag $allocated already exists"))
        FIELD_SPECS[][allocated]=
            _ApiField(String(field_type),Dict{String,String}(),String[])
        FIELD_TAG_MAX[]=max(FIELD_TAG_MAX[],allocated)
        return Int32(allocated)
    end
end

function _field_alloc_tag(value::Int)
    value>=1 && return value
    candidate=FIELD_TAG_MAX[]+1
    while haskey(FIELD_SPECS[],candidate)
        candidate+=1
    end
    return candidate
end

function _field_remove(tag)
    return lock(STATE_LOCK) do
        _model_locked()
        _session_field(tag,"API.field.remove")
        value=Int(_mesh_query_integer(tag,"API.field.remove","tag"))
        delete!(FIELD_SPECS[],value)
        value==FIELD_TAG_MAX[] &&
            (FIELD_TAG_MAX[]=maximum(keys(FIELD_SPECS[]);init=0))
        BACKGROUND_FIELD[]==value && (BACKGROUND_FIELD[]=0)
        filter!(!=(value),BOUNDARY_LAYER_FIELDS[])
        return nothing
    end
end

_field_list()=lock(STATE_LOCK) do
    _model_locked()
    Int32[tag for tag in sort!(collect(keys(FIELD_SPECS[])))]
end

function _field_get_type(tag)
    return lock(STATE_LOCK) do
        _model_locked()
        _session_field(tag,"API.field.get_type").kind
    end
end

function _field_set_option(tag,name,value::AbstractString,caller::AbstractString)
    return lock(STATE_LOCK) do
        _model_locked()
        field=_session_field(tag,caller)
        key=String(name)
        haskey(field.options,key) || push!(field.order,key)
        field.options[key]=String(value)
        return nothing
    end
end

function _field_set_number(tag,name,value)
    caller="API.field.set_number"
    name isa AbstractString || throw(ArgumentError(
        "$caller: option must be a string"))
    numeric=_mesh_query_coordinate(value,caller,"value")
    return _field_set_option(tag,name,string(numeric),caller)
end

function _field_get_number(tag,name)
    caller="API.field.get_number"
    name isa AbstractString || throw(ArgumentError(
        "$caller: option must be a string"))
    return lock(STATE_LOCK) do
        _model_locked()
        raw=get(_session_field(tag,caller).options,String(name),nothing)
        raw===nothing && return 0.0
        value=tryparse(Float64,raw)
        return value===nothing ? 0.0 : value
    end
end

function _field_set_string(tag,name,value)
    caller="API.field.set_string"
    name isa AbstractString || throw(ArgumentError(
        "$caller: option must be a string"))
    value isa AbstractString || throw(ArgumentError(
        "$caller: value must be a string"))
    return _field_set_option(tag,name,value,caller)
end

function _field_get_string(tag,name)
    caller="API.field.get_string"
    name isa AbstractString || throw(ArgumentError(
        "$caller: option must be a string"))
    return lock(STATE_LOCK) do
        _model_locked()
        get(_session_field(tag,caller).options,String(name),"")
    end
end

function _field_set_numbers(tag,name,values)
    caller="API.field.set_numbers"
    name isa AbstractString || throw(ArgumentError(
        "$caller: option must be a string"))
    (values isa AbstractVector || values isa Tuple) || throw(ArgumentError(
        "$caller: values must be a vector"))
    items=String[]
    for value in values
        numeric=_mesh_query_coordinate(value,caller,"values entry")
        push!(items,isinteger(numeric) ? string(Int(numeric)) :
              string(numeric))
    end
    return _field_set_option(tag,name,"{"*join(items,",")*"}",caller)
end

function _field_get_numbers(tag,name)
    caller="API.field.get_numbers"
    name isa AbstractString || throw(ArgumentError(
        "$caller: option must be a string"))
    return lock(STATE_LOCK) do
        _model_locked()
        raw=get(_session_field(tag,caller).options,String(name),nothing)
        raw===nothing && return Float64[]
        items=_geo_split_list_or_argerr(raw,caller)
        result=Float64[]
        for item in items
            value=tryparse(Float64,String(strip(item)))
            value===nothing && throw(ArgumentError(
                "$caller: option $name entry $item is not numeric"))
            push!(result,value)
        end
        return result
    end
end

function _field_set_as_background_mesh(tag)
    return lock(STATE_LOCK) do
        _model_locked()
        value=Int(_mesh_query_integer(
            tag,"API.field.set_as_background_mesh","tag"))
        _session_field(value,"API.field.set_as_background_mesh")
        BACKGROUND_FIELD[]=value
        return nothing
    end
end

function _field_set_as_boundary_layer(tag)
    return lock(STATE_LOCK) do
        _model_locked()
        value=Int(_mesh_query_integer(
            tag,"API.field.set_as_boundary_layer","tag"))
        _session_field(value,"API.field.set_as_boundary_layer")
        value in BOUNDARY_LAYER_FIELDS[] ||
            push!(BOUNDARY_LAYER_FIELDS[],value)
        return nothing
    end
end

_field_entity_mesh(m::GeoModel,dim::Int,name::AbstractString) =
    _model_field_entity_mesh(m,dim,name,"API.field")

# Build the model's background size field, or `nothing` when none is selected.
# `context_fields` handles the kinds needing model/view state; `PostView`
# resolves against the session view store.
function _session_size_field_locked(m::GeoModel;raw::Bool=false,root::Int=BACKGROUND_FIELD[])
    root>0 || return nothing
    specs=Dict{Int,GeoFieldSpec}()
    for (tag,field) in FIELD_SPECS[]
        specs[tag]=GeoFieldSpec(tag,field.kind,Dict(field.options),
                                copy(field.order))
    end
    params=GeoParams(OPTIONS["Mesh.MeshSizeMin"],OPTIONS["Mesh.MeshSizeMax"],
                     OPTIONS["Mesh.MeshSizeFactor"],0,
                     Dict{Tuple{Int,Int},String}(),specs,
                     root,copy(BOUNDARY_LAYER_FIELDS[]))
    bounds=try
        model_bounding_box(m,-1,-1)
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
    function context_fields(spec,config,entities,_params)
        kind=lowercase(spec.kind)
        if kind=="postview"
            function selector(name,default)
                haskey(spec.options,name) || return default
                numeric=tryparse(Float64,strip(spec.options[name]))
                numeric!==nothing && isfinite(numeric) && isinteger(numeric) || throw(ArgumentError(
                    "build_geo_size_field: Field[$(spec.tag)].$name must be a finite integer"))
                return try
                    Int(numeric)
                catch error
                    error isa InterruptException && rethrow()
                    (error isa InexactError || error isa OverflowError) || rethrow()
                    throw(ArgumentError(
                        "build_geo_size_field: Field[$(spec.tag)].$name exceeds the platform Int range"))
                end
            end
            # The shared GEO builder supplies parsed selection/options; validate
            # the original numeric literals before using its integer selection.
            view_tag=selector("ViewTag",-1)
            selector("ViewIndex",0);selector("IView",0)
            if view_tag<0
                tags=SESSION_VIEWS.order
                index=config.view_index
                0<=index<length(tags) || throw(ArgumentError(
                    "build_geo_size_field: PostView Field[$(spec.tag)] references unknown view index $index"))
                view_tag=tags[index+1]
            end
            view=get(SESSION_VIEWS,view_tag,nothing)
            view===nothing && throw(ArgumentError(
                "build_geo_size_field: PostView Field[$(spec.tag)] references unknown view $view_tag"))
            return _post_view_field(view,spec.tag;
                crop_negative=config.crop_negative_values,use_closest=config.use_closest)
        elseif kind=="automaticmeshsizefield"
            return _automatic_context_field(
                m,spec,config,entities,"gmsh API")
        elseif kind=="attractoranisocurve"
            return Model._attractor_aniso_curve_context_field(m,spec,config,"gmsh API")
        elseif kind=="extend"
            return Model._extend_context_field(m,spec,config,_params,"gmsh API";
                mesh1d=()->_session_mesh1d_options(m,"gmsh API"))
        elseif kind=="boundarylayer"
            # Scalar BoundaryLayer over the discretized wall targets — the
            # same resolution `_geo_mesh_context_fields` performs for `.geo`
            # executions: entity meshes supply the distance targets and the
            # catalog scalar applies hwall/ratio/thickness/hfar growth.
            fields_mod=getfield(parentmodule(@__MODULE__),:SizeField)
            points=NTuple{3,Float64}[]
            segments=Tuple{NTuple{3,Float64},NTuple{3,Float64}}[]
            triangles=Tuple{NTuple{3,Float64},NTuple{3,Float64},NTuple{3,Float64}}[]
            pt(em,i)=(em.coords[1,i],em.coords[2,i],em.coords[3,i])
            for (dim,tags) in ((0,config.points),(1,config.curves))
                for tag in tags
                    mesh=entities(dim,string(tag))
                    mesh===nothing && throw(ArgumentError(
                        "build_geo_size_field: Field[$(spec.tag)] references " *
                        "unknown entity ($dim,$tag)"))
                    meshes=mesh isa AbstractVector ? mesh : (mesh,)
                    for em in meshes
                        for i in axes(em.coords,2)
                            push!(points,pt(em,i))
                        end
                        for i in axes(em.segs,2)
                            a,b=Int(em.segs[1,i]),Int(em.segs[2,i])
                            push!(segments,(pt(em,a),pt(em,b)))
                        end
                        for i in axes(em.tris,2)
                            a,b,c=Int.(em.tris[:,i])
                            push!(triangles,(pt(em,a),pt(em,b),pt(em,c)))
                        end
                    end
                end
            end
            isempty(points) && isempty(segments) && isempty(triangles) &&
                throw(ArgumentError(
                    "build_geo_size_field: Field[$(spec.tag)] resolves no " *
                    "boundary-layer distance targets"))
            distance=fields_mod.DistanceField(;points,segments,triangles)
            return fields_mod.BoundaryLayerField(distance;
                hwall=config.size,ratio=config.ratio,
                thickness=config.thickness,hfar=config.size_far)
        end
        throw(ArgumentError(
            "build_geo_size_field: Field[$(spec.tag)] kind $(spec.kind) " *
            "requires model context that is not available to this session"))
    end
    bbox=bounds===nothing ? nothing :
         (bounds[1],bounds[4],bounds[2],bounds[5],bounds[3],bounds[6])
    entities=(d,name)->_field_entity_mesh(m,d,name)
    # Restrict/Constant IncludeBoundary/IncludeEmbedded need the CAD links.
    entity_boundaries,entity_embedded=Model._model_field_entity_topology(m)
    field=raw ? _build_geo_field(params,entities,root;
        model_bbox=bbox,context_fields=context_fields,
        entity_boundaries,entity_embedded) :
        build_geo_size_field(params,entities;
            model_bbox=bbox,context_fields=context_fields,
            entity_boundaries,entity_embedded)
    return SizeField.opaque_field(field)
end

function _session_mesh1d_options(m::GeoModel,caller::AbstractString)
    tolerance=OPTIONS["Geometry.Tolerance"]
    return Model._ModelMesh1DOptions(
        NATIVE_CONTEXT_LC[],
        OPTIONS["Mesh.MeshSizeMin"],OPTIONS["Mesh.MeshSizeMax"],
        OPTIONS["Mesh.MeshSizeFactor"],
        !iszero(OPTIONS["Mesh.MeshSizeFromPoints"]),
        OPTIONS["Mesh.MeshSizeFromCurvature"],
        OPTIONS["Mesh.LcIntegrationPrecision"],
        Int(OPTIONS["Mesh.MinLineNodes"]),Int(OPTIONS["Mesh.MinCircleNodes"]),
        Int(OPTIONS["Mesh.MinCurveNodes"]),OPTIONS["Mesh.ToleranceEdgeLength"],
        tolerance,!iszero(OPTIONS["Mesh.MeshOnlyEmpty"]),
        !iszero(OPTIONS["Mesh.MeshOnlyVisible"]),Int(OPTIONS["Mesh.MaxRetries"]),
        _session_size_field_locked(m;raw=true),m.meshing.size_callback,
        nothing,message->throw(ErrorException("$caller: $message")),
        Ref(Model._model_native_random_seed(Int(OPTIONS["Mesh.RandomSeed"]))),
        OPTIONS["Mesh.RandomFactor3D"],Int(OPTIONS["Mesh.Optimize"]),
        OPTIONS["Mesh.OptimizeThreshold"],Int(OPTIONS["Mesh.OptimizeNetgen"]),
        OPTIONS["Mesh.AnisoMax"])
end

# Decode the public blocked-coordinate layout through the same checked owned
# list adapter used for POS export. `postview_field` applies Gmsh's
# `PostViewField` dominant-component precedence — a tensor record kind selects
# the metric evaluation, a vector kind the Euclidean norm, otherwise the
# scalar value — so a tensor-valued session view resolves to a
# `PostViewAnisoField` (an `AbstractAnisoField` the metric surface/volume
# producers consume through `metric_at`) while scalar views are unchanged.
include("APIPostViewFields.jl")

function _post_view_field(view::_SessionView,tag::Int;
        crop_negative::Bool=true,use_closest::Bool=true)
    caller="build_geo_size_field"
    view=_view_data_owner(view)
    view.model_kind===nothing || return _model_post_view_field(view,tag;
        crop_negative,use_closest)
    parsed=_native_list_view_pos(view,caller)
    isempty(parsed.elements) && throw(ArgumentError(
        "$caller: Field[$tag] view has no element records"))
    return Post.postview_field(parsed;crop_negative,use_closest)
end

"""Gmsh-style mesh generation, mutation, bulk retrieval, and periodic operations."""
module mesh
using ..API: _generate,_generate_metric_surface,_get_mesh,_get_nodes,_get_node,
             _get_nodes_for_physical_group,_get_embedded,_get_sizes,
             _get_elements,_get_element,
             _get_element_types,
             _get_elements_by_type,_get_nodes_by_element_type,_get_barycenters,
             _get_element_edge_nodes,_get_element_face_nodes,
             _get_element_type,_get_element_properties,
             _get_integration_points,
             _get_element_by_coordinates,_get_elements_by_coordinates,
             _get_local_coordinates_in_element,_get_element_qualities,
             _get_jacobians,_get_jacobian,
             _get_basis_functions,_get_basis_functions_orientation,
             _get_basis_functions_orientation_for_element,
             _get_number_of_orientations,_get_keys,_get_keys_for_element,
             _get_number_of_keys,_get_keys_information,
             _create_edges,_create_faces,_get_edges,_get_faces,
             _get_all_edges,_get_all_faces,_add_edges,_add_faces,
             _get_max_node_tag,_get_max_element_tag,
             _refine,_clear_mesh,_affine_transform_mesh,_set_size,_set_periodic,
             _get_periodic_nodes,_remove_elements,_reverse_mesh,
             _reverse_elements,_get_duplicate_nodes,
             _remove_duplicate_nodes,_remove_duplicate_elements,
             _set_node,_renumber_nodes,_renumber_elements,_reorder_elements,
             _remove_embedded,_embed,
             _get_ghost_elements,_unpartition,_partition,_import_stl,_create_topology,_classify_surfaces,_create_geometry,
              _get_periodic_keys,_recombine,
              _split_quadrangles,_get_last_entity_error,
             _get_last_node_error,_rebuild_node_cache,_rebuild_element_cache,
             _reclassify_nodes,_relocate_nodes,
             _get_periodic,_remove_constraints,_compute_renumbering,
             _optimize_mesh,_set_mesh_visibility,_get_mesh_visibility,
             _set_mesh_visibility_per_window,
             _set_transfinite_curve,_set_transfinite_surface,
             _set_transfinite_volume,_set_transfinite_automatic,
             _set_recombine_attribute,_set_smoothing,_set_reverse_attribute,
             _set_algorithm,_set_size_at_parametric_points,
             _set_size_from_boundary,_set_size_callback,_remove_size_callback,
             _set_compound,_set_outward_orientation,_set_order,
             _add_nodes,_add_elements,_add_elements_by_type,
             _add_homology_request,_clear_homology_requests,
              _compute_homology,_compute_cross_field
"""
    generate(dim::Integer)

Generate the requested dimension (0–3). Dimension zero postprocesses existing
mesh data; dimension one creates native Point and Line cells and retains fully
discrete higher-dimensional cells. Mesh.ElementOrder controls generation,
independently of set_order. Lower-dimensional results carry public tag metadata:
Mesh.Renumber selects dense numbering, and Mesh.SaveAll controls physical-group
priority. Tags, classified ownership and coincident source identities survive
queries and supported mutations. Failed generation leaves the live state intact.
"""
generate(dim::Integer)=_generate(dim)

"""
    generate_metric_surface(tag; max_metric_edge=1.0,
                            max_nodes=10_000_000, max_triangles=20_000_000)

Mesh the model's single linear Plane Surface using its selected tensor-valued
background field. This Tessella endpoint uses conforming interior-edge bisection
and certifies each actual edge against the full metric at its endpoints and
midpoint. Existing straight boundary Curve cells must already satisfy the bound;
they are retained rather than split. Mesh size bounds and factor are applied once
by the selected background wrapper. Mesh.Renumber and Mesh.SaveAll retain their
usual publication semantics.

The first scope excludes Regions, transfinite or recombined Surfaces, extrusion,
periodicity, embeddings, explicit Surface smoothing, and MeshOnlyEmpty/OnlyVisible.
ElementOrder and held input cells must be first order. Failed production leaves
the mesh, classifications and UID clocks unchanged. This endpoint does not
select or implement native BAMG algorithm 7.
"""
generate_metric_surface(tag;kwargs...)=_generate_metric_surface(tag;kwargs...)
"""Get a detached copy of the current mesh. Generated simplex meshes use the same node order as `generate`."""
get()=_get_mesh()

"""
    get_nodes(dim=-1, tag=-1, include_boundary=false,
              return_parametric_coord=true)

Return detached public `UInt64` node tags, flattened `Float64` coordinates, and
flattened parametric coordinates for the cached mesh. `dim=-1` returns every
cached node and ignores `tag`. A nonnegative `dim` selects nodes classified on
model entities of that dimension — all such entities for a negative `tag`, or the
single `(dim, tag)` entity otherwise. With `include_boundary=true`, nodes
classified on the entity's transitive boundary entities are appended after its
own, matching Gmsh's per-entity emission (boundary nodes can repeat across
entities). With `return_parametric_coord=true` each returned node is followed by
its parameters on the queried entity — one `u` per node for a Line and `(u, v)`
per node for a Plane — matching Gmsh 4.15.2's per-entity parametrization;
Points, Volumes, and `dim=-1` queries own no parametrization and return an
empty parametric vector.
"""
get_nodes(dim=-1,tag=-1,include_boundary=false,return_parametric_coord=true)=
    _get_nodes(dim,tag,include_boundary,return_parametric_coord)

"""
    get_node(node_tag)

Return `(coordinates, parametric_coordinates, entity_dimension, entity_tag)`
for one public node tag, matching Gmsh 4.15.2's `getNode` result order.
Coordinates are a detached 3-vector; parametric coordinates are the node's
parameters on its owning entity — one `u` for a Line owner, `(u, v)` for a
Plane owner, and none for Point or Volume owners. The entity fields come from
the classification snapshot built when the mesh was generated; unknown tags
and caches without classification fail explicitly.
"""
get_node(node_tag)=_get_node(node_tag)

"""
    get_nodes_for_physical_group(dim, tag)

Return detached public `UInt64` node tags and flattened `Float64` coordinates
for every node on the member entities of Physical group `(dim, tag)`, matching
Gmsh 4.15.2's `getNodesForPhysicalGroup`. Each member contributes its own
classified nodes plus its transitive boundary and embedded entities' nodes;
the result is the deduplicated ascending tag set. An unknown or empty group
returns empty arrays. Caches without classification fail explicitly.
"""
get_nodes_for_physical_group(dim,tag)=_get_nodes_for_physical_group(dim,tag)

"""
    get_embedded(dim, tag)

Return the detached `(dim, tag)` list of entities embedded in entity
`(dim, tag)`, matching Gmsh 4.15.2's `getEmbedded`. Entities without
embeddings return an empty list; unknown entities fail explicitly.
"""
get_embedded(dim,tag)=_get_embedded(dim,tag)

"""
    get_sizes(dim_tags)

Return the detached `Float64` mesh size for each `(dim, tag)` pair, matching
Gmsh 4.15.2's `getSizes`: Points report their assigned mesh size and every
other entity — known, unknown, or out-of-range alike — reports `0.0`. Malformed
`dim_tags` entries fail explicitly.
"""
get_sizes(dim_tags)=_get_sizes(dim_tags)

"""
    get_elements(dim=-1, tag=-1)

Return detached Gmsh-shaped `(element_types, element_tags, node_tags)` arrays
in numeric MSH-type order. Public tags can be sparse on tagged caches and raw
records; legacy caches use dense identifiers. A dimension in `0:3` with negative
`tag` filters whole type blocks. Global queries use `dim=-1`, which ignores `tag`.
A nonnegative `tag`
selects only the elements classified on the `(dim, tag)` model entity; unknown
entities fail explicitly. Values outside `-1` or `0:3` are rejected.
"""
get_elements(dim=-1,tag=-1)=_get_elements(dim,tag)

"""
    get_element(element_tag)

Return `(element_type, node_tags, entity_dimension, entity_tag)` for one public
element tag, matching Gmsh 4.15.2's `getElement` result order. The entity fields come from the
classification snapshot built when the mesh was generated; unknown tags and
caches without classification fail explicitly.
"""
get_element(element_tag)=_get_element(element_tag)

"""Return the detached MSH types present in a whole cache/dimension
or, for a nonnegative `tag`, on the `(dim, tag)` model entity."""
get_element_types(dim=-1,tag=-1)=_get_element_types(dim,tag)

"""
    get_element_type(family_name, order, serendip=false)

Return the Gmsh 4.15.2 numeric type for a canonical element family and polynomial
order. Family names are case-insensitive. A requested serendipity type falls back
to the complete type when no distinct incomplete element exists at that order.
Unknown families and unsupported orders fail explicitly instead of returning zero.
"""
get_element_type(family_name,order,serendip=false)=
    _get_element_type(family_name,order,serendip)

"""
    get_element_properties(element_type)

Return `(name, dim, order, num_nodes, local_node_coordinates,
num_primary_nodes)` for one Gmsh element type. Local coordinates are detached and
follow Gmsh node ordering. Verified high-order-prism and trihedron layouts remain
available even where Gmsh 4.15.2's own property call fails.
"""
get_element_properties(element_type)=_get_element_properties(element_type)

"""
    get_integration_points(element_type, integration_type)

Return detached reference coordinates and weights for a fixed-node Point, Line,
Triangle, Quadrangle, Tetrahedron, Hexahedron, Prism, or Pyramid type.
Coordinates are flattened `(u,v,w)` triples. `GaussN` preserves Gmsh 4.15.2's
economical rules, including Triangle through order 20 and Tetrahedron through
order 21, then uses the same tensor transitions as Gmsh. Prism rules combine
the corresponding Triangle and Line rules. `CompositeGaussN` selects bounded
tensor and Duffy rules directly. Trihedra have no integration rule in the pinned
Gmsh release. An omitted `N` means order zero. This query does not require a
model or mesh.
"""
get_integration_points(element_type,integration_type)=
    _get_integration_points(element_type,integration_type)

"""
    get_element_by_coordinates(x, y, z, dim=-1, strict=false)

Return `(element_tag, element_type, node_tags, u, v, w)` for the first cached
element at a finite point, using its actual interpolation nodes and reference
map. With `dim=-1`, the deterministic first
match has the greatest dimension and then the smallest public tag. `strict=true`
uses the pinned Gmsh 4.15.2 reference tolerance of `1e-6`; relaxed search widens
that tolerance by decades through `1.0` and stops at the first nonempty level.
No match is an error.
"""
get_element_by_coordinates(x,y,z,dim=-1,strict=false)=
    _get_element_by_coordinates(x,y,z,dim,strict)

"""
    get_elements_by_coordinates(x, y, z, dim=-1, strict=false)

Return all matching public element tags, ordered by decreasing dimension and then
increasing tag. Search tolerance and no-match behavior are identical to
[`get_element_by_coordinates`](@ref).
"""
get_elements_by_coordinates(x,y,z,dim=-1,strict=false)=
    _get_elements_by_coordinates(x,y,z,dim,strict)

"""
    get_local_coordinates_in_element(element_tag, x, y, z)

Return `(u,v,w)` reference coordinates for one public cached element tag. Segment
coordinates use `u ∈ [-1,1]`; triangle and tetrahedron coordinates use the standard
unit simplex. Linear segment and triangle points are orthogonally projected onto
the element span; quadratic overlays invert their actual stored map. Unused
reference coordinates are zero. The point need not
lie inside the element. A Float64-unrepresentable result fails explicitly.
"""
get_local_coordinates_in_element(element_tag,x,y,z)=
    _get_local_coordinates_in_element(element_tag,x,y,z)

"""
    get_element_qualities(element_tags, quality_name="minSICN",
                          task=0, num_tasks=1)

Return detached `Float64` qualities for dense cached linear-simplex element tags,
in request order. Names follow the documented Gmsh 4.15.2 list. Segment tags are
explicitly unsupported for `minDetJac`, `maxDetJac`, `minSIGE`, and
`minIsotropy`, whose 1-D Gmsh implementations are absent or unreliable.
With `num_tasks > 1`, only the contiguous Gmsh block of requested tags with
0-based positions `begin = (task*count) ÷ num_tasks` through
`end = ((task+1)*count) ÷ num_tasks` is evaluated and returned; unlike Gmsh's
preallocated C++ output, the detached result contains exactly that slice and no
zero padding. Tag validation is slice-scoped, matching Gmsh, which leaves
entries outside the block untouched. `task >= num_tasks` returns an empty
vector without error; a negative `task`, `num_tasks < 1`, or a non-integer
task count fails explicitly. Gmsh 4.15.2 cannot be cross-checked for
`task >= num_tasks` here: its quality loop indexes the request vector
unguarded, so that case reads out of bounds (observed `Unknown element 0`)
where the other six partitioned queries use a guarded range and stay empty.
Tessella deterministically returns the empty slice instead of replicating
that out-of-bounds read.
"""
get_element_qualities(element_tags,quality_name="minSICN",task=0,num_tasks=1)=
    _get_element_qualities(element_tags,quality_name,task,num_tasks)

"""
    get_jacobians(element_type, local_coord, tag=-1, task=0, num_tasks=1)

Return detached `(jacobians, determinants, coordinates)` for every cached element
of one published Gmsh type at concatenated `(u,v,w)` points. Results are
ordered by element and then point; each 3×3 Jacobian is flattened by column.
Segment determinants are positive lengths, triangle determinants are positive
area scales, and tetrahedron determinants retain orientation. Legacy quadratic
triangle/tetrahedron overlays use their actual type-9/type-11 nodal maps; their
replaced linear family is empty. A nonnegative `tag` selects only the elements
classified on
the entity of `tag` in the type's own dimension; unknown entities fail
explicitly. With `num_tasks > 1`, only the contiguous Gmsh block of cached elements
with 0-based positions `begin = (task*count) ÷ num_tasks` through
`end = ((task+1)*count) ÷ num_tasks` is evaluated and returned; unlike Gmsh's
preallocated C++ output, the detached result contains exactly that slice and no
zero padding. `task >= num_tasks` returns three empty vectors without error;
a negative `task`, `num_tasks < 1`, or a non-integer task count fails
explicitly.
"""
get_jacobians(element_type,local_coord,tag=-1,task=0,num_tasks=1)=
    _get_jacobians(element_type,local_coord,tag,task,num_tasks)

"""
    get_jacobian(element_tag, local_coord)

Return detached Jacobians, determinants, and mapped physical coordinates for one
public cached element tag. Layout, reference coordinates, numerical
contracts, and error behavior match [`get_jacobians`](@ref).
"""
get_jacobian(element_tag,local_coord)=
    _get_jacobian(element_tag,local_coord)

"""
    get_basis_functions(element_type, local_coord, function_space_type,
                        wanted_orientations=Int32[])

Return `(num_components, basis_functions, num_orientations)` at concatenated
`(u,v,w)` evaluation points. Unqualified Lagrange and isoparametric aliases use the
input fixed type's actual nodal order and completeness. `LagrangeN` and
`GradLagrangeN` select the complete family basis at order `N`; the catalog covers
orders 0--10, with Hexahedron, Prism, and Pyramid ending at order 9. Order-one
hierarchical H1 functions and gradients cover types 1, 2, and 4, every fixed
Quadrangle, Hexahedron, and Prism type at any Lagrange order, and Point type 15;
their values repeat the reference family's vertex functions once per orientation.
Lowest-order H(curl) functions and curls cover types 1, 2, and 4. Pyramid and
Trihedron hierarchical spaces are rejected: Gmsh 4.15.2 defines no Pyramid
hierarchical family and no Trihedron basis. Hexahedron H1 orientation counts use
8!, which the pinned release's `getBasisFunctions` count confirms; its
`getNumberOfOrientations` metadata query reads uninitialized memory there
(different values across processes) and is not copied. Values use Gmsh's orientation-
then-point-then-function-then-component layout. An empty orientation selection
returns every hierarchical orientation or the sole nodal orientation. This query
does not require a cached mesh.
"""
get_basis_functions(element_type,local_coord,function_space_type,
                    wanted_orientations=Int32[])=
    _get_basis_functions(
        element_type,local_coord,function_space_type,wanted_orientations)

"""
    get_number_of_orientations(element_type, function_space_type)

Return one for Lagrange spaces or the factorial primary-vertex orientation count
for a supported first-order hierarchical space: 1 for Point H1, 2/6/24 for
linear simplexes, 24 for Quadrangle H1, 720 for Prism H1, and 8! for Hexahedron
H1. The Hexahedron count follows the pinned release's verified basis count;
its `getNumberOfOrientations` metadata query reads uninitialized memory
(values differ across processes).
This reference-element query does
not require a cached mesh.
"""
get_number_of_orientations(element_type,function_space_type)=
    _get_number_of_orientations(element_type,function_space_type)

"""
    get_basis_functions_orientation(element_type, function_space_type,
                                    tag=-1, task=0, num_tasks=1)

Return one lexicographic orientation index per cached element of the requested
supported type. Nodal spaces return zeros. Known fixed types absent from the
published cache return an empty vector. A nonnegative `tag` selects only
the elements classified on the entity of `tag` in the type's own dimension;
unknown entities fail explicitly. With `num_tasks > 1`, only the
contiguous Gmsh block of cached elements with 0-based positions
`begin = (task*count) ÷ num_tasks` through `end = ((task+1)*count) ÷ num_tasks`
is evaluated and returned; unlike Gmsh's preallocated C++ output, the detached
result contains exactly that slice and no zero padding. `task >= num_tasks`
returns an empty vector without error; a negative `task`, `num_tasks < 1`, or a
non-integer task count fails explicitly. Gmsh 4.15.2 cannot be cross-checked
for `task >= num_tasks` here: its hierarchical orientation loop indexes
per-entity elements unguarded, so that case segfaults the pinned release
where the guarded queries stay empty. Tessella deterministically returns the
empty slice instead.
For hierarchical spaces Gmsh partitions each entity separately while this
entity-free cache partitions the global type block; the two coincide whenever
each queried type lives on one entity.
"""
get_basis_functions_orientation(element_type,function_space_type,
                                tag=-1,task=0,num_tasks=1)=
    _get_basis_functions_orientation(
        element_type,function_space_type,tag,task,num_tasks)

"""
    get_basis_functions_orientation_for_element(element_tag, function_space_type)

Return the lexicographic orientation index for one public cached element tag.
"""
get_basis_functions_orientation_for_element(element_tag,function_space_type)=
    _get_basis_functions_orientation_for_element(
        element_tag,function_space_type)

"""
    get_keys(element_type, function_space_type, tag=-1, return_coord=true)

Return detached `(type_keys, entity_keys, coordinates)` for every cached element
of one supported type. Lagrange and order-one H1 keys use public node tags;
lowest-order H(curl) keys use stable global edge tags and lazily add only the edges
visited by the requested type. Coordinates locate node or edge-midpoint keys and
are omitted when `return_coord=false`. Nodal keys use every actual interpolation
node even for an explicit `LagrangeN` order. Basis evaluation and
[`get_number_of_keys`](@ref) retain the requested-order count.
A nonnegative `tag` selects only the elements classified on the entity of `tag`
in the type's own dimension; unknown entities fail explicitly.
"""
get_keys(element_type,function_space_type,tag=-1,return_coord=true)=
    _get_keys(element_type,function_space_type,tag,return_coord)

"""
    get_keys_for_element(element_tag, function_space_type, return_coord=true)

Return detached node or edge keys for one public cached element. Lowest-order
H(curl) calls lazily add only that element's missing edges to the shared catalog.
A numeric Lagrange space must match the stored interpolation-node count.
"""
get_keys_for_element(element_tag,function_space_type,return_coord=true)=
    _get_keys_for_element(element_tag,function_space_type,return_coord)

"""
    get_number_of_keys(element_type, function_space_type)

Return the number of node or edge keys owned by one supported reference element.
Actual- and explicit-order nodal counts cover every fixed family except Trihedron;
hierarchical H1 counts cover linear simplexes, Point type 15, and every fixed
Quadrangle, Hexahedron, and Prism type with the reference family's vertex count.
Lowest-order H(curl) counts cover linear simplexes. This query does not require a cache.
"""
get_number_of_keys(element_type,function_space_type)=
    _get_number_of_keys(element_type,function_space_type)

"""
    get_keys_information(type_keys, entity_keys, element_type,
                         function_space_type)

Return `(entity_dimension, polynomial_order)` for supported node or edge keys.
Actual- and explicit-order nodal metadata covers every fixed family except
Trihedron. Hierarchical H1 metadata covers Point, Line, Triangle, Tetrahedron,
Quadrangle, Hexahedron and Prism families; H(curl) covers those with edges.
Point H1 keys report order 0 since the Point vertex function is constant.
Nodal metadata omits an incomplete requested-basis group. Hierarchical metadata
preserves the submitted key count and pads an incomplete final group with `(0, 0)`.
Key arrays must have equal lengths and positive entity keys. Nodal type keys
must match the selected space.
"""
get_keys_information(type_keys,entity_keys,element_type,function_space_type)=
    _get_keys_information(
        type_keys,entity_keys,element_type,function_space_type)

"""
    create_edges(dim_tags=())

Create deterministic global identifiers for every unique edge in the cached
linear-simplex mesh, or only for the cells owned by the entities in `dim_tags`.
An empty vector or tuple selects the complete cache. A nonempty selection
requires the classified cache built by [`generate`](@ref); unknown entities
fail explicitly, and listed entities owning no cells contribute nothing, as in
Gmsh 4.15.2. Repeated calls are idempotent.
Edges previously attached with [`add_edges`](@ref) are preserved. Replacing,
refining, transforming, or clearing the cache invalidates the catalog. Automatic
identifiers begin at the current edge count plus one and skip identifiers already
in use.
"""
create_edges(dim_tags=())=_create_edges(dim_tags)

"""
    create_faces(dim_tags=())

Create deterministic global identifiers for every missing triangular face in the
cached linear-simplex mesh while preserving faces attached with
[`add_faces`](@ref), including quadrangles. Lifecycle and entity-selection behavior
match [`create_edges`](@ref). Automatic identifiers use the combined triangle and
quadrangle count and skip identifiers already in use.
"""
create_faces(dim_tags=())=_create_faces(dim_tags)

"""
    add_edges(edge_tags, edge_nodes)

Atomically attach global edges to explicit positive identifiers. `edge_nodes`
contains one node pair per identifier, and each identifier belongs to one edge.
Repeating the same edge/tag association is idempotent; zero or conflicting tags,
repeated or unknown nodes, and malformed batches leave the catalog unchanged. A
later [`create_edges`](@ref) preserves these edges and adds missing simplex edges.
"""
add_edges(edge_tags,edge_nodes)=_add_edges(edge_tags,edge_nodes)

"""
    add_faces(face_type, face_tags, face_nodes)

Atomically attach triangular (`face_type=3`) or quadrangular (`face_type=4`) faces
to explicit positive identifiers shared by both face types. `face_nodes` contains
one complete node group per identifier. Repeating the same face/tag association is
idempotent; zero or conflicting tags, repeated or unknown nodes, and malformed
batches leave the catalog unchanged. A later [`create_faces`](@ref) preserves these
faces and adds missing simplex triangles.
"""
add_faces(face_type,face_tags,face_nodes)=
    _add_faces(face_type,face_tags,face_nodes)

"""
    get_edges(node_tags)

Return detached global edge tags and `Int32` orientations for concatenated node
pairs. Positive orientation follows ascending node tags; reversing a pair returns
the same edge tag and orientation `-1`. The edge catalog must first be populated
with [`add_edges`](@ref) or [`create_edges`](@ref). Incomplete pairs and unknown
nodes or edges fail explicitly.
"""
get_edges(node_tags)=_get_edges(node_tags)

"""
    get_faces(face_type, node_tags)

Return detached global face tags and orientations for concatenated triangular or
quadrangular node groups. Face orientations are zero, matching Gmsh 4.15.2's
public face-topology behavior. The face catalog must first be populated with
[`add_faces`](@ref) or [`create_faces`](@ref); automatic creation adds only
triangles because the cached mesh is linear-simplex.
"""
get_faces(face_type,node_tags)=_get_faces(face_type,node_tags)

"""
    get_all_edges()

Return detached global edge tags and first-encounter node pairs in ascending tag
order. Before either [`add_edges`](@ref) or [`create_edges`](@ref), both arrays are
empty.
"""
get_all_edges()=_get_all_edges()

"""
    get_all_faces(face_type)

Return detached global face tags and first-encounter face nodes in ascending tag
order. Before either [`add_faces`](@ref) or [`create_faces`](@ref), both arrays are
empty. Quadrangular results contain only explicitly attached faces.
"""
get_all_faces(face_type)=_get_all_faces(face_type)

"""
    get_elements_by_type(element_type, tag=-1, task=0, num_tasks=1)

Return detached dense element tags and flattened node tags for one fixed-node Gmsh
element type. The simplex cache can contain only types 1, 2, and 4; another known
fixed-node type returns empty arrays. A nonnegative `tag` selects only the
elements classified on the entity of `tag` in the type's own dimension; unknown
entities fail explicitly.
With `num_tasks > 1`, only the contiguous Gmsh block of cached elements with
0-based positions `begin = (task*count) ÷ num_tasks` through
`end = ((task+1)*count) ÷ num_tasks` is returned; unlike Gmsh's preallocated
C++ output, the detached result contains exactly that slice and no zero
padding. `task >= num_tasks` returns two empty vectors without error; a
negative `task`, `num_tasks < 1`, or a non-integer task count fails explicitly.
"""
get_elements_by_type(element_type,tag=-1,task=0,num_tasks=1)=
    _get_elements_by_type(element_type,tag,task,num_tasks)

"""
    get_nodes_by_element_type(element_type, tag=-1,
                              return_parametric_coord=true)

Return detached node tags and coordinates in per-element connectivity order for
the input type's parent family. The requested order does not filter elements;
each actual element contributes all its interpolation nodes. Shared nodes appear once per element
use. A nonnegative `tag` selects only the elements classified on the entity of
`tag` in the type's own dimension; unknown entities fail explicitly. With
`return_parametric_coord=true` the third result packs each entry's parameters
on its owning entity — one `u` for a Curve owner, `(u, v)` for a Surface owner,
and nothing for Point or Volume owners. Tagged caches retain stored parameters;
legacy native caches compute inverse parameters on their owning geometry.
An unclassified cache returns an empty parametric vector.
"""
get_nodes_by_element_type(element_type,tag=-1,return_parametric_coord=true)=
    _get_nodes_by_element_type(element_type,tag,return_parametric_coord)

"""
    get_barycenters(element_type, tag, fast, primary,
                    task=0, num_tasks=1)

Return detached `x,y,z` barycenters in element order for a cached linear-simplex
type. With `fast=true`, return unnormalized primary-node coordinate sums. All nodes
are primary for types 1, 2, and 4. A nonnegative `tag` selects only the elements
classified on the entity of `tag` in the type's own dimension; unknown entities
fail explicitly.
With `num_tasks > 1`, only the contiguous Gmsh block of cached elements with
0-based positions `begin = (task*count) ÷ num_tasks` through
`end = ((task+1)*count) ÷ num_tasks` is returned; unlike Gmsh's preallocated
C++ output, the detached result contains exactly that slice and no zero
padding. `task >= num_tasks` returns an empty vector without error; a negative
`task`, `num_tasks < 1`, or a non-integer task count fails explicitly.
"""
get_barycenters(element_type,tag,fast,primary,task=0,num_tasks=1)=
    _get_barycenters(element_type,tag,fast,primary,task,num_tasks)

"""
    get_element_edge_nodes(element_type, tag=-1, primary=false,
                           task=0, num_tasks=1)

Return detached edge-node tags in Gmsh local-edge order for every cached element of
one type. The `primary` flag is validated but does not change linear-simplex output.
A nonnegative `tag` selects only the elements classified on the entity of `tag`
in the type's own dimension; unknown entities fail explicitly. With
`num_tasks > 1`, only the contiguous Gmsh block of cached elements with 0-based
positions
`begin = (task*count) ÷ num_tasks` through `end = ((task+1)*count) ÷ num_tasks`
is returned; unlike Gmsh's preallocated C++ output, the detached result contains
exactly that slice and no zero padding. `task >= num_tasks` returns an empty
vector without error; a negative `task`, `num_tasks < 1`, or a non-integer task
count fails explicitly.
"""
get_element_edge_nodes(element_type,tag=-1,primary=false,task=0,num_tasks=1)=
    _get_element_edge_nodes(element_type,tag,primary,task,num_tasks)

"""
    get_element_face_nodes(element_type, face_type, tag=-1, primary=false,
                           task=0, num_tasks=1)

Return detached face-node tags in Gmsh local-face order for every cached element of
one type. `face_type` is 3 for triangles or 4 for quadrangles. The `primary` flag is
validated but does not change linear-simplex output. A nonnegative `tag` selects
only the elements classified on the entity of `tag` in the type's own dimension;
unknown entities fail explicitly. With `num_tasks > 1`, only the contiguous Gmsh block of cached
elements with 0-based positions `begin = (task*count) ÷ num_tasks` through
`end = ((task+1)*count) ÷ num_tasks` is returned; unlike Gmsh's preallocated
C++ output, the detached result contains exactly that slice and no zero padding.
`task >= num_tasks` returns an empty vector without error; a negative `task`,
`num_tasks < 1`, or a non-integer task count fails explicitly.
"""
get_element_face_nodes(element_type,face_type,tag=-1,primary=false,
                       task=0,num_tasks=1)=
    _get_element_face_nodes(
        element_type,face_type,tag,primary,task,num_tasks)

"""Return the model's node allocation high-water mark; clearing or renumbering never lowers it."""
get_max_node_tag()=_get_max_node_tag()

"""Return the model's element allocation high-water mark; clearing or renumbering never lowers it."""
get_max_element_tag()=_get_max_element_tag()

"""
    refine(; max_nodes=typemax(Int32), max_cells=typemax(Int32)) -> Mesh

Uniformly refine the complete cached linear-simplex mesh once. The cache changes
only after successful validation and resource preflight; the returned mesh owns
storage independently of the cache.
"""
refine(;max_nodes=typemax(Int32),max_cells=typemax(Int32))=
    _refine(;max_nodes=max_nodes,max_cells=max_cells)

"""
    clear(dim_tags=())

Clear the complete cached mesh, or only the mesh data owned by the entities in
`dim_tags`, without changing model geometry. An empty vector or tuple selects
the complete cache. A nonempty selection requires the classified cache built by
[`generate`](@ref): cells classified on each listed entity are removed, nodes
they owned drop when no surviving cell references them, and nodes still
referenced reclassify to the lowest-dimension (then lowest-tag) surviving
owner, mirroring Gmsh 4.15.2's per-entity node storage on the flat shared-node
cache. Listed entities owning no cells — points, or boundary entities of a
higher-dimensional generating entity — are no-ops, matching Gmsh's retention
of boundary meshes and unmeshable vertices. Unknown entities fail explicitly,
and clearing is a no-op when no mesh is cached.
"""
clear(dim_tags=())=_clear_mesh(dim_tags)

"""
    affine_transform(affine, dim_tags=()) -> Mesh

Apply a finite nonsingular affine transform to every node in the complete cached
mesh, or only to the nodes owned by the entities in `dim_tags`. `affine` is a
4×4 matrix or exactly 12 or 16 entries in Gmsh row-major order; 12 entries imply
the homogeneous row `(0, 0, 0, 1)`. An empty vector or tuple selects the
complete cache. A nonempty selection requires the classified cache built by
[`generate`](@ref) and moves only nodes classified on the listed entities, as in
Gmsh 4.15.2's per-entity node storage; shared nodes owned by unlisted boundary
entities stay fixed. Under an orientation-reversing matrix only cells whose
every node moved are rewound, since the orientation of a partially transformed
cell is decided by the resulting geometry. The cache changes only after the
transformed mesh validates — stricter than Gmsh, which applies invalid results
— and the returned mesh owns independent storage. Unknown entities fail
explicitly. Model geometry and periodic relations are unchanged.
"""
affine_transform(affine,dim_tags=())=
    _affine_transform_mesh(affine,dim_tags)

"""
    remove_elements(dim, tag, element_tags=[])

Remove the listed public element tags — or every element on the entity when
`element_tags` is empty — classified on `(dim, tag)`, matching Gmsh 4.15.2's
`removeElements`. Nodes are retained. Tagged caches preserve surviving labels;
legacy caches re-index their dense elements. Every listed tag must resolve to an element owned by the entity;
unknown entities, unknown tags, and caches without classification metadata
fail explicitly. Tagged Point cells can be removed through a dimension-0 selection.
"""
remove_elements(dim,tag,element_tags=())=
    _remove_elements(dim,tag,element_tags)

"""
    reverse(dim_tags=())

Reverse the orientation of every element classified on the entities in
`dim_tags` — or the complete cached mesh when empty — using Gmsh 4.15.2's
first-order simplex conventions: segments swap both vertices, triangles swap
the last two, tetrahedra swap the first two. A nonempty selection requires the
classified cache built by [`generate`](@ref); unknown entities fail explicitly.
"""
reverse(dim_tags=())=_reverse_mesh(dim_tags)

"""
    reverse_elements(element_tags)

Reverse the orientation of the listed public element tags with the same
first-order simplex conventions as [`reverse`](@ref). Unknown tags fail
explicitly.
"""
reverse_elements(element_tags)=_reverse_elements(element_tags)

"""
    get_duplicate_nodes(dim_tags=()) -> Vector{UInt64}

Return sorted tags of coincident nodes on the selected entities, or all
entities when `dim_tags` is empty. As in Gmsh 4.15.2, two nodes match if
their axis-aligned boxes overlap. Each box extends `Geometry.Tolerance`
times the model diagonal on both sides of the node in each direction.
"""
get_duplicate_nodes(dim_tags=())=_get_duplicate_nodes(dim_tags)

"""
    remove_duplicate_nodes(dim_tags=())

Merge coincident nodes using the tolerance of `get_duplicate_nodes`, keeping
the first representative and remapping connectivity. An empty selection scans
all entities. A nonempty selection visits the listed entities in the supplied
order. `Mesh.Renumber` controls renumbering after a merge.
"""
remove_duplicate_nodes(dim_tags=())=_remove_duplicate_nodes(dim_tags)

"""
    remove_duplicate_elements(dim_tags=())

Drop cells whose sorted connectivity repeats an earlier cell owned by the same
entity, matching Gmsh 4.15.2's `removeDuplicateElements`. An empty selection
scans every block; a nonempty selection scans only cells classified on the
listed entities. When `Mesh.Renumber` is enabled, all element tags are
renumbered even if there are no duplicates. Node tags are unchanged.
"""
remove_duplicate_elements(dim_tags=())=_remove_duplicate_elements(dim_tags)

"""
    set_size(dim_tags, size)

Set a finite, positive mesh-size constraint on the dimension-0 Point entities in
`dim_tags`. Every pair is validated before the active model or cached mesh changes.
"""
set_size(dim_tags,size)=_set_size(dim_tags,size)

"""
    set_periodic(dim, slave_entities, master_entities, affine; atol=nothing)

Store validated straight or curved curve (`dim=1`), planar-surface (`dim=2`), or volume
(`dim=3`) relations in
the active model and invalidate any cached mesh. `affine` maps each master entity
to its corresponding slave in Gmsh row-major 4×4 order. Each slave has one master;
masters may be reused, and a slave may become a master in a dependency chain or
cycle. Curves must share a planar surface when meshed. Surfaces must be
affine-equivalent boundaries of one explicit planar-shell volume. Volume
relations are stored and reported but mesh-inert, as in Gmsh 4.15.2. Corresponding
points must match within `atol`, by default Gmsh's `Geometry.Tolerance` times the
model's characteristic length; declaring a slave again replaces its relation, as
Gmsh's `setMeshMaster` does.
"""
set_periodic(dim,slave_entities,master_entities,affine;atol=nothing)=
    _set_periodic(dim,slave_entities,master_entities,affine;atol=atol)

"""
    get_periodic_nodes(dim, slave_entity)

Return the master entity, detached slave/master node arrays, and affine transform
for one curve or planar boundary-surface relation in the cached mesh. Stored
volume relations return the master and affine with empty node arrays.
`dim=0` answers the vertex relation derived from stored curve constraints —
Gmsh fills `GVertex` masters inside `GEdge::setMeshMaster`/`GFace::setMeshMaster`
and `Mesh0D` records the vertex node pair; a point with no periodic endpoint
reports itself with empty node arrays.
"""
get_periodic_nodes(dim,slave_entity,include_high_order_nodes=false)=
    _get_periodic_nodes(dim,slave_entity,include_high_order_nodes)

"""
    get_periodic(dim, tags)

Return the periodic master tag for each entity tag in `tags`, or the entity's
own tag when it has no periodic master — matching Gmsh 4.15.2's `getPeriodic`.
`dim` must be in 0:3 and every tag must name an existing model entity.
`dim=0` resolves a vertex's master through the periodic-curve endpoint graph:
a corner shared by several curve directions reports the deterministic
spanning-forest parent, the same pair the MSH `\$Periodic` section emits.
"""
get_periodic(dim,tags)=_get_periodic(dim,tags)

"""
    remove_constraints(dim_tags=())

Validate `dim_tags` and remove per-entity meshing attributes. Gmsh 4.15.2's
`removeConstraints` clears transfinite, recombine, smoothing, and reverse
attributes while retaining periodic relations, embeddings, and Point mesh
sizes; the native model stores none of the cleared kinds, so this is a
validated no-op. Unknown entities fail explicitly.
"""
remove_constraints(dim_tags=())=_remove_constraints(dim_tags)

"""
    compute_renumbering(method="RCMK", element_tags=())

Compute a node renumbering for the cached mesh without applying it, matching
Gmsh 4.15.2's `computeRenumbering`. `element_tags` restricts the computation to
the given dense element tags (all elements when empty). Returns `(old_tags,
new_tags)`: the sorted involved node tags and, for each, its new dense tag.
`"RCMK"` uses a reverse Cuthill-McKee ordering of the shared-element adjacency
graph, `"Hilbert"` a space-filling Hilbert-curve order on node coordinates
plus a deterministic bounded 2-opt locality polish, and `"Metis"` a native
nested-dissection ordering on the same node graph (the upstream METIS_NodeND
tier without the METIS dependency). Unknown methods and element tags fail
explicitly. Element renumbering is not available, as in Gmsh 4.15.2.
"""
compute_renumbering(method="RCMK",element_tags=())=
    _compute_renumbering(method,element_tags)

"""
    optimize(method="", force=false, niter=1, dim_tags=())

Optimize the current mesh. The default method and `"Gmsh"`/`"Optimize"` use
native tetrahedron edge swaps and relocation. These aliases ignore `niter`
and `dim_tags`; `force=true` admits fully discrete volumes. Transfinite and
layer-extruded volumes retain their optimizer exclusion. Regions also owning
hexahedra, prisms or pyramids keep the swap arm but skip relocation, matching
`optimizeMeshGRegion`. Surviving elements keep their identities and
interpolation vertices, while new tetrahedra receive native constructor
identities. Mesh.Renumber controls the final numbering. `"Netgen"` runs
Gmsh's NETGEN pass (`optimizeMeshGRegionNetgen`, a port of the NETGEN copy
Gmsh ships): each region's vertices and tetrahedra are replaced by new ones
after edge collapses, edge splits, 3-2/4-4/n-(2n-4) and 2-3 swaps and BFGS
vertex smoothing, so node and element counts change as in Gmsh. It ignores
`niter` and `dim_tags`, shares the same region exclusions, and skips hybrid
regions with upstream's `Skipping Netgen optimizer for hybrid mesh`
information.
`"Relocate3D"` applies native golden-section relocation to the catalogued
volume families (linear and high-order tetrahedra, hexahedra, prisms and
pyramids where sampled SICN quality exists), including explicit tagged
records, and ignores `dim_tags`. Moving vertices are classified on volumes.
Its iteration rule is `niter+2` passes except for zero.
`"Laplace2D"` and `"Relocate2D"` retain their existing simplex kernels and
upstream order gates: `Laplace2D` refuses any face carrying order > 1
elements with `Surface mesh smoothing only valid for first order mesh (use
the high-order optimization tools for high-order meshes)` — an error that
also fires at `niter=0` — while `Relocate2D` accepts the curved quadratic
surface class and relocates its face-owned mid nodes in the owning surface's
(u,v) parameters through the certificate-gated interior relocation pass.
`"HighOrder"` runs that pass' banded stage (Mesh.HighOrderThresholdMin/Max)
and `"HighOrderElastic"` its Navier FEM elastic stage on certified full-P2
families; a mesh without quadratic elements draws upstream's
`Applying high-order mesh optimizer to mesh with linear elements` warning.
Other optimizer names fail explicitly.
"""
optimize(method="",force=false,niter=1,dim_tags=())=
    _optimize_mesh(method,force,niter,dim_tags)

"""
    set_visibility(element_tags, value)

Set the display visibility flag of the listed public element tags to integer
`value`, matching Gmsh 4.15.2's `mesh.setVisibility`. Unknown tags are dropped
silently. Reordering tagged elements preserves their display state.
"""
set_visibility(element_tags,value)=_set_mesh_visibility(element_tags,value)

"""
    get_visibility(element_tags)

Return the stored visibility flag for each listed public element tag — 1 for
known elements never set, 0 for unknown tags — matching Gmsh 4.15.2's
`mesh.getVisibility`. Raw model records are also queried before generation.
"""
get_visibility(element_tags)=_get_mesh_visibility(element_tags)

"""
    set_visibility_per_window(tag, value, window_index=0)

Store the display visibility flag of public element `tag` for window
`window_index`, matching Gmsh's `mesh.setVisibilityPerWindow`. Unknown element
tags are dropped silently like `set_visibility`; there is no corresponding
getter.
"""
set_visibility_per_window(tag,value,window_index=0)=
    _set_mesh_visibility_per_window(tag,value,window_index)

"""
    set_node(node_tag, coord, parametric_coord=Float64[])

Set the Cartesian coordinates of the cached node `node_tag`, matching Gmsh
4.15.2's `setNode`. `coord` must hold exactly three finite coordinates.
Tagged caches preserve stored node parameters and accept a matching finite
`parametric_coord` update. Nodes without stored parameters and legacy caches
require an empty parameter vector. Unknown tags fail explicitly.
"""
set_node(node_tag,coord,parametric_coord=Float64[])=
    _set_node(node_tag,coord,parametric_coord)

"""
    renumber_nodes(old_tags=(), new_tags=())

Renumber public node labels. Tagged caches support sparse simultaneous mappings;
unmapped nodes receive labels after the largest requested new tag. An empty
mapping numbers every node continuously in entity order. Duplicate final labels
fail before mutation, and allocation maxima never decrease. Legacy caches without
public tag metadata retain their dense-permutation contract.
"""
renumber_nodes(old_tags=(),new_tags=())=
    _renumber_nodes(old_tags,new_tags)

"""
    renumber_elements(old_tags=(), new_tags=())

Renumber public element labels on classified native and tagged caches, including
sparse mappings across families, without changing cell storage or actual P2
geometry. Unmapped cells receive labels after the largest requested new tag;
an empty mapping numbers cells in entity, family and stored cell order. Duplicate
final labels fail atomically, and historical allocation maxima never decrease.
Unclassified caches retain their dense permutation contract.
"""
renumber_elements(old_tags=(),new_tags=())=
    _renumber_elements(old_tags,new_tags)

"""
    reorder_elements(element_type, tag, ordering)

Reorder the elements of `element_type` classified on the entity `tag` in that
type's own dimension, matching Gmsh 4.15.2's `reorderElements`: `ordering` is
a 0-based source-position permutation — `ordering[new_position]` names the
element that moves there. Dense tags follow positions after the reorder while
each element keeps its stored tag metadata and entity ownership. Entities
owning no elements of the type, malformed orderings, and unclassified caches
fail explicitly.
"""
reorder_elements(element_type,tag,ordering)=
    _reorder_elements(element_type,tag,ordering)

"""
    remove_embedded(dim_tags, dim=-1)

Remove the embedded entities recorded on the parent entities in `dim_tags`,
matching Gmsh 4.15.2's `removeEmbedded`. `dim` below 0 removes every embedded
dimension; `dim` in 0:2 drops only embedded entities of that dimension.
Unknown or non-Surface/Volume parents fail explicitly and leave the model and
cached mesh unchanged; a successful removal invalidates the cached mesh like
every model mutation.
"""
remove_embedded(dim_tags,dim=-1)=_remove_embedded(dim_tags,dim)
"""
    partition(num_part, element_tags=(), partitions=(); strict_brep=false)

Partition the current mesh, optionally with a complete list of element tags
and their partition numbers. Every entity is split by partition as in Gmsh, for
all standard cell families and orders, and a separate interface can follow a
declared boundary. `Mesh.PartitionCreateTopology` defaults to 1 and controls
those interfaces. `Mesh.PartitionCreateGhostCells` defaults to 0 and requests
aliases for neighboring cells when enabled. A signed boundary of a partition
entity gives the orientation of each bounding entity.

`Mesh.MetisAlgorithm` selects recursive bisection (1, the default) or k-way
partitioning (2). `Mesh.MetisMaxLoadImbalance` bounds the weight of a part in
thousandths above the mean; a negative value means 1 for bisection and 30 for
k-way partitioning.

Use `strict_brep=true` to check declared boundary incidence against the
surface or volume mesh before publishing a partition. A declared boundary
coincident with an interface retains its cell identities and receives all
adjacent partition memberships. This path requires a classified mesh and
supports surface and volume partitions. Inconsistent or unsupported
boundary representations raise an `ArgumentError` without replacing the mesh.

MSH4 preserves partition entities, their parents and ghost records.
"""
partition(num_part,element_tags=(),partitions=();strict_brep::Bool=false)=
    _partition(num_part,element_tags,partitions;strict_brep)
"Import the model file's STL triangulation (when available) as discrete mesh data."
import_stl()=_import_stl()
"Create a boundary representation from discrete mesh data (see `mesh.createTopology`)."
create_topology(make_simply_connected=true,export_discrete=true)=
    _create_topology(make_simply_connected,export_discrete)
"""Classify the discrete surface mesh into angle-limited patches.
With `export_discrete=true`, reserve their tags in the built-in kernel."""
classify_surfaces(angle=40*pi/180,boundary=true,for_reparametrization=false,
                  curve_angle=pi,export_discrete=true)=
    _classify_surfaces(angle,boundary,for_reparametrization,curve_angle,export_discrete)
"Recombine flagged surface triangles into quadrangles (see `mesh.recombine`)."
recombine()=_recombine()
"Split low-quality quadrangles into triangles (see `mesh.splitQuadrangles`)."
split_quadrangles(quality=1.0,tag=-1)=_split_quadrangles(quality,tag)
"Compute parametrizations for discrete entities (see `mesh.createGeometry`)."
create_geometry(dim_tags=Tuple{Int,Int}[])=_create_geometry(dim_tags)
"""
Return the master entity, slave/master type keys, slave/master entity keys, and
two coordinate arrays for Lagrange or IsoParametric incidences. Gmsh 4.15.2
returns master coordinates first and slave coordinates second. Nonperiodic
entities return empty arrays.
"""
get_periodic_keys(element_type,function_space_type,tag,return_coord=true)=
    _get_periodic_keys(element_type,function_space_type,tag,return_coord)
"Perform queued homology requests (see `mesh.computeHomology`)."
compute_homology()=_compute_homology()

"""
    compute_cross_field() -> Vector{Int32}

Compute a smoothed per-element cross field on the surface mesh and store it
in three new session views — element size `H`, angle `Theta` between each
cross and its element's first edge, and the `cross` directions — returning
their tags like `mesh.computeCrossField` in Gmsh 4.15.2.
"""
compute_cross_field()=_compute_cross_field()
"Embed entities of dimension `dim` and tags `tags` into entity (`in_dim`, `in_tag`)."
embed(dim,tags,in_dim,in_tag)=_embed(dim,tags,in_dim,in_tag)

"""
    get_ghost_elements(dim, tag) -> (Vector{UInt64}, Vector{Int32})

Return the actual ghost element UIDs and their owning partitions for entity
`(dim, tag)`. Imported and generated ghost entities alias authoritative cells;
ordinary entities return empty vectors. Unknown entities fail explicitly.
"""
get_ghost_elements(dim,tag)=_get_ghost_elements(dim,tag)

"""
    unpartition()

Return partition child cells to their original parents and remove generated
partition interfaces and ghost entities. Original cell UIDs are retained.
Without partition entities this clears assignment labels and otherwise does
nothing.
"""
unpartition()=_unpartition()

"""
    get_last_entity_error() -> Vector{Tuple{Int32,Int32}}

Return the entities where the last meshing error occurred. Meshing failures
surface through the raised error rather than post-hoc state, so the result is
always empty — matching Gmsh 4.15.2 after a successful `generate`.
"""
get_last_entity_error()=_get_last_entity_error()

"""
    get_last_node_error() -> Vector{UInt64}

Return the nodes where the last meshing error occurred. Meshing failures
surface through the raised error rather than post-hoc state, so the result is
always empty — matching Gmsh 4.15.2 after a successful `generate`.
"""
get_last_node_error()=_get_last_node_error()

"""
    rebuild_node_cache(only_if_necessary=true)

No-op parity with Gmsh 4.15.2's `rebuildNodeCache`: the cached mesh keeps its
node index coherent through every mutation, so there is nothing to rebuild.
"""
rebuild_node_cache(only_if_necessary=true)=
    _rebuild_node_cache(only_if_necessary)

"""
    rebuild_element_cache(only_if_necessary=true)

No-op parity with Gmsh 4.15.2's `rebuildElementCache`: the cached mesh keeps
its element index coherent through every mutation, so there is nothing to
rebuild.
"""
rebuild_element_cache(only_if_necessary=true)=
    _rebuild_element_cache(only_if_necessary)

"""
    reclassify_nodes()

No-op parity with Gmsh 4.15.2's `reclassifyNodes`: node ownership is derived
from the generating entity when the cache is built and maintained through
every mutation, so element-based reclassification is the identity.
"""
reclassify_nodes()=_reclassify_nodes()

"""
    relocate_nodes(dim=-1, tag=-1)

Move selected native Point nodes to their CAD coordinates and Curve/Surface
nodes to the positions defined by their stored parameters. Missing parameters
leave coordinates unchanged. Negative dimensions select all entities; a
negative tag selects every entity of a given dimension. Labels, ownership,
stored parameters and connectivity are preserved.
"""
relocate_nodes(dim=-1,tag=-1)=_relocate_nodes(dim,tag)

"""
    set_transfinite_curve(tag, num_nodes, mesh_type="Progression", coef=1.0)

Record a transfinite meshing constraint on `Curve[tag]`, matching Gmsh's
`setTransfiniteCurve`. `mesh_type` is `"Progression"`, `"Bump"`, or `"Beta"`;
the constraint is consumed by `generate`.
"""
set_transfinite_curve(tag,num_nodes,mesh_type="Progression",coef=1.0)=
    _set_transfinite_curve(tag,num_nodes,mesh_type,coef)

"""
    set_transfinite_surface(tag, arrangement="Left", corner_tags=[])

Record a transfinite constraint on `Surface[tag]`, matching Gmsh's
`setTransfiniteSurface`. `arrangement` is `"Left"`, `"Right"`,
`"AlternateLeft"`, or `"AlternateRight"`; `corner_tags` optionally pins 3 or 4
corner Points.
"""
set_transfinite_surface(tag,arrangement="Left",corner_tags=[])=
    _set_transfinite_surface(tag,arrangement,corner_tags)

"""
    set_transfinite_volume(tag, corner_tags=[])

Record a transfinite constraint on `Volume[tag]`, matching Gmsh's
`setTransfiniteVolume`. `corner_tags` optionally pins the 6 or 8 corner Points.
"""
set_transfinite_volume(tag,corner_tags=[])=
    _set_transfinite_volume(tag,corner_tags)

"""
    set_transfinite_automatic(dim_tags=[], corner_angle=2.35, recombine=true)

Apply transfinite constraints automatically, matching Gmsh's
`setTransfiniteAutomatic`: every listed surface (all surfaces when `dim_tags`
is empty) whose boundary resolves to a 3- or 4-cornered patch records a
transfinite surface and matching curve counts; every listed 6-sided volume
records a transfinite volume and processes its faces. Flatter-than-
`corner_angle` patch corners cause the face to be skipped, as upstream.
"""
set_transfinite_automatic(dim_tags=[],corner_angle=2.35,recombine=true)=
    _set_transfinite_automatic(dim_tags,corner_angle,recombine)

"""
    set_recombine(dim, tag, angle=45.0)

Record a recombination constraint on entity `(dim, tag)`, matching Gmsh's
`setRecombine` — generated triangles are recombined into quadrangles up to
`angle` degrees.
"""
set_recombine(dim,tag,angle=45.0)=_set_recombine_attribute(dim,tag,angle)

"""
    set_smoothing(dim, tag, val)

Record `val` Laplace-smoother iterations applied to the mesh of entity
`(2, tag)` during generation, matching Gmsh's `setSmoothing`. Other integer
dimensions are no-ops and do not look up `tag`.
"""
set_smoothing(dim,tag,val)=_set_smoothing(dim,tag,val)

"""
    set_reverse(dim, tag, val=true)

Record a reverse-orientation constraint on a Curve or Surface, matching
Gmsh's `setReverse` — generated element orientations are flipped relative to
the natural orientation when `val` is true. Other integer dimensions are
no-ops and do not look up `tag`.
"""
set_reverse(dim,tag,val=true)=_set_reverse_attribute(dim,tag,val)

"""
    set_algorithm(dim, tag, val)

Record the meshing algorithm for entity `(dim, tag)`, matching Gmsh's
`setAlgorithm`. Only dimension 2 changes a per-Surface selection; other
integer dimensions are no-ops. Zero restores the global `Mesh.Algorithm` selection.
Stored selections are resolved after transfinite, extrusion and periodic-copy
meshing take precedence.
"""
set_algorithm(dim,tag,val)=_set_algorithm(dim,tag,val)

"""
    set_size_at_parametric_points(dim, tag, parametric_coord, sizes)

Record mesh-size constraints at parametric points on `Curve[tag]`, matching
Gmsh's `setSizeAtParametricPoints`. Only `dim == 1` is supported, as upstream.
"""
set_size_at_parametric_points(dim,tag,parametric_coord,sizes)=
    _set_size_at_parametric_points(dim,tag,parametric_coord,sizes)

"""
    set_size_from_boundary(dim, tag, val)

Record whether the interior mesh size of `Surface[tag]` extends its boundary
sizes, matching Gmsh's `setSizeFromBoundary`. `val` stores an integer flag —
`0` disables, a positive value enables, and a negative value defers to the
global `Mesh.MeshSizeExtendFromBoundary` option, like upstream's unset
default. Only `dim == 2` is supported, as upstream.
"""
set_size_from_boundary(dim,tag,val)=_set_size_from_boundary(dim,tag,val)

"""
    set_size_callback(callback)

Install a model-level mesh-size callback `(dim, tag, x, y, z, lc) -> size`,
matching Gmsh's `setSizeCallback`. The generator calls it wherever it would
otherwise prescribe `lc`; returning `lc` is a no-op.
"""
set_size_callback(callback)=_set_size_callback(callback)

"""Remove the model-level mesh-size callback, matching `removeSizeCallback`."""
remove_size_callback()=_remove_size_callback()

"""
    set_compound(dim, tags)

Record a compound meshing constraint — entities `(dim, tags)` are meshed as a
single entity, matching Gmsh's `setCompound`. `dim` must be 1 or 2.
"""
set_compound(dim,tags)=_set_compound(dim,tags)

"""
    set_outward_orientation(tag)

Determine bounding Surface reverse flags from the retained STL and reorient
existing Surface cells using native CAD normals, matching Gmsh's
`setOutwardOrientation`.
"""
set_outward_orientation(tag)=_set_outward_orientation(tag)

"""
    set_order(order)

Change the existing mesh order. Native tagged meshes support orders 1–10
where the element family has an owned MSH factory; the legacy compact overlay
supports orders 1 and 2.
This operation is independent of the `Mesh.ElementOrder` generation option.
With no existing mesh it leaves generation settings unchanged. Unsupported
orders and unsupported native curved placement fail before changing the cache.
"""
set_order(order)=_set_order(order)

"""
    add_nodes(dim, tag, node_tags, coord, parametric_coord=[])

Append nodes to entity `(dim, tag)`, matching Gmsh's `addNodes`. `node_tags`
are unique, strictly positive identifiers; `coord` is flattened x,y,z triples;
`parametric_coord` optionally carries `dim` values per node. Works on discrete
and native entities.
"""
add_nodes(dim,tag,node_tags,coord,parametric_coord=[])=
    _add_nodes(dim,tag,node_tags,coord,parametric_coord)

"""
    add_elements(dim, tag, element_types, element_tags, node_tags)

Append elements to entity `(dim, tag)`, matching Gmsh's `addElements`:
`element_types` lists MSH type numbers; `element_tags[i]` and `node_tags[i]`
hold the tag vector and flattened connectivity of block `i`. Referenced nodes
must already be classified on the entity.
"""
add_elements(dim,tag,element_types,element_tags,node_tags)=
    _add_elements(dim,tag,element_types,element_tags,node_tags)

"""
    add_elements_by_type(tag, element_type, element_tags, node_tags)

Append elements of a single MSH type to the entity owning `tag`, matching
Gmsh's `addElementsByType`. `node_tags` is the flattened connectivity.
"""
add_elements_by_type(tag,element_type,element_tags,node_tags)=
    _add_elements_by_type(tag,element_type,element_tags,node_tags)

"""
    add_homology_request(type="Homology", domain_tags=[], subdomain_tags=[],
                         dims=[])

Queue a (co)homology computation request, matching Gmsh's `addHomologyRequest`.
Requests are consumed by `compute_homology`.
"""
add_homology_request(type="Homology",domain_tags=[],subdomain_tags=[],dims=[])=
    _add_homology_request(type,domain_tags,subdomain_tags,dims)

"""Clear every queued homology request, matching `clearHomologyRequests`."""
clear_homology_requests()=_clear_homology_requests()

"""Mesh size fields (see the Gmsh 4.15.2 `model.mesh.field` module)."""
module field

using ...API: _field_add,_field_remove,_field_list,_field_get_type,
             _field_set_number,_field_get_number,_field_set_string,
             _field_get_string,_field_set_numbers,_field_get_numbers,
             _field_set_as_background_mesh,_field_set_as_boundary_layer

"""Add a field of `fieldType`, returning its tag."""
add(fieldType,tag=-1)=_field_add(fieldType,tag)
"Remove the field with tag `tag`."
remove(tag)=_field_remove(tag)
"Return all field tags in increasing order."
list()=_field_list()
"Return the type name of field `tag`."
get_type(tag)=_field_get_type(tag)
"Set numeric `option` of field `tag` to `value`."
set_number(tag,option,value)=_field_set_number(tag,option,value)
"Return numeric `option` of field `tag` (0 if unset)."
get_number(tag,option)=_field_get_number(tag,option)
"Set string `option` of field `tag` to `value`."
set_string(tag,option,value)=_field_set_string(tag,option,value)
"Return string `option` of field `tag` (empty if unset)."
get_string(tag,option)=_field_get_string(tag,option)
"Set numeric-list `option` of field `tag` to `values`."
set_numbers(tag,option,values)=_field_set_numbers(tag,option,values)
"Return numeric-list `option` of field `tag`."
get_numbers(tag,option)=_field_get_numbers(tag,option)
"Use field `tag` as the background mesh size field."
set_as_background_mesh(tag)=_field_set_as_background_mesh(tag)
"Use field `tag` as a boundary layer field."
set_as_boundary_layer(tag)=_field_set_as_boundary_layer(tag)

end # module field
end

"""
    open_geo!(path; mesh_dim=0)

Execute a bounded `.geo` file into the initialized API session. Stored model and
mesh state are detached from the returned execution result. Accepted syntax and
blockers follow [`Tessella.GeoExec.execute_geo`](@ref). Successful execution
replaces the current model's contents; failed preparation leaves session state
unchanged.
"""
function open_geo!(path::AbstractString; mesh_dim::Integer=0)
    filename=_model_import_filename(path,"API.open_geo!";geo_only=true)
    return lock(STATE_LOCK) do
        _model_locked()
        plan=_model_import_prepare(filename,mesh_dim;legacy=true)
        _model_import_publish!(plan;legacy=true)
        hasproperty(plan.result,:geo_execution) ? plan.result.geo_execution : plan.result
    end
end

"""Session post-processing views (see the Gmsh 4.15.2 `view` module)."""
module view

using ..API: _view_add,_view_remove,_view_get_index,_view_get_tags,
             _view_add_list_data,_view_get_list_data,_view_add_model_data,
             _view_get_model_data,_view_get_model_data_full,_view_set_number,_view_get_number,
             _view_set_string,_view_get_string,_view_write,
             _view_add_list_data_string,_view_get_list_data_strings,
             _view_copy_options,_view_set_visibility_per_window,
             _view_add_homogeneous_model_data,
             _view_get_homogeneous_model_data,_view_probe,_view_probe_native,
             _view_add_alias,_view_combine,_view_set_interpolation_matrices,
             _view_set_color,_view_get_color

"""Append an empty view named `name`. An explicit tag replaces any existing view with that tag."""
add(name,tag=-1)=_view_add(name,tag)
"Remove the view with tag `tag`."
remove(tag)=_view_remove(tag)
"Return the index of view `tag` in the view list, or -1."
get_index(tag)=_view_get_index(tag)
"Return the tags of all views in creation order, starting with view index zero."
get_tags()=_view_get_tags()
"Write list or model view data using the filename's supported export format."
write(tag,filename,append=false)=_view_write(tag,filename,append)
"""Add per-element list `data` of `data_type` for `numEle` elements."""
add_list_data(tag,data_type,num_ele,data)=
    _view_add_list_data(tag,data_type,num_ele,data)
"""Return the list data types and data of view `tag`."""
get_list_data(tag,return_adaptive=false)=
    _view_get_list_data(tag,return_adaptive)
"""Add per-entity `data` of `data_type` at `step` to view `tag`."""
add_model_data(tag,step,model_name,data_type,tags,data,time=0.0,
               num_components=-1,partition=0)=
    _view_add_model_data(tag,step,model_name,data_type,tags,data,time,
                         num_components,partition)
"""Return the model data types, entity tags, and values of view `tag` at `step`."""
get_model_data(tag,step)=_view_get_model_data(tag,step)
"""
    get_model_data_full(tag, step) -> (dataType, tags, data, time, numComponents)

Gmsh's `gmsh.view.getModelData` result shape for one stored step: the data type
name, the entity tags, one `Vector{Float64}` per tag (for `ElementNodeData` all
node values of the element), the step's time and the number of components.
[`get_model_data`](@ref) keeps returning the flat `(types, tags, values)` triple.
"""
get_model_data_full(tag,step)=_view_get_model_data_full(tag,step)
"Set numeric option `name` of view `tag` to `value`."
set_number(tag,name,value)=_view_set_number(tag,name,value)
"Return numeric option `name` of view `tag` (0 if unset)."
get_number(tag,name)=_view_get_number(tag,name)
"Set string option `name` of view `tag` to `value`."
set_string(tag,name,value)=_view_set_string(tag,name,value)
"Return string option `name` of view `tag` (empty if unset)."
get_string(tag,name)=_view_get_string(tag,name)
"Set color option `name` of view `tag` to the packed rgba components."
set_color(tag,name,r,g,b,a=255)=_view_set_color(tag,name,r,g,b,a)
"Return color option `name` of view `tag` as `(r, g, b, a)`."
get_color(tag,name)=_view_get_color(tag,name)
"""Attach per-element label `data` strings with 3-D `coord` anchors
to view `tag` under `data_type` (`numEle` defaults to `length(data)`)."""
add_list_data_string(tag,data_type,data,coord,num_ele=-1)=
    _view_add_list_data_string(tag,data_type,data,coord,num_ele)
"""Return the string list block holding `numEle` elements as
`(dataType, data)` — plus `coord` when `return_coord` is set."""
get_list_data_strings(tag,num_ele,dim=-1,return_coord=false)=
    _view_get_list_data_strings(tag,num_ele,dim,return_coord)
"Copy the numeric and string options of view `refTag` onto `tag`."
copy_options(ref_tag,tag)=_view_copy_options(ref_tag,tag)
"Record visibility flag `value` for `windowIndex` on view `tag`."
set_visibility_per_window(tag,value,window_index=0)=
    _view_set_visibility_per_window(tag,value,window_index)
"""Add homogeneous (flat-row) model `data` for `tags` on `modelName`
at `step` — the flat counterpart of `add_model_data`."""
add_homogeneous_model_data(tag,step,model_name,data_type,tags,data,
    time=0.0,num_components=-1,partition=0)=
    _view_add_homogeneous_model_data(tag,step,model_name,data_type,
        tags,data,time,num_components,partition)
"""Return `(dataType, tags, data)` for view `tag` at `step`, restricted
to rows owned by `modelName`."""
get_homogeneous_model_data(tag,step,model_name)=
    _view_get_homogeneous_model_data(tag,step,model_name)
"""Return Gmsh's five model-data fields with flat, uniformly padded rows."""
get_homogeneous_model_data(tag,step)=_view_get_model_data_full(tag,step;homogeneous=true)
"""Sample model view `tag` at step 0 on `modelName`, using its complete
geometry and nodal basis. Returns the component vector."""
probe(model_name::AbstractString,tag,x,y,z)=_view_probe(model_name,tag,x,y,z)
"""Return `(values, distance)` from a list or model view. `step=-1` samples
all steps; `gradient=true` returns physical component gradients. Exact matches
are preferred; nonzero `distance_max` enables nearest-node fallback. Model
queries over all steps follow the first frame's material element coordinates."""
probe(tag::Integer,x,y,z,step,num_comp=-1,gradient=false,distance_max=0.0,
    x_element=Float64[],y_element=Float64[],z_element=Float64[],dimension=-1)=
    _view_probe_native(tag,x,y,z,step,num_comp,gradient,distance_max,
        x_element,y_element,z_element,dimension)
probe(tag::Integer,x,y,z;step=-1,numComp=-1,gradient=false,distanceMax=0.0,
    xElemCoord=Float64[],yElemCoord=Float64[],zElemCoord=Float64[],dim=-1)=
    _view_probe_native(tag,x,y,z,step,numComp,gradient,distanceMax,
        xElemCoord,yElemCoord,zElemCoord,dim)
"""Add a view as an alias of `refTag`: data is shared with the reference
view while options stay per-view (copied when `copyOptions` is set). A
positive `tag` replaces the view registered under it. Returns the tag."""
add_alias(ref_tag,copy_options=false,tag=-1)=
    _view_add_alias(ref_tag,copy_options,tag)
"""Combine the `elements` or `steps` of all views (`how="all"`), visible
views (`"visible"`) or same-named views (`"name"`) into new views; remove
the originals when `remove` is set and copy the first member's options when
`copy_options` is set."""
combine(what,how,remove=true,copy_options=true)=
    _view_combine(what,how,remove,copy_options)
"""Store `d` field interpolation basis coefficients/exponents (and `dGeo`
geometry interpolation when positive) for the element family `type` on view
`tag`. `d <= 0` removes the family's matrices."""
set_interpolation_matrices(tag,type,d,coef,exp,d_geo=0,coef_geo=[],exp_geo=[])=
    _view_set_interpolation_matrices(tag,type,d,coef,exp,d_geo,coef_geo,exp_geo)

end # module view

"""
    plugin

Post-processing plugins operating on the session views (Gmsh `plugin` module
counterpart). `set_number(name, option, value)` and `set_string(name, option,
value)` configure a registered plugin's options; `run(name)` executes it.
Supported plugins: `AnalyseMeshQuality`, `Annotate`, `BoundaryAngles`,
`BoundaryLayer`, `Bubbles`, `Crack`, `Curl`, `CurvedBndDist`, `CutBox`,
`CutGrid`, `CutMesh`, `CutParametric`, `CutPlane`, `CutSphere`, `Density`,
`DiscretizationError`, `Distance`, `Divergence`, `Eigenvalues`,
`Eigenvectors`, `ExtractEdges`, `ExtractElements`,
`FieldFromAmplitudePhase`, `GaussPoints`, `Gradient`, `HarmonicToTime`,
`HomologyComputation`, `HomologyPostProcessing`, `Integrate`, `Invisible`,
`Isosurface`, `Lambda2`, `LongitudeLatitude`, `MakeSimplex`,
`MathEval`, `MeshSizeFieldView`, `MeshSubEntities`, `MeshVolume`, `MinMax`,
`ModifyComponents`, `ModulusPhase`, `NearestNeighbor`, `NearToFarField`,
`NewView`, `Particles`, `Probe`, `Remove`, `Scal2Tens`, `Scal2Vec`,
`ShowNeighborElements`, `SimplePartition`, `Skin`, `Smooth`,
`SpanningTree`, `SphericalRaise`, `StreamLines`, `Summation`,
`Tetrahedralize`, `Transform`, `Triangulate`, `VoroMetal`, `Warp`, plus
the Tessella `Vorticity` extension (Gmsh registers `Curl`, not
`Vorticity`). Setting the numeric option `Run` to a nonzero value
executes the plugin immediately.

`NewView` creates a constant field with `NumComp` components. Set `Type`
to `"NodeData"` for every node or `"ElementData"` for elements. The latter
accepts `PhysicalGroup` across all dimensions, with `-1` selecting all
elements. An empty selection produces no data step. Gmsh 4.15.2 uses
`ViewTag` as the step time. Tessella additionally honors a nonnegative
`ViewTag` as the requested view tag, replacing any previous view there.
"""
module plugin

using ..API: _plugin_set_number,_plugin_set_string,_plugin_run

"Set the numeric option `option` of plugin `name` to `value`; option `Run`
with a nonzero value executes the plugin."
set_number(name,option,value)=_plugin_set_number(name,option,value)
"Set the string option `option` of plugin `name` to `value`."
set_string(name,option,value)=_plugin_set_string(name,option,value)
"Execute plugin `name` with its current option values."
run(name)=_plugin_run(name)

end # module plugin

"""
    onelab

Session ONELAB parameter store (Gmsh 4.15.2 `onelab` module counterpart).
`set`/`get` exchange the parameter space as a JSON array of records carrying
`"type"` (`"number"`/`"string"`), `"name"`, `"values"` and the optional
`"min"`/`"max"`/`"step"`/`"choices"`/`"valueLabels"`/`"attributes"`/
`"label"`/`"shortHelp"`/`"longHelp"`/`"readOnly"`/`"visible"`/`"closed"`/
`"kind"` members; `get_names` lists names matching a `*`/`?` glob.
`set_number`/`set_string` and `get_number`/`get_string` are the typed value
endpoints. `clear` removes matching parameters (all when empty);
`set_changed`/`get_changed`/`clear_changed` expose the changed-name flags a
solver client would poll, and `.geo` `DefineNumber`/`SetNumber`/`GetNumber`
(and the string forms) exchange with this store through `open`/`merge`/
`open_geo!`. `run` launches a named native ONELAB socket client, waits for its
process and nested clients, and closes the owned process tree and sockets on
completion or failure. With no arguments it runs the registered clients.
"""
module onelab

using ..API: _onelab_set,_onelab_get,_onelab_get_names,_onelab_set_number,
             _onelab_set_string,_onelab_get_number,_onelab_get_string,
             _onelab_clear,_onelab_run,_onelab_set_changed,
             _onelab_get_changed,_onelab_clear_changed,
             _onelab_client_connect,_onelab_client_disconnect,
             _onelab_client_get_number,_onelab_client_get_string,
             _onelab_client_get_parameter,_onelab_client_set_number,
             _onelab_client_set_string,_onelab_client_define_number,
             _onelab_client_define_string,_onelab_client_get_all,
             _onelab_client_get_names,_onelab_client_clear,
             _onelab_client_get_changed,_onelab_client_set_changed,
             _onelab_client_send_command,_onelab_client_merge_file,
             _onelab_client_open_project,_onelab_client_info,
             _onelab_client_warning,_onelab_client_error,
             _onelab_client_preprocess,_onelab_client_run,
             _onelab_client_wait,_onelab_client_action,
             _onelab_client_check_parameters,_onelab_client_messages,
             OnelabClient

"Set parameter(s) from the ONELAB JSON parameter array `data`."
set(data,format="json")=_onelab_set(data,format)
"Return the parameter `name` (all when empty) as an ONELAB JSON parameter array."
get(name="",format="json")=_onelab_get(name,format)
"Return the sorted names of all parameters matching the `*`/`?` glob `search`."
get_names(search="")=_onelab_get_names(search)
"Set the ONELAB number parameter `name` to `values` (scalar or vector)."
set_number(name,values)=_onelab_set_number(name,values)
"Set the ONELAB string parameter `name` to `values` (string or vector)."
set_string(name,values)=_onelab_set_string(name,values)
"Return the `Vector{Float64}` values of number parameter `name`."
get_number(name)=_onelab_get_number(name)
"Return the `Vector{String}` values of string parameter `name`."
get_string(name)=_onelab_get_string(name)
"Clear the whole store, or remove the parameters matching `name`."
clear(name="")=_onelab_clear(name)
"""
    run(name="", command=""; timeout=Inf, connect_timeout=60,
        max_message_bytes=64*1024*1024, max_clients=32)

Run a native ONELAB client process. The command receives `-onelab name
127.0.0.1:port`; a later call with just `name` reuses its registered command.
The optional limits bound elapsed time, connection startup, queued frame bytes
and simultaneous clients. An empty registry makes `run()` a no-op.
"""
run(name="",command="";kwargs...)=_onelab_run(name,command;kwargs...)
"Mark parameter `name` as changed."
set_changed(name)=_onelab_set_changed(name)
"Return whether parameter `name` is marked changed."
get_changed(name)=_onelab_get_changed(name)
"Clear all changed-name flags."
clear_changed()=_onelab_clear_changed()

# --- ONELAB solver client (upstream socket protocol, client side) ---------------
#
# `client_connect` opens a TCP connection to an ONELAB parameter server
# (`gmsh -listen host:port`, or any peer speaking the documented framing) and
# performs the `GMSH_START` handshake. The returned `OnelabClient` speaks the
# length-prefixed message protocol: parameter query/define/update, changed
# flags, info/warning/error text, `.geo` string execution, file merge and
# sub-client launch/stop. `client_disconnect` sends `GMSH_STOP` and closes.

"Connect to an ONELAB server at `addr` (`\"host:port\"`) or `host,port`; returns an `OnelabClient`."
client_connect(addr,port=nothing;name="tessella client")=
    _onelab_client_connect(addr,port;name)
"Send `GMSH_STOP`, reap outstanding sub-clients and close the connection."
client_disconnect(c)=_onelab_client_disconnect(c)
"Return the server-side values of number parameter `name` (`nothing` when absent)."
client_get_number(c,name;warn=true)=_onelab_client_get_number(c,name;warn)
"Return the server-side values of string parameter `name` (`nothing` when absent)."
client_get_string(c,name;warn=true)=_onelab_client_get_string(c,name;warn)
"Return the full wire parameter record for `name` (`nothing` when absent)."
client_get_parameter(c,kind::Symbol,name)=_onelab_client_get_parameter(c,kind,name)
"Set the server-side number parameter `name` to `values`."
client_set_number(c,name,values)=_onelab_client_set_number(c,name,values)
"Set the server-side string parameter `name` to `values`."
client_set_string(c,name,values)=_onelab_client_set_string(c,name,values)
"Define a number parameter against the server; returns the server's adopted values."
client_define_number(c,name;kwargs...)=_onelab_client_define_number(c,name;kwargs...)
"Define a string parameter against the server; returns the server's adopted values."
client_define_string(c,name;kwargs...)=_onelab_client_define_string(c,name;kwargs...)
"Return all parameter records known to the server (numbers then strings)."
client_get_all(c)=_onelab_client_get_all(c)
"Return the sorted server-side parameter names matching the `*`/`?` glob `search`."
client_get_names(c;search="")=_onelab_client_get_names(c;search)
"Ask the server to clear the parameter `name`."
client_clear(c,name)=_onelab_client_clear(c,name)
"Return the server-side changed flag of client/parameter `name`."
client_get_changed(c,name)=_onelab_client_get_changed(c,name)
"Set the server-side changed flag of client/parameter `name`."
client_set_changed(c,name,changed=true)=_onelab_client_set_changed(c,name,changed)
"Ask the server to execute the `.geo` string `command` (`GMSH_PARSE_STRING`)."
client_send_command(c,command)=_onelab_client_send_command(c,command)
"Ask the server to merge the file `path` (`GMSH_MERGE_FILE`)."
client_merge_file(c,path)=_onelab_client_merge_file(c,path)
"Ask the server to open the project file `path` (`GMSH_OPEN_PROJECT`)."
client_open_project(c,path)=_onelab_client_open_project(c,path)
"Send an `INFO` message to the server."
client_info(c,msg)=_onelab_client_info(c,msg)
"Send a `WARNING` message to the server."
client_warning(c,msg)=_onelab_client_warning(c,msg)
"Send an `ERROR` message to the server."
client_error(c,msg)=_onelab_client_error(c,msg)
"Ask the server to preprocess the `.ol` file `filename` for client `name`."
client_preprocess(c,name,filename)=_onelab_client_preprocess(c,name,filename)
"Ask the server to launch sub-client `name` with `command`; blocks by default."
client_run(c,name,command;arguments="",block=true)=
    _onelab_client_run(c,name,command;arguments,block)
"Wait until every outstanding sub-client has sent its `STOP`."
client_wait(c)=_onelab_client_wait(c)
"Return the client's `<name>/Action` lifecycle string (or `\"\"`)."
client_action(c)=_onelab_client_action(c)
"""Define a batch of parameter records `(name => spec)` against the server —
the `check` arm of the solver-client lifecycle; returns the adopted values."""
client_check_parameters(c,defs)=_onelab_client_check_parameters(c,defs)
"Drain buffered async `(type, text)` server messages (INFO/WARNING/ERROR/PROGRESS)."
client_messages(c)=_onelab_client_messages(c)

end # module onelab

end # module
