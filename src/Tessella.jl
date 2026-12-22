"""
    Tessella

A Julia-native mesh generator with exact predicates, CAD modeling, size fields,
and boundary recovery. Production meshing requires no external mesher.

Pipeline (0-D → 3-D): exact predicates ([`Predicates`](@ref)) underpin a robust
2-D Delaunay/CDT/refinement core ([`Mesh2D`](@ref)), 1-D edge + surface meshing
([`Mesh1D`](@ref), [`MeshSurface`](@ref)) under size fields ([`SizeField`](@ref)),
and a 3-D Delaunay kernel + volume filling ([`Mesh3D`](@ref)), with quality/
optimization ([`Optimize`](@ref)), surface healing ([`Heal`](@ref)), and gmsh
`.msh` / STL I/O ([`IO`](@ref)). The top-level [`mesh_volume`](@ref) ties them
together and validates the resulting mesh or reports why generation failed.
"""
module Tessella

# ── Capability level ──────────────────────────────────────────────────────────
const TESSELLA_STAGE = 6

# ── Submodules ────────────────────────────────────────────────────────────────
include("core/FilePublish.jl")    # staged-output file modes
include("core/GmshLibm.jl")       # platform-libm shims for Gmsh/OCCT bit parity
include("core/Predicates.jl")     # adaptive exact orient/incircle/insphere + SoS
include("core/MeshTypes.jl")      # compact SoA mesh, topology, quality, CRC checksum
include("core/MeshPointLocation.jl") # robust finalized-simplex reference inversion and AABB lookup
include("core/MeshElementQuality.jl") # robust Gmsh-shaped linear-simplex quality queries
include("core/Transform.jl")      # validated affine mesh transformations
include("core/Elements.jl")       # general fixed-node Gmsh element/entity model + mixed MSH I/O
include("core/MeshEntityTopology.jl") # deterministic global edge and face catalogs
include("core/MeshQuadrature.jl") # bounded Gmsh-shaped reference quadrature
include("core/MeshReferenceGeometry.jl") # robust Gmsh-shaped linear-simplex Jacobians
include("core/FEMLinearSolvers.jl") # shared sparse native FEM solver
include("core/MeshFunctionSpaces.jl") # arbitrary-order nodal and order-one H1/simplex-H(curl) bases
include("meshing/WeightedMatching.jl") # checked BSD general minimum-cost matching
include("meshing/OrderedMatching.jl") # directed ordered perfect-matching adapter
include("meshing/Recombine.jl")   # deterministic triangle-to-quad surface recombination
include("meshing/Recombine3D.jl") # tet-to-hex volume recombination + trihedra
include("meshing/Refine.jl")      # deterministic one-level uniform simplex refinement
include("structured/StructuredNumerics.jl") # shared affine-grid numerical certificates
include("structured/Transfinite.jl") # validated four-sided planar transfinite patches
include("structured/TransfiniteCurve.jl") # Gmsh straight-curve transfinite laws
include("structured/TransfiniteTriangle.jl") # three-sided triangle/quad patches
include("structured/TransfiniteQuad.jl") # recombined four-sided quadrangle patches
include("structured/StructuredRecombine.jl") # shared recombined-volume emission/audit
include("structured/TransfiniteVolume.jl") # affine six-face transfinite volumes
include("structured/TransfinitePrism.jl") # affine five-face transfinite prisms
include("structured/StructuredQuadTri.jl") # transfinite boundary-diagonal transitions
include("structured/QuadToTri3D.jl") # Gmsh's general QuadToTri region mesher
include("structured/TransfiniteHex.jl") # affine six-face recombined hexahedra
include("meshing/ExactMesh3D.jl") # exact-coordinate (Rational{BigInt}) 3-D Delaunay
include("interfaces/IO.jl")       # .msh v2/v4 read/write, STL, .geo scan
include("meshing/Mesh2D.jl")      # 2-D Delaunay + CDT + Ruppert refinement
include("fields/SizeField.jl")    # size fields
include("meshing/Mesh1D.jl")      # graded 1-D edge meshing
include("meshing/PipelineSupport.jl") # top-level pipeline input/resource certificates
include("meshing/MeshSurface.jl") # planar / cylinder / parametric surface meshing
include("meshing/Mesh3D.jl")      # 3-D Delaunay + volume filling (+ multi-region)
include("meshing/BoundaryRecovery.jl") # flip-based boundary recovery for closed surfaces
include("meshing/RecoverCDT.jl")  # general conforming-Delaunay boundary recovery (exact)
include("meshing/Optimize.jl")    # tet quality report + Laplacian smoothing
include("meshing/Hxt.jl")         # HXT tetrahedral mesher (Mesh.Algorithm3D = 10)
include("geometry/Heal.jl")       # surface-defect detection ("heal, don't fail")
include("geometry/Geometry.jl")   # native constructive primitive surfaces
include("geometry/CAD.jl")        # native analytical geometry (surfaces + exact imprints), no OCC
include("geometry/NURBS.jl")      # native B-spline/NURBS evaluation
include("geometry/BRep.jl")       # ISO-10303-21 STEP / IGES classified-solid and NURBS import
include("meshing/HighOrder.jl")   # quadratic (P2) tet generation + type-11 I/O
include("meshing/Periodic.jl")    # periodic identification
include("meshing/MetisBisection.jl") # shared graph bisection for mesh and discrete surface partitions
include("geometry/Model.jl")      # tagged geometry/entity kernel
include("interfaces/StepExport.jl")
include("geometry/GeoExec.jl")    # bounded .geo execution
include("meshing/BoundaryLayer.jl") # prismatic and 2-D quad/fan boundary-layer extrusion
include("interfaces/Post.jl")     # views and plugins
include("interfaces/GeoUnrolled.jl") # .geo_unrolled (-0) serialization
include("interfaces/API.jl")      # model/mesh/option façade
include("interfaces/CLI.jl")      # command-line entry
include("interfaces/GUI.jl")      # headless GUI state machine
include("interfaces/GmshNames.jl") # Gmsh's Julia API names over API

using .MeshTypes: Mesh, validate, mesh_crc, tet_signed_volume, boundary_faces,
                  _throw_simplex_validation
using .Transform: affine_transform, translate_mesh, rotate_mesh, dilate_mesh, mirror_mesh
using .Elements: ElementSpec, MSH_CATALOG, msh_spec, msh_num_nodes, msh_dimension,
                 msh_order, msh_family, msh_type, msh_properties,
                 ElementBlock, ElementRef,
                 SpecialElementBlock, MixedEntity, MixedEntityData,
                 MshAncillarySection, MshDataSection,
                 MixedGhostElement, MixedPartitionData,
                 MixedPeriodicLink, MixedMesh,
                 mixed_crc, simplex_to_mixed, mixed_to_simplex, write_mixed_msh,
                 read_mixed_msh, lagrange_nodes, add_block!
using .Recombine: recombine_triangles
using .Refine: refine_uniform
using .Transfinite: mesh_transfinite_patch
using .TransfiniteCurve: transfinite_curve_parameters, transfinite_curve_hwall
using .TransfiniteTriangle: mesh_transfinite_triangle,
                           mesh_transfinite_triangle_patch,
                           mesh_transfinite_triangle_collapsed,
                           mesh_transfinite_triangle_collapsed_patch
using .TransfiniteQuad: mesh_transfinite_quad_patch
using .TransfiniteVolume: mesh_transfinite_volume
using .TransfinitePrism: mesh_transfinite_prism
using .TransfiniteHex: mesh_transfinite_hex
using .Model: GeoModel, add_point!, set_point_mesh_size!, add_line!, add_curve_loop!, add_plane_surface!,
              add_circle_arc!, add_ellipse_arc!, add_ruled_surface!,
              add_spline!, add_bspline!, add_bezier!, add_nurbs!,
              add_surface_loop!, add_volume!,
              add_box!, add_cylinder!, add_sphere!, add_cone!, add_torus!, boolean_volumes!,
              boolean_volumes_multi!,
              embed!, translate_volume!, dilate_volume!, rotate_volume!,
              ModelPeriodicConstraint, set_periodic!, model_periodic_constraints,
              model_periodic_nodes, model_to_mixed, add_physical_group!, mesh_model_surface,
              mesh_model_volume,
              set_transfinite_curve!, set_transfinite_surface!,
              set_transfinite_volume!, set_transfinite_automatic!,
              set_recombine!, set_smoothing!, set_reverse!, set_algorithm!,
              set_size_at_parametric_points!, set_size_from_boundary!,
              set_size_callback!, set_compound!, set_outward_orientation!,
              remove_constraints!, add_discrete_entity!, add_discrete_nodes!,
              add_discrete_elements!, add_homology_request!,
              clear_homology_requests!, set_order!, set_transfinite_tri!,
              model_discrete_entity,
              model_discrete_entities, DiscreteEntity
using .NURBS: NURBSCurve, NURBSSurface, nurbs_eval, bspline_basis
using .GeoExec: execute_geo, geo_entity_mesh
using .BoundaryLayer: mesh_boundary_layer, mesh_boundary_layer_2d, mesh_boundary_layer_filled
using .Periodic: periodic_identify, periodic_identify_affine
using .BRep: import_step, import_iges, import_nurbs_step, import_nurbs_iges,
                  export_iges_nurbs
using .SizeField: AbstractField, AbstractSizeField, AbstractAnisoField, ConstantSize, FunctionSize,
                  DistanceField, ThresholdField, BoxField, BallField, CylinderField,
                  FrustumField, MinSize, MaxSize,
                  BoundedSize, field_value, size_at, metric_at, build_geo_size_field,
                  build_geo_boundary_layer_fields,
                  Metric3, isotropic_metric, metric_size, metric_eigenvalues,
                  directional_size, metric_edge_length,
                  MathEvalField, MathEvalAnisoField, GradientField, LaplacianField,
                  MeanField, CurvatureField, MaxEigenHessianField, LonLatField, ParametricField,
                  StructuredField, RestrictField, ConstantField, ExtendField, OctreeField,
                  PostViewField, MinAnisoField, IntersectAnisoField, AttractorAnisoCurveField,
                  BoundaryLayerField, AutomaticMeshSizeField, ExternalProcessField
using .Mesh1D: mesh_segment
using .PipelineSupport:
    PIPELINE_DEFAULT_MAX_NODES as _PIPELINE_DEFAULT_MAX_NODES,
    PIPELINE_DEFAULT_MAX_TETS as _PIPELINE_DEFAULT_MAX_TETS,
    pipeline_float as _pipeline_float,
    pipeline_limit as _pipeline_limit,
    pipeline_seed as _pipeline_seed,
    pipeline_checked_mul as _pipeline_checked_mul,
    pipeline_prism_step as _pipeline_prism_step,
    pipeline_layer_count as _pipeline_layer_count,
    pipeline_z_levels as _pipeline_z_levels,
    certify_pipeline_planar_edges as _pipeline_certify_planar_edges,
    certify_pipeline_tet_edges as _pipeline_certify_tet_edges,
    pipeline_points2 as _pipeline_points2,
    pipeline_segments as _pipeline_segments
using .Mesh2D: constrained_delaunay, refine!, classify_interior, to_mesh
using .Mesh3D: tetrahedralize, tetrahedralize_multi, tetrahedralize_conforming, tetrahedralize_conforming_exact, tets_per_region, mesh_box, mesh_box_regions, BoxRegion, recover_boundary, mesh_boolean, mesh_sized_conforming, mesh_cylinder, refine_to_size
using .RecoverCDT: recover_boundary_cdt, recover_partition_cdt, mesh_sized_cdt
using .Optimize: smooth_laplacian, smooth_odt, smooth_optimize, remove_slivers, mesh_quality
using .Heal: is_meshable
using .HighOrder: P2Mesh, P2SegMesh, P2TriMesh, p2_segmesh, p2_tetmesh,
                  p2_trimesh, p2_seg_length, p2_volume, p2_tri_area,
                  write_msh_p2, curve_to_curve!, curve_to_cylinder!,
                  curve_to_surface!, p2_min_jacobian, p2_seg_min_jacobian,
                  p2_tri_min_jacobian

# Install Mesh3D's exact-recovery extension only after both modules and their
# public types are available, avoiding a Mesh3D ↔ RecoverCDT include cycle.
Mesh3D._recover_boundary_exact(surface::Mesh) = recover_boundary_cdt(surface)
Mesh3D._recover_constrained_exact(surface::Mesh, points, segments, facets) =
    RecoverCDT._recover_constrained(surface, points, segments, facets, RecoverCDT._recovery_limits(
        "recover_constrained_cdt"), "recover_constrained_cdt")
Mesh3D._recover_partition_exact(surfaces::AbstractVector{Mesh}) = recover_partition_cdt(surfaces)

export mesh_volume, mesh_planar, mesh_sized_extrude, mesh_sized, refine_to_size, stage
# curated re-exports of the public API
export Mesh, validate, mesh_crc, mesh_quality, is_meshable
export gridap_model

"""
    gridap_model(source; identify_periodic=true)

Construct a Gridap discrete model from a mixed mesh, a simplex mesh, or an
MSH file. Load the optional Julia package Gridap with `using Gridap` first.
The conversion runs directly on Tessella's connectivity and physical groups
without an external mesher, GridapGmsh, or a global meshing session.

Use one complete Lagrange simplex type for the top-dimensional cells. Local
node permutations follow the sorted corner vertices, including the edge
nodes of curved tetrahedra. Periodic links identify vertices in the topology
while preserving the physical coordinates of both sides. For a Bloch or
Floquet solver that applies its own phase, pass `identify_periodic=false`
to retain separate boundary tags and degrees of freedom. An edge or face is
identified with its image only when a single link of at least its dimension
maps all of its corners, so each link must list the whole closure of its
slave entity, as Gmsh and Tessella write them. The converter
still checks the supplied periodic geometry. Invalid cells,
inconsistent high-order nodes on shared edges and faces, ambiguous periodic
edge or face identifications and unmatched tagged faces raise an error. A physical
group without a name is addressed as `"dim:tag"`. Groups with the same
name share one Gridap tag, ordered by the lowest physical number in the
highest dimension that uses that name.
"""
function gridap_model end
export affine_transform, translate_mesh, rotate_mesh, dilate_mesh, mirror_mesh
export ElementSpec, MSH_CATALOG, msh_spec, msh_num_nodes, msh_dimension, msh_order,
       msh_family, msh_type, msh_properties,
       ElementBlock, ElementRef, SpecialElementBlock, MixedEntity,
       MixedEntityData, MixedPeriodicLink, MixedMesh, mixed_crc,
       simplex_to_mixed, mixed_to_simplex,
       write_mixed_msh, read_mixed_msh, lagrange_nodes, add_block!
export recombine_triangles
export refine_uniform
export mesh_transfinite_patch
export transfinite_curve_parameters, transfinite_curve_hwall
export mesh_transfinite_triangle
export mesh_transfinite_triangle_patch
export mesh_transfinite_triangle_collapsed
export mesh_transfinite_triangle_collapsed_patch
export mesh_transfinite_quad_patch
export mesh_transfinite_volume
export mesh_transfinite_prism
export mesh_transfinite_hex
export GeoModel, add_point!, set_point_mesh_size!, add_line!, add_curve_loop!, add_plane_surface!, add_box!
export add_circle_arc!, add_ellipse_arc!, add_ruled_surface!
export add_spline!, add_bspline!, add_bezier!, add_nurbs!
export add_surface_loop!, add_volume!
export add_cylinder!, add_sphere!, add_cone!, add_torus!, boolean_volumes!, boolean_volumes_multi!
export embed!, translate_volume!, dilate_volume!, rotate_volume!
export ModelPeriodicConstraint, set_periodic!, model_periodic_constraints,
       model_periodic_nodes, model_to_mixed
export add_physical_group!, mesh_model_surface, mesh_model_volume
export NURBSCurve, NURBSSurface, nurbs_eval, bspline_basis
export execute_geo, geo_entity_mesh, mesh_boundary_layer,
       mesh_boundary_layer_2d,
       mesh_boundary_layer_filled, periodic_identify, periodic_identify_affine
export import_step, import_iges, import_nurbs_step, import_nurbs_iges, export_iges_nurbs
export AbstractField, AbstractSizeField, AbstractAnisoField, ConstantSize, FunctionSize, DistanceField,
       ThresholdField, BoxField, BallField, CylinderField, FrustumField,
       MinSize, MaxSize, BoundedSize, field_value, size_at, metric_at, Metric3,
       isotropic_metric, metric_size, metric_eigenvalues, directional_size,
       metric_edge_length
export MathEvalField, MathEvalAnisoField, GradientField, LaplacianField, MeanField,
       CurvatureField, MaxEigenHessianField, LonLatField, ParametricField, StructuredField,
       RestrictField, ConstantField, ExtendField, OctreeField, PostViewField,
       MinAnisoField, IntersectAnisoField, AttractorAnisoCurveField, BoundaryLayerField,
       AutomaticMeshSizeField, ExternalProcessField
export build_geo_size_field, build_geo_boundary_layer_fields
export tetrahedralize, tetrahedralize_multi, tetrahedralize_conforming, tetrahedralize_conforming_exact, tets_per_region, mesh_box, mesh_box_regions, BoxRegion, recover_boundary, recover_boundary_cdt, recover_partition_cdt, mesh_sized_cdt, mesh_boolean, mesh_sized_conforming, mesh_cylinder, smooth_laplacian, smooth_odt, smooth_optimize, remove_slivers
export P2Mesh, P2SegMesh, P2TriMesh, p2_segmesh, p2_tetmesh, p2_trimesh,
       p2_seg_length, p2_volume, p2_tri_area,
       write_msh_p2, curve_to_curve!, curve_to_cylinder!, curve_to_surface!,
       p2_min_jacobian, p2_seg_min_jacobian, p2_tri_min_jacobian

"""
    stage() -> Int

Capability level supported by this build.
"""
stage() = TESSELLA_STAGE

function _planar_entity_context(value,caller::AbstractString)
    value===nothing && return nothing
    value isa Tuple && length(value)==2 && value[1] isa Integer && value[2] isa Integer ||
        throw(ArgumentError("$caller: entity context must be nothing or a (dimension, tag) integer tuple"))
    (value[1] isa Bool || value[2] isa Bool) && throw(ArgumentError(
        "$caller: entity dimension and tag must not be Bool"))
    dim=try Int(value[1]) catch err
        err isa InterruptException && rethrow()
        err isa InexactError || rethrow()
        throw(ArgumentError("$caller: entity dimension is outside the platform Int range"))
    end
    tag=try Int(value[2]) catch err
        err isa InterruptException && rethrow()
        err isa InexactError || rethrow()
        throw(ArgumentError("$caller: entity tag is outside the platform Int range"))
    end
    dim in 0:3 || throw(ArgumentError("$caller: entity dimension must be in 0:3"))
    tag>0 || throw(ArgumentError("$caller: entity tag must be positive"))
    return (dim,tag)
end

function _planar_vertex_context(spec,npoints::Int,index::Int,p)
    spec===nothing && return nothing
    raw=if spec isa Tuple
        spec
    elseif spec isa AbstractVector
        length(spec)==npoints || throw(ArgumentError(
            "mesh_planar: vertex_entities must have one entry per input point"))
        spec[index]
    elseif spec isa AbstractDict
        haskey(spec,index) || throw(ArgumentError(
            "mesh_planar: vertex_entities has no entry for point $index"))
        spec[index]
    elseif applicable(spec,index,p)
        spec(index,p)
    else
        throw(ArgumentError(
            "mesh_planar: vertex_entities must be a point-entity tuple, per-point vector/dictionary, or callable (index, p)"))
    end
    context=_planar_entity_context(raw,"mesh_planar point $index")
    (context===nothing || context[1]==0) || throw(ArgumentError(
        "mesh_planar: vertex_entities point $index must have dimension 0"))
    return context
end

function _mesh_sized_vertex_context(spec,npoints::Int,index::Int,p)
    spec===nothing && return nothing
    raw=if spec isa Tuple
        spec
    elseif spec isa AbstractVector
        length(spec)==npoints || throw(ArgumentError(
            "mesh_sized: vertex_entities must have one entry per surface point"))
        spec[index]
    elseif spec isa AbstractDict
        get(spec,index,nothing)
    elseif applicable(spec,index,p)
        spec(index,p)
    else
        throw(ArgumentError(
            "mesh_sized: vertex_entities must be a point-entity tuple, per-surface-point vector/dictionary, or callable (index, p)"))
    end
    context=_planar_entity_context(raw,"mesh_sized surface point $index")
    (context===nothing || context[1]==0) || throw(ArgumentError(
        "mesh_sized: vertex_entities point $index must have dimension 0"))
    return context
end

function _planar_boundary_context(spec,nsegments::Int,index::Int,p,q,fallback)
    spec===nothing && return fallback
    raw = if spec isa Tuple
        spec
    elseif spec isa AbstractVector
        length(spec)==nsegments || throw(ArgumentError(
            "mesh_planar: boundary_entities must have one entry per segment"))
        spec[index]
    elseif spec isa AbstractDict
        haskey(spec,index) || throw(ArgumentError(
            "mesh_planar: boundary_entities has no entry for segment $index"))
        spec[index]
    elseif applicable(spec,index,p,q)
        spec(index,p,q)
    else
        throw(ArgumentError(
            "mesh_planar: boundary_entities must be an entity tuple, per-segment vector/dictionary, or callable (index, p, q)"))
    end
    return _planar_entity_context(raw,"mesh_planar boundary segment $index")
end

function _grade_planar_constraints(xs::Vector{Float64},ys::Vector{Float64},segments,
                                   field::AbstractSizeField,face_entity,boundary_entities,
                                   vertex_entities)
    outx=copy(xs);outy=copy(ys);outsegments=Tuple{Int,Int}[]
    npoints=length(xs);nsegments=length(segments)
    for (index,segment) in pairs(segments)
        a=Int(segment[1]);b=Int(segment[2])
        (1<=a<=npoints && 1<=b<=npoints && a!=b) || throw(ArgumentError(
            "mesh_planar: segment $index has invalid endpoints ($a,$b) for $npoints points"))
        p=(xs[a],ys[a],0.0);q=(xs[b],ys[b],0.0)
        edge_entity=_planar_boundary_context(boundary_entities,nsegments,Int(index),
                                             p,q,face_entity)
        begin_entity=_planar_vertex_context(vertex_entities,npoints,a,p)
        end_entity=_planar_vertex_context(vertex_entities,npoints,b,q)
        points,_=mesh_segment(p,q,field;entity=edge_entity,
                              endpoint_entities=(begin_entity,end_entity))
        previous=a
        @inbounds for k in 2:length(points)-1
            length(outx)<typemax(Int32) || throw(ArgumentError(
                "mesh_planar: graded boundary node count exceeds Int32 indexing"))
            push!(outx,points[k][1]);push!(outy,points[k][2])
            current=length(outx)
            push!(outsegments,(previous,current));previous=current
        end
        push!(outsegments,(previous,b))
    end
    return outx,outy,outsegments
end

# refine!'s default step budget (300k Steiner points) caps a max_area-driven
# mesh near 600k triangles; scale it with the bounding-box area / max_area.
function _planar_refine_steps(xs::AbstractVector{Float64}, ys::AbstractVector{Float64}, area::Float64)
    steps = 300_000
    (isfinite(area) && !isempty(xs)) || return steps
    bx = extrema(xs); by = extrema(ys)
    estimate = 4 * (bx[2] - bx[1]) * (by[2] - by[1]) / area
    isfinite(estimate) && (steps = max(steps, ceil(Int, min(estimate, 1.0e12))))
    return steps
end

"""
    mesh_planar(xs, ys, segments; min_angle_deg=25.0, max_area=Inf, rng_seed=1,
                field=nothing, entity=nothing, boundary_entities=nothing,
                vertex_entities=nothing) -> Mesh

Quality 2-D triangle mesh of the planar straight-line graph (points `(xs,ys)` +
constraint `segments`, `(i,j)` index pairs): constrained-Delaunay triangulate,
Ruppert-refine to the angle/area bound and optional [`AbstractSizeField`](@ref),
keep the interior of the constrained domain, and return a validated 2-D
[`Mesh`](@ref) (nodes carry `z = 0`). The domain boundary must be closed
constrained loops. Coordinates may use any finite real element type and are
converted to owned `Float64` vectors; Boolean coordinates are rejected.
`entity` classifies interior field queries. `boundary_entities`
can separately classify each input constraint as one entity tuple, a vector or
dictionary keyed by segment index, or a callable `(index, p, q) -> entity`; this
is required for curve-sensitive `Restrict` and `Constant` fields.
`vertex_entities` similarly accepts a point entity, per-point vector/dictionary,
or `(index, p) -> entity` callable and applies Gmsh's endpoint size rule. This is
the 2-D counterpart of [`mesh_volume`](@ref).
"""
function mesh_planar(xs::AbstractVector, ys::AbstractVector,
                     segments::AbstractVector;
                     min_angle_deg=25.0, max_area=Inf, rng_seed=1,
                     field=nothing, entity=nothing,
                     boundary_entities=nothing,vertex_entities=nothing)
    angle = _pipeline_float(min_angle_deg, "mesh_planar", "min_angle_deg")
    0 <= angle < 60 || throw(ArgumentError(
        "mesh_planar: min_angle_deg must lie in [0, 60)"))
    area = _pipeline_float(
        max_area, "mesh_planar", "max_area"; allow_positive_inf=true)
    area > 0 || throw(ArgumentError(
        "mesh_planar: max_area must be positive or Inf"))
    seed = _pipeline_seed(rng_seed, "mesh_planar", typemax(UInt64))
    (field === nothing || field isa AbstractSizeField) || throw(ArgumentError(
        "mesh_planar: field must be nothing or an AbstractSizeField"))
    converted_x, converted_y = _pipeline_points2(xs, ys, "mesh_planar")
    converted_segments = _pipeline_segments(
        segments, length(converted_x), "mesh_planar")
    face_entity=_planar_entity_context(entity,"mesh_planar")
    if field===nothing
        (boundary_entities===nothing && vertex_entities===nothing) ||
            throw(ArgumentError(
                "mesh_planar: boundary_entities and vertex_entities require a size field"))
        mesh_xs=converted_x;mesh_ys=converted_y;mesh_segments=converted_segments
    else
        mesh_xs,mesh_ys,mesh_segments=_grade_planar_constraints(
            converted_x,converted_y,converted_segments,field,face_entity,
            boundary_entities,vertex_entities)
    end
    T = constrained_delaunay(mesh_xs, mesh_ys, mesh_segments; rng_seed=seed)
    sizefn = (field===nothing || field isa AbstractAnisoField) ? nothing :
             (x,y)->size_at(field,x,y,0.0,face_entity)
    edgefn = field isa AbstractAnisoField ?
             (ax,ay,bx,by)->metric_edge_length(field,(ax,ay,0.0),(bx,by,0.0);
                                                    entity=face_entity) : nothing
    interior = refine!(T; min_angle_deg=angle, max_area=area,
                       size=sizefn,edge_metric=edgefn,
                       maxsteps=_planar_refine_steps(mesh_xs,mesh_ys,area))
    m = to_mesh(T; interior=interior)
    size(m.tris, 2) > 0 ||
        throw(ArgumentError("mesh_planar: constrained boundary encloses no triangles"))
    diag = validate(m)
    diag.ok || _throw_simplex_validation("mesh_planar", diag.messages)
    return m
end

"""
    mesh_sized_extrude(xs, ys, segments, z0, z1; hmax, min_angle_deg=25.0,
                       max_nodes=10_000_000, max_tets=60_000_000) -> Mesh

**Uniform size-controlled** tet mesh of the prismatic (extruded) domain whose
cross-section is the polygon `(xs, ys)` with boundary/hole `segments`, extruded from
`z=z0` to `z=z1`, with a **guaranteed maximum edge length `≤ hmax`**. The cross-section
is meshed by the size-controlled 2-D Ruppert mesher (edges `≤ hmax/√2`), then extruded
with a conservative exact-dyadic ceiling of the axial span over that Float64 step;
each triangular prism is split into three tets by a
**column-global-index diagonal rule**, so every shared quad face picks the same diagonal
in both incident prisms — the result is **conforming** (no face shared by >2 tets),
watertight, provably valid (each tet oriented positive), and of **exact volume**
(area(polygon)·(z1−z0), boundary preserved — no jitter). The `√2` factor bounds the
prism face-diagonal `√(edge²+layer²) ≤ hmax`.

`max_nodes` and `max_tets` are nonnegative resource ceilings. The minimum
possible output is checked before the coordinate vectors are read; exact output
counts are checked before the dense 3-D arrays are allocated.

Handles **non-convex** cross-sections and polygons with holes (via the `segments`
constrained-Delaunay + interior classification). This is the extruded/prismatic case of
uniform sizing on an arbitrary domain — complementing [`mesh_box`](@ref) (box) and
[`mesh_cylinder`](@ref) (cylinder). For a general closed faceted surface, use
[`mesh_sized`](@ref).
"""
function mesh_sized_extrude(xs::AbstractVector, ys::AbstractVector,
                            segments::AbstractVector,
                            z0, z1; hmax, min_angle_deg=25.0,
                            max_nodes=_PIPELINE_DEFAULT_MAX_NODES,
                            max_tets=_PIPELINE_DEFAULT_MAX_TETS)
    node_limit = _pipeline_limit(
        max_nodes, "mesh_sized_extrude", "max_nodes", typemax(Int32))
    tet_limit = _pipeline_limit(
        max_tets, "mesh_sized_extrude", "max_tets", typemax(Int32))
    hm = _pipeline_float(hmax, "mesh_sized_extrude", "hmax")
    za = _pipeline_float(z0, "mesh_sized_extrude", "z0")
    zb = _pipeline_float(z1, "mesh_sized_extrude", "z1")
    angle = _pipeline_float(
        min_angle_deg, "mesh_sized_extrude", "min_angle_deg")
    hm > 0 || throw(ArgumentError("mesh_sized_extrude: hmax must be positive"))
    zb > za || throw(ArgumentError("mesh_sized_extrude: z1 must be greater than z0"))
    0 <= angle < 60 || throw(ArgumentError(
        "mesh_sized_extrude: min_angle_deg must lie in [0, 60)"))
    h2 = _pipeline_prism_step(hm)                         # hypot(h2,h2) ≤ hmax
    nz = _pipeline_layer_count(za, zb, h2)
    levels=try Base.checked_add(nz,1) catch err
        err isa InterruptException && rethrow()
        throw(ArgumentError("mesh_sized_extrude: axial layer count overflows Int"))
    end
    minimum_nodes = _pipeline_checked_mul(
        "mesh_sized_extrude", "minimum node", levels, 3)
    minimum_tets = _pipeline_checked_mul(
        "mesh_sized_extrude", "minimum tetrahedron", 3, nz)
    minimum_nodes <= node_limit || throw(ArgumentError(
        "mesh_sized_extrude: at least $minimum_nodes nodes exceed " *
        "max_nodes=$node_limit"))
    minimum_tets <= tet_limit || throw(ArgumentError(
        "mesh_sized_extrude: at least $minimum_tets tetrahedra exceed " *
        "max_tets=$tet_limit"))
    z_levels = _pipeline_z_levels(za, zb, nz, hm)
    converted_x, converted_y = _pipeline_points2(
        xs, ys, "mesh_sized_extrude")
    converted_segments = _pipeline_segments(
        segments, length(converted_x), "mesh_sized_extrude")
    max_area = 0.5*h2*h2
    max_area > 0 || throw(ArgumentError(
        "mesh_sized_extrude: transverse area bound underflows Float64"))
    T2 = constrained_delaunay(converted_x, converted_y, converted_segments)
    interior = refine!(T2; min_angle_deg=angle, max_area=max_area, size=(cx,cy)->h2)
    m2 = to_mesh(T2; interior=interior)                    # 2-D mesh: coords (z=0), tris
    cross_diagnostic = validate(m2)
    cross_diagnostic.ok || _throw_simplex_validation(
        "mesh_sized_extrude cross-section", cross_diagnostic.messages)
    nv2 = size(m2.coords, 2)
    nv2 >= 3 && size(m2.tris, 2) >= 1 ||
        throw(ArgumentError(
            "mesh_sized_extrude: cross-section encloses no interior triangles"))
    _pipeline_certify_planar_edges(m2, h2)
    nout = _pipeline_checked_mul(
        "mesh_sized_extrude", "node", levels, nv2)
    ntout = _pipeline_checked_mul(
        "mesh_sized_extrude", "tetrahedron", 3, size(m2.tris,2), nz)
    nout<=typemax(Int32) || throw(ArgumentError("mesh_sized_extrude: $nout nodes exceed Int32"))
    ntout<=typemax(Int32) || throw(ArgumentError(
        "mesh_sized_extrude: $ntout tetrahedra exceed the Int32 topology limit"))
    nout<=node_limit || throw(ArgumentError(
        "mesh_sized_extrude: $nout nodes exceed max_nodes=$node_limit"))
    ntout<=tet_limit || throw(ArgumentError(
        "mesh_sized_extrude: $ntout tetrahedra exceed max_tets=$tet_limit"))
    coords = Matrix{Float64}(undef, 3, nout)
    @inbounds for k in 0:nz, i in 1:nv2
        id = k*nv2 + i
        coords[1,id] = m2.coords[1,i]
        coords[2,id] = m2.coords[2,i]
        coords[3,id] = z_levels[k + 1]
    end
    _n(id) = @inbounds (coords[1,id], coords[2,id], coords[3,id])
    tets = Matrix{Int32}(undef, 4, ntout); col = 0
    @inbounds for ti in 1:size(m2.tris,2)
        v = sort!(Int[m2.tris[1,ti], m2.tris[2,ti], m2.tris[3,ti]])   # v[1]<v[2]<v[3] (column-index rule)
        for k in 0:nz-1
            b1=k*nv2+v[1]; b2=k*nv2+v[2]; b3=k*nv2+v[3]
            t1=(k+1)*nv2+v[1]; t2=(k+1)*nv2+v[2]; t3=(k+1)*nv2+v[3]
            for te in ((b1,b2,b3,t3), (b1,b2,t3,t2), (b1,t2,t3,t1))
                a,b,c,d = te
                signed_volume=tet_signed_volume(_n(a),_n(b),_n(c),_n(d))
                (isfinite(signed_volume) && signed_volume != 0) ||
                    throw(ArgumentError(
                        "mesh_sized_extrude: represented tetrahedron $(col + 1) " *
                        "does not have a finite nonzero Float64 volume"))
                signed_volume < 0 && ((c,d) = (d,c))       # orient positive
                col += 1; tets[1,col]=a; tets[2,col]=b; tets[3,col]=c; tets[4,col]=d
            end
        end
    end
    col == ntout || throw(ErrorException(
        "mesh_sized_extrude: internal tetrahedron count invariant failed"))
    _pipeline_certify_tet_edges(coords, tets, hm)
    m = Mesh(coords; tets=tets)
    diag = validate(m)
    diag.ok || _throw_simplex_validation("mesh_sized_extrude", diag.messages)
    return m
end

"""
    mesh_sized(surface::Mesh; hmax) -> Mesh
    mesh_sized(surface::Mesh; field) -> Mesh
    mesh_sized(surface::Mesh, field::AbstractSizeField) -> Mesh

Size-controlled tet mesh of the domain enclosed by an arbitrary closed triangulated
`surface` (curved or polyhedral, convex or non-convex).  Pass exactly one of a uniform
`hmax` or a spatial [`AbstractSizeField`](@ref).  Uniform sizing guarantees maximum edge
length `≤ hmax`; field sizing enforces each edge against the minimum field value sampled
at its endpoints and midpoint. Two stages:

1. **Fill** — [`tetrahedralize`](@ref) (Delaunay + ray-cast interior classification)
   gives a valid conforming tet mesh of the domain; if that is not watertight (a
   non-convex boundary the Delaunay restriction misses), [`recover_boundary`](@ref) is
   used instead.
2. **Size** — [`refine_to_size`](@ref) longest-edge-bisects the fill until every edge is
   `≤ hmax`. Bisection is conforming, validity/volume-preserving, and terminating, so the
   result is a valid, watertight, conforming mesh with `maxedge ≤ hmax` at the domain's
   own (faceted-surface) volume.

Verified on convex boxes, spheres, conical frusta, and a non-convex L-prism (guaranteed
`maxedge ≤ hmax`, valid, watertight, conforming). Returns the mesh, or throws an explicit
blocker if the surface cannot be filled watertight (never a silently bad mesh). For
axis-aligned boxes prefer [`mesh_box`](@ref) and for extrusions [`mesh_sized_extrude`](@ref)
(exact boundary, no faceting); `mesh_sized` is the general fallback for arbitrary surfaces.
`entity` and `entity_resolver` have the classification semantics documented by
[`refine_to_size`](@ref); actual boundary faces and represented segment chains
inherit input surface tags before field refinement. A retriangulated face that
crosses incompatible source tags, or an unrecovered segment, is an explicit
blocker. `vertex_entities`
classifies the input surface vertices as point entities. It accepts one `(0,tag)`
tuple, a per-surface-point vector, a sparse dictionary keyed by point index, or a
callable `(index, point) -> entity`; point classifications are remapped through
the conforming fill and used to seed the original classified boundary edges;
the point value is not recursively imposed on the resulting child edges.
"""
function mesh_sized(surface::Mesh; hmax=nothing,
                    field=nothing, entity=nothing,
                    entity_resolver=nothing,vertex_entities=nothing)
    (hmax===nothing) == (field===nothing) &&
        throw(ArgumentError("mesh_sized: pass exactly one of hmax or field"))
    (field === nothing || field isa AbstractSizeField) || throw(ArgumentError(
        "mesh_sized: field must be nothing or an AbstractSizeField"))
    target = if hmax===nothing
        field::AbstractSizeField
    else
        hm=_pipeline_float(hmax,"mesh_sized","hmax")
        hm>0 || throw(ArgumentError("mesh_sized: hmax must be positive"))
        ConstantSize(hm)
    end
    m0,mapping = _attach_surface_classification(
        _conforming_fill(surface;caller="mesh_sized"),surface,"mesh_sized")
    point_contexts=if vertex_entities===nothing
        nothing
    else
        contexts=Vector{Union{Nothing,Tuple{Int,Int}}}(nothing,size(m0.coords,2))
        @inbounds for index in axes(surface.coords,2)
            point=(surface.coords[1,index],surface.coords[2,index],surface.coords[3,index])
            contexts[mapping[index]]=_mesh_sized_vertex_context(
                vertex_entities,size(surface.coords,2),index,point)
        end
        contexts
    end
    m = refine_to_size(m0,target;entity=entity,entity_resolver=entity_resolver,
                       vertex_entities=point_contexts)
    diag = validate(m)
    diag.ok || throw(ErrorException("mesh_sized: refinement produced an invalid mesh — " * join(diag.messages, "; ")))
    return m
end

mesh_sized(surface::Mesh,field::AbstractSizeField;entity=nothing,
           entity_resolver=nothing,vertex_entities=nothing)=
    mesh_sized(surface;field=field,entity=entity,entity_resolver=entity_resolver,
               vertex_entities=vertex_entities)

function mesh_sized(surface::Mesh, field; entity=nothing,
                    entity_resolver=nothing, vertex_entities=nothing)
    field isa AbstractSizeField || throw(ArgumentError(
        "mesh_sized: positional field must be an AbstractSizeField"))
    return mesh_sized(surface; field=field, entity=entity,
                      entity_resolver=entity_resolver,
                      vertex_entities=vertex_entities)
end

@inline _classification_coord_key(x::Float64,y::Float64,z::Float64)=
    (x==0 ? 0.0 : x,y==0 ? 0.0 : y,z==0 ? 0.0 : z)

@inline _classification_cross2(a,b,c)=
    (b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1])

function _classification_area2(polygon)
    area=zero(Rational{BigInt})
    for i in eachindex(polygon)
        a=polygon[i];b=polygon[mod1(i+1,length(polygon))]
        area+=a[1]*b[2]-a[2]*b[1]
    end
    return abs(area)
end

# Exact projected intersection area: half-plane clipping retains boundary-only
# contact as zero area, so neighboring source tags do not claim the same face.
function _classification_overlap2(face,source)
    polygon=collect(face)
    winding=sign(_classification_cross2(source...))
    for i in 1:3
        isempty(polygon) && break
        a=source[i];b=source[mod1(i+1,3)]
        clipped=empty(polygon)
        previous=last(polygon)
        dp=winding*_classification_cross2(a,b,previous)
        for current in polygon
            dc=winding*_classification_cross2(a,b,current)
            if (dp>=0)!=(dc>=0)
                fraction=dp/(dp-dc)
                push!(clipped,(previous[1]+fraction*(current[1]-previous[1]),
                               previous[2]+fraction*(current[2]-previous[2])))
            end
            dc>=0 && push!(clipped,current)
            previous=current;dp=dc
        end
        polygon=clipped
    end
    return _classification_area2(polygon)
end

using .MeshPointLocation: BoxTree, any_box_hit
function _surface_triangle_tree(surface)
    corners=[ntuple(i->MeshTypes.node(surface,surface.tris[i,t]),3) for t in axes(surface.tris,2)]
    return BoxTree([min.(c...) for c in corners],[max.(c...) for c in corners])
end

function _classified_boundary_face(volume,surface,face,caller;triangles=_surface_triangle_tree(surface))
    points=ntuple(i->MeshTypes.node(volume,face[i]),3)
    drop=Mesh3D._rb_drop(points...)
    projected=ntuple(i->Mesh3D._rbproj2(Rational{BigInt}.(points[i]),drop),3)
    target=_classification_area2(projected)
    covered=zero(target);owner=nothing;winding=0
    near=Int[]
    any_box_hit(t->(push!(near,t);false),triangles,min.(points...),max.(points...))
    for t in sort!(near)
        source=ntuple(i->MeshTypes.node(surface,surface.tris[i,t]),3)
        all(p->Predicates.orient3(points...,p)==0,source) || continue
        projected_source=ntuple(i->Mesh3D._rbproj2(Rational{BigInt}.(source[i]),drop),3)
        overlap=_classification_overlap2(projected,projected_source)
        overlap>0 || continue
        tag=surface.tri_tag[t]
        (owner===nothing || owner==tag) || throw(ErrorException(
            "$caller: boundary face $face crosses incompatible surface tags $owner and $tag"))
        owner=tag;covered+=overlap
        winding=sign(_classification_cross2(projected_source...))
    end
    (owner!==nothing && covered==target) || throw(ErrorException(
        "$caller: boundary face $face is not exactly covered by the source surface"))
    oriented=sign(_classification_cross2(projected...))==winding ? face :
        (face[1],face[3],face[2])
    return oriented,owner
end

function _attach_surface_classification(volume::Mesh,surface::Mesh,
                                        caller::AbstractString)
    ids=Dict{NTuple{3,Float64},Int32}()
    @inbounds for i in axes(volume.coords,2)
        key=_classification_coord_key(volume.coords[1,i],volume.coords[2,i],
                                      volume.coords[3,i])
        haskey(ids,key) && throw(ErrorException(
            "$caller: conforming fill contains duplicate represented coordinates"))
        ids[key]=Int32(i)
    end
    mapping=Vector{Int32}(undef,size(surface.coords,2))
    @inbounds for i in eachindex(mapping)
        key=_classification_coord_key(surface.coords[1,i],surface.coords[2,i],
                                      surface.coords[3,i])
        mapped=get(ids,key,Int32(0))
        mapped!=0 || throw(ErrorException(
            "$caller: conforming fill did not preserve surface vertex $i at $key"))
        mapping[i]=mapped
    end
    segments=NTuple{2,Int32}[];segment_tags=Int32[]
    if size(surface.segs,2)>0
        edges=MeshTypes.unique_edges(Matrix{Int32}(undef,3,0),volume.tets)
        xs=volume.coords[1,:];ys=volume.coords[2,:];zs=volume.coords[3,:]
        points=Mesh3D._rb_point_tree(xs,ys,zs)
        for s in axes(surface.segs,2)
            a=mapping[surface.segs[1,s]];b=mapping[surface.segs[2,s]]
            chain=Mesh3D._rb_subsegments(points,xs,ys,zs,a,b)
            for edge in chain
                MeshTypes._sort2(edge...) in edges || throw(ErrorException(
                    "$caller: surface segment $s is not represented by tetrahedron edges"))
                length(segments)<typemax(Int32) || throw(ArgumentError(
                    "$caller: classified segment count exceeds Int32"))
                push!(segments,edge);push!(segment_tags,surface.seg_tag[s])
            end
        end
    end
    S=Matrix{Int32}(undef,2,length(segments))
    for (s,edge) in pairs(segments);S[:,s].=edge;end
    boundary=Set(first(boundary_faces(volume.tets)))
    faces=NTuple{3,Int32}[];face_tags=Int32[]
    for t in axes(surface.tris,2)
        face=ntuple(i->mapping[surface.tris[i,t]],3)
        key=MeshTypes._sort3(face...)
        if key in boundary
            push!(faces,face);push!(face_tags,surface.tri_tag[t])
            delete!(boundary,key)
        end
    end
    triangles=_surface_triangle_tree(surface)
    for face in sort!(collect(boundary))
        oriented,tag=_classified_boundary_face(volume,surface,face,caller;triangles)
        push!(faces,oriented);push!(face_tags,tag)
    end
    F=Matrix{Int32}(undef,3,length(faces))
    for (t,face) in pairs(faces);F[:,t].=face;end
    out=Mesh(copy(volume.coords);segs=S,tris=F,tets=copy(volume.tets),
             seg_tag=segment_tags,tri_tag=face_tags,
             tet_tag=copy(volume.tet_tag))
    diagnostic=validate(out)
    diagnostic.ok || throw(ErrorException(
        "$caller: classified conforming fill is invalid — "*join(diagnostic.messages,"; ")))
    return out,mapping
end

# Fill a closed PLC without ever accepting a convex-hull cap as its boundary.
# `tetrahedralize` owns the restriction, star-shaped fan, exact-CDT recovery, and
# bounded Float64 fallback, and returns only after Mesh3D's exact geometric gate.
function _conforming_fill(surface::Mesh; caller::AbstractString,
                          rng_seed::Integer=1, optimize::Bool=false)
    try
        return tetrahedralize(surface; rng_seed=rng_seed, optimize=optimize)
    catch err
        err isa InterruptException && rethrow()
        if err isa ArgumentError
            throw(ArgumentError(
                "$caller: could not construct a conforming volume mesh — " *
                sprint(showerror, err)))
        end
        err isa ErrorException || rethrow()
        throw(ErrorException(
            "$caller: could not construct a conforming volume mesh — " *
            sprint(showerror, err)))
    end
end

"""
    mesh_volume(surface; smooth=true, smooth_iters=5, optimize=false,
                rng_seed=1, check=true) -> Mesh

Robust volume mesh of the closed triangulated `surface`, with the "always-valid or
explicit blocker" contract: the surface is first screened by [`is_meshable`](@ref)
(unless `check=false`); a defect raises an `ArgumentError` carrying the precise
[`Tessella.Heal.SurfaceReport`](@ref) — never a silent bad mesh. Otherwise an initial
[`tetrahedralize`](@ref) fill must pass the exact PLC-boundary conformity gate; a
non-conforming convex-hull cap falls through [`recover_boundary`](@ref) and then
[`recover_boundary_cdt`](@ref). If `smooth`, the conforming fill is Laplacian-smoothed
([`smooth_laplacian`](@ref)). `smooth`, `optimize`, and `check` are Boolean;
`smooth_iters` is nonnegative and `rng_seed` must fit the platform `Int` range.
The result is `validate`-checked before return.
"""
function mesh_volume(surface::Mesh; smooth=true, smooth_iters=5,
                     optimize=false, rng_seed=1, check=true)
    smooth isa Bool || throw(ArgumentError("mesh_volume: smooth must be Bool"))
    optimize isa Bool || throw(ArgumentError("mesh_volume: optimize must be Bool"))
    check isa Bool || throw(ArgumentError("mesh_volume: check must be Bool"))
    iterations = _pipeline_limit(smooth_iters, "mesh_volume", "smooth_iters")
    seed = _pipeline_seed(rng_seed, "mesh_volume", typemax(Int))
    if check
        ok, report = is_meshable(surface)
        ok || throw(ArgumentError("mesh_volume: input surface is not meshable — " *
                                  join(report.messages, "; ")))
    end
    m = check ? _conforming_fill(surface; caller="mesh_volume", rng_seed=seed,
                                 optimize=optimize) :
                tetrahedralize(surface; rng_seed=seed, optimize=optimize, check=false)
    smooth && (m = smooth_laplacian(m; iters=iterations))
    # optimization-based (min-dihedral) smoothing targets slivers the mean-smoother and
    # topological flips leave behind; only in the optimize path (it is a local search).
    optimize && (m = smooth_optimize(m; iters=iterations))
    diag = validate(m)
    diag.ok || throw(ErrorException("mesh_volume: produced an invalid mesh — " *
                                    join(diag.messages, "; ")))
    return m
end

# The Julia API returns the output path or information string. App callers
# receive a process status and the same diagnostic on standard error.
function (@main)(args)
    try
        CLI.main(args)
        return 0
    catch err
        err isa InterruptException && rethrow()
        showerror(stderr,err)
        println(stderr)
        return 1
    end
end

include("precompile.jl")

end # module Tessella
