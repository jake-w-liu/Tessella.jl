# Default checks avoid optimizing the large production dispatchers. The
# standalone Delaunay loops below benefit from normal compilation.
let mode=get(ENV,"TESSELLA_TEST_COMPILER","minimal")
    mode in ("minimal","optimized") || error(
        "TESSELLA_TEST_COMPILER must be minimal or optimized")
    options=Base.JLOptions()
    coverage_file=options.output_code_coverage==C_NULL ? "" : unsafe_string(options.output_code_coverage)
    # Base.julia_cmd deliberately omits fixed coverage filenames in children.
    fixed_coverage=!isempty(coverage_file) && !occursin("%p",coverage_file)
    if mode=="minimal" && options.compile_enabled!=3 && !fixed_coverage
        project=Base.active_project()
        project===nothing && error("Run functional tests with --project=.")
        command=`$(Base.julia_cmd()) --project=$(dirname(project)) --startup-file=no --check-bounds=yes --compile=min -O0 $(abspath(@__FILE__)) $ARGS`
        println("Running small functional checks with minimal compilation.")
        flush(stdout)
        run(command)
        exit(0)
    end
end

using Test
using LinearAlgebra
using Tessella
import Tessella.MeshTypes as MT

# Small public operations and analytic invariants; opt-in campaigns: README.md.
include("functional/fixtures.jl")

# `TESSELLA_TEST_SHARD="k/n"` runs the k-th of n parts of the file list below
# (the feature checks run in every part). CI's interpreted coverage job runs
# the parts on separate machines: in one process it took five of the six hours
# a job may run. Parts are balanced by the interpreted times below (seconds on
# the machine they were measured on, 2026-11-22); unlisted files count 1 s.
const _SHARD_WEIGHTS = Dict(
    "interfaces/api_occ_conic_rational_chart_test.jl" => 107.0,
    "interfaces/api_occ_import_brep_natural_test.jl" => 85.0,
    "meshing/highorder_elastic_fem_test.jl" => 75.0,
    "interfaces/api_incomplete_pyramid_view_test.jl" => 69.0,
    "functional/occ_closest_smoke.jl" => 64.0,
    "functional/brep_nurbs_mixed_smoke.jl" => 64.0,
    "interfaces/api_occ_natural_measures_translation_test.jl" => 57.0,
    "meshing/mesh2d_hinted_locate_test.jl" => 41.0,
    "interfaces/api_occ_brep_hyperbola_test.jl" => 40.0,
    "interfaces/cli_onelab_listener_test.jl" => 39.0,
    "interfaces/cli_onelab_remote_test.jl" => 39.0,
    "functional/brep_nurbs_trim_smoke.jl" => 25.0,
    "interfaces/api_occ_pcurve_edge_test.jl" => 18.0,
    "meshing/mesh3d_hinted_locate_test.jl" => 18.0,
    "meshing/mesh2d_refine_scan_test.jl" => 17.0,
    "interfaces/api_onelab_run_test.jl" => 17.0,
    "interfaces/api_occ_inertia_test.jl" => 13.0,
    "geometry/geo_background_mesh_view_test.jl" => 11.0,
    "interfaces/api_native_lookup_test.jl" => 9.0,
    "functional/brep_assembly_smoke.jl" => 9.0,
)

# The files of part `k` of `n`: longest first onto the lightest part, so the
# assignment depends only on the list and the weights. Suite order is kept
# within a part.
function _shard_files(paths, shard::AbstractString)
    isempty(shard) && return collect(paths)
    m = match(r"^(\d+)/(\d+)$", shard)
    m === nothing && error("TESSELLA_TEST_SHARD must look like k/n, not $(repr(shard))")
    k, n = parse(Int, m[1]), parse(Int, m[2])
    1 <= k <= n || error("TESSELLA_TEST_SHARD: part $k of $n does not exist")
    weight(path) = get(_SHARD_WEIGHTS, path, 1.0)
    order = sort(collect(eachindex(paths)); by=i -> (-weight(paths[i]), i))
    load = zeros(n); owner = zeros(Int, length(paths))
    for i in order
        part = argmin(load)
        owner[i] = part; load[part] += weight(paths[i])
    end
    return [paths[i] for i in eachindex(paths) if owner[i] == k]
end

# These tests compare insertion against unhinted walks or full scans.
# Under --compile=min the 2D case alone takes several minutes. Keep all
# inputs, seeds and assertions and compile the three loops in one child.
# Coverage runs keep the tests in the instrumented process.
const _DELAUNAY_LOOPS = (
    "meshing/mesh2d_hinted_locate_test.jl",
    "meshing/mesh3d_hinted_locate_test.jl",
    "meshing/mesh2d_refine_scan_test.jl",
)

function _run_functional_files(paths)
    options = Base.JLOptions()
    compile_loops = options.compile_enabled == 3 && options.code_coverage == 0
    pending = compile_loops ? filter(in(_DELAUNAY_LOOPS), paths) : String[]
    for path in paths
        if path in pending
            path == first(pending) || continue
            println("Testing ", join(pending, ", "), " with normal compilation...")
            flush(stdout)
            files = joinpath.(@__DIR__, pending)
            project = dirname(Base.active_project())
            command = `$(Base.julia_cmd()) --startup-file=no --project=$project --compile=yes -O2 --check-bounds=yes -e 'foreach(include,ARGS)' $files`
            elapsed = @elapsed run(command)
            println("Completed Delaunay checks in ", round(elapsed; digits=2), " s")
            continue
        end
        println("Testing ", path, "...")
        flush(stdout)
        elapsed = @elapsed include(path)
        println("Completed ", path, " in ", round(elapsed; digits=2), " s")
        flush(stdout)
    end
end

@testset verbose=true "Tessella functionality" begin
    for feature in ("core", "geometry", "meshing", "io", "api")
        println("Testing ", feature, "...")
        flush(stdout)
        elapsed = @elapsed include(joinpath("functional", feature * ".jl"))
        println("Completed ", feature, " in ", round(elapsed; digits=2), " s")
        flush(stdout)
    end
    paths = _shard_files((
        "meshing/ordered_matching_seeded_test.jl",
        "meshing/periodic_test.jl",
        "meshing/boundary_recovery_test.jl",
        "core/tet_topology_certificate_test.jl",
        "meshing/tet_tables_memo_test.jl",
        "interfaces/api_occ_sphere_recovery_test.jl",
        "geometry/occ_pcurve_spline_local_test.jl",
        "geometry/model_line_point_exact_test.jl",
        "geometry/model_curve_face_index_test.jl",
        "geometry/model_emitted_receipt_stamp_test.jl",
        "core/mesh_function_spaces_primary_test.jl",
        "meshing/optimize_tri_centroid_range_test.jl",
        "interfaces/api_hybrid_winslow_allocation_test.jl",
        "core/transform_axis_scale_test.jl",
        "core/fem_linear_solvers_test.jl",
        "meshing/highorder_elastic_fem_test.jl",
        "meshing/highorder_scaled_jacobian_range_test.jl",
        "geometry/geo_mesh_higher_default_test.jl",
        "interfaces/api_mesh_higher_point_vertices_test.jl",
        "interfaces/api_surface_constructor_receipt_test.jl",
        "interfaces/api_plugin_distance_pde_test.jl",
        "interfaces/api_plugin_distance_thin3d_test.jl",
        "interfaces/api_plugin_model_smooth_test.jl",
        "interfaces/api_plugin_model_warp_test.jl",
        "interfaces/api_plugin_boundarylayer_test.jl",
        "interfaces/api_plugin_boundarylayer_volume_test.jl",
        "interfaces/api_occ_conic_rational_chart_test.jl",
        "interfaces/api_plugin_model_geometry_test.jl",
        "core/mesh_coordinate_cancellation_test.jl",
        "core/barycentric_range_test.jl",
        "fields/threshold_interval_precision_test.jl",
        "fields/distance_triangle_translation_test.jl",
        "fields/scalar_finite_interpolation_test.jl",
        "fields/finite_difference_range_test.jl",
        "fields/restrict_anisotropic_test.jl",
        "fields/metric_spectral_range_test.jl",
        "fields/metric_spectrum_certificate_test.jl",
        "fields/structured_extend_lonlat_range_test.jl",
        "fields/axial_field_geometry_test.jl",
        "fields/postview_inverse_convergence_test.jl",
        "fields/postview_thin_geometry_test.jl",
        "fields/postview_nonpartition_geometry_test.jl",
        "fields/postview_translated_line_test.jl",
        "fields/postview_compact_tolerance_test.jl",
        "interfaces/api_occ_brep_hyperbola_test.jl",
        "interfaces/api_occ_periodic_spline_endpoints_test.jl",
        "geometry/model_plane_closed_curve_test.jl",
        "geometry/model_surface_auto_algorithm_test.jl",
        "geometry/boundary_layer_curved_end_test.jl",
        "geometry/model_compact_atomic_coverage_test.jl",
        "functional/list_view_export.jl",
        "functional/brep_assembly_smoke.jl",
        "functional/brep_mapped_occurrences_smoke.jl",
        "functional/brep_nested_relationship_smoke.jl",
        "functional/brep_mixed_relationship_smoke.jl",
        "functional/brep_unit_conversion_smoke.jl",
        "functional/brep_sphere_smoke.jl",
        "functional/brep_cylinder_smoke.jl",
        "functional/brep_cone_smoke.jl",
        "functional/brep_torus_segment_smoke.jl",
        "functional/model_view_export.jl",
        "functional/model_export_smoke.jl",
        "functional/model_import_smoke.jl",
        "interfaces/api_cad_file_import_test.jl",
        "interfaces/api_occ_import_format_test.jl",
        "interfaces/api_occ_import_incidence_test.jl",
        "interfaces/api_occ_import_brep_test.jl",
        "interfaces/api_occ_import_brep_natural_test.jl",
        "interfaces/api_occ_pcurve_edge_test.jl",
        "interfaces/api_occ_curve_bounds_test.jl",
        "interfaces/api_occ_natural_seam_test.jl",
        "interfaces/api_occ_inertia_test.jl",
        "interfaces/api_occ_natural_measures_translation_test.jl",
        "interfaces/api_occ_wedge_test.jl",
        "interfaces/api_occ_boolean_seam_test.jl",
        "interfaces/api_occ_fuse_images_test.jl",
        "interfaces/api_occ_boolean_containment_test.jl",
        "interfaces/api_occ_boolean_sphere_pole_test.jl",
        "interfaces/api_occ_rotated_plane_mesh_test.jl",
        "interfaces/api_occ_boolean_face_measures_test.jl",
        "interfaces/api_occ_boolean_clipped_cylinder_test.jl",
        "interfaces/api_occ_boolean_abutting_test.jl",
        "interfaces/api_occ_dilate_measures_test.jl",
        "interfaces/api_occ_mirror_conic_pcurve_test.jl",
        "interfaces/api_occ_section_curve_measure_test.jl",
        "interfaces/api_occ_rotated_sphere_test.jl",
        "interfaces/api_occ_boolean_bbox_test.jl",
        "interfaces/api_occ_boolean_torus_cavity_test.jl",
        "interfaces/api_occ_boolean_torus_sector_test.jl",
        "interfaces/api_onelab_run_test.jl",
        "interfaces/api_onelab_typed_test.jl",
        "interfaces/api_onelab_metadata_test.jl",
        "interfaces/api_onelab_cancellation_test.jl",
        "interfaces/api_onelab_reply_contract_test.jl",
        "interfaces/api_onelab_database_test.jl",
        "interfaces/api_onelab_remote_transport_test.jl",
        "interfaces/cli_onelab_remote_test.jl",
        "interfaces/cli_onelab_listener_test.jl",
        "interfaces/api_geo_namespace_lifecycle_test.jl",
        "interfaces/api_native_lookup_test.jl",
        "geometry/geo_diagnostic_line_test.jl",
        "interfaces/cli_native_import_dispatch_test.jl",
        "interfaces/cli_onelab_run_test.jl",
        "interfaces/api_parser_live_test.jl",
        "interfaces/api_xao_native_import_test.jl",
        "interfaces/api_incomplete_pyramid_view_test.jl",
        "interfaces/api_native_pyramid_apex_test.jl",
        "interfaces/api_view_inverse_recovery_test.jl",
        "interfaces/api_native_recombine_diamond_test.jl",
        "interfaces/api_native_recombine_curved_test.jl",
        "interfaces/api_surface_optimizer_capture_test.jl",
        "interfaces/api_view_normalization_test.jl",
        "interfaces/api_plugin_normalized_probe_test.jl",
        "interfaces/api_plugin_mesh_skin_test.jl",
        "interfaces/api_plugin_primary_model_data_test.jl",
        "interfaces/api_plugin_builder_mesh_test.jl",
        "interfaces/api_plugin_distance_range_test.jl",
        "functional/model_merge_smoke.jl",
        "functional/pos_import_smoke.jl",
        "functional/view_time_smoke.jl",
        "functional/view_representation_smoke.jl",
        "functional/cli_information.jl",
        "functional/cli_check_smoke.jl",
        "interfaces/io_stl_binary_test.jl",
        "interfaces/io_obj_indices_test.jl",
        "interfaces/io_surface_order_test.jl",
        "interfaces/io_surface_records_test.jl",
        "interfaces/io_bdf_large_test.jl",
        "interfaces/io_foreign_resource_test.jl",
        "interfaces/io_ply_header_test.jl",
        "interfaces/io_x3d_order_test.jl",
        "functional/vtk_complete_hex.jl",
        "functional/vtk_lagrange_curve.jl",
        "functional/vtk_lagrange_smoke.jl",
        "functional/vtk_pyramid13.jl",
        "functional/brep_planar_faceholes_smoke.jl",
        "functional/brep_curved_trims_smoke.jl",
        "functional/brep_nurbs_trim_smoke.jl",
        "functional/brep_nurbs_mixed_smoke.jl",
        "functional/brep_ellipse_trims_smoke.jl",
        "functional/constant_metric_box.jl",
        "functional/constant_metric_regions.jl",
        "geometry/model_meshadapt_functional_test.jl",
        "geometry/model_meshadapt_closed_test.jl",
        "geometry/model_volume_boundary_cache_test.jl",
        "geometry/geo_auto_coherence_b4_operation_certificate_test.jl",
        "geometry/model_box_boundary_extension_test.jl",
        "functional/pyramid_option.jl",
        "functional/brep_bounded143_smoke.jl",
        "functional/brep_plane190_uv_smoke.jl",
        "functional/brep_plane190_transform_smoke.jl",
        "functional/brep_plane190_chain_smoke.jl",
        "functional/partition_producer.jl",
        "functional/partition_brep.jl",
        "interfaces/api_partition_parallel_dispatch_test.jl",
        "functional/rigid_periodic_smoke.jl",
        "functional/occ_circle_smoke.jl",
        "functional/occ_plane_smoke.jl",
        "functional/occ_ellipse_smoke.jl",
        "functional/occ_volume_smoke.jl",
        "functional/occ_primitives_smoke.jl",
        "functional/occ_transform_smoke.jl",
        "functional/occ_queries_smoke.jl",
        "functional/occ_measures_smoke.jl",
        "functional/occ_wedge_smoke.jl",
        "functional/occ_inertia_smoke.jl",
        "functional/occ_spline_smoke.jl",
        "functional/occ_closest_smoke.jl",
        "functional/occ_sweep_smoke.jl",
        "functional/occ_revolve_smoke.jl",
        "functional/occ_corner_smoke.jl",
        "functional/occ_offset_smoke.jl",
        "functional/occ_nurbs_smoke.jl",
        "functional/occ_boolean_smoke.jl",
        "functional/api_surface_smoke.jl",
        "interfaces/api_model_postview_field_test.jl",
        "interfaces/api_view_probe_basis_test.jl",
        "interfaces/api_view_nearest_resource_test.jl",
        "interfaces/api_view_nearest_dimension_test.jl",
        "interfaces/api_parallel_dirty_revision_test.jl",
        "interfaces/api_parallel_boundary_transport_test.jl",
        "interfaces/api_view_probe_raw_arithmetic_test.jl",
        "interfaces/api_plugin_model_probe_test.jl",
        "interfaces/api_metric_surface_embedded_test.jl",
        "interfaces/api_metric_surface_periodic_test.jl",
        "interfaces/api_geo_view_transport_test.jl",
        "interfaces/cli_meshadapt_view_frontend_test.jl",
        "interfaces/msh_import_identity_test.jl",
        "interfaces/msh_import_derived_lazily_test.jl",
        "core/msh_ascii_scan_test.jl",
        "interfaces/msh2_type_order_test.jl",
        "interfaces/msh_open_gmsh_parity_test.jl",
        "interfaces/io_gmsh_format_parity_test.jl",
        "geometry/extrude_gmsh_parity_regressions_test.jl",
        "structured/transfinite_volume_gmsh_corners_test.jl",
        "structured/transfinite_elliptic_smoothing_test.jl",
        "interfaces/api_transfinite_automatic_chords_test.jl",
        "fields/restrict_include_boundary_test.jl",
        "interfaces/api_occ_curved_sized_fill_test.jl",
        "interfaces/api_occ_oblique_plane_surface_test.jl",
        "interfaces/api_occ_curvature_adjacent_face_size_test.jl",
        "geometry/geo_extrude_tag_allocator_test.jl",
        "geometry/geo_occ_extrude_record_test.jl",
        "geometry/geo_include_extension_test.jl",
        "geometry/geo_arc_function_alias_test.jl",
        "geometry/geo_closest_all_test.jl",
        "geometry/geo_general_bounds_option_test.jl",
        "geometry/geo_extrude_paren_component_test.jl",
        "geometry/geo_define_constant_options_test.jl",
        "geometry/geo_multiline_control_test.jl",
        "geometry/geo_occ_mass_selector_test.jl",
        "geometry/geo_field_model_list_test.jl",
        "geometry/geo_occ_wire_orientation_test.jl",
        "geometry/geo_tilde_list_splice_test.jl",
        "geometry/geo_occ_center_arc_params_test.jl",
        "interfaces/cli_save_all_physical_test.jl",
        "geometry/geo_extend_field_options_test.jl",
        "interfaces/cli_unrolled_details_test.jl",
        "geometry/geo_color_option_read_test.jl",
        "geometry/geo_field_string_expr_test.jl",
        "interfaces/cli_embedded_multi_surface_test.jl",
        "core/predicates_underflow_test.jl",
        "core/predicates_sos_minors_test.jl",
        "meshing/optimize_region_interface_test.jl",
        "core/predicates_expansion_incircle_test.jl",
        "meshing/mesh2d_hinted_locate_test.jl",
        "meshing/mesh3d_hinted_locate_test.jl",
        "meshing/mesh2d_refine_scan_test.jl",
        "meshing/mesh_planar_step_budget_test.jl",
        "interfaces/api_occ_curved_coarse_closed_test.jl",
        "interfaces/api_meshadapt_scalar_grading_test.jl",
        "geometry/native_smoothing_star_test.jl",
        "interfaces/api_occ_line_box_gmsh_identity_test.jl",
        "interfaces/api_occ_box_volume_gmsh_test.jl",
        "interfaces/api_occ_tensor_surface_mesh_test.jl",
        "geometry/boundary_layer_field_fill_refine_test.jl",
        "interfaces/api_geo_sweep_test.jl",
        "geometry/extrude_lateral_orientation_test.jl",
        "geometry/geo_occ_extrude_numbering_test.jl",
        "structured/transfinite_composite_sides_test.jl",
        "geometry/extrude_full_turn_unstructured_test.jl",
        "fields/geo_extend_context_field_test.jl",
        "interfaces/api_gmsh_model_queries_test.jl",
        "interfaces/api_gmsh_element_queries_test.jl",
        "interfaces/api_gmsh_point_location_test.jl",
        "interfaces/api_mesh_higher_incremental_authority_test.jl",
        "interfaces/api_occ_thru_sections_conic_test.jl",
        "geometry/geo_occ_mass_after_boolean_test.jl",
        "interfaces/api_occ_boolean_meridian_test.jl",
        "interfaces/api_occ_boolean_exact_conic_test.jl",
        "geometry/geo_printf_args_test.jl",
        "geometry/geo_old_newreg_zero_test.jl",
        "geometry/geo_view_block_test.jl",
        "geometry/geo_occ_conforming_solids_test.jl",
        "interfaces/api_occ_primitive_layout_test.jl",
        "interfaces/api_occ_boolean_tag_base_test.jl",
        "geometry/geo_occ_surface_boolean_tag_test.jl",
        "interfaces/api_occ_mirror_orientation_test.jl",
        "geometry/geo_occ_thru_sections_shell_test.jl",
        "geometry/native_surface_source_test.jl",
        "meshing/mesh2d_refine_incremental_test.jl",
        "interfaces/api_occ_boolean_torus_seams_test.jl",
        "interfaces/api_occ_boolean_plane_sections_test.jl",
        "interfaces/api_occ_tiny_box_measures_test.jl",
        "interfaces/api_occ_affine_shapes_test.jl",
        "interfaces/api_occ_revolve_spline_test.jl",
        "interfaces/api_occ_boolean_crossed_cylinders_test.jl",
        "geometry/metric_area_sign_test.jl",
        "interfaces/api_occ_boolean_tangent_sphere_test.jl",
        "interfaces/api_occ_transform_owned_vertex_test.jl",
        "interfaces/api_refine_clear_regenerate_test.jl",
        "interfaces/api_view_pos_line_ends_test.jl",
        "interfaces/api_periodic_high_order_nodes_test.jl",
        "interfaces/api_occ_context_length_test.jl",
        "geometry/geo_exact_extrusion_parametrization_test.jl",
        "geometry/geo_t3_swept_parametrization_test.jl",
        "geometry/geo_swept_surface_fill_test.jl",
        "geometry/nurbs_projection_grid_test.jl",
        "geometry/geo_background_mesh_view_test.jl",
        "interfaces/api_occ_nurbs_periodic_patch_test.jl",
        "interfaces/api_occ_revolve_mixed_dimensions_test.jl",
        "geometry/model_high_order_arc_midpoint_test.jl",
        "geometry/brep_spline_roots_test.jl",
        "interfaces/api_occ_distance_edge_end_test.jl",
        "geometry/geo_negative_plane_loop_test.jl",
        "geometry/geo_periodic_shared_edge_test.jl",
        "interfaces/api_occ_revolve_full_turn_test.jl",
        "fields/geo_attractor_aniso_curve_test.jl",
        "interfaces/api_cell_cache_sizes_test.jl",
        "interfaces/api_mesh_jacobian_test.jl",
        "geometry/geo_plugin_test.jl",
        "interfaces/api_subdivision_algorithm_test.jl",
        "structured/transfinite_ordinary_curves_test.jl",
        "structured/quadtotri_general_test.jl",
        "meshing/optimize_exact_orientation_test.jl",
        "meshing/gmsh_insertion_sheet_sizes_test.jl",
        "interfaces/api_merge_pinched_regions_test.jl",
        "interfaces/api_native_volume_uid_classification_test.jl",
        "geometry/model_metric_volume_functional_test.jl",
        "interfaces/api_add_box_geo_construction_test.jl",
        "interfaces/api_nonew_p2_ownership_test.jl",
        "interfaces/api_occ_boolean_sheet_rim_test.jl",
        "interfaces/geo_discrete_stl_volume_test.jl",
        "interfaces/api_partition_regenerate_test.jl",
        "geometry/occ_swept_strip_surface_test.jl",
        "meshing/gmsh_meshadapt_plane_test.jl",
        "interfaces/api_occ_boolean_touching_solids_test.jl",
        "geometry/geo_occ_boolean_coplanar_operand_test.jl",
        "geometry/geo_occ_boolean_native_operand_test.jl",
        "geometry/tetgen_br_region_test.jl",
        "geometry/geo_rotation_degenerate_side_test.jl",
        "structured/quadtri_nonew_gmsh_inputs_test.jl",
        "interfaces/api_occ_boolean_piece_order_test.jl",
        "geometry/geo_occ_boolean_kernel_numbering_test.jl",
        "geometry/geo_occ_boolean_piece_bounds_test.jl",
        "interfaces/api_partition_topology_test.jl",
        "interfaces/api_open_any_extension_test.jl",
        "interfaces/io_su2_bdf_test.jl",
        "interfaces/io_unv_mesh_test.jl",
        "interfaces/api_mixed_queries_test.jl",
        "geometry/geo_periodic_test.jl",
        "fields/geo_extend_field_volume_test.jl",
        "interfaces/io_windows_scanf_test.jl",
        "interfaces/api_view_tag_counter_test.jl",
        "geometry/geo_exec_params_test.jl",
        "geometry/geo_classify_faces_gmsh_test.jl",
        "interfaces/api_metis_gmsh_test.jl",
        "geometry/geo_discrete_param_t13_test.jl",
        "interfaces/api_occ_chamfer_gmsh_test.jl",
        "interfaces/api_occ_sweep_curved_test.jl",
        "meshing/hxt_volume_test.jl",
        "interfaces/api_occ_primitives_geo_gmsh_test.jl",
        "geometry/geo_occ_periodic_disk_test.jl",
        "geometry/geo_occ_shell_sewing_test.jl",
        "geometry/occ_trimmed_face_green_test.jl",
        "interfaces/api_occ_nurbs_mesh_test.jl",
        "geometry/geo_occ_twist_loft_test.jl",
        "interfaces/api_generate_noop_test.jl",
        "interfaces/api_entity_identity_test.jl",
        "interfaces/api_mesh_renumber_identity_test.jl",
        "geometry/geo_classify_mesh_queries_test.jl",
        "geometry/occ_blend_explorer_order_test.jl",
        "geometry/geo_create_topology_gmsh_test.jl",
        "interfaces/api_homology_msh_gmsh_test.jl",
        "geometry/geo_occ_hyperboloid_loft_test.jl",
        "interfaces/api_occ_step_assembly_test.jl",
        "interfaces/api_occ_sphere_sector_tags_test.jl",
        "interfaces/api_renumber_nodes_physical_test.jl",
        "interfaces/api_occ_boolean_nurbs_slice_test.jl",
        "geometry/transfinite_sphere_patch_uv_test.jl",
        "meshing/gmsh_periodic_surface_test.jl",
        "meshing/native_group_volume_test.jl",
        "interfaces/api_transfinite_lazy_edge_supports_test.jl",
        "interfaces/api_occ_plane_face_gmsh_test.jl",
        "interfaces/api_occ_fragment_numbering_test.jl",
        "meshing/netgen_optimize_test.jl",
        "geometry/geo_volume_optimize_test.jl",
        "interfaces/api_occ_face_builder_order_test.jl",
        "interfaces/ascent_gmsh_parity_test.jl",
        "interfaces/gmsh_names_test.jl",
        "geometry/occ_fillet_corner_test.jl",
        "meshing/gmsh_meshadapt_curve_grading_test.jl",
        "geometry/occ_loft_circle_sections_test.jl",
        "geometry/occ_loft_knot_elevation_test.jl",
        "geometry/occ_chamfer_line_params_test.jl",
    ), get(ENV, "TESSELLA_TEST_SHARD", ""))
    _run_functional_files(paths)
end
