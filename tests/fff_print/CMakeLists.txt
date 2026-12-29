get_filename_component(_TEST_NAME ${CMAKE_CURRENT_LIST_DIR} NAME)
add_executable(${_TEST_NAME}_tests 
	${_TEST_NAME}_tests.cpp
	test_avoid_crossing_perimeters.cpp
	test_bridges.cpp
	test_cooling.cpp
	test_clipper.cpp
	test_custom_gcode.cpp
	test_data.cpp
	test_data.hpp
	test_extrusion_entity.cpp
	test_external_resolution.cpp
	test_fill.cpp
	test_flow.cpp
	test_gaps.cpp
	test_gcode.cpp
	test_gcode_travels.cpp
    test_infill_above_bridges.cpp
    test_seam_perimeters.cpp
    test_seam_shells.cpp
    test_seam_geometry.cpp
    test_seam_aligned.cpp
    test_seam_rear.cpp
    test_seam_rotating.cpp
    test_seam_random.cpp
    test_seam_scarf.cpp
    test_seam_rings.cpp
    seam_offset_fixtures.hpp
    test_seam_offset.cpp
    test_seam_offset_combined.cpp
    test_seam_offset_config.cpp
    test_seam_offset_gcode.cpp
    test_seam_offset_matrix.cpp
    test_seam_offset_plan.cpp
    test_seam_offset_rotating.cpp
    test_seam_offset_starts.cpp
    test_seam_offset_warning.cpp
    test_seam_nearest_hold.cpp
    benchmark_seams.cpp
    route_fixtures.hpp
    test_route_config.cpp
    test_route_walls.cpp
    test_route_topology.cpp
    test_route_geometry.cpp
    route_bead.hpp
    test_route_joint_flow.cpp
    test_route_planner.cpp
    test_route_gcode.cpp
    test_route_prototype.cpp
    test_route_interactions.cpp
    test_route_matrix.cpp
    test_route_fallback.cpp
    test_route_clearance.cpp
    test_route_warnings.cpp
    test_route_protection.cpp
    test_route_one_crossing.cpp
    test_route_half_height.cpp
    test_route_halves.cpp
    test_route_choice.cpp
    test_route_pickup.cpp
    test_route_limits.cpp
    test_route_join.cpp
    test_hole_walls.cpp
    test_route_tuning.cpp
    test_seam_below.cpp
    test_settings_per_range.cpp
    bead_model_3d.hpp
    route_bead_half.hpp
    arachne3d_joins.hpp
    test_arachne3d_joins.cpp
    test_bead_model_3d.cpp
	test_gcodefindreplace.cpp
	test_gcodewriter.cpp
	test_cancel_object.cpp
    test_layers.cpp
	test_model.cpp
	test_multi.cpp
	test_perimeters.cpp
	test_print.cpp
	test_printgcode.cpp
	test_printobject.cpp
    test_retraction.cpp
	test_shells.cpp
	test_skirt_brim.cpp
	test_support_material.cpp
	test_thin_walls.cpp
	test_trianglemesh.cpp
	)
target_link_libraries(${_TEST_NAME}_tests test_common slic3r-arrange-wrapper)
set_property(TARGET ${_TEST_NAME}_tests PROPERTY FOLDER "tests")
target_compile_definitions(${_TEST_NAME}_tests PUBLIC CATCH_CONFIG_ENABLE_BENCHMARKING)

if (WIN32)
    prusaslicer_copy_dlls(${_TEST_NAME}_tests)
endif()

# catch_discover_tests(${_TEST_NAME}_tests TEST_PREFIX "${_TEST_NAME}: ")
add_test(${_TEST_NAME}_tests ${_TEST_NAME}_tests ${CATCH_EXTRA_ARGS})
