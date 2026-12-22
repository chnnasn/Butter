set(physics3d_tests test_3d_engine test_3d_stability test_3d_ccd test_3d_mesh test_3d_motion
    test_3d_joints test_3d_lifetime test_3d_runtime test_3d_solver test_3d_geometry)
foreach(test_name test_math test_body test_collision test_world test_features test_position_solver test_triggers test_shapes test_broadphase test_2d test_2d_ccd test_2d_engine test_3d_namespace ${physics3d_tests} test_2d_stability test_2d_tomcat_stack test_2d_optimization test_2d_mass test_2d_broadphase test_2d_joints test_2d_substeps test_2d_capsule test_2d_obstacles test_2d_contact_refresh test_2d_solver_options test_2d_lifetime test_2d_mesh test_2d_runtime test_2d_adaptive test_2d_callbacks_queries test_2d_extra_joints test_2d_chain_and_presets)
    add_executable(${test_name} ${test_name}.cpp)
    target_link_libraries(${test_name} PRIVATE butter)
    # Test assertions must execute in Release as well as Debug.
    if(MSVC)
        target_compile_options(${test_name} PRIVATE /UNDEBUG)
    else()
        target_compile_options(${test_name} PRIVATE -UNDEBUG)
    endif()
    add_test(NAME ${test_name} COMMAND ${test_name})
endforeach()
add_test(NAME test_2d_tomcat_circles COMMAND test_2d_tomcat_stack 1000 circles)

find_package(Threads REQUIRED)
target_link_libraries(test_2d_runtime PRIVATE Threads::Threads)
target_link_libraries(test_3d_runtime PRIVATE Threads::Threads)

function(butter_add_case_suite target_name source_file)
    add_executable(${target_name} ${source_file})
    target_link_libraries(${target_name} PRIVATE butter Threads::Threads)
    if(MSVC)
        target_compile_options(${target_name} PRIVATE /UNDEBUG)
    else()
        target_compile_options(${target_name} PRIVATE -UNDEBUG)
    endif()
    foreach(case_name IN LISTS ARGN)
        add_test(NAME ${target_name}.${case_name} COMMAND ${target_name} --case ${case_name})
    endforeach()
endfunction()

butter_add_case_suite(test_core_architecture test_core_architecture.cpp
    version_and_config simd_float4_arithmetic simd_float4_minmax_clamp
    simd_aabb2_overlap_parity simd_aabb3_overlap_parity simd_circle_overlap_parity
    simd_sphere_overlap_parity simd_integrate_2d_parity simd_integrate_3d_parity
    tracking_allocator_stats object_pool_reuse scratch_allocator_zero_alloc
    frame_allocator_reset handle_table_generations soa_bodies_2d_pack_unpack
    soa_bodies_3d_pack_unpack profiler_stats_percentiles binary_writer_reader_roundtrip
    state_hasher_deterministic steady_state_zero_alloc_2d)

butter_add_case_suite(test_jobs_multithread test_jobs_multithread.cpp
    single_thread_job_system internal_thread_pool_parallel_for internal_thread_pool_small_batch
    external_job_system_adapter world2d_parallel_1_vs_2_threads world2d_parallel_1_vs_4_threads
    world3d_parallel_1_vs_2_threads world3d_parallel_1_vs_4_threads batch_raycast_2d_parallel_parity
    batch_raycast_3d_parallel_parity world2d_parallel_island_pile world3d_parallel_island_pile)

butter_add_case_suite(test_game_features_2d test_game_features_2d.cpp
    material_combine_all_modes material_ice_low_friction collision_matrix_layers
    collision_matrix_pair_ignore query_filter_builder char2d_ground_and_walk
    char2d_slope_limit char2d_step_climb char2d_moving_platform char2d_destroyed_moving_platform char2d_one_way_platform
    char2d_crouch_resize char2d_penetration_recovery char2d_dynamic_push tilemap_greedy_merge
    tilemap_world_build effector_platform_one_way effector_surface_conveyor effector_area_wind
    effector_point_attractor effector_buoyancy_float queries_2d_non_alloc_and_casts breakable_joint_2d)

butter_add_case_suite(test_game_features_3d test_game_features_3d.cpp
    material3d_combine_modes collision_matrix_3d static_bvh3d_vs_dynamic_tree
    char3d_builder_and_ground char3d_slope_and_step char3d_moving_platform char3d_destroyed_moving_platform
    char3d_penetration_recovery char3d_dynamic_push char3d_crouch_resize
    char3d_custom_up_gravity char3d_climbing_mode char3d_pair_resolution
    query3d_raycast_any query3d_raycast_all_non_alloc query3d_sphere_cast
    query3d_box_cast query3d_capsule_cast query3d_overlap_non_alloc
    query3d_distance_query breakable_joint_3d)

butter_add_case_suite(test_tools_snapshots test_tools_snapshots.cpp
    snapshot_2d_transform snapshot_2d_simulation snapshot_2d_rollback_exact
    snapshot_2d_lifecycle_mismatch_atomic snapshot_2d_checksum_and_joints_contacts
    snapshot_3d_transform snapshot_3d_simulation snapshot_3d_rollback_exact
    snapshot_3d_lifecycle_mismatch_atomic snapshot_3d_checksum_and_joints_contacts
    rollback_buffer_2d_rewind rollback_buffer_3d_rewind determinism_2d_level1_repeat
    determinism_3d_level1_repeat recorder_2d_record_and_diff recorder_3d_record_and_diff
    debug_draw_2d_all_flags debug_draw_3d_all_flags audit_world_2d_clean_and_nan
    audit_world_3d_clean_and_nan deferred_command_queue_2d deferred_command_queue_3d
    static_incremental_sync_2d static_incremental_sync_3d)

butter_add_case_suite(test_extensions test_extensions.cpp
    buoyancy_3d_floating_box buoyancy_3d_flow_and_drag wind_field_3d
    area_gravity_3d_radial explosion_3d_falloff rope_2d_hang_and_settle
    rope_2d_attach_dynamic rope_2d_tension_break rope_2d_reel_and_world_collide
    rope_3d_hang_and_reel rope_3d_tension_break ragdoll_3d_humanoid_build
    ragdoll_3d_limits_and_hit ragdoll_3d_active_blend vehicle_3d_raycast_suspension
    vehicle_3d_drive_steer_brake vehicle_3d_shapecast_and_gears custom_constraints_gear_cone_motor)

if(TARGET butter_c)
    add_executable(test_c_api test_c_api.cpp)
    target_link_libraries(test_c_api PRIVATE butter::c_api)
    if(MSVC)
        target_compile_options(test_c_api PRIVATE /UNDEBUG)
    else()
        target_compile_options(test_c_api PRIVATE -UNDEBUG)
    endif()
    foreach(case_name
            c_api_version c_api_world2d_lifecycle_and_fall c_api_world2d_raycast
            c_api_world2d_snapshot_rollback c_api_world2d_stale_handle_generation
            c_api_world3d_lifecycle_and_fall c_api_world3d_raycast
            c_api_world3d_snapshot_rollback c_api_world3d_stale_handle_generation
            c_api_stats_and_destroy)
        add_test(NAME test_c_api.${case_name} COMMAND test_c_api --case ${case_name})
    endforeach()
endif()
