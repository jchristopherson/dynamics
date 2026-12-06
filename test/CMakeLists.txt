# Define the source files
set(dynamics_test_sources
    dynamics_tests.f90
    dynamics_frf_tests.f90
    dynamics_structures_tests.f90
    dynamics_kinematics_tests.f90
    dynamics_vibrations_tests.f90
    dynamics_stability_tests.f90
    dynamics_transfer_function_tests.f90
    dynamics_state_space_tests.f90
    dynamics_controls_tuning_tests.f90
    dynamics_system_id_tests.f90
    dynamics_rotation_tests.f90
    dynamics_geometry_tests.f90
    dynamics_linkage_tests.f90
    dynamics_parallel_linkage_tests.f90
    dynamics_variational_integrator_tests.f90
    dynamics_linkage_dynamics_tests.f90
    dynamics_discrete_elements_tests.f90
    dynamics_shell_elements_tests.f90
    dynamics_flexible_bodies_tests.f90
    dynamics_gmsh_io_tests.f90
)

# Dependencies
find_package(fortran_test_helper QUIET)
if (NOT fortran_test_helper_FOUND)
    include(FetchContent)
    FetchContent_Declare(
        fortran_test_helper
        GIT_TAG "origin/main"
        GIT_REPOSITORY https://github.com/jchristopherson/fortran_test_helper
    )
    set(_linalg_build_testing ${BUILD_TESTING})
    set(BUILD_TESTING OFF)
    FetchContent_MakeAvailable(fortran_test_helper)
    set(BUILD_TESTING ${_linalg_build_testing})
    set(FTH_LIBRARIES fortran_test_helper)
else()
    set(FTH_LIBRARIES fortran_test_helper::fortran_test_helper)
endif()

# Build the tests
add_executable(dynamics_tests ${dynamics_test_sources})
target_link_libraries(
    dynamics_tests
    dynamics
    ${FTH_LIBRARIES}
)
add_test(
    NAME dynamics_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:dynamics_tests>
)
add_test(
    NAME dynamics_discrete_canonical_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:dynamics_tests> discrete-canonical
)
foreach(case IN ITEMS ccf ocf sample-time uninitialized evaluate-input evaluate-state)
    add_test(
        NAME dynamics_discrete_invalid_${case}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND $<TARGET_FILE:dynamics_tests> discrete-invalid-${case}
    )
    set_tests_properties(dynamics_discrete_invalid_${case} PROPERTIES WILL_FAIL TRUE)
endforeach()
add_test(
    NAME dynamics_generalized_alpha_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:dynamics_tests> generalized-alpha
)
add_test(
    NAME dynamics_flexible_bodies_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:dynamics_tests> flexible-bodies
)
add_test(
    NAME dynamics_flexible_truss_static_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:dynamics_tests> flexible-truss-static
)
add_test(
    NAME dynamics_flexible_transient_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:dynamics_tests> flexible-transient
)
foreach(case IN ITEMS dual-dot hyperdual-dot dual-matmul hyperdual-matmul)
    add_test(
        NAME dynamics_ad_error_${case}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND $<TARGET_FILE:dynamics_tests> ad-${case}
    )
    set_tests_properties(dynamics_ad_error_${case} PROPERTIES WILL_FAIL TRUE)
endforeach()
foreach(case IN ITEMS invalid-strain invalid-material invalid-section invalid-node-index invalid-repeated-node
        invalid-mesh-node invalid-dof-order invalid-dof-label invalid-static-duplicate invalid-static-options
        invalid-transient-mass invalid-transient-position invalid-transient-velocity invalid-transient-rank
        invalid-sparse-mass invalid-sparse-indefinite invalid-sparse-solver)
    add_test(
        NAME dynamics_flexible_error_${case}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND $<TARGET_FILE:dynamics_tests> flex-${case}
    )
    set_tests_properties(dynamics_flexible_error_${case} PROPERTIES WILL_FAIL TRUE)
endforeach()
add_test(
    NAME dynamics_variational_startup_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:dynamics_tests> variational-startup
)

add_test(
    NAME dynamics_gmsh_io_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:dynamics_tests> gmsh-io
)

# Test the C API
add_test(
    NAME dynamics_linkage_motion_tests
    WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
    COMMAND $<TARGET_FILE:dynamics_tests> linkage-motion
)
foreach(case IN ITEMS both-selectors missing-callback missing-selector
    null-callback bad-index bad-type initial-mismatch)
    add_test(
        NAME dynamics_linkage_motion_error_${case}
        WORKING_DIRECTORY ${CMAKE_LIBRARY_OUTPUT_DIRECTORY}
        COMMAND $<TARGET_FILE:dynamics_tests> motion-${case}
    )
    set_tests_properties(dynamics_linkage_motion_error_${case}
        PROPERTIES WILL_FAIL TRUE)
endforeach()

if (BUILD_DYNAMICS_C_INTERFACE)
    add_subdirectory(c)
endif()

if (${BUILD_SHARED_LIBS} AND WIN32)
    add_custom_command(
        TARGET dynamics_tests
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy 
        $<TARGET_RUNTIME_DLLS:dynamics_tests> 
        $<TARGET_FILE_DIR:dynamics_tests>
        COMMAND_EXPAND_LISTS
    )
endif()
