# Get Dependencies
set(BUILD_TESTING OFF)
include(FetchContent)
find_package(fplot 1.8.12 QUIET)

if (NOT fplot_FOUND)
    FetchContent_Declare(
        fplot
        GIT_TAG "origin/master"
        GIT_REPOSITORY https://github.com/jchristopherson/fplot
    )
    FetchContent_MakeAvailable(fplot)
    set(FPLOT_LIBRARIES fplot)
else()
    set(FPLOT_LIBRARIES fplot::fplot)
endif()

# FRF Sweep Example 1
add_executable(
    frf_sweep_example_1
    frf_sweep_example_1.f90
)
target_link_libraries(
    frf_sweep_example_1
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# FRF Example 1
add_executable(
    frf_example_1
    frf_example_1.f90
)
target_link_libraries(
    frf_example_1
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# Rotation Example 1
add_executable(
    rotation_example_1
    rotation_example_1.f90
)
target_link_libraries(
    rotation_example_1
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# Kinematics Example 1
add_executable(
    kinematics_example_1
    kinematics_example_1.f90
)
target_link_libraries(kinematics_example_1 ${PROJECT_NAME})

# Linkage Example 1
add_executable(
    linkage_example_1
    linkage_example_1.f90
)
target_link_libraries(linkage_example_1 ${PROJECT_NAME})

# Four-Bar Linkage Example 1
add_executable(
    four_bar_example_1
    four_bar_example_1.f90
)
target_link_libraries(four_bar_example_1 ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Four-Bar Linkage Example 2
add_executable(
    four_bar_example_2
    four_bar_example_2.f90
)
target_link_libraries(four_bar_example_2 ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# SISO FRF Example 1
add_executable(
    siso_frf_example_1
    siso_frf_example_1.f90
)
target_link_libraries(
    siso_frf_example_1
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# MIMO FRF Example 1
add_executable(
    mimo_frf_example_1
    mimo_frf_example_1.f90
)
target_link_libraries(
    mimo_frf_example_1
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# FRF Fitting Example 1
add_executable(
    frf_fit_example_1
    frf_fit_example_1.f90
)
target_link_libraries(
    frf_fit_example_1
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# Free Vibration Example
add_executable(
    free_vibration_example
    free_vibration_example.f90
)
target_link_libraries(
    free_vibration_example
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# Jacobian Example 1
add_executable(
    jacobian_example_1
    jacobian_example_1.f90
)
target_link_libraries(
    jacobian_example_1
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# SISO Fitting Example
add_executable(
    siso_lsq_fit_example
    siso_lsq_fit_example.f90
)
target_link_libraries(
    siso_lsq_fit_example
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# Poincare Example
add_executable(
    poincare_example
    poincare_example.f90
)
target_link_libraries(
    poincare_example
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# Duffing Poincare Example
add_executable(
    duffing_poincare_example
    duffing_poincare_example.f90
)
target_link_libraries(
    duffing_poincare_example
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# Discrete Structural Example
add_executable(
    discrete_structural_example
    discrete_structural_example.f90
)
target_link_libraries(
    discrete_structural_example
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# C DH_Table Example
if (${BUILD_DYNAMICS_C_INTERFACE})
    add_executable(
        c_dh_table_example_1
        c_dh_table_example_1.c
    )
    target_link_libraries(
        c_dh_table_example_1
        ${PROJECT_NAME}
    )
    target_include_directories(
        c_dh_table_example_1
        PUBLIC
        ${CMAKE_SOURCE_DIR}/src/c
    )
endif()

# PID Control Example 1
add_executable(
    pid_control_example_1
    pid_control_example_1.f90
)
target_link_libraries(
    pid_control_example_1
    ${PROJECT_NAME}
    ${FPLOT_LIBRARIES}
)

# C LTI Example 1
if (${BUILD_DYNAMICS_C_INTERFACE})
    add_executable(
        c_lti_example_1
        c_lti_example_1.c
    )
    target_link_libraries(
        c_lti_example_1
        ${PROJECT_NAME}
    )
    target_include_directories(
        c_lti_example_1
        PUBLIC
        ${CMAKE_SOURCE_DIR}/src/c
    )
endif()

# C Four-Bar Linkage Example 1
if (${BUILD_DYNAMICS_C_INTERFACE})
    add_executable(
        c_four_bar_example_1
        c_four_bar_example_1.c
    )
    target_link_libraries(
        c_four_bar_example_1
        ${PROJECT_NAME}
    )
    target_include_directories(
        c_four_bar_example_1
        PUBLIC
        ${CMAKE_SOURCE_DIR}/src/c
    )
endif()

# Structural Example
add_executable(structural_example structural_example.f90)
target_link_libraries(structural_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Harmonic Truss Example
add_executable(harmonic_truss_example harmonic_truss_example.f90)
target_link_libraries(harmonic_truss_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Variational Integrator Example
add_executable(variational_integrator_example variational_integrator_example.f90)
target_link_libraries(variational_integrator_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Motor-Driven Four-Bar Dynamics Example
add_executable(motor_driven_four_bar_example motor_driven_four_bar_example.f90)
target_link_libraries(motor_driven_four_bar_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Shell Element Example
add_executable(shell_element_example shell_element_example.f90)
target_link_libraries(shell_element_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Flexible Truss Example
add_executable(flexible_truss_example flexible_truss_example.f90)
target_link_libraries(flexible_truss_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Flexible Pendulum Example
add_executable(flexible_pendulum_example flexible_pendulum_example.f90)
target_link_libraries(flexible_pendulum_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Flexible Linkage Example
add_executable(flexible_linkage_example flexible_linkage_example.f90)
target_link_libraries(flexible_linkage_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Stability Example
add_executable(stability_example stability_example.f90)
target_link_libraries(stability_example ${PROJECT_NAME})

# Vibrations Helper Example
add_executable(vibrations_helper_example vibrations_helper_example.f90)
target_link_libraries(vibrations_helper_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Discrete Controls Example
add_executable(discrete_controls_example discrete_controls_example.f90)
target_link_libraries(discrete_controls_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# Integral State Feedback Example
add_executable(integral_state_feedback_example integral_state_feedback_example.f90)
target_link_libraries(integral_state_feedback_example ${PROJECT_NAME} ${FPLOT_LIBRARIES})

# MEMS Modal Example
add_subdirectory(structural)

if (${BUILD_SHARED_LIBS} AND WIN32)
    add_custom_command(
        TARGET duffing_poincare_example
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<TARGET_RUNTIME_DLLS:duffing_poincare_example>
        $<TARGET_FILE_DIR:duffing_poincare_example>
        COMMAND_EXPAND_LISTS
    )
endif()