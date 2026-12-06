# Locate the source directory
set(dir ${CMAKE_CURRENT_SOURCE_DIR})

# Define the source files
set(DYNAMICS_SOURCES
    ${dir}/dynamics.f90
    ${dir}/support/dynamics_error_handling.f90
    ${dir}/frequency/dynamics_frequency_response.f90
    ${dir}/rigid_bodies/dynamics_rotation.f90
    ${dir}/structural/dynamics_structural.f90
    ${dir}/rigid_bodies/dynamics_kinematics.f90
    ${dir}/vibrations/dynamics_vibrations.f90
    ${dir}/support/dynamics_helper.f90
    ${dir}/vibrations/dynamics_stability.f90
    ${dir}/controls/dynamics_controls.f90
    ${dir}/controls/dynamics_discrete_controls.f90
    ${dir}/controls/dynamics_controls_tuning.f90
    ${dir}/system_id/dynamics_system_id.f90
    ${dir}/rigid_bodies/dynamics_quaternions.f90
    ${dir}/vibrations/dynamics_maps.f90
    ${dir}/support/dynamics_geometry.f90
    ${dir}/rigid_bodies/dynamics_rigid_bodies.f90
    ${dir}/rigid_bodies/dynamics_graph.f90
    ${dir}/rigid_bodies/dynamics_joints.f90
    ${dir}/rigid_bodies/dynamics_linkage.f90
    ${dir}/rigid_bodies/dynamics_parallel_linkage.f90
    ${dir}/rigid_bodies/dynamics_linkage_dynamics.f90
    ${dir}/structural/dynamics_beam_elements.f90
    ${dir}/structural/dynamics_truss_elements.f90
    ${dir}/structural/dynamics_discrete_elements.f90
    ${dir}/structural/dynamics_shell_elements.f90
    ${dir}/solvers/dynamics_solver_reporting.f90
    ${dir}/solvers/dynamics_variational_integrators.f90
    ${dir}/solvers/dynamics_flexible_body_solvers.f90
    ${dir}/solvers/dynamics_linear_structural_solvers.f90
    ${dir}/frequency/dynamics_frequency_sweep.f90
    ${dir}/frequency/dynamics_modal_analysis.f90
    ${dir}/flexible_bodies/dynamics_flexible_element.f90
    ${dir}/flexible_bodies/dynamics_finite_element.f90
    ${dir}/flexible_bodies/dynamics_flexible_materials.f90
    ${dir}/flexible_bodies/dynamics_beam_elements.f90
    ${dir}/flexible_bodies/dynamics_flexible_body_types.f90
    ${dir}/flexible_bodies/dynamics_flexible_assembly.f90
    ${dir}/flexible_bodies/dynamics_flexible_discrete_elements.f90
    ${dir}/flexible_bodies/dynamics_flexible_joints.f90
    ${dir}/flexible_bodies/dynamics_boundary_conditions.f90
    ${dir}/io/dynamics_gmsh.f90
    ${dir}/io/dynamics_vtu.f90
    ${dir}/io/dynamics_gmsh_flexible.f90
    ${dir}/io/dynamics_gmsh_structural.f90
)

# C API
add_subdirectory(c)
if (${BUILD_DYNAMICS_C_INTERFACE})
    list(APPEND DYNAMICS_SOURCES ${DYNAMICS_C_SOURCES})
endif()

# Dependencies
include(FetchContent)
find_package(OpenMP REQUIRED COMPONENTS Fortran)
find_package(linalg 3.0 QUIET)
find_package(nonlin 3.1 QUIET)
find_package(fstats 2.0 QUIET)
find_package(diffeq 3.3 QUIET)
find_package(peaks QUIET)
find_package(spectrum 1.5 QUIET)
find_package(collections 1.2 QUIET)
find_package(autodiff 1.1 QUIET)

if (NOT autodiff_FOUND)
    FetchContent_Declare(
        autodiff
        GIT_REPOSITORY "https://github.com/jchristopherson/autodiff"
        GIT_TAG main
    )
    FetchContent_MakeAvailable(autodiff)
    set(AUTODIFF_LIBRARIES autodiff)
    set(BUILD_AUTODIFF TRUE)
else()
    set(AUTODIFF_LIBRARIES autodiff::autodiff)
    set(BUILD_AUTODIFF FALSE)
endif()

if (NOT linalg_FOUND)
    message(STATUS "LINALG could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        linalg
        GIT_REPOSITORY "https://github.com/jchristopherson/linalg"
    )
    FetchContent_MakeAvailable(linalg)
    set(LINALG_LIBRARIES linalg)
    set(BUILD_LINALG TRUE)
else()
    set(LINALG_LIBRARIES linalg::linalg)
    set(BUILD_LINALG FALSE)
endif()

if (NOT nonlin_FOUND)
    message(STATUS "NONLIN could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        nonlin
        GIT_REPOSITORY "https://github.com/jchristopherson/nonlin"
    )
    FetchContent_MakeAvailable(nonlin)
    set(NONLIN_LIBRARIES nonlin)
    set(BUILD_NONLIN TRUE)
else()
    set(NONLIN_LIBRARIES nonlin::nonlin)
    set(BUILD_NONLIN FALSE)
endif()

if (NOT fstats_FOUND)
    message(STATUS "FSTATS could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        fstats
        GIT_REPOSITORY "https://github.com/jchristopherson/fstats"
        GIT_TAG main
    )
    FetchContent_MakeAvailable(fstats)
    set(FSTATS_LIBRARIES fstats)
    set(BUILD_FSTATS TRUE)
else()
    set(FSTATS_LIBRARIES fstats::fstats)
    set(BUILD_FSTATS FALSE)
endif()

if (NOT diffeq_FOUND)
    message(STATUS "DIFFEQ could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        diffeq
        GIT_REPOSITORY "https://github.com/jchristopherson/diffeq"
        GIT_TAG main
    )
    FetchContent_MakeAvailable(diffeq)
    set(DIFFEQ_LIBRARIES diffeq)
    set(BUILD_DIFFEQ TRUE)
else()
    set(DIFFEQ_LIBRARIES diffeq::diffeq)
    set(BUILD_DIFFEQ FALSE)
endif()

if (NOT peaks_FOUND)
    message(STATUS "PEAKS could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        peaks
        GIT_REPOSITORY "https://github.com/jchristopherson/peaks"
        GIT_TAG main
    )
    FetchContent_MakeAvailable(peaks)
    set(PEAKS_LIBRARIES peaks)
    set(BUILD_PEAKS TRUE)
else()
    set(PEAKS_LIBRARIES peaks::peaks)
    set(BUILD_PEAKS FALSE)
endif()

if (NOT spectrum_FOUND)
    message(STATUS "SPECTRUM could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        spectrum
        GIT_REPOSITORY "https://github.com/jchristopherson/spectrum"
        GIT_TAG main
    )
    FetchContent_MakeAvailable(spectrum)
    set(SPECTRUM_LIBRARIES spectrum)
    set(BUILD_SPECTRUM TRUE)
else()
    set(SPECTRUM_LIBRARIES spectrum::spectrum)
    set(BUILD_SPECTRUM FALSE)
endif()

if (NOT collections_FOUND)
    message(STATUS "COLLECTIONS could not be found.  A reference version will be employed.")
    FetchContent_Declare(
        collections
        GIT_REPOSITORY "https://github.com/jchristopherson/collections"
        GIT_TAG main
    )
    FetchContent_MakeAvailable(collections)
    set(COLLECTIONS_LIBRARIES collections)
    set(BUILD_COLLECTIONS TRUE)
else()
    set(COLLECTIONS_LIBRARIES collections::collections)
    set(BUILD_COLLECTIONS FALSE)
endif()

# Build
add_library(${PROJECT_NAME} ${DYNAMICS_SOURCES})
target_link_libraries(
    ${PROJECT_NAME}
    PUBLIC
    ${NONLIN_LIBRARIES}
    ${FSTATS_LIBRARIES}
    ${LINALG_LIBRARIES}
    ${DIFFEQ_LIBRARIES}
    ${PEAKS_LIBRARIES}
    ${SPECTRUM_LIBRARIES}
    ${COLLECTIONS_LIBRARIES}
    ${AUTODIFF_LIBRARIES}
)
if (OpenMP_Fortran_FOUND)
    target_link_libraries(${PROJECT_NAME} PUBLIC OpenMP::OpenMP_Fortran)
    target_compile_definitions(${PROJECT_NAME} PRIVATE USEOPENMP=1)

    if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
        target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-fopenmp>)
        target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:-fopenmp>)
    elseif (CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
        target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-qopenmp>)
        target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:-qopenmp>)
    elseif (MSVC)
        target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:/openmp>)
        target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:/openmp>)
    endif()
endif()

set_target_properties(
    ${PROJECT_NAME}
    PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)

set(DYNAMICS_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/mod_files/)
if (NOT EXISTS "${DYNAMICS_MOD_DIR}")
    file(MAKE_DIRECTORY "${DYNAMICS_MOD_DIR}")
endif()

set_target_properties(
    ${PROJECT_NAME} PROPERTIES
    Fortran_MODULE_DIRECTORY ${DYNAMICS_MOD_DIR}
)
target_include_directories(
    ${PROJECT_NAME} PUBLIC
    $<BUILD_INTERFACE:${DYNAMICS_MOD_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_MODULEDIR}>
)

# Install
install(
    TARGETS ${PROJECT_NAME}
    EXPORT ${PROJECT_NAME}-targets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(DIRECTORY ${DYNAMICS_MOD_DIR} DESTINATION ${CMAKE_INSTALL_MODULEDIR})

if (${BUILD_SHARED_LIBS})
    if (${BUILD_AUTODIFF})
        install(TARGETS ${AUTODIFF_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_LINALG})
        install(TARGETS ${LINALG_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_COLLECTIONS})
        install(TARGETS ${COLLECTIONS_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_FSTATS})
        install(TARGETS ${FSTATS_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_DIFFEQ})
        install(TARGETS ${DIFFEQ_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_PEAKS})
        install(TARGETS ${PEAKS_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_NONLIN})
        install(TARGETS ${NONLIN_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_SPECTRUM})
        install(TARGETS ${SPECTRUM_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
else()
    if (${BUILD_AUTODIFF})
        install(TARGETS ${AUTODIFF_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_LINALG})
        install(TARGETS ${LINALG_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_COLLECTIONS})
        install(TARGETS ${COLLECTIONS_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_FSTATS})
        install(TARGETS ${FSTATS_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_DIFFEQ})
        install(TARGETS ${DIFFEQ_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_PEAKS})
        install(TARGETS ${PEAKS_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_NONLIN})
        install(TARGETS ${NONLIN_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
    if (${BUILD_SPECTRUM})
        install(TARGETS ${SPECTRUM_LIBRARIES}
            RUNTIME DESTINATION ${CMAKE_INSTALL_LIBDIR}
            LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        )
    endif()
endif()
