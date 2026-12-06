add_executable(mems_modal_example mems_modal_example.f90)
target_link_libraries(mems_modal_example ${PROJECT_NAME})

configure_file(
    mems_device.msh
    ${CMAKE_BINARY_DIR}/examples/structural/mems_device.msh
)

if (${BUILD_SHARED_LIBS} AND WIN32)
    add_custom_command(
        TARGET mems_modal_example
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy
        $<TARGET_RUNTIME_DLLS:mems_modal_example>
        $<TARGET_FILE_DIR:mems_modal_example>
        COMMAND_EXPAND_LISTS
    )
endif()