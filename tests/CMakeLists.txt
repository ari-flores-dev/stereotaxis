foreach(name test_volume test_stats test_io test_landmarks
             test_point_registration test_acpc test_image_registration
             test_atlas test_template_warp test_topology test_planning
             test_stimulation test_pet)
  add_executable(${name} ${name}.cpp)
  target_link_libraries(${name} PRIVATE stx::core)
  add_test(NAME ${name} COMMAND ${name})
  set_tests_properties(${name} PROPERTIES
    ENVIRONMENT "STX_TEST_TMP=${CMAKE_CURRENT_BINARY_DIR}")
endforeach()
