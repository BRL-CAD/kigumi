set(gtest_root "${kigumi_deps}/vendor/googletest")
add_library(kigumi_test_main STATIC
    "${gtest_root}/src/gtest-all.cc"
    "${gtest_root}/src/gtest_main.cc")
target_compile_features(kigumi_test_main PUBLIC cxx_std_17)
target_include_directories(kigumi_test_main PRIVATE "${gtest_root}")
target_include_directories(kigumi_test_main SYSTEM PUBLIC "${gtest_root}/include")
target_link_libraries(kigumi_test_main PUBLIC Threads::Threads)

add_executable(kigumi_tests
    bounded_side_test.cc
    classify_faces_locally_test.cc
    face_data_test.cc
    face_face_intersection_test.cc
    special_mesh_test.cc
    special_result_test.cc
    triangulation_test.cc
    standard_library_test.cc
)
target_include_directories(kigumi_tests SYSTEM PRIVATE "${kigumi_deps}/tests/reference/include")
target_link_libraries(kigumi_tests PRIVATE kigumi kigumi_test_main)
add_test(NAME kigumi_tests COMMAND kigumi_tests)

add_executable(kigumi_stress stress.cpp)
target_link_libraries(kigumi_stress PRIVATE kigumi)
add_test(NAME kigumi_stress COMMAND kigumi_stress "${CMAKE_CURRENT_BINARY_DIR}/plate"
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}")
