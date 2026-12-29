cmake_minimum_required(VERSION 3.21)
project(kigumi LANGUAGES CXX)

if(NOT DEFINED CMAKE_CXX_STANDARD)
    set(CMAKE_CXX_STANDARD 17)
endif()
set(CMAKE_CXX_EXTENSIONS OFF)

option(KIGUMI_BUILD_TESTS "Build the offline regression suite" ${PROJECT_IS_TOP_LEVEL})
find_package(Threads REQUIRED)

# The exported source distribution is already patched and needs no Git.
set(kigumi_deps "${CMAKE_CURRENT_SOURCE_DIR}")
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/deps/Prepare.cmake")
    include(deps/Prepare.cmake)
    kigumi_configure_dependencies(kigumi_deps)
endif()

add_library(kigumi INTERFACE)
add_library(kigumi::kigumi ALIAS kigumi)
target_compile_features(kigumi INTERFACE cxx_std_17)
target_include_directories(kigumi INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/include")
if(NOT kigumi_deps STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    target_include_directories(kigumi SYSTEM INTERFACE "${kigumi_deps}/include")
endif()
target_include_directories(kigumi SYSTEM INTERFACE "${kigumi_deps}/vendor/include")
target_compile_definitions(kigumi INTERFACE
    CGAL_LICENSE_ERROR BOOST_MP_STANDALONE)
target_link_libraries(kigumi INTERFACE Threads::Threads)
# CGAL's interval filters require a compiler that honors changes to the rounding mode.
if(MSVC)
    target_compile_options(kigumi INTERFACE /bigobj /fp:strict /Zc:__cplusplus /permissive-)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(kigumi INTERFACE -fno-fast-math -frounding-math -ffp-contract=off)
endif()

if(KIGUMI_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()
