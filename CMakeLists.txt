cmake_minimum_required(VERSION 3.20)
project(butter VERSION 0.1.0 DESCRIPTION "Butter physics2d and physics3d engines" LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(butter INTERFACE)
add_library(butter::butter ALIAS butter)

add_library(butter_physics3d INTERFACE)
set_target_properties(butter_physics3d PROPERTIES EXPORT_NAME physics3d)
target_link_libraries(butter_physics3d INTERFACE butter)
add_library(butter::physics3d ALIAS butter_physics3d)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

target_include_directories(butter INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

target_compile_features(butter INTERFACE cxx_std_20)

if(MSVC)
    target_compile_options(butter INTERFACE /utf-8)
endif()

option(BUTTER_ENABLE_AVX2_PACKETS "Build for CPUs supporting AVX2, with eight-lane 2D and 3D contact packets" OFF)
if(BUTTER_ENABLE_AVX2_PACKETS)
    target_compile_definitions(butter INTERFACE BUTTER_ENABLE_AVX2_PACKETS)
    if(MSVC)
        target_compile_options(butter INTERFACE /arch:AVX2)
    else()
        target_compile_options(butter INTERFACE -mavx2 -ffp-contract=off)
    endif()
endif()

option(BUTTER_BUILD_TESTS "Build tests" ON)
option(BUTTER_BUILD_EXAMPLES "Build examples" ON)
option(BUTTER_BUILD_BENCHMARKS "Build benchmarks" OFF)
option(BUTTER_INSTALL "Generate install target and CMake package config" ${PROJECT_IS_TOP_LEVEL})

if(BUTTER_INSTALL)
    install(TARGETS butter butter_physics3d EXPORT ButterTargets)
    install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
    install(EXPORT ButterTargets
        FILE ButterTargets.cmake
        NAMESPACE butter::
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Butter)

    configure_package_config_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/cmake/ButterConfig.cmake.in
        ${CMAKE_CURRENT_BINARY_DIR}/ButterConfig.cmake
        INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Butter)

    write_basic_package_version_file(
        ${CMAKE_CURRENT_BINARY_DIR}/ButterConfigVersion.cmake
        VERSION ${PROJECT_VERSION}
        COMPATIBILITY SameMajorVersion
        ARCH_INDEPENDENT)

    install(FILES
        ${CMAKE_CURRENT_BINARY_DIR}/ButterConfig.cmake
        ${CMAKE_CURRENT_BINARY_DIR}/ButterConfigVersion.cmake
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Butter)
endif()

if(BUTTER_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

if(BUTTER_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

if(BUTTER_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()
