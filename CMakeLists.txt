cmake_minimum_required(VERSION 3.20)
project(butter VERSION 1.0.0 DESCRIPTION "Butter physics2d and physics3d engines" LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Feature switches (all header-only modules share consistent compile definitions).
option(BUTTER_BUILD_TESTS "Build tests" ON)
option(BUTTER_BUILD_EXAMPLES "Build examples" ON)
option(BUTTER_BUILD_BENCHMARKS "Build benchmarks" OFF)
option(BUTTER_BUILD_C_API "Build optional C ABI wrapper library (butter::c_api)" ON)
option(BUTTER_C_API_SHARED "Build C ABI library as a shared library (DLL/so/dylib)" OFF)
option(BUTTER_INSTALL "Generate install target and CMake package config" ${PROJECT_IS_TOP_LEVEL})

option(BUTTER_ENABLE_2D "Enable Butter 2D physics module" ON)
option(BUTTER_ENABLE_3D "Enable Butter 3D physics module" ON)

option(BUTTER_ENABLE_SIMD "Enable SIMD acceleration paths (scalar reference always retained)" ON)
option(BUTTER_ENABLE_AVX2 "Enable AVX2 instruction set flags" OFF)
option(BUTTER_ENABLE_AVX2_PACKETS "Build for CPUs supporting AVX2, with eight-lane 2D and 3D contact packets" OFF)
option(BUTTER_ENABLE_NEON "Enable ARM NEON acceleration where supported" OFF)

option(BUTTER_ENABLE_JOBS "Enable multithreaded JobSystem support" ON)
option(BUTTER_ENABLE_PROFILING "Enable detailed physics profiler hooks" OFF)
option(BUTTER_ENABLE_DEBUG_DRAW "Enable debug draw interfaces" ON)
option(BUTTER_ENABLE_SNAPSHOTS "Enable world snapshot and rollback support" ON)
option(BUTTER_ENABLE_DETERMINISM "Enable deterministic ordering and hashing helpers" ON)
option(BUTTER_ENABLE_EXTENSIONS "Enable optional extensions (buoyancy, rope, ragdoll, vehicle)" ON)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

add_library(butter INTERFACE)
add_library(butter::butter ALIAS butter)

target_include_directories(butter INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

target_compile_features(butter INTERFACE cxx_std_20)

if(MSVC)
    target_compile_options(butter INTERFACE /utf-8)
else()
    # Keep IEEE-754 rounding consistent across GCC, Clang, x86-64, and ARM64
    # so symmetric multi-point contacts and scalar/buffered solvers stay in parity.
    target_compile_options(butter INTERFACE -ffp-contract=off)
endif()

# Propagate feature macro configuration uniformly across all consumers.
target_compile_definitions(butter INTERFACE
    BUTTER_ENABLE_2D=$<BOOL:${BUTTER_ENABLE_2D}>
    BUTTER_ENABLE_3D=$<BOOL:${BUTTER_ENABLE_3D}>
    BUTTER_ENABLE_SIMD=$<BOOL:${BUTTER_ENABLE_SIMD}>
    BUTTER_ENABLE_JOBS=$<BOOL:${BUTTER_ENABLE_JOBS}>
    BUTTER_ENABLE_PROFILING=$<BOOL:${BUTTER_ENABLE_PROFILING}>
    BUTTER_ENABLE_DEBUG_DRAW=$<BOOL:${BUTTER_ENABLE_DEBUG_DRAW}>
    BUTTER_ENABLE_SNAPSHOTS=$<BOOL:${BUTTER_ENABLE_SNAPSHOTS}>
    BUTTER_ENABLE_DETERMINISM=$<BOOL:${BUTTER_ENABLE_DETERMINISM}>
    BUTTER_ENABLE_EXTENSIONS=$<BOOL:${BUTTER_ENABLE_EXTENSIONS}>)

if(BUTTER_ENABLE_AVX2_PACKETS OR BUTTER_ENABLE_AVX2)
    target_compile_definitions(butter INTERFACE BUTTER_ENABLE_AVX2_PACKETS BUTTER_ENABLE_AVX2=1)
    if(MSVC)
        target_compile_options(butter INTERFACE /arch:AVX2)
    else()
        target_compile_options(butter INTERFACE -mavx2 -ffp-contract=off)
    endif()
endif()

if(BUTTER_ENABLE_NEON)
    target_compile_definitions(butter INTERFACE BUTTER_ENABLE_NEON=1)
endif()

# Modular header-only interface targets (all exported under namespace butter::).
set(BUTTER_EXPORT_TARGETS butter)
foreach(mod core math physics2d physics3d character2d character3d vehicle ragdoll rope debug profiler)
    add_library(butter_${mod} INTERFACE)
    set_target_properties(butter_${mod} PROPERTIES EXPORT_NAME ${mod})
    target_link_libraries(butter_${mod} INTERFACE butter)
    add_library(butter::${mod} ALIAS butter_${mod})
    list(APPEND BUTTER_EXPORT_TARGETS butter_${mod})
endforeach()

if(BUTTER_BUILD_C_API AND BUTTER_ENABLE_2D AND BUTTER_ENABLE_3D)
    if(BUTTER_C_API_SHARED)
        add_library(butter_c SHARED src/c_api/butter_c.cpp)
        target_compile_definitions(butter_c PRIVATE BUTTER_C_API_EXPORTS INTERFACE BUTTER_C_API_SHARED)
    else()
        add_library(butter_c STATIC src/c_api/butter_c.cpp)
    endif()
    set_target_properties(butter_c PROPERTIES EXPORT_NAME c_api)
    target_link_libraries(butter_c PUBLIC butter)
    add_library(butter::c_api ALIAS butter_c)
    list(APPEND BUTTER_EXPORT_TARGETS butter_c)
endif()

if(BUTTER_INSTALL)
    install(TARGETS ${BUTTER_EXPORT_TARGETS} EXPORT ButterTargets)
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
