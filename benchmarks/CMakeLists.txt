foreach(bench_name bench_collision bench_solver bench_2d bench_2d_solver_quality bench_2d_adaptive bench_3d)
    add_executable(${bench_name} ${bench_name}.cpp)
    target_link_libraries(${bench_name} PRIVATE butter)
endforeach()

find_package(Threads REQUIRED)
add_executable(bench_suite_80 bench_suite_80.cpp)
target_link_libraries(bench_suite_80 PRIVATE butter Threads::Threads)

if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
endif()

# Check the same normalized sources for downloaded archives and offline builds.
function(verify_reference root expected output)
    set(inputs ${ARGN})
    list(SORT inputs)
    set(manifest "")
    foreach(input IN LISTS inputs)
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${root}/${input}")
        file(READ "${root}/${input}" contents)
        string(REPLACE "\r\n" "\n" contents "${contents}")
        string(SHA256 hash "${contents}")
        string(APPEND manifest "${input}:${hash}\n")
    endforeach()
    string(SHA256 fingerprint "${manifest}")
    if(NOT fingerprint STREQUAL expected)
        message(FATAL_ERROR "Unexpected source fingerprint for ${root}: ${fingerprint}, expected ${expected}")
    endif()
    file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/${output}.sha256" "${manifest}")
    set(${output} "${fingerprint}" PARENT_SCOPE)
endfunction()

option(BUTTER_COMPARE_BOX2D "Build the Box2D 3.2.0 comparison (CMake 3.22+)" OFF)
set(BUTTER_BOX2D_SOURCE_DIR "" CACHE PATH "Existing Box2D 3.2.0 source")
if(BUTTER_COMPARE_BOX2D)
    enable_language(C)
    if(NOT BUTTER_BOX2D_SOURCE_DIR)
        include(FetchContent)
        FetchContent_Declare(butter_box2d
            URL https://codeload.github.com/erincatto/box2d/tar.gz/refs/tags/v3.2.0
            URL_HASH SHA256=ffec747b27a2267016f8d0240d658c82d187fb2271fa0f69fcbe53fbc067180d
            SOURCE_SUBDIR butter-unused)
        FetchContent_MakeAvailable(butter_box2d)
        set(BUTTER_BOX2D_SOURCE_DIR "${butter_box2d_SOURCE_DIR}")
    endif()
    file(GLOB_RECURSE box2d_inputs RELATIVE "${BUTTER_BOX2D_SOURCE_DIR}" CONFIGURE_DEPENDS
        "${BUTTER_BOX2D_SOURCE_DIR}/include/*.h" "${BUTTER_BOX2D_SOURCE_DIR}/src/*.c"
        "${BUTTER_BOX2D_SOURCE_DIR}/src/*.h" "${BUTTER_BOX2D_SOURCE_DIR}/src/*.inl"
        "${BUTTER_BOX2D_SOURCE_DIR}/src/*.cpp")
    verify_reference("${BUTTER_BOX2D_SOURCE_DIR}"
        19fd325b3800134acd91bdd38d076c9c01e7088800d5f279f99c320bb6774d94
        box2d_hash ${box2d_inputs} CMakeLists.txt src/CMakeLists.txt)
    set(BOX2D_DOUBLE_PRECISION OFF)
    add_subdirectory("${BUTTER_BOX2D_SOURCE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/box2d" EXCLUDE_FROM_ALL)
    if(MSVC)
        target_compile_options(box2d PRIVATE /utf-8)
    endif()
    add_executable(bench_2d_compare bench_2d_compare.cpp)
    find_package(Threads REQUIRED)
    target_link_libraries(bench_2d_compare PRIVATE butter box2d Threads::Threads)
    file(GLOB_RECURSE butter_inputs CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/include/butter/physics2d/*.h"
        "${PROJECT_SOURCE_DIR}/include/butter/math/*.h")
    list(APPEND butter_inputs "${PROJECT_SOURCE_DIR}/include/butter/material.h")
    list(APPEND butter_inputs "${CMAKE_CURRENT_SOURCE_DIR}/bench_2d_compare.cpp" "${CMAKE_CURRENT_SOURCE_DIR}/task_pool.h")
    list(SORT butter_inputs)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${butter_inputs})
    set(butter_manifest "")
    foreach(input IN LISTS butter_inputs)
        file(SHA256 "${input}" input_hash)
        file(RELATIVE_PATH input_name "${PROJECT_SOURCE_DIR}" "${input}")
        string(APPEND butter_manifest "${input_name}:${input_hash}\n")
    endforeach()
    string(SHA256 butter_hash "${butter_manifest}")
    target_compile_definitions(bench_2d_compare PRIVATE
        BUTTER_BOX2D_HASH="${box2d_hash}" BUTTER_SOURCE_HASH="${butter_hash}" BUTTER_BUILD_CONFIG="$<CONFIG>"
        BUTTER_COMPILER="${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}")
endif()

option(BUTTER_COMPARE_JOLT "Build the pinned Jolt 5.7.0 comparison" OFF)
set(BUTTER_JOLT_SOURCE_DIR "" CACHE PATH "Existing checkout of the pinned Jolt revision")
if(BUTTER_COMPARE_JOLT)
    set(jolt_revision cf16769bb0ede9c45d57d06068ff0689e9702f5c)
    set(USE_STATIC_MSVC_RUNTIME_LIBRARY OFF)
    set(OVERRIDE_CXX_FLAGS OFF)
    set(INTERPROCEDURAL_OPTIMIZATION OFF)
    set(ENABLE_ALL_WARNINGS OFF)
    set(GENERATE_DEBUG_SYMBOLS OFF)
    set(PROFILER_IN_DEBUG_AND_RELEASE OFF)
    set(DEBUG_RENDERER_IN_DEBUG_AND_RELEASE OFF)
    set(DISABLE_CUSTOM_ALLOCATOR OFF)
    if(BUTTER_JOLT_SOURCE_DIR)
        set(jolt_source "${BUTTER_JOLT_SOURCE_DIR}")
    else()
        include(FetchContent)
        FetchContent_Declare(butter_jolt
            URL https://codeload.github.com/jrouwe/JoltPhysics/tar.gz/refs/tags/v5.7.0
            URL_HASH SHA256=9a0a405f2375dc4bd9f72486c56e1cbc7794c6a62e42fc48fadea45dfc93dacc
            # Verify sources before adding the library, also in fetched builds.
            SOURCE_SUBDIR butter-unused)
        FetchContent_MakeAvailable(butter_jolt)
        set(jolt_source "${butter_jolt_SOURCE_DIR}")
    endif()
    # Verify the compiled source also for offline checkouts and source archives.
    file(GLOB_RECURSE jolt_inputs RELATIVE "${jolt_source}" CONFIGURE_DEPENDS "${jolt_source}/Jolt/*.h"
        "${jolt_source}/Jolt/*.cpp" "${jolt_source}/Jolt/*.inl" "${jolt_source}/Jolt/*.cmake")
    verify_reference("${jolt_source}"
        1309cfa7210664476432d3ff540c5f398715618d97258ab236576c32b1e7331a
        jolt_hash ${jolt_inputs} Build/CMakeLists.txt)
    if(POLICY CMP0177)
        set(CMAKE_POLICY_DEFAULT_CMP0177 NEW)
    endif()
    add_subdirectory("${jolt_source}/Build" "${CMAKE_CURRENT_BINARY_DIR}/jolt" EXCLUDE_FROM_ALL)
    add_executable(bench_3d_compare bench_3d_compare.cpp)
    target_link_libraries(bench_3d_compare PRIVATE butter Jolt)
    file(GLOB_RECURSE butter3d_inputs CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/include/butter/physics3d/*.h"
        "${PROJECT_SOURCE_DIR}/include/butter/math/*.h")
    list(APPEND butter3d_inputs "${PROJECT_SOURCE_DIR}/include/butter/material.h"
        "${CMAKE_CURRENT_SOURCE_DIR}/bench_3d_compare.cpp")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${butter3d_inputs})
    set(manifest "")
    foreach(input IN LISTS butter3d_inputs)
        file(READ "${input}" contents)
        string(REPLACE "\r\n" "\n" contents "${contents}")
        string(SHA256 hash "${contents}")
        file(RELATIVE_PATH name "${PROJECT_SOURCE_DIR}" "${input}")
        string(APPEND manifest "${name}:${hash}\n")
    endforeach()
    string(SHA256 butter3d_hash "${manifest}")
    target_compile_definitions(bench_3d_compare PRIVATE BUTTER_JOLT_REVISION="${jolt_revision}"
        BUTTER_SOURCE_HASH="${butter3d_hash}" BUTTER_BUILD_CONFIG="$<CONFIG>"
        BUTTER_COMPILER="${CMAKE_CXX_COMPILER_ID}-${CMAKE_CXX_COMPILER_VERSION}")
endif()
