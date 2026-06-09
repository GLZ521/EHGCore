# cmake_minimum_required(VERSION 3.17.5)
# project(EHGCore)
# set(CMAKE_CXX_STANDARD 17)
# set(CMAKE_CXX_STANDARD_REQUIRED ON)

# MATH(EXPR stack_size "4000*1024*1024")
# if (APPLE)
#     set(CMAKE_EXE_LINKER_FLAGS "-Wl,-stack_size,0x20000000")
# elseif(WIN32)
# #    find_package(ZLIB REQUIRED)
#     set(CMAKE_EXE_LINKER_FLAGS "-Wl,--stack,${stack_size}")
#     set (CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
#     set (CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
# endif ()

# if(NOT CMAKE_TOOLCHAIN_FILE)
#     set(CONAN_DIR "${CMAKE_SOURCE_DIR}/.conan/${CMAKE_BUILD_TYPE}")
#     set(CONAN_TOOLCHAIN_FILE "${CONAN_DIR}/conan_toolchain.cmake")

#     if(EXISTS "${CONAN_TOOLCHAIN_FILE}")
#         message(STATUS "Using Conan toolchain: ${CONAN_TOOLCHAIN_FILE}")
#         include("${CONAN_TOOLCHAIN_FILE}")
#     else()
#         message(FATAL_ERROR
#             "Conan toolchain not found: ${CONAN_TOOLCHAIN_FILE}\n"
#             "Please generate Conan dependencies first, for example:\n"
#             "  ./tools/conan/bin/conan install .conan/conanfile.txt "
#             "--output-folder=.conan/${CMAKE_BUILD_TYPE} "
#             "--build=missing -s build_type=${CMAKE_BUILD_TYPE}\n"
#         )
#     endif()
# else()
#     message(STATUS "Using external CMAKE_TOOLCHAIN_FILE: ${CMAKE_TOOLCHAIN_FILE}")
# endif()

# 6.9 为了兼容Debug和Release版本，使用CMAKE_BUILD_TYPE来区分不同的构建类型，并根据构建类型选择相应的Conan工具链文件。
cmake_minimum_required(VERSION 3.17.5)

# ============================================================
# Build type: support Debug / Release
# ============================================================
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release)

if(NOT CMAKE_BUILD_TYPE MATCHES "^(Debug|Release)$")
    message(FATAL_ERROR
        "Unsupported CMAKE_BUILD_TYPE='${CMAKE_BUILD_TYPE}'.\n"
        "Only Debug and Release are supported.\n"
    )
endif()

project(EHGCore)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ============================================================
# Conan toolchain
# Debug   -> .conan/Debug/conan_toolchain.cmake
# Release -> .conan/Release/conan_toolchain.cmake
# ============================================================
if(NOT CMAKE_TOOLCHAIN_FILE)
    set(CONAN_DIR "${CMAKE_SOURCE_DIR}/.conan/${CMAKE_BUILD_TYPE}")
    set(CONAN_TOOLCHAIN_FILE "${CONAN_DIR}/conan_toolchain.cmake")

    if(EXISTS "${CONAN_TOOLCHAIN_FILE}")
        message(STATUS "Using Conan toolchain: ${CONAN_TOOLCHAIN_FILE}")
        include("${CONAN_TOOLCHAIN_FILE}")
    else()
        message(FATAL_ERROR
            "Conan toolchain not found:\n"
            "  ${CONAN_TOOLCHAIN_FILE}\n\n"
            "Please generate Conan dependencies first:\n\n"
            "For Debug:\n"
            "  ./tools/conan/bin/conan install .conan/conanfile.txt "
            "--output-folder=.conan/Debug "
            "--build=missing -s build_type=Debug\n\n"
            "For Release:\n"
            "  ./tools/conan/bin/conan install .conan/conanfile.txt "
            "--output-folder=.conan/Release "
            "--build=missing -s build_type=Release\n"
        )
    endif()
else()
    message(STATUS "Using external CMAKE_TOOLCHAIN_FILE: ${CMAKE_TOOLCHAIN_FILE}")
endif()


if(APPLE)
    # CONAN 会修改OSX_ROOT的值，导致有问题，command_line 默认的地址是：/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -stdlib=libc++")
    set(CMAKE_OSX_SYSROOT $ENV{OSX_SDK_ROOT})
endif()

#header
include_directories(${PROJECT_SOURCE_DIR}/header)
include_directories(${PROJECT_SOURCE_DIR}/source)
include_directories(${PROJECT_SOURCE_DIR}/header/data)
file(GLOB_RECURSE EHGCORE_SOURCE
    ${PROJECT_SOURCE_DIR}/source/*.cpp
    ${PROJECT_SOURCE_DIR}/src/*.cpp)

include_directories(${PROJECT_SOURCE_DIR}/src)

include_directories(${PROJECT_SOURCE_DIR}/include)

include_directories(${PROJECT_SOURCE_DIR}/test)
file(GLOB_RECURSE TEST_SOURCE ${PROJECT_SOURCE_DIR}/test/*.cpp)

# spdlog
find_package(spdlog REQUIRED)
list(APPEND PUBLIC_LIBRARIES spdlog::spdlog)

# eigen
find_package(Eigen3 REQUIRED)
list(APPEND PUBLIC_LIBRARIES Eigen3::Eigen)

# fftw3
find_package(FFTW3 REQUIRED)
list(APPEND PUBLIC_LIBRARIES FFTW3::fftw3)

add_library(
        ${PROJECT_NAME}
        SHARED
        ${EHGCORE_SOURCE}
        )
add_executable(
    ${PROJECT_NAME}Test 
    ${TEST_SOURCE}
    )
target_link_libraries(${PROJECT_NAME}Test PUBLIC ${PROJECT_NAME})

add_executable(
    offline_sliding_dump_main
    ${PROJECT_SOURCE_DIR}/tools/offline_sliding_dump_main.cpp
)

target_link_libraries(offline_sliding_dump_main PUBLIC ${PROJECT_NAME})


#third part library
target_link_libraries(${PROJECT_NAME}  PUBLIC ${PUBLIC_LIBRARIES})

set(CMAKE_INSTALL_PREFIX ${PROJECT_BINARY_DIR}/install/${CMAKE_BUILD_TYPE})

install(
    TARGETS ${PROJECT_NAME}
    EXPORT ${PROJECT_NAME}Targets
    LIBRARY DESTINATION bin
    ARCHIVE DESTINATION bin
    RUNTIME DESTINATION bin
    INCLUDES DESTINATION  include
    )


