cmake_minimum_required(VERSION 3.17.5)
project(algorithm)
set(CMAKE_CXX_STANDARD 14)
MATH(EXPR stack_size "4000*1024*1024")
if (APPLE)
    set(CMAKE_EXE_LINKER_FLAGS "-Wl,-stack_size,0x20000000")
elseif(WIN32)
#    find_package(ZLIB REQUIRED)
    set(CMAKE_EXE_LINKER_FLAGS "-Wl,--stack,${stack_size}")
    set (CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
    set (CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
endif ()

message(${CMAKE_SYSTEM_NAME})

#third part library dir
ADD_SUBDIRECTORY(${PROJECT_SOURCE_DIR}/third/fftw-3.3.10/)
#ADD_SUBDIRECTORY(${PROJECT_SOURCE_DIR}/third/eigen/)
include_directories(${PROJECT_SOURCE_DIR}/third/eigen/)

#header
include_directories(${PROJECT_SOURCE_DIR}/test)
file(GLOB TEST_SOURCE ${PROJECT_SOURCE_DIR}/test/*.cpp)

include_directories(${PROJECT_SOURCE_DIR}/header)
include_directories(${PROJECT_SOURCE_DIR}/header/data_structure/queue)
file(GLOB ALGORITHM_SOURCE ${PROJECT_SOURCE_DIR}/source/*.cpp)

include_directories(${PROJECT_SOURCE_DIR}/header/data)
file(GLOB DATA_SOURCE ${PROJECT_SOURCE_DIR}/source/data/*.cpp)

include_directories(${PROJECT_SOURCE_DIR}/header/training)
file(GLOB TRAINING_SOURCE ${PROJECT_SOURCE_DIR}/source/training/*.cpp)

include_directories(${PROJECT_SOURCE_DIR}/header/worker)
file(GLOB WORKER_SOURCE ${PROJECT_SOURCE_DIR}/source/worker/*.cpp)

if (CMAKE_SYSTEM_NAME MATCHES "Android")
    include_directories(${PROJECT_SOURCE_DIR}/export)
    file(GLOB EXPORT_SOURCE ${PROJECT_SOURCE_DIR}/export/*.cpp)
    add_library(
            algorithm
            SHARED
            ${TEST_SOURCE}
            ${ALGORITHM_SOURCE}
            ${EXPORT_SOURCE}
            ${DATA_SOURCE}
            ${TRAINING_SOURCE}
            ${WORKER_SOURCE}
    )
    find_library(
            log-lib
            log )

    target_link_libraries(
            algorithm
            ${log-lib})
else()
    add_executable(
            algorithm
            main.cpp
            ${TEST_SOURCE}
            ${ALGORITHM_SOURCE}
            ${DATA_SOURCE}
            ${TRAINING_SOURCE}
            ${WORKER_SOURCE}
    )

endif ()


#third part library
#target_compile_options(${TARGET} PUBLIC -fsanitize=address -fno-omit-frame-pointer)
#set_target_properties(${TARGET} PROPERTIES LINK_FLAGS -fsanitize=address)

target_link_libraries(algorithm  fftw3)
target_include_directories(algorithm PRIVATE ${PROJECT_SOURCE_DIR}/third/fftw-3.3.10/api)



#target_link_libraries(algorithm PUBLIC eigen)


