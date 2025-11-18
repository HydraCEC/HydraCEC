cmake_minimum_required(VERSION 3.16)
project(HydraCEC VERSION 1.0.0 LANGUAGES CXX C)

#------------------------------------------------------------------------------
# Global build configuration
#------------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Ofast -mavx2 -march=native -g")
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Ofast -mavx2 -march=native -g")

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)

find_package(OpenMP REQUIRED)

#------------------------------------------------------------------------------
# kissat (third_party/kissat-sc24)
#------------------------------------------------------------------------------
set(KISSAT_SOURCE_DIR ${CMAKE_SOURCE_DIR}/third_party/kissat-sc24)
set(KISSAT_BUILD_DIR ${KISSAT_SOURCE_DIR}/build)
set(KISSAT_LIBRARY ${KISSAT_BUILD_DIR}/libkissat.a)
file(MAKE_DIRECTORY ${KISSAT_BUILD_DIR})

if(NOT EXISTS ${KISSAT_LIBRARY})
    message(WARNING "kissat library not found at ${KISSAT_LIBRARY}. Run ./build.sh to build the third-party solver.")
endif()

add_library(kissat STATIC IMPORTED GLOBAL)
set_target_properties(kissat PROPERTIES
    IMPORTED_LOCATION ${KISSAT_LIBRARY}
    INTERFACE_INCLUDE_DIRECTORIES ${KISSAT_SOURCE_DIR}
)

#------------------------------------------------------------------------------
# HydraCEC executable
#------------------------------------------------------------------------------
set(SRC_ROOT ${CMAKE_SOURCE_DIR}/src)
file(GLOB_RECURSE HYDRACEC_SOURCES
    "${SRC_ROOT}/*.cpp"
    "${SRC_ROOT}/*.c"
)

add_executable(HydraCEC ${HYDRACEC_SOURCES})

target_include_directories(HydraCEC PRIVATE
    ${SRC_ROOT}
    ${KISSAT_SOURCE_DIR}
)

target_link_libraries(HydraCEC PRIVATE
    kissat
    OpenMP::OpenMP_CXX
    pthread
)

target_compile_options(HydraCEC PRIVATE
    $<$<CXX_COMPILER_ID:GNU>:-fopenmp>
    $<$<CXX_COMPILER_ID:Clang>:-fopenmp>
)
