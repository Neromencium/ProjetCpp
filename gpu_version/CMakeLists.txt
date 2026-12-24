cmake_minimum_required(VERSION 3.16)

project(EMM7_PROG1_TP3 VERSION 2026)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(FetchContent)
set(FETCHCONTENT_QUIET OFF)

set(Kokkos_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
  kokkos
  GIT_REPOSITORY https://github.com/kokkos/kokkos.git
  GIT_TAG        5.3.1
  GIT_SHALLOW    TRUE
)

set(TOML11_BUILD_TESTS OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
  toml11
  GIT_REPOSITORY https://github.com/ToruNiina/toml11.git
  GIT_TAG        v4.0.0
  GIT_SHALLOW    TRUE
)

set(KokkosKernels_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
  kokkoskernels
  GIT_REPOSITORY https://github.com/kokkos/kokkos-kernels.git
  GIT_TAG        5.3.1
  GIT_SHALLOW    TRUE
)

set(Kokkos_ENABLE_CUDA ON CACHE BOOL "" FORCE)
set(Kokkos_ENABLE_CUDA_LAMBDA ON CACHE BOOL "" FORCE)
set(Kokkos_ARCH_TURING75 ON CACHE BOOL "" FORCE)

FetchContent_MakeAvailable(kokkos kokkoskernels toml11)


file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/build")
file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/results")
file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/gnuplot_script")

set(LIBRARY_PATH_TOML "${CMAKE_BINARY_DIR}/_deps")

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/build")
set(CMAKE_BUILD_TYPE "Release" CACHE STRING "" FORCE)
#set(CMAKE_BUILD_TYPE "Debug" CACHE STRING "" FORCE)
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -Wall")

file(GLOB PROJECT_COMPILATION_FILE_LIST
  "${CMAKE_SOURCE_DIR}/src/*.cpp"
)

set(TARGET_NAME "exec_${CMAKE_BUILD_TYPE}")
add_executable(${TARGET_NAME} ${PROJECT_COMPILATION_FILE_LIST})

target_include_directories(${TARGET_NAME} PRIVATE
  "${CMAKE_SOURCE_DIR}/src"
  "${LIBRARY_PATH_TOML}"
)

target_link_libraries(${TARGET_NAME} PRIVATE 
    Kokkos::kokkos 
    Kokkos::kokkoskernels
)
