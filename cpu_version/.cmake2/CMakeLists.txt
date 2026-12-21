cmake_minimum_required(VERSION 3.14) # FetchContent est disponible à partir de 3.11, 3.14+ recommandé

project(EMM7_PROG1_TP3 VERSION 2026)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(FetchContent)
set(FETCHCONTENT_QUIET OFF)

# Optionnel : si tu as déjà cloné les dépôts dans un dossier, tu peux passer par exemple :
# cmake -DFETCHCONTENT_SOURCE_DIR_EIGEN=/chemin/vers/eigen -DFETCHCONTENT_SOURCE_DIR_TOML11=/chemin/vers/toml11 ..

FetchContent_Declare(
  eigen
  GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
  GIT_TAG        3.4.0
  GIT_SHALLOW    TRUE
)

set(TOML11_BUILD_TESTS OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
  toml11
  GIT_REPOSITORY https://github.com/ToruNiina/toml11.git
  GIT_TAG        v3.7.1
  GIT_SHALLOW    TRUE
)

FetchContent_MakeAvailable(eigen toml11)

file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/build")
file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/results")
file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/gnuplot_script")

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/build")
set(CMAKE_BUILD_TYPE "Release" CACHE STRING "" FORCE)
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -Wall")

file(GLOB PROJECT_COMPILATION_FILE_LIST
  "src/*.cpp"
  "*.cpp"
)

set(TARGET_NAME "exec_${CMAKE_BUILD_TYPE}")
add_executable(${TARGET_NAME} ${PROJECT_COMPILATION_FILE_LIST})

# Eigen est header-only : son répertoire source contient "Eigen/"
target_include_directories(${TARGET_NAME} PRIVATE
  ${eigen_SOURCE_DIR}
  ${toml11_SOURCE_DIR}
)
