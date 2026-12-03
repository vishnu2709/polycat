# CMake minimum version required
cmake_minimum_required(VERSION 3.20)

# Specify project name
project(polycat LANGUAGES CXX C Fortran)

# Set C++17 standard for chemfiles specifically
set(CMAKE_CXX_STANDARD 17)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/chemfiles)


# Set C++20 standard
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_FLAGS "-g")

# Specify executable
add_executable(polycat
    polycat.cpp
    input.cpp
    geometry.cpp
    atomic_masses.cpp
    comm.cpp )

add_executable(kmc
    kmc.cpp
    input.cpp
    geometry.cpp
    system.cpp
    electrostatics.cpp
    atomic_masses.cpp
    comm.cpp)

# Link vesin and xtb
# Point CMake at xtb's package config directory
#list(APPEND CMAKE_PREFIX_PATH
#  /Users/vishnura/Documents/xtb/build/lib/cmake/xtb
#)
find_package(PkgConfig REQUIRED)
pkg_check_modules(TBLITE REQUIRED IMPORTED_TARGET tblite)
find_package(OpenMP REQUIRED COMPONENTS Fortran CXX C)
find_package(MPI REQUIRED)

add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/vesin)

target_link_libraries(polycat PRIVATE vesin chemfiles PkgConfig::TBLITE )
target_link_libraries(kmc PRIVATE vesin chemfiles PkgConfig::TBLITE MPI::MPI_CXX )



# Header directory (here)
target_include_directories(polycat PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/vesin/include ${CMAKE_CURRENT_SOURCE_DIR}/chemfiles/include)
target_include_directories(kmc PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/vesin/include ${CMAKE_CURRENT_SOURCE_DIR}/chemfiles/include)
