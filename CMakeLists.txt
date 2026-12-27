cmake_minimum_required(VERSION 3.23)

project(RGVNumerics LANGUAGES CXX)

# ========================================
# Project configuration
# ========================================

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ========================================
# Math library
# ========================================

add_library(rgv_math STATIC
    src/math/linear_solver.cpp
)

add_library(rgv::math ALIAS rgv_math)

target_include_directories(rgv_math PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)


set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ========================================
# Mesh library
# ========================================

add_library(rgv_mesh STATIC
    src/mesh/generator1d.cpp
)

add_library(rgv::mesh ALIAS rgv_mesh)

target_include_directories(rgv_mesh PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

# ========================================
# Field library
# ========================================

add_library(rgv_field STATIC
    src/field/field1d.cpp
)

add_library(rgv::field ALIAS rgv_field)

target_include_directories(rgv_field PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

target_link_libraries(rgv_field PUBLIC
    rgv::mesh
)

# ========================================
# FEM library
# ========================================

add_library(rgv_fem STATIC
    src/fem/lagrange1d.cpp
    src/fem/boundary.cpp
    src/fem/assembly1d.ccp
    src/fem/element1d.cpp
    src/fem/mapping1d.cpp
    src/fem/evaluation.cpp
)

add_library(rgv::fem ALIAS rgv_fem)

target_include_directories(rgv_fem PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

# ========================================
# FEM library
# ========================================

#add_library(rgv_io STATIC
#)

#add_library(rgv::io ALIAS rgv_io)

#target_include_directories(rgv_io PUBLIC
#    ${CMAKE_CURRENT_SOURCE_DIR}/include
#)

# ========================================
# Main executable
# ========================================

add_executable(main
    src/main.cpp
)

target_link_libraries(main PRIVATE
    rgv::math
    rgv::mesh
    rgv::field
    rgv::fem
)
