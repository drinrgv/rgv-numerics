cmake_minimum_required(VERSION 3.23)
project(RGVNumerics LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Each module exposes its headers and an rgv::name alias.
function(rgv_add_library name)
    add_library(rgv_${name} STATIC ${ARGN})
    add_library(rgv::${name} ALIAS rgv_${name})
    target_include_directories(rgv_${name} PUBLIC "${PROJECT_SOURCE_DIR}/include")
endfunction()

rgv_add_library(math
    src/math/gauss_legendre.cpp
    src/math/linear_solver.cpp
    src/math/types.cpp
)

rgv_add_library(mesh
    src/mesh/generator1d.cpp
)

rgv_add_library(field
    src/field/field1d.cpp
)
target_link_libraries(rgv_field PUBLIC rgv::mesh)

# assemblePoisson1D is a template defined in assembly1D.hpp.
rgv_add_library(fem
    src/fem/boundary.cpp
    src/fem/element1d.cpp
    src/fem/evaluation1d.cpp
    src/fem/lagrange1d.cpp
    src/fem/mapping1d.cpp
)
target_link_libraries(rgv_fem PUBLIC rgv::math rgv::mesh)

rgv_add_library(fvm
    src/fvm/diffusion_1d.cpp
    src/fvm/source.cpp
)
target_link_libraries(rgv_fvm PUBLIC rgv::math rgv::mesh)

rgv_add_library(io
    src/io/csv.cpp
    src/io/printing.cpp
)
target_link_libraries(rgv_io PUBLIC rgv::math rgv::mesh)

add_executable(main src/main.cpp)
target_link_libraries(main PRIVATE
    rgv::fem
    rgv::field
    rgv::io
    rgv::math
    rgv::mesh
    rgv::fvm
)
