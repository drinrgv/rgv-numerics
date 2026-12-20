# Minimum cmake version requirement
cmake_minimum_required(VERSION 3.23)

# Project name and programming language
project(RGVNumerics LANGUAGES CXX)

# The cpp version required
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Define the executable and the source files
add_executable(main)

add_subdirectory(libs/math)
add_subdirectory(libs/geometry)

target_sources(main
	PRIVATE
		src/main.cpp
)

target_link_libraries(main
	PRIVATE
		MathLibrary
		GeometryLibrary
)
