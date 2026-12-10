# Build the library
add_library(GeometryLibrary)

target_sources(GeometryLibrary
	PRIVATE
		# Add implementation files here
		src/point2.cpp
		src/segment2.cpp

	PUBLIC
		FILE_SET geometryHeaders
		TYPE HEADERS
		BASE_DIRS
			include
		FILES
			# Add the header files here e.g. include/vector.h
			include/point2.h
			include/segment2.h
)

target_link_libraries(GeometryLibrary
	PRIVATE
		MathLibrary
)
