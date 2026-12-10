#include "vector2.h"
#include "segment2.h"

double geometry::segment2::length() const {
	math::vector2 v{end.x - start.x, end.y - start.y};
	return v.magnitude();
}
