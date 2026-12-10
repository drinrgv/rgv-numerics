#pragma once
#include "point2.h"

namespace geometry {
	struct segment2 {
		point2 start, end;
		
		double length() const;
	};
}
