#include "vector2.h"
#include "vector3.h"
#include "point2.h"
#include "segment2.h"
#include <iostream>

int main() {
	math::vector3 a{1, 2, 3};
	math::vector3 b{4, 5, 6};

	math::vector2 c{1, 2};
	math::vector2 d{3, 4};

	std::cout << a.magnitude() << '\n';
	std::cout << a.magnitudeSquared() << '\n';
	std::cout << a.dot(b) << '\n';
	std::cout << a.cross(b) << '\n';
	std::cout << b.cross(a) << '\n';
	std::cout << a.cross(a) << '\n';
	std::cout << a.normalized() << '\n';
	std::cout << a.distance(b) << '\n';
	std::cout << a.angle(b) << '\n';
	std::cout << a + b << '\n';
	std::cout << a - b << '\n';
	std::cout << a * 2 << '\n';
	std::cout << a / 2 << '\n';

	std::cout << c.magnitude() << '\n';
	std::cout << c.magnitudeSquared() << '\n';
	std::cout << c.dot(d) << '\n';
	std::cout << c.cross(d) << '\n';
	std::cout << d.cross(c) << '\n';
	std::cout << c.cross(d) << '\n';
	std::cout << c.normalized() << '\n';
	std::cout << c.distance(d) << '\n';
	std::cout << c.angle(d) << '\n';
	std::cout << c + d << '\n';
	std::cout << c - d << '\n';
	std::cout << c * 2 << '\n';
	std::cout << c / 2 << '\n';
	
	geometry::point2 p1{2, 4};
	geometry::point2 p2{3, 7};

	geometry::segment2 s{p1, p2};

	std::cout << s.length() << '\n';

	return 0;
}
