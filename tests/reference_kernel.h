#pragma once

// The face-intersection oracle needs additional CGAL overloads. Include them
// before the kernel so qualified lookup is identical in every unit test.
#include <CGAL/Intersections_3/Segment_3_Segment_3.h>
#include <CGAL/Intersections_3/Triangle_3_Triangle_3.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
