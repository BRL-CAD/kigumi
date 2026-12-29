#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace geometry {

// Move a finite box bound by a signed count of representable double values.
// This path is intended for small ULP margins, including steps through zero.
inline double advance_bound(double value, std::int64_t steps) {
  if (!std::isfinite(value)) throw std::domain_error("nonfinite bounding box");
  if (!steps) return value;
  const auto infinity = std::numeric_limits<double>::infinity();
  const auto direction = steps < 0 ? -infinity : infinity;
  const int increment = steps < 0 ? -1 : 1;
  while (steps) {
    value = std::nextafter(value, direction);
    if (!std::isfinite(value)) throw std::overflow_error("bounding box overflow");
    steps -= increment;
  }
  return value;
}

}  // namespace geometry
