#pragma once

#include <cstddef>
#include <functional>
#include <limits>

namespace geometry {

// The odd mixing constant is the fractional golden ratio scaled to a machine word.
// Combining in order distinguishes the two directions of a halfedge.
template <class T>
void combine_hash(std::size_t& seed, const T& value) noexcept {
  constexpr std::size_t golden_ratio =
      std::numeric_limits<std::size_t>::digits == 64 ? 0x9e3779b97f4a7c15ULL : 0x9e3779b9U;
  seed ^= std::hash<T>{}(value) + golden_ratio + (seed << 6) + (seed >> 2);
}

}  // namespace geometry
