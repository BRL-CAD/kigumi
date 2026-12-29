#pragma once

#include <array>
#include <cstddef>
#include <geometry/combine_hash.h>

namespace kigumi::internal {

using geometry::combine_hash;

struct Array_hash {
  template <class T, std::size_t N>
  std::size_t operator()(const std::array<T, N>& values) const noexcept {
    std::size_t seed{};
    for (const auto& value : values) combine_hash(seed, value);
    return seed;
  }
};

}  // namespace kigumi::internal
