#pragma once

#include <kigumi/Hash.h>
#include <kigumi/Mesh_indices.h>

#include <array>
#include <unordered_set>
#include <utility>

namespace kigumi {

using Halfedge = std::array<Vertex_index, 2>;
using Edge = std::array<Vertex_index, 2>;
using Face = std::array<Vertex_index, 3>;

inline Edge make_edge(Vertex_index first, Vertex_index second) {
  if (first > second) {
    std::swap(first, second);
  }

  return {first, second};
}

using Halfedge_hash = internal::Array_hash;
using Edge_hash = internal::Array_hash;

using Edge_set = std::unordered_set<Edge, Edge_hash>;

}  // namespace kigumi
