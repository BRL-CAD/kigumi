#pragma once

#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Kernel/global_functions.h>
#include <kigumi/AABB_tree/AABB_leaf.h>
#include <kigumi/AABB_tree/AABB_tree.h>
#include <kigumi/Mesh_entities.h>
#include <kigumi/Point_list.h>
#include <kigumi/Triangle_region.h>

#include <algorithm>
#include <array>
#include <iterator>
#include <kigumi/detail/detria.hpp>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace kigumi::internal {

using Exact_kernel = CGAL::Exact_predicates_exact_constructions_kernel;

struct Projected_vertex {
  Exact_kernel::FT x, y;
  const Exact_kernel::Point_3* point;
};

struct Detria_config : detria::DefaultTriangulationConfig<Projected_vertex, std::size_t> {
  struct PointGetter {
    const std::vector<Projected_vertex>* vertices;
    const Projected_vertex& operator()(std::size_t i) const { return vertices->at(i); }
  };
};

}  // namespace kigumi::internal

namespace detria::math {

// The custom getter keeps the coordinates exact even during detria's sort and segment tests.
template <>
inline Orientation orient2d<true, kigumi::internal::Projected_vertex>(
    const kigumi::internal::Projected_vertex& a, const kigumi::internal::Projected_vertex& b,
    const kigumi::internal::Projected_vertex& c) {
  using Point = kigumi::internal::Exact_kernel::Point_2;
  auto turn = CGAL::orientation(Point{a.x, a.y}, Point{b.x, b.y}, Point{c.x, c.y});
  if (turn == CGAL::COLLINEAR) return Orientation::Collinear;
  return turn == CGAL::LEFT_TURN ? Orientation::CCW : Orientation::CW;
}

template <>
inline CircleLocation incircle<true, kigumi::internal::Projected_vertex>(
    const kigumi::internal::Projected_vertex& a, const kigumi::internal::Projected_vertex& b,
    const kigumi::internal::Projected_vertex& c, const kigumi::internal::Projected_vertex& d) {
  // Dropping an axis preserves incidence but can distort circles.
  auto side = CGAL::coplanar_side_of_bounded_circle(*a.point, *b.point, *c.point, *d.point);
  if (side == CGAL::ON_BOUNDARY) {
    // detria tests the current diagonal ab against cd. Prefer the diagonal incident to
    // the least point so overlapping faces agree even with different insertion orders.
    return std::min(*c.point, *d.point) < std::min(*a.point, *b.point) ? CircleLocation::Inside
                                                                       : CircleLocation::Outside;
  }
  return side == CGAL::ON_BOUNDED_SIDE ? CircleLocation::Inside : CircleLocation::Outside;
}

}  // namespace detria::math

namespace kigumi {

template <class K>
class Triangulation {
  static_assert(std::is_same_v<K, internal::Exact_kernel>);
  using Index = std::size_t;
  using Triangle = std::array<Index, 3>;
  using Vertex = internal::Projected_vertex;
  using Backend = detria::Triangulation<Vertex, Index, internal::Detria_config>;

 public:
  using Vertex_handle = Index;
  struct Intersection_of_constraints_exception {};

  struct Contact : AABB_leaf {
    Contact(const Point_list<K>& points, Index id) : AABB_leaf(points.at(id).bbox()), index{id} {}
    Index index;
  };
  using Contacts = AABB_tree<Contact>;

  Triangulation(const Point_list<K>& points, Triangle_region, Index a, Index b, Index c)
      : points_{points}, ids_{a, b, c} {
    const auto& origin = points.at(a);
    auto normal = CGAL::cross_product(points.at(b) - origin, points.at(c) - origin);
    if (normal == CGAL::NULL_VECTOR) throw std::invalid_argument("degenerate source face");
    // Both windings of a common plane must use the same coordinates for cocircular ties.
    while (CGAL::is_zero(normal[axis_])) ++axis_;
    clockwise_ = CGAL::is_negative(normal[axis_]);
  }

  Vertex_handle insert(Index id, Triangle_region) {
    ids_.push_back(id);
    return id;
  }

  void insert_constraint(Vertex_handle a, Vertex_handle b) {
    if (a == b) throw std::invalid_argument("zero-length constraint");
    constraints_.push_back(make_edge(Vertex_index{a}, Vertex_index{b}));
  }

  struct Result {
    std::vector<Triangle> faces;
    std::vector<Edge> constraints;
  };

  template <class OutputIterator>
  Index get_faces(OutputIterator out) const {
    std::vector<Contact> contacts;
    for (auto id : ids_) contacts.emplace_back(points_, id);
    auto result = triangulate(Contacts{std::move(contacts)});
    for (const auto& face : result.faces) *out++ = face;
    return result.faces.size();
  }

  Result triangulate(const Contacts& contacts) const {
    Result result;
    auto ids = ids_;
    result.constraints = split_constraints(contacts, ids);
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    auto local = [&](Vertex_index v) {
      auto it = std::lower_bound(ids.begin(), ids.end(), v.idx());
      if (it == ids.end() || *it != v.idx())
        throw std::invalid_argument("unknown constraint endpoint");
      return static_cast<Index>(it - ids.begin());
    };

    std::vector<Vertex> vertices;
    vertices.reserve(ids.size());
    for (auto id : ids) {
      const auto& p = points_.at(id);
      vertices.push_back({p[(axis_ + 1) % 3], p[(axis_ + 2) % 3], &p});
    }

    Backend tri;
    tri.setPointGetter({&vertices}, vertices.size());
    for (auto [a, b] : result.constraints) tri.setConstrainedEdge(local(a), local(b));
    if (!tri.triangulate(true)) {
      if (tri.getError() == detria::TriangulationError::ConstrainedEdgeIntersection)
        throw Intersection_of_constraints_exception{};
      throw std::runtime_error(tri.getErrorMessage());
    }

    // The convex hull already is the source triangle, including any boundary subdivisions.
    tri.forEachTriangleOfEveryLocation(
        [&](const auto& t) { result.faces.push_back({ids.at(t.x), ids.at(t.y), ids.at(t.z)}); },
        clockwise_);
    return result;
  }

 private:
  std::vector<Edge> split_constraints(const Contacts& contacts, std::vector<Index>& ids) const {
    std::vector<Edge> edges;
    std::vector<const Contact*> candidates;
    std::vector<Vertex_index> interior;
    for (auto [a, b] : constraints_) {
      const auto& p = points_.at(a.idx());
      const auto& q = points_.at(b.idx());
      typename K::Segment_3 segment{p, q};
      candidates.clear();
      contacts.get_intersecting_leaves(std::back_inserter(candidates), segment.bbox());
      interior.clear();
      for (const auto* contact : candidates) {
        auto id = contact->index;
        if (id != a.idx() && id != b.idx() && segment.has_on(points_.at(id)))
          interior.emplace_back(id);
      }
      // Along a line, lexicographic order is monotone. Start at the lower endpoint.
      if (q < p) std::swap(a, b);
      std::sort(interior.begin(), interior.end(),
                [&](auto i, auto j) { return points_.at(i.idx()) < points_.at(j.idx()); });
      for (auto v : interior) {
        if (v == a) continue;
        ids.push_back(v.idx());
        edges.push_back(make_edge(a, v));
        a = v;
      }
      edges.push_back(make_edge(a, b));
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    return edges;
  }

  const Point_list<K>& points_;
  int axis_{};
  bool clockwise_;
  std::vector<Index> ids_;
  std::vector<Edge> constraints_;
};

}  // namespace kigumi
