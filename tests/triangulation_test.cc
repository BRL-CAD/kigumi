#include "reference_kernel.h"

#include <gtest/gtest.h>
#include <kigumi/Boolean_region_builder.h>
#include <kigumi/Corefine.h>
#include <kigumi/Triangulation.h>

#include <algorithm>
#include <array>
#include <iterator>
#include <stdexcept>
#include <vector>

#include "make_cube.h"

namespace {

using K = CGAL::Exact_predicates_exact_constructions_kernel;
using Points = kigumi::Point_list<K>;
using Triangulation = kigumi::Triangulation<K>;
using Triangle = std::array<std::size_t, 3>;
using R = kigumi::Triangle_region;
using Soup = kigumi::Triangle_soup<K>;

std::vector<Triangle> faces(const Triangulation& tri) {
  std::vector<Triangle> result;
  auto count = tri.get_faces(std::back_inserter(result));
  EXPECT_EQ(count, result.size());
  return result;
}

template <class Face, class Index>
bool has_edge(const std::vector<Face>& triangles, Index a, Index b) {
  return std::any_of(triangles.begin(), triangles.end(), [&](const auto& f) {
    return std::find(f.begin(), f.end(), a) != f.end() &&
           std::find(f.begin(), f.end(), b) != f.end();
  });
}

TEST(TriangulationTest, BoundaryMidpoint) {
  Points points;
  auto a = points.insert({0, 0, 0});
  auto b = points.insert({4, 0, 0});
  auto c = points.insert({0, 4, 0});
  auto m = points.insert({2, 0, 0});
  Triangulation tri{points, R::LEFT_FACE, a, b, c};
  tri.insert(m, R::LEFT_EDGE_01);
  tri.insert_constraint(tri.insert(a, R::LEFT_VERTEX_0), tri.insert(b, R::LEFT_VERTEX_1));
  auto result = faces(tri);
  ASSERT_EQ(result.size(), 2u);
  EXPECT_TRUE(has_edge(result, a, m));
  EXPECT_TRUE(has_edge(result, m, b));
  EXPECT_FALSE(has_edge(result, a, b));
}

TEST(TriangulationTest, OverlappingConstraintsWithExactInteriorPoints) {
  Points points;
  auto a = points.insert({0, 0, 0});
  auto b = points.insert({8, 0, 0});
  auto c = points.insert({0, 8, 0});
  K::FT epsilon{1};
  for (int bit = 0; bit < 70; ++bit) epsilon /= 2;
  auto p = points.insert({1, 1, 0});
  auto q = points.insert({5, 1, 0});
  auto m = points.insert({2, 1, 0});
  auto n = points.insert({2 + epsilon, 1, 0});
  auto off = points.insert({2, 1 + epsilon, 0});
  for (bool reverse : {false, true}) {
    Triangulation tri{points, R::LEFT_FACE, a, reverse ? c : b, reverse ? b : c};
    auto first = tri.insert(p, R::LEFT_FACE);
    auto last = tri.insert(q, R::LEFT_FACE);
    tri.insert_constraint(last, first);
    tri.insert_constraint(first, last);
    tri.insert_constraint(tri.insert(n, R::LEFT_FACE), first);
    tri.insert_constraint(tri.insert(m, R::LEFT_FACE), last);
    tri.insert(m, R::LEFT_FACE);
    tri.insert(off, R::LEFT_FACE);
    auto result = faces(tri);
    EXPECT_TRUE(has_edge(result, p, m));
    EXPECT_TRUE(has_edge(result, m, n));
    EXPECT_TRUE(has_edge(result, n, q));
    EXPECT_FALSE(has_edge(result, p, q));
    K::FT area{0};
    for (auto [i, j, k] : result) {
      auto normal = CGAL::normal(points.at(i), points.at(j), points.at(k));
      EXPECT_EQ(CGAL::sign(normal.z()), reverse ? CGAL::NEGATIVE : CGAL::POSITIVE);
      area += normal.z();
    }
    EXPECT_TRUE(area == (reverse ? -64 : 64));
  }
}

TEST(TriangulationTest, CrossingNeedsExplicitVertex) {
  Points points;
  auto a = points.insert({0, 0, 0});
  auto b = points.insert({8, 0, 0});
  auto c = points.insert({0, 8, 0});
  auto p = points.insert({1, 2, 0});
  auto q = points.insert({3, 2, 0});
  auto r = points.insert({2, 1, 0});
  auto s = points.insert({2, 3, 0});
  Triangulation tri{points, R::LEFT_FACE, a, b, c};
  auto add = [&](auto v) { return tri.insert(v, R::LEFT_FACE); };
  tri.insert_constraint(add(p), add(q));
  tri.insert_constraint(add(r), add(s));
  EXPECT_THROW(faces(tri), Triangulation::Intersection_of_constraints_exception);
  auto m = points.insert({2, 2, 0});
  add(m);
  auto result = faces(tri);
  for (auto v : {p, q, r, s}) EXPECT_TRUE(has_edge(result, v, m));
}

TEST(TriangulationTest, CocircularOverlapOnVerticalPlane) {
  Points points;
  auto a = points.insert({0, 0, 0});
  auto b = points.insert({0, 8, 0});
  auto c = points.insert({0, 0, 8});
  auto p = points.insert({0, 1, 1});
  auto q = points.insert({0, 3, 1});
  auto r = points.insert({0, 3, 3});
  auto s = points.insert({0, 1, 3});
  std::array square{p, q, r, s};
  for (bool reverse : {false, true}) {
    Triangulation tri{points, R::LEFT_FACE, a, reverse ? c : b, reverse ? b : c};
    if (reverse) std::reverse(square.begin(), square.end());
    for (auto id : square) tri.insert(id, R::LEFT_FACE);
    for (std::size_t i = 0; i < square.size(); ++i)
      tri.insert_constraint(square[i], square[(i + 1) % square.size()]);
    auto result = faces(tri);
    EXPECT_TRUE(has_edge(result, p, r));
    EXPECT_FALSE(has_edge(result, q, s));
  }
}

TEST(TriangulationTest, InCircleUsesOriginalPlaneMetric) {
  // (u+v, u, v) maps the projected square to a rhombus. The long diagonal pr
  // would win the projected circle tie, but the correct Delaunay edge is qs.
  Points points;
  auto add = [&](int u, int v) { return points.insert({u + v, u, v}); };
  auto a = add(0, 0), b = add(8, 0), c = add(0, 8);
  Triangulation tri{points, R::LEFT_FACE, a, b, c};
  auto p = tri.insert(add(1, 1), R::LEFT_FACE);
  auto q = tri.insert(add(3, 1), R::LEFT_FACE);
  auto r = tri.insert(add(3, 3), R::LEFT_FACE);
  auto s = tri.insert(add(1, 3), R::LEFT_FACE);
  tri.insert_constraint(p, q);
  tri.insert_constraint(q, r);
  tri.insert_constraint(r, s);
  tri.insert_constraint(s, p);
  auto result = faces(tri);
  EXPECT_TRUE(has_edge(result, q, s));
  EXPECT_FALSE(has_edge(result, p, r));
}

TEST(TriangulationTest, RejectsDegenerateInput) {
  Points points;
  auto a = points.insert({0, 0, 0});
  auto b = points.insert({1, 0, 0});
  auto c = points.insert({2, 0, 0});
  EXPECT_THROW(Triangulation(points, R::LEFT_FACE, a, b, c), std::invalid_argument);
}

TEST(CorefineTest, LeftOnlyAllowsCrossingCutsOnUnusedOperand) {
  Soup sheet;
  sheet.add_face({sheet.add_vertex({-2, 0, -1}), sheet.add_vertex({2, 0, -1}),
                  sheet.add_vertex({0, 0, 1})});
  sheet.add_face({sheet.add_vertex({0, -2, -1}), sheet.add_vertex({0, 2, -1}),
                  sheet.add_vertex({0, 0, 1})});
  Soup cutter;
  auto face = cutter.add_face({cutter.add_vertex({-8, -8, 0}), cutter.add_vertex({8, -8, 0}),
                               cutter.add_vertex({0, 8, 0})});

  // The two segments cross on the cutter, but each sheet triangle
  // independently splits into a triangle and a quadrilateral.
  kigumi::Corefine refine{sheet, cutter, kigumi::Corefine_mode::LEFT_ONLY};
  for (auto fi : sheet.faces()) {
    std::vector<kigumi::Face> pieces;
    refine.get_left_faces(fi, std::back_inserter(pieces));
    EXPECT_EQ(pieces.size(), 3u);
  }
  std::vector<kigumi::Face> unused;
  EXPECT_THROW(refine.get_right_faces(face, std::back_inserter(unused)), std::logic_error);
}

TEST(CorefineTest, ContactFromAnotherPairSplitsBothOperandsAndBorder) {
  // Synthetic T-junction for testing refinement only, outside the Boolean input contract.
  Soup base;
  auto base_face = base.add_face(
      {base.add_vertex({0, 0, 0}), base.add_vertex({8, 0, 0}), base.add_vertex({0, 8, 0})});
  Soup cuts;
  K::Point_3 p{1, 1, 0}, q{5, 1, 0}, m{3, 1, 0};
  auto segment =
      cuts.add_face({cuts.add_vertex(p), cuts.add_vertex(q), cuts.add_vertex({1, 1, 3})});
  cuts.add_face({cuts.add_vertex(m), cuts.add_vertex({3, 2, 1}), cuts.add_vertex({4, 2, 1})});
  for (bool swapped : {false, true}) {
    kigumi::Corefine refine{swapped ? cuts : base, swapped ? base : cuts};
    std::vector<kigumi::Face> left, right;
    refine.get_left_faces(swapped ? segment : base_face, std::back_inserter(left));
    refine.get_right_faces(swapped ? base_face : segment, std::back_inserter(right));
    auto points = refine.take_points();
    auto id = [&](const auto& point) {
      auto it = std::find(points.begin(), points.end(), point);
      return kigumi::Vertex_index{static_cast<std::size_t>(it - points.begin())};
    };
    auto border = refine.get_intersecting_edges();
    ASSERT_EQ(border.size(), 2u);
    for (auto v : {id(p), id(q)}) {
      EXPECT_TRUE(border.count(kigumi::make_edge(v, id(m))));
      EXPECT_TRUE(has_edge(left, v, id(m)));
      EXPECT_TRUE(has_edge(right, v, id(m)));
    }
  }
}

TEST(CorefineTest, PartialFaceContactHasEmptyRegularizedIntersection) {
  auto shear = [](const auto& region) {
    Soup result;
    const auto& soup = region.boundary();
    for (auto vi : soup.vertices()) {
      const auto& p = soup.point(vi);
      result.add_vertex({p.x() + p.y(), p.y() + p.z(), p.z()});
    }
    for (auto fi : soup.faces()) result.add_face(soup.face(fi));
    return kigumi::Region<K>{std::move(result)};
  };
  // Before the invertible shear, these boxes meet only on the plane y = 0.
  auto a = shear(make_cube<K>({0, 0, 0}, {3, 3, 3}, {}));
  auto b = shear(make_cube<K>({-2, -3, 1}, {1, 0, 4}, {}));
  for (bool swap : {false, true}) {
    kigumi::Boolean_region_builder build{swap ? b : a, swap ? a : b};
    EXPECT_EQ(build.warnings(), kigumi::Warnings::NONE);
    EXPECT_TRUE(build(kigumi::Boolean_operator::INTERSECTION).is_empty());
  }
}

TEST(CorefineTest, ReusesNonManifoldResultAsOperand) {
  using Op = kigumi::Boolean_operator;
  auto a = make_cube<K>({0, 0, 0}, {2, 2, 2}, {});
  auto b = make_cube<K>({2, 2, 0}, {4, 4, 2}, {});
  auto cutter = make_cube<K>({1, 1, -1}, {3, 3, 3}, {});
  auto touching = kigumi::Boolean_region_builder{a, b}(Op::UNION);
  kigumi::Boolean_region_builder build{touching, cutter};
  ASSERT_EQ(build.warnings(), kigumi::Warnings::NONE);
  auto check = [&](Op op, int expected) {
    auto result = build(op);
    const auto& soup = result.boundary();
    K::FT volume{0};
    for (auto fi : soup.faces()) {
      const auto& f = soup.face(fi);
      EXPECT_FALSE(soup.triangle(fi).is_degenerate());
      volume +=
          CGAL::volume(K::Point_3{0, 0, 0}, soup.point(f[0]), soup.point(f[1]), soup.point(f[2]));
    }
    EXPECT_TRUE(volume == expected);
  };
  check(Op::INTERSECTION, 4);
  check(Op::DIFFERENCE, 12);
  check(Op::UNION, 28);
}

}  // namespace
