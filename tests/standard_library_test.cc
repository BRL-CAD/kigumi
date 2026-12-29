#include "reference_kernel.h"

#include <CGAL/Kernel/hash_functions.h>
#include <CGAL/Simple_cartesian.h>
#include <boost/operators.hpp>
#include <geometry/advance_bound.h>
#include <gtest/gtest.h>
#include <kigumi/Context.h>
#include <kigumi/Triangle_mesh.h>
#include <kigumi/io.h>
#include <kigumi/parallel_sort.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iterator>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

namespace {

using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Index = kigumi::Face_index;

template <class Iterator>
using Category = typename std::iterator_traits<Iterator>::iterator_category;

static_assert(std::is_same_v<Category<kigumi::Face_iterator>, std::random_access_iterator_tag>);
static_assert(std::is_same_v<Category<kigumi::Vertex_iterator>, std::random_access_iterator_tag>);
static_assert(std::is_same_v<Category<kigumi::Face_around_edge_iterator>, std::forward_iterator_tag>);
static_assert(std::is_same_v<Category<kigumi::Face_around_face_iterator>, std::forward_iterator_tag>);

TEST(StandardLibrary, SignedIndexDistances) {
  kigumi::Face_iterator first{Index{0}};
  auto last = first + 5;
  EXPECT_EQ(last - first, 5);
  EXPECT_EQ(first - last, -5);
  EXPECT_EQ(last[-2], Index{3});
  EXPECT_EQ(*--last, Index{4});
  EXPECT_EQ(*(2 + first), Index{2});
}

TEST(StandardLibrary, BranchAdjacencyAndBorders) {
  kigumi::Triangle_mesh<Kernel> mesh;
  auto a = mesh.add_vertex({0, 0, 0});
  auto b = mesh.add_vertex({1, 0, 0});
  auto c = mesh.add_vertex({0, 1, 0});
  auto d = mesh.add_vertex({0, 0, 1});
  auto e = mesh.add_vertex({0, -1, 0});
  auto f = mesh.add_face({a, b, c});
  auto g = mesh.add_face({b, a, d});
  auto h = mesh.add_face({a, b, e});
  mesh.finalize();
  auto neighbors = mesh.faces_around_face(f, {});
  EXPECT_EQ((std::vector<Index>{neighbors.begin(), neighbors.end()}), (std::vector<Index>{g, h}));
  EXPECT_TRUE(mesh.faces_around_face(g, {kigumi::make_edge(a, b)}).empty());
  EXPECT_TRUE(mesh.faces_around_edge(kigumi::make_edge(c, d)).empty());
}

TEST(StandardLibrary, LittleEndianEncoding) {
  const std::uint32_t value = 0x01020304;
  std::stringstream stream;
  kigumi::kigumi_write<std::uint32_t>(stream, value);
  EXPECT_EQ(stream.str(), std::string("\x04\x03\x02\x01", 4));
  std::uint32_t restored{};
  kigumi::kigumi_read<std::uint32_t>(stream, restored);
  EXPECT_EQ(value, restored);
}

TEST(StandardLibrary, ExactRationalRoundTrip) {
  using Rational = boost::multiprecision::cpp_rational;
  const Rational value = -Rational(7) / ((boost::multiprecision::cpp_int(1) << 200) + 1);
  std::stringstream stream;
  kigumi::kigumi_write<Rational>(stream, value);
  Rational restored;
  kigumi::kigumi_read<Rational>(stream, restored);
  EXPECT_EQ(value, restored);
}

TEST(StandardLibrary, NestedThreadContexts) {
  struct Options {
    int value = 0;
  };
  using Context = kigumi::Context<Options>;
  Context outer{Options{1}};
  {
    Context nested{Options{2}};
    EXPECT_EQ(Context::current().value, 2);
    std::thread worker([] { EXPECT_EQ(Context::current().value, 0); });
    worker.join();
  }
  EXPECT_EQ(Context::current().value, 1);
}

TEST(StandardLibrary, CheckedIntegerConversions) {
  EXPECT_EQ(kigumi::checked_cast<int>(-1), -1);
  EXPECT_EQ(kigumi::checked_cast<std::uint8_t>(255), 255);
  EXPECT_THROW(kigumi::checked_cast<unsigned>(-1), std::runtime_error);
  EXPECT_THROW(kigumi::checked_cast<std::int8_t>(-129), std::runtime_error);
  EXPECT_THROW(kigumi::checked_cast<std::int8_t>(128u), std::runtime_error);
  EXPECT_THROW(kigumi::checked_cast<std::int64_t>(std::numeric_limits<std::uint64_t>::max()),
               std::runtime_error);
}

TEST(StandardLibrary, UnevenParallelSort) {
  kigumi::Threading_options options;
  options.set_num_threads(3);
  kigumi::Threading_context context{options};
  std::vector<int> values(4097);
  std::iota(values.begin(), values.end(), 0);
  auto expected = values;
  std::reverse(expected.begin(), expected.end());
  kigumi::parallel_sort(values.begin(), values.end(), std::greater<>{});
  EXPECT_EQ(values, expected);
}

TEST(StandardLibrary, BoundingBoxMargins) {
  using Limits = std::numeric_limits<double>;
  const double tiny = Limits::denorm_min();
  EXPECT_EQ(geometry::advance_bound(-tiny, 2), tiny);
  EXPECT_EQ(geometry::advance_bound(tiny, -2), -tiny);
  EXPECT_THROW(geometry::advance_bound(Limits::infinity(), 1), std::domain_error);
  EXPECT_THROW(geometry::advance_bound(Limits::max(), 1), std::overflow_error);
  CGAL::Bbox_3 box(1, 1, 1, 1, 1, 1);
  const auto before = box;
  box.dilate(1);
  EXPECT_EQ(box.xmin(), 1 - Limits::epsilon() / 2);
  EXPECT_EQ(box.zmax(), 1 + Limits::epsilon());
  box.dilate(-1);
  EXPECT_EQ(CGAL::hash_value(box), CGAL::hash_value(before));
  EXPECT_EQ(box, before);
}

TEST(StandardLibrary, NamedRepresentations) {
  using K = CGAL::Simple_cartesian<double>;
  const K::Point_2 p(1, 2);
  const K::Point_3 q(1, 2, 3);
  const K::Weighted_point_2 a(p, 4);
  const K::Weighted_point_3 b(q, 5);
  EXPECT_EQ(a.point(), p);
  EXPECT_EQ(a.weight(), 4);
  EXPECT_EQ(b.point(), q);
  EXPECT_EQ(b.weight(), 5);
  EXPECT_EQ(K::Circle_2(p, 4).center(), p);
  EXPECT_EQ(K::Sphere_3(q, 5).squared_radius(), 5);
}

struct Accumulator {
  int value{};
  Accumulator& operator+=(int n) {
    value += n;
    return *this;
  }
};

static_assert(!std::is_invocable_v<std::plus<>, Accumulator, int>);
static_assert(!std::is_invocable_v<std::plus<>, int, Accumulator>);

struct Number : Accumulator, boost::addable2<Number, int> {};

TEST(Arithmetic, MixedAdditionFromCompoundAssignment) {
  Number n;
  n += 3;
  EXPECT_EQ((n + 2).value, 5);
  EXPECT_EQ((2 + n).value, 5);
  EXPECT_EQ(n.value, 3);
}

TEST(Arithmetic, SmallExactDisplacement) {
  constexpr int bits = 200;
  if constexpr (std::numeric_limits<long double>::digits < bits) {
    const long double delta = std::ldexp(1.0L, -bits);
    EXPECT_EQ((1.0L + delta) - 1.0L, 0.0L);
  }
  using FT = Kernel::FT;
  const FT delta(std::ldexp(1.0, -bits));
  EXPECT_EQ((1 + delta) - 1, delta);
  EXPECT_GT(delta, 0);
}
}  // namespace
