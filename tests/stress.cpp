#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <kigumi/Boolean_region_builder.h>

#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "make_cube.h"

using K = CGAL::Exact_predicates_exact_constructions_kernel;
using FT = K::FT;
static_assert(std::is_same_v<CGAL::Epeck_ft, boost::multiprecision::cpp_rational>);
#if defined(CGAL_USE_GMP) || defined(CGAL_USE_MPFR) || defined(CGAL_USE_CORE)
#error Unexpected external arithmetic backend
#endif
#if !defined(CGAL_HAS_THREADS)
#error Lazy exact constructions require thread-safe initialization
#endif
#if !defined(BOOST_MP_STANDALONE) || !defined(BOOST_CONFIG_HPP)
#error Expected standalone Multiprecision with Boost.Config
#endif
using Region = kigumi::Region<K>;
using Soup = kigumi::Triangle_soup<K>;
using Op = kigumi::Boolean_operator;

Region combine(const Region& a, const Region& b, Op op) {
  kigumi::Boolean_region_builder builder{a, b};
  if (builder.warnings() != kigumi::Warnings::NONE) throw std::runtime_error("Boolean warning");
  return builder(op);
}

Region box(K::Point_3 lo, K::Point_3 hi) { return make_cube<K>(lo, hi, {}); }

Region shear(const Region& input) {
  Soup out;
  const auto& s = input.boundary();
  for (auto vi : s.vertices()) {
    const auto& p = s.point(vi);
    out.add_vertex({p.x() + p.y(), p.y() + p.z(), p.z()});
  }
  for (auto fi : s.faces()) out.add_face(s.face(fi));
  return Region{std::move(out)};
}

void check(const std::string& name, const Region& result, FT expected, bool expect_branch = false) {
  const auto& s = result.boundary();
  std::map<kigumi::Edge, std::pair<int, int>> edges;
  FT total(0);
  for (auto fi : s.faces()) {
    const auto& f = s.face(fi);
    if (s.triangle(fi).is_degenerate()) throw std::runtime_error(name + " degenerate output");
    total += CGAL::volume(K::Point_3{0, 0, 0}, s.point(f[0]), s.point(f[1]), s.point(f[2]));
    for (std::size_t i = 0; i < f.size(); ++i) {
      auto a = f[i], b = f[(i + 1) % f.size()];
      auto& [degree, balance] = edges[kigumi::make_edge(a, b)];
      ++degree;
      balance += a < b ? 1 : -1;
    }
  }
  std::size_t branches = 0;
  for (const auto& [edge, counts] : edges) {
    if (counts.second) throw std::runtime_error(name + " unbalanced edge");
    if (counts.first > 2) ++branches;
  }
  std::cout << "CASE " << name << " faces " << s.num_faces() << " branch_edges " << branches
            << " volume " << CGAL::exact(total) << std::endl;
  if (result.is_full() || (result.is_empty() != CGAL::is_zero(expected)) || total != expected ||
      (expect_branch && !branches))
    throw std::runtime_error(name);
}

Region read_mesh(const std::string& name) {
  Soup s;
  // The fixtures contain only vertices and triangles with positive OBJ indices.
  std::ifstream in("meshes/" + name + ".obj");
  std::string kind;
  while (in >> kind) {
    if (kind == "v") {
      double x, y, z;
      if (!(in >> x >> y >> z)) throw std::runtime_error(name + " invalid vertex");
      s.add_vertex({x, y, z});
    } else if (kind == "f") {
      kigumi::Face face;
      for (auto& vi : face) {
        std::size_t index{};
        if (!(in >> index) || !index || index > s.num_vertices())
          throw std::runtime_error(name + " invalid index");
        vi = kigumi::Vertex_index{index - 1};
      }
      s.add_face(face);
    } else {
      throw std::runtime_error(name + " unexpected record");
    }
  }
  if (!in.eof() || !s.num_faces()) throw std::runtime_error(name);
  return Region{std::move(s)};
}

// Compare each planar patch by its oriented boundary, independent of interior diagonals.
void write_surface(const Soup& s, const std::string& prefix) {
  std::map<std::string, int> boundary;
  std::vector<std::string> vertices(s.num_vertices());
  for (auto vi : s.vertices()) {
    const auto& p = s.point(vi);
    std::ostringstream key;
    key << CGAL::exact(p.x()) << ' ' << CGAL::exact(p.y()) << ' ' << CGAL::exact(p.z());
    vertices.at(vi.idx()) = key.str();
  }
  for (auto fi : s.faces()) {
    auto tri = s.triangle(fi);
    if (tri.is_degenerate()) throw std::runtime_error("degenerate plate face");
    auto plane = tri.supporting_plane();
    auto scale = CGAL::abs(!CGAL::is_zero(plane.a())   ? plane.a()
                           : !CGAL::is_zero(plane.b()) ? plane.b()
                                                       : plane.c());
    std::ostringstream key;
    for (const auto& c : {plane.a(), plane.b(), plane.c(), plane.d()})
      key << CGAL::exact(c / scale) << ' ';
    const auto& f = s.face(fi);
    for (std::size_t i = 0; i < f.size(); ++i) {
      const auto& a = vertices.at(f[i].idx());
      const auto& b = vertices.at(f[(i + 1) % f.size()].idx());
      boundary[key.str() + std::min(a, b) + " " + std::max(a, b)] += a < b ? 1 : -1;
    }
  }
  std::ofstream out(prefix + ".surface");
  out.exceptions(std::ios::badbit | std::ios::failbit);
  std::sort(vertices.begin(), vertices.end());
  for (const auto& vertex : vertices) out << vertex << '\n';
  for (const auto& [edge, balance] : boundary)
    if (balance) out << edge << ' ' << balance << '\n';
  out.close();
}

void exercise_boxes() {
  // Integral shear with determinant one keeps analytic intersection volumes unchanged.
  const int side = 3;
  const int volume = side * side * side;
  const int offsets[] = {-side, -2, -1, 0, 1, 2, side};
  for (auto threads : {1, 4}) {
    kigumi::Threading_options options;
    options.set_num_threads(threads);
    kigumi::Threading_context ctx{options};
    auto a = shear(box({0, 0, 0}, {side, side, side}));
    for (auto x : offsets)
      for (auto y : offsets)
        for (auto z : offsets) {
          auto b = shear(box({x, y, z}, {x + side, y + side, z + side}));
          auto common = (side - std::abs(x)) * (side - std::abs(y)) * (side - std::abs(z));
          auto name = std::to_string(threads) + "_" + std::to_string(x) + "_" + std::to_string(y) +
                      "_" + std::to_string(z);
          kigumi::Boolean_region_builder build{a, b};
          if (build.warnings() != kigumi::Warnings::NONE)
            throw std::runtime_error(name + " warning");
          check(name + "_int", build(Op::INTERSECTION), common);
          check(name + "_union", build(Op::UNION), 2 * volume - common);
          check(name + "_diff", build(Op::DIFFERENCE), volume - common);
        }
  }
}
int main(int argc, char** argv) try {
  exercise_boxes();
  if (argc != 2) throw std::runtime_error("expected output prefix");
  kigumi::Threading_options options;
  options.set_num_threads(2);
  kigumi::Threading_context context{options};
  auto a = box({0, 0, 0}, {2, 2, 2});
  auto b = box({2, 2, 0}, {4, 4, 2});
  auto branched = combine(a, b, Op::UNION);
  check("edge_contact", branched, 16, true);
  auto cutter = box({1, 1, -1}, {3, 3, 3});
  check("intersection", combine(branched, cutter, Op::INTERSECTION), 4, true);
  check("difference", combine(branched, cutter, Op::DIFFERENCE), 12);
  check("union", combine(branched, cutter, Op::UNION), 28);
  auto shifted = box({1, 0, 0}, {3, 2, 2});
  check("coplanar", combine(shear(a), shear(shifted), Op::INTERSECTION), 4);
  FT thin(1);
  for (int bit = 0; bit < 70; ++bit) thin /= 2;
  auto sliver = box({2 - thin, 0, 0}, {3, 2, 2});
  check("thin", combine(a, sliver, Op::INTERSECTION), 4 * thin);
  Soup sheet;
  auto p = sheet.add_vertex({-1, -1, 1});
  auto q = sheet.add_vertex({3, -1, 1});
  auto r = sheet.add_vertex({3, 3, 1});
  auto t = sheet.add_vertex({-1, 3, 1});
  sheet.add_face({p, q, r});
  sheet.add_face({p, r, t});
  check("sheet_box", combine(Region{std::move(sheet)}, a, Op::INTERSECTION), 4);

  // Recreate the non-manifold benchmark without rounding intermediate vertices via OBJ.
  auto checker = combine(read_mesh("checker"), read_mesh("text"), Op::INTERSECTION);
  auto filtered = combine(read_mesh("plate"), checker, Op::DIFFERENCE);
  auto& s = filtered.boundary();
  std::cout << "CASE plate vertices " << s.num_vertices() << " faces " << s.num_faces()
            << std::endl;
  if (s.num_faces() != 45956 || s.num_vertices() != 22856)
    throw std::runtime_error("unexpected plate geometry");
  write_surface(s, argv[1]);
  return 0;
} catch (const std::exception& e) {
  std::cerr << "ERROR " << e.what() << std::endl;
  return 1;
}
