#pragma once

#include <kigumi/Face_face_intersection.h>
#include <kigumi/Face_tag.h>
#include <kigumi/Find_coplanar_faces.h>
#include <kigumi/Find_possibly_intersecting_faces.h>
#include <kigumi/Intersection_point_inserter.h>
#include <kigumi/Mesh_entities.h>
#include <kigumi/Mesh_indices.h>
#include <kigumi/Point_list.h>
#include <kigumi/Triangle_region.h>
#include <kigumi/Triangle_soup.h>
#include <kigumi/Triangulation.h>
#include <kigumi/parallel_do.h>

#include <algorithm>
#include <functional>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace kigumi {

// Trimming an open sheet needs no triangulation of the cutter. In particular,
// intersections between sheet faces may cross on the cutter and are harmless here.
enum class Corefine_mode { BOTH, LEFT_ONLY };

template <class K, class FaceData>
class Corefine {
  using Face_face_intersection = Face_face_intersection<K>;
  using Find_coplanar_faces = Find_coplanar_faces<K, FaceData>;
  using Find_possibly_intersecting_faces = Find_possibly_intersecting_faces<K, FaceData>;
  using Intersection_point_inserter = Intersection_point_inserter<K>;
  using Point = typename K::Point_3;
  using Point_list = Point_list<K>;
  using Triangle_soup = Triangle_soup<K, FaceData>;
  using Triangulation = Triangulation<K>;
  using Triangulations =
      std::unordered_map<Face_index, typename Triangulation::Result, std::hash<Face_index>>;

 public:
  Corefine(const Triangle_soup& left, const Triangle_soup& right,
           Corefine_mode mode = Corefine_mode::BOTH)
      : left_{left}, right_{right}, mode_{mode} {
    points_.start_uniqueness_check();
    points_.reserve(left_.num_vertices() + right_.num_vertices());
    for (auto vi : left_.vertices()) {
      left_point_ids_.push_back(points_.insert(left_.point(vi)));
    }
    for (auto vi : right_.vertices()) {
      right_point_ids_.push_back(points_.insert(right_.point(vi)));
    }

    std::tie(left_face_tags_, right_face_tags_) =
        Find_coplanar_faces{}(left_, right_, left_point_ids_, right_point_ids_);

    auto pairs =
        Find_possibly_intersecting_faces{}(left_, right_, left_face_tags_, right_face_tags_);

    std::vector<Intersection_info> infos;
    std::size_t num_intersections{};
    parallel_do(
        pairs.begin(), pairs.end(),
        [&] {
          return std::make_tuple(std::vector<Intersection_info>{}, std::size_t{},
                                 Face_face_intersection{points_});
        },
        [&](const auto& pair, auto& local_state) {
          auto& [local_infos, local_num_intersections, face_face_intersection] = local_state;
          auto [left_fi, right_fi] = pair;
          const auto& left_face = left_.face(left_fi);
          const auto& right_face = right_.face(right_fi);
          auto a = left_point_ids_.at(left_face[0].idx());
          auto b = left_point_ids_.at(left_face[1].idx());
          auto c = left_point_ids_.at(left_face[2].idx());
          auto p = right_point_ids_.at(right_face[0].idx());
          auto q = right_point_ids_.at(right_face[1].idx());
          auto r = right_point_ids_.at(right_face[2].idx());
          auto sym_inters = face_face_intersection(a, b, c, p, q, r);
          if (sym_inters.empty()) {
            return;
          }
          local_num_intersections += sym_inters.size();
          local_infos.push_back({left_fi, right_fi, std::move(sym_inters), {}});
        },
        [&](auto& local_state) {
          auto& [local_infos, local_num_intersections, face_face_intersection] = local_state;
          if (infos.empty()) {
            infos = std::move(local_infos);
          } else {
            infos.insert(infos.end(), local_infos.begin(), local_infos.end());
          }
          num_intersections += local_num_intersections;
        });

    auto num_points_before_insertion = points_.size();

    points_.reserve(num_points_before_insertion + num_intersections / 2);
    Intersection_point_inserter inserter(points_);
    for (auto& info : infos) {
      const auto& left_face = left_.face(info.left_fi);
      const auto& right_face = right_.face(info.right_fi);
      auto a = left_point_ids_.at(left_face[0].idx());
      auto b = left_point_ids_.at(left_face[1].idx());
      auto c = left_point_ids_.at(left_face[2].idx());
      auto p = right_point_ids_.at(right_face[0].idx());
      auto q = right_point_ids_.at(right_face[1].idx());
      auto r = right_point_ids_.at(right_face[2].idx());
      info.intersections.reserve(info.symbolic_intersections.size());
      for (auto sym_inter : info.symbolic_intersections) {
        auto left_region = intersection(sym_inter, Triangle_region::LEFT_FACE);
        auto right_region = intersection(sym_inter, Triangle_region::RIGHT_FACE);
        auto id = inserter.insert(left_region, a, b, c, right_region, p, q, r);
        info.intersections.push_back(id);
      }
    }

    points_.stop_uniqueness_check();
    parallel_do(points_.begin() + num_points_before_insertion, points_.end(),
                [](const auto& p) { p.exact(); });

    // A contact reported by one face pair can lie inside another pair's constraint.
    // Both operands must split that segment at exactly the same point IDs.
    std::vector<typename Triangulation::Contact> contacts;
    std::vector<bool> seen(points_.size());
    for (const auto& info : infos) {
      for (auto id : info.intersections) {
        if (!seen.at(id)) {
          contacts.emplace_back(points_, id);
          seen.at(id) = true;
        }
      }
    }
    const typename Triangulation::Contacts contact_tree{std::move(contacts)};

    triangulate(left_, left_point_ids_, Triangle_region::LEFT_FACE, infos, contact_tree,
                left_triangulations_);
    if (mode_ == Corefine_mode::BOTH) {
      triangulate(right_, right_point_ids_, Triangle_region::RIGHT_FACE, infos, contact_tree,
                  right_triangulations_);
    }
  }

  Edge_set get_intersecting_edges() const {
    Edge_set edges;

    for (const auto& entry : left_triangulations_) {
      const auto& constraints = entry.second.constraints;
      edges.insert(constraints.begin(), constraints.end());
    }
    return edges;
  }

  template <class OutputIterator>
  std::pair<Face_tag, std::size_t> get_left_faces(Face_index fi, OutputIterator faces) const {
    auto tag = left_face_tags_.at(fi.idx());
    auto count = get_faces(left_, fi, left_triangulations_, left_point_ids_, faces);
    return {tag, count};
  }

  template <class OutputIterator>
  std::pair<Face_tag, std::size_t> get_right_faces(Face_index fi, OutputIterator faces) const {
    if (mode_ == Corefine_mode::LEFT_ONLY) {
      throw std::logic_error("right faces unavailable after left-only corefinement");
    }
    auto tag = right_face_tags_.at(fi.idx());
    auto count = get_faces(right_, fi, right_triangulations_, right_point_ids_, faces);
    return {tag, count};
  }

  std::vector<Point> take_points() { return points_.take_points(); }

 private:
  struct Intersection_info {
    Face_index left_fi;
    Face_index right_fi;
    std::vector<Triangle_region> symbolic_intersections;
    std::vector<std::size_t> intersections;
  };

  void triangulate(const Triangle_soup& soup, const std::vector<std::size_t>& point_ids,
                   Triangle_region side, std::vector<Intersection_info>& infos,
                   const typename Triangulation::Contacts& contacts, Triangulations& results) {
    auto face_index = side == Triangle_region::LEFT_FACE ? &Intersection_info::left_fi
                                                         : &Intersection_info::right_fi;
    auto less = [face_index](const auto& a, const auto& b) {
      return a.*face_index < b.*face_index;
    };
    std::sort(infos.begin(), infos.end(), less);
    std::vector<Iterator_range<decltype(infos.cbegin())>> ranges;
    for (auto first = infos.begin(); first != infos.end();) {
      auto last = std::upper_bound(first + 1, infos.end(), *first, less);
      ranges.emplace_back(first, last);
      results.try_emplace((*first).*face_index);
      first = last;
    }

    try {
      parallel_do(ranges.begin(), ranges.end(), [&](const auto& range) {
        auto fi = range.front().*face_index;
        const auto& f = soup.face(fi);
        Triangulation triangulation{points_, side, point_ids.at(f[0].idx()),
                                    point_ids.at(f[1].idx()), point_ids.at(f[2].idx())};
        for (const auto& info : range) insert_intersection(triangulation, info);
        results.at(fi) = triangulation.triangulate(contacts);
      });
    } catch (const typename Triangulation::Intersection_of_constraints_exception&) {
      throw std::runtime_error(side == Triangle_region::LEFT_FACE
                                   ? "the second mesh has self-intersections"
                                   : "the first mesh has self-intersections");
    }
  }

  template <class OutputIterator>
  std::size_t get_faces(const Triangle_soup& soup, Face_index fi,
                        const Triangulations& triangulations,
                        const std::vector<std::size_t>& point_ids, OutputIterator faces) const {
    auto it = triangulations.find(fi);
    if (it != triangulations.end()) {
      for (auto [a, b, c] : it->second.faces)
        *faces++ = Face{Vertex_index{a}, Vertex_index{b}, Vertex_index{c}};
      return it->second.faces.size();
    }

    const auto& f = soup.face(fi);
    auto a = Vertex_index{point_ids.at(f[0].idx())};
    auto b = Vertex_index{point_ids.at(f[1].idx())};
    auto c = Vertex_index{point_ids.at(f[2].idx())};
    *faces++ = {a, b, c};
    return 1;
  }

  void insert_intersection(Triangulation& triangulation, const Intersection_info& info) {
    const auto& ids = info.intersections;
    auto first = triangulation.insert(ids.front(), info.symbolic_intersections.front());
    auto last = first;
    for (std::size_t i = 1; i < ids.size(); ++i) {
      auto next = triangulation.insert(ids.at(i), info.symbolic_intersections.at(i));
      triangulation.insert_constraint(last, next);
      last = next;
    }
    if (ids.size() > 2) triangulation.insert_constraint(last, first);
  }

  const Triangle_soup& left_;
  Triangulations left_triangulations_;
  const Triangle_soup& right_;
  Corefine_mode mode_;
  Triangulations right_triangulations_;
  Point_list points_;
  std::vector<std::size_t> left_point_ids_;
  std::vector<std::size_t> right_point_ids_;
  std::vector<Face_tag> left_face_tags_;
  std::vector<Face_tag> right_face_tags_;
};

}  // namespace kigumi
