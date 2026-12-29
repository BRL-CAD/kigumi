#pragma once

#include <kigumi/Mesh_indices.h>

#include <array>
#include <cstddef>
#include <iterator>
#include <vector>

namespace kigumi {

template <class Iterator>
class Iterator_range {
 public:
  Iterator_range() = default;
  Iterator_range(Iterator first, Iterator last) : first_{first}, last_{last} {}
  Iterator begin() const { return first_; }
  Iterator end() const { return last_; }
  bool empty() const { return first_ == last_; }
  decltype(auto) front() const { return *first_; }
  void pop_front() { ++first_; }

 private:
  Iterator first_{}, last_{};
};

template <class Index>
class Index_iterator {
 public:
  using value_type = Index;
  using difference_type = std::ptrdiff_t;
  using iterator_category = std::random_access_iterator_tag;
  using reference = Index;
  using pointer = void;

  Index_iterator() = default;
  explicit Index_iterator(Index index) : position_{index.idx()} {}

  bool operator==(const Index_iterator& other) const { return position_ == other.position_; }
  bool operator!=(const Index_iterator& other) const { return position_ != other.position_; }
  bool operator<(const Index_iterator& other) const { return position_ < other.position_; }
  bool operator>(const Index_iterator& other) const { return position_ > other.position_; }
  bool operator<=(const Index_iterator& other) const { return position_ <= other.position_; }
  bool operator>=(const Index_iterator& other) const { return position_ >= other.position_; }
  Index operator*() const { return Index{position_}; }
  Index operator[](difference_type n) const { return *(*this + n); }
  Index_iterator& operator++() { return *this += 1; }
  Index_iterator& operator--() { return *this -= 1; }
  Index_iterator operator++(int) {
    auto old = *this;
    ++*this;
    return old;
  }
  Index_iterator operator--(int) {
    auto old = *this;
    --*this;
    return old;
  }
  Index_iterator& operator+=(difference_type n) {
    position_ += n;
    return *this;
  }
  Index_iterator& operator-=(difference_type n) {
    position_ -= n;
    return *this;
  }

  friend Index_iterator operator+(Index_iterator it, difference_type n) { return it += n; }
  friend Index_iterator operator+(difference_type n, Index_iterator it) { return it += n; }
  friend Index_iterator operator-(Index_iterator it, difference_type n) { return it -= n; }
  friend difference_type operator-(Index_iterator a, Index_iterator b) {
    return static_cast<difference_type>(a.position_) - static_cast<difference_type>(b.position_);
  }

 private:
  std::size_t position_{};
};

using Face_iterator = Index_iterator<Face_index>;
using Vertex_iterator = Index_iterator<Vertex_index>;

class Face_around_edge_iterator {
  using Iterator = std::vector<Face_index>::const_iterator;

 public:
  using value_type = Face_index;
  using difference_type = std::ptrdiff_t;
  using iterator_category = std::forward_iterator_tag;
  using reference = Face_index;
  using pointer = void;

  Face_around_edge_iterator() = default;
  Face_around_edge_iterator(Iterator a, Iterator a_end, Iterator b, Iterator b_end)
      : a_{a}, a_end_{a_end}, b_{b}, b_end_{b_end} {
    seek_common_face();
  }

  bool operator!=(const Face_around_edge_iterator& other) const { return !(*this == other); }
  bool operator==(const Face_around_edge_iterator& other) const { return a_ == other.a_; }
  Face_index operator*() const { return *a_; }

  Face_around_edge_iterator& operator++() {
    ++a_;
    ++b_;
    seek_common_face();
    return *this;
  }

  Face_around_edge_iterator operator++(int) {
    auto old = *this;
    ++*this;
    return old;
  }

 private:
  // Faces incident to an edge are the intersection of its sorted vertex adjacency lists.
  void seek_common_face() {
    while (a_ != a_end_ && b_ != b_end_) {
      if (*a_ == *b_) return;
      if (*a_ < *b_)
        ++a_;
      else
        ++b_;
    }
    a_ = a_end_;
    b_ = b_end_;
  }

  Iterator a_, a_end_, b_, b_end_;
};

class Face_around_face_iterator {
  using Range = Iterator_range<Face_around_edge_iterator>;

 public:
  using value_type = Face_index;
  using difference_type = std::ptrdiff_t;
  using iterator_category = std::forward_iterator_tag;
  using reference = Face_index;
  using pointer = void;

  Face_around_face_iterator() = default;
  Face_around_face_iterator(Face_index source, std::array<Range, 3> neighbors)
      : source_{source}, neighbors_{neighbors}, edge_{0} {
    seek_neighbor();
  }

  bool operator!=(const Face_around_face_iterator& other) const { return !(*this == other); }
  bool operator==(const Face_around_face_iterator& other) const {
    return edge_ == other.edge_ && (edge_ == neighbors_.size() ||
                                    neighbors_[edge_].begin() == other.neighbors_[edge_].begin());
  }

  Face_index operator*() const { return neighbors_[edge_].front(); }

  Face_around_face_iterator& operator++() {
    neighbors_[edge_].pop_front();
    seek_neighbor();
    return *this;
  }

  Face_around_face_iterator operator++(int) {
    auto old = *this;
    ++*this;
    return old;
  }

 private:
  void seek_neighbor() {
    while (edge_ < neighbors_.size()) {
      auto& range = neighbors_[edge_];
      if (!range.empty() && range.front() == source_) range.pop_front();
      if (!range.empty()) break;
      ++edge_;
    }
  }

  Face_index source_;
  std::array<Range, 3> neighbors_;
  std::size_t edge_{neighbors_.size()};
};

}  // namespace kigumi
