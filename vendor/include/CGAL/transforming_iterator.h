// Modified for the standalone C++17 geometry subset.
// Copyright (c) 2014
// INRIA Saclay-Ile de France (France)
//
// This file is part of CGAL (www.cgal.org)
//
// $URL: https://github.com/CGAL/cgal/blob/v6.1.1/STL_Extension/include/CGAL/transforming_iterator.h $
// $Id: include/CGAL/transforming_iterator.h 08b27d3db14 $
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
// Author(s)     : Marc Glisse

#ifndef CGAL_TRANSFORMING_ITERATOR_H
#define CGAL_TRANSFORMING_ITERATOR_H
#include <functional>
#include <iterator>
#include <type_traits>
#include <utility>

namespace CGAL {

// Lazy kernel overloads transform begin and end independently. A transform_view
// iterator would keep a pointer to a view that has already gone out of scope.
template<class F, class Iter>
class transforming_iterator {
  using Source = decltype(*std::declval<Iter&>());
  using Result = std::invoke_result_t<const F&, Source>;

public:
  using iterator_category = typename std::iterator_traits<Iter>::iterator_category;
  using difference_type = typename std::iterator_traits<Iter>::difference_type;
  using value_type = std::remove_cv_t<std::remove_reference_t<Result>>;
  // A projected subobject of a temporary point must be returned by value.
  using reference = std::conditional_t<std::is_reference_v<Source> || std::is_integral_v<Source>,
                                       Result, value_type>;
  using pointer = void;

  transforming_iterator() = default;
  transforming_iterator(Iter base, F projection)
      : base_(std::move(base)), projection_(std::move(projection)) {}

  reference operator*() const { return std::invoke(projection_, *base_); }
  bool operator==(const transforming_iterator& other) const { return base_ == other.base_; }
  transforming_iterator& operator++() { ++base_; return *this; }
  transforming_iterator operator++(int) { auto copy = *this; ++*this; return copy; }
  transforming_iterator& operator--() { --base_; return *this; }
  transforming_iterator operator--(int) { auto copy = *this; --*this; return copy; }
  transforming_iterator& operator+=(difference_type n) { base_ += n; return *this; }
  transforming_iterator& operator-=(difference_type n) { base_ -= n; return *this; }
  friend transforming_iterator operator+(transforming_iterator it, difference_type n) {
    return it += n;
  }
  friend transforming_iterator operator+(difference_type n, transforming_iterator it) {
    return it += n;
  }
  friend transforming_iterator operator-(transforming_iterator it, difference_type n) {
    return it -= n;
  }
  difference_type operator-(const transforming_iterator& other) const { return base_ - other.base_; }
  reference operator[](difference_type n) const { return *(*this + n); }
  bool operator!=(const transforming_iterator& other) const { return base_ != other.base_; }
  bool operator<(const transforming_iterator& other) const { return base_ < other.base_; }
  bool operator>(const transforming_iterator& other) const { return base_ > other.base_; }
  bool operator<=(const transforming_iterator& other) const { return base_ <= other.base_; }
  bool operator>=(const transforming_iterator& other) const { return base_ >= other.base_; }

private:
  Iter base_{};
  F projection_;
};

template<class Iter, class F>
auto make_transforming_iterator(Iter it, F projection) {
  return transforming_iterator<F, Iter>{std::move(it), std::move(projection)};
}

}  // namespace CGAL
#endif
