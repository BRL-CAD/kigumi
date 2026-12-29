// Modified for the standalone C++17 geometry subset.
// Copyright (c) 2004
// Utrecht University (The Netherlands),
// ETH Zurich (Switzerland),
// INRIA Sophia-Antipolis (France),
// Max-Planck-Institute Saarbruecken (Germany),
// and Tel-Aviv University (Israel).  All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL: https://github.com/CGAL/cgal/blob/v6.1.1/Number_types/include/CGAL/Number_types/internal/Exact_type_selector.h $
// $Id: include/CGAL/Number_types/internal/Exact_type_selector.h 08b27d3db14 $
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Sylvain Pion

#ifndef CGAL_INTERNAL_EXACT_TYPE_SELECTOR_H
#define CGAL_INTERNAL_EXACT_TYPE_SELECTOR_H

#include <CGAL/cpp_float.h>

namespace CGAL { namespace internal {

// The filtered Cartesian kernel uses a dyadic ring for predicates and
// unbounded rational arithmetic for exact constructions.
template<class T> struct Exact_field_selector;
template<class T> struct Exact_ring_selector;

template<> struct Exact_field_selector<double> { using Type = boost::multiprecision::cpp_rational; };
template<> struct Exact_field_selector<float> : Exact_field_selector<double> {};
template<> struct Exact_field_selector<int> : Exact_field_selector<double> {};
template<> struct Exact_field_selector<boost::multiprecision::cpp_int> : Exact_field_selector<double> {};
template<> struct Exact_field_selector<boost::multiprecision::cpp_rational> : Exact_field_selector<double> {};

template<> struct Exact_ring_selector<double> { using Type = cpp_float; };
template<> struct Exact_ring_selector<float> : Exact_ring_selector<double> {};
template<> struct Exact_ring_selector<int> : Exact_ring_selector<double> {};
template<> struct Exact_ring_selector<boost::multiprecision::cpp_int> { using Type = boost::multiprecision::cpp_int; };
template<> struct Exact_ring_selector<boost::multiprecision::cpp_rational> : Exact_field_selector<double> {};

} } // namespace CGAL::internal

#endif // CGAL_INTERNAL_EXACT_TYPE_SELECTOR_H
