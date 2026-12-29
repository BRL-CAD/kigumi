// Modified for the standalone C++17 geometry subset.
// Copyright (c) 2016  GeometryFactory (France). All rights reserved.
//
// This file is part of CGAL (www.cgal.org)
//
// $URL: https://github.com/CGAL/cgal/blob/v6.1.1/Installation/include/CGAL/Installation/internal/enable_third_party_libraries.h $
// $Id: include/CGAL/Installation/internal/enable_third_party_libraries.h 08b27d3db14 $
// SPDX-License-Identifier: LGPL-3.0-or-later OR LicenseRef-Commercial
//
//
// Author(s)     : Laurent Rineau

#ifndef CGAL_INTERNAL_ENABLE_THIRD_PARTY_LIBRARIES_H
#define CGAL_INTERNAL_ENABLE_THIRD_PARTY_LIBRARIES_H

// cpp_float uses _BitScanForward64 on Windows. Fail here instead of silently
// changing arithmetic backends on platforms without that implementation.
#if defined(_WIN32) && !defined(_WIN64)
#  error "The bundled CGAL cpp_float implementation requires 64-bit Windows."
#endif

#define CGAL_NO_GMP 1
#define CGAL_USE_BOOST_MP 1

#endif // CGAL_INTERNAL_ENABLE_THIRD_PARTY_LIBRARIES_H
