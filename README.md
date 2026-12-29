# Kigumi for BRL-CAD

Kigumi is a header-only C++ library for Boolean operations on 3D regions
bounded wholly or partly by triangle meshes. It can compute unions,
intersections and differences, or split triangles along the curves where
two meshes meet. That splitting step is called **corefinement**.

This is BRL-CAD's C++17 fork of [unageek/kigumi](https://github.com/unageek/kigumi).
It packages the geometry code and the headers it needs for an offline build.
Applications supply the mesh data in memory and decide how to use the result.

## Why BRL-CAD uses it

Consider cutting an opening in a thin panel with a solid cylinder. A BRL-CAD
plate-mode bag of triangles (BoT) stores a reference surface, thickness and
placement information. The cylinder encloses a volume. The panel's reference
surface may be open, and adjoining panels may meet along a non-manifold edge.

The application can split the panel at the cylinder wall, discard the pieces
strictly inside the cylinder and keep the rest. Each piece can be traced back
to its source triangle so the application can carry over thickness and other
face attributes. This cuts the reference surface without extruding the plate
or generating a cap. The BoT conversion and trimming policy live in BRL-CAD.

## What differs from upstream

| Area | BRL-CAD fork |
| --- | --- |
| Language and build | C++17 in place of the upstream C++20 build. A CMake interface target supplies the include paths, compile definitions, thread dependency and floating-point options. |
| Exact geometry | A selected, adapted subset of CGAL's LGPL kernel headers uses Boost.Multiprecision `cpp_rational` for exact arithmetic. No GMP, MPFR or system installation of Boost or CGAL is required. |
| Triangulation | Bundled detria replaces CGAL's 2D Triangulations package. Exact orientation and in-circle tests handle projected triangles. A deterministic tie-break makes coincident faces agree on a diagonal. |
| One-sided cuts | `Corefine_mode::LEFT_ONLY` splits just the first mesh. The default `BOTH` still refines both operands. |
| Scope | This tree retains the in-memory geometry library and regression tests. The upstream CLI, mesh format importers, defect finder and benchmark programs are omitted. Upstream benchmark timings describe a different build. |

## Working with meshes

- [Triangle_soup](include/kigumi/Triangle_soup.h) stores vertices, indexed
  triangles and optional per-face data.
- [Region](include/kigumi/Region.h) represents a 3D region by its boundary,
  including the special cases of empty space and all space.
- [Boolean_region_builder](include/kigumi/Boolean_region_builder.h) lets a
  caller extract multiple [Boolean results](include/kigumi/Boolean_operator.h)
  from the same pair of regions. Check [warnings](include/kigumi/Warnings.h)
  when interpreting results.
- [Corefine](include/kigumi/Corefine.h) exposes the split triangles directly.
  [Side_of_triangle_soup](include/kigumi/Side_of_triangle_soup.h) provides
  point classification against an oriented boundary.

For a one-sided cut, construct `kigumi::Corefine` with the sheet, the cutter
and `kigumi::Corefine_mode::LEFT_ONLY`. Use `get_left_faces` for each original
sheet face and `take_points()` for the coordinates indexed by the resulting
triangles. The caller chooses which pieces to retain. Asking for right-hand
faces in this mode throws an exception.

### Input requirements

Kigumi supports open and closed boundaries, non-manifold edges, disconnected
components and nested shells. The boundary still needs to make sense for the
operation. A sheet alone does not define a volume to subtract. For region
Booleans involving open meshes, follow the upstream convention of clipping
them to a common convex region. One-sided corefinement can instead split a
sheet against a closed cutter without treating the sheet as a solid.

Supply nondegenerate triangles. Within each input, distinct triangles may
share a vertex or edge but must not intersect elsewhere. Intersections
*between* the two operands are expected. Use consistent face orientations
for side classification. Repair holes and self-intersections separately.

## Build and test offline

Use CMake 3.21 or newer, a C++17 compiler and Ninja. For MSVC, run these
commands from an x64 developer prompt. The bundled dependencies are already
patched. No download, submodule initialization or patch step is needed.

~~~sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure
cmake -DBUILD_DIR=build -P verify.cmake
~~~

The last command checks Ninja's dependency records and the file hashes in
[bundle.sha256](bundle.sha256). If you edit a listed file, update its digest
using the exact bytes in the working tree. Line endings affect the hashes.

For MinGW GCC, add `-DCMAKE_CXX_COMPILER=g++.exe` and
`"-DCMAKE_CXX_FLAGS=-Wa,-mbig-obj -pedantic-errors"`. Omit the Release build
type to keep assertions enabled. Initial validation targeted Windows x64.

The unit tests use seven additional CGAL reference headers. The stress test
uses only production headers. Its 2,066 cases cover 2,058 sheared-box results,
seven analytic checks and a chained non-manifold Boolean. The canonical plate
comparison allows different interior diagonals on the same oriented plane.
For the pinned sources, the expected SHA-256 of `tests/plate.surface` in the
build directory is `987596F1F73041093D87617728886FF01E6E4FFCBE1071632C39FB49C462E0EA`.

## Use from CMake

With this repository in a `kigumi` subdirectory and an existing target
called `mesh_tools`, add the following to the parent project.

~~~cmake
add_subdirectory(kigumi EXCLUDE_FROM_ALL)
target_link_libraries(mesh_tools PRIVATE kigumi::kigumi)
~~~

Tests default to off when embedded. Set `KIGUMI_BUILD_TESTS=OFF` for a
library-only top-level build. Keep the bundled CGAL and Boost headers
isolated from other versions in the same application. A private translation
unit or object library is a good place to convert native meshes to Kigumi
types. Preserve the target's strict floating-point settings because the
kernel's interval filters rely on rounding-mode changes.

## Origins and licenses

The fork starts from [upstream revision 7427a81](https://github.com/unageek/kigumi/tree/7427a81483ea0c759b5b190b4a35de15f883932d).
Kigumi builds on the algorithm of Barki, Guennebaud and Foufou,
[Exact, robust, and efficient regularized Booleans on general 3D meshes](https://doi.org/10.1016/j.camwa.2015.06.016).

[sources.lock](sources.lock) identifies the dependency archives and their
checksums. Keep the accompanying license notices when redistributing the code.

- Kigumi is [MIT licensed](LICENSE). The [detria header](include/kigumi/detail/detria.hpp)
  includes its MIT licensing option.
- The 264 production and seven reference CGAL 6.1.1 headers carry
  LGPL-3.0-or-later or commercial terms. See the [CGAL notices](vendor/licenses/CGAL).
- The [Boost 1.89.0 subset](vendor/licenses/Boost.txt) retains the unmodified
  Boost.Config tree. The build defines `BOOST_MP_STANDALONE` and patches one
  Multiprecision condition to avoid probing unrelated system Boost headers.
- [GoogleTest 1.17.0](vendor/googletest/LICENSE) is used only for testing.
