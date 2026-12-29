#include <tuple>
#include <type_traits>

template<class T> struct Weighted;

template<class T> struct Point {
  Point() = default;
  explicit Point(const Weighted<T>&);
  T coordinate;
};

template<class T> struct Weighted {
#ifdef USE_TUPLE
  std::tuple<Point<T>, T> data;
#else
  struct { Point<T> point; T weight; } data;
#endif
};

static_assert(std::is_move_constructible_v<Point<double>>);
int main() { Weighted<double> w{}; (void)w; }
