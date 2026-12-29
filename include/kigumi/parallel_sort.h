#pragma once

#include <kigumi/threading.h>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <future>
#include <iterator>

namespace kigumi {
namespace internal {

// Split the worker budget with the input. Each merge depends only on its two
// children, so unrelated partitions never need to wait at a global barrier.
template <class Iterator, class Compare>
void sort_partitions(Iterator first, Iterator last, Compare comp, std::size_t workers) {
  if (workers == 1) {
    std::sort(first, last, comp);
    return;
  }

  const auto left_workers = workers / 2;
  const auto middle = first + (last - first) / workers * left_workers;
  auto left = std::async(std::launch::async, [=] {
    sort_partitions(first, middle, comp, left_workers);
  });
  sort_partitions(middle, last, comp, workers - left_workers);
  left.get();
  std::inplace_merge(first, middle, last, comp);
}

}  // namespace internal

template <class RandomAccessIterator, class Compare = std::less<>>
void parallel_sort(RandomAccessIterator first, RandomAccessIterator last, Compare comp = {}) {
  if (first == last) return;
  constexpr std::size_t partition_size = 1024;
  const auto size = static_cast<std::size_t>(std::distance(first, last));
  const auto workers = std::min(Threading_context::current().num_threads(),
                                1 + (size - 1) / partition_size);
  internal::sort_partitions(first, last, comp, workers);
}

}  // namespace kigumi
