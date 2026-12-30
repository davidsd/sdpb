// Dense matrices in one contiguous, aligned array, column-major.
#pragma once

#include "sdpb/matrix/kernels/Memory_Pool.hxx"

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <memory>
#include <limits>
#include <new>
#include <type_traits>
#include <utility>

namespace Sdpb::kernels
{
// A matrix someone else owns: pointer, height, width and leading dimension
template <class T> struct Array_View
{
  T *data = nullptr;
  size_t height = 0, width = 0, ld = 0;

  Array_View() = default;
  Array_View(T *data, size_t height, size_t width, size_t ld)
      : data(data), height(height), width(width), ld(ld)
  {}
  // Array_View<T> -> Array_View<const T>
  template <class U, class = std::enable_if_t<std::is_same_v<const U, T>
                                              && !std::is_same_v<U, T>>>
  Array_View(const Array_View<U> &other)
      : data(other.data),
        height(other.height),
        width(other.width),
        ld(other.ld)
  {}

  [[nodiscard]] T &operator()(const size_t i, const size_t j) const
  {
    return data[i + j * ld];
  }
  [[nodiscard]] T *column(const size_t j) const
  {
    return height ? data + j * ld : data;
  }
  Array_View
  block(const size_t i, const size_t j, const size_t h, const size_t w) const
  {
    return Array_View(h && w ? data + i + j * ld : data, h, w, ld);
  }
};

// Owns its entries, in memory of the pool. Entries must be assigned before
// they are read. On which socket a page lies is numa.hxx's matter, whoever
// writes it first.
template <class T> class Array
{
  static_assert(std::is_trivially_destructible_v<T>);
  struct Free
  {
    int size_class = Memory_Pool::no_class;
    void operator()(T *p) const
    {
      Memory_Pool::instance().give_back(p, size_class);
    }
  };
  std::unique_ptr<T[], Free> memory;
  size_t rows = 0, columns = 0;

public:
  Array() = default;
  Array(const size_t height, const size_t width) : rows(height), columns(width)
  {
    if(width
       && height > std::numeric_limits<size_t>::max() / sizeof(T) / width)
      throw std::bad_array_new_length();
    const size_t bytes = height * width * sizeof(T);
    if(bytes == 0)
      return;
    const int size_class = Memory_Pool::class_of(bytes);
    memory = std::unique_ptr<T[], Free>(
      static_cast<T *>(Memory_Pool::instance().get(bytes, size_class)),
      Free{size_class});
  }

  [[nodiscard]] size_t height() const { return rows; }
  [[nodiscard]] size_t width() const { return columns; }
  [[nodiscard]] size_t size() const { return rows * columns; }
  T *data() { return memory.get(); }
  [[nodiscard]] const T *data() const { return memory.get(); }
  T &operator()(const size_t i, const size_t j)
  {
    return memory[i + j * rows];
  }
  [[nodiscard]] const T &operator()(const size_t i, const size_t j) const
  {
    return memory[i + j * rows];
  }
  T *column(const size_t j) { return rows ? data() + j * rows : data(); }
  [[nodiscard]] const T *column(const size_t j) const
  {
    return rows ? data() + j * rows : data();
  }
  Array_View<T> view() { return {data(), rows, columns, rows}; }
  [[nodiscard]] Array_View<const T> view() const
  {
    return {data(), rows, columns, rows};
  }
};
}
