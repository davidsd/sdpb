#pragma once

#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/Boost_Float.hxx"
#include "sdpb/sdpb_util/mpi_count.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cstring>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

// Values packed into a message between ranks of one MPI job. Numbers arrive
// exactly as they were sent. Read in the order of writing.

namespace Sdpb
{
class Byte_Writer
{
public:
  [[nodiscard]] const std::vector<char> &bytes() const { return buffer; }
  [[nodiscard]] int size() const { return mpi_count(buffer.size()); }

  template <class T> void put(const T &value)
  {
    static_assert(std::is_trivially_copyable_v<T>);
    const auto *bytes = reinterpret_cast<const char *>(&value);
    buffer.insert(buffer.end(), bytes, bytes + sizeof(T));
  }
  void put(const std::string &value)
  {
    put(value.size());
    buffer.insert(buffer.end(), value.begin(), value.end());
  }
  void put(const BigFloat &value)
  {
    // Sample points may already have been rounded to the output precision.
    // Their serialized size is not that of the current conversion precision.
    put(value.Precision());
    const size_t offset = buffer.size();
    buffer.resize(offset + value.SerializedSize());
    value.Serialize(reinterpret_cast<byte *>(buffer.data() + offset));
  }
  // By its precision and all its digits, in base 16
  void put(const Boost_Float &value)
  {
    const auto &x = value.backend().data();
    char *digits = nullptr;
    SDPB_ASSERT(mpfr_asprintf(&digits, "%Ra", x) >= 0);
    const std::string string(digits);
    mpfr_free_str(digits);
    put<mpfr_prec_t>(mpfr_get_prec(x));
    put(string);
  }
  template <class T> void put(const std::vector<T> &values)
  {
    put(values.size());
    for(const auto &value : values)
      put(value);
  }

private:
  std::vector<char> buffer;
};

class Byte_Reader
{
public:
  // Refers to bytes [begin, end)
  Byte_Reader(const char *begin, const char *end) : position(begin), end(end)
  {}
  explicit Byte_Reader(const std::vector<char> &bytes)
      : Byte_Reader(bytes.data(), bytes.data() + bytes.size())
  {}

  [[nodiscard]] bool at_end() const { return position == end; }

  template <class T> void get(T &value)
  {
    static_assert(std::is_trivially_copyable_v<T>);
    std::memcpy(&value, take(sizeof(T)), sizeof(T));
  }
  void get(std::string &value)
  {
    const auto size = get<size_t>();
    value.assign(take(size), size);
  }
  void get(BigFloat &value)
  {
    const auto precision = get<mp_bitcnt_t>();
    if(precision != value.Precision())
      value.gmp_float.set_prec(precision);
    value.Deserialize(
      reinterpret_cast<const byte *>(take(value.SerializedSize())));
  }
  void get(Boost_Float &value)
  {
    const auto precision = get<mpfr_prec_t>();
    const auto digits = get<std::string>();
    auto &x = value.backend().data();
    mpfr_set_prec(x, precision);
    SDPB_ASSERT(mpfr_set_str(x, digits.c_str(), 0, MPFR_RNDN) == 0,
                "Cannot parse ", digits);
  }
  template <class T> void get(std::vector<T> &values)
  {
    values.resize(get<size_t>());
    for(auto &value : values)
      get(value);
  }
  template <class T> T get()
  {
    T value;
    get(value);
    return value;
  }

private:
  const char *position;
  const char *end;

  const char *take(const size_t size)
  {
    SDPB_ASSERT(size <= static_cast<size_t>(end - position),
                "Message is too short");
    const char *result = position;
    position += size;
    return result;
  }
};
}
