#pragma once
#include "sdpb/sdpb_util/assert.hxx"

#include <gmpxx.h>

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace Sdpb
{
using byte = unsigned char;
namespace gmp
{
inline mp_bitcnt_t Precision()
{
  return mpf_get_default_prec();
}
// Change only between solves. Existing numbers retain their precision.
inline void SetPrecision(mp_bitcnt_t bits)
{
  SDPB_ASSERT(bits != 0, "Precision must be positive");
  mpf_set_default_prec(bits);
}
}

// A scalar with eager arithmetic. In particular, auto x = a*b owns
// the product even when one of the operands is a temporary.
class BigFloat
{
public:
  mpf_class gmp_float;

  BigFloat() = default;
  template <class T, std::enable_if_t<std::is_arithmetic_v<T>, int> = 0>
  BigFloat(T x, mp_bitcnt_t bits = gmp::Precision()) : gmp_float(0, bits)
  {
    if constexpr(std::is_floating_point_v<T>)
      gmp_float = static_cast<double>(x);
    else if constexpr(std::is_signed_v<T>)
      {
        static_assert(sizeof(T) <= sizeof(long));
        gmp_float = static_cast<long>(x);
      }
    else
      {
        static_assert(sizeof(T) <= sizeof(unsigned long));
        gmp_float = static_cast<unsigned long>(x);
      }
  }
  explicit BigFloat(const std::string &text, int base = 10,
                    mp_bitcnt_t bits = gmp::Precision())
      : gmp_float(text, bits, base)
  {}
  explicit BigFloat(const mpf_class &x) : gmp_float(x) {}
  BigFloat(const BigFloat &) = default;
  BigFloat(const BigFloat &x, mp_bitcnt_t bits) : gmp_float(x.gmp_float, bits)
  {}
  BigFloat &operator=(const BigFloat &) = default;
  [[nodiscard]] mp_bitcnt_t Precision() const { return gmp_float.get_prec(); }
  [[nodiscard]] int Sign() const { return sgn(gmp_float); }
  void Zero() { gmp_float = 0; }
  explicit operator double() const { return gmp_float.get_d(); }
  explicit operator bool() const { return Sign() != 0; }
  BigFloat operator-() const
  {
    BigFloat x(*this);
    mpf_neg(x.gmp_float.get_mpf_t(), gmp_float.get_mpf_t());
    return x;
  }
  BigFloat &operator+=(const BigFloat &b)
  {
    gmp_float += b.gmp_float;
    return *this;
  }
  BigFloat &operator-=(const BigFloat &b)
  {
    gmp_float -= b.gmp_float;
    return *this;
  }
  BigFloat &operator*=(const BigFloat &b)
  {
    gmp_float *= b.gmp_float;
    return *this;
  }
  BigFloat &operator/=(const BigFloat &b)
  {
    // Without SDPB_ASSERT, whose code is long: this function is inlined
    if(!b.Sign())
      throw std::domain_error("Division by zero");
    gmp_float /= b.gmp_float;
    return *this;
  }
  friend BigFloat operator+(BigFloat a, const BigFloat &b) { return a += b; }
  friend BigFloat operator-(BigFloat a, const BigFloat &b) { return a -= b; }
  friend BigFloat operator*(BigFloat a, const BigFloat &b) { return a *= b; }
  friend BigFloat operator/(BigFloat a, const BigFloat &b) { return a /= b; }
  friend bool operator==(const BigFloat &a, const BigFloat &b)
  {
    return a.gmp_float == b.gmp_float;
  }
  friend bool operator!=(const BigFloat &a, const BigFloat &b)
  {
    return !(a == b);
  }
  friend bool operator<(const BigFloat &a, const BigFloat &b)
  {
    return a.gmp_float < b.gmp_float;
  }
  friend bool operator>(const BigFloat &a, const BigFloat &b) { return b < a; }
  friend bool operator<=(const BigFloat &a, const BigFloat &b)
  {
    return !(b < a);
  }
  friend bool operator>=(const BigFloat &a, const BigFloat &b)
  {
    return !(a < b);
  }
  friend std::ostream &operator<<(std::ostream &os, const BigFloat &a)
  {
    return os << a.gmp_float;
  }
  friend std::istream &operator>>(std::istream &is, BigFloat &a)
  {
    return is >> a.gmp_float;
  }

  // The format of El::BigFloat::Serialize(), in which checkpoints are written.
  // A signed limb count, an exponent, and space for two extra limbs.
  [[nodiscard]] size_t NumLimbs() const
  {
    return Precision() / GMP_NUMB_BITS + 2;
  }
  [[nodiscard]] size_t SerializedSize() const
  {
    return sizeof(int) + sizeof(mp_exp_t) + NumLimbs() * sizeof(mp_limb_t);
  }
  byte *Serialize(byte *buffer) const
  {
    const auto f = gmp_float.get_mpf_t();
    std::memcpy(buffer, &f->_mp_size, sizeof(int));
    std::memcpy(buffer + sizeof(int), &f->_mp_exp, sizeof(mp_exp_t));
    auto *digits = buffer + sizeof(int) + sizeof(mp_exp_t);
    const size_t used = std::abs(f->_mp_size) * sizeof(mp_limb_t);
    std::memcpy(digits, f->_mp_d, used);
    std::fill(digits + used, buffer + SerializedSize(), byte(0));
    return buffer + SerializedSize();
  }
  template <class T> T *Deserialize(T *buffer)
  {
    static_assert(sizeof(T) == 1);
    int size;
    std::memcpy(&size, buffer, sizeof(size));
    SDPB_ASSERT(size <= int(NumLimbs()) && size >= -int(NumLimbs()),
                "Invalid GMP limb count in saved number: ", size);
    if(size != 0)
      {
        mp_limb_t top;
        std::memcpy(&top,
                    buffer + sizeof(int) + sizeof(mp_exp_t)
                      + (std::abs(size) - 1) * sizeof(mp_limb_t),
                    sizeof(top));
        SDPB_ASSERT(top != 0, "Invalid leading GMP limb in saved number");
      }
    auto f = gmp_float.get_mpf_t();
    f->_mp_size = size;
    std::memcpy(&f->_mp_exp, buffer + sizeof(int), sizeof(mp_exp_t));
    std::memcpy(f->_mp_d, buffer + sizeof(int) + sizeof(mp_exp_t),
                std::abs(size) * sizeof(mp_limb_t));
    return buffer + SerializedSize();
  }
};

inline BigFloat Abs(const BigFloat &a)
{
  return a.Sign() < 0 ? -a : a;
}
inline BigFloat Sqrt(const BigFloat &a)
{
  if(a.Sign() < 0)
    throw std::domain_error("Square root of a negative number");
  BigFloat result(0, a.Precision());
  mpf_sqrt(result.gmp_float.get_mpf_t(), a.gmp_float.get_mpf_t());
  return result;
}
inline BigFloat Min(const BigFloat &a, const BigFloat &b)
{
  return std::min(a, b);
}
inline BigFloat Max(const BigFloat &a, const BigFloat &b)
{
  return std::max(a, b);
}
namespace limits
{
template <class T> T Epsilon();
template <> inline BigFloat Epsilon<BigFloat>()
{
  BigFloat x(1);
  x.gmp_float >>= gmp::Precision();
  return x;
}
}
}
