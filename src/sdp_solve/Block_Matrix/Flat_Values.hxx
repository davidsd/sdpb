#pragma once

#include "sdpb_util/assert.hxx"
#include <El.hpp>
#include <sys/mman.h>
#include <cstdint>
#include <cstring>
#include <memory>
#include <limits>
#include <unordered_map>
// The record arrays are mapped directly so releasing them returns their
// pages without changing glibc's thresholds for other solver allocations.
struct Flat_Values_Unmap
{
  size_t bytes = 0;
  void operator()(mp_limb_t *ptr) const { munmap(ptr, bytes); }
};


// One GMP header word and a fixed number of limbs per value. Ordinary
// exponents fit in the high 32 bits of the header. Keep GMP's full exponent
// range through a side table for the uncommon values outside that range.
class Flat_Values
{
  static constexpr int32_t wide = INT32_MIN;
  size_t stride_ = 0;
  size_t word_count = 0;
  std::unique_ptr<mp_limb_t[], Flat_Values_Unmap> words;
  std::unordered_map<size_t, mp_exp_t> wide_exponents;

public:
  static int value_limbs()
  {
    El::BigFloat x;
    return x.gmp_float.get_mpf_t()->_mp_prec + 1;
  }

  void resize(size_t count)
  {
    static_assert(sizeof(mp_limb_t) == 8);
    stride_ = 1 + value_limbs();
    ASSERT(count <= std::numeric_limits<size_t>::max() / sizeof(mp_limb_t)
                      / stride_);
    word_count = count * stride_;
    // Every record is written before its first read. Avoid touching the
    // entire allocation twice on the common path.
    words.reset();
    if(word_count != 0)
      {
        const size_t bytes = word_count * sizeof(mp_limb_t);
        void *ptr = mmap(nullptr, bytes, PROT_READ | PROT_WRITE,
                         MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if(ptr == MAP_FAILED)
          throw std::bad_alloc();
        words.get_deleter().bytes = bytes;
        words.reset(static_cast<mp_limb_t *>(ptr));
      }
    wide_exponents.clear();
  }

  size_t heap_bytes() const
  {
    return word_count * sizeof(mp_limb_t)
           + wide_exponents.size()
               * sizeof(decltype(wide_exponents)::value_type);
  }

  // Publish the header after GMP arithmetic in the record's own limb array.
  void set_header(size_t i, mpf_srcptr x)
  {
    auto *p = words.get() + i * stride_;
    const int n = std::abs(x->_mp_size);
    ASSERT(size_t(n) < stride_);
    const auto exp = x->_mp_exp;
    int32_t header_exp;
    if(exp > wide && exp <= INT32_MAX)
      {
        header_exp = int32_t(exp);
        if(!wide_exponents.empty())
          wide_exponents.erase(i);
      }
    else
      {
        header_exp = wide;
        wide_exponents[i] = exp;
      }
    p[0] = uint32_t(x->_mp_size) | (mp_limb_t(uint32_t(header_exp)) << 32);
  }

  void store(size_t i, mpf_srcptr x)
  {
    set_header(i, x);
    std::memcpy(words.get() + i * stride_ + 1, x->_mp_d,
                std::abs(x->_mp_size) * sizeof(mp_limb_t));
  }

  __mpf_struct view(size_t i) const
  {
    const auto *p = words.get() + i * stride_;
    const int32_t exp = int32_t(uint32_t(p[0] >> 32));
    __mpf_struct x;
    x._mp_prec = int(stride_ - 2);
    x._mp_size = int32_t(uint32_t(p[0]));
    x._mp_exp = exp == wide ? wide_exponents.at(i) : mp_exp_t(exp);
    x._mp_d = const_cast<mp_limb_t *>(p + 1);
    return x;
  }

  // Emulate an El::BigFloat assignment, including GMP's destination
  // precision and guard-limb behaviour.
  void set(size_t i, El::BigFloat &dst) const
  {
    const auto x = view(i);
    mpf_set(dst.gmp_float.get_mpf_t(), &x);
  }
};
