#include "memory_estimates.hxx"

#include "Memory_Tracker.hxx"
#include "Proc_Meminfo.hxx"
#include "assert.hxx"
#include "ostream/pretty_print_bytes.hxx"

#include <iomanip>
#include <unistd.h>

namespace Sdpb
{
size_t bigfloat_bytes()
{
  return bigfloat_bytes(gmp::Precision());
}
size_t bigfloat_bytes(const mp_bitcnt_t precision)
{
  // The number of limbs that GMP allocates for this precision
  const auto num_limbs = (std::max(precision, static_cast<mp_bitcnt_t>(53))
                          + 2 * GMP_NUMB_BITS - 1)
                           / GMP_NUMB_BITS
                         + 1;
  return sizeof(BigFloat) + num_limbs * sizeof(mp_limb_t);
}

size_t get_heap_allocated_bytes(const BigFloat &value)
{
  return value.NumLimbs() * sizeof(mp_limb_t);
}
size_t get_heap_allocated_bytes(const Boost_Float &f)
{
  // MPFR's limbs
  const auto bits = mpfr_get_prec(f.backend().data());
  return (bits + GMP_NUMB_BITS - 1) / GMP_NUMB_BITS * sizeof(mp_limb_t);
}
void print_allocation_message_per_node(const Environment &env,
                                       const std::string &name, size_t bytes)
{
  bytes = mpi::AllReduce(bytes, env.comm_shared_mem);
  if(env.comm_shared_mem.Rank() == 0)
    {
      Output("node=", env.node_index(), ": allocate ", name, ": ",
             pretty_print_bytes(bytes));
    }
}
}
