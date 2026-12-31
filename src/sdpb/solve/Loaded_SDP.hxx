#pragma once

#include "SDPB_Parameters.hxx"
#include "Solution.hxx"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>

namespace Sdpb
{
// A distributed SDP read once, at the precision of the solves. The only rows
// that can change are those of its matrices of constants (combine_rows()).
// Construct and use it collectively with the same arguments on all ranks.
// Keep the input SDP in place and unchanged throughout its lifetime.
// constant_block() uses the cached label and reopens pmp_info.json for the sample weight.
class Loaded_SDP
{
public:
  Loaded_SDP(const Environment &env, const std::filesystem::path &path,
             const SDPB_Parameters &parameters);
  ~Loaded_SDP();
  Loaded_SDP(const Loaded_SDP &) = delete;
  Loaded_SDP &operator=(const Loaded_SDP &) = delete;

  // The constraint M >= 0 for a symmetric matrix M of constants, linear in the
  // functional. It has one row for each pair r <= s, in the order (0,0), (0,1),
  // (1,1), (0,2), ..., and an entry off the diagonal isn't doubled. Row (r,s)
  // of c - B y is sample_weight M_rs.
  struct Constant_Block
  {
    size_t index = 0, dim = 0;
    BigFloat sample_weight = 1;
  };
  // The block of the matrix that has this label in the input of pmp2sdp. Throws
  // if there isn't exactly one, or the block has more than one encoding point.
  // This tests the sampled degree, not the polynomial before sampling.
  [[nodiscard]] Constant_Block constant_block(const std::string &label) const;

  struct Row_Scale
  {
    int64_t exponent;
  };

  // Replaces the rows of a constant block. Row p becomes
  // 2^e sum_q coefficients(p, q) (row q as it was read), and e is returned: the
  // rows stay about as large as they were. The next call starts from the rows
  // that were read, too.
  [[nodiscard]] Row_Scale
  combine_rows(const Constant_Block &block, const Matrix &coefficients);

  struct Constant_Block_Values
  {
    // One number for each row that was read, before combine_rows()
    Matrix c_minus_By;
    // The primal matrix, in the order of the rows: at the solution x the
    // block's rows (c, B), those of the solve, come in as
    // c.x = sum_rs X_rs c_rs, and B^T x in the same way. X stores
    // only r <= s. Double off-diagonal terms when summing packed entries.
    Matrix X;
  };
  [[nodiscard]] Constant_Block_Values
  values(const Constant_Block &block, const Solution &solution) const;

private:
  struct Data;
  std::unique_ptr<Data> data;
  friend Solution solve(const Environment &, Loaded_SDP &,
                        const SDPB_Parameters &, std::optional<Solution>);
};
}
