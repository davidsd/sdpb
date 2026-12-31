#pragma once

#include "Pmp2sdp_Parameters.hxx"
#include "Reused_SDP.hxx"
#include "sdpb/pmp/Polynomial_Matrix_Program.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>

namespace Sdpb
{
// Sets the encoding points and scalings of this rank's blocks by the rule
// --encodingPoints, which must not be samplePoints. A block of degree 0
// stays at its one sample point, and a block on an interval at its sample
// points; --encodingPoints file refuses these.
class Encoding_Points_File;
class Block_Encoding
{
public:
  explicit Block_Encoding(const Pmp2sdp_Parameters &parameters);
  ~Block_Encoding();
  // Apply to the matrices beginning at local index first.
  void apply(Polynomial_Matrix_Program &pmp, size_t first, Timers &timers);
  // Collective. Report the largest encoding point over the largest sample point.
  void report() const;

private:
  const Pmp2sdp_Parameters &parameters;
  std::unique_ptr<Encoding_Points_File> file;
  double max_ratio = 0;
};

void check_encoding_digits_lost(double digits_lost,
                                const Pmp2sdp_Parameters &parameters);

// With --encodingPoints file: checks that the reused blocks were written at
// the points and scalings that the file gives for their new indices, up to
// rounding at the precision of the SDP. The file goes by the index of a block,
// so it may give another block's.
// Rank 0 reads the files.
void check_reused_encoding_points(
  const Reused_SDP &reuse, const std::filesystem::path &encoding_points_file,
  int64_t precision);

struct Encoding_Scalings_Report
{
  // Blocks of this rank
  size_t num_changed = 0;
  size_t num_other_points = 0;
};
// Takes the encoding scalings of each block from another SDP, if that has the
// block at the same encoding points. The numbers there are rounded to its
// precision: where they agree so far, nothing is changed.
Encoding_Scalings_Report
take_encoding_scalings(Polynomial_Matrix_Program &pmp,
                       const std::filesystem::path &sdp);
}
