#include "write_sdp.hxx"

#include "SDP_Block_Writer.hxx"
#include "sdpb/pmp/PMP_Info.hxx"
#include "sdpb/sdpb_util/Timers/Timers.hxx"

#include <filesystem>

namespace Sdpb
{
void write_sdp(const std::filesystem::path &output_path, const Output_SDP &sdp,
               const Polynomial_Matrix_Program &pmp,
               const Block_File_Format block_file_format, const bool zip,
               Timers &timers, const Verbosity verbosity)
{
  Scoped_Timer write_timer(timers, "write_sdp");
  SDP_Block_Writer writer(Prepared_Output(output_path, timers), sdp.num_blocks,
                          block_file_format, zip, gmp::Precision(), timers);
  {
    Scoped_Timer block_files_timer(timers, "block_files");
    for(const auto &group : sdp.dual_constraint_groups)
      writer.write_block(group);
  }
  writer.finish(sdp, PMP_Info(pmp).blocks, verbosity);
}
}
