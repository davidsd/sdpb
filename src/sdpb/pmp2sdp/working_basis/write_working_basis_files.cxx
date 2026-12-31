#include "Basis_Change.hxx"

#include "../Reused_SDP.hxx"
#include "../SDP_Files.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/read_json_document.hxx"
#include "sdpb/sdpb_util/json/to_json_string.hxx"

#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
fs::path working_basis_directory(const fs::path &sdp)
{
  return sdp / "frame";
}

void write_file(const fs::path &path,
                const std::function<void(std::ostream &)> &write)
{
  std::ofstream output(path);
  write(output);
  SDPB_ASSERT(output.good(), "Error when writing ", path);
}

void write_basis_change_json(std::ostream &os,
                             const Basis_Change &basis_change)
{
  const auto *given = std::get_if<Given_Working_Basis>(&basis_change.source);
  os << "{\n  \"Q_precision\": " << basis_change.Q_precision()
     << ",\n  \"normalization_omitted\": "
     << (basis_change.normalization_omitted ? "true" : "false")
     << ",\n  \"made_from\": "
     << to_json_string(given == nullptr ? "this program" : "another SDP")
     << ",\n  \"frame_from\": "
     << to_json_string(given ? given->sdp.string() : std::string())
     << ",\n  \"components\": " << basis_change.normalization.size()
     << ",\n  \"digits_lost\": " << basis_change.digits_lost;
  if(const auto *made = std::get_if<Made_Working_Basis>(&basis_change.source))
    {
      const auto &r = made->report;
      os << ",\n  \"classes\": " << r.num_classes
         << ",\n  \"largest_class\": " << r.largest_class
         << ",\n  \"entries\": " << r.num_entries
         << ",\n  \"num_degree_0_blocks_left_out\": " << r.num_degree_0_blocks
         << ",\n  \"expected_digits_lost\": " << r.expected_digits_lost
         << ",\n  \"median_digits_lost\": " << r.median_digits_lost
         << ",\n  \"seconds_gram\": " << r.seconds_gram
         << ",\n  \"seconds_frame\": " << r.seconds_basis
         << ",\n  \"seconds_cholesky\": " << r.seconds_cholesky
         << ",\n  \"seconds_trsm\": "
         << 0; // The inverse now comes with the factor.
    }
  // Earlier converters could miss cancellation at an individual point.
  os << ",\n  \"checked_each_component_at_each_point\": true";
  // Preserve the loss of each block exactly across successive updates.
  os << ",\n  \"block_digits_lost\": ["
     << std::setprecision(std::numeric_limits<double>::max_digits10);
  for(size_t i = 0; i < basis_change.block_digits_lost.size(); ++i)
    os << (i == 0 ? "" : ", ") << basis_change.block_digits_lost[i];
  os << "],\n  \"converted_scale_log2\": [";
  for(size_t i = 0; i < basis_change.converted_scale_log2.size(); ++i)
    os << (i == 0 ? "" : ", ") << basis_change.converted_scale_log2[i];
  os << "]";
  os << ",\n  \"parts\": [";
  for(size_t i = 0; i < basis_change.parts.size(); ++i)
    os << (i == 0 ? "" : ", ") << to_json_string(basis_change.parts[i]);
  os << "]\n}\n";
}
}

Given_Working_Basis
read_given_working_basis(const Working_Basis_Of_SDP &parameters,
                         const Reused_SDP *reuse)
{
  const auto &sdp = parameters.sdp;
  const auto directory = working_basis_directory(fs::absolute(sdp));
  Given_Working_Basis result{fs::absolute(sdp), directory / "basis.txt", {}};
  if(reuse)
    result.matrix_hash = reuse->old_problem->working_basis_hash;
  else if(fs::exists(sdp / "control.json"))
    {
      if(const auto problem = read_sdp_problem_record(
           read_json_document(sdp / "control.json"), sdp))
        result.matrix_hash = problem->working_basis_hash;
    }
  SDPB_ASSERT(fs::exists(directory / "DONE") && fs::exists(result.basis_file),
              "--workingBasisFrom: ", sdp,
              " was not written with --workingBasisPrecision: it has no "
              "frame/basis.txt or no frame/DONE");

  const auto path = directory / "frame.json";
  const auto document = read_json_document(path);
  SDPB_ASSERT(document.IsObject() && document.HasMember("Q_precision")
                && document["Q_precision"].IsUint()
                && document["Q_precision"].GetUint() > 0,
              "--workingBasisFrom: cannot read Q_precision from ", path);
  result.Q_precision = document["Q_precision"].GetUint();
  if(const auto &required = parameters.Q_precision)
    SDPB_ASSERT(static_cast<mp_bitcnt_t>(*required) == result.Q_precision,
                "--workingBasisPrecision is ", *required,
                ", but the working basis of --workingBasisFrom was made at ",
                result.Q_precision,
                " bits. Leave --workingBasisPrecision out.");
  return result;
}

void write_working_basis_files(const fs::path &sdp,
                               const Basis_Change &basis_change)
{
  const auto directory = working_basis_directory(sdp);
  fs::create_directories(directory);
  fs::copy_file(basis_change.basis_file, directory / "basis.txt");
  write_file(directory / "normalization.json", [&](std::ostream &os) {
    write_normalization_json(os, basis_change.normalization,
                             basis_change.eliminated_component);
  });
  write_file(directory / "frame.json", [&](std::ostream &os) {
    write_basis_change_json(os, basis_change);
  });
  write_file(directory / "DONE", [](std::ostream &os) { os << "\n"; });
}
}
