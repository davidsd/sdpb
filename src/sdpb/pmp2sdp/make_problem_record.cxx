#include "make_problem_record.hxx"

#include "sdpb/sdpb_util/assert.hxx"

#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <map>
#include <sstream>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
// The same for an SDP written at another precision
std::string hash_of_numbers(const std::vector<BigFloat> &numbers)
{
  if(numbers.empty())
    return "";
  std::ostringstream os;
  os << std::setprecision(20);
  for(const auto &x : numbers)
    os << x << " ";
  std::istringstream input(os.str());
  return record_hash(input);
}

// The default scalings of a block on an interval depend on its polynomials.
// So at a neighboring point the same scalings, taken from the SDP of
// --workingBasisFrom, have other factors: there the scalings themselves.
std::string hash_of_start_measure(const PVM_Info &info, const Output_SDP &sdp)
{
  const bool can_take_scalings
    = !sdp.working_basis_hash.empty() && sdp.settings.has_value()
      && sdp.settings->encoding_points == Encoding_Points_Rule::poleQuadrature
      && info.sample_points.size() > 1;
  return hash_of_numbers(info.interval && can_take_scalings
                           ? info.sample_scalings
                           : info.encoding_scaling_factors);
}
}

std::string describe_points(const Pmp2sdp_Parameters &parameters)
{
  std::ostringstream os;
  os << parameters.encoding_points;
  if(parameters.encoding_points == Encoding_Points_Rule::file)
    os << " " << hash_of_file(parameters.encoding_points_file);
  if(parameters.max_num_poles >= 0)
    os << ", maxNumPoles=" << parameters.max_num_poles;
  return os.str();
}

Problem_Record make_problem_record(const Output_SDP &sdp,
                                   const std::vector<PVM_Info> &pvm_infos,
                                   const Reused_SDP *reuse)
{
  Problem_Record result;
  result.points = sdp.points;
  result.working_basis_hash = sdp.working_basis_hash;
  if(sdp.normalization.has_value())
    result.eliminated = sdp.eliminated_component;

  std::map<fs::path, size_t> num_matrices;
  for(size_t i = 0; i < sdp.num_blocks; ++i)
    {
      const auto old_index
        = reuse == nullptr ? std::nullopt : reuse->new_to_old.at(i);
      Problem_Record::Block block;
      if(old_index.has_value())
        block = reuse->old_problem->blocks.at(old_index.value());
      else
        {
          const auto &info = pvm_infos.at(i);
          block.label = info.label;
          if(info.interval)
            {
              const auto &ends = info.interval->endpoints();
              block.domain = "[" + ends.lower + "," + ends.upper + "] "
                             + info.interval->basis_name();
            }
          block.file = info.block_path.filename().string();
          block.position = num_matrices[info.block_path]++;
          block.dim = info.dim;
          block.num_points = info.sample_points.size();
          block.start_measure_hash = hash_of_start_measure(info, sdp);
          if(block.num_points == 1 && !sdp.initial_scale_log2.empty())
            block.scale_log2 = sdp.initial_scale_log2.at(i);
        }
      result.blocks.push_back(std::move(block));
    }
  return result;
}
}
