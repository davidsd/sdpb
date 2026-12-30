#include "sdpb/sdpb_util/BuildString.hxx"
#include "apply_encoding_points.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "SDP_Files.hxx"
#include "sdpb/pmp/encoding_points.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/read_json_document.hxx"

#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace Sdpb
{
namespace fs = std::filesystem;

namespace
{
rapidjson::Document read_with_all_digits(const fs::path &path)
{
  return read_json_document<rapidjson::kParseNumbersAsStringsFlag>(path);
}

std::vector<BigFloat>
to_BigFloat_Vector(const rapidjson::Value &object, const char *name,
                   const fs::path &path)
{
  SDPB_ASSERT(object.IsObject() && object.HasMember(name)
                && object[name].IsArray(),
              "A block has no array ", name, " in ", path);
  std::vector<BigFloat> result;
  for(const auto &element : object[name].GetArray())
    {
      SDPB_ASSERT(element.IsString(), "Expected a number or a string in ",
                  name, " in ", path);
      result.emplace_back(std::string(element.GetString()));
    }
  return result;
}

Encoding_Points
read_encoding_points(const rapidjson::Value &block, const fs::path &path)
{
  return {to_BigFloat_Vector(block, "samplePoints", path),
          to_BigFloat_Vector(block, "sampleScalings", path)};
}

}

// The file of --encodingPointsFile, or the pmp_info.json of an SDP
class Encoding_Points_File
{
public:
  explicit Encoding_Points_File(const fs::path &path)
      : path(path), document(read_with_all_digits(path))
  {
    constexpr auto name = "PositiveMatrixWithPrefactorArray";
    SDPB_ASSERT(!document.IsObject() || document.HasMember(name), "No ", name,
                " in ", path);
    blocks = document.IsObject() ? &document[name] : &document;
    SDPB_ASSERT(blocks->IsArray(), path, " has no array of blocks");
  }

  [[nodiscard]] Encoding_Points get(const size_t block_index) const
  {
    SDPB_ASSERT(block_index < blocks->Size(), path, " has ", blocks->Size(),
                " blocks, block ", block_index, " is missing");
    return read_encoding_points(
      (*blocks)[static_cast<rapidjson::SizeType>(block_index)], path);
  }

private:
  fs::path path;
  rapidjson::Document document;
  const rapidjson::Value *blocks = nullptr;
};

namespace
{
double ratio_of_largest(const std::vector<BigFloat> &points,
                        const std::vector<BigFloat> &sample_points)
{
  return static_cast<double>(
    *std::max_element(points.begin(), points.end())
    / *std::max_element(sample_points.begin(), sample_points.end()));
}

BigFloat largest_absolute(const std::vector<BigFloat> &values)
{
  BigFloat result = 0;
  for(const auto &x : values)
    result = std::max(result, Abs(x));
  return result;
}

bool agree(const std::vector<BigFloat> &a, const std::vector<BigFloat> &b,
           const BigFloat &relative_tolerance)
{
  return std::equal(a.begin(), a.end(), b.begin(), b.end(),
                    [&](const BigFloat &x, const BigFloat &y) {
                      return Abs(x - y) <= relative_tolerance * Abs(y);
                    });
}

// Points of the half-line cover many orders of magnitude, and each is computed
// with a small relative error. A point of an interval has an error relative to
// the interval's ends: the middle of [-1,1] may differ from zero.
bool points_agree(const std::vector<BigFloat> &given,
                  const Polynomial_Vector_Matrix &m,
                  const BigFloat &relative_tolerance)
{
  const auto &points = m.encoding_points;
  if(!m.interval)
    return agree(given, points, relative_tolerance);
  const auto tolerance = relative_tolerance * largest_absolute(points);
  return std::equal(given.begin(), given.end(), points.begin(), points.end(),
                    [&](const BigFloat &x, const BigFloat &y) {
                      return Abs(x - y) <= tolerance;
                    });
}
}

Block_Encoding::Block_Encoding(const Pmp2sdp_Parameters &parameters)
    : parameters(parameters)
{
  if(parameters.encoding_points == Encoding_Points_Rule::file)
    file = std::make_unique<Encoding_Points_File>(
      parameters.encoding_points_file);
  else if(parameters.has_encoding_points())
    SDPB_ASSERT_EQUAL(parameters.encoding_points,
                      Encoding_Points_Rule::poleQuadrature);
}

Block_Encoding::~Block_Encoding() = default;

void Block_Encoding::apply(Polynomial_Matrix_Program &pmp, const size_t first,
                           Timers &timers)
{
  if(!parameters.has_encoding_points())
    return;
  Scoped_Timer timer(timers, "encoding_points");
  for(size_t i = first; i < pmp.matrices.size(); ++i)
    {
      auto &m = pmp.matrices[i];
      SDPB_ASSERT(!m.interval || !file, "Block ",
                  pmp.matrix_index_local_to_global.at(i),
                  " on a closed interval cannot be used with "
                  "--encodingPoints file");
      const size_t num_points = m.sample_points.size();
      if(num_points < 2)
        continue;
      if(m.interval)
        {
          keep_sample_points(m);
          continue;
        }
      auto encoding_points
        = file ? file->get(pmp.matrix_index_local_to_global.at(i))
               : pole_quadrature_encoding_points(
                   m.reduced_prefactor, num_points,
                   encoding_points_scale(m.reduced_prefactor));
      set_encoding_points(m, std::move(encoding_points));
      max_ratio = std::max(
        max_ratio, ratio_of_largest(m.encoding_points, m.sample_points));
    }
}

void Block_Encoding::report() const
{
  if(!parameters.has_encoding_points())
    return;
  const double largest = mpi::AllReduce(max_ratio, mpi::MAX, mpi::COMM_WORLD);
  if(parameters.is_printing())
    Output("encodingPoints=", parameters.encoding_points,
           ": largest encoding point ", largest,
           " times the largest sample point");
}

void check_reused_encoding_points(const Reused_SDP &reuse,
                                  const fs::path &encoding_points_file,
                                  const int64_t precision)
{
  if(mpi::Rank() != 0)
    return;
  // Leaves a few bits for the decimal digits in pmp_info.json
  BigFloat tolerance(1);
  tolerance.gmp_float >>= precision - 8;
  const Encoding_Points_File file(encoding_points_file);
  const Encoding_Points_File old_sdp(pmp_info_path(reuse.old_sdp));
  for(size_t index = 0; index < reuse.new_to_old.size(); ++index)
    {
      const auto &old_index = reuse.new_to_old[index];
      if(!old_index.has_value())
        continue;
      const auto old_points = old_sdp.get(old_index.value());
      if(old_points.points.size() < 2)
        continue;
      const auto points = file.get(index);
      SDPB_ASSERT(agree(old_points.points, points.points, tolerance)
                    && agree(old_points.scalings, points.scalings, tolerance),
                  "--reuseSdp: block ", index, " was block ",
                  old_index.value(), " of ", reuse.old_sdp,
                  ", written at other points than ", encoding_points_file,
                  " now gives for block ", index);
    }
}

Encoding_Scalings_Report
take_encoding_scalings(Polynomial_Matrix_Program &pmp, const fs::path &sdp)
{
  const auto path = pmp_info_path(sdp);
  const auto document = read_with_all_digits(path);
  SDPB_ASSERT(document.IsArray(), "Expected an array in ", path);
  std::map<size_t, const rapidjson::Value *> blocks;
  for(const auto &block : document.GetArray())
    {
      SDPB_ASSERT(block.IsObject() && block.HasMember("index")
                    && block["index"].IsString(),
                  "A block has no index in ", path);
      blocks[std::stoul(block["index"].GetString())] = &block;
    }

  // The other SDP has a precision of at least 64 bits
  const BigFloat tolerance(1e-15);
  // The scalings on an interval are compared more closely, since those of a
  // neighboring point can be close, and its states refer to them
  // (make_problem_record.cxx)
  const BigFloat interval_tolerance(1e-30);
  Encoding_Scalings_Report report;
  for(size_t i = 0; i < pmp.matrices.size(); ++i)
    {
      auto &m = pmp.matrices[i];
      if(m.encoding_points.empty())
        continue;
      const size_t block_index = pmp.matrix_index_local_to_global.at(i);
      const auto block = blocks.find(block_index);
      SDPB_ASSERT(block != blocks.end(), "Block ", block_index, " is not in ",
                  path);
      const auto given = read_encoding_points(*block->second, path);
      if(!points_agree(given.points, m, tolerance)
         || given.scalings.size() != given.points.size())
        ++report.num_other_points;
      else if(block->second->HasMember("startMeasureFactors")
              || !agree(given.scalings, m.encoding_scalings,
                        m.interval ? interval_tolerance : tolerance))
        {
          m.encoding_scalings = given.scalings;
          ++report.num_changed;
        }
    }
  return report;
}

void check_encoding_digits_lost(const double digits_lost,
                                const Pmp2sdp_Parameters &parameters)
{
  constexpr int min_bits_left = 32;
  const double bits_to_digits = std::log10(2.0);
  const double extra_bits
    = static_cast<double>(parameters.encoding_extra_precision);
  if(parameters.is_printing())
    Output("encodingPoints: at most ", digits_lost,
           " decimal digits lost to cancellation in the step to the "
           "encoding points (encodingExtraPrecision has ",
           extra_bits * bits_to_digits, ")");
  SDPB_ASSERT(digits_lost <= (extra_bits - min_bits_left) * bits_to_digits,
              "The step to the encoding points lost ", digits_lost,
              " decimal digits, too many for --encodingExtraPrecision=",
              parameters.encoding_extra_precision, ". Raise it.");
}
}
