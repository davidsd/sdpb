#include "Pmp2sdp_Parameters.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "output_paths.hxx"
#include "sdpb/matrix/with_words.hxx"
#include "sdpb/sdpb_util/Environment.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include "sdpb/sdpb_util/BigFloat.hxx"

#include <cmath>
#include <map>

namespace Sdpb
{
namespace po = boost::program_options;
namespace fs = std::filesystem;

int64_t Pmp2sdp_Parameters::conversion_precision() const
{
  // Check after --reuseSdp has determined whether a basis is made.
  if(const auto *basis = std::get_if<New_Working_Basis>(&working_basis))
    SDPB_ASSERT(basis->Q_precision > 0
                  && basis->Q_precision <= largest_compiled_precision(),
                "--workingBasisPrecision must be between 1 and ",
                largest_compiled_precision(), " bits in this build");
  return precision + (has_encoding_points() ? encoding_extra_precision : 0)
         + (has_working_basis() ? working_basis_extra_precision : 0);
}

void Pmp2sdp_Parameters::check_pmp_precision(const double digits_lost,
                                             const std::string &step) const
{
  if(!pmp_precision.has_value())
    return;
  // Cancellation is a logarithmic estimate, not an error bound. Compare
  // with the available whole bits, with no additional safety margin.
  const double digits_per_bit = std::log10(2.0),
               bits_lost = digits_lost / digits_per_bit;
  SDPB_ASSERT(digits_lost <= static_cast<double>(*pmp_precision - precision)
                               * digits_per_bit,
              "--pmpPrecision=", *pmp_precision, " bits are too few: ", step,
              " cancels ", bits_lost, " bits, so --precision=", precision,
              " needs a PMP correct to ", precision + std::ceil(bits_lost),
              " bits. Improve the input or lower --precision.");
}

void Pmp2sdp_Parameters::use_working_basis_of(const fs::path &sdp)
{
  std::optional<int64_t> Q_precision;
  if(const auto *new_basis = std::get_if<New_Working_Basis>(&working_basis))
    Q_precision = new_basis->Q_precision;
  working_basis = Working_Basis_Of_SDP{sdp, Q_precision};
}

void Pmp2sdp_Parameters::validate() const
{
  if(pmp_precision.has_value())
    SDPB_ASSERT(*pmp_precision >= precision, "--pmpPrecision=", *pmp_precision,
                " is lower than --precision=", precision);
  constexpr int64_t min_extra_precision = 64;
  if(has_encoding_points())
    SDPB_ASSERT(encoding_extra_precision >= min_extra_precision,
                "--encodingExtraPrecision must be at least ",
                min_extra_precision, " bits: ", encoding_extra_precision);
  SDPB_ASSERT((encoding_points == Encoding_Points_Rule::file)
                == !encoding_points_file.empty(),
              "--encodingPointsFile goes with --encodingPoints file, and only "
              "with it");

  if(start_measure_exponent.has_value())
    {
      const double exponent = start_measure_exponent.value();
      SDPB_ASSERT(exponent >= 0 && exponent <= 1,
                  "--startMeasureExponent must be from 0 to 1: ", exponent);
      SDPB_ASSERT(
        encoding_points == Encoding_Points_Rule::poleQuadrature,
        "--startMeasureExponent needs --encodingPoints poleQuadrature");
      SDPB_ASSERT(
        !std::holds_alternative<Working_Basis_Of_SDP>(working_basis),
        "--startMeasureExponent does not combine with --workingBasisFrom");
      SDPB_ASSERT(has_working_basis(),
                  "--startMeasureExponent needs --workingBasisPrecision");
    }
  if(has_working_basis())
    {
      SDPB_ASSERT(working_basis_extra_precision >= min_extra_precision,
                  "--workingBasisExtraPrecision must be at least ",
                  min_extra_precision,
                  " bits: ", working_basis_extra_precision);
      SDPB_ASSERT(
        !zip,
        "--workingBasisPrecision and --workingBasisFrom do not support --zip");
    }

  SDPB_ASSERT(reuse_sdp.empty() == replace_inputs.empty(),
              "--reuseSdp and --replaceInput must be given together");
  SDPB_ASSERT(reuse_sdp.empty() || !zip, "--reuseSdp does not support --zip");
}

po::options_description Pmp2sdp_Parameters::options()
{
  po::options_description result("pmp2sdp options");
  result.add_options()("output,o",
                       po::value<fs::path>(&output_path)
                         ->required()
                         ->notifier([this](const fs::path &path) {
                           output_path = without_trailing_separator(path);
                         }),
                       "Directory to place output");
  result.add_options()(
    "precision,p", po::value<int>(&precision)->required(),
    "The precision, in the number of bits, for numbers in the "
    "computation. ");
  result.add_options()(
    "pmpPrecision", po::value<int64_t>()->notifier([this](int64_t bits) {
      pmp_precision = bits;
    }),
    "Correct bits of the input PMP after losses in its computation. Stop "
    "if cancellation in the change of basis, normalization or interpolation "
    "of sampled values leaves fewer than --precision bits. Each step is "
    "checked by itself. This estimate adds no safety margin.");
  result.add_options()(
    "maxNumPoles,n",
    po::value<int64_t>(&max_num_poles)->default_value(max_num_poles),
    "Maximum number of poles in reducedPrefactor (-1 means unlimited).\n"
    "pmp2sdp will keep up to maxNumPoles rightmost poles in reducedPrefactor, "
    "which is used for interpolating the PMP.\n"
    "See https://arxiv.org/abs/2509.14307, Section 4.3 for details.");
  result.add_options()(
    "outputFormat,f",
    po::value<Block_File_Format>(&output_format)->default_value(output_format),
    "Output format for SDP blocks. Could be either 'bin' or 'json'");
  result.add_options()("zip,z", po::bool_switch(&zip)->default_value(zip),
                       "Store output to zip file instead of plain directory.");
  result.add_options()(
    "encodingPoints",
    po::value<Encoding_Points_Rule>(&encoding_points)
      ->default_value(encoding_points),
    "The points at which the SDP is written. The polynomials are always "
    "defined by their values at the sample points; writing the SDP at as "
    "many other points gives the same program in better conditioned "
    "coordinates.\n"
    "'samplePoints': the sample points themselves.\n"
    "'poleQuadrature': points and scalings that integrate exactly against a "
    "measure made from the poles of reducedPrefactor; a block on a closed "
    "interval stays at its sample points.\n"
    "'file': those of --encodingPointsFile.");
  result.add_options()(
    "encodingPointsFile", po::value<fs::path>(&encoding_points_file),
    "With --encodingPoints file: a JSON file with the points and scalings of "
    "every block, by block index: {\"PositiveMatrixWithPrefactorArray\": "
    "[{\"samplePoints\": [...], \"sampleScalings\": [...]}, ...]}, or the "
    "array alone. Other fields are ignored.");
  result.add_options()(
    "encodingExtraPrecision",
    po::value<int64_t>(&encoding_extra_precision)
      ->default_value(encoding_extra_precision),
    "With --encodingPoints: the bits that the conversion has beyond "
    "--precision. The step to the encoding points cancels digits; pmp2sdp "
    "prints how many, and stops if fewer than 32 bits are left over.");
  result.add_options()(
    "workingBasisPrecision",
    po::value<int64_t>()->default_value(0)->notifier([this](int64_t bits) {
      SDPB_ASSERT(bits >= 0,
                  "--workingBasisPrecision must not be negative: ", bits);
      if(bits == 0)
        return;
      if(auto *other = std::get_if<Working_Basis_Of_SDP>(&working_basis))
        other->Q_precision = bits;
      else
        working_basis = New_Working_Basis{bits};
    }),
    "If positive: write the SDP in another basis of the functional, the "
    "working basis. It is made for this program with this many bits, so that "
    "the matrix Q of SDPB's first iteration is well conditioned, and SDPB can "
    "run at a lower precision. SDPB takes the solution back to the original "
    "basis. The zeros of the program are kept. The basis is written to "
    "the directory frame/ of the SDP. Use at least ceil((2 D + 5) / log10(2)) "
    "bits, where D is "
    "the number of decimal digits that pmp2sdp prints as the expected "
    "cancellation. Accepts both coefficients and sampledValues.");
  result.add_options()(
    "workingBasisFrom",
    po::value<fs::path>()->notifier(
      [this](const fs::path &sdp) { use_working_basis_of(sdp); }),
    "An SDP written with --workingBasisPrecision: write the new one in the "
    "same basis, so that SDPB can start it from an iterate of the old one.");
  result.add_options()(
    "startMeasureExponent", po::value<double>()->notifier([this](double a) {
      start_measure_exponent = a;
    }),
    "With --workingBasisPrecision and --encodingPoints poleQuadrature, "
    "multiply the scalings of a feasibility problem by G^(-a), where G "
    "is the largest absolute entry at each point before the change of "
    "basis. Give a from 0 to 1 (default 0.5). An objective keeps the "
    "original scalings. --workingBasisFrom uses the other SDP's measure.");
  result.add_options()(
    "workingBasisExtraPrecision",
    po::value<int64_t>(&working_basis_extra_precision)
      ->default_value(working_basis_extra_precision),
    "With --workingBasisPrecision or --workingBasisFrom: the bits that the "
    "conversion has beyond --precision (and beyond --encodingExtraPrecision). "
    "The input must have as many digits. The change of basis cancels digits; "
    "pmp2sdp prints how many, and stops if fewer than 32 bits are left over, "
    "or if fewer than 64 are expected to be.");
  result.add_options()(
    "reuseSdp", po::value<fs::path>(&reuse_sdp),
    "An SDP directory written with the same settings and normalization. "
    "If it has a working basis, use its basis and measure, as with "
    "--workingBasisFrom. "
    "Link or copy the blocks of every input except those of --replaceInput.");
  result.add_options()(
    "replaceInput",
    po::value<std::vector<fs::path>>(&replace_inputs)->composing(),
    "With --reuseSdp, give every new or changed input file, even if its "
    "path did not change. Repeat this option or give an NSV list. All "
    "other inputs must appear in the old SDP's pmp_info.json.");
  result.add_options()(
    "verbosity,v", po::value<Verbosity>(&verbosity)->default_value(verbosity),
    "Verbosity.  0 -> no output, 1 -> regular output, 2 -> debug output, 3 -> "
    "trace output");
  return result;
}

void Pmp2sdp_Parameters::check_precision() const
{
  const auto current = Environment::precision();
  SDPB_ASSERT(current.has_value(), "precision=", precision,
              " is not set: call Environment::set_precision(", precision,
              ") first");
  SDPB_ASSERT(current.value() == static_cast<mp_bitcnt_t>(precision),
              "precision=", precision,
              " is not the current precision (Environment::set_precision(",
              current.value(), "))");
}

bool Pmp2sdp_Parameters::is_printing() const
{
  return mpi::Rank() == 0 && verbosity >= Verbosity::regular;
}
}
