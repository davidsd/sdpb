#include "integration_tests/common.hxx"

#include <rapidjson/document.h>
#include <rapidjson/istreamwrapper.h>
#include <rapidjson/stringbuffer.h>
#include <rapidjson/writer.h>

#include <cmath>
#include <iomanip>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>

namespace fs = std::filesystem;
using namespace std::string_literals;

// sdp_reencode: the SDP re-encoded at new points, with an iterate carried
// into them, gives the same files, byte for byte, with 1 and with 3 threads
// per rank, and with a different number of ranks (blocks are independent).
namespace
{
  std::string read_file(const fs::path &p)
  {
    std::ifstream in(p, std::ios::binary);
    REQUIRE(in.good());
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
  }
  // every file of a (but control.json: the command line) equals b's
  void require_same_files(const fs::path &a, const fs::path &b)
  {
    size_t count = 0;
    for(const auto &e : fs::recursive_directory_iterator(a))
      {
        if(!e.is_regular_file())
          continue;
        const auto name = e.path().filename().string();
        if(name == "control.json")
          continue;
        const auto rel = fs::relative(e.path(), a);
        CAPTURE(rel);
        REQUIRE(fs::exists(b / rel));
        REQUIRE(read_file(e.path()) == read_file(b / rel));
        ++count;
      }
    REQUIRE(count > 0);
  }

  // new points for every block of the SDP in sdp, y = 1.3 x + 0.05, with
  // the same scalings, written to path; returns the number of blocks
  size_t write_shifted_points(const fs::path &sdp, const fs::path &path)
  {
    rapidjson::Document info;
    info.Parse(read_file(sdp / "pmp_info.json").c_str());
    REQUIRE(info.IsArray());
    std::ofstream os(path);
    os << std::setprecision(17) << "[";
    for(rapidjson::SizeType j = 0; j < info.Size(); ++j)
      {
        const auto &b = info[j];
        os << (j ? ", " : "") << "{\"samplePoints\": [";
        const auto &xs = b["samplePoints"];
        for(rapidjson::SizeType k = 0; k < xs.Size(); ++k)
          os << (k ? ", " : "") << "\""
             << 1.3 * std::stod(xs[k].GetString()) + 0.05 << "\"";
        os << "], \"sampleScalings\": [";
        const auto &ws = b["reducedSampleScalings"];
        for(rapidjson::SizeType k = 0; k < ws.Size(); ++k)
          os << (k ? ", " : "") << "\"" << ws[k].GetString() << "\"";
        os << "]}";
      }
    os << "]\n";
    return info.Size();
  }
}

TEST_CASE("sdp_reencode")
{
  INFO("sdp_reencode --encodingPointsFile with an early SDPB iterate of "
       "SingletScalar_cT_test_nmax6 (11 blocks) carried: the same output for "
       "--threads 1 and 3, and for 2 and 3 ranks");
  const auto data_dir = Test_Config::test_data_dir / "end-to-end_tests"
                        / "SingletScalar_cT_test_nmax6"
                        / "primal_dual_optimal" / "input";
  Test_Util::Test_Case_Runner runner("sdp_reencode");
  const auto sdp = runner.output_dir / "sdp";
  runner.create_nested("pmp2sdp").mpi_run(
    {Test_Config::program("pmp2sdp"),
     {{"--input", (data_dir / "pmp.nsv").string()},
      {"--output", sdp.string()},
      {"--precision", "512"},
      {"--outputFormat", "json"}}});
  const auto out = runner.output_dir / "out";
  runner.create_nested("sdpb").mpi_run(
    {Test_Config::program("sdpb"),
     {{"--sdpDir", sdp.string()},
      {"--outDir", out.string()},
      {"--checkpointDir", (runner.output_dir / "ck").string()},
      {"--precision", "512"},
      {"--maxIterations", "3"},
      {"--initialMatrixScalePrimal", "1e20"},
      {"--initialMatrixScaleDual", "1e20"},
      {"--writeSolution", "x,y,X,Y"}}});
  const auto points = runner.output_dir / "points.json";
  REQUIRE(write_shifted_points(sdp, points) == 11);
  auto reencode = [&](const std::string &tag, const std::string &threads,
                      const int np) {
    const auto o = runner.output_dir / tag;
    runner.create_nested(tag).mpi_run(
      {Test_Config::program("sdp_reencode"),
       {{"--input", sdp.string()},
        {"--output", o.string()},
        {"--precision", "448"},
        {"--workingPrecision", "640"},
        {"--encodingPointsFile", points.string()},
        {"--iterateIn", out.string()},
        {"--iterateOut", (runner.output_dir / (tag + "-carried")).string()},
        {"--threads", threads}}},
      np);
    REQUIRE(fs::exists(o / "DONE"));
    REQUIRE(fs::exists(runner.output_dir / (tag + "-carried") / "DONE"));
    return o;
  };
  const auto t1 = reencode("t1", "1", 2);
  const auto t3 = reencode("t3", "3", 2);
  const auto r3 = reencode("r3", "auto", 3);
  require_same_files(t1, t3);
  require_same_files(runner.output_dir / "t1-carried",
                     runner.output_dir / "t3-carried");
  require_same_files(t1, r3);
  require_same_files(runner.output_dir / "t1-carried",
                     runner.output_dir / "r3-carried");
  // every block and every matrix of the iterate was written
  for(int j = 0; j < 11; ++j)
    {
      CAPTURE(j);
      REQUIRE(fs::exists(t1 / ("block_data_" + std::to_string(j) + ".bin")));
      REQUIRE(fs::exists(runner.output_dir / "t1-carried"
                         / ("x_" + std::to_string(j) + ".txt")));
    }
}

// An SDP whose bilinear bases are written with fewer digits than its
// rows (e.g. per-point SDPs written at 70 digits) is still the polynomial
// program, but its written bases are sqrt(s) q only to that many digits.
// sdp_reencode projects them back onto sqrt(s) x polynomials of degree < e
// before it evaluates them anywhere else; without that, the carry
// interpolated the rounding as a degree K-1 polynomial and the carried
// iterate was infeasible (t04: D-err 1.24 on the next row against 1.6e-82).
// The reading is sdpb's, not sdp_reencode's: its first row from the carried
// iterate on the re-encoded SDP. Must-fail arm: bases cut to 8 digits are not
// of that form within 1e-10, are left as they are (a WARNING), and that
// carry is broken.
namespace
{
  // a decimal string cut (truncated) to D significant digits
  std::string cut_digits(const std::string &s, const int D)
  {
    std::string mant = s, expo;
    const auto e = s.find_first_of("eE");
    if(e != std::string::npos)
      {
        mant = s.substr(0, e);
        expo = s.substr(e);
      }
    std::string out;
    int sig = 0;
    bool seen_nonzero = false, seen_point = false;
    for(const char c : mant)
      {
        if(c == '-' || c == '+')
          {
            out += c;
            continue;
          }
        if(c == '.')
          {
            seen_point = true;
            out += c;
            continue;
          }
        if(c != '0')
          seen_nonzero = true;
        if(!seen_nonzero || sig < D)
          {
            out += c;
            if(seen_nonzero)
              ++sig;
          }
        else if(!seen_point)
          out += '0';
      }
    if(!out.empty() && out.back() == '.')
      out.pop_back();
    return out + expo;
  }

  rapidjson::Document read_json_doc(const fs::path &p)
  {
    std::ifstream in(p);
    REQUIRE(in.good());
    rapidjson::IStreamWrapper isw(in);
    rapidjson::Document d;
    d.ParseStream(isw);
    REQUIRE(!d.HasParseError());
    return d;
  }

  void write_json_doc(const fs::path &p, const rapidjson::Document &d)
  {
    rapidjson::StringBuffer sb;
    rapidjson::Writer<rapidjson::StringBuffer> w(sb);
    d.Accept(w);
    std::ofstream(p) << sb.GetString();
  }

  // log10 |v| of a decimal string (any exponent)
  double log10_of(const std::string &s)
  {
    const auto e = s.find_first_of("eE");
    const double m = std::abs(std::stod(s.substr(0, e)));
    const long x = e == std::string::npos ? 0 : std::stol(s.substr(e + 1));
    return m == 0 ? -1e9 : std::log10(m) + static_cast<double>(x);
  }
}

TEST_CASE("sdp_reencode_short_bases")
{
  INFO("SingletScalar_cT_test_nmax6 with its bilinear bases written "
       "at 60 digits (rows at 512 bits): a refresh to new points carries "
       "the iterate as well as with the full bases; at 8 digits (left as "
       "they are, with a warning) the carry fails.");
  const auto data_dir = Test_Config::test_data_dir / "end-to-end_tests"
                        / "SingletScalar_cT_test_nmax6"
                        / "primal_dual_optimal" / "input";
  Test_Util::Test_Case_Runner runner("sdp_reencode_short_bases");
  const auto sdp = runner.output_dir / "sdp";
  runner.create_nested("pmp2sdp").mpi_run(
    {Test_Config::program("pmp2sdp"),
     {{"--input", (data_dir / "pmp.nsv").string()},
      {"--output", sdp.string()},
      {"--precision", "512"},
      {"--outputFormat", "json"}}});
  const auto points = runner.output_dir / "points.json";
  const size_t num_blocks = write_shifted_points(sdp, points);
  // the SDP with its bases cut to D digits (D = 0: as written)
  auto short_sdp = [&](const int D) {
    if(D == 0)
      return sdp;
    const auto out = runner.output_dir / ("sdp-" + std::to_string(D));
    fs::create_directories(out);
    for(const auto &e : fs::directory_iterator(sdp))
      if(e.is_regular_file())
        fs::copy_file(e.path(), out / e.path().filename(),
                      fs::copy_options::overwrite_existing);
    for(size_t j = 0; j < num_blocks; ++j)
      {
        const auto f = out / ("block_data_" + std::to_string(j) + ".json");
        auto d = read_json_doc(f);
        for(const char *key : {"bilinear_bases_even", "bilinear_bases_odd"})
          for(auto &row : d[key].GetArray())
            for(auto &v : row.GetArray())
              {
                const auto s = cut_digits(v.GetString(), D);
                v.SetString(s.c_str(), s.size(), d.GetAllocator());
              }
        write_json_doc(f, d);
      }
    return out;
  };
  struct Arm
  {
    double plain_d_err, row1_d_err, row1_p_err, bases; // log10
    bool warned;
  };
  // the end-to-end test's settings for this SDP (optimal at row ~178); row
  // 120 is feasible to 1e-129 and mid-path (mu 2.8e-6)
  const std::vector<std::pair<std::string, std::string>> settings{
    {"--dualityGapThreshold", "1e-30"}, {"--primalErrorThreshold", "1e-30"},
    {"--dualErrorThreshold", "1e-30"}, {"--initialMatrixScalePrimal", "1e20"},
    {"--initialMatrixScaleDual", "1e20"}, {"--feasibleCenteringParameter", "0.1"},
    {"--infeasibleCenteringParameter", "0.3"}, {"--stepLengthReduction", "0.7"},
    {"--maxComplementarity", "1e100"}, {"--procGranularity", "1"}};
  auto arm = [&](const int D) {
    const std::string tag = "D" + std::to_string(D);
    const auto in = short_sdp(D);
    const auto out = runner.output_dir / (tag + "-out");
    Test_Util::Test_Case_Runner::Named_Args_Map plain_args{
      {"--sdpDir", in.string()},
      {"--outDir", out.string()},
      {"--checkpointDir", (runner.output_dir / (tag + "-ck")).string()},
      {"--precision", "512"},
      {"--maxIterations", "120"},
      {"--noFinalCheckpoint", ""},
      {"--writeSolution", "x,y,X,Y"}};
    for(const auto &[k, v] : settings)
      plain_args[k] = v;
    runner.create_nested(tag + "-sdpb").mpi_run(
      {Test_Config::program("sdpb"), plain_args});
    // the iterate: out/'s files (it also has folders)
    const auto it = runner.output_dir / (tag + "-it");
    fs::create_directories(it);
    for(const auto &e : fs::directory_iterator(out))
      if(e.is_regular_file() && e.path().extension() == ".txt"
         && e.path().filename() != "out.txt")
        fs::copy_file(e.path(), it / e.path().filename(),
                      fs::copy_options::overwrite_existing);
    const auto re = runner.output_dir / (tag + "-re");
    const auto carried = runner.output_dir / (tag + "-carried");
    auto re_runner = runner.create_nested(tag + "-reencode");
    re_runner.mpi_run({Test_Config::program("sdp_reencode"),
                       {{"--input", in.string()},
                        {"--output", re.string()},
                        {"--precision", "512"},
                        {"--workingPrecision", "896"},
                        {"--outputFormat", "json"},
                        {"--encodingPointsFile", points.string()},
                        {"--iterateIn", it.string()},
                        {"--iterateOut", carried.string()}}});
    REQUIRE(fs::exists(re / "DONE"));
    const auto row1 = runner.output_dir / (tag + "-row1");
    Test_Util::Test_Case_Runner::Named_Args_Map row1_args{
      {"--sdpDir", re.string()},
      {"--outDir", row1.string()},
      {"--checkpointDir", (runner.output_dir / (tag + "-ck1")).string()},
      {"--initialCheckpointDir", carried.string()},
      {"--precision", "512"},
      {"--maxIterations", "1"},
      {"--noFinalCheckpoint", ""}};
    for(const auto &[k, v] : settings)
      row1_args[k] = v;
    runner.create_nested(tag + "-row1").mpi_run(
      {Test_Config::program("sdpb"), row1_args});
    Arm a;
    const auto plain = read_json_doc(out / "iterations.json");
    REQUIRE(plain.Size() > 0);
    a.plain_d_err = log10_of(plain[plain.Size() - 1]["D-err"].GetString());
    const auto first = read_json_doc(row1 / "iterations.json");
    REQUIRE(first.Size() == 1);
    a.row1_d_err = log10_of(first[0]["D-err"].GetString());
    a.row1_p_err = log10_of(first[0]["P-err"].GetString());
    // the written-bases line (a build without it reads +inf, no warning)
    const auto log = read_file(re_runner.stdout_path);
    const std::string key = "written bases = sqrt(s) x polynomials to 1e";
    const auto at = log.find(key);
    a.bases = at == std::string::npos ? INFINITY : std::stod(log.substr(at + key.size()));
    a.warned = at != std::string::npos
               && log.find("basis sets are not of that form", at) != std::string::npos;
    CAPTURE(tag, a.plain_d_err, a.row1_d_err, a.row1_p_err, a.bases, a.warned);
    return a;
  };
  const auto full = arm(0), d60 = arm(60), d8 = arm(8);
  CAPTURE(full.row1_d_err, full.row1_p_err, d60.row1_d_err, d60.row1_p_err,
          d8.row1_d_err, d8.row1_p_err, d60.bases, d8.bases);
  // Calibrated on one machine (first rows from the carried
  // iterates, log10): full bases P-err -142.2 D-err -127.4 (without the
  // projection: -129.0, -127.4); 60 digits -46.9, -52.6 (without: -33.7,
  // -39.7: the per-point form's failure); 8 digits +6.0, +22.6 (both alike).
  // CHECK, not REQUIRE: every reading is reported
  // The full bases: polynomials to roundoff, no warning
  CHECK(full.bases < -150);
  CHECK(!full.warned);
  CHECK(full.row1_p_err < -138);
  CHECK(full.row1_d_err < -120);
  // 60 digits: projected; the carried iterate as feasible as a 60-digit
  // program allows (the projection moves A by 1e-60 times |x|, |Y|)
  CHECK(d60.bases > -62);
  CHECK(d60.bases < -58);
  CHECK(!d60.warned);
  CHECK(d60.row1_p_err < -42);
  CHECK(d60.row1_d_err < -48);
  // must fail: 8 digits are not of that form within 1e-10, are left as
  // they are, with the warning, and that carry is broken: the reading sees it
  CHECK(d8.warned);
  CHECK(d8.row1_d_err > 0);
  CHECK(d8.row1_p_err > 0);
}
