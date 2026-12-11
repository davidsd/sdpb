// Uses the installed SDPB library: builds a polynomial matrix program in
// memory and writes it as an SDP, as pmp2sdp does for a PMP file.
//   pmp_to_sdp <output directory> [<reference directory>]
// The PMP: maximize -y such that 1 + x^4 + y (x^4/12 + x^2) >= 0 for x >= 0,
// as in test/data/end-to-end_tests/1d/input/pmp.json, with its prefactor
// e^-x. With a reference (the output of pmp2sdp -i pmp.json -p 128 -f json on
// one process), the written files must be the same, except control.json and
// pmp_info.json (they hold the command and the input path). 1/12 and e^-1 are
// made from pmp.json's strings, as pmp2sdp makes them, so that both programs
// get the same bits whatever the GMP, MPFR and Boost versions.

#include <sdpb/pmp/Polynomial_Matrix_Program.hxx>
#include <sdpb/pmp2sdp/Output_SDP/Output_SDP.hxx>
#include <sdpb/pmp2sdp/write_sdp.hxx>
#include <sdpb/sdpb_util/Damped_Rational.hxx>
#include <sdpb/sdpb_util/Environment.hxx>
#include <sdpb/sdpb_util/Timers/Timers.hxx>

#include <El.hpp>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>

namespace
{
Sdpb::Polynomial polynomial(std::vector<El::BigFloat> coefficients)
{
  Sdpb::Polynomial p;
  p.coefficients = std::move(coefficients);
  return p;
}

std::string read_file(const std::filesystem::path &path)
{
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), {}};
}

// Number of files of `reference` that differ from those in `output`
int compare(const std::filesystem::path &output,
            const std::filesystem::path &reference)
{
  int differ = 0, compared = 0;
  for(const auto &entry : std::filesystem::directory_iterator(reference))
    {
      const auto name = entry.path().filename();
      if(name == "control.json" || name == "pmp_info.json")
        continue;
      ++compared;
      if(!std::filesystem::exists(output / name)
         || read_file(output / name) != read_file(entry.path()))
        {
          std::cerr << "pmp_to_sdp: " << (output / name) << " differs from "
                    << entry.path() << "\n";
          ++differ;
        }
    }
  if(compared == 0)
    {
      std::cerr << "pmp_to_sdp: no files to compare in " << reference << "\n";
      return 1;
    }
  return differ;
}
}

int main(int argc, char **argv)
{
  Sdpb::Environment env(argc, argv);
  if(argc != 2 && argc != 3)
    {
      std::cerr
        << "usage: pmp_to_sdp <output directory> [<reference directory>]\n";
      return 1;
    }
  Sdpb::Environment::set_precision(128);

  // The strings of pmp.json
  const El::BigFloat one_twelfth(
    "0.08333333333333333333333333333333333333333333333333333333333333"
    "3333333333333333333333333333333333333333333333333333333333333333"
    "3333333333333333333333333333333333333333333333333333333333333333"
    "3333333333333333333333333333333333333333333");
  const Sdpb::Boost_Float exp_minus_one(
    "0.36787944117144232159552377016146086744581113103176783450783680"
    "1697461495744899803357147274345919643746627325276843995208246975"
    "7927901290086266535894940987830921943673773381150486389911251456"
    "1634498772");

  const El::BigFloat zero(0), one(1);
  // 1 + x^4 and x^4/12 + x^2: coefficients of 1, x, x^2, x^3, x^4
  const Sdpb::Polynomial_Vector constraint{
    polynomial({one, zero, zero, zero, one}),
    polynomial({zero, zero, one, zero, one_twelfth})};
  const Sdpb::Damped_Rational prefactor{1, exp_minus_one, {}};
  std::vector<Sdpb::Polynomial_Vector_Matrix> matrices;
  matrices.emplace_back(
    Sdpb::Simple_Matrix<Sdpb::Polynomial_Vector>({{constraint}}), prefactor,
    std::nullopt, std::nullopt, std::nullopt, std::nullopt, std::nullopt,
    std::nullopt);
  const Sdpb::Polynomial_Matrix_Program pmp(
    {zero, -one}, std::vector{one, zero}, 1, std::move(matrices), {0},
    {"in memory"});

  Sdpb::Timers timers(env, Sdpb::Verbosity::none);
  const Sdpb::Output_SDP sdp(pmp, {argv[0], argv[1]}, timers);
  const std::filesystem::path output(argv[1]);
  Sdpb::write_sdp(output, sdp, pmp, Sdpb::Block_File_Format::json, false,
                  timers, Sdpb::Verbosity::none);

  for(const char *name : {"control.json", "objectives.json",
                          "normalization.json", "pmp_info.json"})
    {
      if(!std::filesystem::exists(output / name))
        {
          std::cerr << "pmp_to_sdp: " << (output / name) << " not written\n";
          return 1;
        }
    }
  if(argc == 3 && compare(output, argv[2]) != 0)
    return 1;
  std::cout << "pmp_to_sdp: wrote " << sdp.num_blocks << " blocks to "
            << output << (argc == 3 ? ", the same as the reference" : "")
            << "\n";
}
