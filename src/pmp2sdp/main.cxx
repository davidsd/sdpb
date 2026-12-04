#include "Output_SDP/Output_SDP.hxx"
#include "Pmp2sdp_Parameters/Pmp2sdp_Parameters.hxx"
#include "Dual_Constraint_Group.hxx"
#include "write_sdp.hxx"
#include "pmp_read/pmp_read.hxx"
#include "Reuse_SDP.hxx"
#include "apply_encoding_points.hxx"

void set_block_data_output_precision(mp_bitcnt_t precision);
#include "sdpb_util/Verbosity.hxx"
#include "sdpb_util/Timers/Timers.hxx"
#include "sdpb_util/assert.hxx"
#include "sdpb_util/test_hooks.hxx"
#include "sdpb_util/malloc_trim.hxx"

#include <algorithm>
#include <optional>
#include <string>
#include <boost/program_options.hpp>
#include <cmath>
#include <filesystem>

namespace fs = std::filesystem;
namespace po = boost::program_options;

int main(int argc, char **argv)
{
  Environment env(argc, argv);

  try
    {
      // a retired environment switch, or an unknown test hook, stops the call
      test_hooks::check_environment();
      Pmp2sdp_Parameters parameters(argc, argv);
      if(!parameters.is_valid())
        {
          return 0;
        }
      // Print command line
      if(parameters.verbosity >= Verbosity::debug && El::mpi::Rank() == 0)
        {
          std::vector<std::string> arg_list(argv, argv + argc);
          for(const auto &arg : arg_list)
            std::cout << arg << " ";
          std::cout << std::endl;
        }

      // --encodingPoints: the whole conversion runs at a higher precision
      // (the step to the encoding points cancels digits), and the SDP is
      // truncated to --precision before it is written.
      const mp_bitcnt_t working_precision
        = parameters.precision
          + (parameters.two_set_encoding()
               ? parameters.encoding_extra_precision
               : 0);
      Environment::set_precision(working_precision);

      Timers timers(env, parameters.verbosity);
      Scoped_Timer timer(timers, "pmp2sdp");

      std::optional<Reused_SDP> reuse;
      std::function<std::optional<size_t>(const fs::path &)> known_num_matrices;
      std::vector<std::pair<fs::path, size_t>> file_matrix_counts;
      if(!parameters.reuse_sdp.empty())
        {
          Scoped_Timer reuse_timer(timers, "read_reuse_sdp");
          reuse.emplace(parameters.reuse_sdp, parameters.precision,
                        parameters.max_num_poles, parameters.output_format);
          // a --encodingPoints file write reuses only blocks written at
          // the same file
          ASSERT_EQUAL(reuse->old_encoding_points, parameters.encoding_points,
                       "--reuseSdp requires the old SDP to have the same "
                       "--encodingPoints");
          if(parameters.encoding_points == "file")
            {
              std::error_code e1, e2;
              const auto a = fs::weakly_canonical(
                           fs::path(reuse->old_encoding_points_file), e1),
                         b = fs::weakly_canonical(
                           parameters.encoding_points_file, e2);
              ASSERT(!e1 && !e2 && a == b,
                     "--reuseSdp with --encodingPoints file requires the old "
                     "SDP to have the same --encodingPointsFile: ",
                     reuse->old_encoding_points_file, " against ",
                     parameters.encoding_points_file.string());
            }
          known_num_matrices = [&reuse](const fs::path &path) {
            return reuse->num_matrices(path);
          };
        }

      // A points file fixes the scale of degree-zero blocks. The other
      // two-set encodings need all blocks to compute their median scale.
      const bool keep_degree_0 = parameters.encoding_points == "file";
      const bool stream = !parameters.two_set_encoding() || keep_degree_0;
      // A streaming call clears its output path before it reads, so that
      // between reading and converting the ranks meet only in their own
      // groups: each rank converts its blocks as soon as its group has read
      // them, instead of waiting for the slowest reader of the call.
      if(stream)
        SDP_Block_Writer::clear_output_paths(parameters.output_path, timers);
      auto pmp = read_polynomial_matrix_program(
        env, parameters.input_file, parameters.max_num_poles,
        parameters.verbosity, timers, known_num_matrices, &file_matrix_counts);
      // Release the reader's temporary storage before sampling the blocks.
      // Each rank trims its own heap: a node barrier here would make every
      // rank wait for the node's slowest reader.
      malloc_trim(env, timers, false);
      if(reuse.has_value())
        {
          reuse->set_new_block_mapping(file_matrix_counts);
          ASSERT_EQUAL(reuse->new_to_old.size(), pmp.num_matrices);
          if(parameters.verbosity >= Verbosity::regular
             && El::mpi::Rank() == 0)
            El::Output("Reusing ", reuse->num_reused_blocks(), " of ",
                       pmp.num_matrices, " SDP blocks from ",
                       parameters.reuse_sdp.string());
        }

      Encoding_Points_Report encoding_report;
      if(parameters.two_set_encoding())
        {
          Scoped_Timer encoding_timer(timers, "encoding_points");
          encoding_report = apply_encoding_points(pmp, parameters);
        }

      std::optional<SDP_Block_Writer> writer;
      // stream: this rank's blocks' PMP info, e_b by global index, digits
      // lost
      std::vector<PVM_Info> stream_pvm_infos;
      std::vector<int64_t> stream_start_scale;
      double stream_encoding_digits_lost = 0, stream_infinity_digits_lost = 0;
      const auto write_converted_block
        = [&](const size_t i, Dual_Constraint_Group &group) {
            auto &m = pmp.matrices.at(i);
            ASSERT_EQUAL(group.block_index,
                         pmp.matrix_index_local_to_global.at(i));
            stream_encoding_digits_lost = std::max(
              stream_encoding_digits_lost, group.encoding_digits_lost);
            stream_infinity_digits_lost = std::max(
              stream_infinity_digits_lost, group.nodes_at_infinity_digits_lost);
            if(parameters.two_set_encoding())
              if(const auto e = block_start_scale(group); e.has_value())
                stream_start_scale.at(group.block_index) = e.value();
            // as below for a write of all blocks at once
            if(working_precision != parameters.precision)
              {
                const mp_bitcnt_t precision = parameters.precision;
                if(group.segments)
                  truncate_precision(group.segments->values, precision);
                else
                  truncate_precision(group.constraint_matrix, precision);
                truncate_precision(group.constraint_constants, precision);
                for(auto &basis : group.bilinear_bases)
                  truncate_precision(basis, precision);
                truncate_precision(m.sample_points, precision);
                truncate_precision(m.sample_scalings, precision);
                truncate_precision(m.reduced_sample_scalings, precision);
                truncate_precision(m.encoding_points, precision);
                truncate_precision(m.encoding_scalings, precision);
              }
            stream_pvm_infos.emplace_back(m, group.block_index,
                                          pmp.block_paths.at(i));
            m.sampled_values.reset();
            // the block's polynomials are not read again
            for(size_t r = 0; r < m.polynomials.Height(); ++r)
              for(size_t c = 0; c < m.polynomials.Width(); ++c)
                Polynomial_Vector().swap(m.polynomials(r, c));
            writer->write_block(group);
          };
      if(stream)
        {
          // Compare with the normalization at the precision written to disk.
          auto written_normalization = pmp.normalization;
          if(written_normalization && working_precision != parameters.precision)
            truncate_precision(*written_normalization, parameters.precision);
          writer.emplace(parameters.output_path, pmp.num_matrices,
                         parameters.output_format, parameters.zip, timers,
                         reuse.has_value() ? &reuse.value() : nullptr,
                         written_normalization, pmp.objective.size() - 1,
                         true);
          if(working_precision != parameters.precision)
            set_block_data_output_precision(parameters.precision);
          if(parameters.two_set_encoding())
            stream_start_scale.assign(pmp.num_matrices, 0);
        }
      Output_SDP sdp(pmp, parameters.command_arguments, timers,
                     parameters.num_nodes_at_infinity,
                     stream ? Output_SDP::Block_Sink(write_converted_block)
                            : Output_SDP::Block_Sink());
      if(parameters.two_set_encoding())
        {
          double digits_lost = stream_encoding_digits_lost;
          for(const auto &group : sdp.dual_constraint_groups)
            digits_lost = std::max(digits_lost, group.encoding_digits_lost);
          digits_lost = El::mpi::AllReduce(digits_lost, El::mpi::MAX,
                                           El::mpi::COMM_WORLD);
          const double reach = El::mpi::AllReduce(
            encoding_report.max_reach, El::mpi::MAX, El::mpi::COMM_WORLD);
          const double extra_digits
            = parameters.encoding_extra_precision * std::log10(2.0);
          if(El::mpi::Rank() == 0
             && parameters.verbosity >= Verbosity::regular)
            El::Output("encodingPoints=", parameters.encoding_points,
                       ": largest encoding point ", reach,
                       " times the largest approximation point; at most ",
                       digits_lost,
                       " decimal digits lost to cancellation in the step to "
                       "the encoding points (encodingExtraPrecision has ",
                       extra_digits, ")");
          // Leave at least 32 bits (9.6 digits) of the extra precision.
          ASSERT(digits_lost <= extra_digits - 32 * std::log10(2.0),
                 "--encodingPoints: the step to the encoding points lost ",
                 digits_lost, " decimal digits, more than "
                 "--encodingExtraPrecision=",
                 parameters.encoding_extra_precision,
                 " bits minus 32 allow. Raise --encodingExtraPrecision.");

          // Blocks of degree 0 are not re-encoded: bring them to the
          // re-encoded blocks' scale (an equivalent constraint; see
          // Dual_Constraint_Group/scale_degree_0_blocks.cxx).
          if(!stream)
            for(size_t i = 0; i < pmp.matrices.size(); ++i)
              ASSERT_EQUAL(sdp.dual_constraint_groups.at(i).block_index,
                           pmp.matrix_index_local_to_global.at(i));
          // (keep_degree_0: see above; the blocks were written if stream)
          const auto degree_0
            = keep_degree_0 ? Degree_0_Scaling{}
                            : scale_degree_0_blocks(sdp.dual_constraint_groups,
                                                    pmp.matrices);
          if(El::mpi::Rank() == 0
             && parameters.verbosity >= Verbosity::regular && keep_degree_0)
            El::Output("encodingPoints file: the blocks of degree 0 keep "
                       "their scale");
          if(El::mpi::Rank() == 0
             && parameters.verbosity >= Verbosity::regular
             && degree_0.num_degree_0 > 0)
            {
              if(degree_0.num_reencoded == 0)
                El::Output("encodingPoints: ", degree_0.num_degree_0,
                           " blocks of degree 0 and no re-encoded block: "
                           "the degree-0 blocks keep their scale");
              else
                El::Output(
                  "encodingPoints: ", degree_0.num_degree_0,
                  " blocks of degree 0 brought to the median scale of the ",
                  degree_0.num_reencoded,
                  " re-encoded blocks (largest |entry| of B and c 10^",
                  degree_0.median_log2 * std::log10(2.0), "): ",
                  degree_0.num_scaled, " multiplied by 2^e, e from ",
                  degree_0.min_exponent, " to ", degree_0.max_exponent);
            }

          // SDPB's start scale per block (encoding_start_scale.cxx),
          // from the rows at the working precision, after the degree-0
          // blocks' scaling
          const auto start_scale
            = stream ? reduce_start_scale(stream_start_scale)
                     : encoding_start_scale(sdp.dual_constraint_groups,
                                            sdp.num_blocks);
          sdp.initial_scale_log2 = start_scale.log2_factor;
          // a reused block (--reuseSdp, --encodingPoints file) is not
          // in the groups: it keeps the start scale the old SDP wrote for it
          if(reuse.has_value())
            for(size_t b = 0; b < sdp.initial_scale_log2.size()
                              && b < reuse->new_to_old.size();
                ++b)
              if(const auto old = reuse->new_to_old.at(b); old.has_value())
                {
                  ASSERT(old.value() < reuse->old_initial_scale_log2.size(),
                         "--reuseSdp: the old SDP's control.json has no "
                         "initial_scale_log2 for block ",
                         old.value());
                  sdp.initial_scale_log2.at(b)
                    = reuse->old_initial_scale_log2.at(old.value());
                }
          if(El::mpi::Rank() == 0
             && parameters.verbosity >= Verbosity::regular)
            El::Output(
              "Start scale: the two-set encoding moved the blocks' row scale "
              "by 10^",
              -start_scale.max_log10, " to 10^", -start_scale.min_log10,
              " (median 10^", -start_scale.median_log10,
              "); on objectives b != 0 SDPB starts block b at "
              "X = Omega_p 2^e_b, Y = Omega_d 2^-e_b (control.json "
              "initial_scale_log2)");

          // Write at --precision (binary blocks must have SDPB's precision).
          // El's global precision can be set only once, so each written
          // number is truncated in place and the block files carry
          // --precision.
          const mp_bitcnt_t precision = parameters.precision;
          set_block_data_output_precision(precision);
          truncate_precision(sdp.objective_const, precision);
          truncate_precision(sdp.dual_objective_b, precision);
          if(sdp.normalization.has_value())
            truncate_precision(sdp.normalization.value(), precision);
          for(auto &group : sdp.dual_constraint_groups)
            {
              truncate_precision(group.constraint_matrix, precision);
              truncate_precision(group.constraint_constants, precision);
              for(auto &basis : group.bilinear_bases)
                truncate_precision(basis, precision);
            }
          for(auto &matrix : pmp.matrices)
            {
              truncate_precision(matrix.sample_points, precision);
              truncate_precision(matrix.sample_scalings, precision);
              truncate_precision(matrix.reduced_sample_scalings, precision);
              truncate_precision(matrix.encoding_points, precision);
              truncate_precision(matrix.encoding_scalings, precision);
            }
        }
      if(parameters.num_nodes_at_infinity > 0)
        {
          double digits_lost = stream_infinity_digits_lost;
          for(const auto &group : sdp.dual_constraint_groups)
            digits_lost
              = std::max(digits_lost, group.nodes_at_infinity_digits_lost);
          digits_lost = El::mpi::AllReduce(digits_lost, El::mpi::MAX,
                                           El::mpi::COMM_WORLD);
          // The moved rows are sums of the other rows (rounded to the
          // working precision) with large weights: cancelling digits_lost
          // digits leaves about working_digits - digits_lost of them.
          const double working_digits
            = parameters.precision * std::log10(2.0);
          if(El::mpi::Rank() == 0)
            {
              if(parameters.verbosity >= Verbosity::regular)
                El::Output("reducedPrefactorNodesAtInfinity=",
                           parameters.num_nodes_at_infinity, ": at most ",
                           digits_lost,
                           " decimal digits lost to cancellation (working "
                           "precision has ",
                           working_digits, ")");
              if(digits_lost > working_digits / 2)
                PRINT_WARNING(
                  "--reducedPrefactorNodesAtInfinity: ", digits_lost,
                  " of the working precision's ", working_digits,
                  " decimal digits lost to cancellation in the moved rows. "
                  "Use fewer nodes at infinity or a higher precision.");
            }
        }
      if(stream)
        {
          Scoped_Timer write_timer(timers, "write_sdp");
          writer->finish(sdp, stream_pvm_infos, parameters.verbosity);
        }
      else
        write_sdp(parameters.output_path, sdp, pmp, parameters.output_format,
                  parameters.zip, timers, parameters.verbosity,
                  reuse.has_value() ? &reuse.value() : nullptr);
      if(parameters.verbosity >= Verbosity::regular && El::mpi::Rank() == 0)
        {
          El::Output("Processed ", sdp.num_blocks, " SDP blocks in ",
                     (double)timer.timer().elapsed_milliseconds() / 1000,
                     " seconds, output: ", parameters.output_path.string());
        }

      if(parameters.verbosity >= Verbosity::debug)
        {
          timers.write_profile(parameters.output_path.string()
                               + ".profiling/profiling."
                               + std::to_string(El::mpi::Rank()));
        }
    }
  catch(std::exception &e)
    {
      std::cerr << "Error: " << e.what() << "\n" << std::flush;
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
  catch(...)
    {
      std::cerr << "Unknown Error\n" << std::flush;
      El::mpi::Abort(El::mpi::COMM_WORLD, 1);
    }
}
