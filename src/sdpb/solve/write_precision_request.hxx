#pragma once

#include "save_solution.hxx"
#include "sdpb/sdp_solve/SDP_Solver/retire_text_state.hxx"
#include "sdpb/sdp_solve/SDP_Solver/checkpoint_metadata.hxx"
#include "sdpb/sdpb_util/Higher_Precision_Needed.hxx"
#include "sdpb/sdpb_util/json/Json_Writer.hxx"
#include "sdpb/sdpb_util/json/read_json_document.hxx"
#include "sdpb/sdpb_util/rethrow_on_all_processes.hxx"

namespace Sdpb
{
// Rank zero. A checkpoint may be a dedicated subdirectory of the
// output. The reverse would let solution files overwrite a restart.
inline void check_solver_directories(const SDPB_Parameters &parameters)
{
  namespace fs = std::filesystem;
  const auto canonical_path = [](const fs::path &path) {
    if(path.empty())
      return path;
    auto result = fs::weakly_canonical(fs::absolute(path));
    if(!result.has_filename() && result != result.root_path())
      result = result.parent_path();
    return result;
  };
  const auto out = canonical_path(parameters.out_directory);
  const auto start = canonical_path(parameters.solver.checkpoint_in);
  const auto ck = canonical_path(parameters.solver.checkpoint_out);
  const auto inside = [](const fs::path &child, const fs::path &parent) {
    if(parent.empty() || child.empty())
      return false;
    const auto relative = child.lexically_relative(parent);
    return !relative.empty() && *relative.begin() != "..";
  };
  SDPB_ASSERT(
    !inside(out, ck) && !inside(out, start),
    "Choose an output directory outside the checkpoint and start: ", out);
  if(ck.empty())
    {
      SDPB_ASSERT(!inside(start, out),
                  "Move the start outside the output directory: ", start);
      return;
    }
  // The iteration log and spectrum data move together on output reuse.
  // A checkpoint there would move after loading and before saving.
  if(!out.empty())
    for(const auto *name : {"iterations.json", "c_minus_By"})
      SDPB_ASSERT(!inside(ck, canonical_path(out / name)),
                  "Keep the checkpoint separate from ", out / name);
  const auto retry = ck / "higher_precision";
  SDPB_ASSERT(!exists(symlink_status(retry))
                || is_directory(symlink_status(retry)),
              "Expected a real retry directory at ", retry);
  const auto iterate = retry / "iterate";
  if(start != ck && start != iterate)
    SDPB_ASSERT(
      !inside(ck, start) && (!inside(start, out) || inside(start, ck))
        && !inside(start, retry) && !inside(start, ck / "home")
        && !inside(start, ck / "home.new"),
      "Use a separate start or the checkpoint's retry iterate: ", start);
}

inline void restore_interrupted_retry(const std::filesystem::path &retry)
{
  const auto iterate = retry / "iterate";
  // Killed between moving the old text input and installing the new
  // one. Restore the input before loading it. Keep the staged copy too.
  const auto previous = retry / "iterate.old";
  const auto staged = retry / "iterate.new";
  if(!exists(symlink_status(iterate)) && is_directory(symlink_status(previous))
     && is_regular_file(symlink_status(previous / "y.txt"))
     && is_regular_file(symlink_status(retry / "request.json.tmp")))
    {
      if(is_directory(symlink_status(staged)))
        rename(staged, unused_checkpoint_path(staged));
      rename(previous, iterate);
    }
}

// Rank zero. A complete successor can already be visible when the
// process dies before retiring the request for its predecessor.
inline bool check_retry_input(const Solver_Parameters &parameters,
                              const SDP_Solver &solver)
{
  const auto &checkpoint = parameters.checkpoint_out;
  if(checkpoint.empty())
    return false;
  const auto dir = checkpoint / "higher_precision";
  const auto published = dir / "iterate";
  const auto request = dir / "request.json";
  const bool text = !solver.loaded_text_state.empty()
                    && is_directory(symlink_status(published))
                    && equivalent(solver.loaded_text_state, published);
  if(!exists(symlink_status(request)))
    return text;

  SDPB_ASSERT(is_regular_file(symlink_status(request))
                && is_directory(symlink_status(published)),
              "Expected a request and an iterate in ", dir);
  const auto record = read_json_document(request);
  SDPB_ASSERT(
    record.IsObject() && record.HasMember("iterate")
      && record["iterate"].IsString() && record.HasMember("precision")
      && record["precision"].IsUint64() && record.HasMember("reason")
      && record["reason"].IsString()
      && equivalent(std::filesystem::path(record["iterate"].GetString()),
                    published),
    "Unrecognized precision request ", request);
  const bool binary
    = solver.loaded_binary_generation
      && equivalent(parameters.checkpoint_in, checkpoint)
      && record.HasMember("generation") && record["generation"].IsInt64()
      && record["generation"].GetInt64() > 0
      && record["generation"].GetInt64() <= *solver.loaded_binary_generation;
  SDPB_ASSERT(text || binary,
              "Refusing to replace an unused precision request ", request,
              ". Restart from its iterate or use a fresh -c directory.");
  return true;
}

// Collective. The next process may have a different block distribution
// and precision. Publish the request only after every text file is closed.
inline void write_precision_request(const std::filesystem::path &checkpoint,
                                    const Block_Info &block_info,
                                    const SDP_Solver &solver, Timers &timers)
{
  const auto &failure = solver.precision_failure.value();
  if(checkpoint.empty())
    return;
  Scoped_Timer request_timer(timers, "write_precision_request");
  const auto dir = checkpoint / "higher_precision";
  // A periodic save before the last successful step is a different point.
  const auto generation = solver.checkpoint_is_current
                            ? read_checkpoint_metadata(checkpoint).current
                            : std::nullopt;
  const auto iterate = dir / "iterate.new";
  const auto published = dir / "iterate";
  const auto request = dir / "request.json";
  rethrow_on_all_processes("Preparing the precision retry", [&] {
    if(mpi::Rank() == 0)
      {
        const auto temporary = dir / "request.json.tmp";
        // A kill can leave an iterate before its request is published
        // or after the binary successor retires the request. Keep it
        // intact, including files that the user added.
        if(!solver.retry_pending_retirement
           && exists(symlink_status(published)))
          {
            SDPB_ASSERT((is_regular_file(symlink_status(temporary))
                         || solver.loaded_binary_generation)
                          && !exists(symlink_status(iterate))
                          && is_directory(symlink_status(published)),
                        "Refusing to replace an unused iterate ", published);
            rename(published, unused_checkpoint_path(published));
          }
        if(exists(symlink_status(temporary)))
          {
            SDPB_ASSERT(is_regular_file(symlink_status(temporary)),
                        "Move aside ", temporary);
            rename(temporary, unused_checkpoint_path(temporary));
          }
        SDPB_ASSERT(create_directories(iterate),
                    "Cannot stage the retry in an existing directory ",
                    iterate);
      }
  });
  begin_text_state(iterate);
  rethrow_on_all_processes("Saving the iterate for higher precision", [&] {
    if(mpi::Rank() == 0)
      write_text_block(solver.y, iterate / "y.txt");
    write_block_vector(solver.x, block_info.block_indices, iterate / "x_");
    write_paired_block_matrix(solver.X, block_info.block_indices,
                              iterate / "X_matrix_");
    write_paired_block_matrix(solver.Y, block_info.block_indices,
                              iterate / "Y_matrix_");
  });
  end_text_state(iterate, true, solver.problem);
  rethrow_on_all_processes("Publishing the precision retry", [&] {
    if(mpi::Rank() != 0)
      return;
    const auto temporary = dir / "request.json.tmp";
    std::ofstream stream(temporary);
    rapidjson::OStreamWrapper output(stream);
    Json_Writer writer(output);
    writer.StartObject();
    writer.Key("reason");
    writer.String(to_string(failure.reason).c_str());
    writer.Key("iteration");
    writer.Uint64(solver.current_iteration);
    if(failure.block)
      {
        writer.Key("block");
        writer.Uint64(*failure.block);
      }
    writer.Key("precision");
    writer.Uint64(gmp::Precision());
    if(generation)
      {
        writer.Key("generation");
        writer.Int64(*generation);
      }
    writer.Key("iterate");
    writer.String(absolute(published).string().c_str());
    writer.Key("detail");
    writer.String(failure.detail.c_str());
    writer.EndObject();
    stream << '\n';
    stream.close();
    SDPB_ASSERT(stream.good(), "Cannot write ", temporary);
    // Keep the last complete state recoverable even if the next rename
    // fails. Only the published request authorizes an automatic retry.
    const auto previous = dir / "iterate.old";
    if(solver.retry_pending_retirement)
      {
        if(exists(symlink_status(previous)))
          rename(previous, unused_checkpoint_path(previous));
        remove(request);
        rename(published, previous);
      }
    rename(iterate, published);
    rename(temporary, request);
    if(solver.retry_pending_retirement)
      retire_text_state(previous, block_info);
    Output("Higher precision needed at iteration ", solver.current_iteration,
           ": ", failure.detail);
  });
}
}
