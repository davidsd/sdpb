#pragma once

#include "sdpb_util/assert.hxx"
#include "sdpb_util/Verbosity.hxx"

#include <cstring>
#include <filesystem>
#include <boost/property_tree/json_parser.hpp>

// Helper functions to load binary data into DistMatrix etc.

// A binary checkpoint holds each BigFloat as El's fixed-width
// record at the precision it was written at: int _mp_size, mp_exp_t _mp_exp,
// and gmp::num_limbs limbs, num_limbs = (max(bits, 53) + 2 * 64 - 1) / 64 + 1
// (El::gmp::SetPrecision). The writer's precision is in checkpoint.json
// ("precision" in its options). A file written at another precision than the
// process's is read record by record at its own width, and each value is
// rounded to the process's precision by mpf_set; reading it at the process's
// width misread every record (a 512-bit state at 384 bits segfaulted). The
// same-precision path is unchanged.
inline size_t binary_checkpoint_num_limbs(const int64_t bits)
{
  const int64_t b = std::max<int64_t>(bits, 53);
  return size_t((b + 2 * GMP_NUMB_BITS - 1) / GMP_NUMB_BITS + 1);
}

// file_limbs: the limbs per value in the file (0: the process's, El's own
// Deserialize)
inline void read_local_binary_matrix(El::AbstractDistMatrix<El::BigFloat> &m,
                                     std::ifstream &checkpoint_stream,
                                     std::vector<uint8_t> &buffer,
                                     const size_t file_limbs = 0)
{
  int64_t local_height, local_width;
  checkpoint_stream.read(reinterpret_cast<char *>(&local_height),
                         sizeof(int64_t));
  checkpoint_stream.read(reinterpret_cast<char *>(&local_width),
                         sizeof(int64_t));

  ASSERT(checkpoint_stream.good(),
         "Corrupted binary checkpoint file.  For block with ", "global size (",
         m.Height(), ",", m.Width(), ") and local dimensions (",
         m.LocalHeight(), ",", m.LocalWidth(),
         "), error when reading height and width");

  ASSERT(local_height == m.LocalHeight() && local_width == m.LocalWidth(),
         "Incompatible binary checkpoint file.  For block with ",
         "global size (", m.Height(), ",", m.Width(),
         "), expected local dimensions (", m.LocalHeight(), ",",
         m.LocalWidth(), "), but found (", local_height, ",", local_width,
         ")");

  if(file_limbs != 0 && file_limbs != El::gmp::num_limbs)
    {
      const size_t record
        = sizeof(int) + sizeof(mp_exp_t) + file_limbs * sizeof(mp_limb_t);
      buffer.resize(record);
      // a value at the file's precision: file_limbs limbs allocated
      mpf_class storage(0, mp_bitcnt_t((file_limbs - 1) * GMP_NUMB_BITS
                                    - 2 * GMP_NUMB_BITS + 1));
      mpf_ptr value = storage.get_mpf_t();
      ASSERT(size_t(value->_mp_prec) + 1 <= file_limbs,
             "binary checkpoint: a value at the file's precision needs ",
             value->_mp_prec + 1, " limbs, the record has ", file_limbs);
      for(int64_t row = 0; row < local_height; ++row)
        for(int64_t column = 0; column < local_width; ++column)
          {
            checkpoint_stream.read(reinterpret_cast<char *>(buffer.data()),
                                   std::streamsize(record));
            ASSERT(checkpoint_stream.good(),
                   "Corrupted binary checkpoint file. For block with ",
                   "global size (", m.Height(), ",", m.Width(),
                   ") and local dimensions (", m.LocalHeight(), ",",
                   m.LocalWidth(), "), error when reading element (", row,
                   ",", column, ") at ", file_limbs, " limbs a value");
            int size;
            mp_exp_t exp;
            std::memcpy(&size, buffer.data(), sizeof(int));
            std::memcpy(&exp, buffer.data() + sizeof(int), sizeof(mp_exp_t));
            const size_t used = size_t(std::abs(int64_t(size)));
            ASSERT(used <= size_t(value->_mp_prec) + 1,
                   "Corrupted binary checkpoint file: a value of ", used,
                   " limbs in a record of ", file_limbs);
            value->_mp_size = size;
            value->_mp_exp = exp;
            std::memcpy(value->_mp_d,
                        buffer.data() + sizeof(int) + sizeof(mp_exp_t),
                        used * sizeof(mp_limb_t));
            mpf_set(m.Matrix().Ref(row, column).gmp_float.get_mpf_t(),
                    value);
          }
      return;
    }
  for(int64_t row = 0; row < local_height; ++row)
    for(int64_t column = 0; column < local_width; ++column)
      {
        auto &elt = m.Matrix().Ref(row, column);
        buffer.resize(elt.SerializedSize());
        checkpoint_stream.read(reinterpret_cast<char *>(buffer.data()),
                               std::streamsize(buffer.size()));
        ASSERT(checkpoint_stream.good(),
               "Corrupted binary checkpoint file. For block with ",
               "global size (", m.Height(), ",", m.Width(),
               ") and local dimensions (", m.LocalHeight(), ",",
               m.LocalWidth(), "), error when reading element (", row, ",",
               column, ")");
        elt.Deserialize(buffer.data());
      }
}

inline void read_local_binary_matrix(El::AbstractDistMatrix<El::BigFloat> &m,
                                     std::ifstream &checkpoint_stream,
                                     const size_t file_limbs = 0)
{
  std::vector<uint8_t> buffer;
  read_local_binary_matrix(m, checkpoint_stream, buffer, file_limbs);
}

template <class TBlock_Matrix>
void read_local_binary_blocks(TBlock_Matrix &m,
                              std::ifstream &checkpoint_stream,
                              const size_t file_limbs = 0)
{
  std::vector<uint8_t> buffer;
  for(auto &block : m.blocks)
    read_local_binary_matrix(block, checkpoint_stream, buffer, file_limbs);
}

// Load binary checkpoint

template <class TSolver>
bool load_binary_checkpoint(const std::filesystem::path &checkpoint_directory,
                            const Verbosity &verbosity, TSolver &solver)
{
  namespace fs = std::filesystem;
  int64_t current_generation(-1), backup_generation(-1), file_bits(0);
  if(El::mpi::Rank() == 0)
    {
      fs::path metadata(checkpoint_directory / "checkpoint.json");
      if(exists(metadata))
        {
          boost::property_tree::ptree tree;
          boost::property_tree::read_json(metadata.string(), tree);
          // The precision the checkpoint was written at (absent in
          // checkpoints older than the options record: read as the process's)
          boost::optional<int64_t> bits(
            tree.get_optional<int64_t>("options.precision"));
          if(bits)
            file_bits = bits.value();
          boost::optional<int64_t> current(
            tree.get_optional<int64_t>("current"));
          if(current)
            {
              current_generation = current.value();
            }
          else
            {
              RUNTIME_ERROR("Invalid or missing element 'current' in ",
                            metadata);
            }
          boost::optional<int64_t> backup(
            tree.get_optional<int64_t>("backup"));
          if(backup)
            {
              backup_generation = backup.value();
            }
        }
    }

  // We cast to El::byte.  Trying to use El::mpi::Broadcast() directly
  // with an int64_t leads to weird memory errors.  Perhaps it calls
  // the Broadcast() with int32_t instead of int64_t?
  El::mpi::Broadcast(reinterpret_cast<El::byte *>(&current_generation),
                     sizeof(current_generation) / sizeof(El::byte), 0,
                     El::mpi::COMM_WORLD);
  El::mpi::Broadcast(reinterpret_cast<El::byte *>(&file_bits),
                     sizeof(file_bits) / sizeof(El::byte), 0,
                     El::mpi::COMM_WORLD);
  const size_t file_limbs
    = file_bits > 0 ? binary_checkpoint_num_limbs(file_bits) : 0;

  const auto get_checkpoint_path_for_rank
    = [&checkpoint_directory, &current_generation](const int mpi_rank) {
        const auto filename = current_generation == -1
                                ? "checkpoint." + std::to_string(mpi_rank)
                                : "checkpoint_"
                                    + std::to_string(current_generation) + "_"
                                    + std::to_string(mpi_rank);
        return checkpoint_directory / filename;
      };

  {
    // Check that all checkpoint files exist and there are no extra files.
    // all_files_exist = true if checkpoint files exist for all ranks=0..n-1
    // all_files_exist = false if no checkpoint files exist (for brevity, we check rank=0 only)
    // An error is thrown if there are extra files (we check for rank=n)
    El::byte all_files_exist = false;
    // Check only on rank=0 to avoid extra filesystem load.
    if(El::mpi::Rank() == 0)
      {
        // check rank=0
        const auto path_0 = get_checkpoint_path_for_rank(0);
        if(exists(path_0))
          {
            // check rank=1..n-1
            for(int rank = 1; rank < El::mpi::Size(); ++rank)
              {
                const auto curr_path = get_checkpoint_path_for_rank(rank);
                if(!exists(curr_path))
                  {
                    RUNTIME_ERROR("Cannot find checkpoint file for MPI rank=",
                                  rank, ": ", curr_path);
                  }
              }
            all_files_exist = true;

            // Check rank=n (should not exist)
            const auto out_of_bound_path
              = get_checkpoint_path_for_rank(El::mpi::Size());
            if(exists(out_of_bound_path))
              {
                RUNTIME_ERROR(
                  "Checkpoint should contain only files for MPI ranks from 0 "
                  "to ",
                  El::mpi::Size() - 1,
                  ", but found unexpected checkpoint file: ",
                  out_of_bound_path);
              }
          }

        if(!all_files_exist && current_generation != -1)
          {
            // Checkpoint should exist in this case
            RUNTIME_ERROR("Cannot find checkpoint file: ", path_0);
          }
      }
    El::mpi::Broadcast(all_files_exist, 0, El::mpi::COMM_WORLD);
    if(!all_files_exist && current_generation == -1)
      return false;
  }

  const fs::path checkpoint_file_path
    = get_checkpoint_path_for_rank(El::mpi::Rank());

  // Update generations
  if(current_generation != -1)
    {
      solver.current_generation = current_generation;
      // See note above about Broadcast()
      El::mpi::Broadcast(reinterpret_cast<El::byte *>(&backup_generation),
                         sizeof(current_generation) / sizeof(El::byte), 0,
                         El::mpi::COMM_WORLD);
    }
  else
    {
      current_generation = 0;
    }

  try
    {
      std::ifstream checkpoint_stream(checkpoint_file_path);
      ASSERT(checkpoint_stream.good(), "Cannot open ", checkpoint_file_path);
      if(verbosity >= Verbosity::regular && El::mpi::Rank() == 0)
        {
          El::Output("Loading binary checkpoint from : ",
                     checkpoint_directory);
          if(file_limbs != 0 && file_limbs != El::gmp::num_limbs)
            El::Output("  written at ", file_bits,
                       " bits: each value rounded to ", El::gmp::Precision(),
                       " bits");
        }
      load_local_binary_data(solver, checkpoint_stream, file_limbs);
    }
  catch(std::exception &e)
    {
      RUNTIME_ERROR("Failed to read checkpoint from binary file ",
                    checkpoint_file_path, "\n  ", e.what());
    }
  solver.current_generation = current_generation;
  if(backup_generation != -1)
    {
      solver.backup_generation = backup_generation;
    }
  return true;
}
