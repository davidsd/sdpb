#pragma once

#include "write_vector.hxx"
#include "sdpb/pmp/PMP_Info.hxx"
#include "sdpb/sdpb_elemental/Boost_Float.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/json/Json_Writer.hxx"

#include <El.hpp>

#include <ostream>

namespace Sdpb
{
inline void write_pmp_info_json(std::ostream &output_stream,
                                const std::vector<PVM_Info> &pmp_info)
{
  SDPB_ASSERT_EQUAL(El::mpi::Rank(), 0);
  rapidjson::OStreamWrapper ows(output_stream);
  Json_Writer writer(ows);

  writer.StartArray();
  for(const auto &block : pmp_info)
    {
      block.validate(pmp_info.size());
      writer.StartObject();
      writer.Key("index");
      {
        writer.Int(block.block_index);
      }
      writer.Key("path");
      {
        writer.String(block.block_path.string().c_str());
      }
      if(!block.label.empty())
        {
          writer.Key("label");
          writer.String(block.label.c_str(), block.label.size());
        }
      writer.Key("dim");
      {
        writer.Uint64(block.dim);
      }
      writer.Key("prefactor");
      {
        writer.StartObject();
        writer.Key("constant");
        writer.BigFloat(block.prefactor.constant);
        writer.Key("base");
        writer.BigFloat(block.prefactor.base);
        writer.Key("poles");
        writer.BigFloatArray(block.prefactor.poles);
        writer.EndObject();
      }
      writer.Key("reducedPrefactor");
      {
        writer.StartObject();
        writer.Key("constant");
        writer.BigFloat(block.reduced_prefactor.constant);
        writer.Key("base");
        writer.BigFloat(block.reduced_prefactor.base);
        writer.Key("poles");
        writer.BigFloatArray(block.reduced_prefactor.poles);
        writer.EndObject();
      }
      writer.Key("samplePoints");
      writer.BigFloatArray(block.sample_points);
      writer.Key("sampleScalings");
      writer.BigFloatArray(block.sample_scalings);
      writer.Key("reducedSampleScalings");
      writer.BigFloatArray(block.reduced_sample_scalings);
      writer.EndObject();
    }

  writer.EndArray();
  SDPB_ASSERT(writer.IsComplete());
}

// Send from rank='from' to rank=0
inline void synchronize_pvm_info(PVM_Info &pvm_info, const int from)
{
  const int to = 0;

  const auto comm = El::mpi::COMM_WORLD;
  const int rank = comm.Rank();

  if(rank != to && rank != from)
    return;
  if(to == from)
    return;

  // block_index
  {
    if(rank == from)
      El::mpi::Send(pvm_info.block_index, to, comm);
    if(rank == to)
      pvm_info.block_index = El::mpi::Recv<int>(from, comm);
  }

  // block_path, label
  {
    auto block_path = pvm_info.block_path.string();
    for(auto *string_ptr : {&block_path, &pvm_info.label})
      {
        auto &string = *string_ptr;
        if(rank == from)
          {
            El::mpi::Send<size_t>(string.size(), to, comm);
            MPI_Send(string.data(), string.size(), MPI_CHAR, to, 0, comm.comm);
          }
        if(rank == to)
          {
            string.resize(El::mpi::Recv<size_t>(from, comm));
            MPI_Recv(string.data(), string.size(), MPI_CHAR, from, 0,
                     comm.comm, MPI_STATUS_IGNORE);
          }
      }
    if(rank == to)
      pvm_info.block_path = block_path;
  }

  // dim
  {
    if(rank == from)
      El::mpi::Send(pvm_info.dim, to, comm);
    if(rank == to)
      pvm_info.dim = El::mpi::Recv<size_t>(from, comm);
  }

  // prefactor, reduced_prefactor
  for(auto *damped_rational_ptr :
      {&pvm_info.prefactor, &pvm_info.reduced_prefactor})
    {
      auto &damped_rational = *damped_rational_ptr;
      if(rank == from)
        {
          El::mpi::Send(to_El_BigFloat(damped_rational.constant), to, comm);
          El::mpi::Send(to_El_BigFloat(damped_rational.base), to, comm);
          const auto poles = to_El_BigFloat_Vector(damped_rational.poles);
          El::mpi::Send<size_t>(poles.size(), to, comm);
          El::mpi::Send(poles.data(), poles.size(), to, comm);
        }
      if(rank == to)
        {
          damped_rational.constant
            = to_Boost_Float(El::mpi::Recv<El::BigFloat>(from, comm));
          damped_rational.base
            = to_Boost_Float(El::mpi::Recv<El::BigFloat>(from, comm));

          const size_t num_poles = El::mpi::Recv<size_t>(from, comm);
          std::vector<El::BigFloat> poles(num_poles);
          El::mpi::Recv(poles.data(), poles.size(), from, comm);
          damped_rational.poles = to_Boost_Float_Vector(poles);
        }
    }
  for(auto vec_ptr : {&pvm_info.sample_points, &pvm_info.sample_scalings,
                      &pvm_info.reduced_sample_scalings})
    {
      auto &vec = *vec_ptr;
      if(rank == from)
        {
          El::mpi::Send<size_t>(vec.size(), to, comm);
          El::mpi::Send(vec.data(), vec.size(), to, comm);
        }
      if(rank == to)
        {
          const size_t num_points = El::mpi::Recv<size_t>(from, comm);
          vec.resize(num_points);
          El::mpi::Recv(vec.data(), vec.size(), from, comm);
        }
    }
}

// Collect all block on rank=0
inline std::vector<PVM_Info>
synchronize_pmp_info_blocks(const PMP_Info &pmp_info)
{
  std::vector<PVM_Info> all_pvm_infos(pmp_info.num_blocks);

  // Fill all_pvm_infos with all local blocks
  for(size_t local_index = 0; local_index < pmp_info.blocks.size();
      ++local_index)
    {
      const int block_index = pmp_info.blocks.at(local_index).block_index;
      SDPB_ASSERT(block_index >= 0 && block_index < pmp_info.num_blocks,
             SDPB_DEBUG_STRING(block_index), SDPB_DEBUG_STRING(pmp_info.num_blocks));
      all_pvm_infos.at(block_index) = pmp_info.blocks.at(local_index);
    }

  // Synchronize owning ranks for each block
  const int rank = El::mpi::Rank();
  std::vector<int> block_ranks(pmp_info.num_blocks, -1);
  for(auto &block : pmp_info.blocks)
    {
      block_ranks.at(block.block_index) = rank;
    }
  El::mpi::AllReduce(block_ranks.data(), block_ranks.size(), El::mpi::MAX,
                     El::mpi::COMM_WORLD);

  // Send all blocks to rank=0
  for(size_t block_index = 0; block_index < pmp_info.num_blocks; ++block_index)
    {
      const int from = block_ranks.at(block_index);
      synchronize_pvm_info(all_pvm_infos.at(block_index), from);
    }
  return all_pvm_infos;
}
}
