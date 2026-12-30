#include "convert_blocks.hxx"
#include "sdpb/sdpb_util/mpi.hxx"

#include "sampling_teams.hxx"
#include "../Dual_Constraint_Group/sample_constraints.hxx"
#include "sdpb/sdpb_util/assert.hxx"
#include "sdpb/sdpb_util/block_mapping/MPI_Comm_Wrapper.hxx"
#include "sdpb/sdpb_util/block_mapping/MPI_Group_Wrapper.hxx"

#include <algorithm>
#include <string>

namespace Sdpb
{
bool is_nontrivial(const std::optional<std::vector<BigFloat>> &normalization)
{
  if(!normalization.has_value())
    return false;
  for(size_t i = 0; i < normalization->size(); ++i)
    if(normalization->at(i) != BigFloat(i == 0 ? 1 : 0))
      return true;
  return false;
}

namespace
{
// The ranks that sample each matrix of the group together, its owner first.
//
// The cost of a matrix: Horner's rule at P points takes about P^2 operations
// for a polynomial of full degree, and the number of components is the same
// for all matrices. A matrix given by its values is only scaled, which its
// owner does alone.
std::vector<std::vector<int>>
assign_sampling_ranks(const Polynomial_Matrix_Program &pmp,
                      const mpi::Comm &comm)
{
  std::vector<size_t> costs(pmp.group_matrices.size());
  auto matrix = pmp.matrices.begin();
  for(size_t i = 0; i < costs.size(); ++i)
    if(pmp.group_matrices[i].second == comm.Rank())
      {
        const auto &m = *matrix++;
        const size_t dim = m.polynomials.Height();
        const size_t num_points = m.sample_points.size();
        if(!m.is_sampled())
          costs[i] = dim * (dim + 1) / 2 * num_points * num_points;
      }
  if(costs.empty())
    return {};
  mpi::AllReduce(costs.data(), costs.size(), mpi::SUM, comm);
  return sampling_teams(comm.Size(), pmp.group_matrices, costs);
}

// The communicator of a team of several ranks of comm, in the team's order.
// Collective over the team only.
void create_team_comm(const mpi::Comm &comm, const std::vector<int> &team,
                      MPI_Comm_Wrapper &result)
{
  MPI_Group_Wrapper all, members;
  MPI_Comm_group(comm.comm, &all.value.group);
  MPI_Group_incl(all.value.group, static_cast<int>(team.size()), team.data(),
                 &members.value.group);
  const int status = MPI_Comm_create_group(comm.comm, members.value.group, 0,
                                           &result.value.comm);
  SDPB_ASSERT_EQUAL(status, MPI_SUCCESS);
}
}

void convert_blocks(const Polynomial_Matrix_Program &pmp,
                    const std::vector<BigFloat> *normalization,
                    const size_t num_threads, Timers &timers,
                    const Block_Sink &sink,
                    const std::function<bool()> &read_more)
{
  Scoped_Timer timer(timers, "convert");
  const auto convert = [&](const size_t i, const mpi::Comm &sampling_comm) {
    const size_t block_index = pmp.matrix_index_local_to_global.at(i);
    Scoped_Timer block_timer(timers, "block_" + std::to_string(block_index));
    sink(i, Dual_Constraint_Group(block_index, pmp.matrices.at(i),
                                  normalization, sampling_comm, num_threads));
  };

  const mpi::Comm comm
    = pmp.group_comm == nullptr ? mpi::COMM_SELF : pmp.group_comm->value;
  if(comm.Size() == 1)
    {
      Scoped_Timer matrices_timer(timers, "matrices");
      size_t next = 0;
      do
        {
          while(next < pmp.matrices.size())
            convert(next++, mpi::COMM_SELF);
      } while(read_more && read_more());
      return;
    }

  // Every rank goes through the group's matrices in the same order, and
  // waits only for the teams it is in
  const auto teams = assign_sampling_ranks(pmp, comm);
  Scoped_Timer matrices_timer(timers, "matrices");
  size_t next = 0;
  for(size_t i = 0; i < teams.size(); ++i)
    {
      const auto &team = teams[i];
      if(std::find(team.begin(), team.end(), comm.Rank()) == team.end())
        continue;
      const auto [block_index, owner] = pmp.group_matrices[i];
      MPI_Comm_Wrapper wrapper;
      if(team.size() > 1)
        create_team_comm(comm, team, wrapper);
      const auto team_comm = team.size() > 1 ? wrapper.value : mpi::COMM_SELF;
      if(owner == comm.Rank())
        {
          SDPB_ASSERT_EQUAL(pmp.matrix_index_local_to_global.at(next),
                            block_index);
          convert(next, team_comm);
          ++next;
        }
      else
        {
          Scoped_Timer block_timer(timers, "help_block_"
                                             + std::to_string(block_index));
          help_sample_constraints(team_comm, 0);
        }
    }
  SDPB_ASSERT_EQUAL(next, pmp.matrices.size());
}
}
