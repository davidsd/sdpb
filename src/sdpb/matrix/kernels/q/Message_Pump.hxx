// Messages between processes while many threads compute. One thread runs the
// pump and is the only one that calls MPI. The others hand it messages to
// send.
#pragma once

#include "sdpb/matrix/kernels/Memory_Pool.hxx"
#include "sdpb/matrix/kernels/q/Process_Sum.hxx"
#include "sdpb/matrix/kernels/Threads.hxx"
#include "sdpb/sdpb_util/assert.hxx"

#include <mpi.h>

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <thread>

#include <cstddef>
#include <functional>
#include <mutex>
#include <vector>

namespace Sdpb::kernels
{
class Message_Pump
{
public:
  // Called by the pump's thread when a message has arrived or has left
  using Callback = std::function<void()>;

  explicit Message_Pump(MPI_Comm communicator) : communicator(communicator)
  {
    void *value;
    int is_set;
    // MPI guarantees this attribute on COMM_WORLD only.
    MPI_Comm_get_attr(MPI_COMM_WORLD, MPI_TAG_UB, &value, &is_set);
    if(is_set)
      largest_tag = *static_cast<int *>(value);
  }
  Message_Pump(const Message_Pump &) = delete;
  Message_Pump &operator=(const Message_Pump &) = delete;

  // Any thread. The buffer must stay as it is until the callback.
  void send(const int receiver, const int tag, const void *data,
            const size_t bytes, Callback on_sent)
  {
    add({Operation::send, receiver, tag, const_cast<void *>(data), bytes,
         std::move(on_sent)});
  }
  void receive(const int sender, const int tag, void *data, const size_t bytes,
               Callback on_arrival)
  {
    add({Operation::receive, sender, tag, data, bytes, std::move(on_arrival)});
  }

  // Collective over the participating processes. A worker may wait for
  // any other worker's result, so a failed task must also stop the waiters.
  // Give MPI its own thread: a task scheduler need not run two tasks
  // concurrently. The other threads never call MPI, even on failure.
  template <class Finished, class Work>
  void run_with_workers(const Finished &finished, const Work &work)
  {
    int ranks;
    MPI_Comm_size(communicator, &ranks);
    std::atomic<bool> cancelled{false};
    const auto done = [&] { return cancelled || finished(); };
    // With a single processor, the worker and the MPI thread take turns
    const int workers = std::max(1, num_threads() - (ranks > 1));

    std::thread messages;
    if(ranks > 1)
      messages = std::thread([&] {
        try
          {
            run(finished, cancelled);
          }
        catch(...)
          {
            abort_with_current_error();
          }
      });
    try
      {
        parallel_for(size_t(workers), [&](const size_t) {
          try
            {
              work(done);
            }
          catch(...)
            {
              cancelled = true;
              throw;
            }
        });
      }
    catch(...)
      {
        // The pump may still own live requests. End all processes before
        // releasing any buffers, after the last MPI call has returned.
        cancelled = true;
        if(messages.joinable())
          {
            messages.join();
            abort_with_current_error();
          }
        throw;
      }
    if(messages.joinable())
      {
        messages.join();
        Memory_Pool::instance().exclude_areas_from_fork();
      }
  }

private:
  [[noreturn]] void abort_with_current_error() const noexcept
  {
    try
      {
        throw;
      }
    catch(const std::exception &error)
      {
        std::fprintf(stderr, "Q worker failed: %s\n", error.what());
      }
    catch(...)
      {
        std::fputs("Q worker failed with an unknown exception\n", stderr);
      }
    MPI_Abort(communicator, EXIT_FAILURE);
    std::abort();
  }

  // Moves messages until finished() holds and none is left. MPI must have been
  // started with MPI_THREAD_SERIALIZED or more, unless this is the main
  // thread.
  template <class Finished>
  void run(const Finished &finished, const std::atomic<bool> &cancelled)
  {
    std::vector<Order> starting;
    std::vector<int> completed;
    std::vector<MPI_Status> statuses;
    while(!cancelled)
      {
        // finished() first: orders placed before it became true are then seen
        // below
        const bool last = finished();
        {
          const std::lock_guard<std::mutex> lock(mutex);
          starting.swap(waiting);
        }
        for(auto &order : starting)
          start(std::move(order));
        const bool idle = starting.empty();
        starting.clear();
        if(requests.empty())
          {
            if(last && idle)
              return;
            continue;
          }
        completed.resize(requests.size());
        statuses.resize(requests.size());
        int count;
        MPI_Testsome(mpi_count(requests.size()), requests.data(), &count,
                     completed.data(), statuses.data());
        if(count > 0)
          finish(completed, count);
      }
  }

  enum class Operation
  {
    send,
    receive
  };
  struct Order
  {
    Operation operation;
    int partner, tag;
    void *data;
    size_t bytes;
    Callback callback;
  };

  void add(Order &&order)
  {
    const std::lock_guard<std::mutex> lock(mutex);
    waiting.push_back(std::move(order));
  }
  void start(Order &&order)
  {
    // in units of 8 bytes, since MPI counts with an int
    SDPB_ASSERT(order.bytes % sizeof(double) == 0
                  && order.bytes / sizeof(double) <= size_t(1) << 30,
                "A message of ", order.bytes, " bytes");
    SDPB_ASSERT(order.tag >= 0 && order.tag <= largest_tag,
                "This MPI has too few tags for a problem of this size");
    const int count = int(order.bytes / sizeof(double));
    MPI_Request request;
    if(order.operation == Operation::send)
      MPI_Isend(order.data, count, MPI_UINT64_T, order.partner, order.tag,
                communicator, &request);
    else
      MPI_Irecv(order.data, count, MPI_UINT64_T, order.partner, order.tag,
                communicator, &request);
    requests.push_back(request);
    callbacks.push_back(std::move(order.callback));
  }
  void finish(const std::vector<int> &completed, const int count)
  {
    for(int c = 0; c < count; ++c)
      if(callbacks[completed[c]])
        callbacks[completed[c]]();
    size_t kept = 0;
    for(size_t r = 0; r < requests.size(); ++r)
      if(requests[r] != MPI_REQUEST_NULL)
        {
          if(kept != r)
            {
              requests[kept] = requests[r];
              callbacks[kept] = std::move(callbacks[r]);
            }
          ++kept;
        }
    requests.resize(kept);
    callbacks.resize(kept);
  }

  MPI_Comm communicator;
  int largest_tag = 32767; // what every MPI has
  std::mutex mutex;
  std::vector<Order> waiting; // guarded by mutex
  // the pump's thread only
  std::vector<MPI_Request> requests;
  std::vector<Callback> callbacks;
};
}
