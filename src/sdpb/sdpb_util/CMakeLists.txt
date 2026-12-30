# Installed headers: Environment.hxx, Timers/Timers.hxx and the headers they include
sdpb_installed_headers(
  Boost_Float.hxx
  Damped_Rational.hxx
  Environment.hxx
  Simple_Matrix.hxx
  Timers/Timer.hxx
  Timers/Timers.hxx
  Verbosity.hxx
  assert.hxx
  boost_serialization.hxx
  ostream/ostream_vector.hxx)

target_sources(sdpb_lib PRIVATE
  Archive_Reader.cxx
  Boost_Float.cxx
  Cgroup_Memory.cxx
  copy_matrix.cxx
  Environment.cxx
  memory_estimates.cxx
  Memory_Tracker.cxx
  Mesh.cxx
  Proc_Meminfo.cxx
  bigint_shared_memory/blas_jobs/Blas_Job_Cost.cxx
  bigint_shared_memory/fmpz/Fmpz_BigInt.cxx
  bigint_shared_memory/fmpz/Fmpz_Matrix.cxx
  bigint_shared_memory/fmpz/Fmpz_Comb.cxx
  bigint_shared_memory/fmpz/residues.cxx
  block_mapping/Abstract_Block_Info.cxx
  block_mapping/Block_Mapping.cxx
  Timers/Scoped_Timer.cxx
  Timers/Timer.cxx
  Timers/Timers.cxx)
