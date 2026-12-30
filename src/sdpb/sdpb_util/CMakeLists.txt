# Installed headers: Environment.hxx, Timers/Timers.hxx and the headers they include
sdpb_installed_headers(
  BigFloat.hxx
  Boost_Float.hxx
  BuildString.hxx
  Damped_Rational.hxx
  Environment.hxx
  Simple_Matrix.hxx
  Timers/Timer.hxx
  Timers/Timers.hxx
  Verbosity.hxx
  assert.hxx
  boost_serialization.hxx
  mpi.hxx
  mpi_count.hxx
  ostream/ostream_vector.hxx)

target_sources(sdpb_lib PRIVATE
  Archive_Reader.cxx
  Boost_Float.cxx
  Cgroup_Memory.cxx
  Line_Input.cxx
  Environment.cxx
  Higher_Precision_Needed.cxx
  Problem_Record.cxx
  memory_estimates.cxx
  Memory_Tracker.cxx
  Proc_Meminfo.cxx
  share_processors.cxx
  block_mapping/Abstract_Block_Info.cxx
  Timers/Scoped_Timer.cxx
  Timers/Timer.cxx
  Timers/Timers.cxx)
