# Installed headers: pmp2sdp.hxx, Output_SDP/Output_SDP.hxx, write_sdp.hxx and the headers they
# include
sdpb_installed_headers(
  Block_File_Format.hxx
  Dual_Constraint_Group.hxx
  Output_SDP/Output_SDP.hxx
  Pmp2sdp_Parameters.hxx
  pmp2sdp.hxx
  write_sdp.hxx)

target_sources(sdpb_lib PRIVATE
  Dual_Constraint_Group/Dual_Constraint_Group.cxx
  Dual_Constraint_Group/sample_bilinear_basis.cxx
  Output_SDP/Output_SDP.cxx
  write_block_data.cxx
  write_block_info_json.cxx
  write_objectives_json.cxx
  write_normalization_json.cxx
  Matrix_Sizes.cxx
  write_to_zip.cxx
  SDP_Files.cxx
  write_sdp.cxx
  write_control_json.cxx
  Archive_Writer.cxx
  Archive_Entry.cxx
  Pmp2sdp_Parameters.cxx
  output_paths.cxx
  pmp2sdp.cxx)
