# Installed headers: pmp2sdp.hxx, Output_SDP/Output_SDP.hxx, write_sdp.hxx and the headers they
# include
sdpb_installed_headers(
  Block_File_Format.hxx
  Dual_Constraint_Group.hxx
  Dual_Constraint_Group/Constraint_Matrix.hxx
  Output_SDP/Output_SDP.hxx
  Pmp2sdp_Parameters.hxx
  pmp2sdp.hxx
  write_sdp.hxx)

target_sources(sdpb_lib PRIVATE
  Archive_Entry.cxx
  Archive_Writer.cxx
  Dual_Constraint_Group/Constraint_Matrix.cxx
  Dual_Constraint_Group/Dual_Constraint_Group.cxx
  Dual_Constraint_Group/Normalized_Polynomials.cxx
  Dual_Constraint_Group/sample_bilinear_basis.cxx
  Dual_Constraint_Group/sample_constraints.cxx
  Matrix_Sizes.cxx
  Output_SDP/Output_SDP.cxx
  Output_SDP/convert_blocks.cxx
  Pmp2sdp_Parameters.cxx
  SDP_Block_Writer.cxx
  SDP_Files.cxx
  output_paths.cxx
  pmp2sdp.cxx
  write_block_data.cxx
  write_block_info_json.cxx
  write_control_json.cxx
  write_normalization_json.cxx
  write_objectives_json.cxx
  write_pmp_info_json.cxx
  write_sdp.cxx
  write_to_zip.cxx)
