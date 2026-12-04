add_library(pmp2sdp_lib STATIC
  Dual_Constraint_Group/Dual_Constraint_Group.cxx
  Dual_Constraint_Group/sample_bilinear_basis.cxx
  Dual_Constraint_Group/two_set_encoding.cxx
  Dual_Constraint_Group/scale_degree_0_blocks.cxx
  Dual_Constraint_Group/encoding_start_scale.cxx
  Dual_Constraint_Group/nodes_at_infinity.cxx
  Output_SDP/Output_SDP.cxx
  write_block_data.cxx
  write_block_info_json.cxx
  write_objectives_json.cxx
  write_normalization_json.cxx
  write_sdp.cxx
  write_control_json.cxx
  Reuse_SDP.cxx
  Archive_Writer.cxx
  Archive_Entry.cxx)
target_link_libraries(pmp2sdp_lib PUBLIC sdpb_util pmp)

add_executable(pmp2sdp
  main.cxx
  apply_encoding_points.cxx
  Pmp2sdp_Parameters/Pmp2sdp_Parameters.cxx)
target_link_libraries(pmp2sdp PRIVATE pmp_read)

# sdp_reencode: re-encode a written SDP at new points, carrying an iterate
add_executable(sdp_reencode reencode/sdp_reencode.cxx)
target_link_libraries(sdp_reencode PRIVATE pmp2sdp_lib sdp_solve)
