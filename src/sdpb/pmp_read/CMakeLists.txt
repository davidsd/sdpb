# Installed headers: PMP_Source.hxx, pmp_read.hxx and the headers they include
sdpb_installed_headers(
  PMP_Source.hxx
  pmp_read.hxx)

target_sources(sdpb_lib PRIVATE
  collect_files_expanding_nsv.cxx
  collect_files_on_all_ranks.cxx
  File_PMP_Source.cxx
  read_nsv_file_list.cxx
  read_polynomial_matrix_program.cxx
  read_cbor.cxx
  read_json/read_json.cxx
  read_json/Json_PMP_Parser.cxx
  read_mathematica/read_mathematica.cxx
  read_mathematica/parse_SDP/parse_SDP.cxx
  read_mathematica/parse_SDP/parse_matrices.cxx
  read_mathematica/parse_SDP/parse_number.cxx
  read_mathematica/parse_SDP/parse_polynomial.cxx
  read_mathematica/parse_SDP/parse_matrix/parse_matrix.cxx
  read_mathematica/parse_SDP/parse_matrix/parse_damped_rational.cxx
  read_xml/read_xml.cxx
  read_xml/Xml_Parser/on_start_element.cxx
  read_xml/Xml_Parser/on_end_element.cxx
  read_xml/Xml_Parser/on_characters.cxx)
