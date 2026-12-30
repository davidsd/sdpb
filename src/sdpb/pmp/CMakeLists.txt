# Installed headers: Polynomial_Matrix_Program.hxx and the headers it includes
sdpb_installed_headers(
  Polynomial.hxx
  Polynomial_Matrix_Program.hxx
  Polynomial_Vector_Matrix.hxx)

target_sources(sdpb_lib PRIVATE
  Polynomial_Vector_Matrix.cxx
  convert/encoding_points.cxx
  convert/sample_points.cxx
  convert/sample_scalings.cxx
  convert/bilinear_basis/bilinear_basis.cxx)
