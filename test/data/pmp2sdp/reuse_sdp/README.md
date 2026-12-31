Test data for `pmp2sdp --reuseSdp` (test/src/integration_tests/cases/pmp2sdp_options.test.cxx), made from ../encoding_points/pmp.json:

- continuum.json: its three blocks of degree > 0
- point_a.json: the objective, the normalization and the block of degree 0
- point_b.json: the same with other values in that block, as between two directions of a scan over OPE coefficients
- continuum_scaled.json: the blocks of continuum.json times 2^40. This changes the scale that `--encodingPoints poleQuadrature`
  gives to the block of degree 0
