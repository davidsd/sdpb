# Polynomial matrix program parts in CBOR, version 1

A `.cbor` file supplies one part of a polynomial matrix program to
`pmp2sdp`. Pass it directly or include it with other inputs in a
null-separated `.nsv` file. Matrix order is file order, then array order.

Each file is exactly one [CBOR](https://www.rfc-editor.org/rfc/rfc8949.html)
item, tag 55799 (bytes `d9 d9 f7`) on a map with three keys in this order.

1. `version` is unsigned integer 1.
2. `precision` is a positive integer P, the writer's precision in bits.
3. One of `objective`, `normalization` or `PositiveMatrixWithPrefactorArray`
   has the structure in the [JSON schema](json_schema/pmp_schema.json),
   with the number encoding below.

Use definite lengths and unique UTF-8 text keys. Array, map and text
lengths fit in 32 unsigned bits. There is no padding or trailing data.

The writer emits each matrix in the following order. Nested maps may be
read in any order.

* For polynomials on the half-line, write `label`, `prefactor`, `polynomials`
  and optionally `reducedPrefactor`. Each prefactor has `base`, `constant`
  and `poles`, including repeated poles. The writer sets the constant
  to one. The reduced prefactor keeps the rightmost poles. The writer
  drops leading coefficients with absolute value at most the square root
  of machine epsilon at the writer's precision. The zero polynomial is `[0]`.
* For values on a closed interval, write `label`, `domain` (a map with key
  `interval`), `samplePoints` and `sampledValues`. An empty component
  `[]` means zero at every point. The two endpoints and the sample
  coordinates are decimal text as in JSON, so a sample at an endpoint
  agrees exactly with the endpoint kept in the problem record. Coordinates
  must be finite and cannot contain NUL. As in JSON, omitting the interval
  (including an empty domain map) denotes the half-line.

Labels are text. Integer fields remain integers. All other numbers use
the block table convention. Zero is unsigned integer zero. A nonzero
number is tag 5 on `[e, m]`, representing the signed integer mantissa
`m` times two to the signed exponent `e`, with `0 < abs(m) < 2^P`.
Use integer major types 0 and 1 or, for a large mantissa, tags 2 and 3
on big-endian magnitude bytes (tag 3 encodes `-1 - m`). Writers use shortest
integers and odd mantissas. Precision and exponent fit in 32 signed bits.
Poles and coordinates are rounded toward zero at P bits by the Haskell
writer. Reading at lower precision can change the last bits relative to
reading decimal text.
