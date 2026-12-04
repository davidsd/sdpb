# Assembled parts: part plans and part bindings (format version 3)

`pmp2sdp` can read a positivity constraint of a PMP (a *part*) without its polynomials being written out: from stored
block functions and a recipe saying how to combine them. In a bootstrap problem every entry of a part is, crossing equation
by crossing equation, a linear combination of conformal blocks (or of fixed combinations of blocks) at the exchanged
operator's dimension. When the blocks are stored once (for instance at the nodes of an interpolation in the external
dimensions), the part at a new point is a weighted sum of stored functions, and the program that builds the PMP doesn't have to
compute it. The reader is in [read_assemble.cxx](../src/pmp_read/read_assemble/read_assemble.cxx).

Two files describe such a part:

- the **part plan** (`*.plan3.json`): what to fetch and how to combine it. It holds nothing that depends on the point,
  so a generator that writes it at every point gets the same bytes wherever the part doesn't change;
- the **part binding** (`*.bind3.json`): one small file per part and point. It names its plan, the point's weights and
  where the stored files are. In `pmp2sdp`'s input (directly, or in an NSV list) it stands for the part, in place of the
  part's PMP JSON file.

## What a part is made of

A part is a symmetric matrix of vectors; each component of a vector (a *slot*) is one derivative of one crossing equation,
and the slots of one crossing equation form a *chunk*. In a continuum part each component is a function of x, where the
exchanged operator's dimension is the gap plus x. The plan gives, for entry (r, c) of the part and a slot that is derivative
(m, n) of chunk k,

    P(x) = Σ_t  a_t · b^{s_t} / (m! n!) · [Σ_j w_j N_{t,j,(m,n)}](x + s_t) · Π_{q ∈ Q \ (poles_t − s_t)} (x − q)

- t runs over the entry's *terms* in the chunk, each a function of the plan with a coefficient a_t;
- a function is stored at the nodes j of a *node set*, one file per node; w_j are the point's weights in that node set
  (a function stored at the point itself has one node and weight 1);
- a stored file holds, per derivative (m, n), a numerator polynomial N_{(m,n)}(y) in y = x + s, where s is the function's
  *shift*, and a list of poles (the same at every node of the function);
- b = 12 − 8√2 is the blocks' base and Q the plan's prefactor poles: P is the numerator of the part over the plan's
  prefactor, as a PMP JSON file would give it.

Leading coefficients of P below √(2^(1−p)), p the binding's `precision`, are dropped, and a pole of a function at which its
numerator vanishes to that size is cancelled, as the program that writes PMP parts does at precision p. The part is then
handed on as values at its sample points (the points a JSON part with the same prefactor and degree would have; see
"sampledValues" in [Usage.md](Usage.md)): P is not formed, but evaluated there from the unshifted numerators, minus the
dropped leading coefficients. The SDP is that of the written part up to rounding in the last bits of the output precision.

An entry is **assembled** exactly when every function in it has stored files. Any other entry is taken from the binding's
`numeric` part, the part as computed at this point.

## Part plan

```
{ "format": "pmp-part-plan", "version": 3,
  "part":   { "index": 80, "name": "Z2Even_ParityOdd_3", "kind": "continuum" },
  "slots":  3407,                                  the part's slots, zero chunks included
  "cost":   31741583,                              a relative measure of the work (pmp2sdp distributes files by it)
  "prefactor": {...}, "reducedPrefactor": {...},   damped rationals, as in PMP JSON
  "groups": { "eps": 6, "const": 1 },              the node sets, with their numbers of nodes
  "derivative_sets": [ [[0,0],[1,0],[2,0]], ... ], lists of derivatives (m, n)
  "functions": [
    { "id": "...", "label": "...",                 an id, and a description for people
      "group": "eps", "root": "C",                 its node set, and the store root its files are under
      "files": ["...store", ...],                  one file per node of the set (relative to the root); absent: not stored
      "shift": "1/1000000",                        s, an exact rational
      "operator": "M" } ],                         optional: a linear map named in the binding (below)
  "chunks": [
    { "index": 0, "slot0": 0, "derivatives": 0, "zero": true },
    { "index": 35, "slot0": 1790, "derivatives": 0,
      "entries": [ { "r": 0, "c": 0, "terms": [[0, "1.0"], [3, "-0.5"]] } ] } ] }
```

- A chunk is `zero` (nothing enters it) or lists its entries with r ≤ c. `derivatives` indexes `derivative_sets`, and
  `slot0` is the chunk's first slot in the part's vectors.
- A term is `[function index, coefficient]`; coefficients are decimal strings.
- A function may also carry `kind`, `coordinate`, `spin`, `internal` and `params` (descriptions, not read). Any member the
  reader doesn't know is refused, not skipped: a plan written for a newer reader fails loudly rather than giving another SDP.
- Only continuum parts are assembled. The objective, the normalization and isolated parts are read from PMP JSON as usual.

## Part binding

```
{ "format": "pmp-part-binding", "version": 3,
  "plan": "parts/continuum.Z2Even_ParityOdd_3.plan3.json",
  "plan_sha256": "ad4e8af3...",                    the plan's SHA-256, checked
  "numeric": "parts/continuum_constraint_Z2Even_ParityOdd_3.json",
  "roots":   { "C": "stores/composites", "P": "stores/tables" },
  "weights": { "eps": ["16946/18037", ...], "const": ["1/1"] },
  "precision": 832,
  "zero_chunks": [0, 1, 2],                        optional
  "operators": { "M": { "rows": [ { "d": [0, 0], "terms": [[[0, 0], "1"], [[1, 0], "0.25"]] }, ... ] } },   optional
  "comment": "..." }                               optional, not read
```

- `weights`: for every node set of the plan, the point's weights, exact rationals, one per node. The reader forms
  Σ_j w_j N_j and knows nothing of the interpolation behind the weights.
- `numeric`: the part at this point as PMP JSON (one `PositiveMatrixWithPrefactor` with `polynomials` and its prefactors).
  Its entries that the plan assembles may be zero. Its prefactor must agree with the plan's.
- `zero_chunks`: the chunks the writer of `numeric` wrote as zero. A plan with a numeric entry in one of them is refused,
  since that entry would be taken as zero.
- `operators`: a function with `"operator": "<name>"` is M · (Σ_j w_j N_j) in place of Σ_j w_j N_j: its derivative (m, n)
  is the sum over row (m, n)'s terms of coefficient × [Σ_j w_j N_j]_(m', n'), applied before the shift, the pole
  cancellation and the 1/(m! n!). A row must exist for every derivative asked of such a function. This applies exactly, at
  the point, a factor that the stored files don't contain (for instance a prefactor that depends on the external dimensions,
  for files stored at a reference value).
- Paths are used as given (relative ones from the working directory).

## Store files

Each stored file is the Haskell `store` encoding of a damped rational
`DampedRational (Map (Int, Int) (Polynomial (Rounded 'TowardZero p))) (MultiSet Rational)`, all integers little-endian:

- a 4-byte prefix, the same in every file;
- the numerators: an Int64 count of derivatives, then for each its (m, n) as two Int64s, an Int64 count of coefficients and
  the coefficients from the constant term up, each a mantissa (an Integer) and an exponent (an Int64): the value is
  mantissa · 2^exponent;
- the poles: an Int64 count of distinct poles, then for each its numerator and denominator (two Integers) and its
  multiplicity (an Int64).

An Integer is a tag byte, then either an Int64 (tag 0) or, for tag 1 (positive) or 2 (negative), an Int64 byte count and that
many bytes of the magnitude, least significant first. A file with trailing bytes is refused.

## Tests

The integration test `pmp2sdp` / `assembled part` reads [test/data/pmp2sdp/assembled](../test/data/pmp2sdp/assembled): a 1×1
part of three slots assembled from three stored files (one function at one node, one at two nodes with weights 3/4 and 1/4,
missing one of the prefactor's poles), on 1 and 2 ranks. Its SDP must be that of `expected.json`, the same part's
polynomials computed exactly by `make_fixture.py`.

The unit test [read_assemble_direct](../test/src/unit_tests/cases/read_assemble_direct.test.cxx) writes a plan, a binding and
store files for a 2×2 part with three functions (one stored at a single node, two at two nodes with weights 3/4 and 1/4,
one with an operator and with a pole that cancels, and one numerator whose leading coefficients are dropped) and compares the
sampled values `pmp2sdp`'s reader returns with an independent evaluation at 2048 bits.
