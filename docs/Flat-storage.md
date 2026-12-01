# Flat storage for solver matrices

The solver stores a local matrix entry as its signed GMP size, exponent and
significant limbs. The stride includes GMP's guard limb at the working
precision. At 256 bits the record occupies 56 bytes. One array holds all
records in a block. That array is mapped
directly and released with munmap, including the records in sparse B. A separate table handles the rare exponent outside
the signed 32-bit header range. A flat view borrows the limbs for reading.
Unpacking a matrix copies the size, exponent and active limbs exactly.
An operation that previously assigned one BigFloat to another still calls
GMP's assignment at that point.

Sparse B has one value record per local nonzero in its native [MC,MR]
distribution. For the wide-block matrix-vector product, Elemental groups
columns by their residue modulo the grid size. Every column in one group
has the same process-column owner in [MC,MR], because the grid width
divides the grid size. Each native row owner can evaluate its piece of that
group's dot product in exactly the original column order. Only the vector
and the completed partial sums need redistribution. The final contraction
uses Elemental on the original VC ranks. This avoids a second array of
values for [STAR,VC] and works with shifted alignments.

Each fixed-width or Elemental Schur producer passes its completed block
straight to factorization. The persistent Cholesky factor and the solved
right-hand side W are written directly into flat storage. A scratch
array of live Elemental BigFloat descriptors points at the flat GMP
limbs for each operation. Writable descriptors publish their updated
sizes and exponents on return. Every omitted writable column has private
scratch space that must still be zero after the operation. Read-only
descriptors can share a zero. The descriptor array owns no flat limbs.

The search directions multiply directly from W's records on every grid,
with Elemental's vector redistributions and reductions. The Schur
triangular solves read the flat factor through locked Elemental views.
Q's diagonal cache retains its distributed gather and triangular solve.
The panel operands borrow the factor's limbs. With a smaller solve grid,
redistribution writes the upper triangle directly into the final factor.

The column norm accumulator reads W's limbs. Normalization and restoration
use aliased GMP arithmetic on each retained record. Residue batches receive
headers pointing into the same column records, and the node's pooled block
solves still use their shared records. The vector or matrix
redistributions required by the algorithms remain. The on-disk formats
are unchanged.

## W of a pooled block, and the pairings

A Schur block on a grid of
several ranks is solved in the node's Trsm_Pool. The pool keeps one
node-shared array of B's records per such block, for the whole run.
Before, the block's grid copied its entries of B there, the node's
ranks solved its columns in place, and the grid copied the result back
into W's own flat records. W then existed twice until the next
iteration. The syrk's pooled residues wrote the normalized W into the
pool a second time.

Now W of a pooled block has no records of its own.
`Flat_Block::zeros(..., shared_records)` makes it a view of the pool's
B records (2 + limbs per entry, column-major over the whole block,
Shared_BigFloat_Array's layout). Its entries are addressed by their
global row and column, and the column mask is the one computed from B.
Sparse B is written straight into those records, the solve leaves W
there, and normalization and restoration act on them in place. The
copies into and out of the pool are skipped, record by record, where
source and destination are the same record. Only the size and exponent
are handed to the solve's descriptors. The pool's records are reset
only by this rank's next `compute_Q`, after W of the iteration is
gone. The arithmetic is unchanged, so every output is the same bit for
bit.

The fixed-width Schur stage keeps the lower triangles of the bilinear
pairings and reads them instead of A_X_inv and A_Y. The solver's other
readers of the pairings, the dual residues, read only the diagonals of the lower sub-blocks. So when that
copy is kept, `Fixed_Width_Bilinear::compute` writes each sub-block as
its diagonal, a block_size × 1 column holding the same values. The
full sub-blocks were the solver's largest El structure: dim² ×
block_size² BigFloats per parity and per pairing. `sub_block_diagonal`
gives the diagonal of either form. El's Schur complement refuses
diagonal pairings. It never receives them, because run() makes the
pairings once per row and uses them once. The pairings made by El
(compute_A_X_inv, compute_A_Y: approx_objective, or a precision above
the fixed-width limbs) keep their whole sub-blocks.

### The Schur block and the triangular solve

Each rank owns one descriptor workspace for a solver call. A Schur producer
receives the local view of the flat factor records and fills it. Cholesky
reads the lower triangle and writes its result back to those records. The
view is released before the triangular solve uses the workspace. Its
capacity grows to the largest view the rank actually needs and is reused
across iterations. The Elemental triangular solve needs the factor and RHS at the
same time, so that path takes a separate read view of the retained factor.

A single-rank triangular solve binds descriptors only for the nonzero
columns of its right-hand side. It selects the kernel using the width of
the original matrix. Both kernels scale and solve columns independently.
A pooled solve already has the input directly in its shared records. The
owner initializes every local header, including those of omitted columns,
before the grid opens the slot to helpers. A helper borrows the same
descriptor workspace after it finishes its own blocks. When the pool
holds residues of the off-diagonal panels, the helper lays just the diagonal
tiles side by side. The base substitutions read these tiles. Without cached
residues it binds a full matrix for the kernel.
