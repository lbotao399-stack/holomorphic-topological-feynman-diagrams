# Exact eight-lane arithmetic on AVX2

The optional sampler runs the same eight independent finite-field lanes
using either one AVX-512 vector or two AVX2 vectors. Graph data, balanced
sources, all cubature nodes and weights, and the complete interpolation grid
are identical. The compiled scalar sampler remains the fallback on other
machines and the independent original-circuit control.

`avx2_compat.h` transports the eight-lane loads, stores, shifts and masked row
operations to two four-lane instructions. The low vector contains lanes zero
through three; the high vector contains lanes four through seven. The
eight-bit pivot mask selects those same eight independent entries. Equality
uses both four-lane comparison masks. For unsigned comparisons, flipping the
sign bit of each operand converts unsigned order into signed order exactly.
Thus every row swap, sign change, missing-pivot zero and padded lane agrees
with the original elimination in `vector_determinants.inc`.

The finite-field modulus is still `p = 2^31 - c`, with
`1 <= c <= 32767`. Each multiplication operand is smaller than `2^31`, so
the unsigned 32-by-32 instruction returns its complete 64-bit product.
The two folds are unchanged:

\[
v\longmapsto (v\bmod 2^{31})+c\lfloor v/2^{31}\rfloor.
\]

The first folded value is less than `2^31(c+1)`, and the second is at most
`2^31 - 1 + c^2`, which is smaller than `2p` throughout the stated range.
Both fold multipliers are smaller than `2^31`. One conditional subtraction
therefore gives the unique reduced product. Addition and the final folded
value are below `2^32`; their signed 64-bit comparisons agree with unsigned
comparison. Subtraction adds the modulus exactly in lanes where the second
reduced operand exceeds the first. The optimized AVX2 field operations keep
these masks in vector registers; they retain the same arithmetic identities.

The backend is selected from the actual CPU flags. Compilation hashes include
the selected instruction set and every production source/header, so an
AVX-512 binary cannot be reused as an AVX2 binary or vice versa.

## Original calculation replay

[`avx2_replay.json`](avx2_replay.json) records a successful AVX2 replay of every
field in the pre-existing [`controls.json`](controls.json). Its production
input hashes identify the complete implementation. The replay includes:

| Independent check | Complete count |
|---|---:|
| Products against unrestricted Python integer remainder | 16,580 |
| Determinants against exact integer determinants | 1,206 |
| Original scalar comparisons across all 555 graphs | 4,995 |
| Reconstructed coefficients of original graph 58 | 174,684 |

The determinant controls contain disjoint lane permutations, zero and repeated
rows, zero initial pivots and partially filled final vectors. The original
source controls also reject a singular cycle matrix and zero conductances.
The complete graph-58 reconstruction agrees coefficient by coefficient with
its earlier archive and independently reproduces all rational fibre, original
density, scalar-period and final channel fields. The original control receipt
is retained unchanged.

Run from the repository root on an AVX2 or AVX-512 machine:

```bash
python explore/circuit-general/twistor-completion/controls.py
```

## Concurrent read-only case replay

`replay_all.py --workers 2` assigns independent whole cases to two processes.
Each process retains the original scalar sampler with one thread. Each case
is hashed before and after its complete mathematical inspection; changed
records or implementation inputs are rejected. Only the parent writes the
aggregate receipt, using an atomic replacement. Its sorted case records and
coverage criterion are unchanged. The worker count never changes a
mathematical result or a case file.

```bash
python explore/circuit-general/twistor-completion/replay_all.py \
  --write --watch --workers 2
```

This implementation work and any unfinished census or replay receive no
additional scientific score.
