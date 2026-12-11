# Independent AVX2 arithmetic and original-kernel review

The score-audit reviewer did not author the sampler changes. This review
read the changed production headers and Python selection code, checked
the exact bounds below, compiled fresh AVX2 binaries in a new temporary
directory, and independently replayed the entire existing control suite.
Every mathematical field of `controls.json` agrees. The original control
receipt and the historical coefficient archive were read only.

The full source hashes and results are in
[2026-12-11-avx2-independent-replay.json](2026-12-11-avx2-independent-replay.json).
Every production hash matched the author's AVX2 receipt before the replay
and was unchanged afterward. The selected backend was `avx2`.

## Exact multiplication bounds

The production field uses `p=2^31-c`, with `1<=c<=32767`, and reduced
operands `0<=a,b<p`. In particular,

\[
0\le ab<2^{62}.
\]

The low 32 bits of each operand therefore contain the entire operand.
The AVX2 unsigned 32-by-32 instruction gives the entire 64-bit product.
After the first fold,

\[
(ab\bmod2^{31})+c\lfloor ab/2^{31}\rfloor
\le(c+1)(2^{31}-1)<2^{31}(c+1).
\]

Its quotient by `2^31` is at most `c`. The second fold is consequently
bounded by

\[
2^{31}-1+c^2\le3221159936.
\]

For the complete stated range,

\[
2p-(2^{31}-1+c^2)
=2^{31}+1-2c-c^2
\ge1073741826>0.
\]

One conditional subtraction gives the unique reduced residue. Every
multiplicand in both folding instructions is also below `2^31`; there is
no discarded high half. The intermediate first fold is below `2^46`,
so neither addition overflows a 64-bit lane.

Addition has value below `2p`, and the final multiplication fold is below
`2p`. Both are below `2^32`, where the signed 64-bit comparison with
`p-1` is exact. In subtraction the comparison uses the original reduced
operands. The machine subtraction and subsequent masked addition of `p`
are modulo `2^64`, giving exactly the representative in `[0,p)` even
when the initial difference is negative. These operations preserve the
reduced-operand invariant at every elimination step.

## Lanes, pivots and original inputs

The low AVX2 vector contains precisely lanes zero through three and the
high vector precisely lanes four through seven. Loads and stores use
aligned original arrays. The C++17 `alignas(64)` lane type also gives
the required alignment for the vectors of lane objects.

The eight-bit equality mask combines the two four-bit masks without
permutation. Its complement is explicitly truncated to eight bits.
The blend masks give every selected 64-bit lane eight all-one bytes.
The high mask is shifted by four before selection. Thus the original
lane-dependent row swaps, determinant signs, missing-pivot zeros and
batch inversion are unchanged. The general unsigned comparison flips
the sign bit in both operands before signed comparison; its two used
predicates are less-than and not-less-than.

The original C++ graph, source, current, determinant, cubature-node and
summation implementations are unchanged. The Python sampler retains all
original input validation, source arrays, exact node/weight construction
and interpolation points. The changes select the instruction set and
include that choice and the new header in the compiled binary hash.
The scalar fallback remains available. No reduced source assignment or
selected determinant replaces a production input.

## Independent execution

The reviewer used new compiled binaries, independently of the author's
cache, and ran `arithmetic_controls`, `circuit_controls` and
`archived_control` from the existing control module. The complete results
are:

| Check | Exact count | Outcome |
|---|---:|---|
| Multiplication versus unrestricted Python integer remainder | 16,580 | All equal |
| Lane determinants versus exact integer determinants | 1,206 | All equal |
| Original historical graphs in scalar/vector comparisons | 555 | All retained |
| Original scalar residues at three points and three primes per graph | 4,995 | All equal |
| Original graph 58 integer coefficient slots reconstructed anew | 174,684 | All equal |

The multiplication tests include `c=32767`; this endpoint need not be
prime because no inverse is used in that test. The determinant tests use
prime moduli and include distinct lane permutations, zero rows, repeated
rows, initially zero pivots and partially filled vectors. The circuit
controls reject singular cycle matrices and zero conductances.

The graph-58 reconstruction used all three original primes, providing
93 modulus bits, and reproduces every archived integer coefficient.
Both independent rational chain-fibre integrations, the original
grounded density, scalar-period comparisons and all final certificate
fields also agree. Its exact final channels remain

\[
\frac{290848156241}{4938071040000},\qquad
-\frac{37390357}{762048000}\,\zeta(3).
\]

The arithmetic output hash is
`9eb67480cd83e8d414eafebdad4b6d02c5e3cb0acecc866e14abf5b040078220`.
The all-graph scalar-residue hash is
`2395221e7993e6588c18fbcd3cf310065978e64143a0de472a69419d3d09e14e`.
The graph-58 decompressed integer archive hash is
`cea68b10ec15c1f3c69544e8ee6a1484d4df7ef4f72a1bb6b0f81bfcaabc0493`.

## Concurrent case replay

The `replay_all.py` change assigns complete existing cases to independent
worker processes and retains the scalar sampler with one thread per
case. The case function reads the stored polynomial, reconstructs its
complete mathematical receipt and compares every field; `recompute=False`
does not rewrite the case or its polynomial.

Each worker hashes both original case files before and after inspection
and verifies the original implementation/input manifest. The parent
checks that manifest again before accepting the row. Only the parent
writes the aggregate receipt, by atomic replacement. Cases are keyed by
their original index and sorted in the receipt; completion still requires
equality with the entire 419-element expected new-case set. A worker
exception propagates instead of being converted into a successful row.

The parallel scheduler changes execution order, not the inspected
polynomials, complete-case criteria or evidence counts. This audit does
not present an unfinished aggregate census or replay as complete and
does not itself assign scientific score.
