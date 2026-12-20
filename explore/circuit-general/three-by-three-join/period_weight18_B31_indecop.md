# The actual weight-18 diagonal B(8,I2) is indecomposable

Set \(B_{31}=B(8,I_2)\), \(I_2=X^2-XY+Y^2\), with precisely the normalized \(d^2z/\pi\) plane factor and the factor \(-1/2\) of period_universal_branch_jump_ordinary_theorem.md. This universal scalar occurs in a strict actual q6 fixed-anchor ten-star graph as its **entire** W18 component with nonzero rational coefficient; see the strict fixed-anchor high-band reduction. It also occurs together with a decomposable ordinary master in the actual q6 moving-hub ten-star graph.

Take the exact Brown infinitesimal derivations \(D_3,D_{15}\) with their primitive cuts as in period_universal_primitive_coaction_shortcut.md. \(D_3\) is normalized on \(\zeta(3)\). For \(D_{15}\), the coefficient of ζ(15) in the authenticated BBV ordinary table is exactly one on the single zeta and exactly zero on every lower-weight product from the motivic Hoffman spanning sets. The full primitive column is extracted from https://www.nikhef.nl/~form/datamine/mzv/complete/mzv15.prc.bz2 with SHA-256 737ab40563ec6bcb0e64d7918de69588408c51428600d49a6a0677a355a8c747 and 534,198 compressed bytes. Each denominator is verified prime to the modulus \(2147483647\). The degree-minus-18 commutator \([D_3,D_{15}]\) is a derivation and consequently vanishes on every product of strictly lower positive weights.

## Normalization and true primitive projection

In the reflected right-angle square, set \(a=\log t\), \(b=\log t-2\log(1-t)\) with primes for the other variable, \(U=2(I_{10}-I_{01})\) and \(K=U+U'+ab'+ba'\). If \(T=b+b'\), \(X=a-a'\), then at zero jump the real dilogarithm block is \(K/2\) and \(I_2=(3X^2+T^2)/4\). Its eta derivative gives \(\partial_\eta I_2=-T\), and the real-block jump slope is \(-(a+a')\). The first-eta polynomial, including the factor one-half in the two-dimensional jump integral and symmetrizing under exchange of square variables, is
\[
-\frac{b K^8}{2^8}-\frac{8a(3(a-a')^2+(b+b')^2)K^7}{2^9}.
\]
Higher odd eta powers supply explicit factors of ζ(2) and hence enter only products in positive ordinary weights, which are annihilated. Endpoint constants in the reflected Mellin recursions are similarly explicit positive-weight ordinary factors; retaining their constant pieces would not alter the commutator. The standard shuffle/stuffle comparison changes no nonsingle primitive cut value.

Expanding the four-term \(K\) and grouping equal reflected-variable monomials leaves 525 sectors. The ordered rational sector SHA-256 is fc312cc32aba9377fb88f94a4a0ffd542350660500687ef8bfaba9ecd40390f6. The sorting uses the total degree of the sector's two triples followed by stable insertion order, and both algorithms import the same sector generator.

## Two exact methods and result

The first 220 sectors were processed by the two-sided reflected projected Mellin recurrence with strict harmonic stuffles. Final 305 sectors were processed by a separate one-sided Mellin and dense ordinary HPL shuffle. In the latter method sum the inner Mellin kernel first. The term \(N^{-p}H_{N-1}(u)\) with the kernel's factor \(N\) produces \(\operatorname{Li}_{p-1,u}(t)/t\) for \(p>1\), or \(\operatorname{Li}_u(t)/(1-t)\) for \(p=1\). The outer variable is reflected back by complementing all binary HPL letters and multiplying by \((-1)^{\mathrm{length}}\); the endpoint constants produced in this change are explicit products and are discarded only in the primitive projection. This sign and complement are necessary. Use the same exact centered polynomial cutoff, and retain the full ordinary binary cut including trailing zero letters via shuffle regularization. Both methods agree on the complete W16 B30 control \(34587719\), on its cumulative sector controls at 20, 40, 60 and 80, and on B31 sectors \([0,10)\), namely \(1607958332\).

The disjoint chunks are all present in period_weight18_B31_indecop_chunk_manifest.py. Combining in the same prime field gives
\[
 [D_3,D_{15}](B(8,I_2))\equiv1246263608\pmod{2147483647}\ne0.
\]
Hence the ordinary motivic period and its stated actual homogeneous graph component are not in the lower-weight product span. The optional numerical quotient reading uses the independent external numerical Hoffman theorem, not this modular residue alone. This is a primitive witness, not a numerical period approximation, a full weight-18 expansion, or an ungraded graph-independence statement. A reproducible computation can instead run all 525 sectors in either exact method.

Use period_diagonal_modular_block_replay.py or period_diagonal_modular_oneside_replay.py with arguments '8 1 15 first stop' for a half-open sector interval. The manifest verifies canonical ordering, full coverage and exact modular sum. Both algorithms must see the same authenticated lower column; the exact small authenticated column extraction is available separately.
Offline column input: concatenate period_coaction_primitive_W15_exact_column_part1.base64 and part2.base64, then decode base64 and zlib. The decoded JSON SHA-256 is 27bbaac8b519517b79d47623809ad7ccddbd373909378bbdf277eab477067e83 and contains 4,096 rational integer-word coordinates extracted from the authenticated Nikhef input above. period_weight18_B31_exact_input_check.py recomputes every exact lower-positive-weight product annihilation, computes all modular inverses, and checks packed column SHA-256 77d3c73da0e253ac36aed5c06d3f408dbdec33d40f4812013c9c1a0d015c7ac0. It does not need the full compressed Nikhef file.


For offline replay concatenate the two Base64 data parts with no added line breaks into `column15.b64`; run `python period_weight18_B31_exact_input_check.py column15.b64 column15.bin`, then `python period_weight18_B31_offline_replay.py one 0 10 1607958332` or replace `one` by `two`. Both independent cold controls reproduce the same ten-sector residue. The exact-column input check and the full sector coverage and modular assembly were independently cold reproduced; the stored full calculation uses the stated split of the two methods.
