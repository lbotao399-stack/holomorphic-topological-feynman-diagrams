# Explicit rational graded right inverse for symmetric physical currents on K3,3

Use the normalized pinned H=T=1 original-edge physical Pfaffian kernel, lexicographic edges from left 0,1,2 to right 3,4,5, root 5, balanced holomorphic vertex sources, zero topological momentum. The domain consists of rational homogeneous current-polynomial marks invariant under independent row/column permutations and matrix transpose. This is a statement about this one normalized graph kernel, not a sum with field-theoretic Wick/color factors.

## Canonical free module and constructive rational section

Use a,S2,A2,S3,A3 as in [the exact image theorem](physical_K33_symmetric_mark_two_channel_surjectivity.md), and Δ=Δ_LΔ_R. The smaller multiplier ring
R0=Q[a,S2,A3,A2²,S3²]
is polynomial (weights 1,2,3,4,6). The allowed quotient shapes split as the direct free R0-module A2 R0 ⊕ S3 R0: the exponents of A2,S3 have opposite parity, so exactly one is odd, and removing that one leaves even powers of both. This canonical decomposition is slightly stronger than generation over the full twisted-even ring R_+, which has an additional generator A2 S3. Lift any R0 polynomial to a rational invariant current polynomial by using the two triples of centered row and column sums. These equal x and -y by Kirchhoff; the plus/minus choices for cubic and quadratic power sums yield precisely the specified generators. The lift factors out of every integral _exactly_, including when the signed integral vanishes.

Write four sparse seeds as follows, using X_i,Y_j for centered row/column sums and ŷ_ij for the original directed current.
* A_0=Σ ŷ_ij^4, A_1=−Σ ŷ_ij(X_i²Y_j+X_iY_j²).
* B_0=Σ ŷ_ij X_i²Y_j², B_1=Σ ŷ_ij²(X_i²Y_j+X_iY_j²).

Divide the scalar output by Δ. A_0,A_1 have pure A2 shape, with ordered (π²,π⁴) period rows
M_A=[(174194771/227026800,−43030957/553512960),(-2729/14175,59/3024)],
det 200839/61641216000. For either k=2,4, define Â_k as a rational linear combination of A_0,A_1 with coefficient row e_k^T M_A^-1, where e_2,e_4 label the two standard basis vectors. Then K[Â_k]=Δ A2 π^k. The reciprocal row formula for M=[[a,b],[c,d]] is (d,−b)/det and (−c,a)/det.

The aA2 rows of B_0,B_1 are d_0=(-281/56700,31/60480) and d_1=(8147/1746360,−19/41580). Purify each seed by B_j'=B_j-â(d_(j,2)Â_2+d_(j,4)Â_4), where â=(Σŷ_ij)/3 is the current lift of a. Their remaining pure S3 period rows are
M_B=[(5783/170100,−157/45360),(342157/13097700,−37/13860)],
det −202043/594111672000 in the displayed row order. Combine B_0',B_1' with rows of M_B^-1 to define Ŵ_2,Ŵ_4, so K[Ŵ_k]=Δ S3 π^k. All coefficients used are rational; no division by transcendental period values occurs.

For a target source polynomial Δ Σ_(k=2,4) π^k(A2 f_k + S3 g_k), f_k,g_k∈R0 of appropriate weights, the right inverse is
Σ_(k=2,4) [lift(f_k) Â_k + lift(g_k) Ŵ_k].
This is an R0-linear section and preserves mark grading (source degree is mark degree +4). The four seeds are sparse in the stated factored-generator sense, not in fully expanded individual edge monomials. It follows that the image is a split module and the mark domain is the direct sum of this lifted free rank-four submodule and the kernel. No multiplicative ring section is asserted (the physical integral is linear, not multiplicative).

## Low-degree degeneracy and minimality

The image Hilbert series in mark degree t is 2(t^4+t^5)/[(1−t)(1−t²)(1−t³)(1−t⁴)(1−t⁶)]. Dimensions for marks 0,...,9 are 0,0,0,0,2,4,6,10,16,22. Index dimensions before Kirchhoff/integration are 1,1,3,7,16,32,68,126,238,422 (Burnside); hence the raw linear-map kernel dimensions are 1,1,3,7,14,28,62,116,222,400. In degree five, lower-degree outputs multiplied by invariant source factors span only the two aA2 channels; the two S3 channels are new. Therefore the two degree-four and two degree-five seeds are minimal among homogeneous generating sets over R0 (also over the larger even multiplier ring, since its degree-one piece is unchanged). No higher generating degrees are needed. For fixed numerical sources this graded statement may of course degenerate when Δ or source contrasts vanish.


The [compact exact driver](physical_K33_symmetric_mark_graded_replay.py) verifies the two source fixtures and archived current controls. The optional `--full-quartic` additionally repeats the standalone quartic evaluation.
