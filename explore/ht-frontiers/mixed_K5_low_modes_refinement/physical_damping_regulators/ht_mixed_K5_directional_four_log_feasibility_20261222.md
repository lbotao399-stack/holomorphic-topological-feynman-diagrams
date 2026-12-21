# S3-null angular profile: exact feasibility beyond the centered ordinary trace

This gives a bounded signed profile (no retained-positivity bound)
which leaves the centered ordinary 3333333333 cutoff exactly equal
to the negative unit-window cutoff, matches the next ordinary
difference logarithm of 3243333342−3333333333, AND matches the
mixed leading and mixed next difference logarithms previously
computed. It is not an all-log noncentered or mixed match.

Use normalized sides (p,q,d)=(h_xy,h_xu,h_yu)/L; hence
p+q+d=1 and every side is at most 1/2. Adopt the physical
ordinary neighbor orientation where its tilt is cosh(s_u−s_x),
so its ordinary difference selects the side q. For any function
g of side ratios let Sym g denote its arithmetic average under
all six permutations. Set
 A=d−1/3,
 B=q²−Sym(q²),
 C=(1−d)d²−Sym((1−d)d²).
All are S3-null identically. Let E denote expectation under the
uniform tangent perimeter ball T≤1, observing only these ratios;
equivalently this is the homogeneous tangent direction law.
This law is symmetric and has full support on the open strict
triangle simplex: nondegenerate triples are realized by open
sets of tangent pairs, with volume positive after radial restriction.

Define the exact 3×3 matrix G_ij=E[F_i F_j], (F_1,F_2,F_3)=(A,B,C).
It is positive definite. In a polynomial identity αA+βB+γC=0
on the open simplex, exchanging p and q isolates β(q²−p²), so
β=0. Then exchange p,d and divide the resulting relation by d−p:
 α+γ[(d+p)−(d²+dp+p²)]=0 on an open two-dimensional set.
The latter bracket is not constant, implying α=γ=0.
Thus the matrix is invertible. This exact definition by
positive finite tangent integrals is a constructive inverse;
no numerical matrix rank or extrapolation enters.

Take g=Σ_i c_i F_i with
 (c_1,c_2,c_3)^t = G^−1 (−11/48, 0, 203/7150)^t,
and define true native profile Ψδ=1_[L≤δ] (−1+g(p,q,d)).
All angular polynomials are bounded on the closed ratio simplex,
so the profile is bounded. Its directional part annihilates the
centered ordinary full carrier at EVERY δ, by actual site
permutation symmetry. Thus all centered ordinary matching
logarithms are unchanged. Values at L=0 are immaterial.
There is no requirement that these inverse Gram coefficients
satisfy ψ≤1 or positivity of retained weight.

## The three matching equations

For each coefficient below, the normalized direction law and
radial T are independent. The radial powers have exact E[T^n]=4/(4+n).
Since g is S3-null, pairing against a polynomial selects only
its S3-null part. The earlier hard cutoff proofs apply to such
polynomial ratios: in the actual root normal chart the ratio
errors are uniform O(δ²), since the third distance differs
multiplicatively by 1+O(δ²). The perimeter support band is
O(δ²) in tangent volume. Differences already contain their
squared tilts, so these changes do not affect the stated first logs.

* Mixed leading log: the retained shift from adding g is
  (2√π/225) E[g(1−d)]=−(2√π/225) E[g A].
  From the negative unit window baseline −4√π/675,
  the desired Abel shift is +11√π/5400, requiring E[g A]=−11/48.
* Next ordinary difference log: its true tilt at leading order is
  (grad s·U)²/2; isotropic tangent averaging selects q² times
  the common positive root factor. The unit-window retained log
  already agrees with Abel for this difference, so the additional
  condition is just E[g q²]=E[g B]=0. This is independent of
  any regular cutoff coefficients.
* Next mixed difference, 1344344331−2334343332: its leading true
  tilt selects D², while its beta log selects P+Q. The retained
  shift due to g is therefore
  (4√π/1715) E[g(1−d)d²]=(4√π/1715)E[g C].
  This uses the same collision volume √π/45, rotated root moment
  36/49 and E[T³]=4/7. The unit-window baseline is
  −92√π/525525, and the Abel target is −2√π/18375, giving
  E[g C]=203/7150.

The three Gram equations supply precisely these shifts. They test
different physical angular/tilt factors; no relation among them
from side permutation nullness survives the rank argument.
