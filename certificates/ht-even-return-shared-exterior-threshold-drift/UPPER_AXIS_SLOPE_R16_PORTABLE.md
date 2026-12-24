# Portable upper first-axis normalized gauge slope drift, r≥16

## Observable and physical inputs

In the fixed exterior signed even-path graph family, r is the number
of pairs of added paths and the loop count is 8+2r. The underlying
positive Schwinger integral covers all 4r+5 formerly active widths;
the remaining exterior widths are held, and the numerical source is
held fixed throughout each integral. The observable here is derived
from its real positive-source zero set, not from the sign of a
reweighted scalar. The proof uses the common scaling
\(t=1/r,\ y=1/g_0,\ w=\xi/r,\ h=w+y\) and the normalized pure
source \(P_t(z)=10^{28}r^{-7}Q(r,rz,0)\), where \(Q=-F_{\rm convention}\).
The exact centered finite moment transformation gives a polynomial
\(F(t,h,y)\); at physical integer counts it represents the actual
source-zero equation. Its formal real-\(t\) continuation serves only
for the derivative proof. In particular there is no assumption of a
probability law for nonintegral r.

The fixed coefficient projection is axis_exterior_portable.json,
including joint affine primitives whose same value is used throughout
t and across all counts. All three proofs add the 36 single shared
perturbations of size at most 10^-9 in the normalized triangular
monomial coefficients before evaluating any cells. By the previously
proved physical bridge this includes the same eleven nongauge held
widths and nine old net-zero charge directions with shared max
radius 10^-1089 at every count, with the old numerical source convention
unrecalibrated and new midpoint charges prescribed. One cannot replace
the common perturbation vector by independent per-count errors.

Let S_r be the one-sided derivative of w with respect to the physical
gauge g_0 at the upper branch's own first axis entry. The source value
at the axis is zero and is not a positive-source root; only the
slope from the positive-source side is used.

## Exact concatenation

Write \(u=y^2,\ N=F_h,\ L=F_u/t,\ K=L/N\) at the axis root
\(F(t,y,y)=0\). Then \(S=y^2+2ty^3K\). Each local diagonal tube
checks the positive/negative signs at its lower/upper y endpoint
and a strictly downward crossing at every root. These facts prove
existence and uniqueness in that tube, and also identify the
same root in overlapping tubes. At the concatenation boundaries
r=64 and r=512, each side describes the actual positive-y upper
axis root: the exact physical axis classification gives just one
upper axis root, while the lower axis has y<.004 and every tube
used here has y>3.625. This gives a second identification of the
pieces without relying on rounded plotting windows.

The three source-only portable replays prove:

| reciprocal interval | exact derivative bound on S_t | replay |
| --- | --- | --- |
| [0,1/512] | 5 < S_t < 333 | upper_axis_slope_drift.py |
| [1/512,1/64] | 24 < S_t < 251 | upper_axis_slope_r64.py |
| [1/64,1/16] | 53 < S_t < 215 | upper_axis_slope_rootelim.py |

The final packet eliminates the shared top coefficient and its
perturbation exactly using \(F(t,y,y)=0\) before evaluating affine
controls. Strict no-root pruning uses exact Bernstein signs, and
each accepted remaining cell uses a positive normalization denominator.
Integration across consecutive reciprocal endpoints proves
\(5<r(r+1)(S_r-S_{r+1})<333\) for every integer r≥16. No slope
direction for any transition starting at r<16 is established.
In particular the exploratory slab from r=8 to r=16 still straddled
zero, which is not physical reversal.

## Uniform first-order coefficient and one-sided interpretation

Let z be the upper positive limiting pure root. At t=0,
\(K(0,y)=R''(z)/(12R'(z))=\kappa_{\rm hi}\); higher centered
moments start at t², while the second is exactly t/6. Along the
moving upper axis, \(y(0)=z\) and its first derivative is
\(A_{\rm hi}(z)=-(S_{\rm pure}(z)+z^2 R''(z)/12)/R'(z)\).
Differentiation gives the exact onset slope coefficient
\(S_t(0)=2z A_{\rm hi}(z)+2z^3\kappa_{\rm hi}\).
Crucially the first replay includes t=0, so it independently
certifies this combined coefficient in the strict interval (5,333)
uniformly in the shared box, without relying on a separately
enclosed A and κ or guessing the sign from finite-count differences.
The implicit branch is analytic with a uniform neighborhood of
t=0: the coefficient box is compact and the above simple-root
test holds on the full closed starting cell. Thus
\(S_r=z^2+S_t(0)/r+O(r^{-2})\) with uniform remainder; this is a
strict approach from above. In fact the derivative certificate
also gives \(5/r<S_r-z^2<333/r\) for all r≥16. The raw derivative
of ξ is r S_r, not S_r. This is distinct from the lower-axis
slope, which increases with count and approaches from below.

## Replay

Place these siblings in one directory:
finite_gauge_portable.py, axis_exterior_portable.py,
axis_exterior_portable.json and the three checkers listed above.
Run sh replay_upper_axis_slope_r16.sh there (or call each Python
checker with the JSON argument). Standard library only. See
upper_axis_slope_r16.sha256 for the immutable source manifest.
No source grids, physical widths, external services or local
machine paths enter the replay.

### Independent pure-jet cancellation

At the axis, the covariance contribution to the motion of y exactly
cancels the direct reciprocal-gauge response contribution to the
first slope jet:
\[
  S_t(0)= 2z\,[-(S_{\rm pure}(z)+z^2R''(z)/12)/R'(z)]
          +2 z^3 R''(z)/(12R'(z))
         =-2z S_{\rm pure}(z)/R'(z).
\]
This simplification uses the *moving-axis* slope, not a slope at
fixed gauge. At the limiting root eliminate the highest coefficient
via \(D=-zR'(z)=\sum_{k<7}(7-k)A_k z^k\); the signed positive
coefficient is \(2z^2 S_{\rm pure}(z)/D\).
The independent limiting-only replay
python upper_axis_first_jet_cancellation.py axis_exterior_portable.json
isolates this root, applies the shared coefficient perturbations,
and certifies \(100<S_t(0)<127\) on sixteen rational cells. This is a
stronger check of the first-order coefficient, not a replacement of the
three continuation bounds for \(t>0\).
