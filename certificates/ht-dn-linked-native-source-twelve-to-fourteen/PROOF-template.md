# Native-only proof of one physical linked DN peak for 10 ≤ λ ≤ 12

For the positive even-Poisson-linked fixed-source scalar response,
at each λ in this closed strip the actual elasticity has exactly
one nondegenerate global maximum, with strict slopes on both sides.
This excludes the full signed DN carrier. The proof contains no
physical p sweep and no physical DG anchor.

Write ρ=(1−X)^2 q, B=(1−X)q, V=(1−3X)q+X(1−X)q' and
C=V'B−VB'. The exact finite checker certifies V(0)>0>V(1)
and covers [10,12]×[0,1] by whole cells on each of which V>0 or
C<0. At a zero of V, B>0 and C<0 imply V'<0, so by opposite
endpoint signs there is exactly one zero. In y=−log X the
native log-slope is h=−V/B, and h'=X C/B². Thus h'<0
whenever h≥0, exactly the branch on which the native profile
can increase. There is no claim of all-support negative curvature.

The checker retains modes 0..42 with exact native Catalan and
independent signed finite-difference coefficients, then computes
q by exact polynomial division. All four finite native polynomials
V,V',B,B' are handled in degree-86 Bernstein enclosures. A
pointwise absolute tail bound τ is obtained from the first
omitted term 12^86*90^5/86!, geometric ratio at most
144/(87*88)*(92/90)^5<1/40, and the per-mode Bernstein envelope
(N+1)^5. Products are formed only for the retained polynomials,
using exact integer antidiagonal Bernstein weights; C_r has
degree 172. If A_r is the sum of the four retained absolute
envelopes, then |C−C_r|≤τ A_r+2τ². Thus the infinite tail is
not assumed to be a finite polynomial. Positive Bernstein
subdivision preserves both signed bounds, ultimately certifying
all cells. See the attached source and proof notes.

In native coordinates Q=m/(Δ+F), m=Xρ, F(y)=∫_{−∞}^y m.
With h=m'/m, Q'=Q(h−Q). The integrating-factor derivative of
h−Q is strictly negative wherever h>0. Δ>0 and the X→1
profile m∼Cy² start the sign positive; at the native mode h=0
the sign is −Q<0, and for later y, h<0 enforces decrease.
Thus the native Q level sets give two switches. The physical
ratio is (K*m)/(K*(Δ+F)), K the log-beta-prime pin smoother.
See TP3-audit.md for the explicit strictly confluent TP3
composition and three-row signed-level determinant; together
with positivity and zero limits at p endpoints it implies
one simple global maximum physically.

The attached checker and manifest are the frozen successful
product variant. Replay in this directory using Python standard
library, with the 25+1s and 512MiB cap and a fresh local log:
  sha256sum -c SHA256SUMS
  (ulimit -v 524288; timeout -k 1s 25s python3 -IB check.py)
A replay stops at first unresolved cell or cap. Previously
timed-out/capped variants have not been used as proof.
