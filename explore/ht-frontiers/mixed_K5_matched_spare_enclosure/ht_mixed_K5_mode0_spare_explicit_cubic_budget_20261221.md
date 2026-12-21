# Conservative finite budget after exact h³log² spare subtraction

Corrected fixed mixed K5 2244343341, actual real moving
pure mode zero, ordinary xy/xu and half yu. This is a
deliberately conservative **finite** error budget. It is not
an engineering recommendation, a numerical fixed-period
endpoint, or a finite bound on the remainder after also
subtracting the h³log term. It makes quantitative the
proof of the leading cubic-log-square subtraction.

Let \(B\) be the true two-site coefficient and write
\(L_h=\log(1/h)\). For \(0<h\le2^{-16}\),
\[
 \left|I_{0,u}(h)-8\pi\sqrt\pi B h
                   +\frac4{135\sqrt\pi}h^3 L_h^2\right|
 \le 2^{120}h^3(1+L_h).
\]
For example \(h=2^{-80}\) makes this analytic error
\(<2^{-113}\). Uncertainty from estimating \(B\) must
be allocated separately: if its enclosure has half-width
w, add \(8\pi\sqrt\pi h\,w\).
The prefactor \(2^{120}\) is intentionally far from optimal.
In practical regimes use the earlier outward finite
spare proof and actual B interval rather than assume the
formal cubic order is already observable.

## Explicit coarse geometric constants

The following is a quantitative version of the proofs
ht_mixed_K5_mode0_spare_global_h3log2_20261221.md and
ht_mixed_K5_mode0_spare_full_h3_log_matching_20261221.md,
with same notations \(r,s,v,X,Y,Z,F,C_*\).
Write \(\omega\) for circle distance in [0,pi].
The elementary bounds
\[
 r/4\le P_a\le16r/(r^2+\omega^2),\qquad
 e^{-h_{iu}}\le32 rR_i/(r^2+R_i^2+\omega^2)
\]
follow from \(1-q\cos\omega\ge r^2/2+q(1-\cos\omega)\),
\(1-q_r q_R\ge(r^2+R^2)/2\), and
\(1-\cos\omega\ge2\omega^2/\pi^2\), splitting q or
\(q_rq_R\) at 1/2. At separated fixed angles ≥pi/12,
we may use \(P_a\le32r\) and \(e^{-h_{iu}}\le32rR_i\)
directly from \(1-\cos(\pi/12)>1/32\).
These bounds give the earlier original angular estimates
with the following conservative constants, independently
of all heights:
- u near3: each normalized retained conditional angle
  integral \(W_i\le2^{27}\);
- u near0: \(W_x\le2^{27}/(r^2+R_x^2)\),
  \(W_y\le2^{27}/\sqrt{r^2+R_y^2}\);
- foreign u: \(W_x\le2^{27}(1+R_x/(r^2+R_x^2))\),
  \(W_y\le2^{27}\).

To verify these numbers directly, on a single near-anchor
retained arc, each non-anchor factor uses 32 per
Poisson power (total off-anchor power at most 7/2),
each peaked factor uses 16 per power (at most 3/2),
and the normalized distance damping uses 32 at most
(use the pointwise angular expressions in the global
proof). More tightly, near3 off-anchor powers are 5/2
in both sites and peaked powers 1/2 or 1; near0 they
are 3/2 or 2 and peaked power 3/2. Near the remaining
isolated anchor5 peaked power is 1. These give
before integrating coefficients ≤\(2^{21}\) in every
case, using actual damping powers \(1,1/2\).
Cauchy angular integrals cost at most π<4,
the power 3/2 integral at most 2 after its indicated
rescaling, and the separated power 1/2 integral gives
bounded \(R^2(1+|\log R|)\) with factor ≤8.
The disjoint fixed subarcs and their complement
are at most four terms. This gives the stated 2^27
with slack. The chosen retained separation margins
are those in the global proof; each is ≥pi/12.

For u near3 the original spare normalized angular
envelope has constant ≤2^18 times
\(r^{3/2}/(r^2+t^2)^2\). Multiply by extracted
\(r^{3/2}\), both \(2^{27}\) and the physical
prefactor <2^8. Including both retained orderings,
and the matched leading density, the whole near3
angular difference gives \(|F|\le2^{89}e^{2X}\)
when \(s/r\le16\). For \(s/r>16\) its wings outside
\(|t|\le s/4\) give \(2^{89}e^{-X}\),
using \(\int_{|t|>s/4}r^3/t^4 dt<(64)(r/s)^3\).
The retained factor \(s/v\) is kept in both.
The symmetric inner remainder bound, using explicitly
\(300(r^2+t^2)/(s/4)^2\) after t averaging, gives
bounded normalized contribution below \(2^{20}\):
both B height densities ≤1/2, \(8\pi\sqrt\pi<64\),
and \(E(1+w^2)=2\). Thus uniformly
\[
 |F|\le2^{100},\quad |F|\le2^{100}e^{2X}\ (X<0),
 \quad |F-C_*|\le2^{101}.
\]

For foreign u the true omitted original shell is bounded
by \(2^{92} r^2(1+\log(1/r))\) per dr. Indeed near0
normalized x and y conditional radial integrands
with the retained ratio scale to
\(\min(a,b)/[\max(a,b)(1+a^2)\sqrt{1+b^2}]\).
The integral over the positive quadrant is <16:
split the smaller variable below and above one,
using \(a(1+|\log a|)\) and \(a^{-2}\) as in
the earlier proof. Thus this radial integral is
<16/r before the \(2^{54}\) profile factors.
The integrated original spare angular near0 envelope is
≤\(2^{20}r^{3/2}(1+\log(1/r))\) from the raw powers
and \(2\operatorname{asinh}(1/r)\le4(1+\log(1/r))\).
Multiply the extracted r^{3/2}, physical 2^8 and
positive geometry. Away both anchors the original angular
spare mass is ≤\(2^{15}r^{1/2}\) by the P5 integral;
the normalized retained radial bound is <4 before
2^54 because the x-only weight \(R_x/(r²+R_x²)\)
is multiplied by \(R_x(1/2+\log(1/R_x))\).
These verify the displayed loose exterior constant
without relying on the stronger little-o foreign estimate.

## Explicit log-simplex core decay

For X,Y,Z≥0 use \(\delta=\max(e^{-X},e^{-Y},e^{-Z})\).
We can take
\[
      |F-C_*|\le 2^{160} \delta^{1/100}.
\]
For \(\delta\ge2^{-1000}\) this follows immediately
from \(2^{101}\) since \(\delta^{1/100}\ge2^{-10}\).
For smaller δ take \(T=\delta^{-1/100}\) and truncate
all three scaled angles at T as in the main proof.
For auditing constants rather than relying on an unspecified
Taylor constant, the following estimates suffice.

The retained rescaled angle profiles near 0 or 3 are
pointwise bounded by \(2^{19}(1+z^2)^{-3/2}\) per height
(32 off-anchor and 16 peaked constants), and the angular
complement density is at most \(2^{17}R\) by integrating
its P5, using small arcs of radius pi/12. The Lorentz
tail with its even relative-error factor \(1+w^2\)
is bounded by \(2/T\); retaining the other profiles'
actual height bounds and fixed prefactor, the truncated
angular error is \(\le2^{45}(T^{-1}+v)\).
On the kept box other ideal denominators have positive
center values at least 1 and differ by \(O(vT+v^2)\);
the dominant normalized denominator relative difference
is bounded by \(2^4 v^2(1+T^2)\) by cosine Taylor and
the square-root identity. Their Poisson powers yield
relative profile difference ≤\(2^{12} vT^2\).
At same anchors the retained \(\cosh\) numerator
divided by \(v^2/2\) differs from its quadratic form
\(1+\mu^2+(\mu z-z')^2\) by ≤\(2^{10}v^2T^4\);
here \(\mu=s/v\). Comparing to \(1+z'^2\) then
evaluating \(2/(A+\sqrt{A^2-4\mu^2})\) yields
≤\(2^{15}\delta T^4\) absolute error, since A≥1/2
and \(\mu\le2^{-1000}\). Opposite retained angles
give ≤32v² by fixed separation. At same anchor0,
each \(D_{\pi+t}\ge 1/R_i\) on this tiny angle box,
its logarithmic derivatives of orders one and two are
bounded by 1 and 2, and \(e^{-2h_{iu}}=O(r^2R_i^2)\)
with constant ≤32². The symmetric inner normalized
difference is then ≤\(2^{20}s^2(1+w^2)\) after
dividing by \((r/s)^2\), by ordinary second derivative
bound and the bounded physical P5 ratio. This treats
all retained anchor types other than both at 3.

For both at 3 use the exact H-ratio from the main proof.
On the complex disk \(|\lambda|\le2^{-20}T^{-4}\),
\(\ell=r/R=\lambda\) or \(\mu\lambda\),
\[
 |A_R(\ell)-(1+\ell^2+(z-\ell w)^2)|
          \le 2^{10}v^2 T^4 .
\]
This is direct second-order cosine and square-root
Taylor after division by R²: their fourth-power
remainders and their products are bounded by a constant
<2^10 times \(v^2(1+|\ell|^4+|z-\ell w|^4)\),
with |z−ell w|≤2T on this disk (the stated 2^10 already
includes the factor 16). The center A=1+z²≥1 changes
by <1/16 in absolute value, so the square-root radicand
normalized by A² lies in a disk of radius <1/4 about 1.
The exact distance ratio
\(2A_R(0)/(A_R(\ell)+\sqrt{A_R(\ell)^2-4\ell^2})\)
and its half power have modulus at most 2, and are
within \(2^{16}v^2 T^4\) of their ideal ratios:
differentiate their denominators on the same positive
normalized radicand disk. The large-site ratio differs
from one by at most \(2^5\mu\) on the half disk using
Cauchy's first derivative bound and argument \(\lambda\mu\).
The even spare bracket has normalized analytic profile
within \(2^{12}v^2T^2\) of one from the removable r²
cosine expansion; its smooth P5 factor is within
\(2^5 vT\). Also \(m=(\ell_y D_y/A_{R_y}(0))^2\)
has modulus <1/4 and normalized \(j_0(m)\) has sup
and first derivative ≤2 there directly from its
all-negative-coefficient beta series. These estimates
bound the complete physical relative ratio by \(2^8\)
on the disk, and its difference from the ideal only-small-site
model (with J0 when y is smaller) by \(2^{32}\delta T^6\)
on the half disk. The exact and ideal center ratios
are one; symmetrization in w gives even series.
Cauchy's quadratic coefficient difference is therefore
≤\(2^{74}\delta T^{14}\). The true fourth-and-higher
error, after division by \(\lambda^2\), is
≤\(2^{96}\delta^2 T^{16}\) by the same sup bound
and half-radius. Physical \(\lambda\le\delta\) lies
in the requisite smaller disk.
Include the bounded angular masses, profile errors,
retained damping error, and physical factor:
the normalized finite-box error is ≤\(2^{130}\delta T^{20}\)
(the ideal quadratic coefficient itself is bounded by
\(2^{10}(1+w^2)\) on this box). The sum with the angular
cut errors and O(lambda) wings is below
\(2^{160}\delta^{1/100}\), as asserted. The same finite
angle ideal integrals are exactly the previously verified
\(C_*\); no unrestricted analytic Taylor at large w is used.

## Finite integration budget after the log-square subtraction

On the positive simplex let \(M=2^{101}\), \(A=2^{160}\)
and \(\gamma=1/100\). The integrand \(|F-C_*|\) is bounded by
\(\sum_{j=1}^3\min(M,Ae^{-\gamma x_j})\), \(x_j=X,Y,Z\)
(use both overall bounds and \(\min(M,\sum q_j)
\le\sum\min(M,q_j)\)). For every coordinate the remaining
slice length is at most L. Thus its integral is at most
\[
 3L \int_0^\infty\min(M,Ae^{-\gamma x})dx
 =3LM(1+\log(A/M))/\gamma<2^{116} L .
\]
The negative-X tail gives at most
\(2^{100}\int_{-\infty}^0 e^{2X}(L-X)dX
 =2^{100}(L/2+1/4)\).
Add the explicit omitted original foreign shell
\(2^{92}(1+L)\) with its \(r^2\) already extracted.
Altogether after subtracting the shell term
\(\frac12 C_* r^2 L^2\), the remaining absolute shell
error is at most \(2^{117}r^2(1+L)\).
Integrate from zero to h and note that
\(\int r^2 L^2 dr=h^3(L_h^2/3+2L_h/9+2/27)\);
the two smaller explicit terms are covered easily by
the displayed final \(2^{120}h^3(1+L_h)\).
This is a finite bound for exact B or with its half-width
budget separately added. It does not rely on knowing
or bounding the sign of the next asymptotic coefficient.
