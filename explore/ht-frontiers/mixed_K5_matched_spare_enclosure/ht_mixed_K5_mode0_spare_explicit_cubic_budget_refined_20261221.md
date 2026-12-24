# Tighter finite cubic-log subtraction budget by positive sector constants

Same canonical real mixed 2244343341 mode zero, ordinary xy/xu
and half yu, as in ht_mixed_K5_mode0_spare_explicit_cubic_budget_20261221.md.
Keep its exact uniform core Taylor bound \(2^{160}\delta^{1/100}\)
with no changes to analytic expansion or domain. By improving only
coarse shell constants used in the slice integration, one obtains
for \(0<h\le2^{-16}\):
\[
 \left|I_{0,u}(h)-8\pi\sqrt\pi B h+
            \frac4{135\sqrt\pi}h^3 \log^2(1/h)\right|
       \le 2^{55}h^3(1+\log(1/h)).
\]
For instance at \(h=2^{-40}\) the explicit residual upper
is \(<2^{-59}\). This analytic residual guarantee excludes
any B-coefficient uncertainty: add \(8\pi\sqrt\pi h\) times
its chosen B half-width. These constants are still conservative,
and the earlier outward explicit finite cutoffs should be
compared at moderate h. No numerical fixed-period change.

## Improved uniform raw near3 bound and balanced alternative

Keep the main spare arc \(|t|\le\pi/3\), and split a
retained site's own near3 arc at radius \(5\pi/12\).
On the larger retained arc, \(P_0\le R/2\),
\(P_5\le16R\), \(P_3\le3R/(R^2+\phi^2)\), where \(\phi\)
is its deviation from anchor3. For the last, if \(q_R\ge1/2\),
use \(2(1-q_R)\ge R^2\) and
\(1-\cos\phi\ge .4\phi^2\) on this arc; if \(q_R<1/2\),
the denominator is at least one and \(R^2+\phi^2<3\).
At largest relative retained/spare angle \(3\pi/4\),
\(e^{-h}/r\le16 R/(r^2+R^2+\omega^2)\). To see it,
if \(q_rq_R\ge1/2\) use
\(1-\cos\omega\ge .30\omega^2\), giving a constant
better than 16, else use numerator≥1/2 and
\(r^2+R^2+\omega^2<8\). The half physical damping
uses the square root of this bound.
With the original x/y powers per height, integrate their
conditional Cauchy kernels as in the global proof.
For x the near-arc constant is at most
\((2/\pi)(1/2)^{3/2}\,16\sqrt3\cdot16\pi<320\);
for y it is at most
\((2/\pi)(1/2)^{3/2}\,16\cdot3\cdot4\pi<137\).
On the complementary retained angles the normalized physical
distance to \(rP_3\) is uniformly <44. Indeed for
\(\alpha=|\theta_i-\pi|\ge5\pi/12\), the distance from
the spare azimuth is at least \(\alpha-\pi/3\).
The ratio \(P_{\theta_u}(i)/P_3(i)\) is bounded by
\((1-\cos\alpha)/(1-\cos(\alpha-\pi/3))<22\);
the maximum is at \(\alpha=5\pi/12\) by the sine ratio
monotonicity. This also bounds finite \(q_R\) by monotonic
quotient. The exact ratio \(e^{-h_{iu}}/(rP_{\theta_u}(i))\)
is <2 because \(D_\theta\ge(1-\cos(\pi/12))/R>1/(32R)\),
\(|r\cosh h-D_\theta|\le r^2/R\), and \(r\le2^{-16}\)
keeps the relative change and \(1/\cosh^2h\) small.
Apply these ratios to the exact \(\nu\) angular height
density ≤1/2. Hence \(W_x<512,W_y<256\).

The original spare density on the main arc is bounded
by \(2^5 r^{3/2}/(r^2+t^2)^2\), since here \(P_0\le r/2\),
\(P_5\le4r\) and \(P_3\le3r/(r^2+t^2)\).
Combine with extracted \(r^{3/2}\), physical normalization
<2^8, the two W bounds, both orders, and the integral
on \(|t|>s/4\), at most \(2^6(r/s)^3\) after factoring
s/v. In the normalized \(F\) units this gives
\(|F_{\rm wings}|\le2^{38}r/s\) including the much smaller
leading Lorentz wing. On the symmetric inner chart the old
uniform normalized bound remains <2^20.
On the other hand independently drop both true balanced
transfers and J0, with height marginals whose constants
multiply to 1/2 as previously. The matched B profile has
two height constants ≤1/2. Thus for all \(s,v,r\) the
entire \(F\) is bounded by \(2^9(s/r)^2\) (both orders
and true plus leading included). If \(r/s\ge2^{-10}\)
this is ≤2^29; otherwise the positive wings plus symmetric
inner bound are <2^29. In particular
\(|F-C_*|\le2^{31}\), and the negative-X tail satisfies
\(|F|\le2^9e^{2X}\). No precision loss from a coarse
\(2^{100}\) geometric bound is needed in the simplex integral.

## Sharper outward foreign-angle constants

On spare near0 use \(|\theta_u|\le\pi/6\), retained near0
arcs \(|\theta_i|\le\pi/3\). There \(P_3(i)\le R_i/2\),
\(P_5(i)\le4R_i\), \(P_0(i)\le3R_i/(R_i^2+\phi^2)\)
by the same cosine estimates. For angles separated by at
most pi/2 inside this comparison, use
\(e^{-h}/r\le8R/(r^2+R^2+\omega^2)\), proved by
\(1-\cos\omega\ge.4\omega^2\) in the \(q_rq_R\ge1/2\)
case and the bound 1/2 otherwise. After replacing that
distance denominator by \(r^2+R^2\), integral
\(\int(R^2+\phi^2)^{-3/2}d\phi\le2/R^2\).
Thus the inside normalized coefficients are
<150 for \(W_x(r^2+R_x^2)\), <38 for
\(W_y\sqrt{r^2+R_y^2}\).
For the retained outside arc the separated normalized
damping is ≤\(4R\) (and \(2\sqrt R\) for the half
damping) by using the above \(<2\) correction to its
exact ideal limit, or directly the \(r\ll1\) distance
formula with \(1-\cos(\pi/6)>1/8\) and
\(e^{-h}\le (1+\cosh^{-2}h)/(2\cosh h)\).
For x, \(P_0\le R,\ P_3^{1/2}\le R^{-1/2}\),
and integrate P5 to pi: the normalized angular mass is
≤8. For y use \(P_0\le R\), and
\(\int P_3P_5\le4\pi R\) by splitting into the
two angular halves closer to 3 or 5 (one always
has distance ≥pi/4 and hence Poisson≤2R).
This gives angular mass ≤16. Thus one may use
\(W_x\le256/(r^2+R_x^2)\), \(W_y\le128/\sqrt{r^2+R_y^2}\)
on this spare arc including both retained subregions.
The preceding scale-free retained radial integral is
<16/r, exact angular spare near0 mass is
≤\(2 r^{3/2}(1+\log(1/r))\) by
\(P_3\le r/2,\ P_5\le r,\ P_0\le3r/(r^2+t^2)\)
and \(\int_{|t|\le\pi/6}(r^2+t^2)^{-1/2}dt
\le4(1+\log(1/r))\).
Thus the true near0 shell is ≤\(2^{29}r^2(1+\log(1/r))\),
with extracted damping powers and physical prefactor
included. All bounds are one-sided with positive factors.

On foreign u away both main arcs, \(P_0,P_3\le4r\).
Spare angular mass is then ≤\(64 r^{1/2}\,dr\)
after inserting the exact P5 integral. For retained
outside the smaller arcs of radius pi/12 around 0/3,
\(P_0,P_3\le16R\). Use the earlier universal
\(e^{-h}/r\le32R/(r^2+R^2)\) and integrate P5
to get \(W_x\le2^{14}R/(r^2+R^2)\) and \(W_y\le2^{14}\).
Within retained small arcs, separated damping is
≤32R or \(32^{1/2}R^{1/2}\); the near0/3
raw angular factors just estimated yield a constant
≤2^14 even allowing \(P_5\le16R\) and the other
nonpeaked ideal Poisson≤16R. Thus \(W_x\le
2^{16}(1+R/(r^2+R^2))\), \(W_y\le2^{16}\) globally
for foreign u. Retain s/v: the remaining normalized
radial integral is <4 using
\(R_x(1/2+\log(1/R_x))\) for the y-height integral.
Include \(r^{3/2}\), physical normalization, and
spare mass to get ≤\(2^{48}r^2\).
This gives complete foreign-angle shell upper
≤\(2^{49}r^2(1+L)\).

## Finite consequence

Use \(M=2^{31}\), \(A=2^{160}\), \(\gamma=1/100\)
in the same positive-log slice estimate:
\(3ML(1+\log(A/M))/\gamma<2^{48} L\).
Negative X costs \(2^9(L/2+1/4)\).
The explicit complete foreign shell just bounded is
≤\(2^{49}r^2(1+L)\). Thus subtracting \(C_*L^2/2\)
from the normalized shell leaves
≤\(2^{51}(1+L)\) in absolute value.
Integrate in r and include the known lower-log terms
from the exact integral of \(r^2L^2\) to obtain
the displayed \(2^{55}h^3(1+L_h)\) budget.
All estimates refer to exact original/matched support;
no unverified cold compact rerun or asymptotic sign
is used as a finite bound.
