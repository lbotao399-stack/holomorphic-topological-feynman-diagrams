# Sharp global rate of ordinary positive mode0 degree truncation

> **Physical edge assignment correction.** The pinned physical implementation uses the half edge on `y–u`, not `x–u`, with ordinary edges `x–y` and `x–u`. The old two-critical-pair constant below is not certified for that physical assignment. This file is preserved as provenance for its stated edge assignment; see [the correction and scope](PHYSICAL_EDGE_ASSIGNMENT_ERRATUM.md).


Canonical fixed real mixed K5 at Schwinger 2244343341, physical
mode0 only. This is the actual leading error for the exact positive
Neumann pair-degree truncation, not the generic weighted HS rate,
not a finite-degree numerical enclosure, and not a claim about
other approximation methods or the deformed tube.

Use the normalized projected chart and pair kernels F_xy,F_yu,G_xu
of the verified mode0 checker (F ordinary, G half). Let F_K,G_K be
the genuine positive truncations with terms j=0,...,K-1 in the
geometric/averaged arcsine expansion. Let I,I_K denote the complete
actual mode0 and its truncation with physical factor 8 pi sqrt(pi)
(the analytic base and other modes are excluded). Then
[
 I-I_K=\frac{C_*}{K}+o(K^{-1}),\qquad
 C_* =\frac{2\sqrt\pi}{3}\left[1+
      \sum_{j\ge0}\frac{B(2j+1,1/2)}{(2j+1)(2j+3)}\right].
]
Exact rational replay bounds C_* in
[2.1205334554786718,2.1206236039553681].
The leading obstruction is two sites simultaneously near
one shared ideal anchor, not an ordinary compact coincidence.
This is a sharp rate for this particular positive approximation,
not a lower bound on what weighted quadrature could achieve.

## Kernel defect and the critical directions

On S^5, lift a projected point p to ξ=(p,Rω), with ω uniform on
S³. Each pair operation already independently averages the angle;
do not replace the physical three-site product by a common
unprojected orientation integral. For the one defective ordinary
pair it is legitimate to lift its two site arguments while leaving
the other factors as functions of the projected points. Its defect
has exact unprojected kernel
[
 2|\xi-\eta|^{-2}
    \left(1-\frac{|\xi-\eta|²}{4}\right)^K .
]
This follows since F is half the Laplace resolvent in
S=(1+xi dot eta)/2. The half defect is pointwise at most
(c_K\Delta F_K), (c_K=\binom{2K}{K}/4^K\le (K+1)^{-1/2}),
by positivity and monotonicity of the arcsine moments.
The actual difference telescopes with nonnegative terms:
[
 I-I_K=(8\pi\sqrt\pi)\int[
 \Delta F_{xy}F_{yu}G_{xu}
 +F_{xy,K}\Delta F_{yu}G_{xu}
 +F_{xy,K}F_{yu,K}\Delta G_{xu}]\prod_i d\mu_i.
]
All end factors remain bounded by their untruncated kernels;
on any fixed strict support F_K tends monotonically to F.

At a shared boundary anchor, the lifted site density against
probability Haar S^5 is asymptotic to (a_i |z|^{-2s_i})
in a tangent five-vector z. Indeed its projected formula is
[
 \rho_{p,q}(x,y)=2^{-1-(p+q)/2}
 (1+x)^{-p/2}(1-x)^{-q/2}(1-y)^{-1}.
]
The anchor exponents at (-x,+x,+y) for three roles are
(s_x=(3/2,1/2,1),s_y=(3/2,1,1),s_u=(1/2,2,1)).
Two critical ordinary defective pairs have shared exponent sum 3:
xy at negative x, and yu at positive x.
Their leading third-site interaction limits are respectively
[
 M_{-,u}=\frac1{\sqrt2}\int \frac{d\mu_u(p)}{(1+p_x)^{3/2}},
 \qquad
 M_{+,x}=\frac1{\sqrt2}\int \frac{d\mu_x(p)}{(1-p_x)^{3/2}}.
]
In fact at an ideal endpoint a, B=0 and the full/half pair
product with a third point is
(F(a,p)G(a,p)=1/[\sqrt2(1-a\cdot p)^{3/2}]).
The third exponent at either retained critical anchor is only 1/2,
hence these limiting integrals are finite.

## Uniform control in the critical pair limit

Write (R,t) for spare or third-site height and tangential planar
coordinate in a fixed small common ideal cap. Then r=sqrt(R²+t²),
(d\sigma\asymp R³dRdt) and (\rho_k\asymp r^{-2s_k}).
For the critical paired directions the third has s_k=1/2,
so ρ_k d sigma <= C R² dR dt there. Uniformly in both paired
positions p,q in that cap the third-site F product G has factors
bounded by (C/[R²+(t-t_p)^2]) and
(C/[R²+(t-t_q)^2]^{1/2}). This follows from the exact
(4Q=R_i²+R_j²+|p_i-p_j|²), F<=1/Q,
G<=sqrt(F/2). The R² cancels the first denominator crudely;
integrating the remaining inverse square root over 0<R<delta,
|t|<delta is O(delta) uniformly in t_q (maximum when centered).
All other third directions have ordinary domination by their
finite one-site masses after separation. Consequently the
third integrated kernel is bounded on a critical two-site
cap and tends to the stated M by uniform integrability.
For the yu term the extra F_xy,K also tends uniformly to
F_xy away from that small third cap; it has the same uniform
positive domination inside it.

## Five-dimensional rescaling and exact universal convolution

In a fixed local tangent chart at a critical anchor on the lifted
S^5, scale z,w by K^-1/2. Haar chart density tends to (1/|S^5|=1/\pi^3)
for each site. The tangent rescaled defect tends to
(2K e^{-|z-w|²/4}/|z-w|²); the two density powers supply K^3
and the two volume measures K^-5. Thus multiply the original
integral by K. Dominated convergence holds because the ambient
sphere chord is at least its tangent-coordinate difference,
so the limiting Gaussian Riesz integrand, times bounded
chart and third factors, also dominates the rescaled integrands.
Its integral is finite by the following explicit convolution.
For a,b in (0,5/2) with a+b=3,
[
 \int_{\mathbb R^5}|x|^{-2a}|x-z|^{-2b}dx
 =\frac{\pi^{5/2}\Gamma(5/2-a)\Gamma(5/2-b)\Gamma(1/2)}
        {\Gamma(a)\Gamma(b)\Gamma(2)}|z|^{-1}.
]
This follows by two positive heat-power Laplace representations,
Gaussian completion of square and beta substitution. For
a=b=3/2 its prefactor is 4 pi²; for a=1,b=2 it is pi⁴/2.
The remaining Gaussian integral (int_{\mathbb R^5}
 e^{-|z|²/4}|z|^{-3}dz=16\pi²/3) is radial elementary.
At the negative xy anchor the two site density constants
are 1/4 and 1/8; at positive yu they are 1/16 and 1/4,
obtained by (1\pm p_x\sim|z|²/2\) at the chosen anchor
in the exact density. Including (2/\pi^6) from kernel and
Haar, the respective coefficients before physical normalization
are ((4/(3\pi²)) M_{-,u}) and (M_{+,x}/12).

## All other defect sectors are lower order

Use disjoint small ideal caps, and two nested radii if needed.
If a defective pair lies at separated ideal directions, its
projected D=(1-z dot z')/2 is bounded below, and its defect
is exponentially small times the full corresponding nonnegative
kernel. The same holds if one lies in a smaller ideal cap
and the other outside its greater cap, except for the
same-cap scales analyzed below. Away from all smaller caps
the paired densities are bounded, and the third integral is
uniformly bounded. For the latter assertion near the paired
region, weights have area R³; with one full and one half
nondefective factor the crude R^-3 already cancels. With two
full factors, use one bound R^-2 and integrate
(R/ [R²+(t-t_0)^2]) in t, whose integral is at most pi.
Third anchor neighborhoods separated from both paired positions
have finite total mass. Thus outside shared ideal cap contributions
are O(K^-3/2) by the ordinary compact defect integral, or
O(K^-2) for the half defect.

Inside one ideal cap, write r<=s for the two paired dyadic scales,
and (g=5-2s_k>0) for the third site mass exponent. Write alpha,beta
for the powers of distance singularities from third to the
smaller and larger paired site, respectively. Thus alpha+beta=3
for ordinary defect, =4 for half.

* Comparable paired scales. The third contribution for third
  scale comparable to r is O(r^(g-alpha-beta)): its area
  contains R³ and the attached factors can be estimated by
  (R^{-\alpha-\beta}) if alpha+beta<=3; for alpha+beta=4
  use the same R times Lorentz-t integral argument just given,
  uniformly in the paired positions. Pay the overall r^(-2s_k)
  factor from the third density. For third scale separated from r
  use the height/tangential separation bound on Q and sum the
  dyadic powers. Total third factor is bounded by
  (C(1+|\log r|)(1+r^{g-\alpha-\beta}));
  a log is only needed if an exponent for the summed dyadic
  variable is zero. The two paired site weights are O(r^(-2(s_i+s_j))).
  Integrating the lifted defect in the ghost second site gives
  (C \min(r³,K^{-3/2})), uniformly in the first site,
  by a 5D tangent radial integral of
  (|z-w|^{-2}e^{-cK|z-w|²}). Include the first site's r^5 volume.
  Thus the net before half credit is
  (C r^{8-2(s_i+s_j)}(1+r^{g-\alpha-\beta})
     (1+|\log r|)\min(1,(Kr²)^{-3/2})).
* Separated paired scales r<<s. The lifted defect is
  (O(s^{-2}e^{-cKs²})). For the third site at a scale comparable
  to r or s use the previous fixed-center area/distance argument;
  farther scales give simply their volume times distance powers.
  Summing the third scales therefore gives at most
  (C(1+|\log s|+\log(s/r))
  (1+s^{g-\alpha-\beta}+s^{-\beta}r^{g-\alpha})).
  Multiply the two paired masses r^(5-2s_i)s^(5-2s_j).
  The r sum is geometric, even in its last term: in every
  stated actual noncritical and half case
  (5-2s_i+g-\alpha\ge2).
  Thus the resulting s power is the same as in the comparable
  estimate, using exponential cutoff instead of its minimum.

For noncritical ordinary cases the effective r exponent before
the minimum is >=3; summed defects are
(O(K^{-3/2}(1+\log K)^2)). For all half-edge cases the exponent
is >=2, and the extra c_K gives a total
(O(K^{-3/2}(1+\log K)^2)) as well. For example the potentially
worst ordinary noncritical pos-xy case has sums
s_x+s_y=1.5, g=1, alpha+beta=3, giving exponent 5-2=3;
neg-yu gives 4-1=3. The worst half cases neg-xu and pos-xu
give exponents 4-2=2 and 3-1=2. Cases with all scales away
from the anchors are integrable as above. These estimates
suffice for o(K^-1) without assigning a finite optimal constant.
The two critical ordered pair overlaps with the third also
near the anchor are included in the bounded L limit, with
their third-cap contribution vanishing uniformly with its size.

## Exact third-site moments and portable coefficient replay

The positive series
[
 \int_{-\sqrt{1-x²}}^{\sqrt{1-x²}}
 \frac{1-x²-y²}{1-y}dy
 =\sum_{j\ge0}\frac{4(1-x²)^{j+3/2}}{(2j+1)(2j+3)}
]
follows by integrating the positive even geometric expansion.
In the negative case the remaining integral has weights
(1+x)^-2(1-x)^-2. Its series reduces using
(4^j B(j+1/2,j+1/2)=\pi\binom{2j}{j}/4^j).
The scalar sum of (\binom{2j}{j}/4^j\) against
1/[(2j+1)(2j+3)] equals pi/8: integrate
half of (1-t²) times their generating function at t².
After site normalization this gives (M_{-,u}=\pi/16).

In the positive case the corresponding weights are
(1+x)^(-3/2)(1-x)^-2. The beta duplication relation
(4^j B(j+1,j+1/2)=B(2j+1,1/2)) gives
[
 M_{+,x}=\pi^{-1}\sum_{j\ge0}
              B(2j+1,1/2)/[(2j+1)(2j+3)] .
]
Combining the two critical contributions and the physical
factor 8 pi sqrt(pi) gives C_* in the statement.
The series tail from N onward is at most
(B(2N+1,1/2)/[2(2N+1)]) by monotone Beta and exact telescoping.

Replay:
  python3 ht_mixed_K5_mode0_positive_truncation_leading_replay_20261221.py
SHA d62d63c197127314af4796ddc76a0178a8a370dee1d2f4e78d7076c6035e0b80.
It uses exact rational beta recurrence, independent pi bounds
and integer square roots; EXIT0 with the displayed interval.
No finite K error is claimed from the asymptotic alone.
