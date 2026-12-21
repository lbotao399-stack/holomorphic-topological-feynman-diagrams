# Full physical mode-zero h³log coefficient as three exact matching faces

Canonical fixed scalar 2244343341, actual real moving projected
mode zero, ordinary xy/xu and half yu. This provides the exact
subleading coefficient as **convergent reduced angular/height
integrals** and one elementary constant. It does not evaluate
the two remaining finite-part integrals in named constants,
prove a sign of their sum, or update the fixed-period archive.

Notation and source proofs, all in the same normalization:

- ht_mixed_K5_mode0_spare_global_h3log2_20261221.md: full physical
  leading and h³log² terms, original conditional angular bounds.
- ht_mixed_K5_mode0_spare_even_remainder_20261221.md: uniform even
  angular bound on the exact main-normalized original density.
- ht_mixed_K5_spare_nonzero_modes_h3_log_20261221.md: anchor0
  exterior is o(r²log(1/r)) for the original full shell (not just
  its higher-mode difference).
- ht_mixed_K5_mode0_spare_comparable_h3_log_20261221.md:
  signed a face, exact \(C(a)\), and convergent
  \(\mathcal R=\int_0^1(C(a)+64/(45a))da\).
- ht_mixed_K5_mode0_spare_r_boundary_h3_log_20261221.md:
  signed b face \(K(b)\), and convergent
  \(\mathcal L=\int_0^1K(b)db+\int_1^\infty(K(b)+16/(15b))db\).
- ht_mixed_K5_mode0_spare_v_boundary_h3_log_20261221.md:
  exact one-site polar cutoff finite part \(M(v_0)\).

The conclusion is
\[
 I_{0,u}(h)=8\pi\sqrt\pi B h
 -\frac4{135\sqrt\pi}h^3\log^2(1/h)
 +\mathcal C_0 h^3\log(1/h)+o(h^3\log(1/h)),
\]
\[
 \boxed{\quad
 \mathcal C_0=
 \frac{\mathcal L}{18\sqrt\pi}
 +\frac{\mathcal R}{24\sqrt\pi}
 -\frac{4(4\log2-1)}{135\sqrt\pi}
 -\frac8{405\sqrt\pi}\quad } .
\]
The last constant arises from radial integration of the preceding
log-squared shell coefficient. The full moving angular sum has
the same log-squared coefficient and replaces \(\mathcal C_0\)
by \(\mathcal C_0+\mathcal D\), where \(\mathcal D\) is separately
proved for the exact positive higher-mode difference. Here the
additive nonmoving physical term is not assigned a spare cutoff.

## 1. One exact normalized angular shell density

Use heights \(r=R_u,\ s=\min(R_x,R_y),\ v=\max(R_x,R_y)\).
At each \(r,s,v\) let \(\Delta(r,s,v)\) be the actual positive
mode-zero shell angular density **inside the fixed spare anchor3
arc** \(|\theta_u-\pi|\le\pi/3\), summed over both retained
orders, minus the exact matched leading density with the full
Lorentz angular probability and both orders. Both densities are per
\(dr\,ds\,dv\); the retained \(\nu\) measures, exact \(h_{xy}\),
and the physical prefactor stay fixed in this definition.
All omitted actual u-near0 angles contribute \(o(r^2\log(1/r))\)
per dr by the scaled angular convolution proof cited above.
All other actual foreign u angles contribute \(O(r^2)\) by the
original conditional angular bounds in the global proof.
They therefore do not contribute at this order. No other
part of the leading density is omitted.

Put \(X=\log(s/r),\,Y=\log(v/s),\,Z=\log(1/v)\),
\(L=\log(1/r)=X+Y+Z\), and define
\[
 F(X,Y,Z)=\frac{s v}{r^2}\Delta(r,s,v).
\]
Here \(Y,Z\ge0\), with X possibly negative. The angular shell
divided by \(r^2\), except the harmless actual foreign
directions, is exactly \(\int_{Y,Z\ge0}F(L-Y-Z,Y,Z)dYdZ\).
The transformation has unit log-coordinate Jacobian:
\(ds\,dv=sv\,dY\,dZ\) in absolute value at fixed r.
In particular no signed density from two different retained
ratio supports is combined.

Two bounds used below follow directly from the cited earlier
physical estimates. First \(F\) is uniformly bounded on its
physical domain for sufficiently small r, and
\[
              |F(X,Y,Z)|\le C e^{2X}\quad(X\le0).
\]
Indeed original near3 normalized retained angular masses are both
bounded, as is the true spare Lorentz-envelope integral; the
leading angular mass is bounded too. With retained damping
≤s/v this yields \(C(s/r)^2\). For large positive X use the
normalized symmetric inner bound, below, plus the following
actual and leading wings. For \(s\ge16r\), cutting the true
and leading angular integrals at \(|t|\le s/4\), \(t=\theta_u-\pi\),
loses at most \(C(s/v)(r/s)^3\) per dr ds dv in either.
The true bound uses the already proved uniform original conditional
retained angular masses and \(r^3/(r^2+t^2)^2\), and the leading
one is the exact matched Lorentz profile. Consequently the
normalized error from making this symmetric inner cut is
\(O(r/s)=O(e^{-X})\). Boundaries of the fixed spare arc have
already been accounted for by its positive wings and the actual
foreign estimate, not by matching a divergent angular extension.

## 2. Quantitative decay in the common log-simplex core

Let
\(\lambda=r/s,\ \mu=s/v,\ \delta=\max(\lambda,\mu,v)\)
and \(C_*=-8/(45\sqrt\pi)\).
We establish the uniform bound for all X,Y,Z sufficiently large:
\[
 |F(X,Y,Z)-C_*|\le C\delta^\gamma
 \le C(e^{-\gamma X}+e^{-\gamma Y}+e^{-\gamma Z})
 \quad\text{for some fixed }\gamma>0.
\]
This is the strengthened domination that a merely pointwise
height-triangle limit cannot supply for the next coefficient.

First use the physical symmetric inner cut just described.
Write \(w=t/r\). Averaged under w→−w, the true-to-leading
ratio minus one is, after division by \(\lambda^2\), at most
\(C(1+w^2)\) uniformly, by the exact even bound with \(\eta=s/4\).
The Lorentz angular weight is \((2/\pi)(1+w^2)^{-2}\).
The remaining normalization is the bounded relative retained
damping \(e^{-h_{xy}}/(s/v)\) times true \(\nu\) angle densities
per respective heights. Near either main retained ideal anchor
use signed rescaled coordinates z,z'; each density has majorant
\(C(1+z^2)^{-3/2}\), and the complementary angular mass is
\(O(R_i)\) per height. These are the previous elementary
Poisson bounds. Consequently removing \(|w|,|z|,|z'|>T\),
where \(T=\delta^{-1/100}\), has normalized error
\(O(T^{-1}+v)\), **without** regularity or angular correction
assumptions outside that cutoff. Within the finite box
\(vT,\lambda T\to0\), so it lies in the fixed retained
arcs and in the symmetric inner spare cut when \(\delta\)
is sufficiently small. For the limiting angular integral
the same tails are controlled by these majorants (or directly
their polynomial moment formulas).

We give uniform relative expansions on this box with explicitly
polynomial losses in T. The retained angular density per
rescaled angle differs relatively from
\((8\pi)^{-1}(1+z^2)^{-3/2}\) by \(O(vT^2)\):
expand the two smooth other Poisson denominators about the
anchor (relative change \(O(vT)\)), and use the dominant
denominator \(2(1-\sqrt{1-R^2}\cos(Rz))
=R^2(1+z^2)[1+O(R^2(1+z^2))]\).
If both retained sites are at anchor3, their relative
damping tends to \(1/(1+z'^2)\) with absolute error
\(O(\mu T^2+v^2T^4)\). In fact exact rescaled denominator is
\(2[1-q_s q_v\cos(s z-v z')]/v^2\), equal to
\(1+\mu^2+(\mu z-z')^2+O(v^2T^4)\).
Recover \(e^{-h_{xy}}/\mu\) by \(2/(A+\sqrt{A^2-4\mu^2})\);
its derivative in A is uniformly bounded there since A is bounded
away from zero and \(\mu\) is small. If retained anchors differ,
their relative damping is \(O(v^2)\) by angle separation.
If both retained at anchor0, the symmetrized normalized ratio
is \(O(r^2(1+w^2))\) before dividing by \(\lambda^2\):
their spare-3 denominators \(D_\theta(i)\) are uniformly
\(\Omega(1/R_i)\) and their first and second ideal-angle log
derivatives bounded independently of height. Thus
\(|r\cosh h_{iu}-D_\theta|/D_\theta=O(r^2)\) and
\(e^{-2h_{iu}}=O(r^2 R_i^2)\). The spare smooth factors have
the same even Taylor bound, so the angular normalized
same-anchor0 term is \(O(s^2(1+w^2))\) and hence negligible
with a positive power of \(\delta\). These statements on the
growing box follow by taking \(\delta\) small enough so the
angles are separated by fixed margins.

For the only remaining case both at anchor3, here are details
of the simultaneous Taylor error estimate. Keep physical
s,v and real cuts z,z',w fixed and use complex \(\lambda\)
with radius \(c/T^4\), setting \(r=s\lambda\).
For either retained height R, write \(\ell=r/R\)
(\(\ell=\lambda\) or \(\mu\lambda\)).
The distance relative to \(rP_3(i)\) is exactly
\[
 D_R(\ell)=\frac{2A_R(0)}
                {A_R(\ell)+\sqrt{A_R(\ell)^2-4\ell^2}},\quad
 A_R(\ell)=\frac{2[1-\sqrt{1-R^2}\sqrt{1-R^2\ell^2}
                             \cos(Rz-R\ell w)]}{R^2}.
\]
On that disk, expansion of cosine and square roots gives
\(A_R(\ell)=1+\ell^2+(z-\ell w)^2+O(v^2T^4)\).
For example each product remainder is bounded by
\(C R^2(1+|\ell|^4+|z-\ell w|^4)\) after dividing by R²,
using the convergent Taylor series on \(RT\ll1\).
Its ideal value starts at \(A=1+z^2\ge1\) and varies by
\(O(|\ell|T^2+|\ell|^2T^2)\); all square-root branches
are therefore analytic, relatively close to their
positive center, for small fixed c and \(\delta\).
The displayed ratio and its half-power are uniformly
bounded, with modulus away from zero; change induced by
the \(O(v^2T^4)\) denominator error is also \(O(v^2T^4)\).
The large-radius ratio differs from one by \(O(\mu)\)
on a slightly smaller disk, by Cauchy on its own \(\ell\)
disk and the argument \(\ell=\mu\lambda\).
The normalized original spare smooth factors E and P5,
at \(t=rw\), differ from one by \(O(v^2T^2+vT)\)
on this disk: after dividing its removable r² the
cosine denominator is relatively \(1+O(r^2T^2)\),
and \(1+q_r\sin(rw)\) differs by \(O(|r|T)\).
Finally \(m=(\ell_y D_{R_y}/A_{R_y}(0))^2\) is small
and \(j_0(m)\) analytic with uniformly bounded derivatives.
When y is large this factor differs from one by \(O(\mu^2)\);
when y is small, comparing to the ideal A gives
\(O(v^2T^4)\). All constants on this growing box are absolute
once fixed compact arcs are chosen.

Consequently the full true-to-leading ratio on a common
disk of radius \(c/T^4\) differs by \(O(\delta T^6)\) in
uniform sup norm from the model retaining only the ideal
smaller-site ratio (and its exact J0 when y is smaller).
Both ratios equal exactly one at lambda=0; symmetrization
in w makes them even in lambda. Cauchy bounds their
quadratic coefficient difference by \(O(\delta T^{14})\).
The fourth-order remainder of the true even series
after dividing by \(\lambda^2\) is
\(O(\lambda^2 T^{16})\), by the same disk radius and
uniform sup bound on a fixed smaller disk.
The ideal quadratic coefficient is exactly the polynomial
\(C_p(z,w)\) in the mesoscopic proof, and grows at most
\(C(1+w^2)\). Including relative angular profiles and
retained damping, a generous bound \(O(\delta T^{20})\)
covers all finite-box errors in the matched angular integral.
Together with the controlled angular tails and O(lambda)
wings this proves the claimed positive power decay (for
example \(\gamma=1/100\)). Its limit C_* is the exact
both-orders angular coefficient already computed:
the integrals in w, z, z' give \(-8/(45\sqrt\pi)\)
*before* height triangle integration.

## 3. Face limits and log-simplex matching

For fixed X (including negative), let Y,Z→∞; the physical
limit is \(F_X(X)= b K(b)/(6\sqrt\pi)\), \(b=e^X\).
The r-face proof computes precisely this angle limit:
fixed b, both retained near-anchor scales, conditional
angle tails bounded by genuine normalized original measures.
Radial conversion db=b dX accounts for the b factor.
For fixed Y, let X,Z→∞; the limit is
\(F_Y(Y)=a C(a)/(8\sqrt\pi)\), \(a=e^{-Y}\).
This is the comparable-height proof before its da dα
integrations, and uses da=-a dY once. For fixed Z, let X,Y→∞;
the limit is \(F_Z(Z)=-(16\sqrt\pi/15)v\,m(v)\),
\(v=e^{-Z}\), \(m(v)\) the height density of \(P_3 d\nu\).
The v-face proof computes exactly this small-retained local
correction with the large site left at true fixed height,
and the change dv=-v dZ gives its Jacobian. These face
limits hold pointwise for almost every fixed face parameter
and with the other two log variables independently tending
to infinity; the fixed-angle dominated calculations did
not require a prescribed relation between those two rates.
The full exact F used here includes leading Lorentz wings;
the three stated face proofs use that same leading
subtraction on their own height support.

Elementary matching: on X<0 write Y∈[0,L-X] and
Z=L-X-Y. For each fixed negative X the scaled Y average
divided by L tends to \(F_X(X)\), by dominated convergence
in \(Y/(L-X)\). Use \(C e^{2X}(1+|X|/L)\) to integrate
over negative X. On X,Y,Z≥0 subtract \(C_*\);
its exact triangular integral before subtraction is
\(C_* L^2/2\). Fix H>0. The three boundary strips
where one variable≤H give, after division by L, limits
\(\int_0^H(F_i-C_*)\) along their respective faces,
again by the pointwise face limits and dominated averages
along the other two coordinates. Intersections of any two
strips have area O(H²) and F bounded, so vanish after
division by L. The core where all coordinates exceed H
has error \(\le C L e^{-\gamma H}\) by Section 2 and
direct integration of the three exponential distance
weights over the triangle. Now send H→∞. This proves:
\[
 \frac{\text{matched shell}}{r^2}
 =\frac12 C_* L^2+
 L\left(\int_{-\infty}^0F_X
            +\int_0^\infty(F_X-C_*)
            +\int_0^\infty(F_Y-C_*)
            +\int_0^\infty(F_Z-C_*)\right)
 +o(L).
\]
Core decay also bounds the positive-coordinate outer tails
of the three fixed-face differences by an integrable
exponential. The negative-X charge is integrable by its
\(e^{2X}\) bound. Thus this matching has no
unjustified exchange of infinite finite parts.

The bracket above is
\(\mathcal L/(6\sqrt\pi)+\mathcal R/(8\sqrt\pi)
  -4(4\log2-1)/(45\sqrt\pi)\) by the three exact face
computations. Add the previously controlled actual foreign
angles \(o(r^2L)\), and integrate in r.
The exact integral of \(r^2\log^2(1/r)\) from 0 to h is
\(h^3[L_h^2/3+2L_h/9+2/27]\), \(L_h=\log(1/h)\).
Hence the extra \(C_*/9=-8/(405\sqrt\pi)\) at h³log.
The normalized shell remainder o(L) is integrable into
\(o(h^3L_h)\) by its definition and the positive scalar
weight r². This proves the displayed complete mode-zero
coefficient decomposition.
