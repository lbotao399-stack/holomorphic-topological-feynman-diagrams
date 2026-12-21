# Full physical mode-zero spare h³ log² coefficient, with exhaustive outer charges

Canonical fixed graph scalar 2244343341, original real moving
mode zero with ordinary xy/xu and half yu. Let \(I_u(h)\) be its
positive integral on \(R_u<h\), with **no retained cutoff**. Let
\(B=\iint e^{-h_{xy}}d\nu(x)d\nu(y)\), where
\(d\nu=(2/\pi)(P_0P_3)^{3/2}P_5dA\) is the reduced leading
coefficient measure. Then
\[
 \boxed{\ I_u(h)=8\pi\sqrt\pi B h
  - \frac{4}{135\sqrt\pi}\, h^3(\log(1/h))^2
  +o\!\left(h^3(\log(1/h))^2\right)\ .\ }
\]
This is for the actual spare-height deformation of the real
mode-zero moving integral. It is not an exact value of the
fixed period, an all-mode result, a bound on the remaining
o-term at practical h, or a claim about a complex angular tube.

## 1. Uniform elementary geometry and conditional original angular bounds

Write \(r=R_u,\ s=\min(R_x,R_y),\ v=\max(R_x,R_y)\).
The original normalized site measures are
\((2/\pi)P_0^{a_i}P_3^{b_i}P_5 dA\) with powers
\((a_i,b_i,1)=(3/2,1/2,1),(3/2,1,1),(1/2,2,1)\).
The full multiplicative factor is
\(128\sqrt\pi\,e^{-h_{xy}}e^{-h_{xu}}e^{-h_{yu}/2}J_0\).
Height-area measure is \(dR\,d\theta/R^2\).
Use signed intrinsic angle distance in \([-\pi,\pi]\).
Uniformly for arbitrary heights and such angular difference \(\omega\),
\[
 P_a\le C R/(R^2+\omega_a^2),\quad P_a\ge R/4,\qquad
 e^{-h_{iu}}\le C rR_i/(r^2+R_i^2+\omega_{iu}^2).
\]
For the last, the numerator of \(\cosh h_{iu}\) is
\(1-q_r q_{R_i}\cos\omega\), \(q_R=\sqrt{1-R^2}\).
If \(q_rq_{R_i}\ge1/2\), use
\(1-q_rq_{R_i}\ge(r^2+R_i^2)/2\) and \(1-\cos\omega\ge
2\omega^2/\pi^2\). Otherwise its positive lower bound is
at least 1/2, enough since \(r^2+R_i^2+\omega^2\) is bounded.
The same argument yields the Poisson bound, and \(e^{-h}\le
(\cosh h)^{-1}\). In particular separated fixed angles give
\(e^{-h_{iu}}\le CrR_i\). The retained factor always satisfies
\(e^{-h_{xy}}\le s/v\).

For fixed u define \(W_x(R_x;u)\,dR_x\) and \(W_y(R_y;u)\,dR_y\)
by integrating each original retained angular measure, including
its own damping divided by \(r\) and \(r^{1/2}\), respectively.
The retained distance ratio and \(J_0\le1\) can then be
bounded independently, **without replacing conditional angular
damping by a height-only approximation**. Fixed arcs used
below have uniform width: take u-near-3 radius pi/3, u-near-0
radius pi/6, and other u angles as the disjoint complement.
For retained near-3 in the first case take a bigger arc
radius between pi/3 and pi/2; for retained near-0 in the
second case take an arc radius between pi/6 and pi/2.
For the foreign-u case, retained small arcs of radius pi/12
around 0 and 3 are separated from all those u directions.

**u near anchor3.** For retained sites in the larger anchor3 arc
write \(\phi=\theta_i-\pi\); all other original Poisson factors
there are \(O(R_i)\). Their original angular densities per
dR are at most \(C R_x/\sqrt{R_x^2+\phi^2}\) and
\(C R_y^{3/2}/(R_y^2+\phi^2)\). After adding their
distance factors divided by the indicated r powers:
\[
 W_x \text{ integrand}\le
 \frac{C R_x^2}{\sqrt{R_x^2+\phi^2}
                      (R_x^2+r^2+(\theta_x-\theta_u)^2)},\quad
 W_y \text{ integrand}\le
 \frac{C R_y^2}{(R_y^2+\phi^2)
                      \sqrt{R_y^2+r^2+(\theta_y-\theta_u)^2}}.
\]
In x bound the first denominator by \(R_x\) from below
and integrate the translated Cauchy kernel, giving \(O(1)\).
In y bound the last denominator by \(R_y\) and integrate the
untranslated Cauchy kernel, also \(O(1)\). Treat a translated
circle distance on the full circle if its local angle coordinate
wraps; its integral is bounded by the full real-line Cauchy integral.
For retained outside the larger arc use fixed-angle separation
and thus normalized damping \(O(R_i^{p_i})\), \(p_x=1,p_y=1/2\).
Near retained anchor0 the remaining integrated angular bound is
\(C R_i^2\int(R_i^2+\phi^2)^{-3/2}d\phi=O(1)\);
near retained anchor5 it is
\(C R_i^2\int(R_i^2+\phi^2)^{-1}d\phi=O(1)\);
away all ideal anchors it is trivially bounded.
We have established **uniform** \(W_x,W_y\le C\).

The original spare profile near anchor3 is bounded by
\(C r^{3/2}/(r^2+t^2)^2\,dr\,dt\) with \(t=\theta_u-\pi\).
Multiply by the extracted damping \(r^{3/2}\).
For \(s>16r,\ |t|>s/4\) in this spare arc, integrate
\(r^3/(r^2+t^2)^2\) over both outer wings, giving \(C(r/s)^3\).
Retained v integration with \(s/v\) produces
\(C s(1+\log(1/s))\,ds\).
The resulting s integral is \(O(r^2(1+\log(1/r)))\) per dr.
For \(s\le16r\) even the full spare angle mass has a uniform
bound per dr after extracting the damping and integrating t:
\(\int_\mathbb R r^3/(r^2+t^2)^2dt=\pi/2\).
The small-s retained integral again is \(O(r^2(1+\log(1/r)))\).

**u near anchor0.** For retained angular directions near 0,
the original per-height densities are at most
\(C R_x/(R_x^2+\phi^2)^{3/2}\) and
\(C R_y^{3/2}/(R_y^2+\phi^2)^{3/2}\).
Add extracted dampings, but bound their denominators below by
\(r^2+R_i^2\) without angular restriction. Integrating over
\(\phi\) gives \(W_x\le C/(r^2+R_x^2)\) and
\(W_y\le C/\sqrt{r^2+R_y^2}\). For retained outside the
near-0 larger arc, separation and the original nonzero angle
powers give bounded profiles (check anchor3 exponents
\(R_x^2\int(R_x^2+\phi^2)^{-1/2}d\phi\) and
\(R_y^2\int(R_y^2+\phi^2)^{-1}d\phi\), and anchor5 as above).
These are included by enlarging C in the previous two bounds.
Then
\[
 \int_0^1\!\!\int_0^1
 \frac{\min(R_x,R_y)/\max(R_x,R_y)}
      {(r^2+R_x^2)\sqrt{r^2+R_y^2}}\,dR_x\,dR_y
 \le C/r .
\]
Scale both heights by r, then enlarge to the full positive
quadrant. For smaller variable \(a<1\) the larger-variable
integral gives \(O(1+|\log a|)\) times \(O(a)\);
for \(a\ge1\) it yields \(O(a^{-2})\) in either order.
This proves finiteness of the scale-free integral.
The original u arc angular density per dr is at most
\(\int C r^{3/2}(r^2+t^2)^{-1/2}dt
=O(r^{3/2}(1+\log(1/r)))\).
With the extracted \(r^{3/2}\) and retained \(O(1/r)\),
the full contribution is \(O(r^2(1+\log(1/r)))\) per dr.

**Foreign u away both 0 and 3.** For retained near 0 or 3,
separation adds \(R_i^{p_i}\) as above and the profiles are
uniformly bounded. Else \(P_0,P_3=O(R_i)\), and the only
possibly peaked \(P_5\) gives original angular densities at
most \(C R_x/(R_x^2+\phi_5^2)\) and
\(C R_y^{3/2}/(R_y^2+\phi_5^2)\).
Add extracted dampings and integrate: uniformly
\(W_x\le C(1+R_x/(r^2+R_x^2))\), \(W_y\le C\).
The remaining retained \(s/v\) gives a uniformly bounded
radial charge, since at fixed \(R_x\) its other-height
integral is \(R_x(1/2+\log(1/R_x))\), and
\(R_x^2/(r^2+R_x^2)\le1\).
The original spare area times \(P_0^{1/2}P_3^2\) is
\(O(r^{1/2})dr\,d\theta\); integrate remaining \(P_5\)
over full circle to pi as a positive upper. With \(r^{3/2}\)
extracted, the entire foreign term is \(O(r^2)\,dr\).

Thus all actual terms except the anchor3 inner
\(s>16r, |t|\le s/4\) are \(O(r^2(1+\log(1/r)))\) per dr.
For its matched leading density, dropping \(s\le16r\)
also costs this order because \(\nu\) has bounded height
marginals. The leading Lorentz wings \(|t|>s/4\) cost
\(O((r/s)^3)\) times the retained measure, hence same order.
These bounds show the true remainder at scale \(r^2\log^2\)
is entirely captured by the matched inner difference.

## 2. Uniform dominating bound and exhaustion of height triangle

Use the exact symmetric inner estimate and notation from
[ht_mixed_K5_mode0_spare_even_remainder_20261221.md](ht_mixed_K5_mode0_spare_even_remainder_20261221.md) with
\(\eta=s/4\). At each retained pair on this inner region
the true-to-leading ratio, averaged over t and -t, differs
from 1 by at most \(C(r^2+t^2)/s^2\) uniformly in angles.
Write \(w=t/r\). The leading spare angular law is
\(2\,dw/[\pi(1+w^2)^2]\), and the preceding difference
divided by \((r/s)^2\) is dominated by \(C(1+w^2)\).
Their product has integrable full-line majorant. Extend by
zero outside \(|w|\le s/(4r)\) when taking the limit.

For retained measure \(\nu\), split its angle into fixed
disjoint arcs around 0 and 3 and their complement. The
complement has height marginal \(O(R)\): there \(P_0,P_3
=O(R)\), and integrate remaining \(P_5\) to pi. Near either
anchor use \(\theta=\alpha+R z\); the normalized angular
density per dRdz is bounded by
\(C(1+z^2)^{-3/2}\) and tends pointwise to
\((8\pi)^{-1}(1+z^2)^{-3/2}\), as in the restricted proof.
The relative retained damping \(e^{-h_{xy}}/(s/v)\le1\).
Consequently the inner integral divided by \(r^2\) has
a finite angular bound **uniform in r,s,v** against
\(ds/s\,dv/v\). Set \(v=r^\alpha,\ s=r^\beta\), so
\(ds/s\,dv/v=(\log(1/r))^2 d\alpha\,d\beta\).
The physical region is the unit ordered triangle
\(0\le\alpha\le\beta\le1\) with \(s>16r\) indicator.
For almost every point of that triangle all three radius
ratios \(r/s,s/v,v\) tend to zero and the indicator tends
to one. Thus dominated convergence applies on the full
height triangle times these angular scalings; no assumption
that the omitted mesoscopic wings are negligible without
an angular-majorant proof is made. The retained-complement
angular terms tend to zero pointwise in the height triangle
using their \(O(s)\) or \(O(v)\) mass and the same uniform bound.

If the retained sites approach opposite anchors,
\(e^{-h_{xy}}/(s/v)\le C v^2\) by fixed angle separation,
so their limit is zero. If both approach anchor0, their
angles stay separated from spare anchor3 for fixed finite z,z',w.
Then \(D_{\pi+t}(i)\ge c/R_i\); its angular log derivatives
are bounded independently of height. The finite-height
relative errors in \(r\cosh h_{iu}\) are \(O(r^2)\) at
these angles, and \(e^{-2h_{iu}}=O(r^2R_i^2)\).
The spare profile's even perturbation is also \(O(r^2)\)
for each fixed w. The t,-t averaged ratio therefore differs
from one by \(O(r^2)\) on fixed w, hence divided by
\((r/s)^2\) tends to zero. This verifies why the
same-anchor0 limit vanishes even though its leading density
is physically included in B.

## 3. Nonzero same-anchor3 coefficient and exact normalization

Only both retained sites at anchor3 survive. The direct
uniform Taylor for fixed rescaled angles in the separately
staged note [ht_mixed_K5_mode0_spare_mesoscopic_h3_log2_20261221.md](ht_mixed_K5_mode0_spare_mesoscopic_h3_log2_20261221.md)
applies at every interior point of the height triangle.
For \(A=1+z^2\) of the small retained site and its ordinary
or half damping power p, after taking the Lorentz w mean
with \(\mathbb E w^2=1\), the normalized \((r/s)^2\)
coefficient becomes
\[
 p=1:\quad (-1+2z^2)/A^2,\qquad
 p=\tfrac12:\quad(-5/8+z^2/2)/A^2 .
\]
The half case includes exact \(J_0(m)/J_0(0)=1-m/8+O(m^2)\),
whose contribution is \(-1/(8A^2)\).
The small-site angular base is \(A^{-3/2}\);
\(\int (1+z^2)^{-7/2}dz=16/15\) and its normalized z²
mean is 1/4. Therefore both orders give the same \(-8/15\)
small-angle value. The larger-site base with relative
distance to the small one is \((1+z'^2)^{-5/2}\),
having mass \(4/3\). The Lorentz mass before normalizing
is \(\pi/2\), and the common prefactor prior to all three
angular integrals is \(\sqrt\pi/(4\pi^2)\); these come
from \(8\pi\sqrt\pi\), two site constants \(1/(8\pi)\),
and the Lorentz normalization \(2/\pi\).
Thus the two ordered cases before height integration sum
to \(-8/(45\sqrt\pi)\). The unit height triangle has
area 1/2 in each order already counted with its respective
same angular constant, so equivalently multiply this
sum by 1/2. The coefficient per \(r^2(\log(1/r))^2 dr\)
is \(-4/(45\sqrt\pi)\).
All outer actual and leading errors are \(O(r^2(1+\log(1/r)))\),
hence disappear after that normalization. Integrating in r
from 0 to h uses the elementary leading ratio
\(\int_0^h r^2(\log(1/r))^2dr/
 [h^3(\log(1/h))^2]\to1/3\).
Dominated bound from the preceding section also controls the
integrated little-o. This yields the boxed real deformation
coefficient, with no extrapolation from restricted angle
or height bands.

The [exact prefactor replay](ht_mixed_K5_mode0_spare_global_h3log2_exact_prefactor_20261221.py) verifies the angular moment algebra and the coefficient in both retained-height orders using rational arithmetic. The analytic proof supplies the noncompact dominance and the smaller-order outer charges.
