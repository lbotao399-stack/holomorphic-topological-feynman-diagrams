# The h³ log² spare coefficient survives the full physical mode sum

Canonical scalar 2244343341, actual real moving part of P+Q,
ordinary xy/xu and half yu. The additive nonmoving/analytic
term is not spatially cut here. Both the full actual angular
kernel J and its pure mode-zero term J0 have the same
spare-height expansion:
\[
 I_u(h)=8\pi\sqrt\pi B h
   -\frac{4}{135\sqrt\pi}\,h^3(\log(1/h))^2
   +o(h^3(\log(1/h))^2).
\]
This extends the [proved mode-zero coefficient](ht_mixed_K5_mode0_spare_global_h3log2_20261221.md),
not an exact value or new numerical enclosure of the fixed
period. The additional full nonzero modes contribute only
\(O(h^3(1+\log(1/h)))\) on this spare-height strip.

## Exact positive angular difference

Use \(m=e^{-2h_{yu}}\) and
\(n=e^{-h_{xy}-h_{xu}-h_{yu}}\). The exact positive
physical mode representation is
\[
 J(m,n)=\sum_{k\ge0}n^k J_k(m),\qquad
 J_k(m)=\int_0^1 t^{2k}\sqrt{(1-t^2)(1-mt^2)}\,dt .
\]
With the physical edge assignments above, we have \(0\le J_k\le J_0\le1\).
On the physical family, \(m\ge n\) by the triangle inequality. The exact generating integral then gives \(J\le1\): \(\sqrt{1-mt^2}/(1-nt^2)\le1/\sqrt{1-nt^2}\), and then
\(\sqrt{1-t^2}/\sqrt{1-nt^2}\le1\) pointwise.
For \(n\le1/2\) sum the geometric tail using \(J_k\le1\);
for \(n>1/2\) use \(J\le1\). This gives the simple uniform
physical estimate \(0\le J-J_0\le2n\).

## Positive comparison inside and outside the anchor3 chart

All actual exterior bounds in the mode-zero proof use only
\(J_0\le1\) and positivity, not any special low-mode formula.
They therefore apply unchanged to the full J and a fortiori
to its nonzero-mode part: in the anchor3 wings, the anchor0
arc, and far spare angles, the total is
\(O(r^2(1+\log(1/r)))\) per dr, where \(r=R_u\).
The same holds for the actual low-retained region
\(s=\min(R_x,R_y)\le16r\). No leading term is subtracted
from these positive upper estimates for the difference.

On the matched inner anchor3 chart \(s>16r, |t|\le s/4\),
the exact **nonangular** density relative to the earlier
leading retained B measure and Lorentz w profile is uniformly
bounded. In the preceding EFM comparison drop J0 from F;
the elementary original profile E, the distance part of F,
and \(M\le e^2\) provide this bound without any angular mode
factor. The constant division by \(J_0(0)=\pi/4\)
is harmless. Set \(v=\max(R_x,R_y)\). Then
\[
 n\le (s/v)(r/s)(r/v)=r^2/v^2
\]
directly from the three height ratios, using \(r<s\).
The retained B-measure height marginals are uniformly bounded,
and its retained damping is at most \(s/v\); extend the spare
Lorentz angular integration to its full line as a positive
upper. Thus the inner nonzero-mode contribution per dr is
\[
 O\left(\int_{16r}^1 \frac{r^2}{v^3}
                    \int_{16r}^v s\,ds\,dv\right)
 =O(r^2(1+\log(1/r))).
\]
This is one fewer logarithm than the verified mode-zero
coefficient. All charges are for the original spatial tail
on the true physical parameter family, not a
numerically recognized correction or a pointwise
transfer of an unbounded local asymptotic.
