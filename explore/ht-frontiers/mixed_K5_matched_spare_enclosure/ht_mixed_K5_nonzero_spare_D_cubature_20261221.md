# Small directed cubature for the actual positive higher-mode coefficient D

For corrected fixed 2244343341 and physical \(I_u-I_{0,u}\),
the leading \(h^3\log(1/h)\) coefficient \(\mathcal D\) is
the exact positive reduced integral in
[ht_mixed_K5_spare_nonzero_modes_h3_log_20261221.md](ht_mixed_K5_spare_nonzero_modes_h3_log_20261221.md).
This note provides a finite outward numerical interval for
that coefficient alone, not for the fixed period or for
the unsubtracted h³log term of the full spare tail.

Define \(K=48\sqrt\pi\,\mathcal D\). In the two angle
variables set \(t=z/\sqrt{1+z^2},u=z'/\sqrt{1+z'^2}\),
so each weight transforms exactly to \((1-t^2)\,dt\)
on [-1,1]. Write \(d=az-z'\) (a chord, not hyperbolic
distance). If \(H=(1+a^2+d^2)/(2a)\), then
\[
 G(a,d)=\frac{e^{-2\operatorname{acosh}(H)}}{a^2}
  =\frac{4}{[1+a^2+d^2+
             \sqrt{((1-a)^2+d^2)((1+a)^2+d^2)}]^2}.
\]
The exact positive representation is
\(K=\int_0^1 a\,da\int_{[-1,1]^2}(1-t^2)(1-u^2)G\,dt du\).
It includes a=0 by continuous extension.
Also \(0\le G\le1\) since \(\cosh d_a\ge(a+a^{-1})/2\).
The factorized radical prevents a subtraction artifact at
coincident points and permits a positive cell interval
uniformly even for a=1 and d=0.

For dyadic \(T=1-2^{-K_0}\), take the truncated \(t,u\)
range \([-T,T]\). Simultaneous reversal changes no chord
magnitude. It suffices to integrate over \(t,u\ge0\),
with kernel \(2\{G(a,az-z')+G(a,az+z')\}\).
All three positive coordinate measures on the compact bins
are integrated exactly by endpoint differences, with outward
arithmetic for the polynomial primitives \(a^2/2\),
\(t-t^3/3\), \(u-u^3/3\). On each dyadic rectangle bound
\(z(t),z'(u)\) by their increasing endpoint values, then
enclose the displayed G formula with outward binary64
operations and intersect with [0,1]. This works on same
and opposite signed sectors separately. Each per-cell
contribution is bounded both above and below; no randomized
sampling, smooth interpolation or optimizer trust.
The omitted angular mass is bounded by the positive
union charge
\[
    (4/3)\cdot2\{[t-t^3/3]_{t=T}^{t=1}\},
\]
using \(\int a\,da=1/2\), other angular mass \(4/3\),
both variable choices and \(G\le1\). This covers the
whole omitted ideal rim, including where both variables
were omitted, without subtracting an overlapping bound.

Source ht_mixed_K5_nonzero_spare_D_cubature_20261221.cpp
SHA b4d34a19a23b54d340c62e16d78e739f65b6c16ac5ac30ed0fb3f40e55222043.
Build g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off, then run args
64 6 and 128 8. Both cold EXIT0; total run plus compilation
inside one short tool invocation. The finer output is
retained K [0.46251017739505373,0.4852454543097911],
omitted upper 0.000040637122282897909. Restore \(48\sqrt\pi\)
with outward arithmetic; deliberately widened readable bound:
\[
                   .0054363 < \mathcal D < .0057041.
\]
The coarser independent mesh prints
[.0053044772283920415,.0058354198989391667].
Both are guaranteed enclosing intervals, not matching
decimal quadrature estimates of the complete fixed period.
