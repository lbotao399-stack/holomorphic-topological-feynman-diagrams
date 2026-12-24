# Exact-directed actual scaled slope pilot on [.86,.8625]

Same fixed reflected Gaussian a=-1, \(H=e^{-p^2}\), \(\mathcal A=(96\sqrt\pi/5)xF_H\). Frozen source [pilot.cjs](pilot.cjs). Syntax passed, then one bounded run (20+1s/160 MiB Node heap), EXIT0. The actual scaled slope \(Q=F'/w=2\mathcal A+w\mathcal A'\) is strictly negative on this entire width box. The band is separate from the existing [.9,1) shoulder; no count, extension through the gap, or stationary root location is claimed.

## Fused signed directed integrand

In the original fixed native b,L variables, \(U=\int(K_DD-K_PP)dL\) with D,P including actual common active damping. Then
\[
 Q=\int w^{-1}e^{-\alpha b} B_w(b)[C U+w\,\partial_w U]db,\quad
 C=1+w(\partial_w B_w)/B_w+(1/w-w)b,\quad \alpha=(1-w)^2/w.
\]
Since \(0\le wB'_w/B_w\le1/2\), use \(C=[1,1.5]+(1/w-w)b\); no pin uniqueness or independence. At each L cell, the exact D coefficient next to \(D\) is \(C+2w(1-w)L-4+5g\) and the next to \(P\) is \(C+2w(1-w)L-4+4g\), with \(g=v/(v+L),v=b/w\). Remaining angular derivative terms are \(wD'_{{\rm angle}}\) and \(wP'_{{\rm angle}}\). Fusing before signed multiplication avoids comparing independent intervals for 2A and wA′. The inner signed D/P angular operations and exact rational kernel-cell primitive/conservative endpoint factors are from published certificates/ht-dn-minus-one-unique-root/derivative_replay.js. For b≤12 keep its exact positive native covariance polynomials and Poisson masses. For b≥12 the upper uses \(B_w\le B_1\) (w≤1) and the published fair folded upper. The lower keeps only \(\mathcal B_w\ge\) active minus unpinned mixed; after integrating its two explicit bounds the \(b^{-2}\) and \(b^{-5/2}\) losses are .56 and 1.595. The alternative width-dependent refined low tail from the original .9 driver is deliberately removed.

## Independent endcaps for this band

For \(b<1/256\), \(v<1/200\); the zero mode pin upper \(\eta\sqrt{wb}\), plus full even Poisson n≥2 mass ≤2b², proves \(B_w\le2\sqrt b\). Original absolute angular envelopes D≤6 and P≤9 give \(|U|\le1.5+3v<1.515\). Before positive radial integration one can bound the two fixed-b active derivative factors by \(48+24L\) and \(72+52L\): intrinsic D′≤12+12L, P′≤18+34L, damping derivative contributes factors ≤.28L, and relative rational kernel derivative magnitude ≤5 on this band. Using the exact L moments \(1/4,v/3,v/12,v^2/6\) gives |U′|<13. Also \(C<1.503\). Thus \(|CU+wU'|<14\), so absolute missing Q≤\((28/.86)\int_0^{1/256}\sqrt b\,db<.007\).

For b≥16384 or L≥16384 use \(b=wz\) in the fixed-b derivative **integral**, not to replace its derivative. The domain implies \(z+L\ge16384\) and both dampings have common lower rate \((1-.8625)^2>.0189\). The prefactor from \(db\) cancels \(1/w\). With \(B\le1\), \(C\le1.5+.31z\) and the same angular/kernel derivative bounds, the absolute integral is dominated by the previously certified radial envelope \(2\cdot10^7(1+z+L)^4(K_D+K_P)e^{-(1-.8625)^2(z+L)}\). Specifically even \(100(1+z)(1+L)(K_D+K_P)\) suffices before damping. In the tail peel an \(e^{-100}\) factor and retain \(e^{-(z+L)/200}\); this is valid since \((.0189-.005)\,16384>100\). The exact radial prefactor and cross check in [FUSION_MAP.md](FUSION_MAP.md) give <10^-20. The implemented full additive allowance .00701 dominates both omissions, with old directed relative padding retained.

Single original receipt:

```text
{
  W0: 0.86,
  W1: 0.8625,
  compact: [ -1.3146192691193335, -0.14925402713694896 ],
  Q: [ -1.3216292691859064, -0.14224402707037617 ],
  coord: [
    [ -1.0947935501679211, -0.2736613614417336 ],
    [ -0.22209538036960738, 0.1186906155444954 ],
    [ 0.0022696660277619217, 0.005716714150714553 ]
  ],
  bins: 388
}
STRICT_Q_SIGN -
WALL=5.267

```
