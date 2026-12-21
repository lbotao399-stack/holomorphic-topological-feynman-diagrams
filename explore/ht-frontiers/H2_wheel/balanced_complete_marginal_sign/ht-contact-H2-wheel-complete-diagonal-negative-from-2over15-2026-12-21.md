# Fully integrated wheel split fibre strictly negative on the substantial diagonal

For the phase-stripped physical H2 wheel, \(F(t,t)<0\) for **every \(t\ge 2/15\)**. The statement is the sign of the entire three-coordinate Euler split cube at these outer parameters. It is not the sign of one pointwise branch, of every outer fibre, or of the final unweighted wheel period.

The three independent source-reconstructing checkers, all cold EXIT0, are:
- `ht-contact-H2-wheel-complete-diagonal-low-bridge-2over15-2026-12-21-replay.py`: a 9-band bridge, 372 split refinements, covering \(2/15\le t\le1250/3471\). It overlaps \(t=1/3\).
- `ht-contact-H2-wheel-complete-diagonal-central-star-reduced-2026-12-21-replay.py`: 16 bands, 322 refinements, covering \(1/3\le t\le3\).
- `ht-contact-H2-wheel-complete-diagonal-high-bridge-3-to-10-2026-12-21-replay.py`: 11 bands, 532 refinements, covering \(3\le t\le117/11\), hence overlapping \(t=10\).
The existing independently certified both-rates-at-least-ten physical guard covers \(t\ge10\). This closes every intermediate diagonal rate \(t\ge2/15\) with no gaps. At the opposite end the older arbitrary-ratio joint-small guard covers \(0<t\le1/20000\); the gap \(1/20000<t<2/15\) is not claimed closed here.

## Exact enclosure architecture

Start from the exact source Q/8 and divide both split stars once, with each cut-boundary polynomial division checked. Pair exchange \(x\leftrightarrow y\) and simultaneous complement preserve the split denominator on \(a=b\), so averaging these four variants preserves the entire cube integral. Every angular numerator and shape operation is exact; a finite Bernstein polynomial upper bounds the signed angular combination in each outer band.

On the central/high bridge use \(r=t/(1+t)\), so the normalized stars have coefficients \(r\) on the \(xy\) pair and \(1-r\) on the other two. The exact angle series is
\[
 \Phi(T)=(1-q)\sum_{m\ge0}c_m q^m,\quad q=(1-r)^2,\quad
 c_m=\int_0^1(1-u^2)^m\,du.
\]
It is evaluated by its recurrence and the positive tail bound \(q^{N+1}\); clearing powers gives a finite rational Bernstein majorant with explicit signs. On the low bridge one uses \(t=2w^2/(4-w^2)\) (here \(w\) is the real rationalizing parameter, not the Taylor coordinate of the separate analytic packet). Then \((4-w^2)\Phi(T)=2w(\pi-4\arctan(w/2))\), and the finite alternating series plus directed Machin bounds give a two-sided angular error envelope. A common exact \(w^{27}\) factor is removed before Bernstein conversion. This second coordinate avoids the large low-rate cancellations of the first angle expansion.

For each fixed outer band, adaptive exact boxes cover the entire split cube. On nonsingular boxes positive Bernstein masses use the separate convex secants for the inverse product of the two affine stars. Negative Bernstein masses use Jensen on the corresponding beta product measure; first moments and the exact quadratic outer dependence are retained. On genuine singular boxes, sort the small coordinates and use the explicit integrable ordered beta envelopes after the once-divided star exponent \(11/2\). All integer square-root and final cell mass rounding is outward. The replay checks exact cube area at every split and strict negative signs on contiguous closed outer bands; diagnostic decimals are not used in any acceptance decision.

The short-ray split-weighted conjugate interchange and the all-order small Taylor analysis are different results and do not change these assumptions. The final ordinary wheel sign remains open.
