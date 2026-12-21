# Directed angular/Jacobian gains on the finite signed E−A prefix

Actual physical R_E−R_A=−W/120 is now enclosed in (−.227850,.027836). This does not determine a sign. No change is made to the verified k≥7 tail; only finite whole-mode suppliers are improved.

In the preceding Haar argument, retain the exact hyperbolic area ratios sinhc(P)sinhc(Q) instead of replacing each by its exponential. For r≥0,
 sinhc r ≤ e^r/(1+r).
Indeed (1−e^(−2r))(1+r)≤2r is immediate for r≥1; for 0≤r<1 it follows from atanh r≥r. Therefore the product is at most e^(P+Q)/(1+P+Q)≤e^(P+Q)/(1+L/2). After the same true radial change, each Γ(n) b^(−n) moment of order n=6 or 7 can be multiplied by (2b+1)/(2b+n+1). For Gamma(n,b) variable H, Cauchy gives E[H/(2+H)]≥(E H)²/E[H(2+H)]=n/(2b+n+1). Subtract from one.

On the upper side A−E≤(X²/2)e^M≤(P+Q)² e^M/8. For fixed tangent direction d=D_tan/L_tan, P+Q scales exactly in the normal radius and L≥L_tan, so (P+Q)²/L²≤(1−d)². This factor is purely angular and may be averaged before bounding the true radial moments; no orientation sign assumption is required after setting aside the Haar placement average. In the earlier exact elliptical baseline coordinates, d=(1−z²)/2 and the tangent angular density in z∈[0,1] is proportional to 1+5z²−5z⁴−z⁶. The normalized integral of (1−d)²=((1+z²)/2)² is 76/165. Multiply the former upper coefficient 4/9 by this factor. For the lower side keep the prior coefficient 5/9 and use only the new Jacobian.

The resulting upper supplier for k3 is .004565314 in regular units (formerly .012151045), with new uppers .001214248, .000476322, .000231933 for k4,5,6. The actual certified low-mode archive-budget calculation can now be restricted to k0..2, reserving all actual verified A lower masses in k3..6 as before, not their old upper ceilings. On the lower side select the better existing or new bound per mode from k1..6. Add the unchanged k≥7 tail only once. The exact arithmetic gives diagnostic endpoints −.22784971966807505 and .02783505052872706.

The surviving positive upper slack in k2 (~.01388) and k1 (~.00547) dominates the upper sign target; the tightened k3 is a secondary .00457. An improvement in the high k≥7 bound alone could not force a sign with this finite prefix. No finite modes were rerun and the low-mode estimates were not inferred from the decay asymptotic.

Exact replay: python3 replay.py ../ht-k5-one-sided-haar-finite-prefix/prefix_inputs.json. This uses the same archived directed prefix inputs; the unchanged higher tail is recomputed without an additional source run.
