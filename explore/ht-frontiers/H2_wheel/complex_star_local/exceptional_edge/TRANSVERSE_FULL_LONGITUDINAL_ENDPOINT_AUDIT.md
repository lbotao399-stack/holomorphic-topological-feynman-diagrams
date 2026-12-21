# Adversarial audit of the matched full longitudinal leading partition

This audit treats the actual transverse surface \(a=i+u,\ T=-i\epsilon(1+u^2)\), not just its \(u=0\) benchmark. It addresses the full longitudinal *leading* result under the stipulated transverse Hadamard prescription. No claim about its finite term, outer-contour equivalence or arbitrary scheme is made.

## Exact limiting first-scale rays, axis cuts, and the excised cap

Write \((A,B,C)=(x,y,z)/\epsilon\), \(b_0=-a/(1+a)\), and \(S=(1+u)^2+1\). The limiting stars on this bounded first scale are
\[
 U_0=ab_0AB+aAC+b_0BC,\qquad
 D_0=-i(1+u^2)-a(A-C)/(1+a)+a(B-C).
\]
The bright interior ray is exactly \(A=B=C\), from the reciprocal zero condition and real linear independence of \(1,1/a\); the only other bright zeros are coordinate axes. Its opposite factor is constantly \(-i(1+u^2)\). The dark zero set is the line
\[
 (A,B,C)=(c+uS,\ c+1+u+u^2,\ c).
\]
Indeed division by \(a\) gives \((A-C)/(1+a)-(B-C)=-(1+iu)\), whose imaginary and real parts fix the two shifts. In the positive first-scale octant the ray starts at \(c=\max(0,-uS)\), hence crosses \(C=0\) for \(u>0\), \(A=0\) for \(u<0\), and both only at \(u=0\). These face endpoints approach \((0,1,0)\) jointly and are in the plateau of the stipulated fixed scaled cap for \(|u|\) sufficiently small. There is no additional dark face contact outside that cap on this scale.

Along the dark ray the opposite factor is \(-i(1+u^2)c+ab_0 uS(1+u+u^2)\). For \(u\) small, the part of any fixed bounded first-scale chart outside the cap plateau has \(c\ge c_0>0\) on this ray, so that companion remains uniformly off its cut and zero. The bright/dark roots are then separated. On the bright \(B\)-axis the dark factor is \(uB+i(B-1-u^2)\); its possible negative-real crossing for \(u<0\) occurs only at \(B=1+u^2\), inside the same excised cap. On the \(A\)- and \(C\)-axes its imaginary slopes are \(-1/S\) and \(1/S-1\), respectively, both negative near \(u=0\), starting from the strictly negative imaginary constant. Thus all three bright axis collars outside the cap are ordinary, with the already verified pair margins and bounded opposite stars. The pure first-scale vertex has the usual angular bright pole and its dark companion near \(-i\).

These facts give a genuine uniform finite-part/absolute bound on the bounded first-scale complement at small \(\epsilon\), by compactness and separated normal charts; no pole or actual face-axis collision was hidden by the cap. Away from poles one need not prove smooth dependence of every ordinary contribution through simultaneous regular cut motion. A **uniformly bounded ordinary \(u\)-density** is enough and is the safe wording. The smooth cap profile can be chosen independent of \(u\), as its fixed plateau already contains all the moving face intersections for the tested interval.

## Leading normalization with test support at the exceptional value

Let \(\Phi(u)\) be smooth, nonnegative, nonzero, of sufficiently small support and allowed to be positive at \(u=0\). The exact decomposition into the two actual scaled edge caps and their complement is linear for the transverse Hadamard finite part. The complement has no transverse singular term: its compact bulk and ordinary endpoint estimates are uniform-in-\(u\) bounds and integrate against \(\Phi\) directly. The two caps contribute only \(O(\epsilon^3)\) in the fixed compact transverse distribution topology, before outer weighting. The normalized outer multiplier \(L_\epsilon(u)=\epsilon^{9/2}W\,\partial_\epsilon b\) converges smoothly on the fixed compact \(u\) interval, so applying the cap bounds to the varying tests \(L_\epsilon\Phi\) is legitimate with the same finite test seminorms. Consequently the cap has no effect on the \(\epsilon^5\)-normalized surface pairing, even when \(\Phi\) tests the exceptional value itself.

For the remaining tube the genuine top coefficient is \(C(u,s)\), not the tested local cap coefficient or the frozen negative chart. The uniform intermediate endpoint bound \(\sqrt\epsilon\,(\text{inner density})=O(s^{3/2})+o(1)\) after integration controls removal of longitudinal trim at each end; the off-tube simplex estimate and the bounded first-scale complement above are ordinary smaller pieces. Thus the complete leading coefficient \(\mathcal C(u)=\int C(u,s)\,ds\) is continuous, and at \(u=0\) it is the proved negative fixed-phase value. The exact oriented leading benchmark is
\[
 L_0(0)\mathcal C(0)
 =-\frac{\sqrt2(1+i)}{32}
    \frac{13808 i\sqrt2\pi}{567567}
 =\frac{863(1-i)\pi}{567567}.
\]
Shrinking the fixed support, its real part stays positive throughout. Therefore the positive test inside the transverse finite part detects a genuinely nonzero \(\epsilon^{-5}\) leading coefficient. This is a small-\(u\) local sign and cannot be promoted to arbitrary signed tests or to contour deformations on other surfaces.

The exact replay checks both limiting rays, the opposite-star values, all three axis branch diagnostics and this full longitudinal oriented constant. It intentionally does not claim to check the analytic sup-norm bounds by numerical means.