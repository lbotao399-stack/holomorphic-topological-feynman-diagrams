# Actual Gaussian a=−1 left monotonicity through w=.992

For the actual fixed-source compensated Gaussian DN response, \(\mathcal A'(w)<-.03\) on \(.992\le w<1\). This extends the prior analytic .994 collar. It is a real finite-width derivative sign, not a sign of a separated renormalized limit. It does not resolve uniqueness of the root in the independent sign bracket.

Keep the original native notation \(s=1-w\), \(t=\alpha b=s²b/w\), \(v=b/w\). The positive plus-ray ear is \(s\int K_P e^{-s²L}m(L)dL\) with \(m(L)\) positive decreasing and \(K_P=(1+L/v)^{-4}\). At fixed t the new exact comparison uses the reference L law proportional to \((1+L/v)^{-4-t}\), not the old t-independent \(K_P\) law. The ratio of physical density to this reference is \(e^{-t(L/v)}(1+L/v)^t m(L)\), which is decreasing since \(\lambda-\log(1+\lambda)\) increases for \(\lambda=L/v\ge0\). By the elementary covariance inequality its physical mean L is at most the beta-prime reference mean \(v/(2+t)\). Therefore the actual plus derivative satisfies
\[
f_+'\le (f_+/s)\left[-A_0+R_0t+\frac{2t}{2+t}\right],
\quad A_0=1-s/(2w)>.9959,\quad R_0=1+1/w<2.009 .
\]
This is stronger than replacing \(2t/(2+t)\) by t and retains the actual correlated shape derivative bound and original kernel sign. Neither signed large-b derivative nor the positive tail is omitted.

## New paired adverse tail

The bracket is negative up to \(t=.348\) by the exact rational test \((2.009)(.348)+2(.348)/(2+.348)<.9959\). On \([.348,.35]\) charge <.00004 to the integral of the positive upper after dividing by t, using e^-t≤1, the left endpoint for \(2/(2+t)\) and the right endpoint for the negative denominator. On t≥.35 the bracket upper is nonnegative and integrate it with its common attenuation:
\[
2.009 e^{-.35}+2\int_{.35}^\infty{e^{-t}\over 2+t}\,dt-.9959 E_1(.35).
\]
The shared \(E_1(.35)>.792\) directed lower integrates \(e^{-t}/t\) on the dyadic interval [359/1024,8] by right endpoints, omitting only positive domains. The middle term uses positive exponential masses and decreasing \(1/(2+t)\) at the left endpoints .35,.5,.75,1,1.5,2,3,4,6,8,16, and bounds the last entire t≥16 mass by the constant \(1/18\). For t≥.348 and \(s≤.008\) one has b≥5300, so \(\sqrt b B<.456/b\) from the known true active/mixed shape T; the plus ear and outer normalization bound the common prefactor by .433. The exact combined tail expense is <.481, including [.348,.35]. The directed scalar replay uses no sampled width derivative.

## Shared negative core and other physical sectors

On \(10\le b\le w/(4s²)\), use the proven sharp mixed residual from MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_LEFT_MONOTONE_SIX_THOUSANDTHS.md, namely \(\sqrt b B\ge .451/b-b^{-7/4}-1.625 b^{-2}\) (positive there). Tighten \(H_+(w)K_0>.907\) by \(H_+(w)\ge(5/4)h(1)-(.888)s\) and \(h(1)>.746\) (alternating Gaussian primitive through degree 5 for a lower). Hence the original smoothed \(P_+/s\) is greater than \(.861\sqrt b-.518\) from its exact unsmoothed L moment and smoothing difference as before. For the core, use the old simpler relative majorant \(-A_0+Rt\), with \(R=2+1/w<3.009\); it is negative and less sharp only in the conservative direction.

As in the .994 proof, keep the smoothing loss separate from the b^-1 logarithmic core factor. Here \(\int_{10}^\infty B<.327\), \(\int_{10}^\infty(b^{-7/4}+1.625 b^{-2})db<.400\), logarithm \(\log(w/(40s²))>5.959\), \( (A_0+R)/4<1.00225\), and retained quadratic gain \( (3/2)[(1/4)^2-(10\alpha)^2]>.0937\). Thus negative core magnitude strictly exceeds
\[
.861\big[.451(.9959(5.959)-1.00225+.0937)-.400\big]-.518(.327)>1.437 .
\]
The minus and Gaussian derivative maxima remain the exact structured bounds from .994 with s≤.008, w≥.992; their outward scalar guards are .504 and .422, respectively. Therefore total upper \(<-1.437+.481+.504+.422=-.030\). Intervening b intervals with negative plus relative bound are omitted only favorably.

Run adjacent MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_LEFT_MONOTONE_CONSTANTS_REPLAY.js. It verifies all exact scalar constants for .997 and .994 as before, and the new .992 directional proof including the directed E1 lower (integer lower 792018928/10^9) and final signs. One nice 19 Node run passed, no long endpoint replay or approximate width integral performed. For larger s, present scalar inequalities no longer control the true partial Gaussian and minus contributions tightly enough. An exact interior root count remains open.