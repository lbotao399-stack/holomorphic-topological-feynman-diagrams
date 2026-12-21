# Directed total equality enclosure for the physical compensated DN pair at \(B/x=1\)

**Verified strict positivity at the unique exact tuner.** For the two actual original ungated compensated DN labels, retain the same common physical orientation and the original tanh marker. At \(\Delta=B/x=1,\ w=1\), throughout the closed source bracket \(57/100\le a=-\gamma\le62/100\), the total uncut density satisfies
\[
x F_{\rm DN}(1)>9/10^5.
\]
This is a lower bound on the entire equality integral, not a conclusion from either isolated compact sector. The unique physical cusp tuner lies strictly inside this source bracket by a separate exact-input directed replay, independent of the density check. The main theorem below does not use any equality sign prediction, sample, or asymptotic truncation.

## Exact two-variable integral and partition

Use the [separated equality kernel](MIXED_EAR_DN_EQUAL_RATIO_SEPARATED_TWO_VARIABLE_KERNEL.md). With \(b=t(1-R)\), \(L=tR\), let
\[
J(b)=\int_0^\infty \frac{b^4}{\sqrt L\,(b+L)^5}[D(L)-(b+L)P(L)]\,dL .
\]
The physical normalized full result is \((5/(96\sqrt\pi))\int_0^\infty\mathcal B_1(b)J(b)db\). Here \(D(L)\) and \(P(L)\) are the nonnegative exact paired derivative and primitive functions, with all Gaussian averaging and the correct physical \(F_\theta=1+a(1/2-\theta)\) already included. Partition the full \(b\)-line into \([0,1/50]\), \([1/50,4]\), \([4,32]\), and \([32,\infty)\). The first two ranges use the full correlated shape, whereas on \(b\ge4\) use the exact decomposition
\[
\mathcal B_1(b)=A_E(b)-A_P(b),
\quad A_E=e^{-2b}E_E\cosh(2bc)\ge0,\quad
A_P=e^{-2b}E_P[\Phi(b/z)\cosh(2bc)].
\]
The loss bound for \(A_P\) covers all \(b\ge4\) and is not counted twice across \(b=32\).

## Compact interval and the \(b=0\) corner

On \([1/50,4]\) use 398 adjacent \(b\)-panels of width \(1/100\). The exact covariance-Laplace reduction in [the covariance-weighted native transform](MIXED_EAR_DN_EXACT_COVARIANCE_WEIGHTED_PIN_LAPLACE.md) gives the correlation-weighted polynomial densities \(H_j\) through even degree \(2j\le16\). Their finite Bernstein coefficients are checked nonnegative by exact rational arithmetic. Integrate each polynomial **exactly** on each \(X\)-cell by its rational antiderivative, then use directed endpoints for the common positive BetaPrime transformed Laplace kernel on \(96^2\) rectangles in \(X,y\). The shape interval keeps all \(\mu_{E,j}-\mu_{P,j}\) and \(E[(1-\Phi)c^{2j}]\) terms, as in the previous isolated sector proof. For the neglected tail, after damping \(e^{-2b}\) bound by the all-index Poisson tail from 18. The negative tail coefficient is at most \(1/200\) (from the exact \(\mu_{P,8}<1/200\)); a nonnegative upper bound on the positive tail coefficient is \(3/2\). The exponential series tail is bounded at the upper \(b\)-endpoint by its first term times \(1/(1-8/19)\), since the Poisson tail is increasing in \(2b\). These are both-sided shape enclosures, not positivity assumed on arbitrary b.

For the core ear use \(q=\sqrt L\), whose measure is \(2\,dq\). Set \(q_i=4(i/224)^2\), \(i=1,\dots,224\), giving 223 explicit positive \(q\)-panels. On every panel use \(128^2\) \((\theta,Y)\)-boxes on \([0,1/2]\times[0,4]\) to bound the exact folded derivative/primitive separately. The Gaussian tails are at most \(10^{-7}\) per marker before the bounded ear factors. For the \(q\)-kernel, \(b^4/(b+L)^4\) is increasing in b and decreasing in L. For \(b^4/(b+L)^5\) the b derivative changes sign only at \(b=4L\); use endpoints for lower and add this stationary value when needed for upper. Thus the numerical products retain the exact negative primitive and both actual derivative rays.

The small discarded ear corner admits \(D(L)\le(61/10)\sqrt L,\ P(L)\le6\sqrt L\). These follow from \(|\bar h_L(p)|\le(2/\sqrt\pi)p\sqrt{L/(\theta(1-\theta))}\), the same Gaussian-density bound for \(\bar H_L\), and \(\int_0^{1/2}[\theta(1-\theta)]^{-1/2}d\theta=\pi/2\). Globally \(D\le171/100,\ P\le(145/100)e^{-4L}\) by \(|H|,|h|\le1\) and the explicit source polynomials. At \(q\ge4\), the omitted primitive mass is bounded by \((145/1600)e^{-64}\); the derivative tail for finite b has upper \((2/9)(171/100)b^4/16^{9/2}\) and lower zero. All omitted ear regions are therefore handled in the directed core and mixed tail.

At \(b\le1/50\), \(\mathcal B_1(b)\in[0,3/2]\): for the lower, \(\mathcal A_0(b)\ge b/160\) by taking \(X\ge1/4,\ Z_1\ge1\) in the exact pin marginal law (respective masses \(>2/5,>1/8\)) and \(1-e^{-b/4}\ge b/8\). The first eight covariance differences are nonnegative and the higher adverse shape tail is bounded by \(\frac1{200}\sum_{j\ge9}(2b)^{2j}/(2j)!\), strictly below \(b/160\) there. The upper follows from \(\Phi\ge-1/2\) and the simple scaled exponential bound. Also \(J(b)\ge-\int L^{-1/2} P(L)b^4/(b+L)^4\,dL\ge-2b\). Hence this whole corner is bounded below by \(-6/10000\).

## Active tail and correlated mixed absolute mass

For the active Beta laws, define
\[
K_0=\frac4{5\sqrt\pi},\quad C_a=\frac3{4\sqrt\pi},\quad C_2=\frac{69}{128\sqrt\pi}.
\]
The elementary endpoint Beta convolution yields for all \(b>0\)
\[
 K_0b^{-3/2}-C_a b^{-5/2}\le A_E(b)\le
 K_0b^{-3/2}-C_a b^{-5/2}+C_2 b^{-7/2}.
\]
Use \(1-(5/2)q\le(1-q)_+^{5/2}\le1-(5/2)q+(15/8)q^2\) for the favorable ray (the bounds also hold beyond \(q=1\), since the upper quadratic is positive). Bound the other ray by its positive pure endpoint integral. Integrate these powers exactly on 280 b-panels in \([4,32]\) and multiply the upper active mass by the negative part of the directed \(J\) lower. For \(b\ge32\), the primitive part of \(-J\) is at most the computed scalar upper \(\int L^{-1/2}P(L)dL\). Retain additionally the strictly positive derivative credit: on the finite q-table,
\[
 J_D(b)=\int L^{-1/2} D(L)\frac{b^4}{(b+L)^5}dL\ \ge
 \frac1b\int_{q_1}^{4}2D(q^2)(1+q^2/32)^{-5}dq .
\]
Multiply this by the lower active power bound (positive for \(b\ge32\)) and integrate its b-powers exactly. The combination yields an upper on the active adverse tail. No condition on the sign of the mixed shape at large b is used.

For the mixed contribution, \(|\Phi|\le1\) yields the integrated upper
\[
\int_B^\infty |A_P(b)|db\le S(B):=\frac18E\left[
 \frac{e^{-4BV}}V+\frac{e^{-4B(1-V)}}{1-V}\right].
\]
The same positive majorant shell has mass exactly \(S(4)-S(8)\), an identity about the majorant rather than \(|A_P|\). The replay encloses \(S(4)<.0452,\ .016<S(8)<.019\) by exact native moments through degree 64 and an elementary positive Poisson expansion. Namely \(e^{-c v}/v=\sum_{n\ge0}g_n(c)(1-v)^n\), \(g_n(c)=e^{-c}\sum_{j=0}^n c^j/j!\). For the \(1/V\) term start with exact \(EV^{-1}=16/5\) and subtract the lower/upper enclosure of \(\sum(1-g_n)E(1-V)^n\); the omitted lower-side error is bounded by \(\sum_{n\ge64}(1-g_n)=E[(\mathrm{Pois}(c)-64)_+]\) using a geometric ratio bound after index 65. For the \(1/(1-V)\) term, compute the first 64 positive \(g_n EV^n\), and use conditional independence \(V=(1-T)U,\ T\sim{\rm Beta}(3/2,7/2)\):
\[
 E\frac{V^{64}}{1-V}\le E[U^{64}] E[(1-T)^{64}/T]
  =(136)\,EV^{64}.
\]
All ordinary moments are positive exact rationals from the archived four-Beta formula. No asymptotic extrapolation of the mixed Wick side is needed.

On b∈[4,8] the same q-table gives a small upper on \(|J|\), applied to the shell \(S(4)-S(8)\). On \(b\ge8\), use \(|J|\le\max(J_D,J_P)\). The primitive is at most its full L-mass; the derivative is uniformly bounded on \(b\ge4\) via the same \(b=4L\) stationary value or endpoint, and beyond \(q=4\) its global integrand tail uses \(\max_b b^4/(b+L)^5=256/(3125L)\). These estimates make the entire mixed subtraction no more than the directed .007514, and they cover all b beyond four.

## Final directed arithmetic

The standalone density replay constructs its own finite tables, tail moment bounds, and final inequality. The pre-normalization compact contribution safe lower is about .06892095. The safe adverse uppers are .00060000 (small b), .02731862 (finite active), .03021056 (uncut active beyond 32 with retained derivative credit), and .00751352 (all mixed beyond 4). The total guard requires a strict raw lower \(>.0032\); multiplication by \(5/(96\sqrt\pi)\) proves \(xF_{\rm DN}(1)>9/10^5\).

The companion equality source-bracket replay uses the exact cusp master at \(\Delta=1\), with \(t\sim\Gamma(1,1), R\sim\mathrm{Beta}(1/2,11/2)\). Given Gaussian \(Y\), use \(u=Y/\sqrt t\) and \(s=|u|/\sqrt{1+u^2}\), which is uniform on \([0,1]\), and \(E[t\mid u]=(3/2)(1-s^2)\). Together with \(y=\sqrt R\), this gives elementary compact rectangular integration at the two bracket endpoints. With verified opposite signs, the already proved global uniqueness identifies the exact tuner inside; no amplitude test is used to decide the tuner. The two replays are standalone Node.js; they read no files and make no network calls. The density replay needs no source uniqueness for its conditional bracket statement. The equality nonanalytic cusp, if cited alongside, is a separate theorem and is not used anywhere in the sign enclosure.


## Cold result at the exact tuner

The refined 448-per-coordinate source replay gives the endpoint raw cusp enclosures
\[
a=.57:\ [\, .0003194302113,\ .0109846953456\,],\qquad
a=.62:\ [\,-.0151896570169,\ -.0036721340936\,],
\]
with the same strictly positive common normalization omitted. Square roots and positive exponential table values are outward checked; the faster scalar endpoint formula \(A(1-Z)/(1-A^2Z)\) has safe absolute padding \(2^{-43}\) since in this source calculation \(A\le\tanh(1)<.77\), so the denominator is bounded below by \(1-.77^2>.4\). The sign of the finite cusp and its previously proved global uniqueness therefore put the unique actual tuner in \((.57,.62)\). The independently replayed complete density guard gives normalized-pre-factor total lower .0032782595717. Consequently the stated strict bound \(xF_{\rm DN}(1)>9/10^5\) applies at that tuner, not just conditionally. Together with the existing true small-ratio negative interval, this confines at least one physical sign transition to \((1/2600,1)\) for \(B/x=1\); it does not count zeros or certify another marker scale.


## Isolated finite zeros and sign-change parity (not uniqueness)

For the same actual \(\Delta=1\) tuner, every positive-ratio zero is isolated and there are only finitely many. The physical signed density is real analytic on \((0,1)\) and on \((1,\infty)\). To verify this directly, start with the original unscaled finite four-ray Gamma master. At a fixed \(w_0>0\), \(w_0\ne1\), a sufficiently small complex disk obeys \(\Re(1+w^2-2kw)\ge(w_0-1)^2/2\) uniformly for all ray \(k\in[-1,1]\). Also \(\Re w^2\ge w_0^2/2>0\); hence the mixed Wick factor \((1-2u)e^{-u}\), \(u=w^2t(1-R)/z\), has a uniform complex bound because \(|u|\le C\Re u\). The physical marker is analytic and bounded in a strip \(|\operatorname{Im}(\theta w)|<\pi\Delta/4\), since the Gaussian fluctuation is real. Its primitive multiplier costs only a factor \(C(1+t)\). This gives an integrable holomorphic domination with the full old measure, proving local analyticity by the dominated Cauchy integral formula.

The already certified fixed negative sign near 0, the strict positive equality value and continuity there, and the fixed positive sign for \(w\ge2\) leave only a compact subset of \((0,1)\cup(1,2)\) on which zeros can occur. Neither analytic component is identically zero because of the known fixed signs. Thus there are finitely many positive zeros. Zeros at which the sign changes have odd finite multiplicity; there are an odd number below 1 and an even number above 1, counted as distinct sign-changing zeros. No precise zero count or uniqueness is inferred.

Reproduce with Node.js: [density and full-tail replay](MIXED_EAR_DN_EQUAL_RATIO_TOTAL_POSITIVE_REPLAY.js) and [independent source-bracket replay](MIXED_EAR_DN_EQUAL_RATIO_TOTAL_POSITIVE_CUSP_BRACKET_REPLAY.js). The [exact tuner uniqueness](MIXED_EAR_DN_FINITE_TANH_GLOBAL_CUSP_TUNER_UNIQUENESS.md), [small negative interval](MIXED_EAR_DN_TUNED_NEAR_UNITY_ENLARGED_NEGATIVE_WINDOW.md) and [large positive window](MIXED_EAR_DN_TUNED_RATIO_TWO.md) use the same orientation. 
