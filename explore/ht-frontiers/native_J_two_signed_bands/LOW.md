# Native J [0,1] endpoint certified for the fixed signed Gaussian a=−1

**Exact scope.** In the original physical Gaussian and normalization \(\mathcal A=(96\sqrt\pi/5)xF_H\), with the unit-cutoff renormalized equality density \(j(b)\),
\[
 \int_0^1 j(b)\,db\in[-.227293310,-.154286487].
\]
The small analytic endcap is strictly negative pointwise; the finite numerical certificates enclose integrals only. There is no total \(J\) inference. The native log counterterm \(k\mathbf1_{b\ge1}/b\) is **zero below b=1**, not a singular term to add at b=0.

## 1. True local endpoint law and cancellation

At fixed native b, \(j=(B'-B)U+B\dot U\) for \(b<1\). Here \(B'\) and \(\dot U\) take the physical w derivative at equality before any b integral. The leading j=0 density is \(\rho_0=(12/5)(1-X)^2(1+X)\), \(m_{1/2}=\int\sqrt X\rho_0=256/525\). The actual BetaPrime pin has \(A(p)=4\sqrt{p/\pi}-3p+O(p^{3/2})\) and \(G(p)=pA'(p)=2\sqrt{p/\pi}-3p+O(p^{3/2})\), with the published global scalar two-sided inequalities. Thus the identical linear terms cancel in \(B'-B\); positive higher even Poisson modes are \(O(b^2)\), and \(e^{-2b}=1+O(b)\). With \(\eta=1024/(525\sqrt\pi)\),
\[
 B=\eta\sqrt b+O(b),\qquad B'-B=-\tfrac12\eta\sqrt b+O(b^{3/2}).
\]

For the genuine D ear, as active L tends to 0 the angular Gaussian density tends to \(D_A=\int F^4/\sqrt d\,d\theta=227\pi/128\), where \(F=1/2+\theta,d=\theta(1-\theta)\); both Gaussian phases coincide at Q=0. Its difference and its width derivative have angular integrals \(O(\sqrt L)\), using the integrable majorant \(C d^{-1/2}\min(1,L/d)\) and treating the two angular endpoints separately. Since \(\int K_DdL=1/4\) at every width, the fixed-b derivative of this leading constant vanishes exactly. The \(L^{1/2}\) kernel moment is \(O(\sqrt b)\), also with the bounded kernel relative derivative, so \(D=D_A/4+O(\sqrt b)\) and \(\dot D=O(\sqrt b)\). The primitive values and derivatives are \(O(b)\) by the uniform angular \(d^{-1/2}\) bound and \(K_P\) mass \(b/3\) at equality (the differentiated minus exponential also has bounded prefactor). Hence
\[
 j(b)=-\frac{227\sqrt\pi}{525}\sqrt b+O(b).
\]
This is the fixed-native endpoint asymptotic, not the physical small observation-width expansion.

## 2. Explicit signed analytic endcap

Let \(D=D_{\rm flat}, P=P_{\rm flat}\), \(C=B/2-B'\), \(I_+\) be the original plus primitive and \(S_-\) the rescaled reflected minus derivative channel. In the exact published signed decomposition at equality, for b<1,
\[
 j=B[S_--I_+-(D/2-\dot D)]+C(P-D).
\]
The known component signs are \(B>0,\ 0\le C\le B/2,\ I_+>0,\ S_-\le0,\ D/2-\dot D\ge0\), with \(\dot D\ge-1.5 D\) from the original rescaled Gaussian derivative. These are the actual reflected formula in the published `MIXED_EAR_DN_GAUSSIAN_J_ONE_TO_FOUR_EXACT_BUDGET.md` and its linked radius/covariance proofs.

For \(0<b\le1/128\) the plus Gaussian lower on \(0\le L\le b,\ 1/4\le\theta\le3/4\) gives \(D>P\). Indeed \(F^4\ge81/256,\ Q\le1/25,\ \sqrt{L+d}<13/25\), and \(\int_0^b K_D=15/64\). Thus
\[
 D\ge(81/256)(1/2)(1/2)(24/13)(15/64)>.034,\quad
 P\le (11\pi/12)b<.023 .
\]
The two factors 1/2 are the plus-ray factor and the angular core length, respectively. The P bound uses the true reflected signed expression, \(|h|\le1\), \(\int F^3/\sqrt d=11\pi/8\) and \(\int K_P=b/3\). Therefore \(j<0\) strictly there.

For the opposite bound the signed minus channel can exploit a direct cancellation. Write the bare plateau minus integrand at width w as \(\ell_w=(1+w)e^{-4wL}I_-/\sqrt L\). At equality, \(\ell'_1-\ell_1/2=e^{-4L}(-8L I_-+2 I_-')/\sqrt L\), and the \(\dot K_P \ell_1\) term is nonnegative because both factors are nonpositive. Also \(I_-\le0\) by actual reflection. Only the actual negative mean derivative is needed for a lower bound, yielding \(S_-\ge -(2b/3)\int \theta F^3/\sqrt d=-(139\pi/192)b\). Use \(I_+\le H_1K_0\sqrt b<.93\sqrt b\), \(D\le227\pi/512<1.394\), and \(B\le\eta\sqrt b+2b^2<1.11\sqrt b\) on this endcap from the actual j0 pin and even Poisson tail. The exact signed formula then yields
\[
 j\ge -B\big[(5/2)D+(139\pi/192)b+.93\sqrt b\big]>-4\sqrt b .
\]
Consequently \(\int_0^{1/128}j\in(-.00185,0)\), by direct integration. This is a rigorous signed endcap without a numerical singular-origin bin.

## 3. Finite compatible bridge and exact receipt

The checker on \([1/128,1]\) reused the same directed positive B/C mode weights and signed common-radius \(R=B U_0+C U_1\) envelopes as the verified [1,4] direct certificate. The exact \(-H_1K_0\sqrt b\,B\) term is enclosed on each b band using the actual correlated positive B mass and the exact square-root endpoints. No \(\log(b_+/b_-)\) term is inserted here; the old unit-cutoff term starts above b=1, and the value at a singleton endpoint is irrelevant. Its direct \(\gamma_n(2b)\) truncation uses actual upper argument 2. The finite region has b lower endpoint strictly positive, so the \(K_D/K_P\) denominator bounds in the signed radial proof never rely on a zero denominator. The radial tail guards are inherited from the original signed proof.

Independent exact replay reproduced all directed integers below. Run `node --max-old-space-size=128 low.cjs` (no data inputs). The printed outward integers use units of 10^-9:
```text
SIGNED_J_1_OVER_128_TO_1_OUTWARD_1E9 -225443310 -154286487
SIGNED_R_1_OVER_128_TO_1_OUTWARD_1E9 -94001525 -39555175
B_MASS_1_OVER_128_TO_1_OUTWARD_1E9 193146005 218131760
SIGNED_J_0_TO_1_WITH_ANALYTIC_ENDCAP_OUTWARD_1E9 -227293310 -154286487
COMPACT_NATIVE_SIGNED_J_0_TO_1_PASS 55 564
NODE_RSS_MAX_KIB 151304
WALL=4.202
```
The separately cold [1,4] interval (see [its proof](../DN_GAUSSIAN_NATIVE_J_COMPACT_1_TO_4.md)) joins at b=1 to enclose the integral on [0,4] by [-0.000100318,0.127398438]. It does not bridge missing [4,80].
