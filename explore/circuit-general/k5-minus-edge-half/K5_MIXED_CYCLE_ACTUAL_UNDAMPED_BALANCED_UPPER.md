# Sharper undamped mixed K5 interval by balanced Busemann transfer

This is an improvement of the [exact pair-correlation comparison](K5_MIXED_CYCLE_ACTUAL_UNDAMPED_NTT_UPPER.md), not a finite-K bound. It gives \(19.66497<P+Q<24.063374717436\) in the same physical normalization. The lower bound is retained from the independent original graph certificate.

## Final balanced Busemann transfer

In the unbalanced reduction above, x,y are not the same profile. A positive redistribution along the same two directed hyperbolic inequalities is strictly stronger numerically. Write \(P_A=e^{-\beta_A}\). Replace them by
\[
 e^{-h_{xu}}\le (P_{A_3}(x)/P_{A_3}(u))^{5/8}
                  (P_{A_0}(u)/P_{A_0}(x))^{3/8},
\quad
 e^{-h_{yu}/2}\le(P_{A_3}(y)/P_{A_3}(u))^{1/8}
                  (P_{A_0}(u)/P_{A_0}(y))^{3/8}.
\]
Each factor is admissible by the same unit-Lipschitz Busemann bound, with exponents summing to the kernel's available power. The original site exponent triples over \(A_0,A_3,A_5\) are
\((3/2,1/2,1),(3/2,1,1),(1/2,2,1)\) for x,y,u. Therefore the kept x,y profiles are the same \((9/8,9/8,1)\), and the integrated u profile is \((5/4,5/4,1)\). Gaussian/elliptic pair kernels are unchanged.

For a symmetric profile \((d,d,1)\), the total site mass over H² is
\[
 I(d)=2^{-2d}\sqrt\pi\,\Gamma(d-1/2)/\Gamma(d)
      =2^{-2d} B(d-1/2,1/2).
\]
This follows by writing upper-half-plane profiles as \(z^{2d+1}/(2^{2d}(x^2+z^2)^d((x-1)^2+z^2))\), multiplying \( (2/\pi)z^{-2}\) from the measure, and applying the beta identity for the two fixed anchors. For \(d=5/4\), substitute \(t=1-q^2\) to get \(2^{-3/2}\int_0^1(1-q^2)^{-1/4}dq\). The replay uses monotone right sums on the first 8191 of 8192 q intervals, and the upper \(\int_{1-1/8192}^1(1-q)^{-1/4}dq=(4/3)(1/8192)^{3/4}\) on the last. All numbers are certified by successive square roots, not numerical Gamma evaluation. The physical prefactor becomes \(128\sqrt\pi\,I(5/4)\).

The two balanced site factors equal the original Y profile multiplied by \([R/(2\sqrt A)]^{1/4}\), with \(A=1-b^2\cos^2\theta\), so the same atomized circle correlation certifies their angular projection; both annular Lipschitz constants are \(13/4\), and the exact annular averaging ratio applies with square-root-generated quarter powers. Globally this correction to Y is at most \(2^{-1/4}\), so the physical rim is bounded by the new prefactor times \(2^{-1/2}\varepsilon^2(1+\log(1/\varepsilon))\). All remaining ingredients are as in the preceding replay.

Directed cold replay (220 annuli by 512 angles, CRT row maxima 588504,588504): compact variable upper 5.16479722103026, complete rim upper 0.14648320769917, exact analytic base upper 18.7520942887055, **physical actual undamped \(P+Q<24.063374717436\)**. The old canonical lower \(19.664971354448916\) remains unchanged. This actual upper is independent of all finite-K estimates and asymptotics.


[Balanced directed C++ replay](k5_mixed_cycle_actual_undamped_balanced_replay.cpp). Compile with `g++ -O3 -std=c++17 -fno-fast-math`.
