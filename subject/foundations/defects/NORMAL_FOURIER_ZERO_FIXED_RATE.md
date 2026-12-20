# Normal Fourier sources at zero fixed positions: a quantitative UV limit

Extend [the homogeneous cutoff bound](HOMOGENEOUS_MIXED_CUTOFF_RATE.md) by allowing fixed projected real Fourier momenta. Keep all fixed positions zero and the integrated antiholomorphic sources zero. At any finite L, each individual inward lower-face limit is **independent of the normal momenta** (in each Fourier and image channel). The error is explicit. This statement concerns the individual Schwinger faces and their finite signed sums, not boundary counterterms; it neither extrapolates to nonzero endpoint positions nor prescribes an unrestricted simultaneous UV/IR limit.

## Purely angular representation

Use the ordered ratio charts, their pivot normalization, and their smooth real orthonormal frame Q established in HOMOGENEOUS_MIXED_CUTOFF_RATE.md. Write \(S=t_{i_q}\) for the largest edge time and temporarily regard S independent of the ratios. The real source current J is purely imaginary and is independent of overall scale. Just as for the holomorphic current, one can choose its time-independent source solution \(J^0\) supported on the complementary nonpivot edges. Its correction solves the polynomial system \((W^{-1}CTC^T)\ell=-W^{-1}CTJ^0\) with determinant at least one. Thus J and all ratio derivatives are bounded through the closed ratio cube. Put \(Z=\sqrt{T/S}\,J\), which is also smooth through the closed cube because each square root of a time divided by S is a ratio monomial.

The mean formula of GENERAL_MIXED_UV.md gives
\[
2Q^T d(\sqrt S Z) = 2\sqrt S Q^T dZ .
\]
The term with dS vanishes exactly: \(Q^TZ=S^{-1/2}R^{-1}CTJ=0\), by the cycle voltage identity at zero fixed positions. This identity is essential: otherwise the restriction of dS to the lower face would require a separate radial estimate. Covariance and holomorphic current-slot forms depend only on the ratios. The phase from the Fourier source applied to the fixed-data harmonic extension is zero; the real damping factor is \(e^{-SP(r)}\), where \(P=\sum_{\mathrm{real\ directions}}\lVert Z\rVert^2\ge0\) is a smooth bounded function. There is no holomorphic damping or phase left for the allowed data.

Consequently on one sector the exact pulled-back form is a finite sum
\[
e^{-SP(r)}\sum_{a\ge0} S^{a/2}\,A_a(r)\,dr_1\wedge\cdots\wedge dr_q .
\]
Here a is the number of mean rows selected in the real Wick expansion; the smooth bounded coefficients A_a include the finite sum of all terms with that a and chart sign. In particular A_0 is exactly the zero-normal-momentum normalized form. Constant image projector weights may be included in A_a. When parity projection expands a Fourier factor into several signed momenta, use the formula separately for each term and then combine their constant weights. An odd parity projection may therefore cancel the common UV limit, rather than yield the nonzero even-projected answer.

## Explicit finite-L error

On the lower face \(S=\varepsilon/(\prod r_j)^2\), with \(q=N-1\), \(u=\tfrac12\log(L/\varepsilon)\), and \(\rho=e^{-u}\). Let \(M_a\) bound the absolute coefficient A_a on the full cube and \(P_{\max}\) bound P. For \(a\ge1\) define
\[
I_a=\int_{\prod r_j\ge\rho}S^{a/2}\,d^qr
=\frac{\varepsilon^{a/2}}{(q-1)!}\int_0^u e^{(a-1)v}v^{q-1}\,dv .
\]
This equality follows by changing to \(-\log r_j\) and integrating their sum v; it is an exact positive integral. The difference from the full cube integral of A_0 is at most
\[
M_0\,\rho\sum_{j=0}^{q-1}\frac{u^j}{j!}
+ M_0P_{\max}I_2+\sum_{a\ge1}M_a I_a .
\]
The three terms account for the missing angular cube region, the change in A_0 from the Gaussian factor using \(1-e^{-SP}\le SP\), and the genuine mean-row terms. In particular \(I_1=\sqrt\varepsilon\,u^q/q!\), and for \(a\ge2\),
\[
I_a\le L^{(a-2)/2}\sqrt{\varepsilon L}\,\frac{u^{q-1}}{(q-1)!}.
\]
These bounds follow directly from \(S\le L\) and the integral for I_2. This proves the assertion and an \(O_L(\sqrt\varepsilon[1+\log^q(L/\varepsilon)])\) error estimate. When a=1 never appears, replace the exponent q by q−1. The fixed-L UV limit is independent of L for these data, so the iterated UV-then-IR value equals the same full cube expression. No exchange of limits is needed.

## Coupled signed two-loop control

The same five-edge graph (01,02,03,12,23) with vertex zero fixed, holomorphic source (1,−2,4) and real source (2,−1,3) gives a nonvacuous a=2 check. Use the real image pattern with reflected edge 12. The replay computes by dense Gaussian differentiation the four-slot determinant of the two holomorphic and two real unnormalized mean rows at the interior rational-ratio point \((1/2,2/3,3/4,4/5)\) with the smallest time one. The exact numerator before determinant prefactors and the Fourier factor \(i^2\) is \(-81792000/6647\), not zero. The literal real mean annihilates the scale direction exactly. At three rescalings the damping exponent and the normalized two-mean contribution each gain exactly the predicted factor of S relative to their original scales; the covariance contribution is scale-invariant. Since rank two uses a=0 or a=2 only, this two-loop signed channel obeys the sharper \(O_L(\sqrt\varepsilon[1+\log^3(L/\varepsilon)])\) rate. The control is a statement about a nonzero local form coefficient, not a claim about a nonzero summed period.

Run `python -B subject/foundations/defects/check_normal_fourier_zero_fixed_rate.py` for the exact sector check.
