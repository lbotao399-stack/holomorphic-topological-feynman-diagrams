# The tuned DN quadratic reduces to two old-shape scalars

Same actual labels, normalized folded density, and compensated source as MIXED_EAR_DN_TUNED_SOURCE_NEXT_ORDER_CLASSES.md. This is an exact analytical reduction. The remaining scalar sign is not certified.

Let (M) be the total shape integral of the pin weight (W), (C=\int Wc_\chi^2) its covariance-square moment, and (J=J_{{FP}}) its signed reciprocal finite part. Let (t=\kappa v), (R=r/\kappa), and use the split variable of the previous note. In both charts the normalized product law is (t\sim\mathrm{Gamma}(1/2,1)), (R\sim\mathrm{Beta}(1/2,5)), and uniform split, mutually independent. For the active chart this follows from the Dirichlet law of ((q,r,1)/\kappa) with shapes ((3/2,1/2,7/2)); the normalized mixed chart is the beta prime law of (r). Pin mass (8/189) in the dimensionless physical orientation is the same for E and 2P by the exact pin identity. Specifically the active mass is (4\sqrt{\pi}/(3\pi^{3/2})\) times the beta integral (2\pi/63).

All three marker functions (Q_0,Q_1,Q_2) depend on radial variables only through (t,R), since (v r=t R). Thus in the regular folded quadratic, the complete (Q_2+2tR Q_1+(2t^2R^2-t)Q_0) cancels exactly between E and 2P, for every allowed bounded smooth marker and every compensated gamma, not only at the tuner.

Conditional on (R), the active covariance-square factor has expectation (\mathbb E[((1-q)/\kappa)^2\mid R]=(3/10)(1-R)^2): the normalized q fraction within the other two components is Beta(3/2,7/2), so its doubled displacement from 1 has squared expectation 3/10. In the mixed chart the conditional factor averages to ((C/M)(1-R)^2). The finite-part term has (v=t(1-R)). Consequently the exact entire quadratic is
[
D_{\gamma,h}(x)=\frac8{189}\left[
2\left(\frac3{10}-\frac CM\right)\mathbb E[t^2(1-R)^2Q_0]
+3\frac JM\mathbb E[t(1-R)Q_0]\right].
]

For the linear comparison (h(z)=z), put (A_4=\int_0^1 F_\gamma^4,d\theta>0). At the unique linear tuner (\gamma_*), (\gamma_*\int_0^1(1-\theta)F_{\gamma_*}^3d\theta=-A_4/2\), so the split average of (Q_0) is precisely (A_4(1-t)). The radial and beta expectations above are respectively (-\frac98 A_4\frac{120}{143}) and (-\frac14 A_4\frac{10}{11}). Thus
[
D_{\gamma_*,\mathrm{linear}}=-\frac{8 A_4}{189\cdot143 M}\left[81 M-270 C+\frac{195}2J\right].
]
A nonzero exact sign of the bracket would prove the same sign for tuned finite tanh at all sufficiently large finite (B/x). Indeed (h_B(z)=B\tanh(z/B)) converges pointwise to (z), (|h_B(z)|≤|z|), and (H_B≤1). The conditional passive expectation of the primitive is bounded by the absolute passive mean plus a multiple of (x/\sqrt{tR}), but one can avoid the apparent (R^{-1/2}) divergence: odd 1-Lipschitz (h_B) and symmetric centered Gaussian give (|\overline{h_B}|≤x(1-\theta)) exactly. Therefore dominated convergence holds for both scalar functionals, uniformly in (\gamma\in[-1,1]) by their polynomial dependence on gamma. The simple linear tuning root and the existing strict extremal signs imply convergence of the finite-marker tuning roots. This argument gives no explicit finite onset.

For directed replay, write (n=mD_0/(4ce)), and define (D_n=1+an+bn²), (K_n=1+kn+\ell n²), (G=(1+pn)K_n^{3/2}/D_n^5), (H=G/D_n), with coefficients as in the normalized strong chart. Then exactly
[
M=\int W_0,d\chi\int_0^\infty n^{-1/2}G(n)dn,quad
C=\int W_0,d\chi\int_0^\infty n^{-1/2}G(n)c(n)^2dn,quad
J=2\int W_0,d\chi\int_0^\infty n^{-1/2}H'(n)dn.
]
For the finite part change variable in both summands and subtract (n^{-3/2}); the difference between the original subtrahend and the new one integrates to zero, being twice a boundary difference of (z^{-1/2}-n^{-1/2}). Then integrate by parts, with vanishing endpoints in (n^{-1/2}(H-1)). The inner formulas hold for interior shapes; absolute shape integration for the (H') formula follows from bounded normalized coefficients on (n≤1), while for (n≥1) degree bounds give (|H'|≤(1+3+12)H/n≤16G/n), controlled by the finite (M). The substitution (n=y²) removes the square-root endpoint. Non-directed exploratory quadrature suggested (M/(\int W_0)\approx6.13), (C/(\int W_0)\approx1.04), (J/(\int W_0)\approx-1.80); these are **not** sign certification. The combined bracket integrand itself can have either sign, so simple pointwise domination of the bracket is not a justified shortcut.
