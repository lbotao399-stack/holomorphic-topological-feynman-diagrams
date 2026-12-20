# Certified reversal of high-frequency crossing shifts within the reversed mixed block

Use the **reversed** opposite-block assignment of NONPARALLEL_RANK4_EXACT_MIXED_THREE_WAVE.md: B=D on b and both x,y paths, C=N on c,e and the z path. Both junction waves must be sine, while the independent z wave is cosine. The two pure-wave phases below are dimensionless:
\[
P=Ap=\pi/2,\qquad Q_1=Aq_1=5\pi/2,\qquad Q_2=Aq_2=63\pi/32 .
\]
At fixed P, vary the w wave from \(Q_1\) to \(Q_2\). In either case the high z-frequency crossings are simple and asymptotically displaced at order \(1/R\), but **in opposite directions**: left for \(Q_1\), right for \(Q_2\). These two signs are certified by a new integer interval calculation, not by numerical extrapolation from the B=N,C=D graph. This is a frequency-driven reversal within the same mixed label assignment.

## Exact coefficient and directional criterion

Use the high-z endpoint result and the sharper decaying derivative bound from NONPARALLEL_RANK4_MIXED_BLOCK_HIGH_FREQUENCY_SHIFT.md and NONPARALLEL_RANK4_MIXED_BLOCK_NAMED_SHIFT_CERTIFICATE.md. The actual normalized amplitude at fixed P,Q has high-R oscillation \(-4\pi^2H_0\cos R/9+\mathsf C\sin R/R+o(R^{-1})\), \(H_0=\sin P\,\sin Q\), and nearest crossing displacement
\[
R_n-(n+\tfrac12)\pi=-\frac{9\mathsf C}{4\pi^2 H_0(n+\tfrac12)\pi}+o(n^{-1}).
\]
The derivative control used for sufficiently high uniqueness is genuinely decaying: the first split derivative uses \(\int W_s r e^{-a_s r}ds\le10/(3r)\) and the half-square inverse-distance moment, as in the named-shift correction; the older uniform but nondecaying split bound is not being used for this claim.

For the present B=D,C=N, the inverse-distance sum is even in u, and \(\sin(Pu)\sin(Qu)\) is even. Restrict to u>0 and make the same compact coordinates \(\eta=1-y^2,\xi=\eta x\) in the half-square. Put
\[
z=y\sqrt{2-y^2},\quad D_x=1-\eta^2x^2,\quad D_\eta=1-\eta^2,\quad
t=\frac{xz}{\sqrt{D_x}},\quad u=\frac{1-t}{1+t},
\]
\[
b_+(x,y)=\frac{\eta^4(x-1)^2(1+t)}{\sqrt{2-y^2}}(D_x^{3/2}+D_\eta^{3/2}).
\]
The exact paired coefficient is
\[
\mathsf C=\frac{5\pi^2}{24}\,\mathcal I_+(P,Q),\qquad
\mathcal I_+(P,Q)=\int_{-1}^1dx\int_0^1dy\,b_+(x,y)\sin(Pu)\sin(Qu).
\]
Indeed \(L_B^2=(\xi-\eta)^2\) and the N image selects the **sum** of the inverse-distance terms. With \(\alpha=\xi/\sqrt{1-\xi^2},\beta=\eta/\sqrt{1-\eta^2}\), their original weight is \((\alpha+\beta)(D_x^{3/2}+D_\eta^{3/2})/2\); the same absolute Jacobian \(2y\eta\) as in the earlier named-shift proof gives the displayed weight. Both the prefactor and the squared fold differ from the earlier B=N,C=D coefficient. The two interval results below show \(\mathsf C>0\) for both Q choices. Since \(H_0=1\) at Q1 but \(H_0=-\sin(\pi/32)<0\) at Q2, the displacement directions are opposite. The leading cosine phase also changes sign; the result concerns displacement relative to its same half-integer zeros, not just the overall amplitude sign.

## Controlled omitted strips and independent interval runs

Truncate only x to \([-63/64,63/64]\). At the left edge, where \(x<0\),
\[
1+t=\frac{1-x^2}{\sqrt{D_x}(\sqrt{D_x}+|x|z)}\le\frac{1-x^2}{D_x}.
\]
Using \(D_\eta\le D_x\le1\), this gives \(b_+\le16(1+x)\) there. On the right use the simple \(b_+\le4(1-x)^2\). Thus deleting the two x strips costs at most \(8/64^2+4/(3\cdot64^3)=0.001958211263\ldots\) in absolute value; all y in [0,1] is retained. This left-strip cancellation is specific to the reversed fold, and is needed for a useful certificate.

The checker reuses the exact outward integer interval machinery but enforces **both** sine phases independently. First multiply the u interval by \(P/\pi\) or \(Q/\pi\) exactly with integer outward rounding, reduce its midpoint by the rational period 2, enclose sine of that reduced scalar using the Machin-verified pi interval and exact Taylor remainder, then enlarge over the cell by the angle-radius Lipschitz bound. The amplitude enclosure uses the new squared fold and **sum** in \(b_+\). Monotonic corner evaluation for t is unchanged. The exact grid and rounding never use floating-point operations for containment; printed diagnostics alone are decimal conversions.

For \(P=\pi/2,Q_1=5\pi/2\), a 128² grid gives the following strict outward enclosure including the omitted strips:
\[
0.0375678171<\mathcal I_+(P,Q_1)<0.1729785878.
\]
For \(P=\pi/2,Q_2=63\pi/32\), a 256² grid gives
\[
0.0063240845<\mathcal I_+(P,Q_2)<0.0738106335.
\]
Thus both order-1/R shift coefficients are rigorously nonzero. Continuity of the coefficient in P,Q follows by dominated convergence with the earlier inverse-distance half-square weight, so the signs are stable to small parameter perturbations around each benchmark. There is no assertion of uniqueness of a shift-zero as Q varies, nor of a named finite N after which the asymptotic displacements become visible. The result concerns the normalized boundary period, not a physical counterterm.


[Directed integer replay of both sine phases](check_mixed_reversed_block_shift_switch_interval.py).

