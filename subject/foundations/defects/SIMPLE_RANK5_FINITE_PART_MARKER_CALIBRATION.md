# Independent finite-part calibration by Gaussian and tent terminal markers

Use the actual single-label rank-five graph of SIMPLE_RANK5_NAMED_LABEL_NARROW_TERMINAL.md with its same sources, outer profiles, and label colors. Only the marker shape at the second active terminal is changed between two physically admissible bounded continuous even profiles. Denote by μ the exact signed old projective law of U=|X_0/X_1| after the sourced-ear multiplier, sign(x0), and physical core channels are included. It has no atom at 0 or infinity and finite total variation. Its tail A(t)=μ(U>t) satisfies
$$
 A(t)=D/t+O(t^{-1-1/17}),\qquad D>0
$$
by the quantitative named coarea, with orientation chosen as in that theorem. Set
$$
 H=\int_0^1 A(t)dt+\int_1^\infty[A(t)-D/t]dt .
$$
This is a different, sharp-threshold tail finite part, not the earlier Gaussian response finite part.

For a marker shape b(s), initially b_G(s)=exp(−s²) or b_T(s)=max(1−s,0) for s≥0, the old conditional amplitude is
(O_b(t)=\int b(t/U)dμ\).
Put (q_b=\int_0^\infty b(s)ds) and write (C_b=q_b D). The finite Gaussian and tent constants in the actual rank-five exterior width expansion are
$$
 B_b=\lim_{T\to\infty}
 \left[\int_0^T O_b(t)dt - C_b\log T\right]
 =q_b H + D j_b ,
\qquad j_b=-\int_0^\infty [-w b'(w)]\log w\,dw .
$$
Thus one independently calibrated tent or tail-threshold observable determines the original Gaussian finite part up to **only a universal constant**, without a numerical graph quadrature.

## Direct ratio derivative proof

At any finite T, integrate t in O_b first. It gives (int U F_b(T/U)dμ), where (F_b(w)=\int_0^w b(v)dv). The test U F_b(T/U) is bounded by T sup b and vanishes at U=0. Its U derivative is
(J_b(T/U)), with (J_b(w)=F_b(w)-w b(w)), (J_b'(w)=-w b'(w)), (J_b(∞)=q_b).
Signed tail integration, justified by finite absolute measure and bounded integrand before exchange (or by its monotone nonnegative test derivative), gives exactly
$$
 \int_0^T O_b(t)dt =\int_0^\infty A(u)J_b(T/u)du .
$$
Write (A(u)=D\mathbf{1}_{u\ge1}/u +[A(u)-D\mathbf{1}_{u\ge1}/u]). The bracket is integrable; its term converges to q_b H by bounded convergence. The first term is (D\int_0^T J_b(w)dw/w =D q_b\log T + D j_b+o(1)). Integrating by parts in w gives the displayed j_b, since J_b(0)=0 with a polynomial rate and J_b-q_b decays rapidly or is exactly zero above 1. This is an independent proof of the original finite-part calibration directly from the signed tail, rather than inserting the previously derived small-L asymptotic into its own defining response.

## Exact regulator switch

Gaussian gives (q_G=\sqrt\pi/2), (J_G'=2w^2 e^{-w^2}), and (j_G=-\Gamma'(3/2)/2=-(\sqrt\pi/4)\psi(3/2)). Here ψ is the logarithmic Gamma derivative and ψ(3/2)=2−γ_E−2log2. Tent gives (q_T=1/2), (J_T(w)=w^2/2) for w≤1 and 1/2 afterward, (j_T=1/4). Therefore
$$
 \frac{B_G}{q_G}-\frac{B_T}{q_T}
   =-\frac{D}{2}\,[3-\gamma_E-2\log2].
$$
Dividing the signed physical wedge's whole small-L coefficient by q likewise cancels every graph-dependent leading orientation/source factor; this relationship is between two actual marker shapes for the same individual label. In particular the general exterior tent f0 and g expansion is (\epsilon\eta/2[-C_b\log(1/\eta)+C_b(1+\rho/2-\log\rho)-B_b+O_\rho(\eta^{1/17})]), η=L/A, ρ=δ/A. The common quantitative rate follows either directly from the old ratio tail and the marker derivative (-b') or from the same chart displacement. Neither numerical value of H nor of the full mixed kernel is asserted.

The check_rank5_finite_part_marker_calibration.py replay uses an intentionally signed synthetic Pareto difference, independently integrates its direct ratio response and compares both finite parts to their exact analytic values. This cross-check is on regulator and sign conventions, not numerical evidence for D/H of the actual graph.
