# Uniform-Dirichlet two-site logarithm along a fixed momentum ray

As a comparison with [the uniform joint Neumann result](TWO_SITE_NEUMANN_JOINT_LOW_MOMENTUM.md), take the same coupled rank-two graph but uniform Dirichlet real conditions. By repository parity the first long-branch source is \(f(x)=\cos(qx)\) and the junction source is \(g(u)=i\sin(pu)\). Let \((p,q)=t(P,Q)\) for a fixed real direction \((P,Q)\ne(0,0)\) and \(t\downarrow0\), and let \(v=A(|p|+|q|)\) at fixed height \(A>0\). In the established Ward orientation,
\[
\mathcal K_D(p,q)=i\frac{16\pi}{15}\lambda_1\lambda_2\,pA\log(1/v)+O_{P,Q,\lambda}(v).
\]
This includes \(P=\pm Q\). On \(P=0\) the odd junction source is zero identically, and on \(Q=0\) this is the exact one-site Dirichlet leading behavior. Unlike the uniform Neumann quadratic logarithm, the branch cosine momentum does not enter the leading Dirichlet logarithm along a fixed ray. The estimate is not asserted uniformly in frequency ratios tending to zero.

## Projected kernel estimates

Use the spatial coefficients and heat factors from TWO_SITE_PARALLEL_JUNCTION_WARD.md. Let \(D_Y^\Delta=F_Y(A-u)-F_Y(A+u)\), \(F_T^\pm=(F_T(A-w)\pm F_T(A+w))/2\), \(D_T^\pm=(D_T(A-w)\pm D_T(A+w))/2\) with \(w=x\) for the a edge and \(w=u\) for the b edge, and set
\[
T_F=F_d(x-u)-F_d(x+u),\quad
S_D=D_d(x-u)+D_d(x+u),\quad
T_D=D_d(x-u)-D_d(x+u).
\]
Suppressing the common \(Y/\Delta\), the parity-projected U for \(f'g\) and V for \(fg'\) are exactly
\[
U=D_Y^\Delta[-h_b D_b^-F_a^-T_F-h_d F_b^+F_a^-S_D],\qquad
V=D_Y^\Delta[-h_a F_b^+D_a^+T_F+h_d F_b^+F_a^-T_D].
\]
They follow by summing path signs with \(\sigma\tau\) and projecting U odd in each variable and V even in each. Every term has a centered difference on the central real heat coefficient, since \(F_b^+\) is a sum of two odd heat factors. The heat estimates of the mixed Ward theorem give \(|U|\le C\min(1,A/|u|)/r\) after the time integrations, for \(r\) outside the fixed anchor core. In a cone near \(u=0\) the two factors \(T_F,T_D\) each gain \(|u|/r\) by the mean-value theorem (the distances \(x\pm u\) are both comparable to r). Thus V satisfies the improved global far bound \(C A/r^2\). The same bounds with an extra \(1/r\) hold after tangent differentiation in a safe cone; near \(u=0\) take the x derivative, preserving the possibly small central and unsourced branch residuals.

## Difference from the one-site source

The exact difference from \(q=0\) has source factors \(f'g\) and \((f-1)g'\). Put \(\Omega=|p|+|q|\) and \(M=1/\Omega\) (for sufficiently small t this exceeds the anchor core). On the radius-M core, 
\(|f'g|\le q^2|x||p u|\) cancels the possible \(1/|u|\) loss of U, and \(|(f-1)g'|\le C q^2x^2|p|\) is estimated against \(A/r^2\) for V. Each core integral is \(O(A\Omega)\). Compact spatial neighborhoods of the anchor singularity are covered by the local reciprocal time majorant and their higher-order source zeros.

For the full outer contribution, away from the \(u=0\) cone both projected coefficients are \(O(A/r^2)\). On a nonresonant cone an integration by parts along the tangent preserving any small heat residual costs \(O(1/\Omega)\) at a fixed ray and gains \(1/r\); the source prefactor cancels that frequency denominator. Thus its tail is \(O(A/M)\). In the u=0 cone, handle U with the x phase only: the q prefactor in \(f'\) cancels integration by parts, while the undifferentiated \(\sin(pu)\) satisfies
\[
\int_{|u|\le cr}\min(1,A/|u|)\,|\sin(pu)|\,du
\le C A[1+\log_+(r|p|)]
\]
for sufficiently small |p|. The resulting x tail is \(O(A/M)\). V in that cone uses the same x phase and its \(A/r^2\) bound, with the finite fixed-ray factor \(|p/q|\). The case q=0 is the known one-site problem, not that estimate with a zero denominator.

At a resonant diagonal \(p+\sigma q=0\), use the exact Euler-combined coefficient of [the resonant Euler cancellation](TWO_SITE_RESONANT_FOURIER.md). The parity products \(f'g\) and \(fg'\) are both even under simultaneous \((x,u)\mapsto(-x,-u)\); the kernel is therefore its **A-odd** part, half the difference between +A and −A. On the diagonal cone put \(w=x-\sigma u\); all other heat distances are comparable to r, while w is independent of A. In the exact combined bracket, an A derivative on other heat factors gains \(1/r\), and the explicit derivative of \((\sigma-1)A-\sigma w\) contributes the same \(C/r^2\) bound after the time integral. Thus the A-odd resonant coefficient, including its source frequency, is bounded by \(C\Omega A/r^2\), and two transverse derivatives outside a w tube by \(C\Omega A/(r^2 w^2)\). Use tube width \(1/\Omega\): inside it absolute integration gives \(O(A/M)\), and outside two transverse integrations by parts give the same bound. This treats both resonant rays, with no inference from a generic-direction formula.

For the q=0 comparison outer region, when \(|u|<M/2\) and spatial radius exceeds M, the improved V bound gives \(O(A|p|)\) directly. In the annulus \(M/2<|u|<M\) the difference between the exterior integral and the complete x integral is also \(O(A|p|)\). For the remaining integrated-u expression, the exact one-site Dirichlet scalar tail \(O(A/|u|)\) with derivative \(O(A/u^2)\) gives \(O(A/M)\) by a single cosine integration by parts. Thus all outer terms in the difference are \(O(A\Omega)\). The difference from the one-site value is thereby \(O(v)\), and the audited one-site Dirichlet logarithm supplies the displayed coefficient (the fixed ray permits replacing \(\log(1/|pA|)\) by \(\log(1/v)\) at cost O(v)).

The companion checks both parity projections symbolically. Its analytic estimates use the same finite-box Ward orientation and independent mixed-source checks already documented in the two-site Dirichlet/mixed notes. No contact or counterterm identification is made.
