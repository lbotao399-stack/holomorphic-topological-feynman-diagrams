# Genuine three-source quadratic angular term via a nonzero normal jump

Rank-three parallel-junction graph, central Neumann, two sourced long branches N/N and a third, unsourced D/D. Put \(\lambda_0=\lambda_1=\lambda_2=0,\lambda_3=1\); use the same exterior order and normalized chain as MIXED_RANK3_THREE_SITE_LINEAR_ORIGIN.md. The junction projection is odd and the two branch projections are even. For every fixed real direction \((p,q_1,q_2)\), every \(A>0\), and \(t\downarrow0\),
\[
\mathcal K(A;tp,tq_1,tq_2)=A^2t^2\,\mathscr C(p,q_1,q_2)+o(t^2).
\]
Here \(\mathscr C\) is a continuous angular function, vanishes whenever any of its three arguments is zero, and is **not identically zero**. This is a genuinely three-source quadratic term, not a coefficient inferred from the axes. The proof of nonvanishing below is through an explicit nonzero contact jump in the *position Ward coefficient followed by a normal derivative test*. It does not name a renormalized contact term or specify one numerical nonzero frequency triple.

## Existence and scope of the coefficient

Replace each even branch profile by \(f_i(x_i)=\cos(q_i x_i)-1\). Its constant component makes the corresponding branch unsourced, and then the exact holomorphic split in the Ward bulk supplies its divergence \(\lambda_i=0\). The full resulting axis terms vanish: at nonzero frequency the upper flux vanishes, and at the all-zero vector it vanishes by odd junction projection. Therefore this double subtraction leaves \(\mathcal K\) unchanged (equivalently the amplitude equals the genuine branch-subtracted mixed difference). Junction parity also makes the p=0 axis exactly zero. From the exact scaling it suffices to study \(A\downarrow0\) at fixed frequencies.

The centered first-edge factor on both sourced branches vanishes at \(A=0\), in each bulk Ward term, including differentiated branches. After dividing each centered factor by A, its bound is \(C/|x_i|\) times the ordinary softened heat factor: for \(|x_i|>2A\) apply a first derivative heat estimate along the shift interval; otherwise divide the separate factors by A and use \(1/A\le 2/|x_i|\). The two branch profiles now obey \(|f_i(x)|\le C\min(x^2,1)\), \(|f_i'(x)|\le C\min(|x|,1)\) on a fixed compact frequency set. Thus every divided term is locally bounded by the standard product reciprocal \(R_1^{-1}R_2^{-1}\) times bounded profile weights at \(x_i=0\), and at infinity the same \(1/|x_i|\) improvements as before. Uniform local \(L^s\) for \(1<s<3/2\) and the residual-strip deletion argument of the origin note prove compact convergence, including the first-edge derivative limits away from exceptional residuals. At large u every branch integrated bound is \(O((1+\log|u|)/|u|)\); their product is integrable uniformly. Both cutoffs were removed for each fixed A by the two-Neumann theorem, so no division is applied to a finite-cutoff upper error. This proves that \(\mathscr C\) equals the ordered bulk Ward integral with the A derivative on each centered first edge, all residuals otherwise at \(A=0\), and with both branch-subtracted profiles. The argument gives continuity on frequency compacts (including axes) and at most polynomial growth in the three frequency variables. It also applies to smooth position tests even in each branch coordinate and odd in u, with subtraction \(f_i(x_i)-f_i(0)\) replaced by the corresponding subtraction of the whole position test. Fourier inversion against Schwartz frequency data is justified by the same majorants, with polynomial frequency weights. It remains to show \(\mathscr C\ne0\).

## Source rows without split dependence and one explicit spectator branch scalar

Use times \(b\) central, \(a_i,d_i\) the two sourced branch slots, \(X_i=a_i+d_i\) and \(s_i=a_i/X_i\), and \(Y\) and \(s_3\) for the unsourced branch. With \(S=1/X_1+1/X_2+1/Y\) and \(h_*=\lambda_3 s_3/(1+bS)\), the sourced \(v_i\) are exactly
\[
h_*\bigl[(b/X_i)dX_i-db\bigr] .
\]
After the unsourced split has been filled, the hol factor is the wedge of these two displayed rows times the positive \(\lambda_3 Y/\det M\) and the split form. In any term in which the Ward derivative is not at source 2, the branch 2 spatial differential is \(dx_2\) and its \(ds_2\) must be supplied by the real form; its product becomes a scalar after integrating \(dx_2\,ds_2\). For one image the coefficient in \(P_{a_2}P_{d_2}\) equals
\[
\frac{1}{4\sqrt{s_2(1-s_2)}}\partial_{x_2}\exp\!\left[-\frac{(A-x_2)^2}{X_2s_2}-\frac{(x_2-\sigma u)^2}{X_2(1-s_2)}\right].
\]
It is the two-by-two Jacobian in \(dx_2\,ds_2\). Completing the square, integrating the cosine profile by parts and summing the two N images gives the A derivative of this scalar at zero:
\[
J_X(q,u)=\frac{\sqrt{\pi X}\,q}{2}\int_0^1
 e^{-u^2/X-q^2Xs(1-s)/4}
 \left[(1-s)q\cos(qsu)+(2u/X)\sin(qsu)\right]ds .
\]
Thus \(q^{-2}J_X(q,u)\) tends to a strictly positive function for \(u>0\) and positive X, and in magnitude is bounded by \(C\sqrt X(1+u^2/X)e^{-u^2/X}\), using \(|\sin(qsu)|\le |qsu|\). The constant subtraction has zero \(dx_2\,ds_2\) integral and does not alter J.

## Isolating the nonzero normal jump

Use a smooth real bump g supported in \(1<u<2\), not negative and not identically zero, and a smooth even tube bump \(\chi((x_1-u)/\delta)\), with \(\chi(0)=1\) and compact support. Extend to odd u and even \(x_1\) with the required parity (and an optional common factor i). Take \(f_2=\cos(q_2x_2)-1\), \(q_2\ne0\). The subtraction at \(x_1=0\) is identically zero for small δ. This general product-in-x2 test is admissible by the previously justified bulk limit/Fourier inversion. Its ∂u and ∂x1 derivatives isolate the jump of the **normal** Ward coefficient across \(n=x_1-u=0\): on each side integrate \(\chi'(n/\delta)/\delta\), giving opposite constants of absolute value one; terms multiplied by \(\chi\) without a derivative normal to the tube vanish as δ→0. The reflected tube and u extension add by parity, not cancel.

For the direct image d1 residual \(n\), only its time-slot factor has a nonzero jump after integrating its time. Precisely \(F_{d_1}(n)dd_1\to\operatorname{sgn}(n)\sqrt\pi\,\delta_{d_1=0}\) as measures on the half-line: rescale \(d_1=n^2 v\), with integrable mass \(v^{-3/2}e^{-1/v}\). Its spatial factor \(D_{d_1}(n)\) is continuous in the integrated time expression by the bound \(d_1^{-1/2}\) near zero. The other image residual \(x_1+u\) is bounded away from zero here and has no jump. In the normal combination, the factor \(dd_1\) from the time slot is paired with the derivative-normal form \(dn=d(x_1-u)\); after taking the jump the common Gaussian mass is strictly nonzero and the remaining normal contraction is exactly the real product on the collapsed d1 edge. To see the sign/slot content explicitly, set \(x_1=\sigma u\) after inserting \(dn\); any remaining spatial \(dx_1\) can be replaced by \(\sigma\,du\). The two image tubes supply \(P_a(A-u)+P_a(A+u)\) for the surviving first edge. Its A derivative at A=0 is
\[
-4F_a(u)\,du-F'_a(u)\,da,\qquad F'_a(u)=D_a(u)(1-2u^2/a)/a .
\]
The central direct form at A=0 is \(-D_b(u)du+\frac12F_b(u)db\), and the unsourced D time slot after its image sum is \(+F_Y(u)dY\) times the common convolution normalization. The real du-first part of the central wedge with the first-edge derivative is \(D_bF'_a\,da+2F_bF_a\,db\). Because real branch 2 supplied its own split, the remaining hol factor selects \(dX_2\) and the row \((b/a)da-db\). Wedging this row with that du-first part gives on \(db\,da\) the exact simple coefficient
\[
-2(b/a)F_bF_a-D_bF'_a=-D_bD_a/a .
\]
Here \(bF_b=uD_b\), so the terms proportional to \(u^2/a\) cancel. All omitted signs are common orientation and other nonzero constants. There is only this b/a contraction in the normal jump.

For rigor in the limiting operation, take \(u\in[1,2], |n|\le1/4\), and \(d_1\le1\). With \(X_1=a+d_1\), the spectator time density of the jump-bearing slots, after using the J bound and factoring \(q_2^2\), is at most a constant times
\[
\frac{b^{1/2}a^{-5/2}X_2^{-3/2}Y^{-3/2}}
 {(1+b(1/X_1+1/X_2+1/Y))^3}\,
 e^{-c(1/b+1/a+1/X_2+1/Y)}(1+1/a)(1+1/X_2).
\]
This follows by inserting the displayed hol rows and the first heat derivative; the time b absolute slot satisfies \(b|F_b|=uD_b\). Since \(a\le X_1\le a+1\), integrate b with bound \(C\min(a+1,Y)^{3/2}\le C(a+1)^{5/4}Y^{1/4}\); all remaining time powers are integrable at infinity and the Gaussians protect zero. Thus the approximate-identity jump and the subsequent \(q_2^{-2}\) limit are justified by dominated integration. The d1 spatial alternative has the same spectator bound times at most \(Cd_1^{-1/2}\) for \(d_1\le1\), hence is continuous. For \(d_1\ge1\), use \(F_{d_1}(n)=O(d_1^{-3/2})\), \(D_{d_1}(n)=O(d_1^{-1/2})\) uniformly near the tube. After integrating b with \(C X_1^{5/4}Y^{1/4}\), a d1 time slot has residual large-time weights \(a^{-3/2}X_1^{1/4}d_1^{-3/2}\), integrable since \(X_1^{1/4}\le a^{1/4}+d_1^{1/4}\). A d1 spatial slot gains another \(X_1^{-1}\) from its hol coefficient, so it instead costs \(a^{-3/2}X_1^{-3/4}d_1^{-1/2}\), also integrable using \(X_1\ge d_1\). The other factors, including e^{-c/a} at small a, are bounded by the same spectator estimates. This proves continuity of the \(d_1\ge1\) part as well. Terms without a tube derivative vanish by uniform local integrability of the divided bulk on its shrinking support. No other lower face or proposed contact term is assumed; this argument computes the jump directly in the Ward coefficient.

The resulting jump pairing has a nonzero fixed sign after dividing by \(q_2^2\) and taking \(q_2\to0\): the last exact heat monomial has strict sign, \(F_Y(u)>0\) for \(u>0\), \(J_X/q_2^2>0\) in the limit, the remaining hol coefficient \(b\lambda_3 Y h_*^2/(X_2\det M)\) is positive for positive times and \(0<s_3<1\), and g is nonnegative. Thus for all sufficiently small fixed nonzero \(q_2\) the tube limit is nonzero. If \(\mathscr C(p,q_1,q_2)\) were identically zero as a function of \((p,q_1)\) for this \(q_2\), Fourier inversion with the projected tube tests would give zero, contradicting the jump. Since \(\mathscr C\) is continuous and vanishes on its coordinate axes, it is nonzero on an open set of genuinely three-site wave directions. This does not supply a named numerical point of that set.


### Exact positive moment in the normal jump

The reduced absolute spectator integral just used can itself be given in closed form. Exclude only the common real normal-coordinate jump and exterior/convolution normalization, and include the \(s_3\)-average and the \(J_X/q_2^2\) limit. The former contributes \(1/3\) and the latter \(\sqrt{\pi X}e^{-u^2/X}(1/2+u^2/X)/2\). The remaining integral for \(u>0\) is therefore
\[
\frac{\sqrt\pi\,u}{6}\int_{(0,\infty)^4}
\frac{b^{1/2}a^{-5/2}X^{-3/2}Y^{-3/2}}
{(1+b(1/a+1/X+1/Y))^3}
e^{-u^2(1/b+1/a+1/X+1/Y)}(1/2+u^2/X)\,db\,da\,dX\,dY .
\]
This has the exact value \(5\pi^{5/2}/(1152u)\). Indeed put \((\beta,\alpha,\xi,\gamma)=(1/b,1/a,1/X,1/Y)\), \(r=\beta+\alpha+\xi+\gamma\). The density numerator becomes \(\beta^{1/2}\alpha^{1/2}\xi^{-1/2}\gamma^{-1/2}\), with the denominator \(r^3\). Thus the simplex exponents are \((3/2,3/2,1/2,1/2)\), angular mass \(\pi^2/24\) and mean \(\mathbb E(\xi/r)=1/8\); the total radial power is zero. The two radial terms integrate to \((1/2+1/8)u^{-2}\) times the angular mass, yielding the stated rational multiple. This evaluates a positive spectator moment of the genuine three-source angular coefficient, not a full angular Fourier transform at an assigned momentum.
