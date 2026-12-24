# Generic unmatched-z branch: exact source separation, a3 compact kernel and off-node signs

Use the actual graph of NONPARALLEL_RANK4_UNMATCHED_Z_FINITE_WAVE_ALTERNATION.md, with **only d3 Neumann** and all other edges D. The junction profiles are F even and G odd, x/y unsourced, and the z source is the actual odd \(H(z)=\sin(kz)\). Write \(P=Ap,Q=Aq,R=Ak\). Then throughout the fixed-frequency jointly removed lower chain, not merely at z nodes,
\[
\boxed{K=\sin R\left[\mathcal A_3[F,G]-\frac{4\pi^2}{9}F(A)G(A)\right]
-\frac{2\pi^2}{3}F(A)G(A)I(R).}
\]
Here \(I(R)\) is the closed sine-integral scalar of the node theorem, and \(\mathcal A_3\) is a single, R-independent absolutely integrated quotient given below. Thus all dependence on the independent z frequency reduces to two explicit one-variable functions, with just one fixed junction coefficient to compute.

## Why this is the full generic-R oriented decomposition

In the node proof, the only use of \(H(A)=0\) for a singleton was on a3. Retaining that normal now gives \(H(A)\mathcal A_3\): z sits at A and the survivor d3 is N. On d3 the survivor a3 is D and its c parallel swap still kills the group, including the substituted even product \(G(w)H(w)\). All x/y singletons, b/e/S1 swaps and the independent c odd-return zero are unchanged at arbitrary finite R. In total collapse and S4 the low fully anchored z value is \(H(A)\); with their original signs these give \(-4\pi^2 F(A)G(A)H(A)/9\). S2/S3 keep exactly the nonconstant odd split return of the node proof for all R, and no other source slot changes. The exact affine joint exhaustion applies channelwise with bounded profiles and the same signed face orientations, so these terms exhaust the actual finite-cutoff lower chain limit. In particular this argument is not extrapolation of a finite collection of z nodes.

## Exact compact representation of the remaining junction coefficient

Use the w-pair base-time notation and reflected-L scalar gate of NONPARALLEL_RANK4_C_ONLY_COMPACT_BESSEL_PAIR.md, but do **not** take a difference of normal groups. On the a3 normal the original inward/real sign is - and the prefactor before the four-slot determinant is \(-16/\pi\) in the split-first chart (see the original c-only pair orientation audit). The hol sources are \(l=s_x+s_y,\mu=-3/2\); d3 becomes the physical N edge L. Its reflected image has weight +, not the D weight from the c-only original pair. After the pointwise reflected-L factor \(2A\) and slot normalization \(1/16\), the prefactor is therefore \(-2A/\pi\), numerically the same as the c-only pair but for a different reason. The surviving alternative of e and both x/y ears are D. The original degree/row-order signs are unchanged; the altered edge is not in the normal.

For \(P_c=g_b+g_X+g_Y,\ Q_c=g_c+g_L,\ j=g_e,\ \Delta=P_cQ_c+j(P_c+Q_c)\), the hol numerator is \(UW Z\wedge B+W^2 Z\wedge C\) before averaging the x/y split fractions. The (constant and quadratic) moments are exact:
\[
a_3=\overline{UW}=\frac{(Q_c-j/2)(-3P_c/2-j/2)+(Q_c+j)j/6}{\Delta^2},\qquad
b_3=\overline{W^2}=\frac{(-3P_c/2-j/2)^2+j^2/6}{\Delta^2}.
\]
Here \(\bar l=1,\operatorname{var}(l)=1/6\). Midpoint substitution in these quadratics without the covariance would be wrong. The reduced cubic is
\(z_X z_Y[a_3 z_e+(a_3-b_3)z_b]/\Delta\), with remaining image weights \(\sigma_x\sigma_y\sigma_e\) and the common \(-2A/\pi\) stated above. Thus the earlier exact six compact Bessel simplexes of dimensions 3 and 4 apply verbatim to compatible waves at the two junctions after replacing a,b by a3,b3 (the conductivity notation \(P_c,Q_c\) is distinct from the frequencies). In particular only reflected L appears, so the radial Gaussian rate at positive interior simplex is strictly positive. The exact Beta grouping, Gaussian moments and Bessel powers are those of the earlier reduction; absolute quotient convergence justifies their combined compact exhaustion, without assuming separate termwise convergence at a simplex boundary. The numeric smoke checker is a direct implementation of that coefficient replacement, not a bound or priority claim.

## A generic off-node sign from the a3 tail

There is a different, asymptotic open sign regime away from all nodes. For \(F(u)=\cos(pu),G(w)=\sin(qw)\), and fixed finite C, the a3 coefficient has
\[
\mathcal A_3[F,G]=-\frac{232\pi^2}{315}\,Q\log(1/|Q|)
+o_C(|Q|\log(1/|Q|)),\qquad |P|\le C|Q|,\quad Q\to0 .
\]
This is a sign in the *junction* low-frequency wedge for the generic reduction, not a high-z or a Bessel-axis extrapolation.

To compute it, scale positive w to one, u=wU, and conductances by \(w^{-2}\), leaving \(A/w=\delta\). At \(\delta=0\), all four x/y signed products give identical positive Gaussian products after their image weights, and the two e images also give identical contributions after u reflection. Fuse b,x,y to shape 5/2 and c,L to shape 3 with beta multipliers \(2\pi/3\) and \(\pi/8\), respectively. In the standard variables \(S=P_c+j,x=j/S,Q_c=Sy,\beta=x(1-x)\), the Gaussian mean u is x for the positive e alternative, variance \(1/(2S)\). At fixed S the dimensionless numerator for the two moments of the cubic is
\[
\frac{x^2(9-7x)(y+\beta)/6+
[(9-7x)y+x(21x^2-52x+36)]/(12S)}
{S^2(y+\beta)^2}.
\]
Both terms are nonnegative. The integral after the common radial Gamma and y Beta integrals is
\[
\sqrt\pi\left[\Gamma(5/2)B(3,3/2)\frac{13}{36}
+\frac{\Gamma(3/2)}{12}\big(B(4,1/2)\frac{10}{3}+17B(3,3/2)\big)\right]
=\frac{29\pi}{105}.
\]
The same reflected-L and fused-shape prefactor as the previous tail calculation is \(-4\pi/3\). Thus the positive-w density tail is \(-116\pi^2 A/(315w^2)+o(w^{-2})\), and odd symmetry in w doubles its logarithmic sine coefficient. Oddness follows by reflecting w, exchanging c,L (same shapes) and flipping the e image, so the in-plane cosine does not spoil it.

The absolute corner estimate used for the previous uniform c-only tail applies after this explicit coefficient replacement. To check the only delicate change, in the notation of that proof let \(\lambda=(P_+-P_-)/P_c,\ v=1-\lambda^2\) and \(\sigma=\sigma_e\). After clearing \(S^2(y+\beta)^2\), the third Gaussian mean numerator is
\[
(\sigma-\delta)(9-7x)(y+\beta)/6-\delta\, b_{\rm num}(1-x)(1-\lambda),\qquad
b_{\rm num}=(x-\tfrac32)^2+x^2/6 .
\]
Its slope in u is the bounded coefficient \(b_{\rm num}\); these have the same \(O(y+\beta)+\delta(1-\lambda)O(1)\) small-corner structure as the previous cubic proof. For \(x+y=t\to0\), a term with k centered Gaussian factors still has radial kernel \(t^{1/2}(t+\delta^2 v)^{-(5-k)/2}\). The old Beta-integrable endpoint divisions and mean offsets are unchanged. At x→1 the third slope lacks the former additional \(1-x\) factor, but this does not impede integration: the k≥1 term with maximal required y decay then has bound \(O((1-x)^{-2})\) after integrating y, absorbed by the measure factor \((1-x)^{3/2}\), leaving integrable exponent \(-1/2\). For k=0 the third mean still supplies \(y+\beta\) (its extra δ term contains \(1-x\)), giving the former no-worse \((1-x)^{-3/2}\) cost. Large y remains integrable. Therefore the scaled absolute mass is bounded, its difference tends to zero with \((A/|w|,pw)\to(0,0)\), and the log-band extraction with \(|P|\le C|Q|\) applies exactly as before. This justifies the displayed uniform logarithmic law without trying to extrapolate numerically from the Bessel checker.

For example at fixed \(R=\pi/2\), its sine coefficient is positive while the a3 logarithm is negative; the other two terms in the full formula are only O(Q). Thus for sufficiently small \(Q>0\) and \(0<P<CQ\), the **full** three-active-wave unmatched graph has a strictly negative period off all z nodes. This is distinct from the exact positive π node benchmark and from its explicit tiny neighborhood. No rule is asserted for simultaneous unbounded R, nor for physical renormalized contact distributions.
