# A7 physical weighted ray: global balanced chart and uniform one-sided tail

Source: the [pinned physical wedge proof](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/9bafde195c7076200f3d3e15f6e2b2d5d006edb2/explore/ht-frontiers/protected_A7_endpoint_locked_chain/ASYMPTOTIC_LOGS/J0_HALF_PERCENT_WEDGE_INTEGRATED_NEGATIVITY.md) and its companion checker. The conditional physical function $S(W,Z)$ includes the angular projective Jacobian, and the actual remaining measure is $dW\,dZ$. This appendix changes variables in that same physical integral, not in an auxiliary contour or an unweighted angular average.

## Exact compact formula and why its assumptions hold here

Use the same R_int and denominator-cleared polynomials Ψ_int, L_int, Q_int as the pinned checker; call them N, Ψ, L, Q here. The checker explicitly constructs and verifies the full positive 5x5 shape matrix K, including every off-diagonal entry. In its notation Dmat=K[:4,:4], kvec=K[:4,4]. Before positive denominator clearing, Ψ is the sum over spanning trees of the complete four-vertex graph, with term [product of Dmat_ij over the edges] times product u_i^(deg_i−1); L=u^T kvec; Q=u^T Dmat u. The checker explicitly tests degrees (2,1,2) and uses homogeneous embeddings (N,Ψ,L,Q) of degrees (72,2,1,2). In particular each of the four star trees is present and contributes the strictly positive coefficient s_i=product_(j≠i) Dmat_ij times u_i²; each Q diagonal contributes a strictly positive coefficient Dmat_ii; all four coefficients of L are positive. For the cleared polynomials the respective coefficients carry only the fixed positive clearing factors, so denote the actual cleared coefficients by s_i,d_i,l_i. On the whole closed positive simplex sum u_i=1,
 Ψ≥a=(min_i s_i)/4, L≥b=min_i l_i, Q≥c=(min_i d_i)/4,
by sum u_i²≥1/4. These bounds are positive on the corners as well as on every open and closed face. The exact signed numerator is a homogeneous polynomial, so its coefficient ℓ1 norm bounds it independently of its signs on this simplex. No positivity of N is asserted.

Define Φ=N/(Ψ^(39/2)L^15Q^12). Its exact degree is 72−39−15−24=−6. With C<0 and λ>0 the same constants appearing in the pinned finite and far chart, the pinned signed density has prefactor √(T W Z) and physical T integration gives
 S(W,Z)=C λ √(W Z) ∫_0^∞ √T Φ(1,T,W,Z)dT.
Equivalently this follows by replacing the pinned finite-chart scaling factor (1+W) by a general positive scale and using degree −6. All normalizations here are from the same raw physical numerator and positive denominator clearing, not independently normalized strips.

Now set R=W+Z, x=Z/R, h=R/(1+R), T=(1+R)y, y=t/(1−t). Scale the homogeneous vector by (1+R)/(1−t); the remaining normalized vector is
 U=((1−h)(1−t), t, h(1−x)(1−t), h x(1−t)).
All entries are nonnegative and sum to one, including when h,x or t is an endpoint. The factors from Φ, √T and dT are respectively (1+R)^(-6)(1−t)^6, (1+R)^(1/2)t^(1/2)(1−t)^(-1/2), and (1+R)(1−t)^(-2)dt. Therefore
 H_b(h,x)=∫_0^1 t^(1/2)(1−t)^(7/2) Φ(U)dt,
 S(W,Z)=C λ R√[x(1−x)](1+R)^(-9/2) H_b(h,x).
Since the bounds above hold on the entire cube and the Jacobi weight is integrable, H_b is bounded and continuous even at x=0,1; differentiation in h and x is justified by the same positive denominator bounds. The weight integrals and coefficient moments are of the actual signed N, so this is not an argument dropping its cancellations. The original far chart J_old(ε,q) with ε=1/W and q=Z/W is related exactly to the balanced far chart J_bal, using T=R y, by
 J_old(ε,q)=(1+q)^(-9/2) J_bal(ε/(1+q),q/(1+q)).
This follows either by equating the physical prefactors or by degree −6 and the 3/2 scaling of √T dT. Thus at fixed bounded ε the numerical shape quoted in the old chart decays in magnitude as O(q^(-9/2)) for q→∞; this is not a sign assertion. At q→0 the stripped shape itself is regular; the vanishing √q belongs to the explicit physical prefactor.

## Exact measures and certified tail criterion

|∂(W,Z)/∂(R,x)|=R, R²(1+R)^(-9/2)dR=h²√(1−h)dh. Hence after dividing by the positive |C|λ, the *signed* full integral is
 ∫_0^1 √[x(1−x)] dx ∫_0^1 h²√(1−h) B(h,x) dh,
 B=−H_b.
In particular positive-part bounds apply to B=−H_b, not to positive H_b. Absolute convergence follows from bounded H_b and two integrable weights, rather than presupposing any sign. For R large the correct parameter is h or 1/R, not a W threshold uniform in q.

For explicit exact majorants, let M_P be the ℓ1 norm of the coefficients of a homogeneous P. On the normalized simplex, |P|≤M_P and |∂_h P(U)|≤deg(P) M_P: |∂_h U_i|≤1 and differentiate each monomial. With B_t=∫_0^1 t^(1/2)(1−t)^(7/2)dt=7π/256, define
 M0=B_t M_N/(a^(39/2)b^15c^12),
 M1=M0[72+39 M_Ψ/a+15 M_L/b+24 M_Q/c].
Then |B|≤M0 and |∂_h B|≤M1 uniformly. The factors (39,15,24) arise by multiplying the reciprocal powers (39/2,15,12) by denominator degrees (2,1,2). All constants are usable with rational outward replacements of π and the positive square roots; no sign heuristics are used.

For 0≤u≤1 let h≥1−u. Pointwise B_+(h,x)≤B_+(1,x)+M1(1−h), since the positive-part map is 1-Lipschitz. Thus the tail positive mass at the given x before the angular weight is at most
 B_+(1,x)[(2/3)u^(3/2)−(4/5)u^(5/2)+(2/7)u^(7/2)]+(2/5)M1 u^(5/2).
The bracket is exact: set v=1−h, expand (1−v)^2, and integrate v^(1/2) termwise. The extra term is ≤M1∫_0^u v^(3/2)dv. In particular setting u=1 proves the full radial beta 2/3−4/5+2/7=16/105. Direct half-integer Gamma products give B_t=Γ(3/2)Γ(9/2)/Γ(6)=7π/256 and the full angular beta ∫√[x(1−x)]dx=Γ(3/2)^2/Γ(3)=π/8. For 0≤δ≤1/2 both angular end slivers together have absolute physical integral ≤M0(16/105)(4/3)δ^(3/2)=(64/315)M0δ^(3/2), because √[x(1−x)]≤√x on the left and by symmetry on the right. This addresses all extreme ratios without assuming the source is symmetric under W↔Z.

## Remaining obstacle and exact reuse criterion

The pinned wedge proof has two independent signed premises: outside the positive tail there is no positive contribution for its q range, and the physical normalized far shape is monotone as the finite cutoff is approached. The far face by itself cannot upper-bound positive mass at a nonzero cutoff, and the wedge's 2^15 lower-vs-upper margin does not bound the signed complementary angular region. Those effects concern N and its integration, not denominator positivity. The compact formula removes the coordinate singularity (and one-sided tail lemma bypasses monotonicity), but says nothing about the finite radial sign of B outside the wedge. The explicit M0,M1 may be too large in practice compared with a proved signed wedge gap; an actual global sign needs newly signed complement bounds. One rigorous sufficient criterion is a strictly negative finite central integral with lower absolute margin bigger than the angular-endcap error plus its residual radial-tail positive-part bound above. No global sign, no all-ray monotonicity, and no root count are claimed.


## Exact budget for a complement certificate

The certified common normalization scale here is the same positive \(|C|\lambda\) as in the wedge proof. Its conservative per-ray negative surplus, before multiplying by \(|C|\lambda\sqrt q\), is at least
\[
2^{438}+2\cdot2^{441}-2^{428}=17407\cdot 2^{428}.
\]
Integrating in \(q\in[199/200,201/200]\) and using \(\sqrt q>99/100\) shows that the existing signed wedge is more negative than \(-172\cdot2^{428}|C|\lambda\). In the balanced variable the same wedge is \(199/399\le x\le201/401\); the two statements concern exactly the same region. For example a uniform authenticated bound \(H_b\ge -2^{439}\) outside the wedge would imply \(J(0)<0\): the entire unit-square weight is \(2\pi/105\), so even allowing that upper bound on the positive part throughout the square would cost at most \(2^{439}\cdot(2\pi/105)<123\cdot2^{428}\). This is a sufficient bound to test, **not** a claim that the bound holds.

Sharper signed accounting is possible. If on an exterior \(x\)-interval the signed shape has \(B(1,x)\le A\) and \(-\partial_h B\le D\) with \(D\ge0\), then its weighted signed radial integral is at most \((16/105)(A+D/3)\). This follows from \(B(h,x)\le A+D(1-h)\) and the exact radial weight's mean \(1-h=1/3\). Multiply by that interval's exact \(x\)-weight. When only positive mass is being budgeted, integrate \(\max(0,A+D(1-h))\) instead. Certified bounds on individual rectangles can likewise be summed with exact incomplete beta weights and retain the benefit of negative cells. Neither a signed exterior budget nor the global sign has yet been established.

Independent algebra reviews checked the homogeneous scale, both Jacobians, all three beta constants, the sign in \(B=-H_b\), and the conservative wedge surplus arithmetic. No new signed coefficient data or unverified numerical estimates are used.


## The angular endpoint cost is not an artifact of the bound

For the fixed protected source, [the authenticated edge signs](J0_EDGE_SIGNS_AND_CANCELLATION_OBSTRUCTIONS.md) prove strict positivity of the physical stripped residue along all three \(u_0=0\) edges. In particular
\[
U(1,0,t)=(0,t,1-t,0),\qquad U(1,1,t)=(0,t,0,1-t).
\]
The positive Jacobi weight and the common sign normalization give \(B(1,0)>0\) and \(B(1,1)>0\). Thus the signed numerator cannot vanish identically on either associated angular face; in particular it does not have the corresponding coordinate as an overall factor.

Set \(\rho(h)=h^2\sqrt{1-h}\). For \(e\in\{0,1\}\), let \(x_0(s)=s\), \(x_1(s)=1-s\). For \(G=B\), \(G=B_+\), or \(G=|B|\), the normalized contribution of the endpoint cap of width \(\delta\) is
\[
\begin{aligned}
\int_0^\delta \sqrt{s(1-s)}\int_0^1 \rho(h)G(h,x_e(s))\,dh\,ds
&=\frac{2}{3}\delta^{3/2}\int_0^1 \rho(h)G(h,e)\,dh+O(\delta^{5/2}).
\end{aligned}
\]
Indeed the same denominator floors bound \(\partial_x B\) on the closed chart, as all \(|\partial_x U_i|\le1\). Both taking a positive part and taking an absolute value preserve a uniform Lipschitz bound. Replacing the inner integral by its endpoint value and \(\sqrt{1-s}\) by 1 therefore gives a remainder bounded by a constant times \(\int_0^\delta s^{3/2}ds\). The leading coefficient for \(B_+\) is strictly positive at each cap: continuity extends \(B(1,e)>0\) to a left neighborhood in \(h\), where \(\rho>0\) except at the endpoint. The same holds for \(|B|\). This proves that the \(\delta^{3/2}\) order cannot be improved for a positive-part or absolute angular-tail bound by factoring out a vanishing numerator. The signed coefficient itself could cancel; it has not been evaluated.

For the signed coefficient only, an exact two-variable target follows by setting \(a=(1-h)(1-t),\,b=t,\,c=h(1-t)\). Then \(a+b+c=1\) and the normalized signed radial-face coefficient before the factor \(2/3\) is
\[
-\int_{a,b\ge0,\,a+b\le1} c^2\sqrt{ab}\,\Phi(a,b,c,0)\,da\,db
\]
for \(e=0\), with \(\Phi(a,b,0,c)\) for \(e=1\). The Jacobian for \((h,t)\mapsto (a,b)\) has absolute value \(1-t\), so the weight is exactly \(c^2\sqrt{ab}\), of total mass \(\pi/240\). This is a signed face integral, not inferred from signs on the boundary edge. It gives the appropriate test for a signed angular endpoint improvement.

## A signed tile certificate that does not discard numerator cancellation

Use the positive measure
\[
d\mu=t^{1/2}(1-t)^{7/2}h^2\sqrt{1-h}\sqrt{x(1-x)}\,dt\,dh\,dx.
\]
On a rectangular tile the physical density in the common scale has signed polynomial numerator \(P=-N(U)\) divided by \(\sqrt{G_0}\), where \(G_0=\Psi(U)^{39}L(U)^{30}Q(U)^{24}\). Suppose exact Bernstein enclosure gives \(0<a_0\le G_0\le b_0\) there. Set
\[
g=\frac{a_0+b_0}{2},\quad v=\frac{G_0}{g}-1,\quad r=\frac{b_0-a_0}{a_0+b_0}<1,\quad
T_m(v)=\sum_{j=0}^m(-1)^j\binom{2j}{j}\frac{v^j}{4^j}.
\]
The binomial series gives \(|(1+v)^{-1/2}-T_m(v)|\le r^{m+1}/(1-r)\). If \(P=\sum_i p_i B_i\) in the tile tensor Bernstein basis, then \(A=\sum_i |p_i|\int B_i\,d\mu\) bounds \(\int |P|\,d\mu\) by nonnegativity of the basis. The certified signed enclosure is therefore
\[
\left|\sqrt g\int \frac{P}{\sqrt{G_0}}\,d\mu-\int P T_m(v)\,d\mu\right|
\le A\,\frac{r^{m+1}}{1-r}.
\]
The central integral is signed, and the absolute error multiplies only the denominator approximation remainder. For \(m=0\) the signed polynomial is just \(P\); for \(m=1\) it is \(P(3/2-G_0/(2g))\), retaining numerator-denominator covariance. Another bound for the remainder is
\[
\frac{1}{1-r}\left(\int P^2\,d\mu\int v^{2m+2}\,d\mu\right)^{1/2},
\]
by Cauchy--Schwarz and the pointwise error \(|v|^{m+1}/(1-r)\). The smaller certified upper may be used.

Each polynomial integral is a finite tensor sum of one-dimensional weighted polynomial moments. The \(t,x\) moments reduce to algebraic endpoint terms and inverse trigonometric differences via \(y=\sin^2\theta\), and the \(h\) moments reduce to polynomials via \(h=1-y^2\). Thus rational directed enclosure of each tile result can retain its sign. This is a transfer inequality, not a numerical certificate for any unevaluated tile. Degree and coefficient growth can be substantial: before restriction the separate polynomial degrees in each of \(t,h,x\) are at most 72 for \(P\) and 156 for \(G_0\), making \(m=0\) or small tiles natural first tests. Bounds are valid equally with tighter local denominator intervals obtained by separate factor bounds rather than expanding \(G_0\) just to bound it. The global sign still needs a sum of authenticated signed tile bounds in the common scale.
