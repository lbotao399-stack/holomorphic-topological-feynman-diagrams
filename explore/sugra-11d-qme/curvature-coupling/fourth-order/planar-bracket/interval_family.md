# Two scalar families for the other three-probe graphs

At $h=4,L=3$, suppress the two marked vertices in the folded graph. Excluding [the two parallel layers](interval_angles.md), the [census](interval_four.md#absolute-convergence-and-census) gives 26 triangular prisms and nine copies of $K_{3,3}$. Below is a reduction to scalar integrals. Individual values of these 35 periods remain open.

## Coordinates and signs

Use the vertex and edge orders in [the replay](interval_family.py), starting from zero, with folded root zero. For scalar Fourier variables $v=(k,z,p,y)^{\mathsf T}$ the nine entries of $C^{\mathsf T}v$ are respectively
$$
\begin{aligned}
 &(p,-y,y-p,k-y,-k,k-p,z,p-z,z-k),\\
 &(p,y,-p-y,k,z,-k-z,-p-k,-y-z,p+y+k+z).
\end{aligned}
$$
The distinguished variables $k,z$ are internal. Here $p,y$ are real Fourier variables, independent of the holomorphic sources. Use $M=C\operatorname{diag}(T)C^{\mathsf T}$ for the nine lengths, $U=\det M$, and $S$ the determinant of the internal block.

Place the two marks on edges $e_1,e_2$ with tail lengths $mT_{e_1},nT_{e_2}$ measured back from the head. Use the unit square for $m,n$ or the appropriate ordered triangle on a common edge. In absolute tail coordinates let $J$ send the nine lengths followed by the two tails to the original eleven lengths. Let $R$ change the original cycle rows to the displayed rows repeated with signs on the split edges, and $R_0$ be its internal block. The sign becomes $\epsilon'=\epsilon\det J\det R_0$ since the two holomorphic blocks contribute $(\det R)^2=1$. All three determinants have magnitude one.

Use the [folded determinant](interval_four.md#folded-kernel-including-time-order) in these rows and absolute tail columns. The two real rows use $C_0\operatorname{diag}(C^{\mathsf T}v)$ with zero mark entries. Each core holomorphic column uses its starting current, and each mark column uses its source on the corresponding cycle column. Delete a marked core column $d$ with sign $(-1)^d$, leaving $e$ the other marked edge, possibly equal. Multiply by $T_e U^4$ to obtain the quadratic $L(v)$. Indeed the two relative tail Jacobians give $T_dT_e$ and the projective minor costs $1/T_d$. Pivot independence holds after conditional integration over $k,z$. Contraction with the radial vector kills the voltage rows and gives $(Mv)_k,(Mv)_z$ on the real rows. Gaussian integration by parts on the other real row then gives equal terms with opposite signs by symmetry of the differential of $M$.

The eight holomorphic slots expand in four planar brackets by [matching coordinate monomials](soft_common.py). Each bracket times $U$ is polynomial by the bordered determinant. Thus $L$ has degree 17 in the lengths. For middle probe $j$ use $Q_j=6U^2W_{3,0}$ and $F_j=Q_j\prod_{v\ \mathrm{bulk}}(UA_v)$ of degree 36. The two nonmiddle outgoing probe flows $a,b$ give $D_j=-\operatorname{PV}(1/a)\operatorname{PV}(1/b)$. With normalized Gaussian expectation of density $\sqrt U\,e^{-v^{\mathsf T} Mv}/\pi^2$ the contribution in $\eta^4$ units is
$$
\frac{\epsilon'}{48\pi^2|\operatorname{Aut}|}
 \int\Omega_9\,dm\,dn\ U^{-31/2}
 \sum_{j\ \mathrm{middle}}F_j\langle L D_j\rangle .                 \tag{1}
$$
Indeed the real Wick sign is minus and the [paired time orders](interval_angles.md#fourier-reduction-of-the-real-rows) supply $-2D_j$ after the double delta cancels by $\sum_j Q_j=0$. Gaussian normalization contributes $1/(16\pi^2\sqrt U)$, the voltage measure $U^{-2}$, and the cleared determinant and weights $U^{-13}/6$.

## Static expectation

Let the Schur complement in $a,b$ be $\left(\begin{smallmatrix}\lambda&\mu\\\mu&\nu\end{smallmatrix}\right)$ with determinant $\Delta=U/S$. For the conditional expectation $\langle L\mid a,b\rangle=c_0+c_1a^2+c_2ab+c_3b^2$,
$$
 E_j=\langle D_j\rangle=2\sqrt\Delta\arctan(\mu/\sqrt\Delta),\qquad
 \langle LD_j\rangle=c_0E_j+\frac{\mu}{\lambda}c_1-c_2+\frac{\mu}{\nu}c_3.   \tag{2}
$$
The first equality follows from the [Gaussian principal values](interval_angles.md#fourier-reduction-of-the-real-rows). The three remaining moments follow by cancelling a reciprocal and taking the conditional means $-\mu b/\lambda,-\mu a/\nu$. For an edge flow with conditional mean $x a+y b$,
$$
 \partial_i\mu=xy,\qquad \partial_i\Delta=\nu x^2+\lambda y^2-2\mu xy,
$$
by differentiating the minimized quadratic form in $T_i$. This checks the rational terms of (2) against differentiating $E_j$.

## Eliminate the real numerator

The nine edge squares span a hyperplane of the ten quadratics. Adding $zy$ on the prism or $ky$ on the bipartite graph gives absolute determinant 32 in the monomial basis.

* On the prism the missing functional is the coefficient of $zy$. Write that coefficient of $L$ as $T_3 A+T_8 B$. If either 3 or 8 is marked, choose it for $e$. Otherwise, the real slot carrying $y$ consumes column 3. When 1 and 2 are unmarked, the two holomorphic $y$ slots use columns 1 and 2 which are collinear by the voltage equation at $T_3=0$. In the four remaining cases choose $d$ on 6 or 7. At $T_3=T_8=0$ the real $z$ slot uses one remaining $z$ column, and the two holomorphic $z$ slots consume the other two, including the mark. The holomorphic $k$ slots must use 4 and 5, collinear by their voltage equation. This proves the required ideal membership. Add $(Mv)_k(Az+By)$ to $L$. It cancels the missing coefficient and integrates to zero at fixed external flows.
* On $K_{3,3}$ choose $e=6$. Let $r$ be the coefficient of $ky$ minus that of $zp$ in $L/T_6$. Adding $r(Mv)_k(k+z)$ to $L$ cancels this difference since $M_{ky}-M_{kp}=-T_6$. The added conditional expectation is $r/2$.

Expand the corrected quadratic as $\sum_{i\ \mathrm{edges}}L_i(C^{\mathsf T}v)_i^2$. Put $c=0$ on the prism and $c=-r/2$ on $K_{3,3}$. Differentiating the normalized Gaussian gives
$$
 \langle LD_j\rangle=cE_j+
 \sum_{i\ \mathrm{edges}}L_i
 \left(\frac{\partial_iU}{2U}-\partial_i\right)E_j.                    \tag{3}
$$
The replay returns twice $L_i,c$ to clear halves.

## Projective integration by parts

Multiply (1) by the homogeneous regulator $(\prod_i T_i)^{4\rho}U^{-9\rho}$ inside the integral. For a nonempty proper subset $I$ of short lengths let $u_I=4-\operatorname{rank}(C_{\bar I})$. The lowest degree of $U$ there is $u_I$ by the chord expansion. The minima of $4|I|-9u_I$ over all 510 subsets are 3 and 4 respectively. Thus for sufficiently large real part of $\rho$ every boundary vanishes in ordered sectors. In a shell between two common scales the two radial fluxes cancel by homogeneity. With the regulator retained, replace $F_j\langle LD_j\rangle$ by
$$
 E_j\left[
 cF_j+\sum_{i\ \mathrm{edges}}\left(
 \partial_i(F_jL_i)+
 \left(\frac{4\rho}{T_i}-(15+9\rho)\frac{\partial_iU}{U}\right)F_jL_i
 \right)\right].                                                       \tag{4}
$$
This gives only scalar static integrals with powers $31/2+9\rho$ and $33/2+9\rho$ of $U$ in the denominator. Integrate mark monomials $m^r n^s$ by $1/((r+1)(s+1))$ on the square and $1/((s+1)(r+s+2))$ for $n<m$, exchanging exponents for $m<n$.

Continue the complete sum to $\rho=0$ by the [sector argument for static periods](interval_angles.md#the-static-periods). The Schur entries are ratios of positive forest polynomials, from eliminating the interior of the three-terminal network. The original expression tends to (1) by its folded absolute convergence and boundedness of the regulator for small positive $\rho$. Terms proportional to $\rho$ in (4) must be retained through continuation. No separate convergence at zero is assumed.

The [replay](interval_family.log) checks the polynomial restrictions symbolically, the original folded conditional coefficients at three rational geometries per graph, and all three middle-probe choices at each point.

~~~sh
python3 -IB interval_family.py | cmp - interval_family.log
~~~
