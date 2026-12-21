# Rank-two constant form and the invertible vertical derivative

Independent calculation by Codex, tensor transfer, 2026-12-20. Filter the ordinary polynomial complex by form count. Here we use the absolute complex with the linear vector fields retained. At fixed count $w$ its preserving differential $d_0$ is the Chevalley–Eilenberg differential of the even divergence-free vector fields acting on closed two-forms. The coefficient of the bracket of two forms is absent.

**On the rank-two stratum where the vertical derivative is invertible, the supported $d_0$ group at ordinary degree $17$, principal weight $25$, and $w=9$ is nonzero.** The class below uses only this invertibility open. The [full-chart test](CHART.md) separately examines the restriction from the entire rank-two chart.

## The stratum and the residue line

Take a closed formal two-form $F$ in five variables with volume $\nu$, constant term $f$, and vector $D$ defined by
$$
 \iota_D\nu=F\wedge F/2.
$$
Then $\operatorname{div}D=0$ and $\iota_D F=0$. At $\operatorname{rank} f=2$ write $K=\ker f$. The derivative $dD$ at the marked point maps into $K$, since $D=0$ there. Let $B:K\to K$ be its restriction, and suppose $\det B\ne0$. Thus $B$ is traceless and $I_j=\operatorname{tr}(B^j)$ satisfies $I_3=3\det B$. The formal surface $\Sigma=\{D=0\}$ is transverse to $K$, with $T\Sigma=\ker dD$. Its symplectic form is $F|_\Sigma$. For scalars $r,s$ on this surface define the bracket by
$$
 d_\Sigma r\wedge d_\Sigma s=\{r,s\}_\Sigma F|_\Sigma.
$$
The functions $I_2,I_3$ are intrinsic along the entire surface. Their first derivatives there are rational jet expressions regular at every point of this open. One can take the horizontal lift of a vector $v$ to be $v-B^{-1}dD(v)$.

Delete the zero constant form and the closed bad locus of rank two with $\det B=0$. In this ambient open the remaining rank-two locus is smooth of codimension three, by the usual skew block decomposition. In a volume-one frame adapted at the marked point put $f=c\,dp\wedge dq$, and denote the last three components of $D$ by $D^1,D^2,D^3$. They are local normal equations, since their first variations in the three vertical entries of $f$ are multiplication by $c$ and the invertible three-dimensional volume identification. The three negative Laurent powers below denote the single top Čech class, alternating in this ordered list of denominators. Its submodule annihilated by the normal ideal is the inverse determinant of the conormal frame. Consequently
$$
 c\left[\frac1{D^1D^2D^3}\right]
$$
is frame-independent. Indeed let the horizontal quotient basis change by $A$ and the vertical basis by $E$. Then $c$ changes by $\det A$, the normal equations change by $E^{-1}$ modulo their squares, and $\det A\det E=1$. The shear part of a frame change does not affect these factors.

For clarity about the complex, the support calculation is the hypercohomology of the differential on localizations of the jet polynomials, retaining every vector slot. Derivations extend to these localizations even when they move the support. Take the Čech differential first. Each term is locally free over the normal variables, hence only sheaf local cohomology degree three remains. The remaining stratum is affine since it is the principal open $\operatorname{tr}((dD)^3)\ne0$ in the affine scheme $D=0$ of jets, since $dD$ has image in $K$ there, and is zero at $f=0$. Its finite thickenings and the filtered union of their supported modules have no higher sheaf cohomology. These facts also follow at finite jet order by flat adjoining of the higher jets. The cochain degree used here before the fixed count is added is vector-ghost degree, bounded below. Thus the supported calculation uses the global Laurent row shifted by three. All displayed sections are special-linear invariant and independent of the linear vector ghost.

## A closed supported cochain

Let $\tau^5$ denote the product of the five translation letters in volume order. Consider
$$
 c\,\tau^5\left[\frac1{D^1D^2D^3}\right]
 \frac{I_2^2}{I_3^8}\{I_2,I_3\}_\Sigma^6.                                      \tag{1}
$$
The three inverse normal factors make multiplication by any lift of the scalar on the stratum well-defined. The nonlinear vector fields act trivially on its restriction since the surface, $D$, $B$, their scalar invariants and the symplectic bracket are natural under volume-preserving changes of variables, and the nonlinear fields vanish to second order at the marked point. In particular the normal equations, formed entirely from $f$, have zero nonlinear variation. All translation terms vanish against $\tau^5$. Linear fields preserve the scalar, the residue line above and the translation product, since their trace is zero.

Under $F\mapsto tF$, the respective degrees of $c,D,I_2,I_3$ and the surface bracket of these last two invariants are $1,2,4,6,9$. The form count, total differential order, principal weight and ordinary degree are
$$
 \begin{aligned}
 w&=1-6+2\cdot4-8\cdot6+6\cdot9=9,\\
 \text{order}&=2\cdot2-8\cdot3+6(2+1+3+1)=22,\\
 \text{weight}&=2\cdot22-9-2\cdot5=25,\\
 d&=9+5+3=17.
 \end{aligned}
$$
Here a tangential derivative has order one since the projection onto $T\Sigma$ has order zero. In particular a normal pole should be paired with the **top** normal translation product. In one coordinate the Laurent transport $\tau\partial_n$ has its sole cohomology at $\tau n^{-1}$.

## A restriction detecting nonexactness

Set the linear and nonlinear vector letters to zero. This is a cochain map to translation transport because the bracket of two translations is zero. Use independent functions $a(p,q),b(p,q)$ on the plane, put $u=z_1z_2z_3$, and evaluate every form jet at the corresponding derivative of
$$
 F=dp\wedge dq+d(ua)\wedge\frac{dz_1}{z_1}
                +d(ub)\wedge\frac{dz_2}{z_2}.
$$
The terms are polynomial in $z$ and closed, since the $dz_i$ component of $d(ua)$ or $d(ub)$ drops out in the indicated wedge. On the vertical zero section the values are
$$
 c=1,\qquad B=\operatorname{diag}(-b,a,b-a),\qquad
 I_2=a^2+b^2+(a-b)^2,\qquad I_3=3ab(a-b).
$$
Use the ring of the two scalar jets localized at $ab(a-b)$ and formal in $z$. The two horizontal translations act by the total derivatives in the scalar jets, and the vertical translations by $\partial_{z_i}$. This evaluation commutes with all five derivatives. For each axis $i$, $D^i$ is $z_i$ times a unit whose constant is the corresponding diagonal entry of $B$. The form and volume are fixed by the two-dimensional diagonal torus preserving $u$, so $D^i/z_i$ is a series in $u$. Thus this also defines the map on the normal localizations. Take the coefficient of $(z_1z_2z_3)^{-1}$ in vertical translation degree three. It kills every vertical total derivative. On the chosen charts this takes (1) to the planar translation product times
$$
 C(a,b)\,(a_p b_q-a_q b_p)^6,\qquad
 C(a,b)=\frac{I_2^2\,[6(a-2b)(a+b)(2a-b)]^6}{I_3^8\det B}.
$$
The bracket numerator in square brackets is the Jacobian of $(I_2,I_3)$ with respect to $(a,b)$. Any boundary in this top horizontal translation degree is a sum of two total derivatives. The Euler derivative in $a$ kills such sums by telescoping total derivatives against the jet partial derivatives. For the displayed density its coefficient at $a_{pp}$ is
$$
 -30 C(a,b)(a_p b_q-a_q b_p)^4 b_q^2\ne0 .
$$
Thus (1) is not exact on the open specified above. This argument works before taking special-linear invariants, so it detects the invariant class as well.

A direct count gives further separation on this open. For every integer $k\ge0$ one may multiply (1) by $(I_2^3/I_3^2)^k$. This has order and form degree zero. The same Euler coefficient test proves independence over the constants because $I_2^3/I_3^2$ is nonconstant. Thus the supported open group is infinite-dimensional in this bidegree.

## The family fails to extend across the determinant divisor

This is a statement about **cohomology classes**, including every nonzero finite constant linear combination of the above family. Take the full chart $f_{pq}\ne0$, retaining $\det B=0$. It is affine and the three fixed vertical components of $D$ are regular normal coordinates there, because the skew Schur complement is triangular in the three purely vertical entries of $f$, with invertible diagonal coefficient $f_{pq}$. Thus the restriction of any supported class from the whole rank-two stratum can be tested by a Laurent representative on this chart with denominators only in $f_{pq}$ and the three normal coordinates. This step uses the absolute complex. In particular the coefficients have no inverse of a higher jet.

In the test above replace the entire function $a$ by $ta$, keeping $b$ fixed. At nonzero $t$ take the normal residue in $z_1,z_2,z_3$. Its Laurent expansion in $t$ has pole order at most one. Indeed substitute $Z_2=t z_2$ into the **coefficients** after taking the indicated derivatives of $F$. Every occurrence of $z_2$ in a coefficient of $F$ carries a factor $t$ and has exponent one. This holds also for the jets, since differentiating in $z_2$ removes that factor of the variable. Also $f_{pq}=1$ on the test. Writing $L=a_p b_q-a_q b_p$, direct expansion gives
$$
 D^1=-b z_1,\qquad D^2=a Z_2,\qquad
 D^3=z_3(b-ta-z_1Z_2z_3 L).
$$
The remaining factors in every negative Laurent denominator are units in the formal neighborhood of $t=z_1=Z_2=z_3=0$ over the generic scalar jet field. The only possible negative power of $t$ comes from converting the coefficient of $Z_2^{-1}$ to the coefficient of $z_2^{-1}$, a factor $t^{-1}$. The horizontal Euler derivative with respect to the unscaled test function $a$ preserves this lower valuation bound.

By contrast, after scaling, the $k$th test density has $t$-valuation
$$
 6-8-1-2k=-3-2k .
$$
Indeed $I_2$ and the Jacobian have nonzero specializations at $a=0$, while $I_3$ and $\det B$ each vanish once, and $L^6$ supplies $t^6$. The coefficient of $a_{pp}$ in the scaled Euler derivative has the same valuation by the previous calculation. The largest $k$ in any finite nonzero linear combination therefore violates the bound for the full rank-two chart. This proves nonextension of this family. The [general chart argument](CHART.md) treats extensions beyond this test family.
