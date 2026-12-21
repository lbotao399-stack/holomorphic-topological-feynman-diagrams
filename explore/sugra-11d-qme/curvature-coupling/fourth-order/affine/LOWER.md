# The scalar extension range

Keep principal weight $25$ and write $h$ for vector degree plus support and Čech degrees. The rank-two scalar extension argument applies to **all** positive odd $w\le9$ at $h=8$. Here are the changes to the [form-count-nine proof](CHART.md).

On the full rank-two chart let $k=(5+w)/2$. The ordinary coordinate determinant exponent is $k$ by uniform scaling, and the term after factoring out the five translations has exponent $k+1$. At the normalized background the first nonzero scalar Taylor coefficient of order $m$ on modes of total index $R$ has degree $k-R-m$ in the eigenvalues. Indeed the normal residue has vertical exponent $3(k+1)-3$, while the variations supply $3(R+m)$. Under horizontal scaling and division of the form by the horizontal area factor, the residual exponent is $2(k+1)-2w$. The momentum degree is therefore
$$
 2(k+1)-2w+2(k-R-m)+2m=12-2R .
$$
In particular the zero-perturbation term is absent and each axis contributes $6-R$ horizontal derivatives.

The chart pole and collision arguments use only the normal residue and the eigenvector projections. Thus clearing the three poles and removing the collision factors gives polynomial degree
$$
 (k-R-m)+3(1+R+m)-3R=k+3-R+2m .
$$
After the prescribed divisibilities in the slot directions the remaining budget is $k+3-R\le10-R$. For $R=5,6$ the six resonance lines and the binary-string test of the chart argument still apply. The latter uses
$$
 4(R-1)+2(m-R)>k+3-R+2m.
$$

For the companion test of weights $(0,-1,5,1,3)$, the residual exponent becomes
$$
 8(k+1)-5w-(5+1+3)=19-w .
$$
The coefficient in the two background parameters is regular at zero, so with $l$ horizontal potential slots the necessary inequality is
$$
 4R-4l-6\ge19-w.
$$
For $w\le7$ this is impossible for every $R\le4$. For $w=9$ it leaves exactly the original $R=4,l=0$ test. Therefore the fixed-area Euler derivatives vanish in the same range. The area Euler derivative is constant by covariance. At $w>1$ its form degree excludes a constant. **At $w=1$ use principal weight instead**. The area coefficient has weight $-1$ and the residual scalar multiplying the two translation ghosts has weight $25+4=29$, since the three normal pairs have weight zero. Consequently the area Euler derivative has weight $30$, again excluding a constant. Dividing the integration-by-parts identity by $w$ gives the primitive.

The one-positive-ghost coefficient in the chart argument and the global support estimates require only $-w\ne25$ and positive $w$. The same is true of the one-horizontal-translation variation argument, with the final primitive divided by $w$. Thus after the rank-four comparison the absolute and relative affine groups vanish for $h\le8$ and positive odd $w\le9$. For every positive odd $w$ they vanish through $h=7$. At $w\le9$ all incoming higher differentials at the relative edge in vector degrees at most twelve are therefore excluded by the scalar linear cohomology starting at degree three.

## Passage through supports

Here is the order of the comparisons, with the [chart](CHART.md) and [global rank-two](GLOBAL.md) proofs used at the indicated steps.

1. On $f\ne0$ take support on $D(0)=0$. The strata where $dD$ has rank at most two, where $dD$ has rank three but $B$ has rank at most one, and where $B$ has rank two with $d_\Sigma\det B=0$ give no terms up to $h=10$ by the incidence calculations of the global proof. These depend on codimension and spatial rank alone. At the remaining determinant divisor, four normal equations and four independent spatial derivatives leave only a scalar at $h=8$. The tangent derivative argument removes every jet above order one, and varying the second jet while retaining a tangent direction kills the first-jet Euler derivative. Hence its principal weight is $-w$, so there is no term. The triangle for this closed support injects the group through $h=8$ into its restriction to $\det B\ne0$.
2. Cover the invertible part by the finite family of affine frame charts in the global proof. On each chart and every intersection, the three normal equations together with three independent spatial derivatives give $h\ge6$. At $h=6$ the residual function is killed by a tangent derivative and depends on $f$ alone, giving weight $-w$. At $h=7$ no positive vector tower has a translation-closed expression in horizontal degree zero. For the closed horizontal one-form, vary all independent non-graph functions, obtain a primitive by the two-variable symbol division of the global proof and apply form scaling. The final divisor is $w$ instead of nine. This proves vanishing on all intersections for $h<8$, for every positive $w$.
3. Consequently at $h=8$ the Čech edge injects the invertible supported group into the product of the individual chart groups. On a single target chart the possible residual term with one positive ghost and one translation has coefficient depending only on $f$ after the tower argument. Its weight with the ghosts is $-w-2$, impossible. The surviving two-translation coefficient of a class coming from the whole support factors through the full chart before either determinant inversion. Its image vanishes by the scalar extension calculation above. This argument only requires the original chart to be affine in the rank-two normal coordinates. There is no assertion that the unrestricted target group vanishes at $h=8$.
4. The rank-four open is acyclic at $25+5w>0$ by the moving-frame argument. The origin support has codimension ten, so the nested support triangles give the asserted affine absolute vanishing. For the relative comparison filter by the number of slots outside $\mathfrak{sl}_5$. At fixed $P,w,h$ every polynomial piece is finite. The second page is relative cohomology tensored with scalar linear cohomology, and the first nonzero relative degree would survive in row zero. This gives affine relative vanishing in the same range, even when a small $w$ makes the direct five-translation bound unavailable.
