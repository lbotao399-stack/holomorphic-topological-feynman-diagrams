# The nondegenerate transverse Hessian at arbitrary order

Use the relative complex of $E(5|10)$ with linear fields $\mathfrak{sl}_5$, unit cubic coupling, principal weight $5T$ and $T=2k-3>0$ for curvature order $k$. Its obstruction degree is $d=T+12$. Write $f=F_0$ for the constant two-form, $A=F_1$ for its first Taylor term. Consider the orbit of
$$
 A=dz\wedge dR,\qquad R=\tfrac12\sum_{\substack{1\le i\le4\\\mathrm{horizontal\ coordinates}}}(x^i)^2 .
$$

There are two different local statements.

* In ordinary relative cochains **formally completed** at this orbit with $f=0$ and all other jets zero, the degree-$T+12$ cohomology vanishes at every order.
* In the relative complex **with support at $f=0$**, restricted to the open first-jet locus defined below, its dimension in this degree is
$$
 \boxed{\displaystyle
   \sum_{\substack{r\ge0\\\mathrm{allowed\ Laurent\ excesses}}}
        P_{5+4r}(2k-3)}
$$
where $P_v(T)$ counts partitions of $T$ into $v$ distinct positive integers. This is zero for $2\le k\le8$. At $k=9$ it is one.

The second group controls possible connecting classes from the complement. Its dimension does not establish nonvanishing of the physical obstruction. The formal completion in the first result does not provide a polynomial primitive or a uniform derivative bound in field space.

## The two local complexes

Let $\mathcal O$ be the specified orbit. For the supported calculation take the open set of first jets of map rank at least four, removing the closed locus of common-factor pencils $dz'\wedge dR'$ with $R'$ of rank at most three on $\ker dz'$. The removed locus is closed by projective incidence in the line $dz'$. By the classification of integrable pencils, the only support of the positive-jet cohomology on this open is $\mathcal O$. Indeed the alternative with a common three-space has map rank at most three. The stabilizer of $A$ in $SL_5$ consists of
$$
 z'=az,\quad x'=Bx,\quad a B^\mathsf{T} B=1,\quad a\det B=1.
$$
Here $a=\pm1$. The identity component is $SO_4$ and one element in the other component has $a=-1$ and $B=\mathrm i\,\operatorname{diag}(-1,1,1,1)$. In particular $\mathcal O$ is affine.

For the ordinary completion use the ideal of this orbit in the open, together with $f$ and all the jets other than $A$. Take relative equivariant cochains completed in that ideal. The differential preserves the ideal since $A\wedge A=0$. For support, instead use the ten all-negative Laurent powers at $f=0$ with their support shift ten, and regular coefficients on the open, taking derived sections there. The nonlinear differential acts on open sets by the differentiation rule for a localization. It need only be linear over functions of $A$ on the preserving page of the filtration below.

We use the adjoint and tangent calculation in the [first-jet analysis of the nondegenerate common factor](../curvature-coupling/fourth-order/pencils/#the-nondegenerate-common-factor). Of the forty entries of $A$, eighteen are tangent to $\mathcal O$ and the independent quadratic-vector equations cut out the other twenty-two. For positive jets after removal of these regular pairs, the linear homology consists precisely of the even vector fields
$$
 R^p\partial_z,\qquad p\ge1 .
$$
They commute and preserve $A$. Write $c_p$ for their odd cochain coordinates, and $c_0$ for the coordinate of the vertical translation.

## Ordinary completion

Restrict to the representative $A$ and use
$$
 F=A+f_{\mathrm{hor}},\qquad
 X=\sum_{\substack{p\ge0\\\mathrm{vertical\ powers}}}c_p R^p\partial_z
$$
with constant horizontal two-form $f_{\mathrm{hor}}$. Take stabilizer invariants. This is a chain map with
$$
 Qc_0=\operatorname{Pf}(f_{\mathrm{hor}}),\qquad
 Qc_p=0\quad(p\ge1),\qquad Q f_{\mathrm{hor}}=0 .
$$
The Pfaffian denotes the coefficient of $f_{\mathrm{hor}}\wedge f_{\mathrm{hor}}/2$ in the horizontal volume. The mixed product of $A$ with $f_{\mathrm{hor}}$ is a linear vector field, discarded by the relative projection. The vertical fields preserve both forms and have zero mutual bracket.

The map is a comparison for the completed complexes. Filter by the ideal just specified. The linear differential on its associated graded pairs the four mixed components of $f$ with the four horizontal translations, by nondegeneracy of the Hessian. It pairs the twenty-two normal directions to the orbit with independent quadratic-vector equations. The remaining positive jets have the linear homology above, and the horizontal components of $f$ and the vertical translation survive. The tangent directions of the orbit are base coordinates. The normal filtration gives the symmetric algebra of the conormal on this smooth orbit, with the exterior factors for odd letters. Homology of each symmetric or exterior degree of a linear complex over characteristic zero is obtained by splitting off the contractible pairs. This can be done equivariantly at the base point under the reductive stabilizer, hence over the orbit. Taking invariant sections is exact because the orbit is affine and the group reductive. Equivalently one can use derived sections of the filtration quotients and then evaluation at the base point. Thus the displayed comparison is an isomorphism on the first page. At fixed ideal degree and fixed degree minus principal weight the jet orders are bounded, since only the first form jet has unrestricted powers of cost zero in this difference and the possible negative contributions of other jets are bounded at that ideal degree. Solving successively in the filtration gives the comparison on the completion.

The Pfaffian is a nonzero divisor on the polynomial ring in the six horizontal components. Removing $c_0$ therefore leaves
$$
 \left(
   \frac{\mathbb C[f_{\mathrm{hor}}]}{(\operatorname{Pf}(f_{\mathrm{hor}}))}
   \otimes\Lambda(c_1,c_2,\ldots)
 \right)^{\operatorname{Stab}(A)}
$$
in each character, with formal completion understood. The two eigenspaces of horizontal Hodge star have dimension three. Their squared norms generate the $SO_4$ invariants, since the connected group acts through the two rotation factors. The Pfaffian sets the two norms equal. The additional reflection exchanges them.

Take the scaling of weight one on $x$ and zero on $z$, with the half-volume compensation on forms. It fixes $A$ and the horizontal two-forms. A special-linear invariant of principal weight $5T$ has weight $2T$ under it. Thus a product of $v$ vertical letters has $\sum p=T$. Each has principal weight $4p-2$ and ordinary degree one. A horizontal constant form has weight $-1$ and degree one. The first jet has equal principal weight and degree. For horizontal polynomial degree $s$ this gives
$$
 3v+2s=d-T,\qquad s\ \text{even}.
$$
The reflection acts by $(-1)^{p+1}$ on the field $R^p\partial_z$, so $T+v$ must be even. At odd $T$ this forces odd $v$ and hence **even** $d$. The obstruction degree $T+12$ is odd.

## Local support at the constant-form origin

Use the first-jet filtration by $b+j$, where the Laurent denominator degree is $10+b$ and there are $5-j$ translation letters. The preserving differential consists of the positive bracket $Q_+$ and translation transport of $f$ by the first jet $A$. At fixed filtration value these terms are linear over the first-jet ring. The filtration is bounded in each degree and weight on a finite affine cover. Indeed for positive cost $c$ and signed number $m$ of positive letters,
$$
 c=5T-b-2j,\qquad m=d-5+b+j,\qquad
 c-m=5T-d+5-2b-3j
$$
before adding the bounded cover degree to the last expression. Powers of the first jet do not affect this excess, even on homogeneous localizations.

In the dual Laurent variables the transport is the Koszul complex for the five entries of the Fourier dual paired with $A$. Its homology on $\mathcal O$ leaves the horizontal two-form duals in polynomial degree $b$ and at most one missing translation, in the $z$ direction. Thus $j=0,1$. To apply this calculation to the preserving differential, first restrict the positive bracket to $\mathcal O$, setting all positive jets to zero except $A$ and the vertical fields $R^p\partial_z$, $p\ge1$. This is a chain map to a zero differential. It is a quasi-isomorphism on the open by elimination of the twenty-two regular equations and the adjoint calculation. Indeed after the regular pairs the filtration by remaining positive letters has just the indicated linear homology and the restriction realizes it. Tensoring with the finite free coefficient Koszul complex at fixed $b+j$ preserves the comparison. After taking that homology all bundles are on the affine orbit, so only ordinary invariant sections remain.

The scaling on $x$ gives again $\sum p=T$. The excess of a surviving vertical letter is $4p-3$. The displayed excess equation gives
$$
 3v=d-T-5+2b+3j .
$$
The Fourier dual polynomial is invariant under $SO_4$, so $b$ is even. As before write $u,w$ for the squared norms of the two Hodge components in the horizontal dual polynomial variables. The reflection exchanges them. Its extra sign on the vertical and missing translation factors is $(-1)^{T+v+j}$. The Laurent and translation volume lines together carry the trivial special-linear character.

### The first differential

The only possible first differential goes from $(b,0)$ to $(b-2,1)$. In fact the filtration drops by one and $d$ increases by one. Evenness of $b$ and the equation for $3v$ exclude all other cases. The number $v$ is unchanged.

Every source class can be represented at $j=0$. To see this, before the coefficient Koszul differential one may lift any polynomial on the horizontal quotient to the full dual polynomial space over the orbit. Such lifts exist equivariantly by the stabilizer splitting. Lift the resulting positive cohomology class through the positive comparison above, allowing a cocycle on the chosen cover. At $j=0$ the transport term is zero. On this representative only the quadratic translation term
$$
 \tfrac12(f\wedge f)^{\sharp i}\partial_{\tau^i}
$$
can produce a missing translation. The linear constant-form action preserves $j$, while multiplication by an additional translation vanishes. To read the target, the coefficient Koszul comparison sets the four mixed Fourier variables and the four horizontal missing translations to zero. This projection is a chain map in the adapted frame. Multiplication by a component of $f$ is differentiation of the corresponding dual variable in the divided-power pairing. Thus, up to an overall orientation sign, the differential is
$$
 \operatorname{Pf}(\partial)=\tfrac12(\Delta_+-\Delta_-)
$$
on the horizontal dual polynomial, inserting the missing vertical translation. Here $\Delta_\pm$ are the ordinary three-variable Laplacians in the two Hodge summands. No choice of extension away from the horizontal quotient contributes, since the vertical component of the Pfaffian uses only horizontal two-forms.

At $b=2m$ a basis of invariants consists of $u^i w^{m-i}$ for $0\le i\le m$. The identity $\Delta(u^i)=2i(2i+1)u^{i-1}$ shows that the difference is onto degree $2m-2$. Its kernel line is
$$
 \sum_{\substack{0\le i\le m\\\mathrm{Hodge\ degrees}}}
 \binom{2m+2}{2i+1}u^i w^{m-i},
$$
which is reflection-even. The difference reverses reflection parity, precisely compensated by the extra missing translation in the target. Hence surjectivity remains true on stabilizer invariants. Every $j=1$ term is hit. The surviving $j=0$ terms require $T+v$ even.

### Collapse and the first surviving dimension

Since $T$ is odd, every remaining $v$ is odd. The equation for $3v$ at $j=0$ implies odd $d$. All higher differentials vanish by degree. At $d=T+12$ the solutions are exactly
$$
 b=4+6r,\qquad v=5+4r,\qquad r\ge0 .
$$
The exterior letters have distinct positive $p$ adding to $T$, proving the partition formula. The first possibility is $T=15$, with $p=1,2,3,4,5$. The horizontal polynomial has degree four and is proportional to $3u^2+10uw+3w^2$. The next allowed value of $b$, namely ten, first contributes at $T=45$.

The [replay](hessian.py) checks the Laplacian recursion and the dimensions through $k=25$.

~~~sh
python3 -IB hessian.py | cmp - hessian.log
~~~
