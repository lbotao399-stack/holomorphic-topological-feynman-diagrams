# The exact map from the zero pencil in eighteen coordinates

Use the same absolute complex, support at $f=0$ and the [Laurent convention](origin.md). Let $A$ denote the closed linear two-form. We compute the map from simultaneous support at $f=A=0$ to $f$ support. It factors through residues of only eighteen coordinates of $A$. Four coordinates must have simple poles. Among the other fourteen, the map uses just the $3\,060$ inverse monomials of excess at most four, at **every** order. There is also a finite source complex using only $48$ of the $70$ quadratic-vector letters and a free basis of normal polynomials of degree at most $22$. Closure must be imposed before retaining the indicated residues. No rank or vanishing of the resulting map is assumed.

## Two commuting families

Choose independent coordinates $z,x$ and three more coordinate functions. Take the fourteen-dimensional family $U_z$ of $dz\wedge dR$ for quadratic $R$ modulo $z^2$. Take four independent $dx\wedge dS$ with $S$ quadratic in the four coordinates other than $z$, modulo $x^2$. Their span $U_x$ is disjoint from $U_z$. Within either family every two forms wedge to zero. Write $U=U_z\oplus U_x$.

The [integrable pencil cone](../../curvature-coupling/fourth-order/pencils/#the-filtration) in the forty-dimensional space of $A$ has dimension eighteen. The common-factor family has four line parameters and fourteen quadratic parameters, with the line unique when the pencil image has dimension at least two. The three-space family has six Grassmannian and eight traceless matrix parameters. Thus a generic twenty-two-dimensional linear complement $N$ of $U$ misses this cone outside zero, since the corresponding projective dimensions sum to $21+17<39$. Both conditions are open dense, and a rational choice is possible over the infinite ground field. Write $A=u_z+u_x+y$ in this splitting, $y\in N$.

On the $f$-supported Laurent row the differential contracts wherever a component of $(A\wedge A)^\sharp/2$ is invertible. Indeed for the corresponding quadratic-vector letter $\xi$ its differential equals that component plus terms involving multiplication by $f$ or exterior vector letters. The latter terms are locally nilpotent on this row. Multiplication by $Q\xi$ is therefore invertible by the terminating geometric series on each element, and its inverse commutes with $Q$. Multiplication by $\xi$ composed with that inverse contracts the complex. The principal opens of these components are a finite cover of the nonintegrable locus, so the same assertion holds on derived sections and with further support there.

Consequently the restriction of support from $A=0$ to $u_z=u_x=0$ is an isomorphism on $f$ support. The difference, $0\ne y\in N$, is entirely nonintegrable. The cochain map forgetting this support now uses the ordinary variables $y$ and the all-negative Laurent row on $u_z,u_x$. Write $a_z,a_x$ for their excesses over the simple poles.

## The two residues

For a coordinate direction $v$ in either family let $D_v=[\partial_v,Q]$ on the jet algebra, with $\partial_v$ the constant variation of $A$ in direction $v$. This acts also on coefficients by the quotient rule. In using a single family, take its simple-pole coefficient first, removing all its coordinates. The $D_v$ then act on expressions independent of these coordinates, which they preserve by the zero-bracket condition in that family. Write $\operatorname{Res}_z,\operatorname{Res}_x$ for the respective simple-pole projections. Order coordinates with $U_z$ first and $U_x$ last and write products in increasing order. The desired map is
$$
     \mathcal U =
      \left(\prod_{v\in U_z\ \mathrm{basis}} D_v\right)
       \operatorname{Res}_z
      \left(\prod_{v\in U_x\ \mathrm{basis}} D_v\right)
       \operatorname{Res}_x .                                   \tag{1}
$$
Here the products run over an ordered basis rather than all the vectors of the space. Use the ten-coordinate Laurent module in $f$ throughout.

To prove (1), use the [finite Čech lift](origin.md#the-connecting-map-on-representatives) in just one family. Every contributing step must multiply by its newly removed coordinate. There are as many steps as coordinates. The differential contains no product of two family coordinates. Hence only simple poles can contribute, and differentiation of another family coordinate is impossible since it would raise the remaining pole order. The surviving term at a step is exactly $D_v$. The signs from the repeated Čech contractions and the total differential give positive sign: from a list of size $r$ deleting its final index gives $(-1)^{r-1}$, the internal differential has sign $(-1)^r$, and the lift supplies one minus. Applying the calculation twice proves (1).

This also shows directly that all surviving terms have
$$
                      a_x=0,\qquad a_z\le4 .
$$
Indeed each of the first four actions can remove at most one further pole in $u_z$. The count is $\binom{18}{4}=3\,060$ including the simple pole. At excess exactly four every such removal uses the insertion of the quadratic vector $(v\wedge u_z)^\sharp$. These four insertions are alternating. In particular, on a divided power in a single $u_z$ direction $\alpha$ this term is zero unless $v\mapsto(v\wedge\alpha)^\sharp$ has rank four on $U_x$. The operator includes all lower excesses and their derivatives.

## Ordinary projection in twenty-five coordinates

Choose the seven directions of constant forms containing $dz$ or $dx$ in the coordinate basis. Thus four contain $dz$ and three contain $dx$ but no $dz$. Denote the corresponding coordinates by $v$ after choosing a three-dimensional linear complement $N_f$ that avoids the cone of decomposable forms outside zero. Such a complement exists since in $\mathbb P^9$ the plane of the complement and $\mathrm{Gr}(2,5)$ have dimensions two and six. Transversality to the seven given directions is another dense open condition.

For example order the coordinate covectors $e^0,\dots,e^4$ with $e^0=dz,e^4=dx$, and write $e^{ij}=e^i\wedge e^j$. A rational complement is
$$
 -2c\,e^{03}+8a\,e^{04}+c\,e^{12}-a\,e^{13}+2b\,e^{14}-b\,e^{23}.
$$
The three middle-coordinate entries give $(c,-a,-b)$. The five four-index Pfaffians in lexicographic order are
$$
                  (-2c^2,\ 8ac,\ 4bc-8a^2,\ -8ab,\ -2b^2),
$$
which vanish together only at the origin.

For support, use the inclusions in this specific order:
$$
 \{f=0,A=0\}\ \subseteq\ \{f=0,u=0\}\ \subseteq\ \{v=0,u=0\}.
$$
The first comparison above took place **with $f$ support**, where the action of $f$ by multiplication is locally nilpotent. For the second comparison, on $v=0,\ f\ne0$ the form lies in $N_f\setminus0$, so has rank four. On an open neighborhood of each such point one component of $(f\wedge f)^\sharp/2$ is a unit. The corresponding translation letter $\tau_i$ has $Q\tau_i$ equal to this unit plus an exterior term. Multiplication by $\tau_i/(Q\tau_i)$ contracts there, commuting in the graded sense with restrictions on any further open in the $A$ variables. It therefore contracts locally also with the given $u$ support. The remaining part of the puncture, $v\ne0$, is disjoint from the larger support. The support exact sequences give both isomorphisms in all degrees. In particular **no** replacement of $A=0$ by $u=0$ over a rank-two $f$ is made. The [separate rank-two residue comparison](shifted.md#a-comparison-including-the-nonlinear-terms) keeps the affine curvature shift in the first form jet.

The twenty-five directions of $(v,u)$ split into two commuting families, those containing $dz$ of size eighteen and the others containing $dx$ of size seven. Formula (1) applies with these enlarged families, transferring the seven $dx$ directions first. The field factors left outside the two families are polynomial. Before the first action all seven $dx$ poles must be simple and the total excess in the eighteen $dz$ directions is at most seven. These are bounds on the operator. The earlier calculation with $f$ support is stronger in the first form jet and already suffices for the ordinary image in the [obstruction degree](../origin/puncture.md).

## Finite calculation before taking the residues

The mixed Laurent-polynomial row in $u,y$ alone can be infinite in a fixed character. One finite way to obtain the input of (1) is to start with the [fifty-coordinate row](origin.md#a-finite-laurent-complex) and transfer the twenty-two $y$ directions first by its finite Čech lift. This gives actual cycles to which (1) applies.

There is also a smaller model of the source. Choose twenty-two independent linear combinations $\xi_i$ of quadratic-vector letters for which the corresponding components $q_i(y)$ of $(y\wedge y)^\sharp/2$ have no common nonzero zero on $N$. Such a choice exists because the map defined by these quadrics is a morphism on $\mathbb P(N)$ of dimension twenty-one. A general codimension-twenty-two linear subspace misses its image. Hence these quadrics are a homogeneous regular sequence on $N$.

Quotient the mixed Laurent row by the differential ideal acting on it generated by the $\xi_i$ and $Q\xi_i$. This projection is a quasi-isomorphism. To see this, use the [first-jet filtration](../../curvature-coupling/fourth-order/pencils/#the-filtration) by $b+j$, with $-10-b$ the $f$ degree and $5-j$ the translation count. Next retain the terms of least linear-vector count. At that step $Q\xi_i$ reduces to $q_i(u+y)$. Take the positive Koszul differential first by counting the remaining letters of orders at least two plus ordinary degree. It is precisely the replacement of quadratic vectors by the components of $(A\wedge A)^\sharp/2$. Transport $\tau A\partial_f$ is later in this filtration.

The twenty-two selected equations are regular over the mixed module. Indeed filter by polynomial degree in $y$, with weight two on each $\xi_i$. Their leading equations are $q_i(y)$. The leading Koszul complex is the ordinary regular resolution tensored with the spectator Laurent factors. Equivalently choose homogeneous representatives of a basis of $\mathbb C[N]/(q_i(y))$. The products of these representatives with arbitrary monomials in the $q_i(y)$ form a basis of the polynomial algebra on $N$, by homogeneous reduction and the regular-sequence Hilbert series. Replacing $q_i(y)$ by $q_i(u+y)$ or by $Q\xi_i$ is triangular in decreasing $y$ degree with the same diagonal. In the latter statement first change the polynomial coordinates as a module over the remaining letters, then set $\xi_i=0$. The corrections with $f$ or a translation lower $b+j$ and those with a linear vector raise the linear count. Thus the other filtrations have the claimed leading quotients as well. The selected Koszul resolution can be tensored with the remaining bounded exterior Koszul complex. This proves the projection assertion.

For boundedness at fixed ordinary degree $d$ and weight $P$, write $l$ for the linear vector count, $n$ for the number of remaining letters of orders at least two, $w$ for their cost, $c$ for the degree in $y$ and $a=a_z+a_x$. Then
$$
 d=5-j+l+n+c-a-b,\qquad P=w+c-18+2j+b-a .
$$
Subtracting gives $w-n=P-d+23-3j+l-2b$, so $n,b$ are bounded even before the polynomial reduction. The normal basis after reduction has Hilbert series $(1+t)^{22}$. In particular $c\le22$ and
$$
                 a+3b+4j\le P-2d+28+c+2l .
$$
All rows needed in a rank calculation are now finite. A cycle in the reduced complex can be lifted to the full mixed row by correcting its error in the contractible kernel, first in the regular Koszul resolution and then successively in the bounded filtrations. Formula (1) uses that lift. The pole bound applies to the lifted representative and alone does not justify discarding equations in the source.

## Checks

Run `python3 -IB projection.py | cmp - projection.log` here. The [integer checks](projection.py) verify all five Pfaffians, the pole profile counts and the size of the normal basis. On three small central extensions with a nontrivial linear action the direct Čech operator and split products agree on Laurent tests, including the sign in the chain identity and the maximal allowed excess. The finite examples check conventions. Equation (1) follows from the full Čech calculation.
