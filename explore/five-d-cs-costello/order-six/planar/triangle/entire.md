# Entire planar cubic and its complex zeros

For the [single-word series](../#1-the-coefficient-multiplying-one-cyclic-word), write $F(z)=e^{bz}A(z)$ with $b^2=-1/4$ and $A$ even. The [joined integral](join.md) at $h$ interior vertices is $\tau_h$. Thus $|[z^h]F|=|\tau_h|$ and
$$
 \boxed{\displaystyle
 |\tau_h|\le\frac{(59/2)^h}{h!\binom{h+3}{3}},
 \qquad |F(z)|\le e^{59|z|/2},\qquad
 |A(z)|\le e^{(59|z|-|\operatorname{Im}z|)/2}.}              \tag{1}
$$
In particular the leading rank coefficients give an entire function. The last estimate follows from the second at $z$ and $-z$. The [limiting response of the reduced supergravity bracket](../../../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/planar-rank.md) is $A(2t)$, with $t$ the scaled determinant of the normal field strength. This function has a zero at a complex argument $|t|<39/2$.

The [inverse sixth moment at a finite radius](../../../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/escaping.md#profile-zeros-and-a-zero-free-disk) sharpens this to a zero $\zeta$ of $A$ with $1/3<|\zeta|<29$ and $\operatorname{Re}\zeta>|\zeta|/4$. The proof also transfers its multiplicity to the reduced bracket at small nonzero normal determinant.

## Counting embeddings

In the [fixed-position estimate](static.md#fixed-position-estimate) take the column of ones used by the joined formula. The proof applies verbatim, since positive rescaling makes this a unit column, the complementary equation rows have full rank, and the sign weight has absolute value at most one. The integral on each disk is bounded by the volume of its positive straight-line embeddings in the unit triangle. Such a placement gives a triangulation. Indeed every regular interior point has signed covering number one by the oriented exterior boundary, and each preimage in an open face contributes $+1$. Degenerate configurations of the prescribed points have zero volume.

The boundary is labelled in order. A disk automorphism preserving one oriented boundary edge fixes its incident triangle and then every triangle. Thus assigning all $h!$ interior labels counts each straight-line triangulation of a set of $h$ prescribed points exactly once. Let $N_h$ be the maximum number of such triangulations over general positions. The triangle has ordinary area $1/2$, so
$$
 |\tau_h|\le \frac{N_h}{2^h h!}.
$$

A triangulation has $3h+3$ edges. For $h>0$ each boundary vertex has degree at least three. Thus the sum of interior degrees is at most $6h-3$. Giving each interior vertex of degree $d$ weight $\max(7-d,0)$ yields total weight at least $h+3$.

Delete a chosen interior vertex of positive weight. Fill its simple link polygon by a fixed triangulation rule. For each resulting triangulation and prescribed deleted point, the removed fan is determined by a patch of $d-2$ faces containing the unique face over the deleted point. The patch dual is a tree because there is no other point inside the link polygon. Root at that face. It has three ordered possible child edges and each later face has two in order from the incoming edge. Each such tree with chosen slots determines at most one patch in the given triangulation. The counts at sizes $1,2,3,4$ are bounded by $1,3,9,28$, the first four coefficients of $x(1+B)^3$ with $B=x(1+B)^2$, $B(0)=0$. Therefore
$$
 (h+3)N_h\le h(4+3\cdot3+2\cdot9+28)N_{h-1}
 =59h N_{h-1},\qquad N_0=1.
$$
Iteration proves (1). The argument uses no sign of an individual density.

## Consequences of the six-loop term

Use the [large-area coefficients](../../../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/edge-six.md)
$$
 A(2t)=1-t^2/10+L_2t^4-L_3t^6\pmod{t^8}.
$$
The bounds $100L_2<337/1000$ and $L_3>48/10^6$ give
$$
 -[z^6]\log F(z)
 =\frac{L_3-L_2/10+1/3000}{64}
 >\frac{133}{192000000}>\frac{59}{39^5}.
$$
If $A$ had no zero in $|z|<39$, take the branch of $\log F$ vanishing at zero. For $0<r<39$, its sixth Fourier coefficient gives
$$
 -\frac{r^6}{2}[z^6]\log F
 =\int_0^{2\pi}(1-\cos 6\theta)\log|F(re^{i\theta})|
       \frac{d\theta}{2\pi}\le\frac{59r}{2}.
$$
Letting $r$ increase to $39$ contradicts the strict inequality.

Hadamard factorization of $A(\sqrt w)$, entire in $w$ of order at most $1/2$, gives
$$
 A(z)=\prod_{\substack{\zeta\\\mathrm{opposite\ zero\ pairs}}}
 \left(1-\frac{z^2}{\zeta^2}\right).
$$
Take one representative of each opposite pair, counted with its multiplicity. The reciprocal squares are absolutely summable. Since $A_6\ne0$, there are at least three pairs counting multiplicity. There are at least two distinct pairs. Indeed a single repeated pair of multiplicity $m$ would give $A_4/A_2^2=(m-1)/(2m)$, inconsistent with the interval $(1/3,337/1000)$. The product also gives
$$
 \sum_{\substack{\zeta\\\mathrm{opposite\ zero\ pairs}}}\zeta^{-2}
 =\frac1{40},\qquad
 \sum_{\substack{\zeta\\\mathrm{opposite\ zero\ pairs}}}\zeta^{-4}
 =\frac1{1600}-2A_4>0 .
$$
The zero bound concerns the limiting function itself. It does not prove a real-axis zero. The [joint-volume argument](../../../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/analytic-profile.md) separately justifies exchanging the infinite sum with the momentum limit, including the [oscillatory axis](../../../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/complex-profile.md). The [finite-background bracket](../../../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/convergence.md) has a separate convergence proof.
