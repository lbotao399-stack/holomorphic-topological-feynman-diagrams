# A mixed tetrahedron at sixteen and eight independent first brackets

Use the [tetrahedron and root conventions](../../../../type-i/exceptional/octic/colour.md#from-the-octic-to-the-tetrahedron), with the same kinetic form. Denote the previous colour model by the products of the cyclic factors of degrees $2,8,12,14$ and the diagonal Schur factors $(6,6),(10,4),(5,5,5)$, evaluated on Lie words. Here $(8,4,4)$ contributes one additional copy at sixteen. Its first brackets contribute at least one additional copy in each of the following eight shapes at seventeen.
$$
 (9,5,3),\ (9,4,3,1),\ (8,5,3,1),\ (8,4,3,1,1),\quad
 (8,5,4),\ (8,4,4,1),\ (7,5,4,1),\ (7,4,4,1,1).
$$
These claims are relative to the **whole** previous model, with no injectivity assumption on that model. The test here makes no claim at $(7,5,5)$.

## The polynomial

In the three chains of the tetrahedron take lengths $6,5,5$. Independently alternate $X,Y,Z$ at each of the first four positions across the three chains, without dividing. Fill the remaining two, one and one slots by $X$. Call the resulting polynomial $F$. It has weight $(8,4,4)$ and the raising operations annihilate it by alternation. On the Cartan write $D$ for the determinant of the evaluations of the ordered roots $a,b,c$ on the columns $X,Y,Z$, and $P=a(X)^2 b(X)c(X)$. Then
$$
 F=\frac14\sum_{\substack{a,b,c\ \mathrm{ordered\ roots}\\
 (a,b)=(b,c)=(c,a)=1}}D^4P .
$$
Indeed a Cartan state on a chain gives zero. Coincident chain roots give a vanishing determinant. Otherwise the spoke weights are $b-a,c-b,a-c$, all roots precisely under the indicated inner products. In the cocycle convention the four signs are
$$
 \varepsilon(b-a,a)\varepsilon(c-b,b)\varepsilon(a-c,c)\varepsilon(b-a,c-b)=1.
$$
Expand by bimultiplicativity. The diagonal factors at $a,c$ multiply to $1$ and the two interchanges at $(a,b),(b,c)$ each give $-1$. The factor $1/4$ converts the Euclidean form to the kinetic form.

## Two Cartan tests

Let $H=e_7-e_8$ be the coroot of $\alpha=e_7-e_8$, let $v=e_1+e_3+e_5+e_7+e_8$, and set
$$
 X=5(e_1+\mathrm i e_2)-2v,\qquad
 Y=5(e_3+\mathrm i e_4)-2v,\qquad
 Z=5(e_5+\mathrm i e_6)-2v .
$$
These span a totally isotropic space perpendicular to $H$, by reflection in $v$. It commutes with the root $\mathfrak{sl}_2$. We test two slots on $H,H$ and fourteen on this space. For a column $W$ write $\partial_{U,W}$ for the directional derivative replacing $W$ by $U$ in turn. Let $E$ be $D$ with $H$ in place of $Z$. The two highest vectors on the fourteen slots are
$$
 \begin{aligned}
 \tfrac1{12}\partial_{H,Z}^2 F
   &=\tfrac14\sum D^2 E^2 P,\\
 \tfrac1{40}\left(7\partial_{H,X}\partial_{H,Z}
   +\partial_{Z,X}\partial_{H,Z}^2
   +\partial_{Y,X}\partial_{H,Y}\partial_{H,Z}\right) F
   &=\tfrac14\sum D^3 E\,\partial_{H,X}P .
 \end{aligned}
$$
The sums are over the same ordered roots. In the second identity let $U,W$ denote the determinants with $H$ in place of $X,Y$ respectively. Cramer's rule gives
$$
 D\partial_{H,X}P=4UP+W\partial_{Y,X}P+E\partial_{Z,X}P .
$$
This verifies the identity by the product rule. The weights are $(8,4,2)$ and $(7,4,3)$, and the raising operations kill both expressions by the determinants. The [integer evaluation](mixed.py) on $362880$ ordered triples gives, respectively,
$$
 -2295972000000+1761480000000\,\mathrm i,\qquad
 -9009000000000-1512000000000\,\mathrm i .
$$
In particular both branch projections are nonzero.

## Exclusion of previous terms

Use fourteen arguments from this isotropic space and two or three from the root $\mathfrak{sl}_2$. Each product factor is separately invariant under the latter. A factor with exactly one root-algebra argument vanishes, since the adjoint has no invariant linear functional. Thus all two or three arguments belong to one factor. Every bracket involving a spectator vanishes, and a product of brackets reducing all root-algebra arguments to a single output gives zero by the same invariance. Hence at sixteen no bracket can occur. At seventeen at most one bracket can occur.

Every product with a metric must therefore carry all root-algebra arguments on that metric, since any pure spectator metric is zero. The remaining fourteen spectator slots can only give a symmetric fourteenth trace or $(10,4)$ without another metric. Neither carries $(8,4,2)$ or $(7,4,3)$. The product of two octics at sixteen, or its first bracket at seventeen, has no required external shape. Indeed the former has at most two rows and the latter fits in the product of two symmetric powers and a vertical strip of two, with third row at most one. The only remaining possibility without a metric at seventeen and with no bracket would be a generator of initial length seventeen, absent from the previous model. This proves the separation at sixteen and excludes previous terms on the indicated seventeen-letter tests.

## Bracket insertion

Fix one slot in the sixteen-letter tensor and insert a bracket there. Restrict to three root-algebra arguments and project the other fourteen to one of the two spectator shapes $\nu$. Before the bracket, the two root-algebra arguments are paired by a nonzero multiple of the invariant bilinear form, by the two tests. After the bracket the three are paired by the nonzero alternating structure tensor. This describes also the induced map on all choices of the bracket slots. For each fixed choice only pairs within the three root-algebra slots survive. On these three slots the map is the projection of the signed pair and singleton to the alternating triple, up to the common nonzero scalar from the initial test.

Here are paths from the fourteen spectators through the shape $\mu$ of the fifteen unbracketed positions to the final shape $\lambda$.

| $\nu$ | $\mu$ | $\lambda$ |
|---|---|---|
| $(8,4,2)$ | $(8,4,3)$ | $(9,5,3),(9,4,3,1),(8,5,3,1),(8,4,3,1,1)$ |
| $(7,4,3)$ | $(7,4,4)$ | $(8,5,4),(8,4,4,1),(7,5,4,1),(7,4,4,1,1)$ |

For each path $(8,4,4)/\nu$ is a horizontal pair and $\lambda/\nu$ is a vertical triple. Thus the two-slot symmetric projection before insertion is nonzero on the path through $\mu$, and the alternating triple projection after insertion is nonzero on the signed pair branch through the same $\mu$. To see the coefficients, use the orthonormal Young branching basis. In a horizontal strip the trivial eigenvector has nonzero coefficient on every standard filling. The sign eigenvector has the same property for a vertical strip. Indeed the allowed adjacent swaps connect the standard fillings by the linear extension property. Every such swap mixes the two paths with coefficient of modulus $\sqrt{1-1/d^2}$ for axial distance $|d|>1$. The eigenvector equations propagate any zero to all paths, contradicting Pieri multiplicity one. On restricting the alternating triple to its last two labels it is already alternating on the pair. Thus no projection on this path vanishes. For fixed $\nu,\mu,\lambda$ the intermediate branching is multiplicity one, so the product of the two coefficients proves nonvanishing on $\lambda$.

Run `python3 -IB mixed.py | cmp - mixed.log` for the [two values and paths](mixed.log).
