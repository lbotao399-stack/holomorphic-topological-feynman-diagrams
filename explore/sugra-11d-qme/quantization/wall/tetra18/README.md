# Two tetrahedra and their first brackets

Call the [order-seven model](../support/README.md) the old model. Add the [two binary generators](../pairs18/README.md) of types $(13,5),(12,6)$ and the tetrahedra below of types $(11,5,2),(9,6,3)$. Use diagonal adjoint coinvariants of the corresponding Schur functors on free Lie words. The table gives the old source multiplicity, the new summands in order, and the actual target. Each listed new summand has multiplicity one.

| Type | Old | Added | Target |
|---|---:|---|---:|
| $(11,5,2)$ | 4467 | $(11,5,2)$ | 4468 |
| $(9,6,3)$ | 11222 | $(9,6,3)$ | 11223 |
| $(14,4,1)$ | 939 | $(13,5)$ | 940 |
| $(13,5,1)$ | 2082 | $(13,5),(12,6)$ | 2084 |
| $(11,7,1)$ | 3975 | $(12,6)$ | 3976 |
| $(12,6,1)$ | 3120 | $(13,5),(12,6),(11,5,2)$ | 3122 |
| $(10,6,3)$ | 24297 | $(11,5,2),(9,6,3)$ | 24298 |

The [character computation](verify.py) uses the same action bounds and adjoint character as the old model. The $(7,5,5)$ relation gives no descendant on these shapes. No further initial generators are assumed.

The first five rows give independent new copies modulo the whole old image. At $(12,6,1)$ **every pair** of the three added copies is independent modulo the old image. At $(10,6,3)$ the last added copy is independent modulo the old image. Thus, conditional on old-model injectivity on a listed type, the comparison there is onto. Under that hypothesis each of the final two rows has a single relation. The relation at $(12,6,1)$ has nonzero projection on all three added summands, and the one at $(10,6,3)$ has nonzero projection on $(11,5,2)$. These conclusions about the projections hold for any relation outside the old subspace even without old-model injectivity.

## The two eighteen-letter colours

For the [mixed tetrahedron](../seventeen/mixed.md#the-polynomial), write $a,b,c$ for the ordered chain roots. Set
$$
 C(X,Y)=a(X)b(Y)-a(Y)b(X),\qquad
 D(X,Y,Z)=\det\begin{pmatrix}
 a(X)&a(Y)&a(Z)\\ b(X)&b(Y)&b(Z)\\ c(X)&c(Y)&c(Z)
 \end{pmatrix}.
$$
On the Cartan the two polynomials are
$$
 \begin{aligned}
 F_{(11,5,2)}&=\tfrac14\sum_{\substack{a,b,c\ \mathrm{ordered\ roots}\\(a,b)=(b,c)=(c,a)=1}}
 D^2 C^3 b(X)c(X)^5,\\
 F_{(9,6,3)}&=\tfrac14\sum_{\substack{a,b,c\ \mathrm{ordered\ roots}\\(a,b)=(b,c)=(c,a)=1}}
 D^3 C^3 c(X)^3 .
 \end{aligned}
$$
Off the Cartan use the same tetrahedron with chains of lengths $(5,6,7)$ and $(6,6,6)$ respectively. Each $D$ means one unnormalized alternation of $X,Y,Z$ across the three chains, each $C$ an alternation of $X,Y$ across the first two. Fill the remaining positions by $X$. Use these positions in the displayed order. This defines invariant tensors with the indicated weights, killed by the raising operations. The Cartan formula follows with the same four spoke signs and kinetic factor as before.

Take $X,Y,Z$ in a totally isotropic Cartan subspace. All brackets and metric factors vanish. The old metric-free terms without brackets at eighteen are symmetric or binary. Consequently the displayed three-row tests kill the old image. The first [sample](replay.log) gives $575,353$ modulo $1009$ with doubled roots and the common factor $1/4$ omitted. This proves both separations.

## The nineteen-letter test

Use three arguments in the root $\mathfrak{sl}_2$ of $H=e_7-e_8$, and sixteen in a totally isotropic Cartan subspace perpendicular to $H$. Each separate invariant factor vanishes on just one root-algebra argument. Hence all three root arguments lie on one factor. Spectators commute with every input. Two or more brackets either vanish directly or leave only one root argument, so at most one bracket survives. A metric on two spectators is zero. A surviving metric must therefore consume all three root arguments by taking the bracket on its first input.

With spectator type $\nu$ the only possible external three-row type is $\lambda=\nu+(1,1,1)$, padding $\nu$ with zeros. This is the alternating triple rule of the [mixed tetrahedron](../seventeen/mixed.md#bracket-insertion). In the metric case the surviving spectator factors at sixteen must be two octics or $(8,4,4)$. The latter occurs in none of the tests. Two octics allow only even second rows and no third row. The only metric-free first brackets come from the degree-eighteen symmetric trace, the earlier $(15,3)$, and the four added generators. The symmetric trace contributes just $(17,1,1)$ at nineteen. The earlier $(15,3)$ contributes among the displayed tests only at $(14,4,1)$.

For any of the remaining initial types $\kappa$, take the coefficient of two $H$ slots in its Cartan polynomial, projected onto $\nu$. This fixes the restriction on two root-algebra positions by uniqueness of the invariant form on the adjoint of $\mathfrak{sl}_2$. Bracketing one of these positions gives the nonzero alternating triple pairing times the same spectator coefficient. The path criterion used in the mixed tetrahedron applies directly. In every tested case $\kappa/\nu$ is a horizontal pair, and after adding the first box to $\nu$ to obtain an intermediate diagram, the remaining two boxes of $\lambda$ are in different rows. Thus the coefficient occurs in the required external type up to a nonzero scalar. Individual column scalings do not affect the rank.

## Highest projections

Write $G_j$ for the binary gradient pairing at $j=3,5,6$. In its Cartan expression take
$$
 A_{p,q}=[t^p s^q]G_j(X+tH,Y+sH),\qquad p+q=2 .
$$
The desired spectator weight is $(18-j-p,j-q)$ with difference $w=18-2j-p+q$. For $E=X\cdot\partial_Y$ and $F=Y\cdot\partial_X$, one has $E A_{p,q}=-(q+1)A_{p-1,q+1}$ by differentiation of the highest-vector equation. The projected polynomial is
$$
 B_{j,p}=\sum_{k=0}^{p}
 \left(\prod_{i=1}^k\frac{q+i}{w+1+i}\right)
 [z^k]A_{p-k,q+k}(X+zY,Y).
$$
Indeed $[z^k]$ acts by $F^k/k!$ and $[E,F^k]$ on a vector of weight difference $w+2k$ acts by $k(w+k+1)F^{k-1}$. Adjacent contributions cancel. The two-octic spectator column $O_k$ is the corresponding Cartan sum of $C(X,Y)^k a(X)^{8-k}b(X)^{8-k}$ over all ordered roots $a,b$ without the inner-product weight.

For the first tetrahedron the coefficient on $(11,5)$ is just $F_{(11,5,2)}(X,Y,H)$. For the second tetrahedron take $A_{p,q}$ by shifting $Y,Z$ by $tH,sH$ instead of shifting $X,Y$. The desired $(9,5,2)$ polynomial is
$$
 5 A_{1,1}+2(Z\cdot\partial_Y)A_{0,2}.
$$
This is the same adjacent cancellation at difference three. Both terms are killed by $X\cdot\partial_Y$ as well.

| External | Spectators | Columns in order | Nonzero minors modulo $1009$ |
|---|---|---|---|
| $(14,4,1)$ | $(13,3)$ | $B_{3,2},B_{5,0}$ | 597 |
| $(13,5,1)$ | $(12,4)$ | $B_{5,1},B_{6,0},O_4$ | 592 |
| $(11,7,1)$ | $(10,6)$ | $B_{6,2},O_6$ | 491 |
| $(12,6,1)$ | $(11,5)$ | $B_{5,2},B_{6,1},F_{(11,5,2)}(X,Y,H)$ | 857, 191, 283 on column pairs |
| $(10,6,3)$ | $(9,5,2)$ | second tetrahedron alone | 415 |

The [test](verify.py) starts with the three vectors $e_{2i-1}+\mathrm i e_{2i}$ for $i=1,2,3$, and reflects in each of three integer vectors perpendicular to $H$. Their squared norms are units modulo $1009$, and $\mathrm i$ maps to a square root of $-1$. The rows therefore lift to exactly isotropic subspaces in characteristic zero. Use doubled roots and omit common nonzero scales separately on each column. All minors take the first required rows, with column pairs in lexicographic order. Run `bash replay.sh | cmp - replay.log` with Python 3 and NumPy.
