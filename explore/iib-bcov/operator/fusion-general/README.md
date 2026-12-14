# Exactness of the primary fusion equations on a generic configuration at every higher genus

The [thirteen-wave test](../README.md#exactness-of-the-four-loop-fusion-equations-on-a-generic-thirteen-wave-configuration)
can be solved by a single argument for every number $n\ge10$ of initial
waves. This covers **every genus $g\ge3$** at $n=2g+5$.
The result concerns a single generic conserved configuration.
It permits a different solution for each configuration. For doubly
soft primary data, the [global proof](global.md) now constructs
one symmetric polynomial in the final momenta. See also the
[leading symbol](top.md) and the [all-genus local induction](induction.md).

Take covectors $p_1,\ldots,p_n$ in five dimensions with $\sum_i p_i=0$.
Let a motion mean vectors $v_i$ with $p_i(v_i)=0$ and $\sum_i v_i=0$.
Use the linear forms
$$
 L_{ij}(v)=p_i(v_j)+p_j(v_i)
$$
on these motions. Let $W$ be their span. At the first fusion $e=ij$,
replace $i,j$ by the group $ij$ with momentum $p_i+p_j$. Define $W_e$
in the same way on these $n-1$ groups. These spaces are precisely the
reciprocal covector potentials after removing common and longitudinal
terms. In fact a symmetric array of pair weights evaluates on a motion
as its sum against the $L_{ij}$. Conversely, arranging momenta and
potentials as rows of matrices $P,A$, reciprocity says $P^t A$ is
symmetric. For any left inverse $B$ of $P$ the symmetric matrix
$AB+B^t A^t-B^t P^t A B$ sends $P$ to $A$.

There is a map $W_e\to W/\langle L_e\rangle$ by replacing a fused
motion by $v_i+v_j$. This works on $\ker L_e$, where the sum is
transverse to the merged momentum. For $k,l$ outside $e$ it takes
$L_{kl}$ to itself and $L_{ij,k}$ to $L_{ik}+L_{jk}$.

**Theorem.** Assign an arbitrary number to each three-element subset
and each unordered pair of disjoint edges. On each face $e$ use the
number for its further fusion with a singleton, or of two remaining
singletons, as the coefficient of the corresponding form in $W_e$.
Denote the resulting map into $\bigoplus_e W_e$ by $D$. The next
map $J$ takes a family $F$ to $\sum_e L_e\wedge F_e$ using the
above lifts. For generic $p$ in characteristic zero,
$$
 \ker J=\operatorname{im}D,\qquad
 \operatorname{rank}D=\binom n2(4n-19)-\binom{4n-15}2+10 .
$$
In particular every reciprocal solution of primary consistency admits
scalar values on the second fusions. The ranks are over the field
of momenta, so solutions can be chosen rationally on pivot charts.

The [exterior test](../fusion_fiber.py) explains the physics of $J$.
On seven vector factors the cubic variation pairs the five surviving
factors with the volume and the other two with the pair divergence
and the potential. Wedge multiplication by the volume of vector addition
kills precisely those two-forms restricting to zero on sum-zero
motions. Thus the full test is $J$. Disjoint pairs in $JD$ cancel
in both orders. For a triple, every wedge between its edges occurs
once in each order, also giving zero.

The [small-configuration theorem](low.md) improves the exact threshold to
nine and detects the failures at seven and eight waves. The [sharp gluing
criterion](star.md) identifies precisely when prescribed choices through
one label can be extended. See also the [independent rank and sign
checks](../../../../notes/reviews/2026-12-13-fusion-general.md).

## 1. Relations among the edge forms

Write $K=\{z:\sum_i z_i p_i=0\}$, of dimension $n-5$, containing
the all-ones vector $\mathbf 1$. On the formal edge space take the
row sums $\sum_{j\ne i} L_{ij}$ and the quadratic combinations
$$
 Q(z)=\sum_{i<j}z_i z_j L_{ij},\qquad z\in K .
$$
Both vanish on motions. They generate all relations. Indeed the
motion space has dimension $4n-5$, since vector addition from the
transverse spaces is surjective. Its kernel under all the edge
forms consists of the ten skew maps $v_i=H p_i$. To see this,
pair $\sum_i z_i v_i$ with each $p_j$ and use $L_{ij}=0$
and transversality. Every relation among the $p_i$ then holds
among the $v_i$, so that the map $H$ exists and is skew. Thus
$\dim W=4n-15$.

The $n$ row sums are independent. Modulo them $Q(z)$ depends on
$z$ modulo $\mathbf 1$. The map from symmetric tensors on
$K/\langle\mathbf 1\rangle$ given by polarization is injective.
Indeed lift such a tensor to a symmetric matrix with columns in $K$.
If its off-diagonal entries equal $b_i+b_j$, its product with
$P$ gives $\sum_j b_j p_j$ plus a multiple of $p_i$ in row $i$.
Hence the common sum is zero, $b\in K$, and the diagonal is $2b_i$.
The lifted tensor is then $\mathbf 1 b^t+b\mathbf 1^t$.
Now $\binom n2-n-\binom{n-5}2=4n-15$, proving completeness.
The same argument applies at each first fusion.

## 2. Lift a functional vanishing on the scalar image

It suffices by duality to show that each functional on
$\bigoplus_e W_e$ annihilating $D$ comes from one alternating
bilinear form on $W$. For disjoint pairs let $x_{e,f}$ be its
evaluation on $L_f$ in face $e$. These determine the functional,
since on face $ij$ the merged entry against $k$ is
$$
 y_{ij,k}=-\sum_{l\notin\{i,j,k\}} x_{ij,kl}
$$
by the row at $k$. The merged row gives $\sum_k y_{ij,k}=0$.
Annihilating $D$ says $x_{e,f}=-x_{f,e}$ and that the three $y$'s
on each triple sum to zero.

Extend $x$ to a skew array on all edge pairs. On each triangle
prescribe the three row sums of its skew three-by-three block to
be its three $y$'s. Their sum is zero, so there is a solution
unique up to adding a circulation around that triangle.
For row $ij$, the sums against all edges incident to $k\ne i,j$
now vanish. The endpoint sums
$r_{ij}=\sum_{k\ne i,j}x_{ij,ik}$ and $r_{ji}$ are opposite
because their sum is $\sum_k y_{ij,k}$. Moreover
$\sum_{j\ne i}r_{ij}=0$ by skew symmetry. A free triangle
circulation changes these endpoint residuals by a circulation on
the three vertices. They span all divergence-free edge arrays
since triangles through a fixed vertex first clear every edge
away from it and the zero-divergence condition clears the rest.
We may therefore assume **all row relations hold**.

## 3. Remove the remaining relations simultaneously

Write $x(e,Q(z))$ for evaluation with the new array.
If $z\in K$ has $z_i=z_j$, it is a relation on the fused
momenta. The two overlapping entries combine into $y_{ij,k}$
and the diagonal vanishes, so $x(ij,Q(z))=0$. Since $z_i-z_j$
is not identically zero on a generic $K$, polynomial division gives
$$
 x(ij,Q(z))=(z_i-z_j) B_{ij}(z)
$$
with $B(z)$ a skew matrix linear in $z$. Write $c(z)=B(z)\mathbf1$,
and use componentwise multiplication denoted by a dot between
columns in this section. The row sums give
$B(z)z=z\cdot c(z)$. Skew symmetry in the two quadratic relations
gives
$$
 0=(z\cdot w)^t(B(z)w+B(w)z)
   =(z\cdot z)^t(w\cdot c(w))+(w\cdot w)^t(z\cdot c(z)).
 \tag{1}
$$
For the first equality collect unordered pairs in
$x(Q(w),Q(z))+x(Q(z),Q(w))$. For the second polarize the
row identity.

Here the number of waves enters. For every $i$ the $n-1$ squares
$z_j^2$, $j\ne i$, are independent on $K\cap\{z_i=0\}$.
Indeed that subspace is a generic $(n-6)$-plane in the other
$n-1$ coordinates. Any such plane together with $\mathbf1$ gives
an allowed $K$. In $n-6$ variables the squares of the individual
coordinates and all pair sums are independent by their cross terms,
and $\binom{n-5}2\ge n-1$ for $n\ge10$. Taking enough of these forms
exhibits a nonzero minor. Finitely many nonempty open conditions on
the space of matrices defining $K$ hold simultaneously. In particular
the columns $z\cdot z$ span the full $n$-space.

Equation (1) implies the existence of a fixed skew matrix $T$
with $z\cdot c(z)=T(z\cdot z)$. Indeed every dependence of the
squares induces the same dependence of the left sides by pairing
with all squares, and (1) then enforces skewness. On $z_i=0$
the $i$th left side is zero. The independence just proved kills
every off-diagonal entry in that row of $T$. Thus $T=0$ and $c=0$.

It follows that $B(z)\mathbf1=B(z)z=0$. The tensor
$b(a,d,z)=a^tB(z)d$ with $z\in K$ extends to an alternating
three-form $\omega$ on the full slot space, vanishing on
$\mathbf1$. Indeed it is skew in the first two arguments and
alternating in the last two when both lie in $K$, by polarization.
Extend a basis of $K$ to one of the slot space and define the
components with no argument in $K$ to be zero.

Subtract the following alternating form from $x$. It vanishes
on disjoint pairs and on overlapping ones takes
$(ij,ik)$ to $\omega(e_i,e_j,e_k)$, where $e_i$ are coordinate
vectors. Its row sums vanish by $\omega(\mathbf1,-,-)=0$, and
its values against $Q(z)$ are precisely $(z_i-z_j)B_{ij}(z)$.
Consequently the corrected array descends to $W$, with the same
disjoint values and the same merged entries. This proves dual
surjectivity and hence exactness.

## 4. Rank and scope

The ambiguity of the descended form consists of edge arrays zero
on disjoint pairs and with zero triangle row sums. By the triangle
description these are alternating three-forms on the slot space
vanishing on $\mathbf1$. Descent through $Q(z)$ requires their
contraction with every $z\in K$ to vanish by the same factorization.
They are precisely the three-forms on the five-dimensional quotient
by $K$, giving ten free entries. Thus $J$ has rank
$\binom{4n-15}2-10$. Subtract from $\binom n2\dim W_e$ to obtain
the formula in the theorem.

At $n=13$ the rank is 1,918 and the freedom in assigning the
2,431 scalar values has dimension 513. At each larger genus this
proof replaces the need to find a new full-rank minor. The
configuration-dependent scalar values need not agree when one
changes the initial momenta but keeps a final set of groups fixed.
The [global primitive](global.md) uses additional polynomial and
softness hypotheses to address this issue in the bulk equation.
