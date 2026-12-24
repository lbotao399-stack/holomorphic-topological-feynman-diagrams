# The last five vector legs in the differentiated Ward complex

Use unit coupling and the [differentiated integrated symbols](../origin/positive.md).
Write $D_f=D_f^-+D_f^+$ for the action of a constant two-form $f$.
The lowering part is
$$
             D_f^- F=-\partial\iota_X f,\qquad D_f^-X=0 .
$$
At length $n\ge16$ **no nonzero symbol with at most five vector slots
is killed by every $D_f^-$**. Neither slot symmetry nor special-linear
invariance is necessary. The same assertion holds for the
translation-relative symbols allowing constant field-strength slots.

Consequently a differentiated Ward symbol at length $18$, odd in $F$,
is determined by its components through eleven forms. Indeed if these
components vanish, the thirteen-form coefficient is in the lowering
kernel with five vectors. Repeating leaves three and one vectors.
In the seventh equation, if a primitive through eleven is the truncation
of a differentiated Ward symbol, and the residual from the first six
coefficients is in that space, then the whole equation follows.
This implication does not assert that a particular partial primitive
has such an extension.

## Balanced momenta and the auxiliary skew matrix

Let $V$ be the five-dimensional tangent space with volume.
It suffices to work at generic balanced nonzero momenta
$p_1,\ldots,p_n\in V^*$.
Indeed off the origin of balanced momentum space one may eliminate
a nonzero slot. Its module is locally free and the others are
independent torsion-free modules (their symbols embed via the
divergence and closed-form parametrizations). At the origin the
[translation depth bound](../../curvature-coupling/third-order/constant-forms/translation.md#the-translation-condition-and-the-complexes)
excludes sections supported there. The differentiated form module
also embeds by the [positive comparison](../origin/positive.md).
At these momenta write $V_i=\ker p_i$. The vector input belongs to
$V_i$ and the form input is $p_i\wedge\eta_i$ with
$\eta_i\in V^*/\langle p_i\rangle=V_i^*$. Hence the slot **coefficients**
in the lowering calculation are $V_i$ in degree zero and $V_i^*$ in
degree one. The map is restriction of the skew matrix $f$ up to sign.

On $\mathbf P(\Lambda^2V^*)$ take the tensor product
$$
 C=\bigotimes_{i=1}^{n}
        [V_i\otimes\mathcal O\xrightarrow{\ f|_{V_i}\ }
                                      V_i^*\otimes\mathcal O(1)].
$$
For $q\le5$ the joint kernel at vector count $q$ is
$\mathbb H^q(C(-q))$. Indeed all negative twists used here are
acyclic and degree $q$ is the first term with sections.
Remove the finitely many points $[p_i\wedge p_j]$ for $i\ne j$.
This does not change hypercohomology in these degrees, by codimension
nine and local freeness of the terms. All cohomology sheaves are supported
on $G=\operatorname{Gr}(2,V^*)$: at rank four some $V_i$ has invertible
restriction since the $p_i$ span. On $G$ let $P$ be the tautological
plane, $K=P^\perp\subset V$ and
$$
 Z_i=\{p_i\in P\},\qquad
 K_i=\ker(K\xrightarrow{p_i}\mathcal O),\qquad
 M=\bigotimes_{i=1}^n K_i .
$$
Here $Z_i$ is a projective three-space in the full $G$, and the
$Z_i$ are disjoint after the indicated removal. Three distinct momenta
are independent. The normal bundle is $N=K(2)$, with $\det N=\mathcal O(5)$.
Indeed the derivative of $f\mapsto (f\wedge f)^\sharp/2$ identifies
the normal at $P$ with this subspace.
Define $U=\mathbb C^n/K$ by the rows $p_i$, so
$U=\mathcal O^{n-5}\oplus P^*$ after choosing a constant splitting.
On $Z_i$ put $M_i=\bigotimes_{j\ne i} K_j|_{Z_i}$ and
$U_i=\mathbb C^{n-1}/K|_{Z_i}$ using the other rows.
There $U_i=\mathcal O^{n-5}\oplus\mathcal O(1)$, since
$K|_{Z_i}$ is the kernel of $V_i\to\mathcal O(1)$.

## Cohomology sheaves

Below degree three the cohomology of $C$ vanishes.
At degree $3+r$ for $0\le r\le2$, divide out $\det N$.
The resulting sheaf has quotient
$$
                 M\otimes\Lambda^r U(2r)
$$
and kernel zero for $r=0$, or for $r\ge1$
$$
        \bigoplus_{i=1}^n M_i\otimes\Lambda^{r-1}U_i(2r-2)
                          \quad\text{supported on }Z_i .
$$

Here is the local calculation and its gluing. Off $Z_i$ eliminate the
invertible skew block of size two. The remaining block is a two-dimensional
skew matrix whose unique coefficient is, up to a unit, the Pfaffian
$p_i((f\wedge f)^\sharp/2)$, using the volume induced by $p_i$.
Choose three good rows whose restrictions on $K$ span $K^*$.
They exist since any bad row vanishes on $K$ and the whole family spans.
Their three Pfaffians generate the normal ideal and form a regular sequence.
The corresponding Koszul complexes leave their top product times
the remaining complexes restricted to $G$. In particular the restriction
$H^*(C)\to H^*(C|_G)$ is injective.

On $G$ the degree-zero slot kernel is $K_i$. Its degree-one
cokernel surjects onto $K_i^*(1)=K_i(2)$, with an extra kernel
$\mathcal O_{Z_i}$. To check at $Z_i$, write the restricted two-form
as a nonvanishing linear factor wedged with a three-entry column $v$
of transverse parameters. The local matrix splits as
$[\mathcal O\to\mathcal O^3]$ and $[\mathcal O^3\to\mathcal O]$
using $v$ and its transpose. The first cokernel is dual to the
second kernel by the Koszul resolution in the three parameters.
The remaining torsion line is
$(P/\langle p_i\rangle)(1)|_{Z_i}=\mathcal O_{Z_i}$.
The identity $K_i^*=K_i(1)$ follows by rank two and determinant
off $Z_i$, then by reflexivity. Since at most one slot is bad,
the cohomology of the restricted tensor is the tensor of the slot
cohomologies.

For the intrinsic comparison put $E^r=H^r(C|_G)$. Differentiation
of the differential in a normal direction gives the exterior action
of $N$ on $E$. A tangent derivative acts by zero, as is seen on a
local cocycle by differentiating its equation. Changes of frame add
commutators and act by zero on cohomology. The exterior relations
follow by differentiating the square twice. On the torsion-free
quotient of $E$ the action is wedge by the rows $p_i$ with twist two,
by the Pfaffian calculation. On the torsion at $Z_i$ the other rows
give the same action. The three chosen good directions split off a
free exterior factor over $N$ locally, also on this kernel and quotient.
For example take the product of the three good slot degree-zero
factors with all remaining cohomologies and apply the exterior action.
The resulting map is triangular with invertible diagonal in the
degree of the three chosen slots. Thus taking the quotient by $N$
preserves this short exact sequence. The image of $H^{3+r}(C)$
in $E^{3+r}$ is precisely $\det N$ acting on
$E^r/(N E^{r-1})$, by the Koszul calculation (choose normal
coordinates and eliminate the other normal-dependent differentials
against the three Koszul factors). This proves both displayed pieces.

## Low cohomology on the Grassmannian

The following tests use the full projective varieties. Removing the
finite intersections does not alter the groups used: on $G$, $M$
has depth at least four there. Each $K_i$ has projective dimension
one along $Z_i$ and the two sets of three local equations at a pair
intersection are independent. Thus the tensor has a length-two
resolution. On $Z_i$ the product $M_i$ has depth at least two at
each removed point. For the degree-one test on $Z_i$ we address
the possible local contribution separately below.

On $G$, resolve $M$ by the tensor of
$$
        [K\xrightarrow{p_i}\mathcal O\to\mathcal O_{Z_i}]
                     \qquad\text{in degrees }0,1,2.
$$
This is a resolution by the independence just noted. For $K^{\otimes m}$
with a twist $t$ and a factor $\Lambda^b P^*$, $0\le b\le2$,
the Bott sequence for a Schur summand of shape
$\lambda=(\lambda_1,\lambda_2,\lambda_3)$ is
$$
 (t+4+\mathbf1_{b\ge1},\ t+3+\mathbf1_{b=2},      \lambda_1+2,\lambda_2+1,\lambda_3).
$$
Equal entries give zero. Otherwise the number of inversions needed
to put the sequence in decreasing order gives cohomology degree.
For $r=2$ only sections at $t=9-q=4$ with $q=5$ are required.
They vanish since $\lambda_1\ge6>5$. For $r=1$ one needs sections
and first cohomology at $t=7-q\le3$ with $q=4,5$, $b\le1$.
At $q=5$, $t=2$, even $m=n-1\ge15$ forces two inversions or
equality. At $q=4$ sections vanish. For $r=0$ the twist is $5-q$.
At $q=3,4$ the same inequalities exclude the required groups.
At $q=5$ the only remaining term is the kernel of
$$
 H^2(G,K^{\otimes n})\longrightarrow
               \bigoplus_{i=1}^n H^2(G,K^{\otimes(n-1)})
$$
under the slot contractions with $p_i$. Indeed the first cohomology
at tensor power $n-1$ and the sections at $n-2$ vanish. The other
degree-two terms require sections of $K^{\otimes(n-1)}|_{Z_i}$,
also zero by the projective-space Bott sequence.

For the torsion piece at $r=2$, the only test is sections of
$M_i$ twisted by two or three. On $Z_i$ away from the removed
points the product embeds into $K^{\otimes(n-1)}|_{Z_i}$. Sections
of this vector bundle extend over the points and vanish by Bott.
At $r=1$ use the tensor of $[K|_{Z_i}\to\mathcal O]$ for the
remaining slots on the open $Z_i$. Sections and first cohomology
of its individual terms extend across the points since the terms are
locally free on projective three-space. At $q=4$ only sections with
twist one are needed, again zero. At $q=5$ the sections of the
degree-one term vanish, and we need injectivity of
$$
 H^1(Z_i,K^{\otimes(n-1)}|_{Z_i})\longrightarrow
       \bigoplus_{j\ne i} H^1(Z_i,K^{\otimes(n-2)}|_{Z_i})
$$
under contractions with $p_j|_{V_i}$. Here $Z_i$ denotes the full
projective three-space. In particular no extension of first cohomology
of the nonfree product itself is assumed.

## The two contraction kernels

Treat $G$ and $Z_i$ together as $\operatorname{Gr}(a,W^*)$
with $a=2,1$ and $\dim W=a+3$. Use $m=n,n-1$ respectively.
For the universal kernel $K$ consider $H^a(K^{\otimes m})$.
The Bott sequence starts with $a+2,\ldots,3$ and ends with
$\lambda_1+2,\lambda_2+1,\lambda_3$. As $m\ge15$,
the first part of $\lambda$ already moves past all $a$ entries.
Thus the only shapes are hooks $(m-j,1^j)$, $0\le j\le2$.
In slot permutations the multiplicity space for this hook is
$$
           \Lambda^j(\mathbb C^m/\langle(1,\ldots,1)\rangle).
$$
Forgetting slot $i$ projects to the same $j$ at length $m-1$
by the exterior power of coordinate deletion, up to an overall
nonzero scalar. This follows by the branching rule, since this
deletion is a surjection equivariant for the permutations fixing $i$,
and the branch occurs once.

The coefficient map on this branch, before evaluating the covector,
is injective. In fact put $\mu=(m-1-j,1^j)$, write $S_\mu$
for the Schur functor and tensor $0\to K\to W\to P^*\to0$
by $S_\mu K$. The preceding Bott test gives
$H^{a-1}(P^*\otimes S_\mu K)=0$, since $\mu_1\ge12$.
Hence the map from $H^a(K\otimes S_\mu K)$ to
$W\otimes H^a(S_\mu K)$ is injective, including the stated branch.
By permutation equivariance the coefficient map is the same
for all choices of the forgotten slot in these identifications.

Specialize the balanced covectors to nonzero multiples of the
$a+3$ coordinate covectors, each repeated at least three times,
with the scalars adding to zero in each group. Such a specialization
exists since $m\ge3(a+3)$. In the second calculation the generic
restrictions to $V_i$ are a generic balanced family: any such family
lifts after adjusting the components along $p_i$ to sum to $-p_i$.
Work downwards from $j=2$. At each step the only other possible
hook contributing to the projected branch has index $j+1$ and has
already been removed. For the same covector the intersection of
the kernels of three different exterior deletions is zero. Indeed
each kernel is the ideal of the corresponding coordinate class
in the exterior algebra, and these three classes are independent
while $j\le2$. Every coordinate contraction of the coefficient map
therefore vanishes. Injectivity kills the branch. This proves the
two injectivities at the specialization, hence on a dense open by
maximal rank. The specialization is used only for the constant
cohomology spaces, not for the geometry of the loci $Z_i$.

All terms of the sheaf cohomology spectral sequence of $C(-q)$
on the diagonal of total degree $q\le5$ have now vanished. This
proves the assertion.

## Arithmetic check

Run `python3 -IB lowering.py | cmp - lowering.log`. The replay
enumerates the Bott tests at lengths $16$ through $40$, checks the
exterior deletion kernels and verifies the restriction and Pfaffian
identities. The inequalities and injectivity above hold for all
$n\ge16$.
