# Removing the odd pure coefficient at determinant ten

At determinant ten let $P^-$ be the reflection-odd part of the
actual skew coefficient, of total degree twenty-four. At $h$
vectors the derivative count is $50+h$. Write $d=d_g+d_X$ for
positive gauge splitting and vector transport. Then
$$
         (dP^-)_{h\le8}=0\quad\Longrightarrow\quad
                  P^-_{h\le7}=(dV)_{h\le7}.                     \tag{1}
$$

## The new scalar term

Use the [sign-character resolution](../odd.md#the-sign-character-resolution)
at a point and the [two copies of the cycles](../higher/cycles.md).
Let $G$ denote the first complex there with the actual odd module
in place of the trace kernel. Its gauge cohomology as a spatial
representation is computed by the no-cycle resolution. Its generators
modulo translations through skew degree $Q=23$ are covered by the
[one-head calculation](../pure-nine/pure.md). Indeed the next strand
starts at $Q=24$ even before splitting, and the translation comparison
only needs lifts at translation exterior degree zero.

At $Q=24$ we only need spatial type $(10^5)$. For the one-head
calculation, in the [six-dimensional notation](../pure-nine/pure.md#a-six-dimensional-calculation),
with $a$ omissions and $b,c$ long-path counts, the generator size is
$$
            Q+b+c-3-a\le 2Q-14,\qquad b+3c+a\le Q-11.
$$
It remains to prove that the next strand has zero gauge cohomology at
this degree and spatial type before translation reduction. This makes
the same one-head lifting argument applicable to this type at $Q=24$,
by the long exact sequence of the quotient by the first strand.
Larger strands start at $Q\ge40$.

For the three-head strand the shapes in transposed order are
$$
   (18+\alpha_1,18+\alpha_2,18+\alpha_3,\alpha^\top),
        \qquad t=|\alpha|,\quad \text{resolution degree }3+t .
$$
At $Q=24$ all words are singletons, so after taking splitting
cohomology the spatial weight fifty requires $27+t=50$, $t=23$.
We prove injectivity of the linear joining to one doubleton.

### Identifying the linear differential

Use [the cap and the insertion](../pair.md) with three even heads $U$
and three odd tails $W=U^*$. Take an ordinary label space of dimension
greater than one hundred. Select the diagonal character $(\det U)^{18}$
and the common kernel of all replacements $R_{ir}$ of tail $r$
by head $i$. Call this highest space $H$. By
[branching in the signed tensor powers](../determinant.md#the-two-colour-spaces),
its shapes are exactly the displayed ones, with one copy for each
$\alpha$. Indeed the two highest label blocks have types
$(\det U)^{18} S_\alpha U$ and $S_\alpha W$. This works before
taking the spatial tensor and skew-pair projections.

Write $L_{ri}$ for the adjoint replacement of head $i$ by tail $r$.
The highest space injects in the quotient by symmetric lowerings,
those $L$ with symmetric matrix. It is preserved there by both the
cap and the insertion. To verify this, apply either operation to a
highest vector and denote the result by $g$. Both operations
anticommute with symmetric lowerings, by the same two skew and
symmetric contractions as for two heads. The array $R_{ir}g$ is
symmetric and highest. For the cap the commutator removes two
tails with the symmetric Gram entry. For insertion it puts two
heads on the skew label pair, again symmetric in the two head
labels. Thus $g$ is orthogonal to the images of two or more
successive lowerings.

In an ordinary unitary tensor norm the space at that depth at most
one is the sum of highest vectors and single lowerings of highest
vectors. Indeed highest vectors are the orthogonal complement of
all lowering images and two raisings kill a single lowering of a
highest vector. Project these decompositions to the diagonal
character. Symmetric and skew single lowerings are orthogonal
there. For a symmetric highest array $w_{ir}$ of the required
covariance, the matrix-unit anticommutator gives
$$
       \sum_{\substack{j,s\\\text{head and tail bases}}}
          R_{ir} L_{sj} w_{js}
       =22 w_{ir}+
       \sum_{\substack{j\\\text{dual basis labels}}}
       \big((E^W)_{ji}w_{rj}+(E^W)_{jr}w_{ij}\big),
$$
where the labels refer to the chosen dual unitary bases and $(E^W)_{ji}$ replaces $i$ by $j$ on
$W$. The coefficient is $18+3+1$. In particular this is symmetric
in $i,r$. The covariance used here is the diagonal character
times the two free head labels, obtained by equivariant lifting
along the sum of single lowerings. Thus $g$ differs from its
highest projection by symmetric lowerings alone. This proves
the preservation assertion.

The two projected operations now satisfy the superbracket in
[the exterior realization](../pair.md#the-exterior-algebra-and-its-signs)
since it holds in the quotient by symmetric lowerings. They
therefore give a periplectic representation on $H$ in the same
grading. By [Sam, §3.1, Remark 3.3 and Theorem 3.4](https://arxiv.org/abs/1207.3309)
the actual linear strand $\mathrm{JPW}^{15,3}$ of the odd module
is a simple representation, with the cap direction lowering $t$.
Here is a comparison that does not need the graph of covers to be a
forest. Induce from the common degree-zero ordinary representation
$S_{(3^{18})}$ with the degree-lowering odd block acting by zero.
This induced module has just one simple graded quotient. Its
degree-zero space is the given irreducible module by the ordered
product theorem, so the sum of all proper graded submodules misses
degree zero. The submodule of $H$ generated by degree zero therefore
has the actual strand as a quotient. Their characters agree already
on the whole of $H$, forcing equality and an isomorphism. The
cap is consequently the actual linear map in these identifications.
This comparison concerns the linear strand after quotienting out
the earlier one. No assertion about a nonlinear connecting arrow
is needed.

### One row without an omission

Let $E$ be the five spatial first-jet directions. The head-head
singletons are the thirty odd variables in
$E\otimes\operatorname{Sym}^2U$, the mixed ones five commuting
three-by-three matrices $B_i$ in $U\otimes U^*$, and the tail-tail
ones the odd variables in $E\otimes\Lambda^2 U^*$. For $r$ tail-tail
variables there must be $27+r$ head-head ones and $23-2r$ mixed
ones. Divide out the ordered top product of the thirty head-head
variables. This leaves $m=3-r$ exterior omissions, hence $0\le r\le3$.
The top product has spatial weight $(\det E)^6$, leaving exponent
four. Encode the omissions by symmetric matrices $\chi^i$ of
exterior generators, with opposite spatial weight. Use a symmetric
entry for each ordered choice of the surviving head and the head
contracted, so the diagonal entry counts the two equal choices.

Pass to the symmetric-lowering quotient, taking the least $r$ first.
For an output with a doubleton count also the number of tail ends
on it. The lowest part of each lowering replaces one head on a
head-head singleton. In the omission variables this is exterior
multiplication by the coefficients of
$$
             \ell_F=\sum_{\substack{i=0\\\text{spatial basis}}}^4
                       \operatorname{tr}(\chi^i B_i F),
                    \qquad F=F^{\mathsf T}.
$$
The sum is on spatial basis directions. For a nonzero $F$ of
rank $k$, the image dimension of $B\mapsto BF+FB^{\mathsf T}$
is $d=6-(3-k)(4-k)/2$. The projective space of choices at this
rank has dimension $d-1$. The six forms are independent away
from a set of codimension at least $5d-(d-1)\ge13$.
Thus in the required exterior degrees zero through four the
leading quotient is the quotient by these six forms and injects
on restriction to any dense open. For detail, resolve exterior
multiplication by the commuting auxiliary variables of the
[leading-quotient argument](../endpoint.md#filtration-by-the-other-paths).
On the independent locus this is a polynomial de Rham contraction
in six variables. The positive auxiliary cycles have polynomial
primitives by descent in at most four exterior steps, since
structure-sheaf cohomology vanishes there in degrees one through
eleven. The same descent lifts any section in the ideal on that
locus. If leading terms of full lowerings cancel, subtract a full
auxiliary boundary lifting their leading relation and continue to
higher filtration. All degrees are bounded by the number of ends.

In the equation with a head-head doubleton the leading cap joins
a head-head and a mixed singleton. Other mergers either increase
the number of tail ends on the doubleton or use a tail-tail
singleton in producing a mixed doubleton. In the latter case
they keep the total filtration value but come from one more
tail-tail singleton, so they cannot produce the head-head
doubleton considered here. For $i\ne j$ let $D_{ij}$ denote the
skew matrix of head-head doubletons in directions $i,j$, with
$D_{ji}=-D_{ij}$. The differential on mixed singleton entries is,
up to a common nonzero coefficient,
$$
                d B_j=\sum_{\substack{i=0\\\text{spatial basis}}}^4 D_{ij}^{\mathsf T}\chi^i .
$$
Here the sum is on spatial directions and $D_{jj}=0$.
Indeed the tail of a mixed letter is contracted against one
of the two symmetric head labels, leaving the other label paired
with the surviving head of the mixed letter in skew order.
The doubletons have independent entries. This differential
kills $\ell_F$ by the symmetry of $F$ and the two skew signs
of $D$, and $d\operatorname{tr} B_j=0$.

On a dense open use a spatial frame with
$\operatorname{tr} B_0\ne0$ and $\operatorname{tr} B_j=0$ for
$j=1,\ldots,4$. We can additionally assume the map
$F\mapsto B_0 F+F B_0^{\mathsf T}$ invertible, since this
holds at the identity. Eliminate $\chi^0$ using the six forms.
The remaining twenty-four omissions are independent. The
differential still acts on these representatives by the displayed
rule, since it kills the six relations and all the omissions.
In particular the coefficients of $D_{ij}$ with $i,j>0$ use
only traceless derivatives in the remaining four matrices.
This restriction tests polynomial identities on the whole
traceless slice, with $B_0$ held fixed.

Fix an omission monomial. It has no omission in some direction
$j\in\{1,2,3,4\}$. Keep coefficients of $D_{ij}$ without an
omission in direction $j$, for the other three $i>0$. Only the
derivative in $B_j$ can contribute, since the opposite term
creates an omission at $j$. Let $A$ denote this traceless gradient
of the coefficient with fixed omission counts in each direction.
For every skew three-by-three matrix $D$ the equations are
$$
            \operatorname{tr}(A^{\mathsf T} D^{\mathsf T}
                                \chi^i)=0
$$
with exterior multiplication on the omissions. If one such $i$
has no omission, its equations have rank eight on the eight
entries of a traceless gradient. Otherwise all three directions
have one omission each. Keep any two of the three equations,
leaving the third direction as spectator. There are
$8\cdot6^2=288$ unknowns and
$2\cdot3\cdot15\cdot6=540$ equations. The [integer calculation](odd-ten.py)
gives rank $288$ over the rationals. It uses an off-diagonal
matrix unit or a difference of two diagonal units for $A$,
an elementary skew matrix for $D$, and left exterior multiplication
on one of the two six-dimensional factors. Thus every coefficient
missing row $j$ is independent of that traceless matrix.

The spatial diagonal scaling on $j$ requires weight four after
removing the top product. With neither $B_j$ nor an omission in
that row, the $r\le3$ tail-tail singletons cannot supply it.
Consequently the coefficient is zero. Removing successive leading
lowering images proves zero in the full quotient, hence zero on the
highest space. This proves injectivity for the new scalar term.

## All positive vector counts

In the [two-copy calculation](../eleven-gluing.md#order-of-the-filtrations)
use $s,r$ second-copy closed two- and four-forms. The possible
positions are
$$
              Q=24-h-2s-4r\ge14,\qquad 0\le h\le7 .
$$
Translations are free by the projective estimate, with at least
eight positive derivative letters on the odd module. Move them
off the generators of $H^Q(G)$ and filter by generator degree.
The currents retain their Lie derivative, and only linear fields
act on a generator. For $Q=24,23$ there are no currents. In the
first strand the generator size bound $2Q-14$ is too small for
the required sizes $50,49$ in transport degrees zero and one.
The latter uses the quadratic abelianization. The extra strand
at twenty-four was treated above.

At $Q\le22$ use the [one-head generator lists](../pure-nine/pure.md#a-six-dimensional-calculation).
Each current adds a potential column of size one or three and a
nonempty horizontal strip. With the additional filtration by
derivative order on the currents denote the resulting passive
spatial weight by $v$ and the required vector weight by
$\lambda=(10-v_5,\ldots,10-v_1)$. Test the
[lower and marked-vector lists](../twelve/transport.md) including
positive linear degrees $3,5,7$. In strict degrees six and seven
the [enumeration](odd-ten.log) uses $\lambda_1\le10$ and gives
the following alternatives, with $p$ the sum of positive entries.
$$
 \begin{array}{c|l}
 h& \text{necessary alternatives}\\ \hline
 6&\lambda_4\ge3,\quad\lambda_5\ge2,\quad
                  (\lambda_2\ge5,\ p\ge13)\\
 7&\lambda_5\ge3,\quad \lambda_3\ge5 .
 \end{array}
$$
Each is excluded by those lists and the
[degree-six and degree-seven estimates](../spin-ten/upper/#six-vectors).
In particular $p\ge13$ excludes the quadratic row at six because
the total negative part costs at most six boxes.
The only cases left at all counts have
$$
                   (h,s,r)=(0,5,0),(1,4,0),(2,4,0).
$$
The generator widths are at most five. For these cases retain the
full Lie derivative on the two-forms. The
[rank-four calculation](../marked-scaling.md#point-assertion)
has base weight $100+10a-10b$ with $a$ vertical ghosts and
$b\le5$ vertical generator indices, since each exterior column
contributes at most one. This weight is positive and $h\le2$.
It follows that all the required transport groups vanish.

## The outgoing equation

Lift the cocycle through eight vectors to the two-copy resolution.
As in the [short gluing argument](../eleven-gluing.md#closure-through-six-gives-exactness-through-five),
let $d_0$ preserve the second-copy count in the gauge differential
and let $\delta$ raise it by one. At count zero remove the terms
through seven using the outgoing transport equations and the
previous vanishing. At count one remove through six. The remaining
eight-vector term $A$ at count zero and seven-vector term $B$ at
count one satisfy
$$
              d_0 A=d_0 B=0,\qquad d_X[B]=-\delta[A].
$$
The point coefficient map is
$$
       \delta:H^{16}(G)\longrightarrow
                         H^{14}(G)\otimes H^2(V),
$$
where $V$ is the single-cycle complex. Its image is free over
translations and injects after integration by the adjoint projective
splitting, since $\delta$ commutes with the two operators. Its
generator types are quotients of the degree-sixteen ones and have
width at most five. Thus $\lambda_5\ge5$ and $\lambda_1\le10$.
The [degree-eight vanishing](../spin-ten/upper/#seven-vectors)
applies, also with positive linear degree. The class $\delta[A]$
is transport closed in that image by injectivity with nine spectators.
Lift a transport primitive in the image to a seven-vector class in
the source, then subtract the full differential of a representative
with $d_0=0$. This makes the new $[B]$ transport closed. It is now
removable by the preceding seven-vector test. At all later counts
$Q\le24-7-4=13$ at seven. Remove the lower counts first by their
outgoing equations and then the gauge boundary at seven.
Augmentation gives (1).

## The contacts

Use the [ninth representatives](eight-four.md) in the
[twelfth wall system](../../twelve.md). Through eight the ninth
pure input is even. The two-spinor input contains only spin metrics
and single skew actions on the spinor pair, including the
symmetrized triple and quintuple, each one skew matrix.
No higher vector term can enter the pure spinor loop. Thus the
chiral trace on the first loop has at most six actions and uses
no volume. The tree and the skew loop preserve reflection. The
lower bulk substitution cannot enter through eight, so (1) applies
to the actual odd tenth term.

Extend $V$ by zero on spinors and make the simultaneous changes
$-dV,-TV,-T_2V$ at ten, eleven and twelve, with the full order-zero
differential on the first change. Its two-spinor part is
$-\beta V$, of [grade seven](../clifford.md#which-grades-enter-the-hexagon).
The remaining odd pure term can first act on two external spinors
through seven by the tree on eight vectors. That pair is a spin
metric from one substituted two-form. Only its total and at most
one relative momentum occur, since
$r\wedge r'=(r+r')\wedge r'$. On converting the odd colour by
the volume it has $m=8$, $l\le1$, so it is again discarded
modulo $m-l\ge7$.

An odd pure mark contributes no even pure output of $T_2$ at
any count. For a tree or a mixed one-loop graph this follows
from the [spinor valence](../second-contact.md#which-graphs-can-consume-spinors).
In the open theta a spin cycle forces the pure mark to lie on
the third arm. Its differentiated flags are fixed in the
[parallel-arm summation](four-arms.md#the-relative-action).
The spin trace uses at most $4+2=6$ actions and has zero volume
part. This also checks the change at twelve directly. No
vanishing of the odd pure coefficient above seven is used.

With Python 3.11 or newer and python-flint run
~~~sh
python3 -IB odd-ten.py | cmp - odd-ten.log
~~~
