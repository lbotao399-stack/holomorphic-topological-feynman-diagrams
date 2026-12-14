# A test for selecting a source from an auxiliary complex

Consider the two free auxiliary bundles on the normal three-space
with polynomial differential $m(w)$ from the odd bundle to the
even one, as in the [transverse model](../perpendicular/README.md).
A change of their frames sends
$$
             m\longmapsto g_+ m g_-^{-1}.
$$
We use polynomial matrices of determinant one, equal to the identity
at the origin. These give actual isomorphisms of complexes preserving
the identified fiber there. They act by multiplication on the
auxiliary Koszul resolution, commute with its spatial differential
and leave the D3 object alone. The induced transformations on the
mixed cohomology at the origin are identities since multiplication
by each normal coordinate is null homotopic on the resolving
Koszul factor.

**Question.** Can the integrated class of the prescribed frozen
insertion be selected just from the isomorphism class of this
complex with its frame at the intersection?

**No for $N\ge2$.** We exhibit a single infinitesimal change of
frame for which the source moves by a nonzero class in the
absolute D3 algebra. The two complexes are contractible, their
commuting determinants are both one and the auxiliary determinant
character is unchanged. One can even fix arbitrarily many jets
of the frame. The obstruction survives adding exact terms, changing
representatives or transporting the D3 algebra by maps preserving
the unit in cohomology. We also determine the full subgroup of
polynomial special linear frame changes preserving this assignment
on every determinant-one input through first quantum order.

This tests a proposed descent of the [ordered transfer](../perpendicular/all_tags.md).
It does not assume the frozen model already gauges changes of
nonconstant auxiliary frame. It shows what must fail if that
prescription is required to descend. It neither rules out a
different dynamical transfer nor chooses a source in an unmarked
theory. We measure local D3 cohomology at the intersection, with no
quotient by spatial total derivatives.

## An elementary change of frame

Write $P(z)=m(-z)^{\mathsf T}$ to include the transpose and
displacement sign of the [mass](../perpendicular/tachyon.md).
Here $z$ in a polynomial denotes a triple of scalar arguments.
Take three auxiliary copies of each parity and a scalar parameter
$u$. With $E_{ij}$ the matrix units put
$$
 P_u=(I+u z_3 E_{12})(I+z_1 E_{23}+z_2 E_{31})
     =\begin{pmatrix}
       1&u z_3&u z_1 z_3\\
       0&1&z_1\\
       z_2&0&1
       \end{pmatrix}.
$$
Thus $m_u=m_0(I-u w_3 E_{21})$ and the change is
$g_+=I$, $g_-=I+u w_3 E_{21}$. The maps $m_u$ have polynomial
inverses, which also give contracting homotopies of their two-term
complexes. Their auxiliary action has no scalar determinant anomaly.
The chosen point normalization fixes the source with no D3 fields
to one. A varying field-independent vacuum normalization could
only change the derivative at $u=0$ by a scalar after this choice
is restored.

By the quadratic tag theorem the interaction is exactly the
ordered mass with its prescribed gauge term. Write $A,B,C$ for
the D3 scalars in coordinate order. Take the Schur complement
of the two lower diagonal blocks in the integrated determinant.
The upper right entry is $u(AC+CA)/2$, while eliminating the
second row subtracts $u CA$. Consequently the source is
$$
 Z_u=\det(I+u B[C,A]/2),\qquad
 Z_0=1,\qquad
             \dot Z_0=\tfrac12\operatorname{Tr}(B[C,A]).       \tag{1}
$$
This uses actual polynomial matrices at the point before
cohomology. The full class for finite $u$ is also given by the
[all-order determinant](../perpendicular/unit_period.md#two-matrices-with-maximal-surviving-order)
with $t=u/2$ and the cyclic permutation of the scalar coordinates.

## Direct measurement in the absolute D3 complex

Use the Taylor units of the
[absolute fan differential](../../finiteN_k2/quantum-brane/README.md#extracting-the-contact).
Write $c$ for the constant gauge ghost and $X,Y$ for its two first
holomorphic jets. The exact cohomological response is
$$
 [\dot Z_0]
   =2\hbar\left[N\operatorname{Tr}(XY)
                         -\operatorname{Tr}(X)\operatorname{Tr}(Y)\right].
                                                               \tag{2}
$$
We give a short independent test of nonvanishing which does not
need the general minimum-row theorem.

Write $\gamma_i=A,B,C$ in order, $\beta_i$ for the components with
odd indices $23,31,12$ and $b$ for the component with all three odd
indices. Put $T=\operatorname{Tr}(B[C,A])$ and
$G=N\operatorname{Tr}(XY)-\operatorname{Tr}(X)\operatorname{Tr}(Y)$.
The classical differential gives $T$ on each
$\operatorname{Tr}(\beta_i\gamma_i)$, by trace cyclicity.
There is room for just the first quantum fan on this two-letter
input. It gives
$$
                 Q\operatorname{Tr}(\beta_i\gamma_i)=T-4\hbar G.
                                                               \tag{3}
$$
Indeed the [ordered two-spoke sign](../perpendicular/ghost_period.md#an-exact-linear-functional)
on opposite matrix entries at diagonal ghosts is
$-2(x_i-x_j)(y_i-y_j)$ before multiplication by $\hbar$.
The two tangent moments have opposite signs and magnitude $1/2$.
Exchanging the odd outputs changes sign and exchanging the spokes
gives a second copy. The cyclic complement derivatives supply the
overall minus. Summing over ordered colors gives $-4G$ there.
This verifies the full identity since invariant bilinears in the
two distinct ghost jets are spanned by the single and double traces,
which are independent on diagonal jets at $N\ge2$.

To exhaust primitives use the six conserved integers $w_i+p_j$
where $w_i$ counts odd index $i$ and $p_j$ counts tangent Taylor
order $j$. They are all one on $T$ and $G$. Subtract letter number
from $\sum_i w_i+\sum_j p_j$. This quantity is zero on the targets
and the differential lowers it by one, including for the constant
ghost. Thus only two types of primitives can contribute.

* At $p_1=p_2=0$ there must be two letters using each odd index
  once. The possible pairs are $\beta_i,\gamma_i$ and $c,b$.
* At $p_1=p_2=1$ there must be one letter, the mixed second
  tangent jet of the ghost.

Averaging a primitive by simultaneous unitary conjugation, including
the constant ghost, preserves its invariant boundary. The invariant
contractions of two letters are exactly the two trace patterns.
A product of the two separate traces has zero quantum contact
by centrality. Its classical variation is zero by the commutator
rule, including $\operatorname{Tr} c\operatorname{Tr} b$. The
second-jet trace similarly gives $\operatorname{Tr}(XY+YX)=0$
besides gauge terms which vanish under the trace.

The remaining possible primitive $\operatorname{Tr}(cb)$ has
the term $-\operatorname{Tr}(c^2 b)$ in its variation, from
$Qc=c^2$ on a single letter and the graded gauge variation of $b$.
Its coefficient on $c_{12}c_{21}b_{11}$ in matrix entries is
$-1$ and no other primitive produces it. It must therefore be
absent for a boundary in the span of $T,G$. This exhausts the
absolute primitives. Equation (3) is the only boundary line in
that span, also after inverting $\hbar$. Both $T$ and $G$ are
cycles by simultaneous invariance and the exterior count on
positive fans. They are independent polynomials.

In particular a detector on this span is to replace $T$ by
$4\hbar G$ and read the coefficient of $xy$ on
$X=x(E_{11}-E_{22})$, $Y=y(E_{11}-E_{22})$ with independent odd
$x,y$. It kills every boundary in the span and measures
$4N\hbar$ on (1), giving **$8\hbar$ at two colors**. It also
kills a scalar added to the response. The test is a functional
on the specified cohomology classes. It requires no expectation
value in a chosen vacuum.

## Consequence for transport

An insertion horizontal up to an exact term along this orbit
would give $\dot Z_0=QH$ on the D3 algebra. The same conclusion
would follow from a horizontal lift before the mixed integral
by the [integration identity](../../finiteN_k2/quantum-brane/README.md#descent-before-imposing-physical-trace-identities).
Even allowing an infinitesimal transport $D_0$ on the D3 algebra
with $[D_0(1)]=0$, the equation
$\dot Z_0+D_0 Z_0=QH$ contradicts (2). This includes a transport
intertwining integration up to chain homotopy. An intertwining
homotopy on a closed input contributes only a boundary.

For example, suppose a different prescription keeps the
zeroth-order representative (1), asks for such descent and
permits an additional order-one correction to the integrated
source. In this sector its derivative must contribute
$-2\hbar[G]$ modulo the classical differential at that order.
This follows by first subtracting half of (3), then using the
same list of primitives modulo $\hbar^2$. The specified
quadratic-tag interactions admit no such local endpoint term.
The response measures a necessary compensation if the source
selection or the coupling to the remaining degrees of freedom
is changed.

## Arbitrarily high agreement at the origin

Replace $z_3$ in the first factor of $P_u$ by a polynomial
$\phi(z_3)$ with zero constant term and degree $d\ge1$.
Then $g_-=I-u\phi(-w_3)E_{21}$. The weights $(1,d+1,1)$ satisfy
the [strict weighted criterion](../perpendicular/all_tags.md#local-loop-terms-and-convex-separation),
since $z_2$ and $z_1\phi(z_3)$ have weight at most $d+1<d+3$.
Again no additional endpoint terms contribute.

Use the [Wick coordinates](../perpendicular/ghost_period.md)
with $C$ diagonal, which is permitted by cyclic permutation of
$A,B,C$. Write $c_i$ for its scalar eigenvalues and $x_i,y_i$
for the two odd variables at label $i$. The exact derivative of
the integrated class is
$$
 2\hbar\sum_{i<j}(x_i-x_j)(y_i-y_j)
                      \frac{\phi(c_i)-\phi(c_j)}{c_i-c_j}.     \tag{4}
$$
Indeed (1) is now replaced at first order in $u$ by the trace of
$B(\phi(C)A-\operatorname{Sym}(\phi(C)A))$, where the second term
averages over positions of $A$ in each power. The off-diagonal
coefficient of $A_{ij}$ in this average is symmetric in $c_i,c_j$.
It cancels between the two orientations because
$\langle A_{ij}B_{ji}\rangle=
2\hbar(x_i-x_j)(y_i-y_j)/(c_i-c_j)$. The diagonal part is zero
and no further Wick pair is possible. This gives (4) directly.

In particular $\phi(z)=z^d$ preserves every jet of order less
than $d$ at the origin, but the $x_1y_2$ coefficient is
$-2\hbar\sum_{p=0}^{d-1}c_1^p c_2^{d-1-p}$, nonzero at every
$N\ge2$. Hence no frame specified to a fixed finite order suffices
for this descent problem.

## Which changes preserve the entire assignment?

Here we allow arbitrary polynomial tags with determinant one,
and work modulo $\hbar^2$ on the formal complex. Fix $k,N\ge2$.
Use the polynomial action $P\mapsto L P R^{-1}$ in the
transposed convention, with $L,R$ special linear. In terms of
the original frame, $L(z)=g_-(-z)^{-\mathsf T}$ and
$R(z)=g_+(-z)^{-\mathsf T}$. We claim the stabilizer of the
assignment on **all** determinant-one inputs is precisely the
constant pairs. Among based frames only the identity pair remains.

Indeed constants act by the usual changes of bases of the ordered
matrix and leave its determinant unchanged. For necessity it
suffices to compare the first-order class of each ordered mass.
The [character and degree bounds](../perpendicular/finite_tags.md#a-loop-bound-without-a-degree-restriction)
put every extra endpoint term at order at least three, even
allowing the constant ghost. Field-independent vacuum factors
are fixed by normalization at zero D3 fields. The
[absolute test](../perpendicular/ghost_period.md#why-an-absolute-primitive-cannot-kill-these-classes)
works over the truncated formal ring as well. The homotopy,
the Wick evaluation and the triangular reductions use only
nonnegative powers of $\hbar$. Thus terms beginning at order
three cannot alter the required order-one test. No inversion
of the loop parameter is made in this stabilizer claim.

At a point $a$ put $A_i=P(a)^{-1}(\partial_iP)(a)$, with $i$
now denoting a normal direction. When all scalar triples coincide
at $a$, the scalar multiplier of each ghost pair in the
[secant law](../perpendicular/secant_period.md#two-colors-and-arbitrary-tag-size)
is
$$
                      2\operatorname{Tr}(A_1[A_2,A_3]).        \tag{5}
$$
To see this, approach the coincidence along direction one.
The adjugate is the inverse since the determinant is one.
The terms from differentiating either averaged derivative
in the numerator cancel by cyclicity at coincidence. The
derivative of the first inverse gives
$-A_1P(a)^{-1}$, producing (5) with the factor $-2$ of the
secant law. The common ghost sum is nonzero by (2). Hence
preservation implies equality of (5) for every $a$ and $P$.

Set $H_i=L^{-1}\partial_i L$ and $K_i=R^{-1}\partial_i R$ at
$a$. After removing simultaneous conjugation by $R(a)$, each
transformed $A_i$ is
$$
                     A_i+P(a)^{-1}H_iP(a)-K_i .
$$
For a cyclic ordering $i,j,l$ of $1,2,3$ use
$$
 P(z)=S(I+t(z_j-a_j)U)(I+v(z_l-a_l)V),
$$
where $S$ is any constant special linear matrix, $t,v$ are
independent scalars and $U,V$ any simultaneous conjugates of
$E_{12},E_{21}$. These inputs have determinant one and give
$A_i=0$, $A_j=tU$, $A_l=vV$. The coefficient of $tv$ in the
change of (5) therefore requires
$$
             \operatorname{Tr}((S^{-1}H_iS-K_i)[U,V])=0.
$$
The conjugates of $E_{11}-E_{22}$ span the traceless matrices.
Permutations give the diagonal differences, and conjugating
$E_{aa}-E_{bb}$ by $I+E_{ab}$ subtracts $2E_{ab}$. The trace
pairing on traceless matrices is nondegenerate. Since $H_i,K_i$
are traceless, $S^{-1}H_iS=K_i$ for every $S$. Taking $S=I$
then varying $S$ forces both matrices to be scalar and hence
zero. This holds everywhere in all three directions, proving
the claim.

## Exact checks

The [program](auxiliary-frame.py) checks (4) by differentiating
the original $3N$ by $3N$ determinant via integer interpolation.
On each orientation it sets $A_{ij}=B_{ji}=1$ with all other
off-diagonal entries zero. Differentiation at zero leaves only
one $A$ and one $B$, so subtraction of the reversed orientation
isolates the two contractions. The checks use 3,560 determinants
through $N=6$ and $d=8$.

For the frame test the program uses $k^2-1$ commutators from the
displayed spanning argument. For $S$ take the identity, a single
unit upper triangular Jordan block, and its transpose. After the
first test $H_i=K_i$. After the second, $H_i$ is a traceless
polynomial in the nilpotent Jordan block, by its cyclic vector.
After the third it is also lower triangular with zero diagonal
and hence zero. The respective ranks are
$k^2-1,2k^2-k-1,2k^2-2$. They are verified for $2\le k\le8$.
Reproduce the [record](auxiliary-frame.json) in this directory.

~~~sh
python3 -B auxiliary-frame.py | cmp - auxiliary-frame.json
~~~
