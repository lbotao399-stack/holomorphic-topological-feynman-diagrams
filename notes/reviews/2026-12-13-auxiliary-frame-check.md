# Raw constant-ghost test and a finite family detecting frame changes

This verifies the [auxiliary frame test](../../explore/twisted-holography-N4/annular-handle/unmarked/auxiliary-frame.md)
in the prescribed point insertion algebra. Here $N\ge2$ is the
color dimension. Use raw Taylor letters $A,B,C$ on the three
single odd-index slots, $\beta_i$ on the complementary cyclic
pairs, $b$ on the top slot, $c$ for the constant ghost and $X,Y$
for its first tangent jets. Write
$$
 J=\operatorname{Tr}(B[C,A]),\qquad
 W=N\operatorname{Tr}(XY)-\operatorname{Tr}X\operatorname{Tr}Y .
$$

## Direct boundary computation

At the weight with each normal count plus either tangent count
equal to one the two tangent counts are both zero or both one.
The excess is total derivative count minus letter count, counting
odd derivatives too. It drops by one under every fan, including
on constant-ghost inputs. Thus possible primitives at this weight
have length two for zero tangent count and length one otherwise.
One may average over color conjugation because the target is
invariant. This leaves
$$
 \operatorname{Tr}(\beta_i\gamma^i),\quad
 \operatorname{Tr}\beta_i\operatorname{Tr}\gamma^i,\quad
 \operatorname{Tr}(c b),\quad
 \operatorname{Tr}c\operatorname{Tr}b,\quad
 \operatorname{Tr}(\partial_{z_1}\partial_{z_2} c),
$$
where $\gamma^i$ in order are $A,B,C$, with no sum in this list.

The classical differential gives $Q_0 b=[c,b]+\sum_i[\beta_i,\gamma^i]$.
Consequently
$$
 Q_0\operatorname{Tr}(c b)
   =-\operatorname{Tr}(c^2 b)-\sum_i\operatorname{Tr}(c[\beta_i,\gamma^i]).
$$
Only this input contributes the coefficient $-1$ on
$c_{12}c_{21}b_{11}$, where subscripts here are matrix indices.
The product traces have zero classical differential and at positive
order their central color slots vanish. The mixed derivative trace
also vanishes under the differential by graded cyclicity.
Each remaining single trace has image
$$
                  J-4\hbar W .
$$
Indeed the two complementary derivatives have total sign $-1$
in the cyclic orientation. For matrix units $E_{ij}$,
$\sum_{ij}[E_{ij},[E_{ji},X]]=2NX-2\operatorname{Tr}(X)I$.
The two orders of spokes and two orders of jets give a factor
two after the tangent integral $1/2$. This recovers the image
without specializing to commuting scalar matrices. Both $W$ and
$J$ survive separately and $[J/2]=2\hbar[W]$. This includes the
absolute differential over Laurent coefficients. The argument uses
that $J$ and $W$ are nonzero on disjoint types of monomials.

The [separate computation](2026-12-13-auxiliary-frame-check.py)
forms all raw classical products by splitting Taylor indices and
sorting the exterior signs, then evaluates both ordered nested
commutators at the matrix units. With $\hbar$ set to one it gives
rank two for the full boundary map from the nine listed primitives
and rank three after adjoining either or both targets. Every case
$2\le N\le7$ has these ranks, including every constant-ghost term.
The [receipt](2026-12-13-auxiliary-frame-check.json) records the
coefficient hashes.

## Consequence for a one-parameter insertion

At the ordered tag
$(I+u z_3 E_{12})(I+z_1 E_{23}+z_2 E_{31})$ eliminate the second
block. The remaining entries are $I,-u[C,A]/2,B,I$ in row order.
The integrated determinant at zero is one and its derivative
is $J/2$, with the nonzero absolute class just computed. The
same calculation replacing $z_3$ by $z_3^d$ gives
$\operatorname{Tr}(B(C^d A-\operatorname{Sym}(C^d A)))$ for
that derivative. Make $C$ diagonal by cyclically permuting the
three scalar directions. Its eigenvalues are denoted by $c_i$
in the following formula. Only one Wick pair can occur, between
$A,B$. The symmetrized entry between $i,j$ has the symmetric
coefficient $\sum_{r=0}^d c_i^r c_j^{d-r}/(d+1)$ on $A_{ij}$.
It cancels in the two orientations, leaving precisely
$$
 2\hbar\sum_{i<j}(x_i-x_j)(y_i-y_j)
                \sum_{r=0}^{d-1} c_i^r c_j^{d-1-r}.
$$
Thus each positive normal order is detected.

Here is a consequence under explicit transport hypotheses.
Use the [point chain operator](../../explore/twisted-holography-N4/annular-handle/perpendicular/README.md)
and let $I$ denote the Berezin integration chain map to the
absolute color complex. The prescribed closed insertions $e(u)$
admit no one-form extension $e(u)+du\,h(u)$ closed under the
total differential with the ordinary parameter derivative.
Indeed such closure gives an exact derivative after integration.
More generally, suppose a parameter connection on the insertions
is compatible with a connection $\partial_u+D_u$ on integrated
sources up to chain homotopy, with $D_0$ inducing zero on the unit
class. A horizontal class would give
$[\partial_u I(e(u))|_{u=0}]+[D_0(1)]=0$, again impossible.
This excludes that strict form of transport. It leaves open
changes to the integration map, to the vacuum transformation law
or to the auxiliary dynamical field content beyond the hypotheses.

## A finite detector independent of the degrees of the frames

Fix auxiliary size $k\ge2$ and determinant-one polynomial frames
$L,R$ acting by $P\mapsto LPR^{-1}$. There is a fixed family of
at most $1764(k^2-1)$ degree-at-most-two determinant-one test tags
that detects **every nonconstant frame pair** at first order in
$\hbar$, with any $N\ge2$. The comparison uses the entire class
as a polynomial in color variables on each such tag.

For determinant-one $P$ write $A_i=P^{-1}\partial_i P$ just in
this paragraph and the next. The coincidence limit of the
[secant expression](../../explore/twisted-holography-N4/annular-handle/perpendicular/secant_period.md)
is $2\operatorname{Tr}(A_1[A_2,A_3])$. Indeed separate only
the first coordinates and differentiate the inverse at the
moving point. Differentiating either integrated derivative in the
commutator gives zero after tracing at coincident endpoints.
Set $H_i=L^{-1}\partial_i L$, $K_i=R^{-1}\partial_i R$. Conjugating
the transformed logarithmic derivative by $R^{-1}$ gives
$A_i+P^{-1}H_iP-K_i$. The first order coefficient at common scalar
values multiplies $W$ and so tests this coincidence limit.

For each cyclic order $i,j,l$ of $1,2,3$ take
$$
 P=S(I+t(z_j-a)U)(I+v(z_l-b)V),\qquad
 a,b\in\{0,1\},\qquad t,v\in\{0,1,2,3,4,5,6\}.
$$
Here $U,V$ are simultaneous conjugates of opposite off-diagonal
matrix units. Both $P$ and $P^{-1}$ have degree at most one
in each parameter $t,v$ separately. Thus the difference of the
two coincidence tests is of degree at most six in each.
Interpolation recovers its $tv$ coefficient. This coefficient
is at most linear in each shift $a,b$, since every shift comes
with its parameter. The four choices suffice to center the
test at **any** point. At that point $P=S$ and the three
logarithmic derivatives in order $i,j,l$ are $0,tU,vV$.
The recovered coefficient is therefore
$$
              2\operatorname{Tr}((S^{-1}H_i S-K_i)[U,V]).
$$

Use $k-1$ pairs giving $E_{aa}-E_{kk}$ and $k(k-1)$ pairs
conjugating $(E_{ab},E_{ba})$ by $I+E_{ab}$. The latter
commutators equal $E_{aa}-E_{bb}-2E_{ab}$, so all the tests
span the traceless matrices. For $S$ use the identity, the
upper unitriangular Jordan block and its transpose. The first
forces $H_i=K_i$ by the nondegenerate trace pairing. The
centralizer of the single upper Jordan block consists of
polynomials in that block, by its cyclic vector. Intersecting
with its transposed centralizer leaves only scalars. Tracelessness
now forces $H_i=K_i=0$ at every point for all $i$. Thus both
frames are constant. Conversely constant determinant-one frame
changes preserve the ordered determinant directly. At first order
relative local additions do not alter the test by the positive
order bound of the integrated endpoint calculation.

~~~sh
python3 -B 2026-12-13-auxiliary-frame-check.py | cmp - 2026-12-13-auxiliary-frame-check.json
~~~
