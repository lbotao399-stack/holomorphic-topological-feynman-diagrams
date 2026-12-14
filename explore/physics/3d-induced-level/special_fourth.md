# The exceptional fourth and sixth maps at spins seven and eight

Consider the two-flavour neutral sector of the abelian theory at zero
Chern–Simons level, as in the [lower-page computation](level_eight.md).
Let the charges be $(u,v)$ with $u\ne0$, put $z=v/u$, and first omit
the undifferentiated ghost $c_0$. Use ordinary jets $c_j=\partial^j c$.
In this sector the spin $J$ is the count $a$ of $B,\psi$ letters plus
the total derivative degree. The grading $R$ counts $c,\psi$ letters.

**Result.** At every root of $(z^4-1)(z^2-z+1)$ the entire fourth
and sixth differentials vanish for $J=7,8$. Consequently $E_\infty=E_3$
there. Write $(b,c)$ for the series $3x+b x^2+c x^3$ graded by $R$.
The defect $m$ compares the final series to that of classical cohomology
at any nonzero level $k$ by
$$
 P(E_\infty)-P(H(Q_0(k)))=m x^2(1+x).
$$
Real nonzero exceptional charges occur in the first two rows.

| Ratio | $P(E_\infty)$ at $J=7$ | $m$ | $P(E_\infty)$ at $J=8$ | $m$ |
|---|---:|---:|---:|---:|
| $z=1$ | $(30,11)$ | 4 | $(36,29)$ | 6 |
| $z=-1$ | $(31,12)$ | 3 | $(39,32)$ | 6 |
| $z^2+1=0$ | $(27,8)$ | 3 | $(30,23)$ | 3 |
| $z^2-z+1=0$ | $(25,6)$ | 1 | $(28,21)$ | 1 |

The [generic proof](derivatives.md) and [zero-charge cases](level_eight.md)
supply all other ratios. For the absolute answer multiply each series
by $1+x$. The interaction has no $B$ to consume $c_0$, and charge
neutrality removes the undifferentiated classical ghost. Every higher
graph surviving the abelian rules emits only positive ghost jets by
the [endpoint and tadpole calculation](../../../notes/reviews/2026-12-13-d4fan.md).

## Operators on the required cells

The [lower pages](level_eight.json) leave possible higher arrows only
from $R=2$ to $R=3$. The pairs of source and target counts are
$(4,0),(5,1),(6,2)$ at order four and $(6,0)$ at order six. There is
no $a\ge8$ source. Odd orders vanish. Each order $n$ contributes degree
$n+1$ in the charges, so use charges $(1,z)$ after factoring out $u$
and scaling the order parameter. Use units of $N_2$ for each decrease
by two, with the [known ratio](../../taxonomy/higher-order-completion/README.md)
$N_4/N_2^2=1$.

The [calculation](special_fourth.py) uses the classical and order-two
actions in [derivatives.py](derivatives.py). At order four use the
[fan integral](../../../notes/reviews/2026-12-13-d4fan.md#direct-endpoint-integral)
at momenta $a_0,a_4$ on the two path ends. For clarity, the independent
interval variables $u_i,v_i$, $1\le i\le3$, have beta parameters
$((5-i)/2,1)$ and $(3/2,i/2)$ respectively. The remaining triangle
$(u_4,v_4,1-u_4-v_4)$ has Dirichlet parameters $(1/2,2,1)$.
The consecutive path currents are
$$
 x_4=u_1u_2u_3u_4 a_0-v_4 a_4,\qquad
 x_i=u_1\cdots u_i v_i a_0+(1-v_i)x_{i+1}\quad (i=3,2,1).
$$
Indeed the effective prefix passes source $u_1\cdots u_i a_0$
to vertex $i$, with split $v_i$ in the local divider. Current
conservation at each vertex gives the root currents in vertex order
$$
 (y_0,y_1,y_2,y_3,y_4)
   =(a_0-x_1,x_1-x_2,x_2-x_3,x_3-x_4,x_4+a_4).
$$
Thus a specified list of root derivative orders $(d_i)$ contributes
$a_0^2 a_4^2\,\mathbb E[\prod y_i^{d_i}]/180$ after removing $\pi^2$.
The script expands and integrates every needed polynomial by the
rational rising-factorial formula for beta and Dirichlet moments.

Take the internal path matching $\phi_i\to\psi_{i+1}$ at one fixed
flavour. Reflection accounts for the second direction and cancels
the divisor two. The three interior spokes take ordered, distinct
$B$ positions. The left end takes $B$ or a matching $\phi$ and leaves
$\psi$ or $c$. The right takes $B$ or a matching $\psi$ and leaves
$\phi$ or $c$. Number odd interaction letters $\psi_i,c^{(i)}$ by
$2i,2i+1$, followed by odd root letters in order. In the edge order
of the fan integral the contracted odd list starts with
$$
 (2,\mathbf{1}_{\{\text{left takes }B\}},4,3,6,5,8,7)
$$
where the second entry is one for a $B$ and zero for a $\phi$.
Append $9$ or the consumed root $\psi$ according to the right
spoke. Moving this list before the survivors gives its permutation
sign. Order the surviving differentiated letters with a second
Koszul sign. Each flavour has coefficient $q^5$ for charge $q$.

On the five-cycle with vertex zero missing its spoke, take the
[archived moments](../../taxonomy/higher-order-completion/tadpole_moments.json)
of the four root spokes, using all ordered choices of four $B$
positions. The two directions give odd inversion counts $12,14$
in the archive edge order. Their sum cancels the divisor two.
They produce $c_{4+\sum d_i}$ with charge factor $1+z^5$.
On $R=2$ the other letters cost at least two spin units, leaving
at most two derivatives on these four positions. Higher moments
could enter separate $R=1$ columns used to test the fourth-order
anticommutator. Their operators are constant derivatives in $B$
jets multiplied by a ghost, so each anticommutes with $Q_0$
and can be omitted in that test.

At sixth order the only required target is a pure ghost triple.
A cycle would need six $B$ fields plus two different positive ghost
jets in the input, requiring spin at least nine. A path emits two
ghosts of orders at least three. At spin eight their distinct
orders must be $3,4$ and the spectator must be $c_1$. The
[first-moment formula](../../../notes/reviews/2026-12-13-d4fan.md#the-wick-sign)
gives
$$
 \begin{aligned}
 \widehat Q_6(B^5(\partial\phi)\psi c_1)
   &=-\widehat Q_6(B^5\phi(\partial\psi)c_1)
    =\frac{3\cdot2^6}{6!\,7^2\cdot8}q^7 c_1c_3c_4
    =\frac{q^7}{1470}c_1c_3c_4,\\
 \widehat Q_6(B^4(\partial B)\phi\psi c_1)&=0 .
 \end{aligned}
$$
The root order $B^5c_1(\partial\phi)\psi$ contributes the opposite
sign from the first line.

The relative coefficient $N_6/N_2^3$ is forced to be one by
nilpotency. On the input $B^5(\partial^2\phi)\psi$, the component
$\widehat Q_6 Q_0$ gives $-q^8 c_1c_3c_4/735$, from
$2q B^5 c_1(\partial\phi)\psi$. The reverse classical composition
is zero on the pure ghost output. The script gets
$+q^8 c_1c_3c_4/735$ from
$\widehat Q_2\widehat Q_4+\widehat Q_4\widehat Q_2$.
The full anticommutator check at $R=1,a=6$ includes $2,7,16$
inputs at spins $6,7,8$ and six nonzero cancellations at spin eight.
It also verifies
$Q_0\widehat Q_4+\widehat Q_4 Q_0+\widehat Q_2^2=0$
on every $R\ge1,a\ge4$ column at these spins, respectively
$89,290,806$ polynomial identities. An additional check applies
$\widehat Q_4$ directly to the [differentiated spin-six source](derivatives.md).

## Recovering the higher maps without choosing lifts

At fixed count parity write $F_A$ for the span of all inputs or
outputs with $a\le A$. Let $\rho(A,B)$ be the rank of
$Q_0+\widehat Q_2+\widehat Q_4+\widehat Q_6$ from $R=2$ to $R=3$
on the subquotient $F_A/F_{B-2}$. Terms dropping below the interval
do not enter. For $A>B$ the rank of the map from count $A$
to count $B$ is exactly
$$
 \rho(A,B)-\rho(A,B+2)-\rho(A-2,B)+\rho(A-2,B+2).
$$
Indeed the first difference is the dimension of the leading terms
of outputs at $B$ whose components above $B$ vanish. These are
precisely the outputs of representatives lifted through all lower
orders. Subtracting the same dimension from inputs in $F_{A-2}$
removes all earlier images and the freedom to change the correction.
The resulting quotient is the differential image in the filtered
complex. Closedness of the outputs and independence under adding an
input boundary follow from nilpotency.

The [receipt](special_fourth.json) records all twelve interval ranks
per ratio. For example at $J=8,z=-1$ the four differences in order
of the pairs above are
$$
 \begin{aligned}
 286-286-165+165&=0, &290-256-239+205&=0,\\
 301-136-286+121&=0, &301-301-286+286&=0 .
 \end{aligned}
$$
Over the two quadratic extensions, elimination reduces every entry
modulo the monic irreducible polynomial and inverts each pivot by
a Bézout identity. The four exceptional rows give zero throughout
at both spins. A further control at $z=2$ gives ranks $(1,0,0,0)$
at both spins. Polynomial coefficients in the factor label are
in ascending degree. Each nilpotency triple counts the order-four
checks, the order-six checks and the nonzero order-six cancellations.

~~~sh
python3 -B special_fourth.py | cmp - special_fourth.json
~~~
