# Five strict fields and one active labelled adjoint at nine constants

This is the $h=5,r=4$ point group with $\Lambda^2 E^*$ in
[ordinary transport](../transport.md). There are two frozen waves.
The [five-input computation](../one.md) supplies the incoming
classes. The calculation below excludes all leading weights
$s\le8$ and the remaining highest type $(9,0,0)$ at $s=9$.
The separate [highest-weight bound](../strict/) for $s\ge9$ is used only to
reduce the last test to that one type.

## Equations through weight nine

Use the frame $(t,P,Q)$, polarizations $U=e_i,V=e_j$ and
differential $d_\ell$ of [the two-wave calculation](../../ten/two-waves.md).
Here $s$ includes the five strict fields and the active labelled
field. The frozen Taylor orders $p,q$ and active weight $w$ obey
$$
  p+q=31-s,\qquad
  w=(10,10,10)-(1,p,q)+e_i+e_j,\qquad
  i\in\{1,3\},\quad j\in\{1,2\}.
$$
In the weight formula the $e_i$ are unit triples. Use arbitrary
values on independent frames. For a cochain with successive
pieces $F_s$, impose
$$
\begin{aligned}
 d_0F_6 &=0,\\
 d_0F_7+d_1F_6 &=0,\\
 d_0F_8+d_1F_7+d_2F_6 &=0,\\
 d_0F_9+d_1F_8+d_2F_7+d_3F_6 &=0.
\end{aligned}
$$
In the last line keep only $w_1=10,11$. Both wave actions
contributing to the same output are included before solving.
The last equation uses strict fields up to order four.
A first piece at $s<4$ is impossible by Taylor order.
The preserving calculations at $s=4,5$ leave zero.

At each of $s=6,7,8$, choose independent rows of the incoming
$d_0$ and set those coordinates of $F_s$ to zero by subtracting
full boundaries in increasing order. The resulting change in
later $F_s$ is allowed. Solve the pivot equations of the outgoing
$d_0$, retaining its free variables and every residual equation.
In particular the first corrections are variables of the same
system as the higher equations. The rows below count the
preserving ranks modulo $1009$ before substitution.
$$
\begin{array}{c|r|r|r|r}
s&\text{columns}&\text{incoming}&\text{outgoing}&\text{free}\\ \hline
4&0&0&0&0\\
5&24&24&0&0\\
6&1324&1088&226&10\\
7&21512&12619&8426&467\\
8&191732&89090&101854&788
\end{array}
$$

The next table gives the rank on the $1265$ free columns and
the nullities when the first allowed piece is at weight $6,7,8$,
respectively. Corrections of weight nine are eliminated.
$$
\begin{array}{c|r|rrr}
\text{equations}&\text{rank}&6&7&8\\ \hline
s\le8&51&1214&1204&788\\
\text{add }s=9,\ w_1=11&588&677&668&279\\
\text{add }s=9,\ w_1=10&1212&53&48&24
\end{array}
$$

## Polynomial leading classes

A polynomial class is linear in $t$. At fixed $P,Q$ replace
$t$ by $t+\alpha P+\beta Q$. Both pure second derivatives and
the mixed derivative must vanish in preserving cohomology.
In the frame, apply the corresponding products of two matrix
units $E_{12},E_{13}$ to both polarizations and all six active
fields. The determinant is unchanged. The test with directions
$j,k\in\{2,3\}$ uses target weight $w+2e_1-e_j-e_k$.
Take the quotient by the image of $d_0$ from degree four
there. A change of representative by a preserving boundary
does not affect the test since the field action commutes with
$d_0$. Only necessity is used.

With $F_6=0$, imposing these three tests on $F_7$ gives
nullity $42$, of which $24$ have $F_7=0$. With $F_6=F_7=0$,
imposing them on $F_8$ gives nullity $4$. No such test is
imposed on a correction to an earlier leading class.

The following rank comparison justifies the nullity bounds
over the rationals. In weights six through eight the selected
incoming minors stay nonzero. The pivot substitutions in
these weights are eliminations on the joint system. Any
equation omitted by a modular dependence can only strengthen
the rational test. The weight-nine variables and the
degree-four primitives for the shear tests are auxiliary.
For a matrix with ordinary and auxiliary columns the
dimension of the projected kernel is the number of ordinary
columns minus the joint rank plus the rank on auxiliary
columns alone. The latter ranks must therefore be exact.

* For $d_0$ on degree five at the tested weights of $s=9$,
  the dimension minus the two modular ranks is exactly the
  weight multiplicity of $(15,-3,-3)$. A rational highest
  cocycle paired with a cycle has value $-1$ at that type.
* For $d_0$ on degree four at the shear targets, subtract
  also the modular rank coming from degree three. The
  remainder is exactly the weight multiplicity of
  $(12,-2,-3)$ at $s=7$ and zero at $s=8$. The corresponding
  rational pairing is $21$.

The [replay](certify.py) constructs both witnesses with
[the rational Taylor calculation](../../normal/five-witness.py).
For a highest weight $\lambda$ and a decreasing rearrangement
$(a,b,c)$ of the same total the multiplicity used is
$$
 \max(0,1+\min(\lambda_1,a+b-\lambda_3)
             -\max(\lambda_2,a+b-\lambda_2,a)).
$$
The [frame worker](frame.cpp) checks saturation at each
weight separately. This gives equality of the auxiliary ranks
in both characteristics.

## Subtracting the incoming directions

The degree-four leading types from [the five-input row](../one.md)
are $(9,0,-4),(10,-2,-3),(11,-2,-3),(12,-2,-3)$, one each.
For polynomial multiplicities take the coefficient of
$(10,10,9)$ after the two Pieri products with $L_p^*,L_q^*$.
The unrestricted frame counts use the weight formula above.
$$
\begin{array}{c|rrr}
s&5&6&7\\ \hline
\text{degree-four frame}&13&16&24\\
\text{degree-four polynomial}&13&10&4
\end{array}
$$
For the first action at weight five take rational preserving
representatives and dual cycles, with independent pairings
checked in each weight. The two wave terms on the same
output give a $10$ by $13$ matrix of rank five over the
rationals. This calculation in [the replay](certify.py)
uses exact fractions in the Taylor bracket, the frame action
and the row reductions. The corrected second action on its
eight-dimensional kernel is injective
modulo all sixteen first actions from weight six, which are
independent. The action on the twenty-four classes at weight
seven is injective. The latter injections are the joint tests in
[the five-input row](../one.md). Taking full boundaries gives
independent leading directions of dimensions $5,24,24$
in the unrestricted frame. Thus the subspaces with $F_6=0$
and $F_6=F_7=0$ already contain $48$ and $24$ independent
solutions, respectively. These lower bounds justify the
subtractions from the rational upper bounds.

For the eight corrected classes from weight five a polynomial
first correction exists. Indeed their first action is polynomial
and represents zero in the frame. Evaluation on independent
frames is injective on polynomial preserving cohomology by
[the frame argument](../../ten/two-waves.md#evaluation-in-a-frame).
A polynomial primitive therefore exists, and all choices
differ by a preserving cocycle. The joint injectivity above
holds for every such choice. The resulting bounds and
polynomial boundaries agree exactly.
$$
\begin{array}{c|r|r}
\text{first weight}&\text{upper bound}&\text{incoming}\\ \hline
6&53-48=5&5\\
7&42-24=18&8+10=18\\
8&4&4
\end{array}
$$
Subtract the indicated polynomial boundaries successively,
then remove any preserving boundary in the leading weight
using a polynomial primitive. This eliminates all three
weights in the polynomial complex.

## The last type at weight nine

For $(9,0,0)$ the only frame coefficient has $p=q=11$,
$U=e_3,V=e_2$. It is the highest vector of the active type.
Represent it by a highest cocycle using equivariant splitting
of the preserving complex. Evaluate $d_1$ at $p=10,q=11$
and $U=V=e_1$. Only the first frozen wave can contribute.
For the strict field $(x^1)^2\partial_3$ the action on this
wave is
$$
 -2\partial_{P_1}\big|_{U=e_3}.
$$
The derivative changes $V=e_1$ to $e_2$. Terms differentiating
an active field have zero coefficient since $V=e_1$.
Conversely, to change both polarizations the strict field
must have output component three and both powers of $x^1$.
The projected first action is therefore a nonzero multiple
of cup by the highest quadratic coordinate, with target
$(11,0,-1)$.

Let $S$ be the weight of the strict fields alone. Use the
quotient through $S=9$ on the source and through $S=10$ on
the target. The cup raises $S$ by one, so this is a map of
quotients. The only omitted source level is $S=10$ with
active label of order zero. Pieri permits just $(10,0,0)$
and $(9,1,0)$ on the strict part there. Their degree-five
strict cohomologies vanish by the two direct rank pairs
in [the transcript](check.log). Full source cohomology thus
injects into the quotient.

For the joint matrix of [the cup test](../one.md#a-cup-projection-at-the-last-labelled-wave)
the source and target columns, incoming ranks and joint rank give
$$
       (3971+8687)-(1863+3593)-7202=0 .
$$
All three rank lower bounds come from minors nonzero modulo
$1009$. The quotient cup is injective, so that last leading
class cannot be closed under the full differential.

## Replay

Run in this directory with Python 3.11 or later and a C++20
compiler. Generated workers and intermediate coefficient
files are temporary.

~~~sh
python3 -IBu certify.py | diff - check.log
~~~

The options `--only frame` and `--only cup` select either calculation.
