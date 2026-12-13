# Two diamonds separated by any number of squares

Insert $s-2$ squares between the two sides of [418](../direct.md), with $s\ge2$.
There are $n=2s+2$ loops. The signed reduced density factors into a single
power of a product of determinants. Its bare integral is nonzero for even
$s$ and zero for odd $s$. For odd $s$ a **single current** already gives a
nonzero integral. The formulas below evaluate every first current.
A [two-vertex recursion](transfer.md) evaluates arbitrary products, including
repeated edges, with a bounded number of states at fixed insertion order.

These are individual geometric kernels in the
[incidence convention](../../../../../code/htk/CONVENTIONS.md), before
colour, assignment sums, heat factors or any change of source convention.
The six-loop case has a separate [physical calculation](../scalar.md).

## Arbitrary arms and sharp dimensions

The [nested calculation](arms.md) permits two end depths of odd sum.
[Splitting the two marks](split.md) at one or both ends can delay the
first nonzero word to length two. The [exact span](sharp.md) on a
chain of $s$ squares has dimension $s+1$ at every sufficiently large
fixed word length, even after fixing all the coordinate slots and the
balanced rational source assignment in a nonempty open set.
[Counting the graphs](count.md) exhibits a graph of period dimension
$L/2$ at each even loop order $L\ge6$. The [degree estimate](filtration.md)
proves that attaining this dimension on the specified graph requires
at least $(L-6)/4$ current factors.

[Independent original trees and signs](../../../../../notes/reviews/2026-12-13-diamond-chain.md) · [Independent position integrals and ranks](../../../../../notes/reviews/2026-12-13-chain-rank.md)

## Original graph and source factors

Label vertices in this order,
$$
 a_1,b_1,c_1,d_1,\ldots,a_s,b_s,c_s,d_s,L,R,X_0,X_1,X_2,X_3 .
$$
Use sources $p_0,p_1,p_2,p_3$ at the last four vertices, with sum zero.
Put $P=p_0+p_1$, $\delta=[p_0,p_1]$, $\epsilon=[p_2,p_3]$, where
brackets are determinants. The first nine edge lengths $t_0,\ldots,t_8$
are in the following order. Every pair denotes a directed edge.
$$
 a_1L,\ LR,\ LX_0,\ X_0 X_1,\ X_1R,\ Rb_1,
 \quad a_sX_2,\ X_2 X_3,\ X_3 b_s.
$$
Next list $s$ squares, each in order $ac,ad,bc,bd$, with lengths
$l_{i1},\ldots,l_{i4}$ and determinant $L_i=l_{i1}l_{i4}-l_{i2}l_{i3}$.
Finally list the $s-1$ pairs of links. The pair at $i$ joins $c_i,d_i$
to $a_{i+1},b_{i+1}$ in that order, except the final pair which joins
$c_{s-1},d_{s-1}$ to $c_s,d_s$. In particular the last square faces the
opposite way. The [edge constructor](chain.py) numbers vertices and edges
from zero.

Write $U$ for the spanning-tree complement polynomial of all $6s+7$ lengths.
The geometric density including the metric square root is
$$
 \boxed{\displaystyle
 \frac{(2s+1)!!}{2^{s+1}}
 (\delta\epsilon)^{s+1}
 \frac{\big(t_1t_3t_7\prod_{i=1}^s L_i\big)^s}{U^{s+7/2}}.}
$$
Here $(2s+1)!!$ is the product of odd integers from $1$ through $2s+1$.
[Proof with all signs](density.md) · [Checks](verify.py) · [Exact receipt](verified.json)

## Positive scalar evaluations

For this paragraph remove the common factor $(\delta\epsilon)^{s+1}$.
Use the positive projective measure, equivalently fix the sum of all
lengths to one and omit its final differential. Write $J(t)$ for the
displayed density with this factor removed. Let $b=t_2+t_3+t_4$.
The three scalar periods needed for the bare and first coefficients are
$$
 K=\int J,\qquad
 A=\int J\,\frac{b t_7\prod_i L_i}{U},\qquad
 B=\int J\,\frac{t_1 t_3\prod_i L_i}{U}.
$$
Only $K$ is needed for even $s$. It is strictly positive then. For odd
$s$, $K=0$ by swapping $a_s,b_s$ and $X_2,X_3$ in the lengths, while
$A,B$ are strictly positive. Indeed each nonzero integral here has an
even power of every $L_i$, with a positive integrand on an open set.
The [finite evaluation](transfer.md) proves absolute convergence and
returns rational coefficients of $\pi^{s+1+2j}$, $0\le j\le s$.

## Every first current

Write $D,W,V$ for the currents on the edges numbered $1,0,6$, respectively.
An overline means integration against $J$. Put
$u=(p_0-p_1)/2$, $v=(p_2-p_3)/2$.
For **odd** $s$ the complete initial data are
$$
 \overline D=-A v,\qquad
 \overline W=-\tfrac65 A v,\qquad
 \overline V=-B u.
$$
For **even** $s$, with $q=s+7/2$, they are
$$
 \overline D=K\frac{5(s+1)}{2(s+3)q}u,\qquad
 \overline W=-K\left(\frac P2+\frac{(s+1)(s+1/2)}{(s+3)q}u\right),
 \qquad
 \overline V=K\left(\frac P2-\frac{s+1}{q}v\right).
$$
All nine initial currents, before integration, have the list
$$
 W,\ D,\ W-D,\ W-D+p_0,\ W-D+P,\ W+P,
 \quad V,\ V+p_2,\ V-P .
$$
Integrate this list by linearity, multiplying constants by $K$.
At each link pair the two integrated currents both equal $KP/2$.
Swapping the two ends of the link simultaneously on its two incident
squares leaves $J$ invariant since two determinants change sign.
This also interchanges the two outgoing edges at each $a_i$ and at
each $b_i$ on the preceding square, or on the final square when the
last link is used. Consequently each integrated square list is
$$
 -\overline W_i/2,\quad -\overline W_i/2,\quad
 (\overline W_i+K P_i)/2,\quad (\overline W_i+K P_i)/2 ,
$$
where $P_i=P$ except $P_s=-P$, and
$\overline W_1=\overline W$, $\overline W_s=\overline V$,
$\overline W_i=-KP/2$ for $1<i<s$.
Restore $(\delta\epsilon)^{s+1}$ on every row.

### Reflection and the opposite-end responses

Each current is linear in $P,u,v$ at fixed lengths. Reflecting either
end changes the weight by $(-1)^s$ and reverses the appropriate end
currents. The left reflection exchanges $a_1,b_1$, $L,R$ and $X_0,X_1$.
It sends $(D,W)$ to $(-D,-W-P)$ and exchanges $p_0,p_1$.
The right reflection exchanges $a_s,b_s$ and $X_2,X_3$, sending $V$
to $P-V$ and exchanging $p_2,p_3$. Hence at odd $s$ only the responses
to the opposite antisymmetric input survive. At even $s$ the two
coefficients of $P$ are fixed as above, and the responses to the
opposite antisymmetric input vanish.

Use the cycle metric $M$ of the [density proof](density.md). Eliminating
each outer cycle $r_i$ of diagonal $R_i=\sum_j l_{ij}$ gives a tridiagonal
matrix on $D,W,Y_1,\ldots,Y_{s-1},V$, where $Y_i$ is the first link
current. The off-diagonal entries in order are
$$
 -b,\quad -L_1/R_1,\quad L_2/R_2,\ldots,L_s/R_s.
$$
In a single square the coupling of the local $W_i,Y_i$ is
$-l_{i4}+(l_{i2}+l_{i4})(l_{i3}+l_{i4})/R_i=-L_i/R_i$.
The internal $W_i$ and the last outgoing variable each have a minus
sign in global link coordinates. The determinant of this tridiagonal
matrix is $U/\prod_i R_i$. Expanding its two corner minors therefore
gives
$$
 (M^{-1})_{D,V}=(-1)^{s+1}b\prod_i L_i/U,\quad
 (M^{-1})_{W,V}=(-1)^{s+1}(t_1+b)\prod_i L_i/U .
$$
In the voltage equations $v$ forces $-t_7 v$ at $V$ and $u$ forces
$t_3 u,-t_3 u$ at $D,W$. This proves the odd formulas except for
the ratio $6/5$. The weight for the response of $D$ to $v$ has parallel
indices $s+1,s+4$ at denominator power $s+9/2$ after merging the path
of total $b$. Replacing $b$ by $t_1$ gives $s+2,s+3$.
The [parallel beta factors](transfer.md) are respectively $5\pi/16$
and $\pi/16$, and their merged index is the same. Their sum supplies
the claimed ratio.

### The same-end responses for even s

Let $z=b/(t_1+b)$, $r=t_1 b/(t_1+b)$, $m=t_0+r+t_5$ and
$h=t_6+t_7+t_8$. The three-edge simplex, parallel beta integral and
left leads give independent fractions $t_3/b$, $z$, $r/m$, $t_7/h$
of respective means
$$
 \frac{s+1}{s+3},\qquad\frac56,\qquad
 \frac{s+1/2}{s+5/2},\qquad\frac{s+1}{s+3}.
$$
These means use the unshifted weight $J/K$. Eliminating $D$
leaves only $m,h$ in the metric of the two central paths.
If $G=U/(t_1+b)$, then $(M^{-1})_{W,W}=\partial_m\log G$ and
$(M^{-1})_{V,V}=\partial_h\log G$. Their products with $m,h$ have
means $(s+5/2)/q,(s+3)/q$ respectively by integrating one length
at fixed other lengths. Indeed $G$ is affine with positive coefficients
in either variable. For index $a$ the endpoint terms of
$t^a/G^q$ vanish since $0<a<q$.
The voltage equations give the coefficients of $u$ in $W,D$ and
of $v$ in $V$ respectively as
$$
 -\frac{t_3}{b}r\partial_m\log G,\qquad
 \frac{t_3}{b}z(1-r\partial_m\log G),\qquad
 -t_7\partial_h\log G .
$$
Taking the stated means proves the remaining formulas.

## Replay

Run here with Python 3 and python-flint.

~~~sh
python3 -B verify.py > /tmp/chain-verified.json
cmp /tmp/chain-verified.json verified.json
~~~

The replay checks the ordered cycle determinant, simultaneous metric
directions, signed Jacobian and all three independent source coefficients
of every edge at fixed positive lengths for $s=2$ through $8$. It compares
the integrated formulas with the tree transfer on every edge for
$s=2,3,4$ and on $D,W,V$ at $s=5,6,7,8$. It also checks a two-current
incidence equation including a repeated edge at $s=2$ and the bare
coefficient from the independent order-six reduction.
