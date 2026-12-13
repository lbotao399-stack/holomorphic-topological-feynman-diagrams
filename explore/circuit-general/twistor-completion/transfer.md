# A smaller wheel for the original current form

## Five-loop statement

Fix one of the 555 original twistor graphs. Allow arbitrary balanced
rational holomorphic momenta at its bivalent vertices and distinguished
vertex, and zero momenta elsewhere. Count the minimum number of sourced
star eliminations in a reduction by series, parallel and star–triangle
moves, using this entire allowed support. The following spaces contain
the bare integral and **every finite word of original currents**, including
repeated edges. They also contain the coefficients as polynomials in the
independent source entries.

| Minimum sourced stars | Original graphs | Terminal graph using only polynomial moves | Period space over the rationals |
|---:|---:|---|---|
| 0 | 114 | Single edge | $1$ |
| 1 | 207 | Tetrahedron | $1,\zeta(3)$ |
| 2 | 172 | Four-spoke wheel | $1,\zeta(3),\zeta(5)$ |
| 3 | 62 | Five-spoke wheel | $1,\zeta(3),\zeta(5),\zeta(7)$ |

The number of graphs with a strictly smaller terminal graph than the
[series and parallel classification](../twistor-wheel-periods/README.md)
is $29+74+3+55=161$. In particular three five-spoke graphs admit
tetrahedral periods at **all** current orders. Arbitrary injections at
the unmarked trivalent vertices are outside this statement.

## Polynomial elimination before taking the determinant

Use the [atlas moves](../atlas/REPORT.md#11-moves-as-vertex-eliminations).
In a series elimination, write the two resistances as $aR,(1-a)R$.
The outgoing currents of the deleted vertex are
$(1-a)\lambda-Y$ and $a\lambda+Y$ with the new edge oriented from the
first neighbour to the second. Transfer $(1-a)\lambda,a\lambda$ to the
neighbours. For parallel edges of common orientation take the resistances
$T/w_i$, where the positive shares sum to one. The individual currents
are $w_iY$. At an unsourced trivalent vertex replace the star by the
triangle with resistances $R_{12},R_{13},R_{23}$. The resistance
on arm $i$ recovered by the inverse
map is
$$
 t_i=\frac{R_{ij}R_{ik}}{R_{12}+R_{13}+R_{23}},
 \qquad \{i,j,k\}=\{1,2,3\}.
$$
Its current out of the central vertex is $-Y_{ij}-Y_{ik}$ in directed
triangle currents. Indeed the reciprocal change of variables is
$R_{ij}=t_i+t_j+t_it_j/t_k$. These formulas follow by eliminating the
central potential in Kirchhoff's equations.

Each map is a smooth bijection on the positive cone, homogeneous in
the remaining resistances. Thus the original projective cone becomes
the product of the open share simplices and the terminal projective cone.
The orientation sign is constant and can be determined at any interior
point from the ordered change of variables. In particular the rational
arm formula introduces no denominator into the **currents**. The
original density form is, up to its [fixed sign](../../../code/htk/CONVENTIONS.md),
the wedge of the fifteen original chord-current differentials. Pull back
this wedge directly. Taking a second resistance Jacobian would count the
change of variables twice.

Let $m$ be the terminal edge count and $s=16-m$ the number of independent
shares. Denote all shares by $a$. Fix the last terminal resistance to
one, and write $u_j=\log R_j$ for $j<m$. For a terminal spanning tree
$\tau$ put $b_{\tau j}=1$ on omitted edges and zero elsewhere. Its
probability $p_\tau$ is its omitted-edge monomial divided by the sum
$U$ of all these monomials. Compute the terminal tree flow by the
tail-side source sum at each retained edge, with zero flow off the tree.
Reverse all moves on this flow. For the vector of original chord currents
this gives a polynomial $f_\tau(a)$ in the shares, linear in the sources.
The reverse maps are affine in the terminal currents and $\sum p_\tau=1$.
The [tree-current identity](../twistor-wheel-periods/README.md#original-current-jacobian)
therefore gives
$$
 y=\sum_\tau p_\tau f_\tau(a),\qquad
 \partial_{a_i}y=\sum_\tau p_\tau\partial_{a_i} f_\tau(a),\qquad
 \partial_{u_j}p_\tau=p_\tau\left(b_{\tau j}-\sum_\rho p_\rho b_{\rho j}\right).
$$
These identities hold also for any other original edge.

Expand the fifteen-row Jacobian along the $s$ share columns.
Each term in the share minor has $s$ factors $p_\tau$ times a polynomial.
For the complementary $m-1$ rows $I$ let $F$ have rows
$(1,f_{\tau,I})$ and $B$ have rows $(1,b_{\tau,1},\ldots,b_{\tau,m-1})$.
Subtracting the first row times each mean current from the other rows gives
$$
 \det(\partial_u y_I)=
 \det\!\left(F^{\mathsf T}\operatorname{diag}(p)B\right)
 =\sum_{|\mathcal S|=m}\det F_{\mathcal S}\det B_{\mathcal S}
        \prod_{\tau\in\mathcal S}p_\tau .
$$
For a single terminal edge the empty Jacobian equals one.
Each insertion contributes another probability times a polynomial.
Thus a word of length $r$ gives products of $m+s+r=16+r$
probabilities, with polynomial factors integrated by ordinary simplex
factorials. On each simplex the integral of the full barycentric monomial
of powers $d_1,\ldots,d_b$ equals
$\prod_j d_j!/(b-1+\sum_j d_j)!$.

## Termwise convergence and exact scope

On a terminal wheel let $h(A)$ denote the cycle rank of a nonempty
proper edge subset $A$. Each omitted-edge vector has sum at least
$h(A)$ on $A$. Nonzero $\det B_{\mathcal S}$ gives $m$ affinely
independent vectors in the hyperplane whose coordinate sum is the
loop number. The sum over $A$ is nonconstant on this hyperplane.
At least one of the $m$ vectors therefore exceeds the integer lower
bound. Writing $\alpha$ for the sum of all $16+r$ omitted-edge vectors,
$$
 \sum_{e\in A}\alpha_e\ge (16+r)h(A)+1 .
$$
This proves every strict convergence inequality, including positivity
on singleton edges. All remaining integrations are individually
convergent [integer wheel periods](../core-period-closure/README.md)
of pole $16+r$. This proves the table without any assumption about
arithmetic independence of zeta values. The argument applies to any
polynomial elimination ending in a wheel, with 16 replaced by the original
edge count. The identification of the wheel size with a minimum move
count here uses the specific finite census.

## Reproduction

Run **python routes.py** from this directory. The calculation finds the
minimum cost with the atlas closure shortcut disabled, then independently
searches for a zero-cost prefix ending on the indicated wheel or edge.
It replays each prefix on simple graphs and tracks source support at every
step. [All ordered prefixes](routes.json) are recorded in the original
vertex numbering. As a separate check, at a positive rational chart point
per graph the code sums all terminal trees and reverses the moves on
every dipole from an allowed vertex to the hub. It checks current balance
and reconstructs a consistent original potential around every cycle.
The sample points test the implementation. The polynomial and convergence
arguments above do not depend on sampling.

The [independent check](../../../notes/reviews/2026-12-13-routes.md)
also verifies that marking a vertex detects a genuinely nonzero linear
form on the balanced source space. It compares all 865,024 resistance
derivatives with the grounded Laplacian and checks every proper edge face.
