# A one-handle quantum product outside the unmarked range

The [exterior-degree obstruction](README.md) has a three-slot test
as well. We calculate a family of charged *products* directly in
the cyclic D3 algebra. The order-four test is nonzero on the
one-handle topology with one empty color rim. An unmarked cyclic
three-point calculation on the punctured fivefold would give zero.

We use the [brane action and residue](../../annular-ward/README.md#1-the-insertion-and-its-classical-companion)
and the [heat prescription](../../../../sources/LLC_main.tex#L1798).
Let $g$ be the gauge coupling and $h$ the genus. Use Hermitian
generators with $[t_A,t_B]=\mathrm i C_{ABD}t_D$ and
$\operatorname{Tr}(t_A t_B)=\tau\delta_{AB}$, $\tau=1/2$.
The test is on cochains. No claim that the second input represents
a protected class is needed or made.

## Central pair and the extremal coefficient

For $m\ge1$ take the traceless inputs
$$
 \operatorname{Tr}((\gamma^1)^m\gamma^2)
 \quad\star\quad
 \operatorname{Tr}((\beta_1)^m\gamma^3).
$$
At order $\hbar^m$ take the monomials with
$$
 Y=(\partial_{+\dot-})^m\gamma^2,\qquad
 Z=\gamma^3,\qquad p=\partial_{+\dot+}c,
$$
one $Y$, one $Z$ and $m$ copies of the odd matrix $p$.
For $m=4$ the part with a single nonempty trace is exactly
$$
 -\frac{N g^4\tau^4}{30(32\pi^2)^4}
 \left[\operatorname{Tr}(YpZp^3)+\operatorname{Tr}(Yp^3 Zp)\right].
 \tag{1}
$$
The two terms can be tested separately for every $N\ge6$.

The product has a geometric mark. Keep the central generator
$t_0=\sqrt{\tau/N}\,1$ on the matrix D3 brane and use
$\gamma^{1,0}$ on the first input, $-\beta_1^0$ on the second
as the two additional letters, placed after the first word and
before the second respectively. The center cannot occur at a
cubic interaction since it has zero bracket. Its free inverse
pair on these signed letters is $+1$ by the kinetic trace.
Keep the coefficient with no central fields remaining.
It has exactly one central edge. In the tree term the left odd
derivative crosses the first input, canceled by the bracket sign,
so this edge yields multiplication with unit coefficient.
The heat kernel on that edge is the same as on every other
color. Thus the product in the
[marked convention](../../../../sources/LLC_main.tex#L2813)
can be implemented on the full matrix brane, even if the
external words are restricted to its traceless sector. This
prescribes a mark. It does not derive one from an unmarked
closed-string functional.

## Which vertices contribute

At order $m$ there are $m$ cubic vertices and $2m$ physical
edges besides the central edge. This follows from degree in
the two barred coordinates, or by counting $\hbar$ with one
inverse power per interaction and the single bracket contraction
at order zero. No other edge between the inputs is possible.
Two parallel barred lines have proportional angular one-forms
and a heat two-form wedged with either one-form also vanishes.
Tadpoles vanish by the color bracket.

Delete the inputs. The remaining graph is a forest since the
odd diagonal kernels on an internal cycle multiply to zero.
In each component the odd coordinates coincide. Using the
[superfield derivative](../../../../sources/LLC_main.tex#L4790),
the three scalar derivatives $\gamma^1,\gamma^2,\gamma^3$
supply $-\theta_2\theta_3,-\theta_3\theta_1,-\theta_1\theta_2$,
respectively, and the $\beta_1$ derivative supplies $-\theta_1$.
Thus each component has at most two spokes. If there are $s$
components there are $m-s$ internal edges and $m+s$ spokes, so
$m+s\le2s$ forces $s=m$. The only possible pair is
$\gamma^1,\beta_1$. Every ordinary vertex is joined to both
inputs and leaves the ghost. This is the only labeled topology.
The symmetry divisor is $m!$.

## All cut orientations and the heat integral

Write $A,B$ for the first and second input locations, with $B$
fixed at the origin. Order the edges in pairs $(j,A),(j,B)$
for $1\le j\le m$, then $(A,B)$. Use holomorphic wave momenta
$P_j$ at the ordinary vertices and $P_A$ at the first input.
Take physical derivatives by replacing a momentum with
$-\partial_{+\dot a}/2$ in its component. In the
[current formula](../../../../sources/LLC_main.tex#L3024)
the measure including the spatial sign is
$$
 \frac{(-1)^m}{(8\pi^2)^m}\bigwedge_{j=1}^m(-d^2y_j),
 \qquad d^2 y=dy_{+\dot+}\wedge dy_{+\dot-}.
$$
The $A$ spokes are the free chords. Their orientation may be
reversed in $d^2 y_j$.

For the two times $t_{jA},t_{jB}$ put
$R_j=t_{jA}+t_{jB}$ and $r_j=t_{jB}/R_j$. Let $R_0$ be the
central time. Set $a_j=R_j^{-1}/\sum_{i=0}^m R_i^{-1}$,
including $a_0=1-\sum_{i>0}a_i$. The projective positive domain
is the product of the unit cube in $r$ and the open simplex in
$a_1,\ldots,a_m$. Kirchhoff's equations give currents out of $A$
$$
 L=P_A+\sum_i r_iP_i,\qquad y_j=a_j L-r_jP_j .
$$
Indeed the other current along the path is $y_j+P_j$, and
$R_jy_j+t_{jB}P_j$ is the common voltage drop. The current out
through the direct edge is $a_0 L$.

In coordinates ordered $(a_1,r_1,\ldots,a_m,r_m)$ the Jacobian
of the currents is
$$
 a_0\prod_{j=1}^m [P_j,L],
 \qquad [P,L]=P_{+\dot+}L_{+\dot-}-P_{+\dot-}L_{+\dot+}.
$$
In each pair of rows first take the $da_j$ direction $L$.
The other entries are $(a_j-\delta_{jk})P_k$ in direction
$dr_k$. Taking the two-dimensional determinants leaves
$\det(1-a\mathbf 1^{\mathsf T})=a_0$.
The time orientation relative to the displayed chart is
$(-1)^m$. In the section $R_0=1$ with the mark last,
$dt_{jA}\wedge dt_{jB}=R_j dR_j\wedge dr_j$ and
$R_j=a_0/a_j$. The derivative of this last map is the negative
of a positive diagonal plus a negative rank-one term, with sign
$(-1)^m$ by the determinant lemma. The cut signs
$(-1)^{h-1}$ at the $h$-th time correspond to contraction of
the ordered time volume by the positive radial field. Therefore
all cuts induce this same projective orientation. Each ray with
a unique smallest time meets exactly one cut. The ties have zero
measure and removing the upper cutoff is legitimate since the
chart density is polynomial on a bounded domain.

For the coefficient in question the $m$ factors take $P_{j,+\dot+}$
and $P_{A,+\dot-}$, once in each determinant. No ordinary
momentum can supply a minus component. The ratio cube has volume one
and the simplex gives
$$
 \int a_0\,d^m a=\frac1{m!}-\frac m{(m+1)!}=\frac1{(m+1)!}.
$$
The two minus signs per chord in the spatial measure cancel.
After conversion of the $2m$ wave momenta the spatial coefficient is
$(-1)^m/((m+1)!(32\pi^2)^m)$.

## Ordered odd derivatives and trace contractions

The cubic term with the displayed letter order is
$g C_{Dij}c^D\beta_1^i(\gamma^1)^j$.
In the cubic supertrace the product
$(\mathrm i g c^D)(-\theta_2\theta_3\beta_1^i)(\theta_1(\gamma^1)^j)$
moves the odd variables to the left with total sign $+1$.
The factor $\mathrm i$ and the six permutations divided by $3!$
give the stated coefficient.

Fix vertex numbers by the order of the $\beta_1$ letters at $B$.
Apply the [left derivatives](../../../../sources/LLC_main.tex#L1565)
from the last edge toward the first. At step $j$ the derivative
hitting the $j$-th $\beta_1$ at $B$ crosses $j-1$ earlier such
letters and $m-j$ remaining ghosts from later vertices. The
ordered pairs at earlier vertices are even. The derivative hitting
the $\beta_1$ at the cubic crosses its own ghost. The two kinetic
minus signs cancel. The resulting sign for all steps is
$(-1)^{m^2}=(-1)^m$, canceling the spatial sign. Reordering the
assignment at $B$ multiplies by its permutation sign and permutes
the odd ghosts by the same permutation. This cancels the symmetry
divisor after summing all assignments.

Write $D_j$ for the generator multiplying the $j$-th odd ghost
coefficient, keeping those coefficients outside the traces in
their original order. The first trace can use the $m$ vertices
in any permutation $\sigma$. Since
$\sum_i C_{Dij}t_i=[t_j,t_D]/\mathrm i$, its color factor
against the second trace is obtained from
$$
 \sum_{\sigma\in S_m}\sum_{j_1,\ldots,j_m}
 \operatorname{Tr}\left(
   \prod_{v=1}^m [t_{j_{\sigma(v)}},D_{\sigma(v)}]\ Y
 \right)\operatorname{Tr}(t_{j_1}\cdots t_{j_m} Z).
 \tag{2}
$$
The full prefactor of (2) is
$(g/\mathrm i)^m/((m+1)!(32\pi^2)^m)$.
One may include the central generator in summing the $j$'s
because each occurs inside a commutator.

For each term of (2), remove the two copies of each $t_j$ using
$\sum_j (t_j)_{ab}(t_j)_{cd}=\tau\delta_{ad}\delta_{bc}$.
Two different traces join at that label. A single trace splits
there. Each operation gives $\tau$. Each empty trace gives $N$.
For a single nonempty trace start its word with $Y$ and take
the sign of the permutation of the $D$'s in the word, since
their ghost coefficients were kept in the original order.
Thus its coefficient is
$$
 \frac{(g\tau/\mathrm i)^m}{(m+1)!(32\pi^2)^m}
 \sum_{b,k} N^b c_{mbk}\operatorname{Tr}(Yp^kZp^{m-k}).
 \tag{3}
$$
Here $b$ counts empty traces, $k$ counts ghosts between $Y$ and
$Z$, and the integers $c_{mbk}$ are the signed counts just
described. This finite rule applies in every order.

The physical ribbon graph has $m+2$ vertices and $2m$ edges.
The auxiliary edge is a scalar contraction and carries no matrix
strands. For a single output trace the number of rims is $b+1$,
so the genus $h$ satisfies $2h+b=m-1$.
An empty rim needs at least one bare gap between consecutive
$t$'s of the first trace. In the commutator expansion such a
gap requires the first block to end with its $t$ and the next
to begin with its $t$. These pairs of blocks are disjoint, and
the gap containing $Y$ is unavailable. Hence $2b\le m$.
In particular a one-handle contribution to (3) requires
$3\le m\le6$. The complete one-handle table, ordered by
$k=0,\ldots,m$, is

| $m$ | $b$ | $c_{mbk}$ |
|---:|---:|:---|
| 3 | 0 | $-3,3,-3,3$ |
| 4 | 1 | $0,-4,0,-4,0$ |
| 5 | 2 | $1,-1,1,-1,1,-1$ |
| 6 | 3 | $0,1,0,1,0,1,0$ |

No planar term occurs for $m\ge3$ by the same gap count.
At $m=4$ the one-handle row is therefore the whole single-trace
answer and gives (1).

To test each entry for $N\ge m+2$, take the matrix units of a
directed $(m+2)$-cycle in the written order of the word. Use
the first unit for $Y$, the $(k+2)$-nd for $Z$ and put
independent odd variables on the remaining units in $p$.
Extract their ordered product. No proper nonempty subsequence
can close, so all multi-traces with two or more nonempty traces
vanish, and only the chosen cyclic order has trace one. This
also avoids any use of independence of trace words at small rank.

## Consequence for an unmarked dictionary

If the two inputs and the dual test of one output trace are three
physical slots of an unmarked homogeneous cyclic amplitude, with
the same genus and one flux per empty rim, then
$M=3$ and $n=2h+b=m-1$ in the [unmarked bound](README.md).
Every $m\ge4$ term must vanish there. Formula (1) and the next
two one-handle rows violate that prediction. The mismatch holds
for the cochain operation with these slot and topology identifications.
A nonlinear change of observables, an independent composite mark,
or a homotopy on closed classes is beyond this test.

## Replay

[Exact program](product.py) · [Results](product.json)

~~~sh
python -B product.py | cmp - product.json
~~~

The program checks the odd signs on all assignments, all cut
orientations at rational times and both Jacobians, then sums the
oriented color terms through $m=6$. It also evaluates (2) for
$m=4$ directly with matrix units at $N=6,7,9$, without using
trace joining. If the second trace ends with $Z=E_{ab}$, its
preceding dual matrix units form a path from $b$ to $a$.
Summing over all intermediate indices and orderings gives
$(0,-4N,0,-4N,0)$ after dividing by $\tau^4$.
