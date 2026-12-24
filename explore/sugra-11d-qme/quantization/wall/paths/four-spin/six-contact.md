# Six spinors of the ninth insertion in two successive contacts

Use the [simultaneous representative](matching.md) of the ninth insertion. Write $C,Y$ for its four- and six-spinor coefficients and $d_S$ for the abelian-spinor differential including transport. Thus $d_SY=-\beta C$ on the actual coefficients, where $\beta$ replaces a skew field by $Q=[\Psi,\Psi]/2$. Write $G$ for the four-to-two hexagon and $R$ for the six-to-four hexagon, both with all Hessian placements. These are the only first derivatives reducing the spin count. The results below hold through seven vectors. For the tree-free assertions about $R,G$ the same proof applies at the [ordinary eighth row](matching.md#separating-the-eighth-row), before any replacement of $C$ by a paired residue.

There is a formal paired lift $U$ of $R(Y)$ such that
$$
 \operatorname{ev} U=R(Y),\qquad G U=0,\qquad G d_S U=0 .
$$
For the ordinary contraction $V=R(\beta C)$ on the explicit marks one has
$$
 d_S V=0,\qquad G V=0,\qquad
 d_S U-V\in\ker\operatorname{ev}\cap\ker G.
$$
Here $G$ on a paired lift uses the full Dirac trace in its contracted pair, and on the ordinary pairing expressions uses the scalar trace of dimension $128$ on each closed spin component, keeping all crossings. For the difference use the direct sum of these two presentations, with evaluation and contraction extended by linearity. The displayed zero equations are formal, before any cutoff of the remaining Clifford degree. In particular the pure hexagon following either zero vanishes as well. These conclusions do not identify $d_SU$ and $V$ as uncontracted formal four-spinor coefficients.

## The paired lift

A six-spinor insertion cannot supply a two-spinor output of the second derivative directly. In the [all-open theta](../second-contact.md#which-graphs-can-consume-spinors) the internal valence at the mark is at most three. A mixed one-loop graph has no open spin cycle. In an open forest with a single six-spinor mark each spin branch at that mark requires a further external spinor, by even valence away from the mark. A tree gives the same exclusion.

For the two successive hexagons extend the actual six-spinor coefficient by reflection to six negative spinors, and by zero on all mixed chiralities. Group the six slots into three pairs. Lift by the orthogonal invariant theorem on the skew labels and the three groups of Clifford ends, projecting to even degree on each pair, skew transpose with momentum exchange within each pair and symmetry under pair exchange. These choices preserve evaluation by the [four-slot argument](jacobi.md#an-arbitrary-four-spinor-input). Take the first pair as the two internal flags of the first hexagon with the original Hessian multiplicity and the full Dirac trace. This defines $U$ retaining the other two as paired slots. All-positive external spinors force the two contracted flags to be positive as well.

In $G U$ interchange the first two pairs and their two sets of five unmarked inputs. The pair exchange on the original vertex is even, the input exchange has sign $(-1)^{5\cdot5}=-1$. The two traces have the same dimension and the two integration simplexes are interchanged. In fact each pair receives the two [simplex currents](../oriented.md#the-simplex-identity) for its own five insertions. Their sum is fixed by these insertions alone. Before using momentum conservation no momentum in the other set enters either current. Every derivative at the mark is therefore exchanged with its original argument. This proves $G U=0$ with all multiplicities. Since $d_S G+Gd_S=0$ on such lifts, also $Gd_SU=0$. The anticommutation with either contraction follows from the two adjacent faces of the oriented simplex applied to the contracted flags, with the remaining slots as spectators. On evaluation it gives
$$
                 \operatorname{ev}(d_SU)= -R(d_SY)=R(\beta C).
$$

## The source before evaluation

In the [free terms](six-free.md) and [metric completions](all-source.md#the-input-after-metric-completion), the spinor dependence of $C$ is through $Q$, the spin metric two-form and derivatives of their products. Under $d_S\beta+\beta d_S$ the only possible failure of Jacobi is the variation of $\Psi$ by $[Q,\Psi]$, up to the common convention sign. Indeed on a skew argument the two terms cancel by equivariance of $Q$, and transport anticommutes with $\beta$ by naturality. This calculation holds also in the large orthogonal dimensions used for [formal specialization](../spin-contact.md#why-the-identity-is-formal). The variation of $Q$ is $[Q,Q]=0$ since $Q$ is even. For the spin metric the common skew action cancels by invariance. The remaining term, up to the common scalar, is
$$
      \langle[\partial Q,\Psi]\wedge\partial\Psi\rangle
                         =\langle\partial Q\wedge\partial Q\rangle=0
$$
by the metric bracket and symmetry of the pairing on even coefficients. The variation commutes with every full derivative. Thus the free equation $d_S C=-\beta Z$ and $\beta^2=0$ imply $d_S(\beta C)=0$ before applying any spinor Jacobi identity. The square of $\beta$ is a derivation and vanishes on the generators.

Use the ordinary pairings of all six flags of $\beta C$, including the newly varied pair. Each spin pair is a metric or one Lie action. Contracting a complete pair by $R$ closes a trace of at most six actions, so no chiral volume is lost. A crossing is an open Clifford product. This gives the actual evaluation of $V$ and $d_SV=-R d_S(\beta C)=0$. The latter identity can also be checked in large dimension with arbitrary inserted spin tensors, then specialized on formal pairings. The prior zero on the marked expressions uses only equivariance, metric invariance and the free coefficient equations.

Now interchange the two contracted pairs of flags in $G V$, summing over the original Hessian choices. It exchanges two sets of five odd arguments as before. If the two paths belong to the same spin component, the product in that component is unchanged by cyclic permutation or transposition, with the original within-pair transpose signs. The scalar trace is used once for this component. Any untouched ends remain on their original open path. This proves the second exchange cancellation, without a Fierz identity relating different pairings in formal dimension.

## The order-zero Jacobi Hessian on two spinors

In the derivative identity at relative order two the Hessian on the order-zero defect has a four-spinor Jacobi vertex. Its contribution to the two-spinor output vanishes modulo $m-l\ge7$, where $2m$ is Clifford exterior degree and $l$ is relative spinor order. This concerns the order-zero defect only.

The mixed forest and tree exclusions above apply also to the four-spinor vertex. In the all-open theta consider its two possible internal valences.

* At valence two both external spinors are at this vertex. It has no derivatives. Thus $l=0$ after transferring derivatives off the whole product. The two contracted slots select the skew part of the returning spin matrix. Grades $2,6,10$ give zero by the [plane contraction](jacobi.md#contraction-with-the-jacobi-tensor) and every higher skew grade is discarded.
* At valence three the Jacobi vertex is one endpoint of the theta. One spinor is external there. If the other external spinor is on an arm, that arm changes from spin to skew. The other two arms are spin throughout, joined at the far endpoint. If the other external spinor is at the far endpoint, all three arms are spin and two of them are joined in each ordinary pairing there.

In the first case at valence three, an ordinary endpoint joins the two arms by one Lie action. If a second mark lies inside the joined arms, it is a two-spinor mark with one Lie action on a whole bracket pair or a metric with at most one relative derivative. In the latter case use $r\wedge r'=(r+r')\wedge r'$. All higher derivatives concern the sum. A mark on the changing arm is independent of the redistribution of the joined arms. If the far endpoint itself is marked, its two internal spinors likewise give one Lie action or a metric with at most one relative derivative, with the third skew argument held fixed. In the second case the far endpoint is the four-spinor mark. Its joined pair again costs at most one action or one relative derivative. This uses the ordinary pairings on that mark, with all derivatives on whole products retained.

By the [parallel-path calculation](four-arms.md#the-relative-action) the intervening matrix on the two joined arms therefore costs at most $4+1+1=6$ Lie actions. The result there before tracing applies to open matrix entries by testing the trace with an arbitrary endpoint matrix. The third arm is fixed throughout. The skew grades are consequently among $2,6,10$ and all vanish by the plane contraction. This case needs no bound on the derivatives of the external pair.

Run `python3 -IB six-contact.py | cmp - six-contact.log` for the exchange, determinant orientation and valence checks. The [plane calculation](jacobi.py) and the [parallel determinant](four-arms.py) are separate checks.
