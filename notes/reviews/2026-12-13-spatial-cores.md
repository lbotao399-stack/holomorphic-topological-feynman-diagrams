# Six-loop core check and a degree bound independent of dimension

The [two-hub forest calculation](2026-12-13-source-support-weight.md)
passes. For its 76 common-source examples in each holomorphic
dimension $H\ge3$, some original current word has nonzero integral
at **every length from fourteen on**. For the 43 examples at
$H=2$ the same holds from eleven. These are sufficient lengths.
The proof does not imply nonzero bare integrals.

## A smaller determinant insertion

Consider any purely holomorphic circuit in the
[source conventions](../../explore/circuit-general/source-support/README.md),
with $n$ loops and real balanced sources. Suppose its volume is
nonzero at one positive resistance point. Set $m$ equal to the
number of distinct matrices $C_e C_e^{\mathsf T}$ for the
cycle columns $C_e$, and put $r=\min(n,H)$. I claim a nonzero
word exists at every length at least
$$
                 \min\{m-1,\ nr-r(r-1)/2\}.
$$

Stack a row of ones above the $nH$ volume rows and take the
determinant $P$. Expansion along that row gives
$$
 P=\sum_{e=0}^{nH}(-1)^e\det V_{\widehat e}
   =\Big(\sum_e t_e\Big)U^H D ,
$$
where $V$ has columns $C_e\otimes Y_e$, $D$ is the signed radial
density, $t_e$ are the resistances and $U$ is the metric
determinant. Indeed the signed cofactors are the entries of a
null vector. At full rank this is a multiple of the radial vector,
and at smaller rank all entries vanish. Thus the insertion has
positive integral, since $PD$ is nonnegative everywhere and
strictly positive on an open set. Absolute convergence follows
from strict subgraph inequalities and the uniform tree bounds
on currents.

On conserved currents write $Y=F+C^{\mathsf T}A$ with $F$ any
fixed routing. Each entry of $A$ is affine in the original
currents, by restriction to an invertible set of cycle columns.
Writing the lower entries in component order, split column $e$
of the augmented determinant as
$$
 \begin{pmatrix}0\\ C_e F_e^{\mathsf T}\end{pmatrix}
 +
 \begin{pmatrix}1\\ C_e C_e^{\mathsf T}A\end{pmatrix}.
$$
The lower blocks denote matrices read one column at a time.
Only $m$ distinct columns of the second kind are available.
If a multilinear summand uses $k$ such columns then $1\le k\le m$
or it vanishes. One contributes its top entry, leaving degree
$k-1$ in $A$. Also their lower entries belong to the image of
the symmetric matrices under $X\mapsto XA$. If $A$ has rank $s$
the kernel is the space of symmetric forms annihilating its
column space, of dimension $(n-s)(n-s+1)/2$. Thus this image
has dimension $ns-s(s-1)/2\le nr-r(r-1)/2$. This bounds the
degree independently a second way.

Consequently $P$ on the integration domain is a polynomial in
the original currents of degree at most the stated minimum.
At least one of its monomials must have nonzero integral.
Multiply by a nonzero fixed source entry expressed as the
signed sum of incident currents, raised to any required power,
to reach each greater length. For a subdivision of a simple
three-connected six-loop core on $V_0$ vertices,
$m\le V_0+5\le15$ since cycle columns agree up to sign along a
subdivision. At $H=2$ the second bound is eleven. Neither
argument needs an unsplit edge.

## Independent census

The [second enumeration](2026-12-13-spatial-cores.py) starts
from all cubic simple graphs on ten vertices. It recursively
deletes a vertex of maximum degree and then reattaches it in
every way giving the prescribed degree list, identifying
isomorphic graphs at each step. From there contract each edge
whose endpoints have no common neighbour. This generates every
smaller simple graph of minimum degree three at the same edge
surplus. Indeed a vertex of degree at least four can be split
into adjacent vertices, assigning two neighbours to one side
and all others to the second. This maintains simplicity and
minimum degree, and the new edge is contractible by the rule.
Connectivity tests are applied only after enumeration.

| Vertices | All classes | Three-connected | Planar cores | Forest test | Above width three in test |
|---:|---:|---:|---:|---:|---:|
| 5 | 1 | 1 | 0 | 0 | 0 |
| 6 | 5 | 4 | 2 | 3 | 1 |
| 7 | 18 | 14 | 8 | 10 | 4 |
| 8 | 35 | 24 | 11 | 13 | 5 |
| 9 | 28 | 19 | 8 | 3 | 0 |
| 10 | 21 | 14 | 5 | 1 | 0 |

The test searches cyclic orders at all vertices for an embedding
with Euler characteristic two. The resulting dual graphs agree
up to isomorphism. On either three-connected graph the two-hub
deletion leaves a tree exactly when it removes $|E|-|V|+3$
edges, since connectivity is automatic. For width, reachability
through subsets with a fixed bound on the live vertices succeeds
at the reported bound and fails one below for each graph.

I also solved the simultaneous divergence and loop voltage
equations in a lexicographic fundamental cycle basis. The signed
minor omits an unsplit edge. All 119 densities agree, and I
checked the augmented determinant and one further cotree lift for
each, using first-half fractions $1/7,\ldots,6/7$. The old source
components have equal currents along the new halves. For the new
component the compensating tree flow is independent of the
fractions, leaving the same Jacobian magnitude $\prod R_j/U$.
This establishes the inductive common-frame argument.

## Coverage

The two-hub path proof extends to forests because the child
integrations are independent at fixed parent coordinate.
The determinant shift acts on the entire incoming subtree before
any signed expansion. Products preserve radial parity, add lower
radial degrees and add the hyperlogarithm weight bounds. A tree of
$s$ vertices therefore costs at most $2(s-1)+1$ in weight.
The forest test covers ten cores beyond the width-three test.
All ten are nonplanar, and each requires branching. The union
covers 36 cores. The other forty fail the two tests and may admit
other reductions. The physical witnesses on all 76 and the
branching weight bound give distinct A3 coverage beyond the
spatial ladder evaluations. No separate credit is implied for
overlapping width-three, ladder or earlier individual core results.

~~~sh
python3 -B 2026-12-13-spatial-cores.py | cmp - 2026-12-13-spatial-cores.json
~~~
