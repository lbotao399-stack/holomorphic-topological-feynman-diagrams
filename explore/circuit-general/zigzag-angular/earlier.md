# Earlier cores and the complete graph count on \(\mathbb C^2\)

Take strictly convergent projective scalar periods with positive integer
indices at any integer level \(q\), in the normalization of
[the three-star theorem](../three-stars/periods.md). For every admissible
graph through five loops the periods belong to the rational span of
\(1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)\).
The same bound holds for every finite word of original holomorphic
currents at balanced rational sources. The five
[historical zigzag kernels](../../../notes/reviews/2026-12-13-zigzag.md)
span this entire space. By [current conservation](README.md#sharpness-of-the-zigzag-span)
they still span it for any fixed ordered list of holomorphic indices
when the inserted edges vary. The argument applies to the earlier cores
below and uses the linked proofs for the other rows.

## Exhaustive count

The [check](earlier.py) goes through every labelled simple graph on
\(v=3,\ldots,7\) vertices with \(2v-3\) edges. The admissibility
condition is at most \(2s-3\) edges on each set of \(s\ge2\) vertices.
It excludes parallel edges, and on a simple graph only \(4\le s<v\)
need checking. The labelled counts are respectively **1, 6, 100, 3,355,
190,491**. Every graph returned by the
[original enumerator](../atlas/graphs_enum.py) is biconnected and
passes the test. They are pairwise nonisomorphic at each size. Summing
\(v!\) divided by the order of each automorphism group reproduces the
labelled counts, which proves completeness. The zero-loop single edge
has no projective variable and gives only rational coefficients.

Reduce by series and parallel moves until a banana or a simple graph
of minimum degree three remains. The [receipt](earlier.json) lists
every index in the original order. This is a classification of the
graphs before any sources are fixed. In particular all six zigzag cases
occur, including graph 50 with [zero density at its historical source](../fiveloop/source_rank/README.md).

| Scalar core | 1 loop | 2 loops | 3 loops | 4 loops | 5 loops | Argument |
|---|---:|---:|---:|---:|---:|---|
| Series-parallel | 1 | 1 | 2 | 5 | 12 | Here |
| \(K_4\) | 0 | 0 | 1 | 4 | 20 | Here |
| Four-spoke wheel | 0 | 0 | 0 | 2 | 13 | Here |
| Triangular prism | 0 | 0 | 0 | 1 | 2 | Here |
| \(K_{3,3}\) | 0 | 0 | 0 | 1 | 1 | Here |
| \(K_5\) minus one edge | 0 | 0 | 0 | 0 | 5 | Here |
| Five-spoke wheel | 0 | 0 | 0 | 0 | 2 | Here |
| \(K_4\oplus K_4\) | 0 | 0 | 0 | 0 | 2 | Here |
| V7_1 | 0 | 0 | 0 | 0 | 1 | Here |
| \(K_{3,3}\) plus one edge | 0 | 0 | 0 | 0 | 3 | [Three stars](../three-stars/periods.md) |
| Zigzag | 0 | 0 | 0 | 0 | 6 | [Path and triangle](spectrum.md) |
| V7_0, V7_2 | 0 | 0 | 0 | 0 | 2 | [Planar duals](dual.md) |
| V7_3 | 0 | 0 | 0 | 0 | 1 | [Path and two triangles](higher.md) |
| **Total** | **1** | **1** | **3** | **13** | **70** | |

For V7_3 the [diagonal reduction](diagonal.md) alone gives weight at
most nine. The [degree and symmetry argument](higher.md) eliminates
weights eight and nine for the full scalar family. The conclusion for
that row uses this additional step.

## Original currents, series and parallel reductions

For an \(n\)-loop original graph with \(N=2n+1\) edges, use the
[tree expansion of the full Jacobian](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)
at holomorphic dimension two. Before eliminating a single edge, insert
all \(m\) original currents by their tree averages. Each scalar summand
has \(q=N+m\). Its exponent vector is the sum of \(N+m\) indicator
vectors of tree complements. Every tree omits at least the cycle rank
of each edge subset. The first \(N\) indicators are affinely independent
when their determinant is nonzero. A proper nonempty subset sum is
nonconstant on the hyperplane of indicators of total \(n\), so its
minimum cannot occur on all \(N\) of them. Thus the sum of the exponents
on every nonempty proper subset exceeds \(q\) times its cycle rank.
The strict inequalities give absolute convergence term by term. The
coefficients are rational polynomials in the balanced source entries,
including injections at vertices later eliminated. This applies at
each finite order, including repeated insertions and the empty word.

Series powers \(a,b\) combine to \(a+b\) with factor
\(\Gamma(a)\Gamma(b)/\Gamma(a+b)\). Parallel powers combine to
\(a+b-q\) with factor
\(\Gamma(q-a)\Gamma(q-b)/\Gamma(2q-a-b)\). Stop at the last banana
where the value is \(\prod_e\Gamma(q-\alpha_e)/\Gamma(q)\).
The [positive changes of variables](../twistor-wheel-periods/README.md#from-the-marked-graph-to-wheel-residues)
preserve convergence. At each nonterminal step the strictly convergent
powers remain positive integers. The factors are rational.

The [wheel upper bound](../period-theorem-audit/README.md) applies at
every convergent integer level. Three spokes give \(K_4\) and allow
only \(1,\zeta(3)\). Four spokes add \(\zeta(5)\) and five add
\(\zeta(7)\). The level-two unit controls give \(6\zeta(3)\),
\(20\zeta(5)\), \(70\zeta(7)\) in order.

## Two and three independent stars

The [existing three-loop cut reduction](../k5-boundary/four_dimensions.md#the-four-loop-cores-and-sharpness)
already puts the prism and \(K_{3,3}\) in the smaller rational span of
\(1,\zeta(3),\zeta(5)\) at every convergent integer level. It also
covers \(K_5\) minus one edge by the duality below. Here is a direct
integration giving the bound needed here without propagator cuts.

On any remaining core, strict convergence at the complement of a single
edge gives \(\alpha_e<q\). In the
[position formula](../three-stars/triangles.md) use
\(\beta_e=q-\alpha_e\), measure \(d^{2q}x/\pi^q\) at every integrated
point and prefactor \(\prod_e\Gamma(\beta_e)/\Gamma(q)\). Two chosen
vertices are fixed at zero and a unit vector. The scale fixing works
whether or not there is an edge between them. Choose the third hub at
the variable point \(z\), and write \(b=\bar z\) after angular
integration. Each star uses three positive powers below \(q\) of sum
strictly greater than \(q\), by convergence of the leaf integral at
infinity. The [triangle recurrence](../three-stars/star.py) therefore
applies.

For \(K_5\) minus one edge, use the three degree-four vertices as
hubs. The two degree-three vertices are independent stars. Write
\(A=zb,\ B=(1-z)(1-b)\). The direct hub triangle contributes
\(A^{-\beta_{02}}B^{-\beta_{12}}\) with hubs numbered \(0,1,2\).
The fixed unit edge retains its gamma factor. The product of the two
stars has weight at most four. The direct powers are regular on the
open diagonal. In the [shifted-dilogarithm test](../three-stars/periods.md)
the linear term has pole order at most \(2q-3\) before the angular
zero of order \(2q-2\). Thus no simple diagonal pole with one odd
factor survives, and a product of two stars cannot give three odd
factors. Reflection removes the even terms. Rational integration by
parts and one ordinary word primitive give endpoint weight at most
five. The resulting labels are \(1,\zeta(3),\zeta(5)\).

The prism is the planar dual. The three rectangular faces become the
hubs and the two triangular faces become the leaves. The check matches
all 75 primal tree complements with the dual spanning trees in the same
edge order. Thus \(U_G(t)=(\prod_e t_e)U_{G^*}(1/t)\), where \(U\)
is the sum of tree-complement monomials. Inverting the projective
resistances changes each index to \(q-\alpha_e\) without a prefactor.
The two-star calculation applies, with the original prism indices as
position powers.

For \(K_{3,3}\) choose one whole part as the hubs. This is precisely
the [three-star calculation](../three-stars/periods.md) with no direct
unit edge and no gamma factor for that edge. No zero index is introduced.
The convergence, shifted residue and polynomial cubic arguments only
use the three actual stars and the angular measure. The cubic coefficient
has no denominator away from \(z=b\). The tangential derivative thus
eliminates the final odd pole without leaving an ordinary cubic pair.
This direct argument gives the sufficient bound
\(1,\zeta(3),\zeta(5),\zeta(3)^2\). The cut reduction removes
\(\zeta(3)^2\) as well.

## Two tetrahedron pieces

Use the [skeleton labels](../fiveloop/skel5.json). In both graphs a
first piece has terminals \(0,5\) and internal vertices \(1,2\). A
second has internal vertices \(3,4\), with terminals \(0,5\) for
\(K_4\oplus K_4\) and \(0,6\) for V7_1. Each piece contains all
tetrahedron edges except its terminal edge. V7_1 has the additional
link \(56\).

For each piece \(j=1,2\), put
\(s_j=\sum_{e\text{ in }j}\beta_e-2q=3q-\sum_{e\text{ in }j}\alpha_e\).
The strict inequality on its five edges gives \(s_j<q\) since the
cycle rank is two. The two \(s_j\) sum to \(q\) for the shared-terminal
graph, and to \(q+\alpha_{56}\) for V7_1. Hence both are positive.
At squared terminal distance \(R\), integrating the two internal points
gives \(R^{-s_j}\) times the integral at unit distance. The latter is
finite by positivity, scaling and convergence of the initial graph.
Complete each piece to a tetrahedron with the missing terminal edge of
Schwinger power \(s_j\), and denote its scalar period by \(P_j\).
Multiplication of the unit-distance integral by
\(\Gamma(q-s_j)\prod_{e\text{ in }j}\Gamma(\beta_e)/\Gamma(q)\)
gives \(P_j\).

Fix \(0,5\) at unit separation. The shared-terminal graph therefore has
period
\[
 \frac{\Gamma(q)}{\Gamma(s_1)\Gamma(s_2)}P_1P_2.
\]
For V7_1 the remaining vertex 6 contributes a two-point integral with
powers \(s_2,h\), where \(h=q-\alpha_{56}\). Both are below \(q\)
and \(s_2+h=2q-s_1>q\). Combining the two denominators by a beta
parameter and integrating the shifted radial variable gives
\[
 \frac{\Gamma(q-s_2)\Gamma(q-h)\Gamma(s_2+h-q)}
      {\Gamma(s_2)\Gamma(h)\Gamma(2q-s_2-h)}.
\]
Including the link gamma factor and both piece normalizations gives
the V7_1 period
\[
 \frac{\Gamma(q)\Gamma(\alpha_{56})}
      {\Gamma(s_1)\Gamma(s_2)}P_1P_2.
\]
Both answers belong to the rational span of \(1,\zeta(3),\zeta(3)^2\).

## Exact controls

Run from this directory with NetworkX and python-flint installed.

~~~sh
SV_WMAX=7 python -B earlier.py | diff - earlier.json
~~~

The two-star calculation and the reciprocal primal formula agree with
all 1,063 prism orbit values in the level-three through level-five
[tables](../cores/tables). The three-star calculation reproduces
all 317 corresponding bipartite orbits. The gluing formulas agree with
[Schwinger two-vertex cuts](../fiveloop/per5.py) on all convergent
vectors at levels two and three, and at levels four through seven on
the lifts of one preceding vector along every spanning-tree complement.
These give 641 shared-terminal and 832 linked-terminal checks. Six
radial wheel checks are also included. The finite controls test the
normalizations. The arbitrary-level bounds follow from the reductions
above.
