# Five-loop bulk3 on eight-vertex cores

The [audit](summary.json) adds **19 bare polynomials and 11 complete
first-current tensors** to the [92 bare results](../five-loop-completion/README.md)
and [69 first-current tensors](../five-loop-prism-currents/README.md).
This gives 111 bare and 80 first-current evaluations among 410 graphs.
The remaining counts are 299 and 330 respectively. Original indices start
at zero in the [census](../fiveloop/enum_d3.json).

| Terminal | New bare results | Previously known bare zeros checked directly | New complete first currents |
|---|---|---|---|
| Four-spoke wheel | 114, 128, 147 | | 114, 128, 147 |
| Five-spoke wheel | 78, 83, 99, 104, 110, 119, 132, 137 | 125 | 83 |
| Dual prism | 85, 94, 145, 153 | | 85, 94, 145 |
| Complete graph on five vertices | 218, 317, 318, 319 | 242 | 218, 242, 317, 319 |

Among the previous 341 first-current gaps [audit.py](audit.py) exhausts
sets of nonadjacent original star centers touching no source chain. After
suppressing the four bivalent vertices, eliminating these centers and
merging parallel edges, 22 graphs reach at least one of the four terminals
in the table. Each terminal requires two or three stars by vertex count.
The 21 entries above have direct calculations. Graph 243 reaches the
complete graph but exceeded the sparse determinant budget. Its earlier
bare symmetry zero is unchanged. Other sequences of graph moves fall
outside this count.

Each complete current file gives all 48 entries in the original oriented
edge and source order. The 121 independent current integrals give 528
entries satisfying 616 original source and symmetry equations.

## Reading an answer

Take arbitrary three-dimensional sources at vertices 8, 9, 10 and 11
whose sum vanishes, with zero sources elsewhere. Multiply each
`bare_coefficient` by

$$
\det\!\begin{pmatrix}\lambda_8\\\lambda_9\\\lambda_{10}\end{pmatrix}^{5}.
$$

For the positive moment of the original current on edge $e$, multiply
the same determinant power by

$$
\sum_{j=0}^2 \texttt{first\_current\_coefficients}[e][j]\,
\lambda_{8+j}^{a}.
$$

Here $a$ is the free holomorphic index. The first derivative of the
original displacement exponential has the opposite sign.
The five cycle blocks each supply one determinant under a change from
the first three unit sources to the prescribed balanced sources.
Currents transform linearly. Both formulas therefore hold for all source
frames by polynomiality, including singular frames. The entries are
rational combinations of the indicated channels, with `z3`, `z5` and
`z7` denoting the Riemann zeta values at 3, 5 and 7.
For instance the bare multiplier on [graph 128](graph_128.json) is

$$
-\frac{17660333177}{155196518400000}
-\frac{496997}{1632960000}\zeta(3)
+\frac{577}{1247400}\zeta(5).
$$

## Transfer at the original denominator power

Use the [linear minor](../five-loop-completion/bulk3_periods.py) on
the original 16 resistances. For large minors [minor.py](minor.py)
matches rows to columns, factors the block triangular determinant
and expands each remaining block over the used column sets. It keeps
the inversion signs for both permutations. If no unused row can occupy
an unused column, the corresponding minor vanishes. Two exact rational
points on each graph compare the resulting numerator with the original
grounded Laplacian.

The [chain integral](../five-loop-completion/chain_currents.py) integrates
all resistance fractions at the four bivalent vertices. For original
positive integer powers $a_i$ along one chain, the total resistance has
power $\sum_i a_i$ and the factor is
$\prod_i\Gamma(a_i)/\Gamma(\sum_i a_i)$.
For a first-current insertion retain the entire original affine tree
flow and its correction from the loop adjugate. Each additional factor
of a segment resistance multiplies the chain weight by the total
resistance times $a_i/\sum_j a_j$. This yields a numerator on the
twelve remaining resistances, with the Kirchhoff polynomial $U$ raised
to $q=8$ in the bare denominator and $q=9$ for a current. The convention
for $U$ is the sum over trees of the product of resistances **outside**
the tree.

Each eliminated star is disjoint from every source chain, and its center
is adjacent to no other eliminated center. At one such vertex replace
the three arms by private triangle edges. For neighbors $1,2,3$ write
$x,y,z$ for the new resistances on $12,13,23$ respectively. With
$P=x+y+z$,

$$
(t_1,t_2,t_3)=\frac{(xy,xz,yz)}{P},\qquad
\left|\det\frac{\partial(t_1,t_2,t_3)}{\partial(x,y,z)}\right|
=\frac{xyz}{P^3}.
$$

The inverse is $x=t_1+t_2+t_1t_2/t_3$ with the corresponding formulas
for $y,z$. The map is homogeneous and bijective on the positive cone.
The Schur complement of the central potential supplies
$\sum_i t_i^{-1}=P^2/(xyz)$ in the grounded conductance determinant.
Since $U$ is this determinant times the product of all resistances,
the ratio of Kirchhoff polynomials is

$$
\frac{U_{\rm star}}{U_{\rm triangle}}
=\frac{P^2}{xyz}\frac{t_1t_2t_3}{xyz}=\frac1P .
$$

Thus a term with arm weights $t_1^{a-1}t_2^{b-1}t_3^{c-1}$
in the scalar numerator transforms, including its volume element and
denominator, to

$$
\frac{x^{a+b-1}y^{a+c-1}z^{b+c-1}}{U_{\rm triangle}^{q}}
\,P^{q-a-b-c}\,dx\,dy\,dz .
$$

A projective chart can fix any exterior resistance. The original density
sign was already evaluated on the original ordered graph. In the
displayed ordering the coordinate determinant is negative. Opposite-arm
ordering in the second evaluation reverses it. The scalar change of
variables uses the absolute Jacobian once in either order.

For fixed exterior powers the projective degree fixes $a+b+c$.
When $q-a-b-c<0$, [transport.py](transport.py) first collects the
entire homogeneous group. It performs successive exact divisions by
$x+y+z$, rejecting any nonzero remainder. This is essential even at
bare order. For example [graph 104](graph_104.json) has 45,989 terms
of perimeter exponent $-2$ at the first star and 93,108 terms of
exponent $-1$. Each successful finite division is an identity of
polynomials.

For parallel resistances $T/w,T/(1-w)$ the Kirchhoff polynomial becomes
$T U_{\rm merged}/(w(1-w))$. The two powers $a,b$ give the resulting
power $a+b-q$ and the factor

$$
\int_0^1 w^{q-a-1}(1-w)^{q-b-1}\,dw
=\frac{\Gamma(q-a)\Gamma(q-b)}{\Gamma(2q-a-b)}.
$$

Every such integral uses positive arguments. Absolute integrability
of the original kernel and first currents follows from the
[tree determinant proof](../twistor-completion/transfer.md#termwise-convergence-and-exact-scope)
applied before any eliminations. The affine-independence argument there
only uses the tree vectors and the cycle rank. It works on the original
graph. The diffeomorphisms and integrations preserve absolute
integrability. For a collected numerator, a proper edge subset shrinking
at common scale has a nonzero leading polynomial in the positive fixed
ratios. On an open set of ratios its absolute value is bounded away from
zero. Hence the minimum sum of powers on that subset must exceed $q$
times the cycle rank there, or the scale integral would diverge.
Every surviving monomial consequently satisfies all strict inequalities.

## Terminal graphs and checks

The final integral uses [wheel residues](../twistor-wheel-periods/wheel_terms.py),
the [prism tables](../assembly/tables), or the
[complete five-vertex graph tables](../k5/tables) through
[tables.py](tables.py). For a complete graph missing the edge between
$u,v$, write $a,b,c$ for the other three vertices. Order the primal
edges as

$$
(ua,uc,ub,va,vc,vb,ca,ab,bc).
$$

The two triangles of the dual prism correspond to the faces
$(uca,uab,ubc)$ and $(vca,vab,vbc)$. Adjacent faces put the dual edges
in the table order. Complements of original spanning trees are dual
spanning trees, so inversion of every resistance converts each power
$\alpha$ to $q-\alpha$ without a further factor.

[review.py](review.py) recomputes the original numerator and chain
simplex and uses another polynomial calculation for every bare value.
It places the side opposite an arm in the arm's own slot, clears
denominators for the **entire** numerator and takes polynomial quotients
with FLINT. It integrates parallel bundles at once. The star order is
reversed. For graphs 114, 128 and 147 it instead uses stars 6 and 0
to obtain a five-spoke wheel, independently checking that the
weight-seven coefficient cancels against other terms in that sum.
The producer used a four-spoke wheel. The two methods share the terminal
period formulas.

For currents the [source and symmetry equations](../five-loop-completion/current_relations.py)
select a complete set of independent integrals. The entry `index`
in `scalar_sums` is three times the original edge number plus the
source position within the first three sources. The bare row has a null
index. After those integrals, [audit.py](audit.py) checks every original
source and symmetry row and reconstructs all original entries. The
[alternative calculations](review.jsonl) concern bare values only.

For an additional [current check](control.json), [current_control.py](current_control.py)
evaluates a reconstructed entry directly. On graph 128 delete original
edge 0 from each tree containing it. The first source current on that
edge is the number of sources at vertex 8 minus the number at vertex 11
in the component containing the tail, each counted once when present.
The 279 nonzero tree terms times the original numerator give 36,030
collected monomials. Direct chain integration and stars 6 and 0 give
8,052 terms on a five-spoke wheel. Checking its cuts and summing by a
[second residue implementation](../cores/wheel.py) gives

$$
-\frac{11432401253501}{322808758272000000}
-\frac{22097}{233280000}\zeta(3)
+\frac{186761}{1297296000}\zeta(5).
$$

This matches the reconstructed entry exactly. The same script checks
all 126 four-edge subsets of the missing-edge graph against their prism
complements and finds 75 tree pairs.

## Certified signs

The 19 new bare multipliers are nonzero and pairwise distinct even in
absolute value. Of the 528 first-current entries, 515 are nonzero and
the other 13 vanish coefficient by coefficient. For example, on
[graph 242](graph_242.json) the bare answer is zero. The coefficient of
$\lambda_8^a$ on edge 0, before the common determinant power, satisfies

$$
\frac{2449914480197}{2^{80}}
<
\frac{1037282215579}{104292060364800000}
+\frac{67488340907}{2534876467200000}\zeta(3)
-\frac{7121501}{176033088000}\zeta(5)
<
\frac{2449914480198}{2^{80}}.
$$

For $s=3,5,7$, use the [Euler series proof](../twistor-completion/separation.md).
The coefficients
$$
\sum_{j=0}^k\frac{(-1)^j\binom{k}{j}}{(j+1)^s}
=\frac{1}{(s-1)!}\int_0^1(1-t)^k(-\log t)^{s-1}\,dt
$$
lie in $(0,1]$. Summing them with weights $2^{-k-1}$ gives
$(1-2^{1-s})\zeta(s)$ by the geometric series under the integral.
After $k=95$ the tail is strictly between zero and $2^{-96}$.
The audit propagates these rational intervals with the signs of each
coefficient and rounds outward to denominator $2^{80}$. It checks
strict separation from zero for every nonempty dictionary and disjoint
absolute intervals for the new bare answers. No arithmetic independence
hypothesis is used.

## Reproduction

Use the full checkout, including [the core library](../../../code/htk),
the scripts linked above and the level 8 and 9 period tables.
The tested interpreter is Python 3.12.16 with the package versions in
[requirements.txt](requirements.txt). From this directory, the first
three Python commands verify the stored results and repeat the alternative
bare and first-current controls. The last command recomputes all archived
integrations. Passing a graph number selects that case.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B audit.py | diff -u summary.json -
python -B current_control.py | diff -u control.json -
python -B review.py | diff -u review.jsonl -
python -B solve.py
```

## Continuing the calculation

The next ten candidate first-current calculations with existing bare
records are listed below in increasing order of the number of terms
after series reduction. Run one process at a time to release the period
table and polynomial caches between graphs. The shell stops on any
failed graph, leaving previously completed files intact. Each successful
write replaces that graph's bare-only file with the full answer and its
original bare calculation. The alternative bare record is unchanged.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for i in 78 318 132 153 99 110 119 137 125 104
do
    python -B solve.py --write "$i" || break
done
python -B audit.py > summary.tmp && mv summary.tmp summary.json
```

The current batches after the three four-spoke cases ran with a Linux
virtual-memory limit of 2,100,000 KiB per process. This limit was not used
for the larger bare runs. Graph 104 alone has 1,930,318 terms in its
original numerator. Allow several GiB for those runs and monitor memory
when extending them to first currents. The sparse determinant explicitly
stops a cycle-tree attempt above 1,500,000 active terms, while the
original engine caps complete polynomial outputs at 2,000,000 terms.
An exhausted budget leaves the corresponding result open. For graph 243
a different cycle basis or a larger determinant budget is needed before
attempting its first currents.
