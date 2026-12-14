# Sixth-order original contributions in five-dimensional Chern–Simons theory

## Combined result at arbitrary inputs

Of the 23 independent coordinates of the sixth-order bare plus decorated sum, [twenty are determined exactly](tensor/README.md). This includes every double trace, the full answer on commuting colours and the sign change on repeated real diagonal colours. The [odd-order reconstruction](tensor/even.md) determines the fifth-order marked sum by subtraction using the known cubic coefficients. The [independent sixth-order](../../../notes/reviews/2026-12-13-tensor.md) and [marked checks](../../../notes/reviews/2026-12-13-tensor-odd.md) include two modular rank witnesses, 500 marked ribbon placements and direct momentum interpolation.

## Remaining three rank coefficients

The [planar calculation](planar/README.md) fixes the odd leading coefficients from the even ones at every order. In particular
$$
k_7^{\rm top}-k_6^{\rm top} =
\frac{50851}{40824000}-\frac{130727}{1114767360}\pi^2 .
$$
The [independent volume calculation](../../../notes/reviews/2026-12-13-planar-six.md) gives $|k_6^{\rm top}|<1/31$.

A [paired choice of momenta](paired/README.md) gives 9,722 labels. The [double-trace relation](paired-extra/double.md) and known constant term allow a [simultaneous subtraction](paired-extra/shift.md). Before further integrations, the [reduced list](paired-extra/smaller.jsonl) uses 8,977 modes on 3,969 graphs, including six mixed modes. Of these, 8,931 enter the quadratic rank term, 8,201 the quartic and 69 the sextic. The [graphwise rank check](../../../notes/reviews/2026-12-13-paired.md) and [second optimality proof](paired-extra/optimum.md) address this fixed family of linear combinations. Neither rules out identities between integrated periods.

The [bipartite calculation](bipartite/README.md) completes the nine two-arm graphs. The [finite part](bipartite/evaluate.json) includes all three families. Remove both 59 lines in addition to the two 286 and two 383 lines from the reduced list. There remain 8,971 labels on 3,966 graphs, including 68 leading labels. The [source check](../../../notes/reviews/2026-12-13-bipartite-source.md) assembles all nine and the [six-point review](../../../notes/reviews/2026-12-13-bipartite-k6.md) specifies the exact sets covered.

The [unaligned calculation](unaligned/README.md) and [independent evaluation](../../../notes/reviews/2026-12-13-unaligned.md) settle 286–288. The [integrated results](unaligned/evaluate.json) include both prism families in the new finite part. Delete the two 286 lines as well as the two 383 lines from the reduced list. This intermediate step left 8,973 labels on 3,967 graphs. The leading count stayed at 68.

On 383–385, the [original current theorem](aligned-currents/README.md) evaluates arbitrary finite words on all 19 edges. The [independent proof](../../../notes/reviews/2026-12-13-aligned-currents.md) gives sharpness at every rational frame with both terminal brackets nonzero when the edge and component labels vary and length is at least two.

The [aligned prism calculation](aligned/README.md) now evaluates every polynomial for graphs 383–385. The [second calculation](../../../notes/reviews/2026-12-13-aligned.md) verifies all 405 periods by independent radial summation and residues. Use `shifted_finite` from [the integrated table](aligned/evaluate.json) with the two 383 lines deleted from the reduced list. There remain 8,975 labels on 3,968 graphs. The 68 leading-rank labels are all ordinary.

The [joint initialized equations](paired-extra/periods.md) give
the three coefficients in 25 ordinary differential systems
with explicit gamma initial data. All 8,971 remaining labels have
exact position integrations at unit core lengths. The
[original-segment check](../../../notes/reviews/2026-12-14-periods.md)
and [independent leading term](../../../notes/reviews/2026-12-14-chain-leading.md)
recover the signs and the collected extremal coefficient on core 26.
The auxiliary initial-point enclosure concerns a deformed scalar.
The continuation to the undeformed constants has not been
numerically evaluated by this method.

The [matrix series](paired-extra/spectral.md) reaches the
undeformed denominator with rational terms and a geometric error
bound of exact root rate $11/16$. The [incidence test](../../../notes/reviews/2026-12-14-spectral.md)
verifies the distinct thresholds on all 25 cores. The signed
singular coefficients and sufficient truncation indices are
computed. High-order summation at the physical point remains open.

The [core 28 face](paired-extra/stars.md) integrates fifteen
collected monomials of the physical determinant, including
both lower rank weights. The [signed face](../../../notes/reviews/2026-12-14-stars.md)
and all [length integrals](../../../notes/reviews/2026-12-14-star-periods.md)
have independent checks. The [three maximum faces](paired-extra/extreme.md)
of the star powers include that face and **36,970 additional**
monomials. Their exact contribution lies in the rational span
of one and $\pi^2$. The [next joint power](paired-extra/edge_layer.md)
adds 928 terms, bringing the distinct total to 37,913.
The remaining terms of the core stay open.

The [mixed wheel](paired-extra/mixed_wheel.md) evaluates 66 selected
monomials on core 32 in all three open rank channels. The
[integer wheel](paired-extra/integer_wheel.md) evaluates all 190
monomials on a face of core 41. The [prism](paired-extra/prism.md)
reduces a sixth-power face of core 59 to 492 distinct wheels.
The [three-power calculation](paired-extra/prism_lower.md) includes
these six terms among 167. [Signed bounds](paired-extra/prism_bound.md)
cover all 208 terms on this face. [Combining after both star
integrations](paired-extra/prism_fold.md) proves all three coefficient
signs, two positive roots in squared rank, positivity at ranks 6–8
and negativity with all six derivatives from rank 14. Across cores 28, 32, 41 and 59
the exact count is 37,913 + 66 + 190 + 167 = **38,336** distinct
integrated monomials.
The evaluations use the undeformed integrals and specify the
terms to remove from the complete series if used separately.

## Reduction with one soft external leg

The [three-point formula](cartan/README.md) gives the unknown powers
at sixth order using one cyclic detector and a separate double-trace
test with known sum. It fixes both theta contributions. An [independent
matrix computation](../../../notes/reviews/2026-12-13-cartan.md)
reconstructs all twenty decorated theta entries through order six.
The [four-loop calculation](cartan/four.md) and a
[new symmetric test](cartan/resolve.md) give the four-loop tensor
in all 23 coordinates. Subtracting it gives the bare six-loop
tensor in 20 coordinates, including its complete paired traces.
The remaining three single-trace coefficients are still open.
The [independent check](../../../notes/reviews/2026-12-13-cartan-resolve.md)
also determines the dimension accessible at arbitrary matrix sizes.

## Full series and finite-period status

The [logarithmic series](logarithmic/README.md) includes all remaining terms with geometric truncation estimates. Its first level has been [independently evaluated](../../../notes/reviews/2026-12-13-logarithmic.md) on all **37,126 assignments on 4,024 graphs**, including all eight mixed assignments. All four first-level enclosures contain zero. The [constant rank coefficient](zero-rank/README.md) now follows exactly from a different choice of four inputs. It is $-1/720$ after removing the standard sixth-order tensor and scale. The outstanding sum in that channel is strictly positive. The $N^2,N^4,N^6$ channels remain open. The [independent check](../../../notes/reviews/2026-12-13-zero-rank.md) reconstructs all 178,128 color placements and the signed subtraction.

The [cumulative finite channels](links/repeated.json) now include all 112 simple ten-vertex cores with a two-edge cut. The [last 32 geometries](links/repeated.md) use repeated marked paths. Their physical subtotal is positive exactly at integer ranks 2 through 16 by the [signed replay](../../../notes/reviews/2026-12-13-repeated-cores.md). The first lattice sum does not reduce the number of finite evaluations outstanding.

## Earlier sectors and intermediate counts

All three tree terms, both theta shapes and **all 2,750 four-loop
placements** have been integrated at the original determining input.
The [quadratic calculation](quadratic/README.md) adds both kinds of
decorations on the 47 remaining graphs and rechecks the three older
series-parallel graphs. The [nested ladder calculation](ladders/README.md)
integrates the first three original bare six-loop contacts at arbitrary
balanced sources. It also evaluates every finite original holomorphic
current word on those three graphs. The [tetrahedral calculation](k4/README.md)
does the same for all twelve contacts with four terminal vertices.
The [six-vertex calculation](six-core/README.md) integrates 44
further original contacts in two channels. For the nine others
it gives exact rational series and proves noncancellation of their
combined colour polynomial.

The [complete six-loop census](census/README.md) contains 4,420 graphs.
Of these, 47 have identically zero color. A further two cancel under
the [source exchange](quadratic/README.md#two-bare-six-loop-zeros-on-this-input)
on this input. With the three ladders and twelve tetrahedral graphs
integrated, **4,356 six-loop graphs** remain. The
[independent automorphism calculation](../../../notes/reviews/2026-12-13-six-loop-orbits.md)
leaves $42{,}139-40=42{,}099$ source representatives. The
[parallel-pair identity](bubbles/README.md) expresses 196 of the
remaining graphs through others in the sum. The
[updated detector](k4/verified.json) requires
**41,410 integrals on 4,160 graphs** at that stage. Adding the
[44 single-arm graphs](six-core/assembly.json) leaves **41,246
integrals on 4,138 graphs** pending finite evaluation. Eight of
these on three graphs have the [mixed series](six-core/two_series.md). The [current formula](bubbles/words.md)
also applies to words on all internal edges of the pair.
The full sixth-order coefficient remains open.

The following table gives the sum through the tetrahedral graphs, divided by
\(64(\epsilon\pi\nu)^3\), where 64 is the differential of the
unscaled sixth-order cubic on this input.

| Power of \(N\) | Rational coefficient | Coefficient of \(\pi^2\) |
|---:|---:|---:|
| 0 | \(\frac{2966817619169447}{4576860288000000}\) | \(-\frac{146904341276243}{2231764254720000}\) |
| 2 | \(\frac{752145013961841961}{274611617280000000}\) | \(-\frac{21884183726027}{78829977600000}\) |
| 4 | \(\frac{1120849012338173357}{4943009111040000000}\) | \(-\frac{18491645060858023}{803435131699200000}\) |
| 6 | \(\frac{529809362192377}{316352583106560000}\) | \(-\frac{3327720077083}{18364231581696000}\) |

The [preceding assembly](quadratic/assembly.json) includes all
unexpanded coupling channels, four separate core totals and source
hashes. The [tetrahedral replay](k4/verify_assembly.py) adds the new
[physical terms](k4/assembly.json) and independently reconstructs
the whole table from the lower orders and original graph results.
The [new finite channels](six-core/assembly.json) add the single-arm
terms to this table. At power $j$ the two-arm addition in the same
normalization is $D_j/(64\pi)$ in the notation of the
[physical inequality](six-core/two.md#a-signed-physical-inequality).

## Earlier checkpoint through the three series-parallel four-loop graphs

[`current_checkpoint.py`](current_checkpoint.py) reconstructs the complete
tree contribution from the original lower-order archive, checks it against
the fifth-order assembly, and adds the full theta and series-parallel
contributions. Their determining value divided by
\(64(\epsilon\pi\nu)^3\) is

\[
\begin{aligned}
&-\frac{396031}{111767040}\\
&+N^2\left(\frac{976882381591}{67251824640000}
 -\frac{285473157323\pi^2}{167382319104000}\right)\\
&+N^4\left(\frac{59911066050763}{4707627724800000}
 -\frac{10761623776753\pi^2}{8034351316992000}\right)\\
&+N^6\left(-\frac{3172974557083}{2353813862400000}
 +\frac{2015144547389\pi^2}{16068702633984000}\right).
\end{aligned}
\]

This is the complete sum of the stated integrated sectors, not the full
coefficient of \(i_6/(\epsilon\pi\nu)^3\). The original tree/theta archive
below and the fifth-order assembly remain unchanged. This earlier sum,
remaining counts and source hashes are in
[`current_checkpoint.json`](current_checkpoint.json).

```sh
python explore/five-d-cs-costello/order-six/current_checkpoint.py
```

## Original tree and theta calculation

This calculation completes the **two-loop contribution at formal order
$\hbar^6$**, retaining every differentiated vertex, every original color
contraction and the complete alternating momentum polynomials. It also gives
all three tree coefficients, including the coefficient multiplying the
fifth-order cubic that was uncomputed at this archive's original checkpoint.

The full sixth-order counterterm remains open with the remainder stated
above. The all-order existence theorem does not assign its numerical value.

The conventions, $i_j$, $a$, $f$, $D$, $N$, $p_j$, $\epsilon$ and $\nu$
are those of [the original higher-order calculation](../../../deepen/o3/higher_orders/README.md)
and [the manuscript](../../../notes/5d-cs-all-orders/README.md).
In particular, the inverse pairing is the defining trace on
$\mathfrak{sl}_N$, and $\epsilon\pi\nu=-1/(64\pi^4)$.
The two possible signs of $a$ satisfy

\[
\frac{a^2}{\epsilon\pi\nu}=-\frac{N^2}{4}.
\]

## 1. Original diagrams and their finite list of decorations

A cubic contact diagram with four external fields and geometric loop number
$\ell$ has $2\ell+2$ vertices and $3\ell+1$ edges. At formal order six the
sum of the vertex counterterm orders is $6-\ell$. Odd geometric loop
numbers vanish by the odd topological Gaussian moment. The complete list is
therefore:

| Geometric loops | Vertices | Edges | Vertex counterterm orders |
|---:|---:|---:|---|
| 0 | 2 | 1 | $(1,5)$, $(2,4)$, $(3,3)$, and the differential of $i_6$ |
| 2 | 6 | 7 | $(4)$, $(3,1)$, $(2,2)$, $(2,1,1)$, $(1,1,1,1)$ |
| 4 | 10 | 13 | $(2)$ or $(1,1)$ |
| 6 | 14 | 19 | all vertices classical |

The two-loop sector has the two original cores $(1,3,3)$ and $(2,2,3)$.
For each core, every weak composition of four among its six original
vertices is included:

\[
\binom{4+6-1}{6-1}=126.
\]

The numbers of placements for the five types in the order displayed in the
table are respectively $6,30,15,60,15$. A placement carries its original
vertex coupling once; there is no extra factorial for repeated counterterm
orders. The original theta automorphism and four-input normalization
remain in the common factor used by the established theta integration.

## 2. Exact integration before the coefficient detector

For either theta shape, the current at every vertex is computed with the
original three incoming momenta and original local slot order. Each
order-$j$ vertex contributes the $j$th power of the corresponding
holomorphic determinant. It has the commutator tensor for even $j$ and
the symmetric cubic tensor for odd $j$.

The determinant polynomial is expanded over the original conductance
simplex and each of the original segment simplices. Their conductance
Dirichlet parameters are

\[
(1,3,3):\quad(5/2,1/2,1/2),
\qquad
(2,2,3):\quad(3/2,3/2,1/2).
\]

Every parameter is positive. The added vertex factors are polynomials, so
all integrated monomials and the full differentiated kernels are absolutely
integrable on these compact simplices. The normalized beta moments are
rational, including the half-integer conductance parameters.

`calculate.py` independently evaluates each such moment by successively
resolving the simplex into ordinary beta integrals. It agrees with the
original direct Dirichlet formula on all **1,162** moments for $(1,3,3)$ and
all **1,946** moments for $(2,2,3)$. The integrations are performed before
alternating the four external fields and before applying the scalar
detector. The archive retains all **1,548** nonzero trace/rank/momentum
entries in the five combined alternating polynomials, as well as every
individual shape polynomial.

The color calculation contracts the original matrix traces with the full
inverse trace pairing. For arbitrary matrices on an internal edge the two
contractions are exactly

\[
\sum_{a,b}\operatorname{tr}(A T_a)\kappa^{ab}
                   \operatorname{tr}(T_b B)
 =\operatorname{tr}(AB)-\frac1N\operatorname{tr}(A)\operatorname{tr}(B),
\]

\[
\sum_{a,b}\operatorname{tr}(A T_a B T_b)\kappa^{ab}
 =\operatorname{tr}(A)\operatorname{tr}(B)-\frac1N\operatorname{tr}(AB).
\]

Here $T_a$ and $\kappa^{ab}$ are the actual traceless basis and inverse
pairing used in the original color contraction. The second term is retained
on every edge. In particular the $1/N^2$ coefficient in the four odd-vertex
channel below survives.

## 3. Complete theta coefficient table

Use the established cyclic matrix-unit detector with

\[
(E_{12},E_{23},E_{34},E_{41}),\qquad
(p_0,p_1,p_2,p_3)=((1,0),(0,1),(1,1),(-2,-2)).
\]

This detector is available at $N\ge4$ and fixes the coefficient in the
formal trace algebra. The complete polynomials in the archive specialize
to the lower ranks with their full trace relations. Each following entry
removes only the common factor $\epsilon\pi\nu$ and the product of the
listed vertex couplings. All original assignments, input alternations and
theta symmetry factors have already been summed.

| Vertex orders | Core $(1,3,3)$ | Core $(2,2,3)$ |
|---|---|---|
| $(4)$ | $-\dfrac{550057N^2}{2702700}-\dfrac{631468}{225225}$ | $-\dfrac{1728469}{1351350}$ |
| $(3,1)$ | $\dfrac{339809N^2}{5405400}+\dfrac{500803}{1351350}$ | $\dfrac{159703}{675675}$ |
| $(2,2)$ | $-\dfrac{4685N^2}{58968}-\dfrac{83177}{61425}$ | $-\dfrac{162391}{300300}$ |
| $(2,1,1)$ | $\dfrac{163993N^2}{5405400}+\dfrac{65137}{1351350}$ | $-\dfrac{4033}{135135}$ |
| $(1,1,1,1)$ | $-\dfrac{4337N^2}{2948400}+\dfrac{110389}{4054050}+\dfrac{514529}{2027025N^2}$ | $\dfrac{17219}{1081080}+\dfrac{3299}{135135N^2}$ |

Their sums are

| Vertex orders | Sum of both theta cores |
|---|---|
| $(4)$ | $-\dfrac{550057N^2}{2702700}-\dfrac{5517277}{1351350}$ |
| $(3,1)$ | $\dfrac{339809N^2}{5405400}+\dfrac{21031}{34650}$ |
| $(2,2)$ | $-\dfrac{4685N^2}{58968}-\dfrac{5121307}{2702700}$ |
| $(2,1,1)$ | $\dfrac{163993N^2}{5405400}+\dfrac{8269}{450450}$ |
| $(1,1,1,1)$ | $-\dfrac{4337N^2}{2948400}+\dfrac{699841}{16216200}+\dfrac{51274}{184275N^2}$ |

## 4. Tree coefficients and the known part of the sixth-order equation

The literal original matrix contraction gives

\[
\left\{[p_0p_1]D,[p_0p_1]^5D\right\}=34,
\qquad
\left\{[p_0p_1]^2f,[p_0p_1]^4f\right\}=-20,
\]

\[
\frac12\left\{[p_0p_1]^3D,[p_0p_1]^3D\right\}=8
\]

on the same detector. Thus the first tree contribution is $34a$ times the
coefficient of $[p_0p_1]^5D$ in $i_5$. The other two tree contributions use
the already integrated $i_2,i_3,i_4$.

The differential of the unscaled sixth-order cubic gives

\[
-[p_2p_3]^6+[p_1p_2]^6+[p_3p_0]^6-[p_0p_1]^6
=0+1+64-1=64.
\]

After substituting the full established $i_2,i_3,i_4$, the **known two tree
terms plus all two-loop decorations**, evaluated on this detector and
divided by $64(\epsilon\pi\nu)^3$, equal

\[
\begin{aligned}
&-\frac{283373}{79833600}\\
&\quad+N^2\left(
 \frac{7358737835377}{470762772480000}
 -\frac{285473157323\pi^2}{167382319104000}\right)\\
&\quad+N^4\left(
 \frac{6354158815339}{672518246400000}
 -\frac{7521234879553\pi^2}{8034351316992000}\right)\\
&\quad+N^6\left(
 \frac{1723672947107}{2353813862400000}
 -\frac{988040287261\pi^2}{16068702633984000}\right).
\end{aligned}
\]

This is a calculated part of the original coefficient equation. In
particular, it is not asserted to be a separately closed four-cochain.
To obtain the complete $i_6$ coefficient, add the $34a\,i_5$ tree
coefficient, all order-two decorations on the four-loop graphs and the
bare six-loop contacts before dividing the whole detector value by $64$.
There are $10+\binom{10}{2}=55$ original vertex placements on each of the
50 four-loop graph classes, hence **2,750** four-loop decorated placements
in the original sector. The subsequent calculations at the top of this page
integrate the entire four-loop sector and fifteen bare six-loop graphs. The completed
fifth-order calculation separately supplies its single order-one decorations
and the previously missing tree. No remaining term is set to zero.

## 5. Independent-method exact controls

[`verify.py`](verify.py) checks the calculation by a second implementation:

- **186 original matrix contractions** in complete traceless bases at
  $N=2,3,4$, covering all 31 even-cardinality parity patterns on both
  theta cores at each rank.
- **125 nonzero failures** when the scalar term of the inverse trace
  pairing is omitted.
- **12 original vertex determinants** from a separate exact solution of
  the grounded graph Laplacian, with all seven independent heat times
  retained in the test input.
- The three tree coefficients **34, −20, 8**, computed directly from
  matrix traces and all six two-by-two input shuffles.
- All ten complete shape/decoration polynomials satisfy the original
  alternating-input identities.
- The degree-two calculation reproduces all four already established
  fourth-order theta entries separately, fixing the inherited absolute
  normalization and signs.

The checks do not infer the new degree-four moments from lower-order
interpolation. The new coefficients come from the complete integrated
polynomials and the exact beta integrals above.

## Replay

From the repository root, with Python, SymPy, NumPy and python-flint:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python explore/five-d-cs-costello/order-six/calculate.py --degree 2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python explore/five-d-cs-costello/order-six/calculate.py --degree 4
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python explore/five-d-cs-costello/order-six/verify.py
```

These commands are read-only and require exact equality with the committed
coefficient files and receipt. `--write` regenerates the corresponding
file. The receipt records the hashes of every local calculation file and
the four inherited algebra/geometry implementations used by the replay.
No B2 completion or change of the original score gate is claimed here.
