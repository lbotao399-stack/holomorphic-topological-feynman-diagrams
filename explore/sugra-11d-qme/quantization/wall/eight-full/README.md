# A single orthogonal restriction for the inserted eighth wall equation

Use the [joint solution through seven](../full-seven.md) and the [eighth bulk solution](../paths/). In the [ninth consistency identity](../inserted.md), take all exterior gauge arguments in $\mathfrak h=\mathfrak{sl}_2^{\oplus 8}$ and average over all permutations of these eight factors. Write $Q$ for this final average, $d=d_X+d_g$ for the order-zero differential, and $T$ for the order-one derivative on a wall input. Use the same order-zero and order-one vertices and restricted metric on each of
$$
       \mathfrak h\subset\mathfrak s=\mathfrak{so}_{16}
                  \subset\mathfrak e_8 .
$$
Subscripts on $T$ specify which internal gauge algebra to use. Let $A_{\mathfrak s}, A_{\mathfrak h}$ be the resulting order-one wall defects on the two smaller algebras. We must keep these defects, since cancellation at order one used the exceptional adjoint trace.

There are two reductions.

1. The entire averaged insertion $Q T_{\mathfrak e_8} H_8$ depends only on the **reflection-even** restriction of $H_8$ to $\mathfrak s$. This holds already on cochains. In particular the orientation-odd part and all the complementary Hessians can be dropped if one changes the multiplicities of the remaining terms.
2. If that reflection-even restriction has a primitive $Z$, its contribution modulo total boundaries is a single open bracket on $\mathfrak h$. Of the restriction of $Z$, only a **closed** length-nineteen component of permutation type $(6,2)$ contributes. Its projector has rank twenty on the 105 possible matchings. Below we also give the formula retaining a closed current remainder on $\mathfrak s$, so that the first reduction needs no assumption about $Z$.

## Counting the off-diagonal loops

Use the root frame $e_1\pm e_2,\ldots,e_7\pm e_8$ in this order. Number the eight frame factors from zero. The four consecutive pairs form a matching $m$. The [decomposition on the frame](../inserted.md#the-internal-colours) adds fourteen summands $U_S$, each a product of four doublets on the index set $S$. For $\mathfrak s$ one adds just the six $U_S$ with $S$ the union of two edges of $m$.

Identify the labels with three-bit vectors. The fourteen sets are exactly the four-element subsets of sum zero over $\mathbb F_2$. Indeed the integral roots outside the frame give the six unions just described. A half-integral root picks one factor from each matched pair, the parity of the smaller coordinate bit having even sum by the sign condition. This gives the other eight sets. Each support occurs with all sixteen choices of the four weight signs. Every affine permutation of the labels thus preserves the full root system. These permutations lift to automorphisms of $\mathfrak e_8$ since the root automorphism group is the Weyl group times diagram automorphisms. The lifts act on the factors up to inner automorphisms, immaterial by constant gauge invariance. The affine group acts transitively on ordered triples of distinct labels since the two differences from the first label are linearly independent. Each triple determines its fourth point. Hence the fourteen summands give identical contributions **after** applying $Q$.

Denote the reflection-even restriction by
$$
                  U=\tfrac12(1+\sigma) H_8|_{\mathfrak s},
$$
where $\sigma$ reverses one coordinate plane in the defining sixteen-dimensional space. It exchanges the two frame factors on one edge of $m$, up to inner transformations. The operations on $\mathfrak s$ commute with this reflection, which disappears on averaging the output on $\mathfrak h$. For a cochain $L$ on $\mathfrak s$ set
$$
   \mathcal T(L)=Q\left(\tfrac73 (T_{\mathfrak s}L)|_{\mathfrak h}
                -\tfrac43 T_{\mathfrak h}(L|_{\mathfrak h})\right).
$$
Then
$$
                     Q(T_{\mathfrak e_8} H_8)|_{\mathfrak h}=\mathcal T(U).
                     \tag{1}
$$
Indeed every tree and every hexagon internal to $\mathfrak h$ has coefficient $7/3-4/3=1$. The five matrices on the open path in a hexagon preserve each summand, so the other traces give $6\cdot 7/3=14$ copies of the common average. This includes the path with five transports and no gauge action. Neither the unaveraged cochain nor the chosen embedding needs full permutation symmetry.

## The correction to the primitive

The [path calculation](../paths/) lifts the closed cochain $U$ to a closed formal skew trace cochain since the error in total length twenty-one has a primitive in the evaluation kernel. The cyclic gauge calculation on the lift leaves only two-form and four-form currents. Indeed each cycle contributes the closed jets in degree two or four, all other even degrees exceeding five. The [translation comparison](../current.md#integration-and-gradient-shifts) applies to the source and target with positive vectors. The inclusion of current polynomials commutes with transport, so filtering by vector number gives
$$
                          U=dZ+C,\qquad dC=0
$$
with $Z$ invariant under $O(16)$, and $C$ a current polynomial. In particular no comparison for the odd part of an $SO(16)$ invariant is required. As in the [seventh wall equation](../full-seven.md#a-closed-change-of-the-bulk-input), one can remove the pure two-form part by a closed change to the bulk before computing the ninth defect. A term containing a four-form current requires a separate argument.

For either smaller algebra $\mathfrak a$ the [heat identity](../heat.md#the-two-identities) differentiated on a wall input gives
$$
            d T_{\mathfrak a} Z+T_{\mathfrak a}d Z
                    +\{Z,A_{\mathfrak a}\}_{\rm op}=0.                \tag{2}
$$
Here the bracket is the second wall derivative with the variation in the first slot, in the insertion convention of that identity. The extra term is $\mathcal F''_0(Z,A_{\mathfrak a})$. There is no bulk defect at order one, and at order zero the bulk vertex is linear in the wall source. Only the open bracket of the two wall inputs remains. This explains why treating the smaller gauge theory as anomaly-free would give an incorrect primitive.

On restriction to $\mathfrak h$, the bracket in (2) uses just the inverse metric of $\mathfrak h$. A single derivative in $U_S$ against $\mathfrak h$ inputs vanishes by the central sign in any doublet factor of $S$. This applies to both arguments. Define
$$
               B_m=\tfrac73 A_{\mathfrak s}|_{\mathfrak h}
                              -\tfrac43 A_{\mathfrak h},
                 \qquad P_m=Z|_{\mathfrak h}.
$$
The letter $B_m$ here denotes an anomaly, leaving the kinetic form of the [initial equations](../initial.md) unchanged. Equations (1) and (2) give
$$
       Q(T_{\mathfrak e_8}H_8)|_{\mathfrak h}
           =\mathcal T(C)-d\mathcal T(Z)-Q\{P_m,B_m\}_{\rm op}.        \tag{3}
$$

## The surviving permutation type

Both $B_m$ and $P_m$ are invariant under the stabilizer of $m$. The four orthogonal four-planes can be permuted and either simple factor of each $\mathfrak{so}_4$ exchanged by an orthogonal reflection. Thus one can transport both cochains by permutations to all 105 matchings. This simply relabels cochains on $\mathfrak h$. Most of these matchings need not define root subsystems of the fixed exceptional algebra.

Subtract the zero order-one anomaly of $\mathfrak e_8$ from $B_m$. The trees, the pure vector bulk wheel and the adjoint wheels of the eight factors cancel. A support in the six contributes with coefficient $7/3$ and each of the fourteen with coefficient $-1$, adding these when both apply. For a fixed set of exterior simple factors the ordered trace in $U_S$ is independent of the other indices of $S$ as long as $S$ contains that set. Each active factor takes at least two letters and the total is at most six. In the [ordered wheel calculation](../../../../type-i/gravity/#ordered-wheel) the gauge matrices are symmetrized. Each doublet then takes an even number, since its two eigenvalues are opposite and traces are determined on a dense semisimple locus. Thus only two- and three-factor terms remain in the following table.

| Active factors | Containing supports in $\mathfrak e_8$ | In $\mathfrak s$ | Net coefficient |
|---|---:|---:|---:|
| none | 14 | 6 | 0 |
| one | 7 | 3 | 0 |
| two | 3 | $1+2j$ | $\tfrac{14}{3}(j-1/7)$ |
| three | 1 | $j$ | $\tfrac73(j-3/7)$ |

Here $j$ counts matched edges among the active factors. Consequently the array $B_m$ depends linearly on the pair coordinates
$$
             b_m(i,j)=\mathbf1_{\{i,j\}\in m}-1/7,\qquad i<j.
$$
They have zero row sums. In the permutation representation on the 28 pairs the row-sum map onto the eight label coordinates is surjective. Its kernel has dimension twenty and type $(6,2)$ by the two-box Pieri rule. Each $b_m$ has squared norm $4-4/7=24/7$, so the Gram operator $\sum_m b_m b_m^{\mathsf T}$ on that kernel is scalar $105(24/7)/20=18$. The orthogonal projector on arrays indexed by matchings is therefore
$$
       (\Pi P)_m = \sum_{m'}\frac{7|m\cap m'|-4}{126}\,P_{m'} .
$$
It is self-adjoint in the finite matching sum, $\Pi B=B$, and the average $Q$ of the bracket in (3) is exactly its matching average. Hence
$$
                    Q\{P_m,B_m\}_{\rm op}
                      =Q\{(\Pi P)_m,B_m\}_{\rm op}.                    \tag{4}
$$

Finally $(\Pi(dP))_m=-(\Pi(C|_{\mathfrak h}))_m$. Indeed the restriction of $H_8$ to the frame is invariant under the affine group, transitive on pairs. Its projection to type $(6,2)$ vanishes, since the only pair invariant is constant. This remains true after the reflection average, which is a sum of two permutation translates. For precision, mapping the matching permutation module to the cochain space by $m\mapsto U|_{\mathfrak h}$ and its translates is equivariant. Its image is in the span of translates of an affine-invariant vector, which has no copy of $(6,2)$ by the same pair test. Thus $\Pi$ kills this array.

## Result for the two marked tests

When $C=0$, the final error in (3) uses only a closed cochain $(\Pi P)_m$ on eight simple factors. Each $B_m$ is closed by order-one consistency. Its bracket therefore sends total boundaries to total boundaries, by the derivation identity for $d$ and the open bracket. Equivalently, take the second wall derivative at order zero of $\mathcal F'\mathcal F=0$, where the wall dependence is at most quadratic.

Let $k$ be seven or eight, the number of active factors retained in the output. For the bracket in (4) through five output vectors it suffices to use the following components of $(\Pi P)_m$, with $x$ vectors and $19-x$ gauge arguments.

| Gauge multiplicities in $B_m$ | $x$ | Number of active factors in $(\Pi P)_m$ |
|---|---|---|
| $2,2$ | $0$ through $3$ | $k-1$ through $k$ |
| $4,2$ | $0$ through $5$ | $k-1$ through $k$ |
| $2,2,2$ | $0$ through $5$ | $k-2$ through $k$ |

Intersect the last column with the bound $\lfloor(19-x)/2\rfloor$. Both bracket arguments must use the contracted factor, and neither loses it since each uses at least two letters there. This proves the bounds. In particular exactness of $(\Pi P)_m$ on these components would suffice, using the same primitive throughout. The comparison removes the need to solve any equations with two free doublet arguments in addition to an orthogonal primitive.

For general $C$, through five vectors the full projected ninth equation after the two initial interior changes is
$$
 d\big(Q H_9|_{\mathfrak h}-\mathcal T(Z)\big)+\Phi(R_{9,5})
       +\mathcal T(C)-Q\{(\Pi P)_m,B_m\}_{\rm op}=0 .
$$
All restrictions, averages and subtractions in this equation precede projection to seven or eight active factors. The calculation does not assert vanishing of the four-form terms, exactness of the remaining bracket, or the [marked-pair compatibility](../compatibility.md).

Run `python3 -IB replay.py | cmp - replay.log` in this directory. The [replay](replay.py) checks the root supports, the affine frame permutations, all support incidences, the exact pair projector and the active-factor bounds.

The [several-current calculation](multiple.md) removes every four-form term in vector degree zero and the degree-two terms with one, two or four four-form arguments. The [two-block calculation](triality.md) factors the remaining anomaly by triality.

The [single-factor comparison](../paths9/) determines the eight-active gauge page through nineteen letters. These are partial constraints on the last equation above.
