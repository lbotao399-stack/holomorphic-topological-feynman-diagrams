# Eliminating the power-seven interaction

At determinant six the integrated $d_0$ cohomology on four positive vector jets and six closed two-forms is zero. In particular the [remaining coefficient](../quartic/#the-change-of-the-physical-equation) satisfies
$$
                      A''_6=A_6-d_2 Z_4=d_0 Z_6 .
$$
The proof uses five labelled forms at a point. It gives a polynomial primitive including the constant field strengths. Together with the [inhomogeneous two-form-count equation](restriction.md) this gives $H^{15}(E(5|10))_{20}=0$.

## From six forms to five

Polarize one closed two-form, leaving the other five symmetric. For this distinguished slot let $P$ be its momentum ring, $E$ the five-dimensional space of first derivatives, and $S_i$ the symbol module of a closed $i$-form, with $S_0$ the constant module. Use the [gradient sequences](../../wall/current.md#integration-and-gradient-shifts)
$$
 0\longrightarrow S_2\longrightarrow P\otimes E\longrightarrow S_1\longrightarrow0,
 \qquad
 0\longrightarrow S_1\longrightarrow P\longrightarrow S_0\longrightarrow0 .
$$
Tensor with the other forms and positive vector jets, then divide by translations. The sequences stay exact. At vector degree $j$ the total Koszul weight is $5(6+j)>5+4j$. Thus positive translation homology of the right terms vanishes there. The exterior derivative commutes with transport, so these are sequences of complexes.

For a free momentum slot eliminate its derivatives by integration by parts. In the resulting [point calculation](../../wall/paths/marked-scaling.md#integrated-assertion) the undifferentiated transport of the full integrand vanishes by zero divergence. The slot in $P\otimes E$ supplies one covector with its Jacobian action. The slot in $P$ supplies no index. The two long exact sequences reduce the assertion to three vanishings.

| Vector degree | Five closed forms with | Complex |
|---:|---|---|
| 4 | One covector | Point |
| 3 | No mark | Point |
| 2 | No mark | Integrated |

The last row has [ordinary vector degree](../../wall/branch.md#translation-comparison-at-fixed-count) $2+5=7$ and principal weight $10\cdot6-5\cdot5-10=25$, so [fixed-count vanishing](../../wall/extension.md) applies. After the distinguished-slot calculation one can average the primitive over all six slots.

In the two point rows first take fields of Taylor orders at least two, relative to the traceless linear fields. Positive linear cohomology starts in degree three. Its only possible contributions here require relative degree zero or one. Those vanish by the [rank-four contraction](../../wall/paths/marked-scaling.md#point-assertion) on the five symmetric forms. The same proof uses base weight $60+10v-10b>0$ with $v$ vertical ghosts and $b\le1$ vertical marked indices. The complement has codimension three. In degrees zero and one the relative and absolute groups agree by semisimplicity. For the remaining strict terms it suffices to prove vanishing with all five forms labelled, then take the symmetric projection.

## The quadratic action

Let $X=L_2^*$ be the dual of the divergence-free quadratic vector fields, and $K_j^*$ the [quadratic bracket quotient](../quartic/bracket.md). Its product is exterior multiplication modulo the image of the transposed quadratic bracket. For $m\ge1$ let $T_m$ denote the symbols of a closed two-form with $m-1$ further derivatives. On a potential of momentum $p$ and polarization $\alpha$ they have degree $m$ in $p$ and one in $\alpha$, and vanish at $\alpha=p$. Thus
$$
 T_m=\ker\big(\operatorname{Sym}^m E\otimes E\longrightarrow
                           \operatorname{Sym}^{m+1}E\big).
$$
Set $T_0=0$. After removing the passive mark, the target highest weights $\tau$ for vector degrees $h=3,4$ are respectively
$$
             (6,6,6,6,6),\qquad (6,6,6,6,5).
$$
In particular the first row of any strict vector type is at most six.

Filter by the vector excess, the sum of the vector orders minus one per slot. At fixed excess only the strict vector bracket acts. By [passive cohomology](../../wall/paths/four-spin/passive.md) the middle degree $h$ has only excess $h$. Its first transport test from excess $h-1$ to $h+1$ uses the complex with terms
$$
                    K_j^*\otimes T_{m_1}\otimes\cdots\otimes T_{m_5},
 \qquad j+5+\sum_{\substack{1\le i\le5\\\mathrm{form\ labels}}}m_i=|\tau|
$$
at the indicated weight. At $j=h+1$ only the quadratic row is being tested. Extra higher-excess cohomology at that vector degree is immaterial.

For one label the [Lie derivative](../quartic/transport.md#the-lie-derivative) gives $T_m\to X\otimes T_{m-1}$. On a quadratic wave with momentum $k$ and polarization $u$, $k(u)=0$, this is
$$
 f\longmapsto
 \left(\tfrac12 p(u)\partial_{p,k}^2+
       \alpha(u)\partial_{p,k}\partial_{\alpha,k}\right)f ,
$$
where the derivatives change the indicated argument along $k$. Multiply the $X$ factor into $K_j^*$. One overall sign at each degree does not affect the ranks. These five operators anticommute by exterior multiplication. Each squares to zero because the commutator of the two Lie derivatives factors through the bracket, which is killed in $K_{j+2}^*$.

## Taking the labels successively

Filter by the sum of momentum degrees on all but the first remaining label. At fixed sum take the action on that label, then the sum of the other actions on its cohomology. Repeat this argument on that latter complex. These are finite filtrations of fixed total weight. Every successive calculation is an upper bound and requires no degeneration assertion.

More explicitly let $M^j$ be the current graded coefficient, initially $K_j^*$. At a fixed first momentum degree $m$ in the middle, take cohomology of
$$
 M^{j-1}\otimes T_{m+1}
 \longrightarrow M^j\otimes T_m
 \longrightarrow M^{j+1}\otimes T_{m-1} .
$$
The $X$ multiplication on $M$ induces multiplication on these groups since it anticommutes with the differential. This gives the next coefficient at the same $m$ in every degree. Once a middle type vanishes its other labels need no further testing. Work through degree $h+1$ alone. At this last degree it suffices to retain the span of products from degree $h$ modulo boundaries. Indeed all incoming maps land in this span and no outgoing equation there is used. This replacement preserves the middle kernel after adding any remaining factors.

The [Pieri calculation](marked.py) appends a horizontal strip of length $m$ and an extra box to a weight $\nu$. It kills the full symmetrization by multiplying by $m+1$ and subtracting the sum over all choices of polarization. The number of independent leading components is checked against the character difference defining $T_m$. The strip bound is $m\le\tau_1-\nu_5$. If $r$ labels remain after forming a type $w$, Pieri gives the necessary bounds
$$
 w_i\le\tau_i,\qquad |\tau|-|w|\ge2r,\qquad
 \sum_{\substack{1\le i\le 5-r\\\mathrm{rows}}}
            \max(0,\tau_{i+r}-w_i)\le r .
$$
Indeed remove the $r$ single boxes by treating the containing tensor as the product of all horizontal strips followed by all single boxes. Interlacing alone bounds row $i+r$ of the intermediate result by $w_i$. At $r=0$ keep only the target. The [calculation](transport.py) applies these tests separately in each degree before taking any quotient.

For multiplication on a new coefficient, append $X$ to each cohomology representative. Expand the result in the opposite order, first $X$ and then $T_m$, by the [leading components](../quartic/bracket.md#highest-components). Apply the old multiplication and project to the new cohomology. At degree $h+1$ reduce all the product columns together against the incoming columns before discarding unused target coordinates.

The quadratic complex gives identical [ranks](rank.log) modulo $1009$ and $1013$, with all successive cohomologies computed separately over each field. The initial quadratic products are independently reconstructed over the rationals with matching reductions. In the required weights all tensor degrees are below $1009$ after replacing duals by fourth exterior powers and removing the corresponding determinants. Thus the Young projections and the highest decompositions split at this prime. Vanishing of the reduced quadratic complex in the specified middle degree proves rational vanishing by rank comparison on that complex. No lifting of a later filtered cohomology basis is needed.

## Ranks

Each row groups the [tests](rank.log) at a fixed list of momentum degrees already processed. The next label ranges over all admissible degrees. The dimensions count highest multiplicities before attaching the remaining labels. The last column gives the sum of the middle dimensions minus both ranks. It supplies the middle coefficient for the next step. Different rows therefore need no common multiplicity factor.

| $h$ | Previous degrees | Middle | Remaining |
|---:|---|---:|---:|
| 3 | None | 3057 | 80 |
| 3 | 1 | 6261 | 27 |
| 3 | 2 | 1 | 0 |
| 3 | 1,1 | 191 | 0 |
| 4 | None | 15493 | 308 |
| 4 | 1 | 48535 | 728 |
| 4 | 2 | 235 | 1 |
| 4 | 3 | 20 | 0 |
| 4 | 4 | 45 | 0 |
| 4 | 1,1 | 21054 | 0 |
| 4 | 1,2 | 361 | 0 |
| 4 | 1,4 | 4 | 0 |
| 4 | 2,1 | 3 | 0 |

In degree four after a single label the remaining dimensions at $m=1,2,3,4$ are $295,7,3,3$. After two labels they are $660,67,1,1$ at $(1,1),(1,2),(1,4),(2,1)$. For example at $(1,4)$ the ranks are $2117+9045$ on $11163$. Its single line has four possible next momentum degrees $4,5,6,7$, with a nonzero outgoing action in each. Every branch terminates by the third label. This proves both point assertions and thus integrated exactness.

## The physical interaction

Use the [simultaneous choice](../slab/relative/#simultaneous-primitive) of $Z_0,Z_2$ and the [quartic primitive](../quartic/) $Z_4$ at unit cubic coupling. For the closed power-seven coefficient $A$ put
$$
 Q=d_0+d_2,\qquad A''=A-Q(Z_0+Z_2+Z_4).
$$
It starts at count six. Since $d_0 A''_6=0$, choose $Z_6$ by the result above. The next two steps are
$$
 \begin{aligned}
 d_0(A_8-d_2 Z_6)&=-d_2 A''_6+d_2 d_0 Z_6=0,\\
 A_8-d_2 Z_6&=d_0 Z_8,\\
 d_0(A_{10}-d_2 Z_8)&=-d_2 A_8+d_2 d_0 Z_8=0,\\
 A_{10}-d_2 Z_8&=0.
 \end{aligned}
$$
Indeed the ordinary vector degrees at counts eight and ten are seven and five at principal weight twenty. Both groups vanish by [fixed-count vanishing](../../wall/extension.md). At ten there is no integrated primitive of vector degree minus one. Thus the entire interaction is
$$
                  A=Q(Z_0+Z_2+Z_4+Z_6+Z_8).
$$

The [flow](../../wall/branch.md#changing-the-representative) by $-t^7(Z_6+Z_8)$ after the first two changes eliminates $A''$. At power fourteen, with the [normalization of the retained equations](../retained.md), the simultaneous change is
$$
 Y_{\mathrm{new}}-Y''=
       \frac{3}{2^{32}\pi^{20}}\{A'',Z_6+Z_8\}.
$$
The factor follows by integrating $A''-sQ(Z_6+Z_8)=(1-s)A''$ over the flow parameter. Applying $Q$ gives $-3\{A'',A''\}/(2^{32}\pi^{20})$. The first changed count is $6+6-1=11$, leaving the previous choices through nine intact. In fact the [three flows](../quartic/flow.py) give the following last change, where the subscript denotes field-strength count.
$$
\begin{aligned}
 \frac{2^{32}\pi^{20}}3(Y_{\mathrm{new}}-Y'')_{11}
   &=\{A''_6,Z_6\},\\
 \frac{2^{32}\pi^{20}}3(Y_{\mathrm{new}}-Y'')_{13}
   &=\{A''_6,Z_8\}+\{A_8,Z_6\},\\
 \frac{2^{32}\pi^{20}}3(Y_{\mathrm{new}}-Y'')_{15}
   &=\{A_8,Z_8\}+\{A_{10},Z_6\},\\
 \frac{2^{32}\pi^{20}}3(Y_{\mathrm{new}}-Y'')_{17}
   &=\{A_{10},Z_8\}.
\end{aligned}
$$
In particular $d_0\{A''_6,Z_6\}=-\{A''_6,A''_6\}$, with no incoming change at nine. All contributions of the power-seven square disappear wherever the corresponding power-fourteen equations are available. This does not construct missing even coefficients.

## Restriction to pure vectors

More generally, restriction of the [degree-fifteen cohomology](../) of $E(5|10)$ at principal weight twenty to its ordinary divergence-free vector subalgebra is injective. Indeed the [translation comparison](../../wall/branch.md#translation-comparison-at-fixed-count) takes such a class to the ten-input integrated problem. Only even form counts occur by parity of the principal weight, at determinant orders $3+w/2$ for form count $w$. If the restriction is exact, choose a pure-vector primitive first. The remaining two-form-count coefficient is $d_0$-closed. The [relative calculation](../slab/relative/) applies to every such coefficient, allowing a further closed pure-vector change. All subsequent fixed-count arguments above apply to arbitrary closed inputs as well. This proves injectivity. For the physical input the [interval calculation](../retained.md#the-first-physical-equation) supplies exactness of the restriction. The [marked-vector argument](restriction.md) proves it for every class.

## Replay

With Python and python-flint, run the [driver](replay.py) in this directory. The short check verifies the transcript arithmetic alone.

~~~sh
python3 -IB replay.py --check
python3 -IB replay.py
python3 -IB replay.py --prime 1013
python3 -IB ../quartic/flow.py | cmp - ../quartic/flow.log
~~~
