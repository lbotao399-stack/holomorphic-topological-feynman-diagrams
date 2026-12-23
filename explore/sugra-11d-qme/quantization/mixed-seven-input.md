# The degree-seven frame coefficient at eighth order

For **any extension through seventh order** with the [relative fourth coefficient and the same lower choices](frame-insertion.md), the eighth-order physical residual has zero scalar exterior count three on the mixed open. This is the only frame degree permitted at that count. The existence of the seventh-order extension is a separate problem. We first prove an unconditional statement about the lower scalar cohomology.

## The lower scalar inputs

At scaling $5T$ and excess $4T+4$ one has
$$
                     H^2(C;4T+4)=0\qquad (T=11,13,15)
$$
in the [regular scalar complex](mixed-moment.md), with the superscript counting exterior letters. There is no [punctured class](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex) at this excess, since every punctured class at scaling $5T$ has excess at most $4T$. Thus it suffices to remove the normalized Laurent classes in exterior degree zero. As in the [weight-forty-five calculation](mixed-insertion.md), the excess parameter in the [Jacobian test](mixed-symbol.md) is $8$, although the scalar component of the lower input itself is in frame degree zero.

For the three rows, $(w,d_0)$ in that test are $(35,10),(40,11),(45,12)$. If the lowest degree in Jacobian coefficients were $L\ge3$, the [two-slot reduction](mixed-symbol.md#reduction-to-two-slots) would give a quadratic polynomial of weight $4\le v\le43$ with divisor parameter
$$
            D\ge d_0+L-1-\frac{w-v}{6}\ge\frac{37+v}{6}.
$$
All two-slot tests at $\lceil(37+v)/6\rceil$ are injective. For the linear and quadratic terms together, use the two-slot equation with its linear correction and then the [third derivative](mixed-symbol.md#a-third-derivative-at-weight-55). At $p=1$ the correction term of the third derivative is zero, since no derivative can hit the denominator in the constant coefficient in $t$. Use first indices $1\le j\le4$ and $j\le l\le d_0+1-j$ until full rank is attained. The [ranks](mixed-seven-input.log) modulo $1009$ are

| $T$ | Linear | Quadratic | Rank from pairs | Additional rank |
|---:|---:|---:|---:|---:|
| 11 | 6 | 141 | 140 | 7 |
| 13 | 7 | 205 | 182 | 30 |
| 15 | 8 | 280 | 224 | 64 |

This proves the three vanishings. Only the first is used below.

## The positive-loop insertion

Use the notation and the unit-coupling branch of the [seventh-order equation](filtered.md#the-seventh-order-class). Include $+\lambda u^2 I_7$ in the solution and extract $\lambda^2u^2 R_8$ from the next defect. By the [frame equations](frame-insertion.md#projection-to-a-group-degree) and $\Delta_7 I_5=0$,
$$
 \begin{aligned}
 Q\Delta_7 I_6&=0,\\
 Q\Delta_7 I_7&=-\{J,\Delta_7 I_6\},\\
 \Delta_7 R_8&=\{J,\Delta_7 I_7\}+\{K,\Delta_7 I_6\}.
 \end{aligned}                                                     \tag{1}
$$
Indeed the two other tree terms use the pairs of orders $(3,5)$ and $(4,4)$. Their projected coefficients vanish by $\Delta_7 I_5=0$ and the relative insertion conditions through order four. Four-loop contacts in $R_8$ use total correction order two. Two-loop contacts use total order five. The only positive-loop term with a vertex above order four is therefore $\mathcal O'_2(I)I_5$.

To check this last term, expand the frame substitution with seven labelled traceless linear insertions. Group the placements in which at least one lands on a classical vector by the first such label. Hold the vertex assignments of all other labels fixed when deleting that marked classical vertex. The [edge subdivision argument](../curvature-coupling/fourth-order/subdivision.md#deleting-a-marked-vertex) sums over all placements on the edges of the contracted graph, with a common Wick weight. It applies to this restricted sum. Only the marked vertex is required to be classical. Its pass-through contraction uses transversality on every potential flag, which also holds for $I_5$. The old current words, including those at $I_5$, are evaluated at zero marked momentum. The identities hold polynomially in the other sources, so taking their prescribed linear jets preserves the cancellation. Consequently only placements with all seven labels on $I_5$ remain. The contraction of the seven group variables now acts at that vertex alone and gives $\mathcal O'_2(I)(\Delta_7 I_5)=0$. The vanishing of $\Delta_7 I_5$ as an integrated symbol suffices by momentum conservation at that vertex and the transverse pairing. No assumption that $I_5$ itself has two derivatives per vector is used.

## Passage to the mixed chart

As in the [two-insertion comparison](mixed-physical.md#passage-to-the-regular-frame), lift (1) to cochains supported at $f=F_0=0$. The three integrated lengths are $8,10,13$, so the [translation comparison](../curvature-coupling/third-order/constant-forms/tower/translation.md) applies. The ordinary degrees and principal weights of the lifts are
$$
            A:(13,45),\qquad B:(15,55),\qquad
                    \Delta_7 R_8:(18,65).
$$
In this display $A,B$ lift $\Delta_7 I_6,\Delta_7 I_7$ respectively. By the [absolute puncture formula](origin/frame.md), weight $45$ has empty puncture cohomology. At weight $55$ the possible puncture degrees are $-2,5,7,14$. For $B$ only surjectivity of the support map in degree fifteen and injectivity in degree sixteen are needed. Both follow from vanishing of puncture degree fifteen. Indeed lift $A$ first. The obstruction to the required second equation maps to zero in ordinary degree sixteen, and the difference of second solutions is adjusted by a closed lift in degree fifteen. At weight $65$ the preceding puncture degree seventeen would require relative planar degree $30,23,21$ or $14$ at planar weight $26$, all absent by the [planar calculation](eight-frame.md). Hence the supported residual is detected by its ordinary image. The same comparisons give
$$
        QA=0,\qquad QB=-V_J A,\qquad
                    [\Delta_7 R_8]=[V_J B+V_K A].
$$

Restrict the entire system to the mixed frame, using the [transfer with both variations](mixed-physical.md#eliminating-pairs-with-both-variations). Write its operators as $D_0,D_1,D_2$ in insertion orders zero, one and two. The last two increase exterior count by at least one and satisfy $D_0D_1+D_1D_0=0$ and $D_0D_2+D_2D_0=-D_1^2$. The first input has scaling $45$, excess $40$ and counts $2,6,10$. It is exact by the [two and ten exterior tests](mixed-insertion.md) and the [six exterior test](mixed-six.md). Write $A=D_0 e$. Then
$$
         B'=B-D_1e,\qquad D_0B'=0,\qquad
                    D_1B+D_2 A=D_1B'-D_0D_2e.
$$
The second input $B'$ has scaling $55$, excess $48$ and exterior count two modulo four. Its count-two component is $D_0$-exact by the first row above. Subtracting that component changes $D_1B'$ by a boundary. All remaining terms start at count six and their variations start at seven. This removes the count-three component in (1) for the stated lower extension.
