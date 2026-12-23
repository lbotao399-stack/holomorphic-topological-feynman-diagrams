# The four-spinor equation at five vectors

Use the [solution at four vectors](four-vectors.md) with the free marked forms. Denote the spinor contribution to the full metric two-form by $D_\Psi$. For a polynomial in jets of $D$ take the coefficient of degree $j$ in $D_\Psi$ after replacing every $D$ by $D+D_\Psi$, with the derivatives on the same jets. Write this coefficient with a superscript $(j)$ in this calculation. In particular the spin degree increases by $2j$. The variable $C_4$ in the coefficients is the unchanged skew fourth trace. Write $\beta_D$ for the bracket on the metric entries and $\beta_4$ for its action on the fourth traces. On the two-spinor input the other possible variation acts on the explicit skew letters in a marked trace.

After the [two-spinor reduction](../lower-nine/) there is no independent term at six vectors besides
$$
                             Z_6=P_6^{(1)} .
$$
Indeed the gauge degree after taking two spinors is fourteen. A surviving point monomial would need an odd number of odd paths together with even cyclic degrees, incompatible with fourteen. The reduction uses one representative in the full equation, including changes to its seven-vector term. We claim one can take
$$
                 C(5)= Z_5^{(1)},\qquad
                 C(6)=P_6^{(2)}+
                    \text{a four-spinor gauge cocycle}.
$$

## Two adjacent equations

Metric covariance and the ordered variation give
$$
\begin{aligned}
 d_g^{\rm spin}Z_5^{(1)}&=-\beta_D Z_5,\\
 d_X Z_5^{(1)}
   &=(d_X Z_5)^{(1)}
      =-(\beta_4 P_6)^{(1)}
      =-\beta_4 Z_6,\\
 d_g^{\rm spin}P_6^{(2)}&=-\beta_D Z_6 .
\end{aligned}
$$
The first and third equations follow by applying $d_g^{\rm spin}$ to one $D_\Psi$ at a time. Each variation replaces the chosen slot by $-\beta D$. In the third equation the unordered choice of two slots and one of them to vary gives each ordered pair exactly once. The second equation uses the full vector action on both parts of the closed metric current. The $C_4$ variation and the metric replacement act on disjoint labeled slots, including when their derivatives are contracted.

By the free equation the actual four-vector differential is the negative of all variations of $Z_5$ except $\beta_D$. Therefore
$$
\begin{aligned}
 d_g^{\rm spin}\big(C(5)-Z_5^{(1)}\big)&=0,\\
 d_X\big(C(5)-Z_5^{(1)}\big)
          +d_g^{\rm spin}\big(C(6)-P_6^{(2)}\big)&=0 .
\end{aligned}
$$
The coefficient at five has thirteen skew arguments. The [degree-thirteen comparison](source-types.md#sections-and-currents) proves vanishing of its degree-five transport cohomology, including all nonquadratic weights. Lift a four-vector transport primitive by a gauge cocycle. Subtract its differential and remove the remaining gauge boundary at five. This leaves the chosen four-vector representative unchanged. Carry the resulting changes to $C(6)$ and to the [two subsequent wall orders](../../eleven.md#a-closed-pair-in-all-grades-at-nine). The second displayed equation then gives the asserted gauge cocycle at six.

## Contact at five

Use the same paired lifts on $C(4)$ as in [the preceding equation](four-vectors.md#the-paired-contact). In $Z_5^{(1)}$ keep the explicit spinor bracket of the marked trace and the spin metric pairing of the new slot. In its parallel closure the spinor matrix on the marked pair is a single skew action and that on the other pair is scalar. Thus with at most five further actions the scalar spin trace is exact. A crossed closure is again an open chain. The increase in differential order on the spin metric slot does not increase the number of Clifford factors.

In these pairings $d_g^{\rm spin}Z_5^{(1)}=-\beta_D Z_5$ uses only the invariant spin metric and the skew representation, so it holds before the trace contraction. The other part of the same source is the free identity for $C(4)$. Apply the [oriented contact identity](jacobi.md#an-arbitrary-four-spinor-input) to the two successive coefficients. Their sum gives
$$
            d_S G(C)=G(\beta Z)\pmod{m-l\ge7}
               \qquad\text{through five vectors},
$$
where $2m$ is the Clifford degree, $l$ the relative momentum order, and $d_S$ the abelian-spinor differential on the output. This includes the terms where the marked product is differentiated, the metric current is cut, or the extra vector is internal to the contact. The two successive pure contractions still cancel by exchange of the two odd operations on inclusive Hessian placements. This proves both identities at five. The homogeneous gauge summand at six is independent of this calculation.
