# The ninth field strength at seventh order

Use the [first four physical equations](through-seven.md#the-physical-equations) with their common lower interaction at unit cubic coupling. For the order-seven residual $R_7$ remove its factor $\lambda u^2$, where $u=\hbar^2$. Use $d_0$ for vector transport and $d_2$ for the substitution of two field strengths into a vector. There are polynomial inputs $Y_w$ on $w$ closed field strengths and $17-w$ positive vector jets satisfying
$$
        d_0Y_w+d_2Y_{w-2}+(R_7)_w=0,\qquad w=1,3,5,7,9,
                 \qquad Y_{-1}=0 .
$$
This includes constant field strengths. In the calculation below the $Y_w$ in this statement are the components **after** the three changes at power seven.

## The bulk term

Let $R_{n,h}$ be the auxiliary bulk defect at determinant order $n$ on $h$ vectors. After the [first projected primitive](../wall/paths/four-spin/ten-bulk.md) one has $R_{11,h}=0$ for $h=1,3,5,7$. With $JX$ the vector Jacobian use the original substitution
$$
          F\longmapsto t\big(D-\tfrac12
                        \operatorname{tr}(\partial JX\wedge\partial JX)\big).
$$
Here $F$ is the bulk field strength, $D$ the metric current. The pure metric projection $\pi_9$ on expressions of degree twenty-seven has output vector count at most nine. In this projection the components at $w=9,\ldots,13$ in the substituted bulk defect give the following multipliers on the polarized gravitational slots after extracting the common power $t^{23}$. Each entry uses the symmetric polarization of the indicated input, with the same trace normalization.

| $w$ | $h$ at input | Gravitational slots | Multiplier |
|---:|---:|---:|---:|
| 9 | 9 | 0 | $1$ |
| 10 | 7 | 1 | $-5$ |
| 11 | 5 | 2 | $55/4$ |
| 12 | 3 | 3 | $-55/2$ |
| 13 | 1 | 4 | $715/16$ |

Indeed the multiplier is $\binom{w}{9}(-1/2)^{w-9}$. The last four terms now vanish. In the wall coefficient itself keep the ten single gravitational replacements of the bulk primitive with six vectors and ten forms. They are at eight vectors. Also keep both [closed changes at ten](../wall/paths/four-spin/nine-joint.md#a-single-closed-adjustment). The eight-metric change affects the defect at seven by $d_2\Delta I_{10,8}$ and at nine by $d_2\Delta I_{10,10}$ with one inverse replacement among eight. The seven-metric change adds its own term $d_2\Delta I_{10,10}$ at nine. For $j$ metric inputs the combined coefficient at $k$ final gravitational slots in the inverse and forward substitutions is
$$
         2^{-k}\sum_{\substack{0\le i\le k\\\text{inverse slots}}}
            (-1)^{k-i}\binom ji\binom{j-i}{k-i}
                    =\binom jk\,2^{-k}(1-1)^k .
$$
At $k=0$ the coefficient is one. This calculation does not cancel a $d_2$ term in the interior.

Use the [lifted identity](../wall/eleven-nine.md#the-two-metric-projections) with these changes included. Write $\widetilde H$ for the formal wall lift, $\Phi_D$ for the metric substitution alone and $U_9$ for the [joint primitive](../wall/paths/four-spin/nine-joint.md). Then
$$
                 d(\pi_9\widetilde H+U_9)=-\Phi_D(R_{11,9}).
$$
The [free-current comparison](../wall/projection.md#returning-to-the-bulk) identifies the gauge cohomology at nine factors with nine arbitrary closed two-forms in gauge degree eighteen. In particular one can subtract full boundaries in order of increasing vector count below eight from the degree-twenty-six primitive. At eight it has a representative on those currents. No term with more vectors can have nine factors. Its transport differential is the displayed right side, so pulling it back with the fixed metric coefficient gives
$$
        d_0\Delta I_{11,8}=-R_{11,9},\qquad
               (h,w,m)_{\rm input}=(8,9,14) .
$$
Here $m$ is the power of the auxiliary parameter $t$. The holomorphic derivative counts including extraction from the potentials are $5\cdot11+8-9=54$ on the input and $55$ in the equation. The correction preserves the earlier equations since $d_0$ preserves $w$ and all other interior changes have higher determinant order.

## The retained physical coefficient

The [determinant-ten extension](through-seven.md#keeping-the-lower-solution) and the preceding two primitives at eleven give the downward closed region
$$
      \{m\le14,\ n\le11\}\ \cup\ \{m\le16,\ n\le10\}.
$$
The relation $2n=m+w-1$ uses the bulk counts. At $m=14$ the five retained odd counts are precisely $w=1,3,5,7,9$. The terms of higher determinant order in the matched sixth-order tails cannot enter these equations. Use the [lower matching](retained.md#retaining-the-fourteenth-power) on this region, including the power-twelve flow against the curvature interaction. The first six orders retain their simultaneous Ward and density lift. No extension at order seven is used here.

Let $A$ be the closed ten-input auxiliary interaction at power seven, and now write $Y$ for the coefficient at fourteen before the odd changes, normalized by the [wall calibration](../wall/initial.md#order-one)
$$
                 \lambda=-t^2/6,\qquad u=-2^{16}\pi^{10}t^6,
                    \qquad \lambda u^2=-2^{32}\pi^{20}t^{14}/6 .
$$
The only odd contribution at power fourteen is the tree of two power-seven terms. The bracket removes one field strength and one vector. Its two ordered inputs are symmetric, cancelling the factor $1/2$ for each unequal pair. Therefore
$$
  d_0Y_9+d_2Y_7+(R_7)_9=
    \frac{6}{2^{32}\pi^{20}}
              \big(\{A_0,A_{10}\}+\{A_2,A_8\}+\{A_4,A_6\}\big).
$$

For $Q=d_0+d_2$ take the [first generator](slab/relative/#simultaneous-primitive) $Z_0+Z_2$ and the [second](quartic/#the-change-of-the-physical-equation) $Z_4$. Denote by $A',A''$ and $Y',Y''$ the corresponding successive changes. Then
$$
 \begin{aligned}
      A'_0=A'_2&=0,\qquad A'_4=A_4-d_2Z_2=d_0Z_4,\qquad
                  A''_6=A_6-d_2Z_4,\\
 \frac{2^{32}\pi^{20}}{6}(Y''_9-Y_9)
        &=\{A_8,Z_2\}+\{A_{10},Z_0\}
                        +\{A_6-\tfrac12 d_2Z_4,Z_4\},\\
 \frac{2^{32}\pi^{20}}6(Y''_7-Y_7)
        &=\{A_6,Z_2\}+\{A_8,Z_0\}+\tfrac12\{A'_4,Z_4\}.
 \end{aligned}
$$
The first flow leaves just $\{A'_4,A_6\}$ in the parentheses of the ninth equation. Since $d_0A_6=-d_2A'_4$ and $d_0d_2Z_4=-d_2A'_4$, the second gives
$$
 \begin{aligned}
 &d_0\{A_6-\tfrac12d_2 Z_4,Z_4\}+\tfrac12 d_2\{A'_4,Z_4\}\\
 &\quad=-\tfrac12\{d_2A'_4,Z_4\}
         -\{A_6-\tfrac12 d_2 Z_4,A'_4\}
         +\tfrac12\{d_2 A'_4,Z_4\}-\tfrac12\{A'_4,d_2 Z_4\}\\
 &\quad=-\{A'_4,A_6\}.
 \end{aligned}
$$
The [third generator](sextic/#the-physical-interaction) satisfies $Q(Z_6+Z_8)=A''$. Its change at power fourteen is $3\{A'',Z_6+Z_8\}/(2^{32}\pi^{20})$ and begins at $6+6-1=11$. Thus $Y_{\rm new}$ after the third change agrees with $Y''$ through nine. In particular
$$
           \boxed{d_0(Y_{\rm new})_9+d_2(Y_{\rm new})_7+(R_7)_9=0}.
$$
The next independent equations are at eleven and thirteen field strengths. The [extension and Ward comparison](../uniform.md) require both before completing order seven.

Run `python3 -IB through-nine.py | cmp - through-nine.log` for the [counts and exact coefficient checks](through-nine.log), including both ordered interaction slots and all three velocities.
