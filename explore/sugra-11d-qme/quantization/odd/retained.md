# Three equations with the same lower solution

Take unit cubic coupling, $u=\hbar^2$, $\lambda=-t^2/6$ and $u=-2^{16}\pi^{10}t^6$ as in the [wall calibration](../wall/initial.md). Use $Q=d_0+d_2$ on the integrated polynomial symbols with positive vector jets and closed field strengths, including constants. The vector action $d_0$ preserves their count $w$ and $d_2$ raises it by two. Write $R_7$ for [the physical residual](../filtered.md#the-seventh-order-class) with its factor $\lambda u^2$ removed.

For a common solution through six with the prescribed first three corrections there is a **single** auxiliary ten-input interaction $A$ with $QA=0$, and there are polynomial components $Y_1,Y_3,Y_5$ of a seventeen-input interaction. Subscripts on these interactions denote field-strength count. They satisfy
$$
\begin{aligned}
 d_0Y_1+(R_7)_1&=\frac{6}{2^{32}\pi^{20}}\{A_0,A_2\},\\
 d_0Y_3+d_2Y_1+(R_7)_3
   &=\frac{3}{2^{32}\pi^{20}}\big(2\{A_0,A_4\}+\{A_2,A_2\}\big),\\
 d_0Y_5+d_2Y_3+(R_7)_5
   &=\frac{6}{2^{32}\pi^{20}}\big(\{A_0,A_6\}+\{A_2,A_4\}\big).
\end{aligned}                                                     \tag{1}
$$
Here the bracket is the integrated bulk tree sewing. The identities include the four-loop contact with one curvature insertion. No solution through determinant thirteen is assumed. In particular $A_0=d_0 Z$ would suffice for the first physical equation, whereas deleting $A_0$ alone would leave the self-pair of $A_2$ in the second.

## Retaining the fourteenth power

For an auxiliary term let $m$ be its power of $t$ and $n$ its determinant order, so $2n=m+w-1$. Use the union
$$
  \{m\le12,\ n\le11\}\quad\cup\quad\{m\le14,\ n\le9\}.
$$
Both indices add on a tree and increase further on a loop. Thus the complement is an ideal for all operations, including an insertion of a generator. The [ninth bulk construction](../wall/ten.md#reduction-to-the-eighth-wall-equation) solves the ninth equation in **all** vector degrees by the [degree-twenty-three calculation](../wall/paths/nine.md#consequence-for-the-bulk). Its later change at nine is closed in that entire order. The [construction at eleven](../wall/eleven.md#the-eleven-current-projection-and-the-bulk-term) uses this same choice and changes only higher bulk orders, or changes the lower ones by the indicated closed changes with the induced terms. In particular components above the power-twelve cutoff at nine are available. If a change at nine is specified only through twelve, its closure there is for $d_0$, which preserves $m$ at fixed $n$, so one can retain the other components. At thirteen and fourteen the extra bulk equations are
$$
 \begin{array}{c|ccc}
             & n=7 & n=8 & n=9\\ \hline
  m=13\ (h,w)&(15,2)&(13,4)&(11,6)\\
  m=14\ (h,w)&(17,1)&(15,3)&(13,5)
 \end{array}
$$
where $h$ counts vectors in the **defect**. At $m=13$ there is also $(17,0)$ at $n=6$.

Apply the [generator changes through six powers](../wall/branch.md#the-first-six-powers) in this larger quotient. Do the [fourth and fifth matching](../sixth.md#matching-the-two-higher-primitives) there as well. At $m=12$ complete the two tail equations and take a Ward primitive as in [the sixth-order construction](../sixth.md#ten-constant-two-form-equations). To preserve the next equations choose its class correctly. The difference from the completed primitive is closed. The [translation comparison](../uniform.md#a-common-tower-of-representatives) at fifteen inputs and weight 55 represents this difference by a closed Ward term modulo a $Q$-boundary. Add this term with the matching sign and implement the remaining boundary by the full power-twelve flow. In particular its tree with $\lambda J$ at fourteen is retained. The two added tail components have determinant orders twelve and thirteen and cannot enter the new equations. This gives exactly the same lower solution in every term of (1), allowing the simultaneous density lift and regular restoration of the cubic coupling through six.

The first surviving odd power is seven. Its entire equation is closedness, since a loop adds at least six powers and no lower odd term remains. The input has $h+w=10$, $0\le w\le10$ even, and $n\le8$. At fourteen the only occurrence of odd powers is the pair $(7,7)$ on a tree. Dividing the interaction at fourteen by the coefficient of $\lambda u^2$ in that power gives $Y$. The factor on its right side is
$$
                 -\frac{t^{14}}{2\lambda u^2}
                    =\frac{3}{2^{32}\pi^{20}}.
$$
A bracket of counts $i,j$ has count $i+j-1$. Both orderings agree on interaction inputs. This proves (1).

If $A_0=d_0Z$, use the generator $-t^7Z$ with $Z$ pure in vectors. In the new ten-input term $A_0$ is zero and $A_2$ is replaced by $A_2-d_2Z$. The flow changes no lower even coefficient through twelve, since its power is odd and the first available odd partner has power seven. Its full power-fourteen change is included in the new $Y$. This proves the sufficiency claim. A count-one equation is on all jets and still leaves the higher counts to be solved.

## The remaining comparison at the two ends

The [interval calculation](slab/order.md#deleting-the-first-odd-pure-vector-term) uses the restriction of this choice before matching powers eight and higher. The order-three defect after deleting $t^7A_0$ is $-2t^6 A_0$. Take the [orthogonal comparison theory](type-i/initial.md) and [differentiate all higher vector slots](type-i/positivity.md). The [colour comparison](type-i/comparison.md) matches its two lower source projections with those of the interval. At $t=1$, let $U_0,U_2$ be the order-three interval interaction minus the changed orthogonal one at gauge counts zero and two. With $P$ the gauge current, $G$ the gravitational shift and $\delta=d_{\rm Lie}-G\partial_b$ in the conventions of that comparison,
$$
                 \delta U_0=-2 A_0,\qquad
                 \delta U_2+P\partial_b U_0=0.                 \tag{2}
$$
The $b$ slots are the odd harmonic two-forms on the fivefold. In (2) the two-gauge term may have arbitrary positive gauge jets, with its colour metric removed. The first identity alone allows the gravitational substitution in a term linear in $b$. Thus it does not say that $A_0$ is a vector boundary.

One sufficient test uses the two-gauge quotient by the image $P\partial_b$ of the zero-gauge terms. Its differential is $\delta$ since it anticommutes with $P\partial_b$. If the class of $U_2$ is zero there, write $U_2=\delta W_2+P\partial_b W_0$. Then $P\partial_b(U_0-\delta W_0)=0$ by (2). A gauge pair with momentum sum fixed supplies an arbitrary potential for one closed two-form. Polarizing the alternating $b$ slots therefore forces $U_0-\delta W_0$ to have no $b$ dependence. Its vector differential is $-2A_0$. This is a sufficient criterion, without any assumption that the quotient cohomology vanishes.

[Coefficient checks](retained.py) · [Output](retained.log)
