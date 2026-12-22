# The nine-field-strength equation at sixth order

In the [sixth-order system](../sixth.md) the next equation has seven vectors, nine field strengths and determinant order ten. We keep the [double truncation](../sixth.md#matching-the-two-higher-primitives), increasing its upper determinant limit to ten. At this order write $R_{10,h}$ for the bulk defect with $h$ vectors. Let $w$ count field strengths and $m$ the power of the auxiliary parameter. The retained counts are
$$
\begin{array}{c|rrrr}
 h&1&3&5&7\\
 w=(25-h)/2&12&11&10&9\\
 m=21-w&9&10&11&12\\
 \text{ordinary vector degree}&6&8&10&12\\
 \text{ordinary principal weight}&30&35&40&45
\end{array}
$$
The auxiliary odd powers are retained until the bulk comparison.

## The first two components

Use the [ninth bulk solution](paths/spin-seven.md#the-ninth-bulk-equation) through nine vector arguments. For each $h\le7$ in the table the interior identity gives $d_0R_{10,h}=0$, where $d_0$ is vector transport. Indeed at determinant order ten, the earlier defect could occur only in a one-loop insertion or with one order-one vertex in a tree. The interior one-loop insertion is zero by reflection. The tree requires $R_{9,h+2}$ for the three-potential vertex and $R_{9,h-2}$ for the one-potential curvature vertex, both zero. Here the equation for $d_0 R_{10,h}$ has $h+1$ vectors. All lower determinant orders vanish.

At $h=1$ apply the [extension theorem](extension.md) in vector degree six. At $h=3$ use $11\le7+6$ and $11\equiv7\bmod2$ in vector degree eight. Both components have primitives by the [translation comparison](branch.md#translation-comparison-at-fixed-count). Add the corresponding order-ten bulk inputs. Their only contribution at this order is their own vector differential. This removes the first two entries without changing the two others or any earlier order.

## What the next wall equation must control

Denote by $H_n$ the wall defect and use the [local heat identity](heat.md#the-two-identities). Write $d$ for the order-zero wall derivative on a wall insertion, $T$ for its [order-one part](inserted.md#three-operations) and $T_2$ for the determinant-order-two part. The latter includes all contact graphs of this degree, with the lower interactions fixed. Since the bulk equation is independent of wall inputs, the wall component of the identity through seven vector arguments becomes
$$
                 d H_{10} + T H_9 + T_2 H_8 + \Phi(R_{10})=0,
$$
where $\Phi$ is the initial current substitution, including the gravitational term.

Indeed there is no wall input at order one. A ninth bulk defect in a tree at order ten would need that input. In a loop containing $R_{9,x}$ it has $x\ge11$ vector arguments. With $b$ bulk vertices, all other bulk vertices have two vector arguments and there are at most $b$ bulk-to-bulk edges. Only those edges can consume bulk vectors. Thus at least $x+2(b-1)-b\ge10$ vectors remain. This also shows why no extra assumption on a ninth bulk coefficient of higher vector degree enters the displayed equation. The [six-current test](paths/spin-six.md) goes further than needed for this exclusion.

The relation at order nine contains $T H_8$. Thus it does not generally make $H_9$ closed. To use the [degree-twenty-five trace comparison](paths/higher/integrated.md) one must control the **joint** insertion $T H_9+T_2H_8$, or solve the earlier wall equations themselves. In particular the order-one projection for a cocycle cannot be applied to $H_9$ without this step. After the first two corrections, at five vectors the bulk test is on ten metric currents. At seven vectors the gravitational replacement of one current in the five-vector term is also present until that term has been removed.

## What the integrated trace comparison gives

If the joint insertion admits a closed lift to formal skew traces through seven vector arguments, lift the reflection-even restriction of $H_{10}$ as a cochain in that range. The current substitution on the two remaining $d_0$-closed bulk terms has a closed formal representative by the current identity. The error in the lifted equation is a cocycle of degree twenty-five in the kernel of evaluation. By the [integrated calculation](paths/higher/integrated.md) it has a primitive in that kernel. Subtracting the primitive gives the formal equation with the prescribed joint insertion. This step therefore adds no further ambiguity to the ten- and nine-current projection tests. It does not by itself provide the closed lift of the insertion.

## Reduction to the eighth wall equation

Use the [joint solution through determinant eight](full-eight.md) in the [strict wall complex](heat.md). This solves the nine-field-strength equation at sixth order as follows. The proof requires no ninth wall counterterm on all exceptional colours.

**Choosing the ninth bulk term.** Compute the ninth defects for this choice at eight. Since $H_8=R_8=0$, the equation is $dH_9+\Phi(R_9)=0$ without an earlier insertion. Use the [degree-twenty-three kernel comparison](paths/nine.md#consequence-for-the-bulk) to remove the entire bulk defect. Recompute $H_9$. It is now an actual exceptional cocycle of degree twenty-two.

On the reflection-even skew restriction, the discrepancy of any trace lift lies in the same degree-twenty-three kernel. Subtract a kernel primitive to obtain a closed formal lift. Use the [cyclic comparison](paths/fifth.md#the-change-of-the-eighth-bulk-input) to write it up to a boundary in the two closed currents $D,C_4$ and the vectors. Each pair of multiplicities is separately transport closed. Invert the current substitution on the part containing only metric two-forms and vectors. As in the [seventh-order calculation](full-seven.md#a-closed-change-of-the-bulk-input), this uses the shift by the gravitational two-form, now with
$$
                   t^{h+w-3}t^w=t^{19},\qquad h+2w=22 .
$$
Add the cancelling closed bulk term at nine. It leaves $R_9=0$. Recompute higher defects with this change.

**Both internal blocks.** As in the [eighth-order construction](paths/fifth.md#keeping-the-internal-spinors), extend the evaluated pure primitive by projection onto the skew gauge slots and subtract its full order-zero differential from $H_9$. In the consistency equation this just changes $H_{10}$ by a cochain, by $dT+Td=0$ with the sign of the [left insertion](inserted.md#consistency-through-five-vectors). Retain the changed spinor Hessian. The resulting reflection-even restriction has a formal representative $P$ with a fourth trace in each monomial. The [two-spinor comparison](paths/spin-nine/#passing-to-actual-spinor-coefficients) supplies its partner $Z$ with
$$
                    dP=0,\qquad d_S Z+\beta P=0\pmod{f\ge7}.
$$
In particular the outgoing vector equation at eight is available. Set $V=T(P,Z)$. It includes the full even half-spinor trace. By the [formal identity](paths/spin-contact.md) and the [two projections](paths/spin-nine/contact.md),
$$
               dV=0,\qquad \pi_{10}V=dU_{10},\qquad \pi_9V=dU_9
$$
through seven vectors. The primitives here are formal traces. The closed lift is obtained before taking either projection. There is no second-order insertion since $H_8=0$.

**Two successive bulk changes.** Reapply the [first two components](#the-first-two-components) with this ninth-order choice. In the quotient through seven vectors the lift of the remaining equation has a closed trace error of degree twenty-five. Remove it by the [integrated trace comparison](paths/higher/integrated.md#return-to-the-trace-kernel). At five vectors only $R_{10,5}$ with ten gauge currents enters. In fact the projection to ten cyclic factors throughout the quotient gives
$$
            d(\pi_{10}\widetilde H+U_{10})=-\Phi_D(R_{10,5}),
$$
where $\widetilde H$ is the corrected lift and $\Phi_D$ retains the gauge parts of all currents. The gravitational replacement in this bulk term gives just nine gauge currents and does not enter this projection. By the [free-current comparison](projection.md#returning-to-the-bulk) there is a polynomial primitive with four vectors on ten arbitrary closed two-forms. Change the tenth bulk term with the cancelling sign, so $R_{10,5}=0$.

Recompute $H_{10}$, including the gravitational change at seven vectors, and repeat the lift. The lower pair has not changed. Now the nine-factor equation has only $-\Phi_D(R_{10,7})$ on the right and the same $U_9$ on the left. Its six-vector primitive removes $R_{10,7}$. Both transport equations at their specified vector degrees are unrestricted, since the transport differential increases vector degree by one. This solves the simultaneous truncation through power twelve and determinant order ten.

**Physical coefficients.** Apply the [matching of the two higher primitives](../sixth.md#matching-the-two-higher-primitives) on this larger quotient. At power eight all counts are present. At power ten the available counts are $1,3,5,7,9,11$, so only the last count thirteen needs the extension at ordinary vector degree six. Include the changes induced by both generator flows at power twelve. After division by the coefficient of $u^2$ the counts there are $1,3,5,7,9$. In particular the ninth component is
$$
                 d_0(I_6)_9=-(R_6)_9-d_2(I_6)_7 ,
$$
where $R_6$ is the physical [sum of seven insertions](../sixth.md). All changes from order eight onwards use this one solution. In particular the ninth-order wall defect in the insertion is computed after the eighth-order bulk change.
