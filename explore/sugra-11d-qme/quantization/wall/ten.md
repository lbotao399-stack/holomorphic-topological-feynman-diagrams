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
