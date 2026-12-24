# The next tenth-determinant equations

Take the same lower solution as in [the three retained equations](retained.md). The determinant-ten bulk equations can be extended through auxiliary power sixteen, preserving the solution through determinant eleven at powers at most twelve. At power fourteen this gives one further equation, on seven arbitrary closed two-forms and eleven positive vector jets.

## Four projections of the ninth wall insertion

Let $P,Z$ be the [closed pair in all grades at nine](../wall/eleven.md#a-closed-pair-in-all-grades-at-nine). Use the [removals through four vectors](../wall/paths/lower-nine/) and the [five-vector representatives](../wall/paths/four-spin/multi-five.md) already used in the [eleventh equation](../wall/paths/four-spin/next-projection.md). Thus $P$ starts with six vectors and has a fourth trace in every term. The quadratic spinor coefficient $Z$ starts with five. After separating the metric completion of $P$, take the [undifferentiated representatives](../wall/paths/spin-reduction.md#removing-the-spinor-derivatives) at all vector degrees. In that argument the homotopy replacing a singleton by a derivative on the spinor preserves the filtration index $L$. Here the pair equation holds in every grade, so apply the contraction on every successive $L$ and keep its induced lower terms. There is a finite derivative bound at this determinant order. The operation is a change by a boundary in the spinor complex. It changes the pure contact by a boundary by the first derivative identity. Their point transport equation has a source only on single triples. At five vectors every term with several paths has been removed.

Write $V=T^{[0]}(P,Z)$ for the pure reflection-even contact and $\pi_j$ for projection to $j$ cyclic Lie-degree-two factors. The [formal contact identity](../wall/paths/spin-contact.md) gives $dV=0$ before projection. We claim
$$
                         [\pi_j V]=0,\qquad j=5,6,7,8 .
$$

A tree, a spinor contraction on the metric completion, or a spinor loop retaining a fourth trace has zero projection. For the remaining spinor terms count $h$ vector arguments, $s$ metric currents, $b$ exterior triples and $c$ exterior quintuples. Then
$$
    h+2+3b+5c+2s=22,\qquad b+c\text{ odd},\qquad c\le1 .
$$
For several paths $h\ge7$. This leaves exactly
$$
 (h,b,c,s)=(7,2,1,1),(7,3,0,2),(9,2,1,0),(9,3,0,1),(11,3,0,0).
$$
Each needs at least three additional cycles to reach five. A new cycle containing $i$ paths requires at least $i$ new matrices because exterior ends cannot contract among themselves. A cycle without paths needs two matrices. For one path and one matrix, cyclicity gives a symmetric fourth or sixth trace and hence zero projection. Every contributing cycle therefore requires at least two new matrices. The hexagon supplies at most five, excluding all these terms.

For the pure cuts let $r$ count fourth traces, so $h+2s+4r=22$ and $h\ge6$. All fourth traces must be hit. Cutting one trace twice gives at most $s+r+1$ traces and joining two gives at most $s+r-1$. For at least five traces the possibilities are
$$
\begin{array}{c|l}
 \text{cut} & (h,s,r)\\\hline
 \text{same fourth trace} & (6,6,1),(8,5,1),(10,4,1),(12,3,1)\\
 \text{two fourth traces} & (6,4,2)\\
 \text{fourth trace and metric current} & (6,6,1),(8,5,1).
\end{array}
$$
For seven or eight traces only $(6,6,1),(8,5,1)$ on the first line are needed. Their single-triple partners have $(h,s)=(5,6),(7,5)$.

For every pure input vary all fourth traces and move derivatives off the varied argument. The variation is $\int\alpha\wedge\delta C_4$, and the single-triple coefficient $\omega$ satisfies $\nabla\omega=\partial\alpha$ by the spinor equation. Use the [oriented wheel identity](../wall/paths/oriented.md#the-primitive)
$$
 \mathcal W'_R(M_{\partial\alpha})+J_\omega\mathcal W(R_S)
     =d\mathcal W'_R(M_\omega)
         +J_\omega\big(\mathcal W(R)+\mathcal W(R_S)\big).
$$
The last term pairs the triple with one more gauge jet, giving a symmetric fourth trace. For a free quintuple the [same identity with zero source](../wall/paths/spin-seven.md#the-higher-symbols-and-the-two-cuts) gives a symmetric sixth trace. Both have zero projection.

Apply the identity first with the fourth traces dynamical and metric currents independent. This includes both orders of the two fourth-trace cuts. Subtract this identity from its version with the metric currents also dynamical after specializing the independent currents. The spinor contacts cancel, giving a primitive for the mixed cut with first variation on the fourth trace. The reverse order gives the same wheel by [formal transpose and orientation reversal](../wall/paths/spin-six.md#spinor-terms-and-cuts-on-different-traces). This accounts for all rows, including the equation on a triple with an intact fourth trace. The changes in this projection calculation are boundaries in the projected complex.

## Keeping the lower solution

Before any projection use the complete order-ten wall identity. At nine the bulk defect vanishes in all vector degrees. At eight both defects vanish. Consequently $d_0 R_{10}=0$ and for any formal lift of the even pure tenth defect the expression
$$
                        d\widetilde H_{10}+V+\Phi(R_{10})
$$
is a closed trace-kernel element. Here $\Phi$ includes the gravitational shift. One can retain all vector degrees in this identity by computing the unrestricted defect with any unassigned order-ten inputs set to zero. The [degree-twenty-five vanishing](../wall/paths/higher/integrated.md) supplies a kernel primitive. Subtract it from the lift.

The [previous solution](../wall/ten.md#reduction-to-the-eighth-wall-equation) has removed $R_{10,h}$ through $h=7$. In descending order of $j$ use
$$
\begin{array}{c|rrrr}
 j &8&7&6&5\\\hline
 h=25-2j&9&11&13&15\\
 m=21-j&13&14&15&16 .
\end{array}
$$
At each step all contributions to $\pi_j\Phi(R_{10})$ from larger field-strength counts have already vanished. Smaller counts cannot give $j$ metric factors. If $dU_j=\pi_j V$, then
$$
                 d(\pi_j\widetilde H_{10}+U_j)=-\Phi_D(R_{10,h}) .
$$
The [free-current comparison](../wall/projection.md#returning-to-the-bulk) gives a polynomial bulk primitive with $h-1$ vectors and $j$ closed two-forms. Add it with the cancelling sign and recompute the tenth defect, including every gravitational replacement, before decreasing $j$.

The [closed adjustment at ten](../wall/paths/four-spin/next-projection.md#pure-part-of-the-tenth-defect) on nine or more factors stays fixed. It does not change $R_{10}$. All new corrections start at power thirteen. Thus after projection to the bulk they leave the earlier eleventh equations through power twelve unchanged. Equivalently, any new order-ten interaction has at least eight vectors, and its insertion with an order-one bulk cubic cannot enter the eleventh defect through five vectors. This proves the simultaneous truncation
$$
           \{m\le12,\ n\le11\}\ \cup\ \{m\le16,\ n\le10\}.
$$
Here $n$ is determinant order and $m$ is the auxiliary power. Apply the [same matching and generator flows](retained.md#retaining-the-fourteenth-power) in this downward closed region.

## The physical equations

Use $A$ for the closed ten-input coefficient at power seven and $Y$ for the normalized seventeen-input coefficient at power fourteen. The new component before the odd change is
$$
 d_0Y_7+d_2Y_5+(R_7)_7=
 \frac{3}{2^{32}\pi^{20}}
 \left(2\{A_0,A_8\}+2\{A_2,A_6\}+\{A_4,A_4\}\right).
$$
Indeed the only odd contribution is the tree at powers seven and seven. Each contraction removes one form slot and one vector slot.

The [simultaneous primitive](slab/relative/#simultaneous-primitive) supplies a single power-seven generator $Z_0+Z_2$ satisfying
$$
            A_0=d_0 Z_0,\qquad A_2=d_2 Z_0+d_0 Z_2 .
$$
Here $Z_0,Z_2$ denote the bulk primitives by form count, independently of the wall spinor notation above. The changed coefficient has $A'_0=A'_2=0$ and $A'_4=A_4-d_2Z_2$. For $Y'=Y+\Delta Y$ the [power-fourteen change](retained.md#the-first-physical-equation) gives
$$
\begin{aligned}
 \frac{2^{32}\pi^{20}}{6}\Delta Y_1
   &=\tfrac12\big(\{A_0,Z_2\}+\{A_2,Z_0\}\big),\\
 \frac{2^{32}\pi^{20}}{6}\Delta Y_3
   &=\tfrac12\{A_2,Z_2\}+\{A_4-\tfrac12d_2Z_2,Z_0\},\\
 \frac{2^{32}\pi^{20}}{6}\Delta Y_5
   &=\{A_4-\tfrac12d_2Z_2,Z_2\}+\{A_6,Z_0\},\\
 \frac{2^{32}\pi^{20}}{6}\Delta Y_7
   &=\{A_6,Z_2\}+\{A_8,Z_0\}.
\end{aligned}
$$
These are the terms of $\{A-\tfrac12 Q(Z_0+Z_2), Z_0+Z_2\}$ by form count. In particular
$$
 d_0\Delta Y_5+d_2\Delta Y_3
    =-\frac{6}{2^{32}\pi^{20}}
                 \big(\{A_0,A_6\}+\{A_2,A_4\}\big).
$$
By the same derivation identity,
$$
\begin{aligned}
 d_0Y'_1+(R_7)_1&=0,\\
 d_0Y'_3+d_2Y'_1+(R_7)_3&=0,\\
 d_0Y'_5+d_2Y'_3+(R_7)_5&=0,\\
 d_0Y'_7+d_2Y'_5+(R_7)_7
      &=\frac{3}{2^{32}\pi^{20}}\{A'_4,A'_4\}.
\end{aligned}
$$
The first three equalities hold for the same lower solution on arbitrary positive vector jets and closed field strengths, including constants, at unit cubic coupling. They need only the [earlier truncation](retained.md). The seven-field-strength source is now the square of the closed $A'_4$.

The [strict bracket and quadratic transport](quartic/) give $A'_4=d_0Z_4$. Flow by $-t^7 Z_4$ after the first change. Since $A'_0=A'_2=0$, nothing changes through five field strengths. At seven,
$$
\begin{aligned}
 Y''_7&=Y'_7+\frac{3}{2^{32}\pi^{20}}\{A'_4,Z_4\},\\
 d_0\{A'_4,Z_4\}&=\{d_0 A'_4,Z_4\}-\{A'_4,d_0 Z_4\}=-\{A'_4,A'_4\},\\
 d_0Y''_7+d_2Y''_5+(R_7)_7&=0 .
\end{aligned}
$$
Thus all four equations hold simultaneously. The [two successive changes](quartic/#the-change-of-the-physical-equation) remove the odd square also at nine. The [determinant-eleven projection](through-nine.md) supplies $Y_9$ with these changes.

[Projection and coefficient checks](through-seven.py) · [Output](through-seven.log)

~~~sh
python3 -IB through-seven.py | cmp - through-seven.log
~~~
