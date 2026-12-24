# The last fixed-count test at order seven

Take unit cubic coupling and the [common solution through eleven](through-eleven.md).
Let $F$ denote the closed two-form, $X$ the divergence-free vector and
$Q=d_0+d_2$ the transport differential plus the substitution
$X\mapsto (F\wedge F)^\sharp/2$ by contraction with the volume form.
Write $R_7$ for the [residual](../filtered.md#the-seventh-order-class)
with the factor $\lambda u^2$ removed. Use $Y$ for the normalized
power-fourteen term and subscripts for form count. We distinguish
the bare auxiliary $Y$ from its physical value $Y+\Delta Y$.

## From the auxiliary equations

At determinant $n=13$, power $m$ of $t$ and defect vector count $h$,
$h+2w=31$ and $h+w=m+4$. There are three retained equations.
The last two columns count holomorphic derivatives including the
extraction from the potentials.
$$
\begin{array}{c|rr|rr|rr}
 m&h&w&h+5&5(m-3)&\text{input}&\text{defect}\\\hline
 12&1&15&6&45&50&51\\
 13&3&14&8&50&53&54\\
 14&5&13&10&55&56&57
\end{array}
$$
Write $R_{n,x}$ for the interior defect on $x$ vectors before the
bulk flows. With both twelfth corrections the first possible counts
at $n=10,11,12$ are $17,11,9$. A tree in the identity for $d_0R_{13,h}$
would require $x=h+2-i$ against a vertex with $i\ge0$ vectors,
so $x\le7$. At two loops a lower defect at eleven needs eleven
vector cubics, giving at least $11+22-13=20$ vectors on the output.
At ten, at most one of the eleven ordinary vertices can have positive
determinant, leaving at least $17+20-13=24$. All earlier defects
are zero, and reflection eliminates odd loop numbers. Thus
$d_0R_{13,h}=0$ at the three counts. At the first two use
[fixed-count vanishing](../wall/extension.md) in ordinary vector
degree six and eight, at eight with $14=10+4$. Add the primitives
with cancelling sign.

If only the **physical** eleven-form equation was used, $R_{12,5}$
may remain. It does not enter $h=1,5$ since $i=0,4$ at determinant
one. It can enter $h=3$, so do not infer the odd equation in this
case. Keep the even equations. In
$$
 \{n\le13,\ m\le14\}\ \cup\ \{n\le10,\ m\le16\}
$$
neither omitted odd position $(12,13),(13,13)$ can feed a retained
even one. Such a term would have to add one power of $t$ and at most
one determinant, with no loop. There is no power-one vertex or
generator at $n=0,1$, by [initialization](../wall/initial.md)
and the [first six flows](../wall/branch.md#the-first-six-powers).
This applies also to the linear variation of the defect.

Use the same generator flows on this larger region. In particular
keep the power-twelve adjustment at $w=13$, **both** its
$d_2$ change at $(13,12)$ and its tree with the one-form component
of $\lambda J$ at $(13,14)$. At $w=15$ the difference of the two
power-twelve choices is now $d_0$-closed because they agree through
$w=13$. Its integrated vector count is zero, ordinary count five and
principal weight $45$. The [translation comparison](../wall/branch.md#translation-comparison-at-fixed-count)
and fixed-count vanishing make this difference zero, since an
integrated primitive would have vector count $-1$. Hence the same
six lower physical coefficients enter all equations.

Put $u=\hbar^2$, $\lambda u^2=-2^{32}\pi^{20}t^{14}/6$.
Before removing the power-seven interaction $A$, sewing two
odd powers at fourteen is possible only on a tree with two copies
of $A$. A tree removes one form and one vector. The new equation is
$$
 d_0Y_{13}+d_2Y_{11}+(R_7)_{13}
  =\frac{6}{2^{32}\pi^{20}}
         \big(\{A_4,A_{10}\}+\{A_6,A_8\}\big).
$$
This identity is conditional on the auxiliary equation at $(13,14)$.
For the [three changes](sextic/#the-physical-interaction)
$Z_0+Z_2,Z_4,Z_6+Z_8$, write
$A''_6=A_6-d_2Z_4=d_0Z_6$. The accumulated changes are
$$
\begin{aligned}
 \frac{2^{32}\pi^{20}}6\Delta Y_{11}
   &=\{A_{10},Z_2\}+\{A_8,Z_4\}+\tfrac12\{A''_6,Z_6\},\\
 \frac{2^{32}\pi^{20}}6\Delta Y_{13}
   &=\{A_{10},Z_4\}
       +\tfrac12\big(\{A''_6,Z_8\}+\{A_8,Z_6\}\big).
\end{aligned}
$$
Indeed the first change cannot reach thirteen. The second leaves the
source $6\{A''_6,A_8\}/(2^{32}\pi^{20})$. In the last change,
using $A_8=d_2Z_6+d_0Z_8$ and $Q A''=0$, one has
$$
 d_0\big(\{A''_6,Z_8\}+\{A_8,Z_6\}\big)
   +d_2\{A''_6,Z_6\}=-2\{A''_6,A_8\}.
$$
In particular the $d_2$ image of the eleven-form change is required.

## Physical criterion without an auxiliary extension

Write $Y^{\rm phys}=Y+\Delta Y$ at the known counts. Define
$$
 C_{13}=(R_7)_{13}+d_2Y^{\rm phys}_{11}.
$$
Then $d_0 C_{13}=0$ by $QR_7=0$, the eleven-form equation and
$d_2^2=0$. This uses no auxiliary power at determinant thirteen.
For a fixed $Y^{\rm phys}_{11}$ the remaining condition is
$[C_{13}]=0$ in $H^{10}(d_0)_{55,13}$, where the indices give
ordinary principal weight and form count. With the coefficients
through nine fixed and eleven free, it is exactly
$$
 [C_{13}]=0\quad\text{in}\quad
 \operatorname{coker}\!\left(
 H^{11}(d_0)_{55,11}\xrightarrow{\,d_2\,}H^{10}(d_0)_{55,13}
 \right).
$$
Indeed one can add an arbitrary $d_0$-cycle on eleven forms and
six integrated vectors. Its image changes $C_{13}$ by $d_2$ of
that cycle. Boundaries give boundaries since the differentials
anticommute. The translation comparison intertwines these maps.
Once the displayed test holds choose the sign of the cycle to
cancel the class and solve $d_0Y^{\rm phys}_{13}=-C_{13}$ for
the changed representative.

The remaining equations have the following data at principal
weight $55$. Here $h$ again counts defect vectors.
$$
\begin{array}{c|rr|r|rr}
 n&h&w&h+5&\text{input derivatives}&\text{defect derivatives}\\\hline
 14&3&15&8&57&58\\
 15&1&17&6&58&59
\end{array}
$$
At fifteen $15=11+4$, so [extension](../uniform.md#one-more-strict-order)
gives both equations. No vector remains for $d_2$ on the last
input. The [Ward comparison and density lift](../uniform.md)
then apply, restoring $g^{2+(w-1)/2}$ on the normalized seventh
coefficient. No vanishing of the displayed cokernel is assumed.
