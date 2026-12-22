# Thirteen vectors and five metric currents

For the [actual determinant-eight defect](fifth.md#keeping-the-internal-spinors) after the indicated bulk adjustment, the formal lift of its order-one insertion has
$$
                       [\pi_5 T(P,Z)]=0 ,
$$
where $\pi_5$ selects products of five cyclic Lie-degree-two factors. The full vector range is used on the input. Consequently $R_{9,13}$ on five arbitrary closed two-forms can be removed after the [eleven-vector correction](spin-six.md#bulk-correction).

## The possible two-spinor marks

Use the [unrestricted lift](spin-lift.md) and subtract the metric completion $Z_D$ of the [pure term](spin-reduction.md#the-pure-terms). All its contacts retain a fourth trace. The only source in the resulting equation for $Z$ is $-\beta_4P$. Apply the [singleton contraction](spin-reduction.md#removing-the-spinor-derivatives) without either cutoff. This leaves only undifferentiated spinors, exterior triples and quintuples and the two closed currents. In particular the coefficient differential is point transport. The reduction subtracts boundaries, which change the contact only by boundaries by the [formal identity](spin-contact.md).

A retained fourth trace again makes the contact vanish after projection. Denote the numbers of triples, quintuples and two-form currents by $b,c,s$. We have
$$
         2+h+3b+5c+2s=20,\qquad b+c\text{ odd},\qquad
         0\le c\le1,\qquad s+\left\lfloor\frac{b+c+5}{2}\right\rfloor\ge5.
$$
For $b+c\ge5$ one necessarily has $h+s<5$ and $b+c+s<8$, excluded by [width](spin-reduction.md#the-two-filtrations). For $b+c=3$ the full list after the same test is
$$
\begin{array}{c|ccc}
 h & b&c&s\\\hline
 1&3&0&4\\
 3&3&0&3\\
 5&3&0&2\\
 7&3&0&1\\
 3&2&1&2\\
 5&2&1&1
\end{array}
$$
All these coefficients are closed since the source has just one path. At one vector remove the row by [point scaling](marked-scaling.md#point-assertion). The first three-vector row is a boundary by the [three-triple calculation](spin-three.md). The other three-vector row has width at most five before adding two horizontal current strips, hence third row at most five. Its required vector weight has at least four positive entries, impossible with three vector arguments.

In each remaining row there are at most two initial cycles. To obtain at least three more, a separate path with just one extra matrix gives a completely symmetric trace of degree four or six and vanishes after projection. Avoiding this would need at least six matrices if the paths lie in three different cycles. If two paths are together, they need at least two matrices there, two on the remaining path and two in the third cycle. If all three paths are together, that cycle needs three matrices and the other two cycles need four more. At most five are available. Thus all the contacts with three paths are removed.

## The remaining cuts

Each free quintuple uses the [oriented primitive with zero source](spin-seven.md#the-higher-symbols-and-the-two-cuts). For the single triples retain also the coefficient equations with spectator four-forms. The same argument as for [the two distinct cuts](spin-six.md#spinor-terms-and-cuts-on-different-traces) works for any projection. Vary all four-forms in $P$, integrating by parts off the varied factor. Its coefficient $\alpha$ and the triple coefficient $\omega$ satisfy $\nabla\omega=\partial\alpha$. This holds for all the currents before specialization by the unrestricted lift.

A pure loop with no cut on a four-form retains such a trace. If two four-forms are present they must both be cut. Evaluate the oriented identity with all four-forms dynamical and the metric currents independent. For a single four-form it gives the same-factor cut and the spinor contact. For two four-forms it includes both orders of the different cuts, and every same-factor cut retains the remaining fourth trace. To include a cut on the metric current, subtract this identity from its counterpart with all currents dynamical. The difference gives the mixed derivative with the first cut on a four-form. Its negative formal transpose gives the other order with equal wheel. Every term from varying the unmarked total wheel retains a fourth trace as in the [tangent identity](oriented.md#the-primitive). Trees also retain such a trace. Thus the projected contact is a total boundary.

## Bulk correction

Recompute the [ninth equation](fifth.md#the-ninth-equation) modulo at least fourteen vector arguments. Its only remaining bulk input is $R_{9,13}$ evaluated on five metric currents. Lift the identity by the [degree-twenty-three calculation](nine.md) before projecting. The five-factor comparison identifies the primitive with one on five free closed two-forms and twelve vectors. Its differential at thirteen vectors supplies the unrestricted correction and preserves all preceding equations.
