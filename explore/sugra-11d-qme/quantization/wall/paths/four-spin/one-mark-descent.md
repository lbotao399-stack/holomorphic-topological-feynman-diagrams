# The single fourth trace, triple and quintuple at nine

Use the [explicit bracket variations](five-source.md#the-two-explicit-variations)
and the [free four-vector equation](four-vectors.md). Write
$Q=[\Psi,\Psi]/2$ for the spinor bracket and $F=\partial A$ for the
exterior derivative of the skew ghost. Use the symmetrized vector trace
$B_j=[Q,F,\ldots,F]_{j+1}$ with $j$ letters $F$,
and let $E_j=[Q,Q,F,\ldots,F]_{j+2}$ with $j$ such letters.
The following reduction uses the [labelled point calculation](labelled/).
Here $s$ is the number of two-form arguments, $h$ the vector degree,
and $p$ the rank of the **complementary** undifferentiated covariant
exterior test, dualized by the fixed volume. The derivative count
including the test is $45+h$. The point groups vanish at
$$
                    (s,h,p)=(6,4,1),(6,3,0),(5,4,3),(5,3,2).
$$
The remaining point groups in the two descents have degree at most two.
Write $\nabla=d_X+\mathcal L_X$ on the resulting spatial forms.
With coefficient-first signs, $\nabla$ commutes with $\partial$.

## Six two-forms

On $s=6$ the three indicated terms are
$$
       \int \alpha_1\wedge C_4
                    -4\omega_2\wedge B_3+6\eta_3\wedge E_2 .
$$
The subscripts on $\alpha,\omega,\eta$ are spatial form degrees.
Their vector degrees are $6,5,4$. Each coefficient uses the six old
two-forms at all jet orders. Here $C_4=[F,F,F,F]_4$. Move all
spatial derivatives off this closed current in the first integral.
Its coefficient is defined modulo gradients. The [triple equation](../oriented.md#the-two-tangent-operators)
and the free equation on $E_2$ give
$$
   \nabla\omega_2=\partial\alpha_1,\qquad
                     \nabla\eta_3=\partial\omega_2 .
$$
They imply $\partial\nabla\alpha_1=0$ without requiring the chosen
$\alpha_1$ to be transport closed. Both point vanishings at $s=6$
apply successively, giving
$$
           \partial\eta_3=\nabla\zeta_4,\qquad
           \partial\zeta_4=\nabla\zeta_5 .
$$
Indeed the right spatial derivative at each step is transport closed,
and complementary ranks decrease by one when taking this derivative.
The vector degrees of $\zeta_4,\zeta_5$ are three and two.

The integral of $\zeta_5$ is closed under vector transport. It has
two positive vector arguments, six two-forms and derivative count
$47$. The [translation comparison](../../branch.md#translation-comparison-at-fixed-count)
shifts its vector degree by five. The five translations each have
principal weight $-2$, so the [extension theorem](../../extension.md)
applies at
$$
          h_{\rm abs}=7,\quad w=6,\quad
          P=2(47-12)-2\cdot2-6-10=50 .
$$
Thus the integral is a boundary with one positive vector. Choose
a representative $\chi_5$ of its primitive. In spatial degrees
below five the [translation Koszul test](../../current.md#integration-and-gradient-shifts)
is exact. Indeed at vector degree $h$ the homogeneous weight, counting
the complementary exterior degree as Koszul degree and using the
four-form representation of every vector, is $45+5h>5+4h$.
This includes the positive-vector truncations.
An integrated zero at degree five is precisely a divergence. Hence
$$
 \begin{aligned}
      \zeta_5-\nabla\chi_5&=\partial\chi_4,&
      \zeta_4-\nabla\chi_4&=\partial\chi_3,\\
      \eta_3-\nabla\chi_3&=\partial\chi_2,&
      \omega_2-\nabla\chi_2&=\partial\chi_1,\\
      \alpha_1-\nabla\chi_1&=\partial\chi_0 .
 \end{aligned}
$$
Each left side after the first is closed under $\partial$ by the
previous equality. The vector degrees of $\chi_1,\chi_2,\chi_3$
are $5,4,3$.

Take the order-zero primitive
$$
           \int\chi_1\wedge C_4-4\chi_2\wedge B_3
                                  +6\chi_3\wedge E_2 .
$$
The last pure difference $\partial\chi_0$ pairs to zero by closedness
of $C_4$. Passing the odd bracket variation through $\chi_1$ gives
$-4\chi_1\wedge\partial B_3$, whose integral equals the integral of
$-4\partial\chi_1\wedge B_3$. Passing it through $\chi_2$ gives
$-12\chi_2\wedge[Q,\partial Q,F,F]_4$, with integral equal to that
of $6\partial\chi_2\wedge E_2$. These are the required two residual
terms. The variation on the last explicit $F$ letters has at least
six spinors.

## Five two-forms

On $s=5$ the two terms are
$$
                \int\omega_0 B_5-\tfrac52\eta_1\wedge E_4,
         \qquad \nabla\omega_0=0,\qquad
                         \nabla\eta_1=\partial\omega_0 .
$$
Their vector degrees are five and four. The two remaining vanishings
and then the [point contraction](../marked-scaling.md#point-assertion)
at determinant nine give
$$
       \partial\eta_1=\nabla\zeta_2,\qquad
       \partial\zeta_2=\nabla\zeta_3,\qquad
       \partial\zeta_3=\nabla\zeta_4,\qquad
       \partial\zeta_4=\nabla\zeta_5 ,
$$
at vector degrees $3,2,1,0$ of the respective primitives. The last
integral has $h_{\rm abs}=5$, $w=5$ and $P=2(45-10)-5-10=55$.
By the same extension theorem it vanishes, since an integrated
primitive would have negative vector degree. Thus
$$
 \begin{aligned}
    \zeta_5&=\partial\chi_4,&
    \zeta_4-\nabla\chi_4&=\partial\chi_3,\\
    \zeta_3-\nabla\chi_3&=\partial\chi_2,&
    \zeta_2-\nabla\chi_2&=\partial\chi_1,\\
    \eta_1-\nabla\chi_1&=\partial\chi_0,&
    \omega_0-\nabla\chi_0&=0 .
 \end{aligned}
$$
The last equality uses injectivity at spatial degree zero, again
in positive two-form count. Take the primitive
$$
                     \int\chi_0 B_5-\tfrac52\chi_1\wedge E_4 .
$$
Here $\chi_0$ has vector degree four. Its explicit bracket variation
gives $5\chi_0[Q,\partial Q,F,F,F,F]_6$, whose integral equals that
of $-\tfrac52\partial\chi_0\wedge E_4$.

## Other four-vector coefficients

Use the [free decomposition](four-vectors.md#the-coefficient-complex).
With no old fourth trace, a source in the first-jet summands is a
variation on an explicit letter of the single triple or quintuple.
These are exactly the $E_2,E_4$ equations above. Varying a fourth
trace in a coefficient gives a product of two marked odd forms instead.
Keep that entire summand, including its order-zero representative,
when taking the first-jet complement.

On the [passive list](source-types.md#sections-and-currents) at four
vectors at least three old two-form jets are necessary. Thus among the
fourteen skew letters at most eight are open. At zero open degree
the [alternating scalar is absent](lattice-sign.md). At open degree
$2t>0$ the remaining $s=7-t$ two-form arguments are symmetric. Each
open word uses at least two letters and has exterior spatial indices.
Thus the width is at most $t$. Every homogeneous coefficient in
this complement is a boundary by the [last point test](labelled/).
This proof works independently of the multiplicity of each such
tensor. Components outside the passive list have zero cohomology by
the finite vector-weight filtration. Use the corresponding three-vector
primitive. Its gauge differential on abelian spinors is zero by
first-jet covariance and metric invariance.

The remaining terms without a fourth trace in the four-spinor
coefficient at four vectors are the products $B_3 B_3$ with four
old two-forms and $B_3 B_5$ with three. Derivatives are allowed
on either whole factor. Their bracket sources and their corresponding
terms at five vectors with an old fourth trace have not been dropped.

## Substitution

In either primitive replace the old $D$ by the full metric current.
Its gauge variation is zero by the metric cubic identity. This inserts
the required spinor completion together with the transport boundary.
Through four spinors the differential on the completed $D$'s
has just the transport action. Thus the removed pure term at six
vectors also removes its one- and two-slot [metric replacements](five-vectors.md).
The removed five-vector terms remove their one-slot replacement.
No term with an old fourth trace in the five-vector coefficient is
altered. The actual higher spinor changes are the full differential
of the same primitive. Use the
[simultaneous insertion changes](../../eleven.md#a-closed-pair-in-all-grades-at-nine)
on the three wall coefficients. These transfer the exact change
through both contacts, including any differentiated source terms.
Explicitly, for the combined primitive $U$ at nine the changes in
$H_9,H_{10},H_{11}$ are $-dU,-TU,-T_2U$, respectively, with $d$
here the full order-zero derivative. No quadratic change enters before
determinant eighteen. A wall change leaves the interior defects fixed.

The [four projections at ten](../../../odd/through-seven.md#four-projections-of-the-ninth-wall-insertion)
still apply. The eliminated $(h,s,r)=(6,6,1)$ cut and its single
triple, and the free quintuple at $(h,s,r)=(5,5,0)$, only delete
terms from that list. The [eleven-current calculation](next-projection.md)
uses the free four-vector solution and its five-vector metric
replacement and therefore still applies, with the two independent
single-mark operators set to zero. Recompute the [common lift](../../eleven-nine.md#the-two-cutoffs)
including $-TU,-T_2U$ before taking the next projection.
