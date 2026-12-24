# A spatial derivative on the rank-two support

Use the [free six-vector equation](six-free.md) for the single triple
with five old $D$'s, and its three [coefficient equations](seven-low.md).
There is a low-degree alternative to proving the two high point
vanishings when only the joint projection on nine metric factors is
needed. It applies to a **closed** projected insertion with the
coefficient dependence specified below.

## The independent fields

On the first row use an independent three-form $\eta$ assigned six
vectors. No old current is left on this row. On the next two rows
use independent multilinear differential operators $K_2,K_1$ on five
closed two-forms with outputs spatial two- and one-forms, assigned
seven and eight vectors respectively. They are symmetric in their
arguments, with unrestricted coefficient jets. Work linearly in these
fields, allowing the ordinary transported operator action. Give
them the additional differential
$$
  \nabla\eta=\partial\big(K_2(D,D,D,D,D)\big),\qquad
  \nabla K_2=\partial\circ K_1,\qquad \nabla K_1=\partial\circ K_0,\qquad \nabla K_0=0 .
$$
Here $K_0$ is an optional scalar-output operator assigned nine
vectors. It can be omitted when $K_1$ is closed. The derivative on
an operator value acts on the inputs as well.
Allow a sufficiently large finite bound on operator order, one
larger on $K_2$ than on $K_1$, and on $K_1$ than on $K_0$.
Natural transport preserves the bounds. The additional differential squares to zero and commutes
with ordinary transport with the tensor product signs. The same
argument below works with ordinary independent two- and one-forms
$\omega,\alpha$ and equations $\nabla\eta=\partial\omega$,
$\nabla\omega=\partial\alpha$, $\nabla\alpha=\partial\gamma$,
$\nabla\gamma=0$ with an optional scalar $\gamma$. In that version keep
the old currents outside all rows.

In the formal pure sector keep four cyclic Lie-degree-two factors on
the $\eta$ row and nine on the operator rows. Count each assigned
vector once, and each old current inside $\eta$ twice in the original
cochain degree. At total degree twenty-seven the positive vector
degrees left on the [free-current page](../../current.md#relative-colour-calculation)
are respectively
$$
              27-6-10-8=3,\qquad 27-7-18=2,\qquad 27-8-18=1 .
$$
The optional scalar leaves degree zero.
For ordinary forms all rows keep four cycles with ten more arguments
assigned to the coefficients. Use determinant three after these
assignments. This is the weight of the original mark of net spatial
size five plus the ten derivatives from the two contacts. Each old
input index of an operator is dual to the corresponding input jet.

**Every closed expression in this projected complex at the indicated
degree is exact.** Closure here includes the equation with the source
$\nabla\eta$, in particular the derivative acting on $K_2$.
No vanishing of the degree-three point group by itself is needed.

## A pole of order zero

At each row integrate by parts off the independent coefficient jet.
The remaining vector algebra fixes the point. Take the pure gauge
cohomology first, which has the single degree twice the number of
cycles, represented by $D$ at all Taylor orders. The inclusion of
these representatives commutes with the additional differential
since this uses only products of $D$ and spatial differentiation.
This is also a comparison of the coupled complexes, by filtering by
the field labels before taking the gauge page. It uses the
independence of the coefficient jet for integration by parts.

On the first row write the resulting term as $\int\eta\wedge T$.
Here $T$ is a two-form with four $D$'s and three positive vector
arguments. It is transport closed by the first equation for the
projected class. The [rank-four contraction](../marked-scaling.md#point-assertion)
applies in all degrees on the open locus, since the base scaling
weight with one exterior test is at least $30-10=20$. Thus a
degree-three class is detected by its
[invariant Laurent section](../marked-three/#the-invariant-on-the-rank-two-stratum)
on the codimension-three support. There is no remaining ghost or
Čech degree. The origin of the ten constant skew coordinates has
support degree at least ten.

Write $f=D(0)$. Near $f=dx_1\wedge dx_2$ take the three entries of
its vertical Schur complement as normal equations $n_1,n_2,n_3$.
For a leading Laurent monomial
$\prod_i n_i^{-1-j_i}$ let $k=j_1+j_2+j_3$. At a fixed number
$m$ of positive-order jets of $D$, its coefficient has degree
$4-m+3+k$ in $f$. Under uniform spatial dilation the weight of
the test $\eta$ is three. The four two-forms supply eight more
indices, including the negative degrees in the normal equations.
The remaining derivative degree is $15-3-8=4$, so $m\le4$.

At the indicated $f$, dilate the two horizontal coordinates together,
holding the three vertical coordinates fixed. The normal equations
are unchanged, $f$ has weight two, and every positive jet and the
test have nonnegative horizontal weight. The total horizontal weight
is six by the third determinant. Hence
$$
                 2(7-m+k)\le6,\qquad m\ge4+k .
$$
Every nonzero section therefore has $k=0,m=4$. The bound applies to
the leading symbol, which is regular along the smooth support.
Linear covariance moves every nonzero rank-two value to this test.
No regularity across the rank-zero point is assumed.

## Injectivity of the next differential

The next equation implies that
$$
                \int K_2(D,D,D,D,D)\wedge\partial T
$$
is a transport boundary, up to an overall sign. Specialize $K_2$
to a zero-order operator on $D(0)$ by setting its positive symbols
to zero. This is a transported subspace. Integrating off the
independent coefficient, the section of
$$
                    f^{\otimes5}\otimes\partial T
$$
must vanish. For ordinary independent forms omit $f^{\otimes5}$.
Both target tests again have strictly positive rank-four scaling
weight. Their lower indices form just one exterior column, and the
operator input indices are upper.

The support comparison commutes with this map. In fact the spatial
derivative extends by the quotient rule to each localization in the
augmented Čech complex. It commutes with restrictions and with the
transport differential on spatial forms. In total degree three the
section map is therefore the spatial derivative of the Laurent
section. If the section of $T$ is represented by
$T_0/(n_1n_2n_3)$, the terms of normal order one are
$$
          -\sum_{\substack{1\le i\le3\\\text{normal equations}}}
             \frac{\partial n_i\wedge T_0}{n_i\,n_1n_2n_3}.
$$
Derivatives of the numerator have order zero. Multiplication by
$f^{\otimes5}$ on the leading coefficient is injective at $f\ne0$.
The three denominators give independent normal symbols. At a generic
jet the three covectors $\partial n_i$ are independent. For instance
take
$$
 D=dx_1\wedge dx_2+\iota_{Bz}(dz_1\wedge dz_2\wedge dz_3),
                  \qquad B=\operatorname{diag}(1,1,-2).
$$
The form is closed by $\operatorname{tr} B=0$, and the normal
gradients are the three rows of $B$ on the vertical coordinates.
A two-form annihilated by exterior multiplication by each of three
independent covectors is zero. Thus $T_0=0$ on a dense open and
then everywhere by regularity. This proves injectivity on the
degree-three classes in question.

Subtract the full coupled differential of a primitive for the first
row. The next rows have point degrees two, one and possibly zero, so all
vanish by the rank-four calculation and codimension three. In the
operator version first filter the finite input jet orders to keep
only the linear action on each graded piece. The lower indices are
one exterior column and all input indices are upper, so the same
scaling bound works in each piece. This finishes the proof.

This test does not by itself construct a closed insertion on
independent coefficient fields. Changing the transport of an
operator affects a tree on that transport vector. Such terms must
be accounted for before applying the test.
