# Exactly which graphs have a nonzero integrated pole?

Use the [ordered graph convention](all-graphs.md), including
its normalization, and take the **constant coefficient** of
the pole polynomial in the upper resistance. There are two
possibilities. In the common motion $d=0$ take one tangent
mark, and in the relative motion $d=1$ take no marks. In
either case write
$$
              q=\ell+1,\qquad n=2q-d,\qquad E=3q-d .
$$
Here $\ell$ is the loop number, $n$ the number of integrated
vertices and $E$ the edge count. Allow any prescribed
distribution of $k$ holomorphic tangent derivatives, with
$k_e$ acting on the oriented argument of edge $e$.

**Theorem.** There exists a holomorphic polynomial test giving
a nonzero integrated pole if and only if every nonempty
connected edge set $S$ with cycle rank $\ell_S$ satisfies
$$
 \boxed{\qquad
 |S|\ \ge\ 3\ell_S+
 \begin{cases}
     3-d &\text{when both endpoints belong to }S,\\
     1   &\text{otherwise}.
 \end{cases}\qquad}                                               \tag{1}
$$
A single graph-dependent determinant gives a test for each
derivative distribution. For $d=0$ one may use a straight line,
for $d=1$ the fixed parabola with unit second derivative.
After the normalization of [the graph formula](all-graphs.md#1-evaluation-before-taking-the-pole)
the sum of **all** the resulting pole coefficients is strictly
positive. This gives integrated support at every loop order
without a possible cancellation between the resistance sectors.
The test may depend on the orientation and vertex order.
No sign for an arbitrary prescribed test is asserted.

Necessity is the exterior count in the graph formula.
We prove sufficiency by constructing the test, verifying
a rank condition without the heat lengths, then evaluating
the sum as an integral of positive quadratic forms.

## 1. The test

Write $x_i=(\xi_i,P_i,Q_i)$ for three commuting variables at
each internal vertex. In this polynomial calculation fix
$$
                  x_A=(-1/2,0,0),\qquad x_B=(1/2,0,0).
$$
Use $D$ for the edge incidence with head positive.
Form the following square determinant, with $3E$ rows and
$E+3n+d$ columns.

* The first $E$ columns are the edge vectors $(Dx)_e$,
  each supported on its own three rows.
* The next $3n$ columns are the internal incidence
  $D_I\otimes 1_3$ in vertex order.
* For $d=1$ add one last column $D_{:B}\otimes e_1$.
  The axes here have indices $0,1,2$ in coordinate order.

Define $M(x)$ as this determinant times
$\prod_e (-(D\xi)_e)^{k_e}$. Its coefficients are real.
Use **this polynomial itself** on the holomorphic positions
of the internal vertices as the test. For $d=0$ use the
covector in coordinate zero at any one internal vertex as
the mark.

Counting rows in the second and third axes shows that
$M$ has degree $q-d$ in $P$ and degree $q$ in $Q$.
The $n$ normal occurrences together will all be differentiated.
In coordinate zero the determinant has $q$ available edge
slots. The homogeneous part of degree $q$ in the *internal*
$\xi_i$ is zero. Indeed replacing both endpoint vectors
by zero makes the sum of the first $E$ columns an internal
incidence combination. Consequently the decomposition into
internal tangent degrees reads
$$
                         M=\sum_{j=0}^{q+k-1} M_j.               \tag{2}
$$

## 2. Why the determinant is nonzero

For an edge $e$ let $U_e$ be the three-dimensional span of
its three coordinate differences as linear forms on all
vertex positions, including both endpoints. List two copies of
$U_e$ per edge. Include $2-d$ copies of the corresponding space
for one additional edge $AB$. For each nonempty sublist, the
dimension of the sum is at least **one more** than its size.
Indeed in a connected component on $v$ incident vertices
the dimension is $3(v-1)$ by the incidence rank. In the
absence of the additional edge the claim is the weaker
inequality $2|S|\le3(v-1)-1$ of (1). If adding $AB$ closes
a path, the stronger $2|S|\le3(v-2)+d$ allows all $2-d$
new rows. If it connects separate components, the dimension
rises by three for at most two new rows. The added edge alone
also meets the claim. Sum over components and use that
decreasing a positive multiplicity can only help.

We recall the linear selection argument. A finite list of
spaces admits linearly independent representatives when
each sublist spans at least its size. For a nonempty proper
sublist attaining equality choose representatives there by
induction, then apply induction in the quotient by its span.
The inequalities in the quotient follow by adjoining the
chosen sublist. In the absence of such a sublist, take one
nonzero representative and pass to its quotient, where all
the other inequalities persist. This includes the singleton
base case.

By the extra unit of dimension we may append another copy
of **any one** of the listed spaces and still use this
argument. Hence generic choices of independent representatives
for the original list have span containing none of the listed
spaces. Indeed for each space this is an open condition given
by nonvanishing minors and is attained by removing the
extra representative. The product of finitely many nonzero
real polynomials is nonzero. Now choose a configuration
annihilating these representatives with a nonzero difference
on every listed edge. Each forbidden zero is a proper subspace
of the annihilator. At this configuration the two representatives
for each real edge span precisely the covectors killing its
difference, pulled back by that edge's incidence.

The total row count is $3(n+2)-4$. Thus the only motions
annihilated by the rows are three translations and dilation,
which are independent since an edge has nonzero length.
Translate and apply a real linear isomorphism to arrange
the two endpoints at the displayed values. At $d=1$ arrange
also that their second coordinate direction $e_1$ in the new
frame is annihilated by the single added row. This is possible
because its kernel contains the nonzero endpoint difference
and one independent direction. On motions with $A$ fixed and
$B$ fixed or moving only in that direction, all added rows
vanish. No nonzero translation-dilation motion remains.
Thus the $2E$ real-edge covectors have full rank on those
$3n+d$ slots. Equivalently the determinant in Section 1 is
nonzero, by passing in each three-row block to the quotient
by $(Dx)_e$. The extra tangent factors are nonzero polynomials,
so $M$ is nonzero as well.

## 3. Harmonic positions fill an open set

For fixed positive resistances $t$ write $v$ for the
voltage with $v_A=0,\ v_B=1$ and zero internal source.
The vector of internal values $\xi_i=v_i-1/2$ ranges
over an open set. To see this, first add the edge $AB$
as a graph edge. The augmented graph has no cut vertex.
Otherwise a component after removing a cut vertex has
neither endpoint among its remaining vertices, since any
surviving endpoints are joined. Let it have $s$ vertices.
Its edges including those to the cut vertex use at most
$3s-1$ doubled slots by (1). The complementary connected
graph contains both endpoints and so uses at most
$3(n-s)+d$, contradicting $2E=3n+d$.
Here the complement count uses the original edges only.
Removal of this attached component cannot disconnect any
two of the remaining vertices.

Start with any simple $A$ to $B$ path ordered in that
direction. Each remaining connected component of the
unlisted vertices touches the ordered set at two distinct
vertices, by the cut-vertex property. Choose a path between
two such contacts through the component and insert its
internal vertices between the contacts in the order. Repeat.
Every internal vertex now has neighbours on both sides.
Give the vertices strictly increasing voltages from zero
to one in this order, and direct the original edges uphill
temporarily. Each edge belongs to an increasing path from
$A$ to $B$ by extension on both sides. Add one unit of
flow on a chosen such path for each edge. The result is
positive on all edges and conserved at internal vertices.
Take each resistance to be the voltage increment divided
by this flow. This realizes the chosen voltages and proves
the open-set claim. In particular $M(v-1/2,P,Q)$ is nonzero
as a polynomial in the normal variables on an open set of
positive resistances.


## 4. An integrated sum of squares

Take $C(w)=(w,d\,w^2/2,0)$ and the two parameters
$-h/2,h/2$. Their difference in position is $h e_0$.
For $d=0$ subtract the common motion from all internal
differentials, so the mark alone supplies the endpoint
slot with coefficient one. For $d=1$ the relative motion
is $\bar h e_1$. With the factor $\bar h^d$ outside, the
bare numerator at fixed times is exactly $M(\bar X)$
with the actual barred endpoint coordinates, divided by
$\prod_e t_e^{1+k_e}$. Indeed the two remaining slots on
each edge give the auxiliary-column determinant with
positive sign in dimension three. Each propagator derivative
brings $-(D\bar X)^0_e/t_e$.

For the constant contribution we may integrate all
resistances on the full positive orthant after taking the
Gaussian, by [absolute convergence](all-graphs.md#constant-term-and-sharp-degree).
First check homogeneity. A term with $m$ endpoint
factors in the polynomial evaluation of (1) in that calculation
uses $E+k-m$ internal derivatives. Exactly $n$ have normal
directions, as the normal endpoint differences vanish.
Hence on $M_j$ the term uses $a=q+k-m$ tangential derivatives
and vanishes unless $a\le j$. Its remaining value at the
mean has power $h^{j-a}$ since the internal tangent positions
are $h(v_i-1/2)$. Integrate the common resistance scale as
in the proof of (5) there, now over the whole half-line.
The $m$ factors, relative motion and exponential supply
$\bar h^{m+d}/|h|^{2(m+d)}$. Thus the full normalized answer
on $M_j$ is *exactly*
$$
                    h^{j-q-k-d}\,c_j.                           \tag{3}
$$
All exponents are strictly negative by (2). In particular
the value at $h=1$ is the sum of the pole coefficients.

At $h=1$ the barred and holomorphic tangent means coincide
at $\xi_i=v_i-1/2$. Every internal normal mean agrees with
the common endpoint normal position, so one can subtract
this constant before taking differences. In the holomorphic
test it is immaterial since its full normal degree is
differentiated. We can therefore set the normal means
to zero on both sides. Write $z=(v-1/2,0,0)$ for these
internal positions and $G=L^{-1}\otimes 1_3$ for the
positive Gaussian covariance in [the incidence notation](all-graphs.md#1-evaluation-before-taking-the-pole).
Gaussian completion gives exactly
$$
 \boxed{\displaystyle
  \sum_j c_j=
    \int_{t>0}
       \frac{e^{-1/\mathcal R}}
            {U^3\,\prod_e t_e^{1+k_e}}
       \sum_{b\ge0}\frac1{b!}
       \left\langle \nabla^b M(z),G^{\otimes b}\nabla^b M(z)
       \right\rangle\,\prod_e dt_e  > 0 .}                     \tag{4}
$$
The pairing is ordinary real tensor contraction and the sum
is finite. To verify it, replace the two polynomials by
exponential generating functions with sources $s,t'$ and
use the extra factor $\exp(s^t G t')$ beyond their means.
Reading homogeneous coefficients gives the two derivative
tensors and the single factorial. Since both polynomials
have degree $n$ in the normal variables, every contributing
derivative has exactly $n$ normal indices on each side.
Each term is nonnegative, and the term $b=n$ is positive
on the open set in Section 3. This proves the theorem.

In fact even without varying the resistances, for a fixed
mean some derivative of the nonzero polynomial $M$ must
be nonzero. Since all derivative orders are included, this
also proves strict positivity at **every** positive setting.
Thus the proof can bypass Section 3 entirely. The open-set
argument shows additionally that the part with the minimum
number of derivatives already has strictly positive integral.

## 5. Other holomorphic dimensions

The same argument gives a dimension-independent test. In
$\mathbb C^H$, $H\ge2$, take an inserted angular
$(H-1)$-form on each edge with scalar heat measure
$t_e^{-H-1}e^{-|Z_e|^2/t_e}dt_e$. Strip off the Gaussian
volume constants. Allow $d=0,1$ as above and take
$$
 n=(H-1)q-d,\qquad E=Hq-d,\qquad r=1-d .
$$
In (1) replace $3\ell_S$ by $H\ell_S$ and $3-d$ by $H-d$.
In the determinant use $H$ rows per edge, and multiply
the polynomial test by the ordering sign
$(-1)^{(H-1)E(E-1)/2}$, keeping $M$ itself unsigned in (4).
This sign compensates for collecting all auxiliary columns
before the internal ones. The choice of normal direction
$e_1$ for curvature is unchanged.

Here are details for this extension. The two slot bounds
on a connected set with $v$ vertices become
$(H-1)|S|\le H(v-1)-1$ and, when connecting the endpoints,
$(H-1)|S|\le H(v-2)+d$. Use $H-1$ copies per edge and
$H-1-d$ added copies in the linear selection argument.
For a relative motion the common null space of the added
rows on endpoint differences has dimension two, permitting
the same choice of $e_1$ even when there are no added rows.
In that last case one can require a nonzero $AB$ difference
by adding a single $AB$ row for the ordinary selection test
before choosing the configuration. Indeed its space has
dimension $H$ and the same incidence bounds give the
necessary weak inequalities. The motion count then leaves
exactly $H+1$ translations and dilations. If there are
no internal vertices, only the single $H=2,d=1$ edge is
needed under these hypotheses and the test is direct.

In the resistance proof replace $U^{-3}$ by $U^{-H}$.
On each prefix the relevant power in logarithmic measure
is now $i-H\ell_i-(H-d)a_i$. The same tree formulas give
the scale factor $t^{-m-d}$ in logarithmic scale measure.
At a proper saturated face the difference set up to the
full graph must fill $H$ internal slots per new vertex,
so its product vanishes by the contracted dilation, just
as in Section 2 of the graph calculation. This cancels
all proper zero exponents. With no endpoint factors the
full dilation kills the determinant. The common scale is
therefore integrable and gives the same gamma factor as
before. All $H-1$ normal axes together have degree
$(H-1)q-d=n$ and the tangent degree is bounded by
$q+k-1$. Equations (3) and (4) follow with $U^H$ and
$G=L^{-1}\otimes 1_H$. This extension concerns the
normalized angular kernels and prescribes no other
interaction in those dimensions.


## 6. Finite controls

The [replay](support.py) expands the test by the complementary
incidence minors and compares a substitution with the original
full determinant. It uses eight cases in dimensions two through
five. In the two-loop bridge case the five unsubdivided edges
are $A0,A1,0B,1B,01$, with $A0,1B,01$ subdivided once.
The polynomial in 15 variables has 180 terms without derivatives,
660 with one derivative each on the first segment of $A0$ and
the first segment of $01$.

For the numerical entries in the [exact record](support.json)
fix the resistance shape $t_e=1+e^2$ in zero-based edge order
and integrate the common scale. The program pairs the coefficients
of $M(z+G u)$ with those of $M_j(z+u)$, weighted by the product
of exponent factorials. For $a$ tangential indices the scale
factor in this section is
$$
  (q+k+d-a-1)!\,\mathcal R^{q+k+d-a}.
$$
Summing first by $j$ gives the separate pole densities on this
shape. Summing instead by $a$ gives the nonnegative terms of
(4) after the scale integral. The two-loop bridge without
derivatives has three strictly positive levels and their sum is
$82693345573959125420/2976810644592988375038453581270409$.
These are controls at fixed ratios. The argument in Section 4
establishes strict positivity on the full integral.

~~~sh
python3 -B support.py | cmp - support.json
~~~


For linear combinations of arbitrary derivative **directions**
at the same edge orders, the [independent calculation](../../../notes/reviews/2026-12-14-curve-chain.md)
also determines the exact rank. In the relative case a unique
minimal saturated connecting set controls the kernel, which
can be removed with finitely many tangent directions.
