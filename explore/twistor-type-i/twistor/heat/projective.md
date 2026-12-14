# A single projective formula for all heat marks

At every loop order with at least two sites, and with arbitrary
open and closed propagators, the short-time coefficients in the
[graph theorem](all_uv.md) can be obtained from one integral on
positive projective edge times. This includes the first, second
and third curvature orders. We give an explicit formula which
uses no heat coefficients beyond the flat Gaussian. It extends
the [first open shift](theta5.md#all-open-graphs-at-curvature-order-one).
Assume a fixed ordering of edge forms and external slots. Applying
physical signs and symmetry divisors is a separate step.

## Formula

Take $m$ vertices, $e$ edges, $\ell=e-m+1$ and
$k=2\ell+2-m\in\{0,1,2,3\}$. Fix the root position to zero
in the centred unitary coordinates. Use the exterior generator
triple $\Theta$ at the root, and relative triples at the other
vertices. For each oriented kernel with output $z$, input $w$,
time $t$, use
$$
 d=z-w,\qquad s=\bar z-\bar w,\qquad
 p=(z+w)/2,\qquad \phi=-p\cdot s .
$$
Let $V$ be the ordered volume on the three exterior differences
along this edge. Use left contractions $\iota_j$ on the differences,
$\iota_s=\sum s_j\iota_j$, and the even operators
$$
 L=\sum_j\Theta_j\iota_j,\qquad
 J=\sum_{ij}\Theta_i\iota_j C_{ij},
$$
where $C_{ij}$ sends the $j$th holomorphic basis one-form to
the $i$th and kills the others. In this calculation $\iota_j$
annihilates common generators. Treat each line first in its
own difference variables, then substitute the actual differences
in the product. The heat mark uses
$$
 \begin{aligned}
 W(t)&=\exp(\xi\phi L)
       \left(1-\frac{\xi^2}6(t\,d\cdot s+4t^2)L^2\right)
                    D(t)V,\\
 D(t)&=
 \begin{cases}
       1 &\text{open},\\
       \exp(2\xi t(J-L))&\text{closed}.
 \end{cases}                                                         \tag{1}
 \end{aligned}
$$
All series are for the commuting parameter $\xi$ and terminate
on the exterior volume. Use $\iota_s W(t)/t$ for an ordinary
line, with **ordinary** measure $dt$. Multiply each expression
by the flat Gaussian
$(2\pi t)^{-3}\exp(-d\cdot s/(2t))$.
Use the holomorphic derivative on each closed kernel, all
additional endpoint derivatives on the specified flags, and
the usual couplings and bundle contractions. These derivatives
act on (1) as well as on its Gaussian. Their placement at the
chosen end of a given kernel must be preserved. The formula
uses $\Omega^1$ as the source of the closed heat operator,
before the holomorphic derivative on its output.

Divide by the time of the marked edge. Keep the coefficient of
$\xi^k$ in the product, saturating every relative exterior triple.
Then the result is **independent of which edge was marked**.
Integrate in relative positions against the pure holomorphic
Taylor term from [the extraction rule](all_uv.md#extraction-of-the-local-term).
If the resulting function on times is $f(t)$, the sum over marks
is the projective integral with logarithmic density
$f(t)\prod_{i=1}^e t_i$. Fix any one logarithm and integrate
over the remaining $e-1$ logarithms with positive measure.
An individual mark uses just its region of largest time.

Equivalently on an open edge use a formal scalar $\chi$ independent
between edges, with linear expectation given by
$$
 \mathbb E 1=1,\quad
 \mathbb E\chi=\mathbb E\chi^3=0,\qquad
 \mathbb E\chi^2=-\tfrac13(t\,d\cdot s+4t^2).
$$
In $V$ shift the difference by $\xi(\phi+\chi)\Theta$.
This gives (1) on taking expectation by Taylor expansion.
Derivatives on a power of $\chi$ are understood by first
substituting the given moments. No probability measure is
meant.

## Which terms of the transport survive

Use the scaled parameter $b$ of [the metric family](all_uv.md#a-uniform-parameter).
A term of order $b^{2j}$ changes at most $j$ difference
generators to common ones. To fill all relative triples
and reach $k$ common generators at total order $2k$, equality
must hold on every line. Thus a term changing fewer generators
can be discarded. We call the coefficient changing exactly $j$
generators the retained coefficient and record it by $\xi^j$.
It suffices to compute through $j=2$ on **both** types of
line. An ordinary line only has degree two. A heat term with
three common generators has no relative factor. For two or
more sites every other factor would then be a flat ordinary
contraction. It annihilates the common vector of the barred
relative positions. Such a product cannot have nonzero top
relative coefficient, by injectivity of contraction by a
generic nonzero vector on top degree.

In computing retained coefficients, an exterior action
$\varepsilon_i\iota_j$ on the output is represented by
$\Theta_i\iota_j$. Any contraction acting on another
multiplication reduces the count and is discarded. Thus the
even exterior actions commute in this calculation, although
associated matrices on holomorphic fibres still use matrix
multiplication. The leading Gaussian is the only scalar factor
to keep. Every positive-order correction to a scalar, to the
coordinate density or to the parallel transport on the
holomorphic bundle spends powers without changing any exterior
place. This remains true under pure holomorphic endpoint
derivatives in the scaled coordinates.

The connection-Laplacian potential is parallel. For open
lines it is scalar. For closed lines it is
$4+2q-2\sum\varepsilon_i\iota_j C_{ij}$ on antiholomorphic
degree $q$, by [the closed calculation](closed_uv.md#parametrix-bounds).
The contractions are defined by the parallel Hermitian tangent
metric, so the potential commutes with the connection Laplacian.
Factor its exponential at the source. It supplies precisely
$D(t)$ in the retained coefficients. In transporting an
infinitesimal action at the source into the exterior identity
kernel one can place it at the output. This follows by evaluating
the identity operator on a source form. For a parallel transport
coefficient multiplying that identity use the action in the
source frame, then apply the transport as a matrix on the
left. The terms retained here have no extra derivatives of the
source frame since the action first uses its value at the
unitary centre. The remaining task is the connection heat
kernel alone.

## Curvature along one segment

The exterior part of parallel transport in the affine basis
starts with the matrix in the
[rank proof](all_uv.md#rank-of-the-curvature-terms). On exterior
powers a single higher correction in one matrix entry would
change only one generator. Thus the retained leading transport
is
$$
                \exp\big(\xi(\phi L-(p\cdot\Theta)\iota_s)\big).
                                                                        \tag{2}
$$
We compute the corrections in the radial parallel frame based
at the input. Use normal displacement $d$ at first order. The
linear term of the connection matrix in this frame, evaluated
on a real coordinate tangent $v$, is $\tfrac12 F(d,v)$ with
$F$ the curvature at the source. Indeed the radial matrix
annihilates the radial tangent, making its linear derivative
skew in the two directions, and their antisymmetrization is
the curvature. On the antiholomorphic exterior part the
curvature is
$$
              F_{a\bar b}=\delta_{ab}L+\Theta_a\iota_b
$$
in the retained calculus. This follows by differentiating the
linear connection in the proof of (2), using that the
holomorphic covariant derivative on antiholomorphic forms is
the coefficient derivative. Curvature on the other bundle
factor changes no exterior generators.

Write $\omega_v=F(d,v)/2$, viewing the real displacement as
having complex components $d,s$. For the real axes of the
$i$th complex coordinate the two actions are
$(F_{d\bar i}-F_{i\bar s})/2$ and
$-i(F_{d\bar i}+F_{i\bar s})/2$ with $i$ in the prefactor the
imaginary unit. Thus
$$
 \begin{aligned}
 \sum_{\rm real\ axes}\omega_v^2
   &=-\sum_i F_{d\bar i}F_{i\bar s}\\
   &=-\sum_i (d_i L+(d\cdot\Theta)\iota_i)
                   (s_i L+\Theta_i\iota_s)\\
   &=-\big((d\cdot s)L^2+(d\cdot\Theta)L\iota_s\big)=-B .             \tag{3}
 \end{aligned}
$$
In the last step $\sum\iota_i\Theta_i=-L$ since the common
generators are independent of the differences.

In the expansion $T_0+tT_1+t^2T_2$ of the fixed metric, divide
by $T_0$ for the higher coefficients. A time costs two orders
in $b$. At relative order four the only needed terms from
$T_1$ are the degree-two displacement terms with two exterior
actions. In the radial frame $T_0$ is scalar. Its connection
Laplacian gives two actions only from the square of the
connection, whose degree-two term is (3). The flat heat
generator has factor $1/2$ and
[transport integration](marked_uv.md#the-heat-mark-near-a-point)
along the segment gives $\int_0^1 v^2\,dv=1/3$. Consequently the
required divided coefficient is $-B/6$. At coincidence the
divided $T_2$ with two actions is one quarter of the ordinary
real Laplacian of this last expression. Indeed the connection
vanishes there, the contracted derivative of the radial
connection vanishes by skewness and the ray integral for
$T_2$ gives $1/2$. Using
$\Delta_{\rm Eucl}=4\sum_i\partial_{d_i}\partial_{s_i}$
gives $\Delta_{\rm Eucl} B=16 L^2$. The correction from
the connection heat coefficients is therefore
$$
                   1-\xi^2(t B/6+2t^2 L^2/3).                         \tag{4}
$$
The expressions (2), (4), $D(t)$, in that order, acting on $V$
give the retained heat factors through the required order.

## Ordinary edges and mark independence

Apply $h=-2g^{i\bar j}\iota_j\nabla_i$ at the output. Its
contraction in the retained terms acts on the differences alone,
since contracting a common generator loses one replacement.
Metric corrections do not contribute, the antiholomorphic
bundle has no connection matrix in this direction, and the
holomorphic bundle connection would likewise lose a replacement.
Thus the derivative on the Gaussian gives $\iota_s/t$. The
derivative on (2) and (4) gives **zero**. Explicitly
$$
 \begin{aligned}
 \sum_i\iota_i\partial_{z_i}(\phi L-(p\cdot\Theta)\iota_s)
      &=-\tfrac12(\iota_s L-L\iota_s)=0,\\
 \sum_i\iota_i\partial_{z_i}B
      &=\iota_s L^2-L^2\iota_s=0 .
 \end{aligned}
$$
These contractions commute with the even common actions, so
the same statements hold in the expanded product. The factor
$D(t)$ is constant in position.

Now contract the marked graph by the vector of relative barred
positions, with zero at the root, holding the common generators
fixed. Every ordinary factor is annihilated by its repeated
$\iota_s$. The mark becomes $t$ times the corresponding ordinary
factor. At order $k$ the relative degree before contraction is
$2e+1-k=3(m-1)$. Hence the retained coefficient is fixed
uniquely by this contraction for generic positions, and then
everywhere by continuity. In both marks and ordinary factors
the summands proportional to $\iota_s$ in (2) or (3) can
therefore be dropped. They would contain that contraction
twice on an ordinary factor or after contracting the mark.
The resulting factors are exactly (1). This proves the
claimed equality after division by the marked time. Further
holomorphic derivatives on individual factors never act on
the barred positions used in this argument, so they preserve
the identity.

Finally the time scaling and logarithmic measure are exactly
those in the [first curvature argument](theta5.md#all-open-graphs-at-curvature-order-one).
Each term has the homogeneity of the extracted small-scale
coefficient. The absolute integrability after combining the
spatial terms follows for each mark from
[the period rule](all_uv.md#rational-period-rule-at-arbitrary-loop-order).
This proves the single-integral statement. In particular it
does not require any assumption about cancellations among
different graph topologies. The rule at $k=0$ is the ordinary
flat mark relation, and at $k=1$ on open edges it is exactly
the shift (2) of the five-site calculation.

## A two-site evaluation in both species

This tests the second curvature order, including the endomorphism
in (1). Use two parallel lines from the root to $z$, both read
as output at $z$, and order the relative exterior triple first.
Use $x=1/t_1$, $y=1/t_2$, $x+y=1$. Give the second point
the first coordinate covector as its momentum. Read the
coefficient of $\Theta_2\Theta_3$. Use the geometric real
volume convention before external signs, line constants and
symmetry divisors, as in (1).

Generate arbitrary holomorphic derivatives by formal shifts
$a_i,b_i$ of the input and output of line $i$ along the first
coordinate. A derivative at an endpoint means differentiating
in its shift at zero. There is no shift of a barred component.
Define
$$
 \begin{aligned}
 \delta_i&=b_i-a_i,&
 v&=x\delta_1+y\delta_2,&
 R&=a_1+b_1-a_2-b_2,\\
 A&=2\mathbf1_{\{1\ {\rm closed}\}}/x,&
 B&=2\mathbf1_{\{2\ {\rm closed}\}}/y,&
 K&=-\tfrac13(4+2xy(y\delta_1+x\delta_2-v)).
 \end{aligned}
$$
If a line is closed, take the two transverse holomorphic
coordinates as its source and output before the final
holomorphic derivative. For two closed lines let $\Pi$
interchange the two transverse factors. Omit terms involving
$\Pi$ for fewer than two closed lines. Then the full generating
formula before taking the endpoint derivatives is
$$
 \boxed{\displaystyle
 \frac1{4\pi^3}\int_0^1 e^{-v}\left(
  \left[K+x^2y^2\big(R^2+(A-B)R-(A^2+B^2)/2\big)\right]I
       -x^2y^2 AB(I-\Pi)\right)\,dx .}                                \tag{5}
$$
The identity $I$ acts on the indicated transverse factors.
All finite Taylor coefficients in (5) are rational in these
units, by ordinary polynomial integration.

For a derivation, call the relative exterior triple $T$.
A first-order replacement on either volume is a shift
$T_j\mapsto T_j+\xi h_j$. On one line the three entries
$h_j$ are the common-generator linear forms
$$
  h_j=(\phi+\chi)\Theta_j+
        2t\sum_i\Theta_i(C_{ij}-\delta_{ij}I)
$$
with the last term retained only for a closed line.
At second order use the symmetrized product of two matrices
on the same line. This is exactly the quadratic term of
the exponential in (1). One may first treat matrix entries
as commuting placeholders and symmetrize their products
afterwards. Use the first line as mark. Its shifted volume
sets $T$ equal to the negative of its own shift in the
ordinary contraction. Thus the remaining two generators
come from the **difference** of the second and first shifts.
The second moments of the two independent $\chi$ terms add.

The total Gaussian has covariance two on each coordinate.
Against the holomorphic test exponential its barred mean is
twice the first coordinate covector. The endpoint shifts
supply $e^{-v}$ and make the holomorphic mean minus $v$
times the first basis vector. In particular the Gaussian
evaluation of $|z|^2\bar z$ is $(8-2v)$ times the barred mean,
by the four possible traced pairings counting dimension.
In this formula $|z|^2$ is the unshifted squared distance,
and each $d_i\cdot s$ additionally uses $\delta_i\bar z_1$.
Consequently the two second moments, multiplied by $x^2 y^2$,
give $K$. The scalar difference $\phi_2-\phi_1$ gives $R$.

On the transverse plane the remaining shift matrix is
$R I+A(\delta_{ij}I-C^{(1)}_{ij})-
 B(\delta_{ij}I-C^{(2)}_{ij})$, with the indices $i,j$
on each two-by-two array and superscripts indicating the
line. The symmetrized determinant on indices $2,3$ has
linear term $(A-B)R$, pure quadratic terms
$-(A^2+B^2)I/2$ and mixed term $-AB(I-\Pi)$.
These identities follow by multiplying the four matrix
units, for instance $C_{23}C_{32}+C_{32}C_{23}=I$ on
the transverse plane. Finally the scalar mass is
$(2\pi)^{-3}(t_1+t_2)^{-3}$, the common barred factor is
two and the projective logarithmic measure is $dx/(xy)$.
This proves (5).

Here are entries of (5) multiplied by $\pi^3$, still in
the specified parallel ordering.

| Lines | Evaluation | Value |
|---|---|---:|
| Both open | Constant term | $-1/3$ |
| Both open | $a_1=-a/2,\ a_2=a/2,\ b_1=b/2,\ b_2=-b/2$, coefficient of $ab$ | $-1/20$ |
| First closed | Coefficient of $b_1$ | $I/4$ |
| Both closed | Coefficient of $b_1 b_2$ paired with the unnormalized alternating two-tensor at each end | $-2/5$ |

The last pairing sends $I$ to two and $I-\Pi$ to four.
The transverse output derivative uses the first coordinate
wedge, with determinant one on the two paired transverse
planes. In units of probability volume $d\nu=6\,d\mu/\pi^3$
the respective absolute values are $1/18,1/120,1/24,1/15$.
These agree with the ordered magnitudes in the
[gauge](marked_uv.md#two-vertices-by-exact-transport),
[disk](all_disks.md#the-two-disk-mark),
[mixed](mixed_pair.md) and [sphere](closed_pair.md) pairs.
For signed comparisons one must put the two edges and external
products into the same order as the corresponding supertrace.

The [exact calculation](projective.py) expands (3) in a
six-generator exterior algebra, checks both differential
cancellations and the real Laplacian, then contracts actual
two-by-two matrix units before the last ratio integral.
The [receipt](projective.json) records the four signed entries.

~~~sh
python3 -B projective.py | cmp - projective.json
~~~
