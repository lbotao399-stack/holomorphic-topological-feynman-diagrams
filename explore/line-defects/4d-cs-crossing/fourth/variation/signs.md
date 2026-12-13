# Orientations of the rotation and Ward terms

This check uses the [angular variation](README.md) and the
[ordered two-loop Ward integrals](../../quantum-line/README.md).
Its inputs from the analytic argument are existence of the residues,
their invariance under radial section and the vanishing of the other
one- and two-input candidates at the orders evaluated here.

## Sewing a line face

Use increasing Wilson parameters on each line, then standard bulk
volumes $dx\,dy\,d\Re z\,d\Im z$. Put the angle first in a family.
At each bulk vertex take a cyclic triple with tensor
$\operatorname{Tr}([a,b]c)$. The edge from $a$ to $b$ carries
$-P(a-b)$, for the full two-form $P$ of the
[original propagator](../../individual-bulk/remaining_topologies.md).
In the product put edges first, then one $i\,dz/(2\pi)$ per bulk
vertex. For $n$ bulk vertices multiply by
$$
 (-1)^{n(n-1)/2}\epsilon .
$$
A flag is a single incident end of an edge, or an unpaired test slot.
For each oriented edge list the flag at its initial point first,
then its final flag. Concatenate these pairs in any edge order, then
append the ordered test flags. Here $\epsilon$ is the sign of moving
this list to the increasing Wilson slots of the first line, those of
the second line and then the bulk triples, with the vertices ordered
as in the product of $dz$ factors. No extra sign or ghost multiplicity
is applied when expanding a two-form into its endpoint degrees.
Changing an edge direction changes the sign of both the form and
the permutation. Interchanging bulk vertices exchanges both triples
and both $dz$ factors.

For a closed graph the mixed term of $-P(a-b)$ evaluated on endpoint
directions in that order is the component propagator.
To move each $dz$ before its own triple costs $(-1)^{n(n+1)/2}$.
Together with the prefactor this leaves $(-1)^n$, equivalently
one minus for each of the $m$ Wilson slots since $n+m$ is even.
A Wilson-to-bulk mixed term with this minus, in coordinates tangent
and normal to the line and relative barred spectral coordinate
$\bar z$, is $2\bar z\,dy-y\,d\bar z$ divided by the radial
denominator. The single exchange has the positive sign of the
[direct integral](../../README.md). This verifies the orientation
also for the odd number of vertices on a [path](../path.md).
The full wedge prescription keeps the ghost terms in the same order.

Let a collapsing subdiagram have $n$ bulk vertices, $m$ Wilson
positions and $k$ open flags. Retain a common line position $T$,
then radius $R$, then the oriented shape. The relative dimension
including $R$ is $d=4n+m-1$. Suppose there are $n_o$ bulk vertices
and $m_o$ ordinary Wilson positions outside it, and $L$ line slots
precede it. The coarse diagram has $k$ consecutive flags in a
single slot at $T$.

Order the inner bulk vertices before the outer ones. Relative to the
two separate flag permutations, the inner triples must cross the
$m_o-L$ following Wilson slots. The paired inner flags can pass over
the $L$ preceding slots with positive sign. The bulk prefactors give
$(-1)^{nn_o}$. Therefore the extra sign is
$$
 (-1)^{n(n_o+m_o-L)}=(-1)^{n(k+k_f-L)},
$$
where $k_f$ is the final number of open flags. This uses
$m_o+3n_o+k\equiv k_f\pmod2$. The ghost labels keep their given order.

In the angular family move the inner relative volume past $d\theta$,
the $L$ slots and $dT$, giving $(-1)^{d(L+2)}$. Since
$d\equiv n+k-1\pmod2$ and $k_f$ is even, the total signs are
$$
 \begin{array}{c|cc}
 k&1&2\\ \hline
 \text{sign}&(-1)^n&(-1)^L .
 \end{array}
$$
For the one-input term the inner angular differential goes **after**
the shape in this formula. For the fixed-angle three-input calculation
the second exponent is $d(L+1)$ and $k_f=3$, giving $(-1)^{L+1}$
for $k=2$. Removing an overall center and radius has even degree
and does not change these signs. These are the signs with increasing
inner radius. The inner boundary is outward toward decreasing radius,
so the final minus cancels when that boundary is moved to the other
side of the angle endpoint equation.

## The two tree operations

Write $\rho(X)$ for an insertion of a holomorphic Lie algebra test
polynomial $X$ evaluated at the spectral position of the line.
Two bare endpoints have permutation difference
$[\rho(X),\rho(Y)]$. A single Wilson slot attached to a bulk vertex
with triple $(c,X,Y)$ has $\epsilon=+1$ and kernel $P(V)$ at bulk
displacement $V$. For its radial link,
$$
 \int_{S^3}\frac{i}{2\pi}P(V)\wedge dz=-1 .
$$
Indeed $dz$ wedged with the numerator gives $2i$ times the contraction
of standard volume by the vector
$x\partial_x+y\partial_y+2\bar z\partial_{\bar z}$.
The radial part on the unit sphere is one and its area is $2\pi^2$.
For $j$ holomorphic derivatives at the line applied to this propagator,
testing against $z^j$ multiplies the integrand by
$(j+1)!\,|z|^{2j}$. The spherical mean of $|z|^{2j}$ is $1/(j+1)$,
so the coefficient is exactly $j!$. The tree sum is therefore
$$
 [\rho(X),\rho(Y)]-\rho([X,Y])
$$
also with derivative decorations interpreted by the Leibniz rule.
In particular a coupling $\gamma\partial_z^2$ contributes
$-2\gamma[X',Y']$ on the first jets.

## Rotating the one-input graph

Use the first two slots at zero and one with vertex $(c,d,X)$, and
take the test input $z X$ at the bulk point. Both edges point from
the line to the vertex. The flag sign is minus, canceled by the
one-input sign $(-1)^n$. In the rotating frame write $x_j=x-j$,
$H_j=x_j^2+y^2+|z|^2$ for $j=0,1$. The numerator on each leg is
$$
 \begin{aligned}
 p_j+d\theta\wedge\alpha_j,\qquad
 p_j&=x_j\,dy\wedge d\bar z+y\,d\bar z\wedge dx
      +2\bar z\,dx\wedge dy,\\
 \alpha_j&=(x_j^2+y^2)d\bar z-2\bar z(x_j\,dx+y\,dy).
 \end{aligned}
$$
The angular part has
$\alpha_0\wedge p_1+p_0\wedge\alpha_1
=2\bar z\,dx\wedge dy\wedge d\bar z$. Moving $d\theta$ after
all four bulk differentials costs no sign. Thus the scalar is
$$
 \frac{-4}{(2\pi)^3}
 \int_{\mathbb R^4}\frac{|z|^2\,d^4V}{H_0^2 H_1^2}
 =-\frac1{2\pi}.
$$
Indeed the Gaussian at parameters $\alpha,\beta$ gives
$\pi^2e^{-\alpha\beta/(\alpha+\beta)}/(\alpha+\beta)^3$.
Writing $\alpha+\beta=q,\ \alpha/q=u$ leaves the factor
$u(1-u)e^{-qu(1-u)}\,dq\,du$ of unit mass.
For trace-dual matrix units the color equals
$$
 \sum_{a,b}\operatorname{Tr}([t_a,t_b]X)t^a t^b
 =\sum_b[t_b,X]t^b=-NX .
$$
The scalar generator commutes, so extending to all matrix units
does not alter the result. The rotated-line insertion is consequently
$+N\partial_z/(2\pi)$ on this line. For the second line this means
$-N\partial_{z_A-z_B}/(2\pi)$.

## The ordered two-input chain

Use triples $(X,c,l),(l,d,r),(Y,e,r)$, with the edges $l,r$
directed along the path and attachments from the line to each vertex.
The color is
$\operatorname{Tr}([[X,c],d][Y,e])$ times the line word.
For word $cde$ the flag sign is minus. The bulk prefactor is minus,
and the five edge signs cancel the reversal of the final attachment
needed for the two outer convolutions. Thus the product before the
two integrations has positive sign.

Fix the slot $c$ at zero and $e$ at $a\ne0$. Let $d$ be at $p$.
Use the section $|a|=1$ first, and write
$C_b=(x-b)dy-y\,dx$ at the central vertex. Test with $zX,zY$ at
the ends of the chain. By the [outer convolution](../../quantum-line/README.md#regulated-outer-convolution)
the first numerator becomes $C_0/i$. Here the raw oriented products
at the two ends are
$$
 P(0-U)\wedge z_U dz_U\wedge P(U-V),\qquad
 P(V-U)\wedge z_U dz_U\wedge P(U-a).
$$
The second is the translate of the first since reversing **both**
edges gives sign plus. Thus in this flag convention its numerator
is $C_a/i$ too. The [earlier display](../../quantum-line/README.md#1-the-original-boundary-integral-and-its-normalization)
uses $-1/i$ on the right. With literal differences as arguments this
sign requires reversing just one edge, for instance using $P(a-U)$
there. Using it again after reversing the final attachment above
would count the same sign twice. The six integrated word coefficients
are unchanged. The replay computes the first numerator directly with
$dx_U\,dy_U\,d\bar z_U\,dz_U$ as inner basis, retaining the external
one-form to the right. The two vertex convolutions together give
$1/i^2=-1$ on the two numerators. From the central
attachment $P(p-V)$ the term containing $dp$ is
$dp\wedge(2\bar z\,dy-y\,d\bar z)$ before its normalization.
The remaining product is
$$
 C_0\wedge dp\wedge(2\bar z\,dy-y\,d\bar z)
 \wedge dz\wedge C_a=2i a y^2\,dp\wedge d^4V .
$$
Restoring $i^3/[i^2(2\pi)^4]$ gives $-2a y^2/(2\pi)^4$.
The relative measures start as $dp\wedge da$ in order $cde$,
so taking increasing $|a|$ first gives $-\operatorname{sgn}a$.
Changing the line word changes the measure and the flag permutation
by the same sign. Therefore the scalar on every chamber is
$$
 \frac1{8\pi^4}\int
 \frac{y^2\,dp\,d^4V}
 {(x^2+y^2+|z|^2)
 ((x-p)^2+y^2+|z|^2)^2
 ((x-a)^2+y^2+|z|^2)} .
$$
To work directly on the span-one section, rescale by the reciprocal
of the span of $(0,p,a)$ and translate the minimum to zero. The
new middle parameter has absolute derivative equal to the reciprocal
squared span, including when $p$ is extreme. Bulk volume contributes
the fourth inverse power. These six powers cancel the degree minus
six density above. This yields exactly **half** the displayed scalar
of the two-word calculation for each separate word. The oriented
face when $c=e$ is not assigned a mass by the section change.
The original regulated outer one-forms have zero wedge there.

Using the [six colors](../../quantum-line/README.md#3-complete-ordered-colors)
the middle pair contributes $(N^2+2)$ times its single-word
integral and the two outer pairs contribute four times theirs.
The coefficient of $[X,Y]$ on $zX,zY$ is
$$
 \frac{N^2+2}{2}\left(\frac1{36}+\frac1{12\pi^2}\right)
 +2\left(\frac1{36}-\frac1{24\pi^2}\right)
 =2\left(\frac{N^2}{144}+\frac{N^2}{48\pi^2}+\frac1{24}\right).
$$
This cancels the second-derivative tree term with precisely the
connection of the Ward calculation.

[Exterior and flag replay](signs.py) · [Exact receipt](signs.json)
