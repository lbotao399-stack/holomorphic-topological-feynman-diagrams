# A forward solution from local data at all topology degrees

Work with the [regular twistor heat pairs](README.md), their
specified compactification boundary condition, the defining trace
on $\mathfrak{so}(8)$ and the unpaired scalar descendant. Use the
[single-chart choice](mixed_ward.md#a-version-adapted-to-a-single-affine-chart)
with the [adjusted disk](closed_next.md#affine-disk-choice).
The fields are unrestricted smooth sections on the compactification.
All equations are formal, at fixed topology degree and fixed
multilinear coefficient. In particular no convergence of the
sum over perturbative orders is assumed.

**Theorem.** There is an interaction with regular local initial
coefficients at length zero, satisfying the quantum master equation
and heat composition at all strictly positive lengths. Every
coefficient is obtained by forward integration from zero, including
at infinite heat time. One can keep the [solution through degree
one](degree_one.md). Each further local coefficient needs at
most three propagating flags, with any number of scalar flags.
The construction is global with its fixed reference hyperplane.
It does not require that two separately chosen flat heat gauges
agree, or assert uniqueness or preservation of the inversion
symmetry by these choices.

## Inductive data and connected sums

Use [topology degree](forward.md#the-two-leading-orders) throughout.
The active flags are the propagating gauge and two-form flags.
They have odd total parity before polarization. For a local
vertex write $a,b$ for the two counts, $d=a+b$ for their sum
and $r$ for its degree. In the first affine chart write
$$
 e^T=F^2G,\qquad A=F\sqrt G\,X,\qquad U=GV,\qquad
 G=(1-\lambda F^2\phi)^{-1}.
$$
Here $\phi$ is the unpaired scalar, $X$ the regular gauge
field, and $\iota_V\Omega=\eta$ defines the representative of
the regular two-form. Use $p,\psi,p_0$ from the
[metric calculation](mixed_next.md#the-lower-geometric-choices),
with $p_0$ the logarithmic differential of the reference
homogeneous coordinate in the local frame.

The following are the data to propagate. We count a pure
holomorphic derivative or a logarithmic connection covector
with weight one and each fixed $\psi$ with weight zero.
All lower-order scalar series are part of the weighted factors.
For every vertex use

| Quantity | Value |
|---|---|
| Common weight | $\lambda^{r+b} e^{rT}$ |
| Active inputs | $a$ copies of $A$ and $b$ of $U$ |
| Holomorphic weight | $3r+d+b$ |
| Fixed antiholomorphic degree | $3-d$ |
| Allowed active valences | $1,2,3$ |

The coefficients are polynomials in the indicated weighted
jets, the positive jets of $T$ and the metric and logarithmic
covectors. For valence three, evaluation at $p=p_0$ in the first
chart leaves just a constant invariant contraction of the weighted
jets, with no extra normal. The part with zero evaluation retains
that property under pure holomorphic derivatives. At negative
degrees use the sphere of degree $-2$, the two open cubics of
degree $-1$ and the first corrected sphere of degree $-1$.
For the leading sphere the three vectors contract with the
volume tensor, giving weight zero in derivatives. The other
entries through degree one are exactly the
[lower weight table](mixed_next.md#weights-of-the-local-tensors) and
[pure and mixed cubic constructions](degree_one.md). In
particular at degree zero it is the **sum** of the two disk
terms that gives the affine polynomial stated there. There
is no free normal in its value at the reference connection.

For a connected graph retain the open vertices and just the
open edges. Count isolated open vertices as components.
Let $c$ be the component count, $i$ their combined loop
number, and $j$ the loop number of the graph after shrinking
all those components. Let the local degrees be $r_v$.
Writing $e_o,e_c$ for the edge counts gives
$$
 \begin{aligned}
 r &= \sum_v r_v+e_o+2e_c\\
   &= c+i+2j-2+\sum_{\text{open vertices}}(r_v+1)
                         +\sum_{\text{pure vertices}}(r_v+2).
                                                                    \tag{1}
 \end{aligned}
$$
Indeed $e_o$ is the number of open vertices minus $c$ plus
$i$, and $e_c$ is the number of pure vertices plus $c-1+j$.
The pure case has $c=i=0$. Every summand on the second line
apart from $-2$ is nonnegative. The only zero-cost vertices
are leading cubics. Thus $r$ bounds the loop count and all
subcubic vertices. For $M$ vertices, $\ell=i+j$ and external
active count $d$, one has
$$
          d=M+2-2\ell-\sum_v (3-d_v).
$$
Hence $M$ is bounded at fixed $r,d$. No scalar is contracted.
This gives finite connected sums at each scalar multiplicity
also for vacuum graphs. The same count applies with one
marked edge. For fixed physical scalar count $s$ the coupling
power is $r+b+s$, since an open line adds one $\lambda$
and each closed line consumes two vector flags.

Define $J_L$ by the connected pair exponential on the local
data with every ordinary interval $[0,L]$, retaining the
ordered signs and exponential divisors of the
[heat convention](README.md#both-edges-and-their-homotopy).
For any proposed data of this form, the
[short-time theorem](all_uv.md) proves existence, composition
at a positive cut, and smooth rooted limits. Nonempty
ordinary graphs tend to zero as $L$ decreases to zero.
No local higher-degree coefficient can affect degrees below
it by (1).

## The first outstanding equation

Suppose the full equations hold in lower degrees. Work at
$r\ge2$, starting with no degree-$r$ input, and add the new
vertices in increasing active valence. Write $D_L$ for the
degree-$r$ connected defect. Thus one takes
$$
  QJ_L+\tfrac12\{J_L,J_L\}_L^o+\tfrac12\{J_L,J_L\}_L^c
                       +\Delta_L^o J_L+\Delta_L^c J_L               \tag{2}
$$
with the assigned degree shifts on the pairs. Here $Q$ includes
the free scalar substitution. Expressions such as the
exponential of $J_L$ are understood through the connected
identities, with disconnected vacuum factors cancelled.

Three facts make the induction triangular.

1. Under transport from one positive length to another the
   defect is inserted once in the exponential of ordinary
   pairs. This follows by intertwining $Q$ plus the heat
   pairs with the ordinary pair exponential. Terms with a
   lower defect vanish. By (1) an insertion of degree $r$
   can be accompanied at that degree only by leading trees.
   If pure it has no open component. If open it belongs to
   the only open component. Each attached cubic increases
   active valence by one. The same proof works for a
   scalar-only insertion, which has no pairings.
2. The local limit of (2) exists. The brackets use just
   the local vertices and the identity heat pair, by smooth
   rooted convergence. For a Laplacian use the sum over
   graphs with one distinguished heat edge at $L$, all
   other edges ordinary. Cutting that edge leaves a
   connected graph. The marked rule of the short-time
   theorem therefore applies directly, with its actual
   placement and sign. The local limit of $Q$ uses just
   the local initial vertices by continuity on test inputs.
3. Consequently once the lower active valences vanish, the
   current defect coefficient is independent of $L$, hence
   equal to its local limit. It is Dolbeault closed.
   Indeed at infinity the heat pairs vanish and (2) is
   $QJ_\infty$ in this degree. Since $Q^2=0$ and the scalar
   substitution raises active valence by one, the assertion
   follows using the lower valences. Equivalently use
   the positive-length consistency identity below.

These facts apply to the **sum** of the terms in each
equation. No comparison to an independent contact operation
is required.

## One weight calculation for all graphs

Take the current valence before supplying its new vertex.
The local source has the following weights, with a zero
answer allowed.

| Quantity | Value |
|---|---|
| Common weight | $\lambda^{r+b}e^{rT}$ |
| Active inputs | $a$ copies of $A$ and $b$ of $U$ |
| Holomorphic weight | $3r+d+b-1$ |
| Fixed antiholomorphic degree | $4-d$ |

To prove the table, first use a marked graph with $e=e_o+e_c$
and write $k=2\ell+2-M$. In the weighted variables each
removed gauge pair supplies $e^T$ and each closed pair
$e^{2T}$, since $A$ carries $F\sqrt G$ and $U$ carries
$F^2G$ in regular variables. This gives the common weight
by (1). Derivatives on the factors use the product rule,
so after taking out the exponential only positive jets of
$T$ are added. A term nonzero at zero length needs
$0\le k\le3$ by [the graph theorem](all_uv.md#graph-theorem).
The moving inputs and fixed forms together then have
antiholomorphic degree $3-k$. Accounting for the fixed
forms already present gives
$$
             k+\sum_v(3-d_v)=4-d .                                  \tag{3}
$$
All these fixed factors are combined by exterior multiplication.
The moving product has degree $d-1$. The same formula works
for the local bracket, a single edge between two sites with
$k=0$. In particular a scalar-only source would need negative
moving degree and is zero even on a vacuum graph.

The total derivative weight follows from the central rotation
in the short-time theorem. The $e-1$ ordinary lines supply
$e-1$ derivatives, the closed lines add one each, and the
vertices supply their own weights. A derivative placed directly
on a kernel rather than left on a site multiplier raises
the Taylor degree of that multiplier by exactly the number
transferred. Thus the net weight is
$$
 \sum_v(3r_v+d_v+b_v)+e-1+e_c
   =3(r-e_o-2e_c)+(d+2e)+(b+2e_c)+e-1+e_c
   =3r+d+b-1 .                                                       \tag{4}
$$
The one-edge formula agrees also with ordinary differentiation
of a local closed sewing. Finally the free scalar substitution
and the leading brackets on the preceding valence are the
[weighted field rules](mixed_next.md#weights-of-the-local-tensors).
They add either a vector, one derivative and a coupling, or
a gauge with none of the latter. This gives the same table.

For clarity, no coordinate dependence from curvature has
been suppressed in (3)–(4). At a centred unitary point
the order $2k$ term of the edge product has all $3(M-1)$
exterior difference generators. After integrating the relative
coordinates it therefore acts on the combined exterior product
at the root. Convert its complement to $k$ fixed forms in
the basis $\psi_i$ using the determinant of the metric and
volume, as in the [degree-one tensor calculation](closed_next.md#tensor-weights-and-regularity).
The coefficient between the free slots is equivariant under
the unitary stabilizer, hence under its complexified Lie
algebra. Here one keeps the density and line characters:
the $e^{rT}$ has inverse canonical weight $r$, and one
more determinant supplies the density. An invariant with
$3r+d+b-1+(4-d)=3(r+1)+b$ lower indices, counting one for
each $\psi_i$, therefore uses $b$ pairings and $r+1$
alternating triples. Equivalently insert the volume tensors
with their weights and use the ordinary permutation contractions
on equal numbers of upper and lower indices. This applies
linearly to each pre-existing tensor at a site. With $d=4$
there are no fixed forms and no curvature powers.

Moving the answer from the centre of the chart uses the
projective connection with coefficients
$-\delta_i^l p_j-\delta_j^l p_i$ and the induced bundle
connections. At a centred point pure holomorphic derivatives
of these connection coefficients vanish. Away from the centre
their holomorphic derivatives are polynomial in $p$, with
one additional covector per derivative. The generators obey
$$
 \partial_i p_j=-p_i p_j,\quad
 \partial_i(p_0)_j=-(p_0)_i(p_0)_j,\quad
 \partial_i\psi_j=-p_i\psi_j-p_j\psi_i.
$$
Logarithmic derivatives of other defining linear coordinates
obey the same second rule. This proves the polynomial form,
also after moving holomorphic derivatives off a chosen test
input. Anchoring uses the full density, including its
exponential. Only the fixed $\psi$ factors carry barred
indices besides the exterior fields.

## Lower valences and regularity

At $1\le d\le3$ use the current anchored source. One may
take the anchor to be any active flag. Its value is arbitrary
on regular patches. Thus Dolbeault closure is coefficientwise
on pure jets of every other input. At $d=1$ the fixed degree
is already three and closure is automatic. Write the fixed
form as $B(p,\psi)$, placed before the holomorphic volume
and moving wedge. Then
$\sum_i\psi_i\partial B/\partial p_i=0$ identically as a
polynomial, by complexifying the affine and conjugate
coordinates as in [the local homotopy](closed_next.md#the-local-homotopy).
The opposite formal variables vary $p$ over an open set
and the $\psi_i$ are a basis. The new action coefficient
is given by replacing $B$ by
$$
 \int_0^1 t^{3-d}\sum_i(p_i-(p_0)_i)
        (\iota_i B)(p_0+t(p-p_0),\psi)\,dt .                         \tag{5}
$$
Here $\iota_i$ contracts the fixed generators only. The
radial Euler identity gives $B$ under the coefficient
differential, so integration by parts in the ordered
density gives $-B$ under the free variation. Keep all
polarization divisors and average over the anchor choices
with graded signs. This constructs the vertex of the first
table, since one fixed form became a connection covector.
All its nonlinear variations enter later valences.
The affine change of $p,p_0$ is the same, with common
linear part acting on $\psi$. Holomorphic changes of the
anchored fields and their jets have no dependence on $p$.
Consequently (5) is intrinsic with the chosen reference.
Every term and every pure holomorphic derivative vanishes
on formal evaluation at $p=p_0$.

At either divisor the density initially carries
$2r+a+2b+2s$ zeros from the weights at physical scalar
multiplicity $s$. Every loss of a zero, including a pole
from the reference in (5), inserts the corresponding
normal covector. At most $r+1+b$ such covectors fit in
the invariant contractions. Thus at least
$$
                         r+d-1+2s
$$
zeros remain, separately at the two divisors. This gives
smooth coefficients also at their intersection. The
argument applies to the local action itself, before taking
its Euler derivatives. Those derivatives are then smooth
and identities off the divisors extend across them. A
missing set of complex codimension two in a two-chart
description causes no further choice: the expressions in
homogeneous frames use only the two indicated divisor
denominators, which have just been removed.

## Holomorphic equation and conclusion

At $d=4$ the remaining fixed form has degree zero. Dolbeault
closure in the anchored expression makes the coefficient
independent of $p$, so evaluate at $p=p_0$, which is zero
in the first chart. Equation (3) forces every site of a
surviving marked graph to be trivalent and $k=0$. Thus
only flat Gaussian coefficients and the holomorphic
reference values of the trivalent inputs can enter.
The same holds for sewings and variation of the geometric
cubic by the vanishing property of (5). All derivatives
in this evaluation are ordinary affine holomorphic
derivatives. The only logarithmic jets left are those
of $T$, and (4) gives $3(r+1)+b$ holomorphic derivatives.

To check the nonlinear consistency condition, first work
at positive length. Squaring the free plus heat-pair
operator on the interaction exponential and extracting the
first unsolved degree gives
$$
        QD_L+\{S_L,D_L\}_L^c+\{B_L,D_L\}_L^o=0 .                    \tag{6}
$$
Here $S_L,B_L$ are the leading sphere and open tree sums.
The first corrected sphere has no open flag. A heat pair
on the defect would raise the degree, and the square of
the odd defect is zero. These facts also follow by
polarizing the exponential identity before collecting
connected components. No equation beyond degree $r$ is
used.

Take five active inputs and let $L$ decrease to zero.
All defects of valence below four vanish, and that of
valence five has zero local limit by (3) and the vertex
bounds. All rooted operations with the remaining defect
converge smoothly, by the rooted part of the short-time
theorem. Thus (6) gives exactly the consistency in
[the five-vector theorem](higher_sphere.md), with
$u=\lambda U$ and after removing $\lambda^r$. In passing
to independent jets one may first invert $\lambda$ off
the divisors. The changes on gauge and vector jets have
invertible leading blocks. At scalar value zero the
coefficient of a new positive scalar jet in $T$ is
$\lambda F^2$, also invertible there. The value of $T$
itself occurs only through a common exponential in each
anchored expression. Hence the identity holds on arbitrary
formal jets. Restoring the weights gives nonnegative
coupling orders at these degrees.

Apply the theorem to supply a holomorphic cubic. Its
Dolbeault variation is zero and its nonlinear variation
cancels the four-slot source. It is regular on both charts
and obeys the trivalent entry in the first table, so it
can be used in all later graphs. Independence of length
at the first unsolved valence now proves the four-slot
equation at every length. For each larger valence the
same argument applies with zero local source. This closes
the induction on $r$.

In particular the entire collection of boundary coefficients
at infinity is determined by forward integration and is
free-closed. At any $0<L<\infty$ positive-length inverse
transport from these coefficients returns the forward
solution by composition. There is no separate choice of
a nonlocal boundary functional in any higher degree.

## Checks

The [graph arithmetic](all_orders.py) enumerates small local
vertex inventories before suppressing unary or bivalent sites.
It verifies the connected degree formula, both weight tables
and all possible local mark deficits, including vanishing
tests for vacuum coefficients. The
[five-wave calculation](higher_sphere.py) and
[independent bracket calculation](../../../../notes/reviews/2026-12-14-higher-sphere.md)
test the new scalar-free equation. The induction, rather
than a finite cutoff, gives the result at every degree.

~~~sh
python3 -B all_orders.py | cmp - all_orders.json
~~~
