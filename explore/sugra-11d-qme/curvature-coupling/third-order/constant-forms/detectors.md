# Nonzero higher-form tests and their curvature cancellation

The complete unrooted physical theta sum and the cubic curvature
contribution have the following exact values on functionals using
only the indicated numbers of two-form waves. The graph column
includes the two-loop factor, and the curvature column includes the
deformation coefficient. The normalization uses the canonical
primitive in the [constant two-form calculation](ward.md).

| Two-forms | Graph | Curvature |
|---:|---:|---:|
| 1 | $-63g\hbar^2/(256\pi^{10})$ | $3\,483\,648\,\lambda^3$ |
| 3 | $-63g^2\hbar^2/(256\pi^{10})$ | $3\,483\,648\,g\lambda^3$ |
| 5 | $-63g^3\hbar^2/(256\pi^{10})$ | $3\,483\,648\,g^2\lambda^3$ |
| 7 | $-63g^4\hbar^2/(256\pi^{10})$ | $3\,483\,648\,g^3\lambda^3$ |

Each row cancels exactly at the [conditional physical calibration](../../walker/calibration.md)
$\lambda^3=g\hbar^2/(1024\pi^{10}24^3)$. Rows three and five in form
count use explicit lists of 120 and 326 weighted wave evaluations,
respectively. The seven-form functional below is specified by linear
algebra and polynomial interpolation. Only the one-form row requires
the original theta integration. All the rows measure the **same**
nonzero direction on these cochains. They do not assert four independent
classes, cancellation of the entire defect, or cancellation diagram by
diagram.

## A single-wave identity

Write $C_w$ for either contribution with its actual coupling powers
at $w$ form inputs. Use transverse vector waves in a list $V$ followed
by form waves in a list $B$. Every form is closed at its own momentum.
Suppose a constant two-form $f$ wedges to zero with every member of
$B$. Select a vector at zero-based position $i$ of $V$, with momentum
$p$ and polarization $u$, and a form $E$ at the same momentum such
that $(f\wedge E)^\sharp=u$. Delete that vector to obtain the shorter
list $V'$. For each position $j$ in $V'$ denote its wave by $(p_j,u_j)$
and omit it in $V'_{\widehat j}$. The identity is
$$
 g\, C_w(V;B)=
 \sum_j(-1)^{i+j}
 C_{w+2}\bigl(V'_{\widehat j};B,E,p_j\wedge\iota_{u_j}f\bigr).
 \tag{1}
$$
This follows by inserting $f$ in $Q_g C=0$, since inserting it directly
into $C$ gives zero. The form-to-vector term has just one surviving
placement, and moving the new vector from the first position gives
$(-1)^i$. In the other terms the minus from $Q_g F$ and the sign
$(-1)^j$ give the displayed right side after transposition. Indeed
if there are $r$ vectors left after the conversion, the differential
crosses $r$ odd letters and the selected vector moves past $r-j$ of
them. The two signs multiply to $(-1)^j$. Thus (1) holds also for the
odd number of vector arguments here.

## Explicit three- and five-form lists

Use the [balanced fixture](../../../collaboration/current_complex/mixed_integration/six_conserving_nodes.py)
and its [60 nonzero integer weights](../../../collaboration/current_complex/mixed_six_conserving.py).
Let $x,y$ be the first two coordinates, $\omega$ the ordered volume in
the last three and $\Omega=dx\wedge dy\wedge\omega$. The first three
vector waves in order have
$$
 (dx,e_y),\qquad (dy,-e_x),\qquad (a\,dx+m,e_y),
 \qquad m=(1,-1,1)
$$
with $m$ in the transverse coordinates. Keep the six transverse
vector waves at labels $3,\ldots,8$ from the fixture. The last
potential has momentum $-(1+a)dx-dy$ and polarization $dx$, so its
field strength is $dx\wedge dy$. Retain the factor $-60480$ times each
weight and take $a=1$ minus $a=0$. This is the
[one-form test](../README.md#both-cycles). Its graph value follows
from the [full five-shape integral](../../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle).

For the first application of (1) take
$$
 i=3,\qquad f=dx\wedge dy,\qquad E=\iota_{u_3}\omega .
$$
The polarization $u_3$ is transverse to $p_3$, so $p_3\wedge E=0$.
All transverse vectors contract to zero with $f$. On the first two
planar vectors the resulting potential is proportional to their own
momentum and the form is zero. Only $j=2$ remains. The new form is
$dx\wedge m$ at $a\,dx+m$, with overall sign $-1$. Thus there is
just one three-form test for every signed input.

For the second application, the vector list is now labeled
$0,1,4,5,6,7,8$. Split label 6, at position four of this list. Put
$$
 r=-\iota_{u_3}\iota_{u_6}\omega,\qquad
 f=dx\wedge r,\qquad E=p_6\wedge dy .
$$
Here $p_6=(0,1,1)$ transversely, and either possible $u_3$ gives
$p_6(u_3)=1$. Since $p_6(u_6)=0$, contraction of
$p_6\wedge\iota_{u_6}\omega=0$ by $u_3$ gives
$r\wedge p_6=\iota_{u_6}\omega$. Thus
$f\wedge E=\iota_{u_6}\Omega$. Also $r(u_3)=0$, and the other two
existing forms both contain $dx$. This proves all the required
zeros for $f$. The remaining vector labels are $0,1,4,5,7,8$.
Label zero gives zero. Label one gives $-dy\wedge r$ and the
transverse label $k$ gives $r(u_k)dx\wedge p_k$. Apply the sign
of (1) using the position in this remaining list, retaining the
first step's sign.

The [replay](detectors.py) computes the contractions from exterior
products and checks closure, recovery of both vectors, all unwanted
wedges and both signed lists. The [receipt](detectors.json) gives
the number of occurrences by label and exact hashes of the polarized
terms. The generator `data()` returns their momenta, coefficients,
vector orders and form polarizations.

## A finite recovery functional on seven forms

Here is a construction that also treats a singular momentum configuration.
At generic balanced momenta let $A$ be the linear map on the complete
five-form symbol array given by the form-to-vector side of the Ward
identity, with its factor $g$ removed. Use all choices of six form
positions, all six-position covector tests and all ten constant
two-form basis entries, with the remaining four vector positions
tested on bases of their transverse spaces. The vector-to-form side
is a linear array $B(C_7)$, with precisely the signs in (1) before
singling out any special form. In particular
$$
 A(g C_5)=B(C_7).
$$
The [reverse theorem](reverse.md) proves full column rank at generic
momenta as a tensor statement. The proof there acts at a single
fixed momentum assignment satisfying finitely many open conditions,
with all vector polarizations allowed. It does not need variation of
the unknown array with the momenta.

For a five-form input in the preceding list, perturb the momenta by
$p_i(t)=p_i+tq_i$. Take $q_0,\ldots,q_8$ as independent indeterminates
and $q_9=-\sum_{i<9}q_i$. For each vector choose a fixed skew map
$D_i$ taking $p_i$ to $u_i$ and use $D_i p_i(t)$ as the varied vector.
Such a choice is $D_i=u_i\wedge v_i$ acting on the second index, where
$p_i(v_i)=1$. For each form keep any fixed potential $\alpha_i$ and
use $p_i(t)\wedge\alpha_i$. Every original momentum is nonzero.

For each integer $t=1,\ldots,31$ take the unique solution of the above
system over the rational function field of the $q_i$, and evaluate
it on these varied waves. This prescription is a linear functional
on the seven-form data in the range of the Ward relation. It can
equivalently use the first independent rows of $A$ in lexicographic
order. The smaller systems in the reverse proof give another elimination:
for each six-position equation solve first for a particular solution,
then match the three last-response spaces on the 980 repeated-label
entries. The 1056-column system determines the remaining entries.
All required generic minors stay nonzero over this field since
$t\ne0$.

The result at each $t$ is exactly the corresponding evaluation of
$g C_5$. On five forms both cochains have 25 momentum powers on
potentials and vectors together. For the graph this is $22+3$.
For the curvature bracket it is also 25, from determinant exponent
five and five vector polarizations with five potential covectors.
The varying vector polarizations cost at most five further degrees.
Thus these evaluations interpolate the value at zero by the weights
$(-1)^{t-1}\binom{31}{t}$. The result is independent of all the
indeterminates. Finally use the same signed five-form list.
This proves the seven-form row without requiring a rank assertion at
any exceptional original geometry. The recovery formula has not been
expanded numerically into seven-form evaluations.

~~~sh
python3 -B detectors.py | cmp - detectors.json
~~~
