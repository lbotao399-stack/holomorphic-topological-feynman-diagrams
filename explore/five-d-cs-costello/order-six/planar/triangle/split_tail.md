# Contracting one large edge in the signed Hermite tail

Use the [leading tail limit](leading_tail.md), with the signs
of [the Hermite expansion](hermite.md#formula) retained. The
following formula eliminates the relative two-dimensional position,
all the ways to split the two neighbor lists, all multiplicity
allocations between them, and one remaining scale. It holds at
every even order $h\ge2$. In particular the signed limit at six
points uses disks on **five** interior vertices. We do not infer
nonvanishing there from the absolute tail.

The [boundary formula](split_boundary.md) removes both remaining
scales. A [finite Pfaffian](tail_pfaffian.md) sums the active
series and gives the rooted support rule. The [signed evaluations](small_tail.md)
settle the four-point leading coefficient and leave only active
size five at six points.

## The contracted integral

Fix the unordered large edge $uv$ and put these labels first in
the order $u,v$, relabelling the other vertices consistently.
Use positive offsets $D_i$ and an exterior triangle of area $\Delta$.
Merge $u,v$ to a first interior label at position $Y$. Sum over
all labelled quotient disks $T'$ and nonnegative multiplicities
$n_e$ on their interior edges. Use odd degrees $d_i$ at all
other interior vertices and even degree $N$ at the merged one,
allowing $N=0$. For its neighbors $i$ set $n_i$ equal to the
multiplicity on the incident edge, zero at exterior corners.
Thus $N=\sum_i n_i$.

Use the usual positive equilibrium cone of $T'$ with lengths $w_e$,
and denote the incident lengths by $w_i$ at the merged vertex and
their sum by $T$. Append $g>0$ **after** the oriented cone
coordinates. All forms below are at fixed positions. Define
$$
 \begin{aligned}
 c&=(D_u+D_v)/g,\qquad l=T/g,\\
 \Phi&=e^{-(l+c)/2}\prod_i(w_i/g)^{n_i/2},
 & S&=d\log\Phi,\qquad B_i=d\log(w_i/g).
 \end{aligned}
$$
For the other interior rows take
$\rho_i=\prod_j(w_{ij}/(m_i+D_i))^{n_{ij}/2}$, where $m_i$
includes every incident length and the product uses the support.
Write $R$ for the ordered wedge of $d\log\rho_i$ over these rows.
In $R[i\gets\eta]$ replace just the row at $i$ by $\eta$.

List the neighbors of $Y$ in counterclockwise order.
The vectors $r_i=w_i(Y_i-Y)/g$ sum to zero. Write
$$
                 A=\sum_{i<j}\det(r_i,r_j)
$$
in this order, twice the oriented area of the closed polygon
whose consecutive increments are $r_i$. The value does not
depend on which neighbor is listed first. Form the $h$-form
$$
\begin{aligned}
 \Omega={}&\tfrac12 S\wedge\big(A\,dc+(N-l)\,dA\big)\wedge R\\
 &+\sum_{i:n_i>0}\frac{n_i}4\Big(
 dA\wedge B_i\wedge R+
 S\wedge B_i\wedge R[i\gets dA]\Big).                          \tag{1}
\end{aligned}
$$
The contribution of this large edge to the limit of $X^{5/2}$
times the signed tail is
$$
 \boxed{\displaystyle
 \frac{(-1)^{h/2+1}}{5\Delta}\left(\frac2\pi\right)^{(h+1)/2}
 \sum_{T',n}\sigma(T')
 \frac{\prod_{i\ne u,v}(d_i-2)!!}{\prod_e n_e!}
 \,\mathbb E\int \Phi\Big(\prod_{i\ne u,v}\rho_i\Big)\Omega .} \tag{2}
$$
The expectation is over $h-1$ independent uniform positions.
The full limit is obtained by summing (2) over the unordered
pairs. Group the terms in (1) before integrating. The proof
gives absolute convergence for each such grouped form and the
outer sum.

For an explicit elimination of $g$, put $s=1/g$, move $dg$
to the last slot and use $dg/g=-ds/s$, reversing the bounds.
Remove $s^{N/2}e^{-s(T+D_u+D_v)/2}$ from the scalar. All remaining
coefficients against $ds/s$ after reversal are polynomials in $s$
with powers at least two, since $A$ contributes $s^2$. Replace
each power $s^j$ by
$$
 \Gamma(j+N/2)\left(\frac{2}{T+D_u+D_v}\right)^{j+N/2}.
$$
This is an ordinary integral at each fixed positive $w$.
The gamma factors are factorials.

## Interior limits and the split coordinates

We justify using just the interior of the contracted cone. Use
the fixed-domain change of variables in the
[large-edge proof](leading_tail.md#fixed-integration-domain-and-an-integrable-majorant)
with $q=q_{uv}$, $Y_v=Y_u+z/q$ and $g=t_{uv}/q$. Choose one
share per row as in that proof. Work at generic data giving a
nonzero limiting density. At both endpoints
$q(1-P_{uv})$, $q(1-P_{vu})$ must stay bounded, by the exponential
bound even when a different edge was chosen. Consequently $g$
is bounded below by a positive number since the offsets are
positive. All other endpoint lengths are $O(g)$.
All length ratios here have extended limits by rationality in $1/q$.

The two adjacent faces at $uv$ have distinct opposite vertices.
No further common neighbor can survive. Such a neighbor would
give a nonfacial triangle with side $uv$, hence at least one
other position strictly inside that triangle. As $q$ increases
it would have to lie on a fixed limiting segment, a null
condition. Thus contracting $uv$ gives a simple triangular
disk $T'$ and only the two incident edges at those opposite
vertices are doubled before combining. This argument uses the
[embedding of positive solutions](chambers.md#the-oriented-fibers).

No other length can grow faster than $g$. Otherwise divide the
noncentral lengths by their maximum. Every edge touching a
merged endpoint disappears at this scale. On the remaining
$a$ active vertices the nonzero limiting lengths on $m$ edges
satisfy the $2a$ independent mean equations, with $m\le3a$ by
planarity. They prescribe all $a$ selected shares homogeneously
because the offsets disappear, a null set by the dimension
$m-2a-1<a$. Here and below the mean rank is the generic
simultaneous rank in the [fiber argument](chambers.md#the-oriented-fibers).

If $g$ tends to infinity, divide the noncentral lengths by $g$.
Allow the merged vertex and a total of $a$ active vertices on
the quotient. The merged vertex must be active, since otherwise
$z=0$ by the mean at $v$. Their $m$ positive quotient lengths
and at most two extra splits have at most $m-2a+2\le a+2$
parameters. They prescribe $z$, the two scaled selected
endpoint variables and the $a-1$ other active targets, in all
$a+3$ independent real coordinates. The mean at $v$ determines
$z$ by the sum of the scaled edge forces there. The other
targets are ratios or sums of scaled lengths, so the dimension
bound again gives a null set.

Thus $g$ has a finite positive limit. Every other interior
vertex stays active because its selected share is positive
and its offset fixed. The same count now adds one parameter
for $g$. Equality requires $m=3a$ and both splits strict.
This excludes all remaining faces. On this interior, a singular
limiting inverse for a selected chart also contributes on a null
set of targets. Indeed the map to the $a+3$ data just listed
is smooth between equal dimensions, so its critical values are
null. At a regular inverse the limiting equations with the
targets fixed are affine in the lengths and $g$, hence give
uniqueness. Their regular solutions persist for all sufficiently
large $q$ by the invertible linear system, with the rescaling
$g=t_{uv}/q$.

These arguments allow us to compute the signed limit by the
ordinary limiting differential form on the interior. In detail,
apply the share change of variables separately to each summand
of the determinant expansion by rows, omitting $R_*$ in (4) of
the leading tail proof and retaining the sign of that summand.
The same integrable bounds hold. On the regular interior,
the scaled row functions and their derivatives converge locally
by the elementary exponential limit and smooth linear inversion.
Changing the selected shares back to cone coordinates thus gives
the limiting wedge, also for any joint sum of finitely many
allocations. Each summand is absolutely integrable before this
finite regrouping. This avoids assuming domination in unbounded
length coordinates.

## Orientation and the two cuts

A split is specified by an ordered pair of distinct incident
edges $a,b$ at the merged vertex. Vertex $v$ receives the arc
from $a$ to $b$ in positive order, with both end edges shared.
Use continuous cut coordinates $\alpha,\beta$ along the cyclic
list, giving unit length to each entry. The fraction $x_i$ of
edge $i$ assigned to $v$ is the length of the part of that
unit interval in the positive arc. Thus on a cell $a\ne b$
the first fraction decreases with $\alpha$ and the last
increases with $\beta$. The vector $z$ is
$$
              z=\sum_i x_i r_i=Q(\beta)-Q(\alpha),           \tag{3}
$$
where $Q$ traverses the polygon linearly. This is precisely
the limiting mean equation at $v$. Conversely strict splits
on a positive quotient cone with (3) persist for fixed $z$
near the limit. Indeed the quotient means have full rank and
the two split variables have independent derivatives at $v$
by noncollinearity. The original equations are a smooth
perturbation of these, and all lengths stay positive.

To read the disk sign, order the old edges as in the quotient,
using the $u$-copy at each shared edge, and append
$uv,va,vb$. The [disk convention](tri.py) in this order gives
$\sigma(T)=-\sigma(T')$ for even $h$. For consecutive cuts the
split inserts a single vertex in the triangle $(u,a,b)$.
The insertion has sign $-1$ in the appended order by the
[incidence rule](join.md#the-faces-with-shrinking-cycles).
Moving the inserted vertex past $u$ costs a minus and moving
its three edges past $3(h-1)$ edges costs another. Moving
one cut by one edge without meeting the other is a single
diagonal flip. By [flip orientation](join.md#single-edge-faces)
it reverses the sign if the new diagonal uses the old slot.
Reinstating the stated copy order in that move makes one
transposition, cancelling the reversal. Every arc can be
shortened to consecutive cuts.

In the full mean rows add the $v$ row to the $u$ row in
each coordinate. Move the two $v$ equations to the end,
costing $(-1)^{3h-5}=-1$. The change from
$(w,g,\alpha,\beta)$ to the full edge list has sign $-1$
from the two split fractions, cancelling this. At fixed target
$z$, the last two mean differentials are $-g$ times the
two differentials of (3), using mean equations of the form
$\sum t_{ij}(Y_i-Y_j)=0$. Both scalar signs cancel. Thus
append $dz_1\wedge dz_2$ to the row wedge and integrate in
the order quotient cone, $g,\alpha,\beta$. In this assertion
the positive Jacobian of changing the two variables to $z$
is included in the wedge, with no extra factor of $g$.
The remaining sign is exactly the disk minus just obtained,
times the original Hermite sign. The density of $Y_v$ after
removing the area power of $q$ contributes $1/\Delta$.

## Summing the allocations

For a root neighbor $i$ with $n_i>0$ allocate $k_i$ to $v$ and
$n_i-k_i$ to $u$. A zero fraction forces the corresponding
multiplicity zero. The degree parity rule at the two endpoints
holds for exactly one parity of the large multiplicity since
$N$ is even. Both parities have the same limiting scalar and
the same tail factor $1/5$ in [the one-edge limit](leading_tail.md#one-large-edge).
After removing the powers of $q$ there, the two endpoint
functions are
$$
 f_v=e^{-(\sum_i x_i w_i+D_v)/(2g)}
          \prod_i (x_i w_i/g)^{k_i/2}
$$
and $f_u$ given by complementary fractions and multiplicities.
The other functions are $\rho_i$ times
$x_i^{k_i/2}(1-x_i)^{(n_i-k_i)/2}$ if adjacent, with
zero powers interpreted as one. Their product including both
endpoint functions is $\Phi\prod_i\rho_i$ times
$\prod_i x_i^{k_i}(1-x_i)^{n_i-k_i}$. The factorials therefore
turn the sum into the expectation over independent binomial
variables $k_i$ of parameters $n_i,x_i$, leaving the quotient
factorials in (2).

Use logarithmic derivatives of the row functions. Add the second
row to the first, writing the first two resulting rows as
$S',V'$ and the individual remaining rows as $R'_i$.
Their means are $S,V,d\log\rho_i$, where
$$
 V=-\tfrac12 d\big((\sum x_iw_i+D_v)/g\big)
      +\tfrac12\sum n_i(dx_i+x_i B_i).
$$
At a shared edge the centered variable $\xi_i=(k_i-n_i x_i)/2$
has variance $n_i x_i(1-x_i)/4$. Its contributions to the
three rows $S',V',R'_i$ respectively are
$$
 \xi_i\frac{dx_i}{x_i(1-x_i)},\qquad
 \xi_i\big(B_i+dx_i/x_i\big),\qquad
 \xi_i\frac{dx_i}{x_i(1-x_i)} .
$$
Unshared edges have no centered terms. By independence and
alternation, the only terms besides the wedge of the means
involve one pair of centered terms with one member in $V'$.
Their sum is
$$
 \sum_{i:n_i>0}\frac{n_i}4
 \left(dx_i\wedge B_i\wedge R+
     S\wedge B_i\wedge R[i\gets dx_i]\right).                \tag{4}
$$
This includes unshared edges by $dx_i=0$ on their cells.

## The polygon integral

Write $Z=dz_1\wedge dz_2$ and integrate forms over both cut
coordinates with these variables ordered last. Allow also cells
where both cuts are on one edge. There $z$ is a scalar times
the fixed vector $Y_i-Y$ even as the lengths vary, so $Z=0$.
The integral of $Z$ itself is zero by closure of the polygon.
For any scalar weights $b_i$ independent of the cuts, put
$B=\sum_i b_i$. If $F$ accumulates these weights linearly
from the start of the list, then
$$
 \sum_i x_i b_i=F(\beta)-F(\alpha)+B\,\mathbf1_{\alpha>\beta}.
$$
The two separated terms integrate to zero against $Z$ by
closure. The integral over $\alpha>\beta$ is
$$
 \int_{\alpha>\beta}\det(-Q'(\alpha),Q'(\beta))\,
        d\alpha\,d\beta
 =\int \det(Q(\alpha)-Q(0),Q'(\alpha))\,d\alpha=A .
$$
In particular each $x_i Z$ integrates to $A$. Differentiation
commutes with this integration on the cut square. Opposite outer
sides cancel by periodicity, inner boundaries cancel by matching
values and tangential derivatives, and on the diagonal $z=0$
identically, so the tangential restriction of $Z$ vanishes even
where $x_i$ jumps. As $dZ=0$, integration of $dx_i\wedge Z$
therefore gives $dA$.

Apply this identity to (4), preserving the slot of each one-form.
The mean term uses
$$
 \int V\wedge Z=
 -\tfrac12 d(lA)+\tfrac12 N\,dA+\tfrac A2\sum n_i B_i
 = A S+\tfrac12\big(A\,dc+(N-l)\,dA\big).
$$
The summand $A S$ vanishes against the first row $S$.
This proves (1). The remaining scalar in (2) follows from the
factor $\sqrt{2/\pi}$ for the two endpoint factorials, and
the summability and control of ties follow from the absolute
leading tail estimate.

## A two-point sign check

At $h=2$ the quotient is the one-vertex star of sign $-1$,
with $N=0$ and $w_i=T y_i$ for the three barycentric coordinates
of $Y$. Here $A=2\Delta l^2 y_1y_2y_3$. The form (1) is
$\tfrac34 A\,dc\wedge dl$, positive in $(T,g)$ since
$dc\wedge dl=(D_u+D_v)g^{-3}dT\wedge dg$. Its integral against
$e^{-(l+c)/2}$ is $48\Delta y_1y_2y_3$.
Averaging the barycentric product gives $1/60$, so (2) equals
$-4(2/\pi)^{3/2}/25$, agreeing with the independent two-point
calculation.

## Exact split checks

The [program](split_tail.py) verifies the ordered-edge sign ratio
$(-1)^n$ for all ordered splits at the first label of every
representative with $1\le n\le5$ quotient vertices. This includes
the required minus at odd $n$.

For $h=2,4,6$ it also computes (1) on the quotient obtained by
repeatedly inserting a vertex next to corner zero, the merged
vertex and the preceding insertion. It solves the equilibrium
system for integer edge weights, uses free columns of the mean
matrix for the length tangent coordinates and appends $g$.
At each tested multiplicity it independently inserts the two
cut variables, computes the original endpoint and remaining
logarithmic rows separately for every allocation, appends
$dz_1,dz_2$, takes the determinant and sums with the binomial
weights. No centered-row identity is used in that evaluation.
Integrate each cut coordinate on its own unit interval by the
nodes $1/5,2/5,3/5,4/5$ with weights $(11,1,1,11)/24$. This is
exact through degree three. The allocation sum is of that degree
at most in either cut coordinate, since only the mean $V$ and
the two $z$ derivatives can have affine dependence after (4).
The [receipt](split_tail.json) gives the signed coefficients in
the chosen free coordinates, before scalar weights or integration
in $g$. At four and six vertices it tests all root-interior
multiplicities equal to one, then changes the first to three,
then adds multiplicity two between the first two other vertices.

~~~sh
python3 -B split_tail.py | cmp - split_tail.json
~~~
