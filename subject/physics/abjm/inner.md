# The matrix at a Bethe collision

**[P+C]** The [polynomial continuation](continuation.md)
gives one solution per occupation, and the
[Hermite equation](mobile.md) fixes the first displacement
of each colour. Here we calculate the next displacement
including arbitrary intersections. This gives a finite
test for regularity that does not require solving the
original Bethe equations.

Use $q=p\exp(\delta^2)$ and the lattice $(u,v)$ and numbers
$U_u,V_v$ of [the mobile calculation](mobile.md). Fix
a mobile orbit and one Hermite root $Z$. Keep all intervals
whose Hermite polynomial has that root. Each contributes
at most one copy, even for repeated occupation. At a site
$(u,v)$ retain the intervals covering the site. For an
interval $I$ in the $f$ direction with support
$v_0+1,\ldots,v_1$ assign the weight
$W_I=V_{v_0}=V_{v_1}$. In the $g$ direction assign
$W_I=U_{u_0}=U_{u_1}$. The weights are distinct.

In logarithmic coordinate $x$ about the site, all roots
in this cluster have

$$
 x=\delta Z+\delta^2 y+\text{terms of higher order}.
$$

The multiset of $y$ is the spectrum of the following matrix,
where the diagonal $Y_I$ is computed below from an isolated
interval and external matter factors,

$$
 \boxed{\displaystyle
 L_{II}=Y_I,\qquad
 L_{IJ}=\frac{W_I}{W_I-W_J}\quad(I\ne J).}
 \tag{1}
$$

Here $I,J$ label rows and columns in the interval basis.
No additive displacement is chosen for a multiple eigenvalue
beyond this order.

## Diagonal entries in the original two rows

Write $i$ for the site on the initial path. The classical
factor $t(i)$ at its limiting value is
$\xi_1(\omega p^i/\sqrt P)^{k+h}$ for even $i$ and
$\xi_2(\omega p^i)^{-k}$ for odd $i$. Multiply the classical
factors in interval $I$ through $i$ to obtain $P_i$.
Across every internal link set

$$
 Y_I(i+1)-Y_I(i)=\frac{1}{1-P_i^{-(-1)^i}} .
 \tag{2}
$$

The additive constant is fixed by the full product,

$$
 \sum_{\substack{i\in I\\\mathrm{sites}}} k_i Y_I(i)
 +\sum_{\substack{i\in I,\ j\ \mathrm{outside\ the\ orbit}\\
                   \mathrm{opposite\ nodes}}}
 (-1)^i K(z_j/(\omega p^i))=0 .
 \tag{3}
$$

Here $k_i=k+h$ on even sites, $-k$ on odd sites,
$z_j$ is each external limiting colour in the same common
coordinate, and
$K(s)=(p^{-1}-p)s/((s-p)(s-p^{-1}))=K(1/s)$.
The coefficient of a common shift in (3) is $h\ell$
for $\ell$ pairs. Equations (2) and (3) also apply to
each copy of a multiply occupied interval.

To prove this, use the generic [auxiliary shifts](continuation.md)
with exponential dependence on $\delta$, so distinct intervals
have independently shifted first displacements. Write the
displacements of copy $I$ as $\delta Z_I+\delta^2 Y_I(i)$
through second order. The proper prefixes give (2).
In the logarithm of the full product the linear classical
terms give the first sum in (3). Nonadjacent ratios give
the kernel $K$. For adjacent sites of **different** copies,
let the right minus left displacements be $\delta D+\delta^2 E$,
with $D\ne0$. The logarithm of the first-node matter ratio is

$$
 -\frac{\delta}{D}
 +\delta^2\left(\frac{E-1/2}{D^2}
              +\frac{p+p^{-1}}{2(p-p^{-1})}\right)
 +O(\delta^3).
 \tag{4}
$$

This follows by dividing the two shifted hyperbolic sines.
The second node has the negative. At order $\delta$ the
sum is the [Hermite force](mobile_lift.md) for identical
copies and zero between different intervals.

For the constant part of (4), extend $K$ to $p,p^{-1}$
by the common regular term in (4). Within the orbit the
sum of these $K$ terms between two intervals vanishes.
Indeed, in the same direction the two arrays of even sites
have the same mean, and the odd arrays are translated by
the same sign of one. The two lists of opposite-node
differences are negatives as multisets. In opposite
directions the translations have opposite signs and
the two lists are identical. In both cases the signed
sum cancels.

For different intervals, the coefficient of
$(Z_I-Z_J)^{-2}$ after summing (4) depends only on the
internal differences (2). A translation of either
interval would multiply the zero first-order force
coefficient. This remaining number is zero as well.
Here is one way to see the cancellation without assuming
distinct second-order displacements. Select only one copy
of each of these two intervals. Their initial-site
indicator vectors are independent since the intervals
are different. The order-two trace at each site is
polynomial in the auxiliary parameters by
[denominator removal](continuation.md). Subtracting the
known internal differences, the two additive constants
are therefore polynomial. The two first displacements
are independent, so a nonzero inverse-square term in
either full product would contradict polynomiality.
The coefficient was independent of any other copies
or external colours, proving the cancellation in general.

For identical copies the summed inverse-square term
is $-2\sigma(Y_I-Y_J)/(Z_I-Z_J)^2$, where the difference
is constant along the path and $\sigma$ is the sign of
the first site, as in [the stack calculation](mobile_lift.md).
Indeed on a shared link the two terms involving the
common spacing minus $1/2$ have opposite signs.
This gives the linearized Hermite system for the
unknown additive constants. Its matrix is invertible
and has constant row sum $h\ell$. The common solution
is exactly (3). This proves the claimed diagonal entries
for separated auxiliary shifts. At a shared leading
root their sum still gives the trace because the
first-order log correction in the scaled coordinate
is the sum of $-Y_I(i)/(z-Z_I)$, which specializes
by [continuation](continuation.md).

## From two rows to the whole lattice

Inside an interval, the diagonal at $(u,v)$ changes by

$$
 \begin{aligned}
 Y_I(u+1,v)-Y_I(u,v)&=\frac{U_u}{U_u-W_I},\\
 Y_I(u,v+1)-Y_I(u,v)&=\frac{W_I}{W_I-V_v}.
 \end{aligned}
 \tag{5}
$$

Only use a rule if both endpoints are in the interval.
On the original path these are (2), since the two
consecutive ratios of the classical prefix follow by
substitution of (3) of [the bound](mobile.md). They
extend consistently as they depend on separate
coordinates. At a boundary one uses just the rule along
the occupied line. For a direct check, remove all other
intervals. The separated calculation gives one root on
each occupied site of the initial rows. At a boundary
of the strip, (2) of the bound transports a root with
increment $c=U_u/(U_u-V_v)$ along the edge. In the
interior the two increments $a,b$ in (5) obey
$ab=c(a+b-1)$, obtained by multiplying the two monic
linear factors in the recurrence. Hence they give the
isolated solution everywhere. For several intervals
the order-one projected logarithm is linear in the
leading logarithms and the corrections. It propagates
the sum of the individual traces. This proves the trace
rule for every site.

## No intermediate displacement

After setting the auxiliary shifts to zero, suppose a
root about $\delta Z$ moves first at order $\eta=\delta^\gamma$
with $1<\gamma<2$. Take the smallest such exponent in
the original rows at this cluster. Scale
$x=\delta Z+\eta y$. As in [the bound](mobile.md), (2)
there shows that the leading monic factors separate into
two families and that the scaled roots stay bounded in
every fixed row. In this application other Hermite
roots have distances of order $\delta$, and sites outside
the orbit have distances of order one. Their log shifts
are analytic in the scaled cluster and start at order
$\delta$ or higher.

The first nonconstant shifts within the cluster are of
order $\delta^2/\eta$. Thus (6) of the bound applies
unchanged to the leading log derivatives at this scale.
On the $f$ lines, ratios of successive monic factors
are one at a singleton endpoint and inverse at the two
members of any matched pair. The trace at each site
in $y$ is zero, since the sum of the displacements
about $\delta Z$ has order at least two by the symmetric
coefficient calculation. In particular every line in
each family has zero trace, by reading it far from the
other family.

To exclude poles in a ratio of successive factors, retain the
terms quadratic in $\delta^2/\eta$ in the summed log
equation. The explicit variation of $T$ with the
coordinate is of order $\eta$, strictly higher than
$\delta^2/\eta$, as are the effects of the other clusters.
The double pole calculation (7)–(9) of the bound therefore
gives $a'+a^2=0$ for each increasing endpoint, with
$a=H'/H$ the log derivative of its ratio. Equivalently
$H''=0$. The ratio is constant or monic linear. Its
trace is zero, so it is $1$ or $y$. All leading
displacements vanish, a contradiction. This proves the
claimed scale, also on later rows by propagation.

## Determinant identity

Let $P_{u,v}(y)$ be the monic polynomial of second
displacements at $\delta Z$ on site $(u,v)$.
The leading recurrence at this scale is

$$
 \begin{aligned}
 (V_v-U_u)P_{u+1,v}(y)P_{u,v+1}(y)
 ={}&V_v P_{u+1,v+1}(y)P_{u,v}(y)\\
 &-U_u P_{u+1,v+1}(y+1)P_{u,v}(y-1).
 \end{aligned}
 \tag{6}
$$

All factors from outside the cluster have the same
leading coefficients in the two products on the right.
The leading monic coefficient fixes the multiplier on
the left.

Here is a direct proof that (1) satisfies (6). First
work in the interior of all strips. Let $W$ be the
diagonal matrix of their weights, $e$ the column of
ones and $C$ the off-diagonal matrix of (1) with diagonal
zero. For an arbitrary diagonal matrix $B$ put
$D(B)=\det(yI-B+C)$. This also equals
$\det(yI-B-C)$ by transposition and diagonal similarity.
Write $T_s=s(sI-W)^{-1}$ and abbreviate $U=U_u,V=V_v$
inside the identity. The needed formula is

$$
\begin{aligned}
 (V-U)D(B+T_U+T_V)D(B+I)
 ={}&V D(B+I+T_U)D(B+T_V)\\
 &-U D(B+T_U)D(B+I+T_V).
\end{aligned}
\tag{7}
$$

Indeed take $B+T_V$ to be the diagonal at $(u,v)$.
Then (5) adds $T_U$ horizontally and $I-T_V$ vertically.

For the proof put $M=yI-B+C$, $M_j=M-jI$,
$w=We$ and $\lambda_s=e^{\mathsf T}(sI-W)^{-1}$.
Direct multiplication gives

$$
 [M,W]=W-w e^{\mathsf T},\qquad
 (sI-W)(M-T_s)=M_1(sI-W)-w e^{\mathsf T}.
$$

Use $a_s=\lambda_s M_2^{-1}w$,
$b_s=\lambda_s M_2^{-1}Ww$,
$c_s=\lambda_s M_1^{-1}w$. The single determinant update
gives $D(B+T_s)/D(B+I)=1-c_s$ and
$D(B+I+T_s)/D(B+2I)=1-a_s$.
Applying the displayed identity twice and conjugating
$M-T_U-T_V$ by $(UI-W)(VI-W)$ gives

$$
 M_2-\frac{(VI-W)w\lambda_U}{V-U}
     +\frac{(UI-W)w\lambda_V}{V-U}.
$$

The rank-two determinant update therefore gives

$$
\begin{aligned}
 (V-U)\frac{D(B+T_U+T_V)}{D(B+2I)}
 ={}&V-U+U a_V-b_V-V a_U+b_U\\
 &+a_U b_V-b_U a_V .
\end{aligned}
$$

Since $M_2W=WM_1-w e^{\mathsf T}$,

$$
 s c_s=b_s+(1-a_s)e^{\mathsf T}M_1^{-1}w .
$$

Substitute to obtain $V(1-a_U)(1-c_V)-U(1-a_V)(1-c_U)$,
which proves (7).

At a boundary one weight equals $U$ or $V$. Approach
that value with independent parameters, adjusting the
corresponding diagonal entry of $B$ to keep the occupied
side finite. The entry on the empty side diverges.
Each product contains one determinant from the empty side.
Divide (7) by its leading divergent factor. This deletes the
row and column on the empty side. Simultaneous boundaries
belong to different weights and the same limit applies to
both. Thus the characteristic polynomials in (1) obey (6)
and have exactly the prescribed traces.

## Uniqueness from traces

Suppose two families of monic polynomials in (6) have
these degrees and traces but different logarithms at
infinity. Let $d\ge2$ be the first differing inverse
power of $y$ anywhere. Its coefficient has zero mixed
difference since a shift further lowers the degree in
$1/y$. It separates into two finite families. Take
$u$ large, and write $A_v$ for this coefficient on
the $f$ lines. Set $b_v=-d(A_{v+1}-A_v)$.

For explicit details sum the logarithmic version of (6)
over $v$ as in [the displacement calculation](mobile.md).
At order $y^{-d-1}$ the difference gives
$\sum_{\substack{v\in\mathbb Z\\\mathrm{sites}}}c_{u,v} b_v=0$.
Thus $b_w=-b_v$ on pairs and $b_v=0$ on singletons.
At the next order the shift derivative terms in (7)–(8)
of that calculation give $-(d+1)b_v$ in the linearized
equation (9). Indeed the derivative of $b_v y^{-d-1}$
is $-(d+1)b_v y^{-d-2}$. The squared log derivative
contributes $2m b_v$, where $m$ is the jump in the
number of intervals at the first endpoint. The coefficient
$U_u/V_v$ in (6) is constant in $y$, so there is no
classical slope term. Equivalently these are the double
poles obtained from the linear and quadratic shifts at
order $y^{-d-2}$. Higher shifts all start at $y^{-d-3}$.
It follows that

$$
 (2m-d-1)b_v=0,\qquad m\in\{0,1\}.
$$

The jump is at most one because each Hermite root is simple
for an individual interval type. Since $d\ge2$, all $b_v$
vanish. The same argument for the $g$ lines gives a
contradiction. This proves (1).

## A finite regularity test

At fixed $Z$ require the characteristic polynomials on the
two initial rows to be square-free. At consecutive sites
$i,i+1$ of the original path require the polynomial at
$i+1$ to be coprime to the polynomial at $i$ evaluated at
$y$ and at $y-1$. This excludes both the unshifted and the
shifted matter divisors. These tests are sufficient. Failure
requires going to higher order. Different orbits and
different first displacements are already separated.

Run `python subject/physics/abjm/nested.py` with python-flint.
The [replay](nested.py) compares (1) with the original
rational Bethe operators using one auxiliary parameter.
It takes $q=p(1+\delta^2)$ and changes each site factor by
$1+\delta r\,7^{i+25}$ in place of an exponential. The
logs give the same first-order independent separation for
the tested intervals, with higher shifts zero at $r=0$.
The proof of denominator removal works with these analytic
site factors by replacing the auxiliary exponents with
their power series, taking their successive differences on
the two line families. Only the first term enters the
double-pole coefficient.

Each tested interval occurs once. At order $j$ the
symmetric coefficient has degree at most $j$ in $r$.
Indeed after replacing $\delta$ by $\delta/r$, the
site factors stay fixed and the internal spacings scale
with $\delta^2/r^2$. Use first displacements in units
of $\delta$ and internal gaps in units of $\delta^2/r^2$.
The proper prefixes and divided full products have an
invertible limiting Jacobian also at $1/r=0$. Distinct
first displacements and the diagonal classical slopes
$h\ell$ suffice. Thus the rescaled coefficients are regular
at infinity. Regularity at $r=0$ follows from denominator
removal, and elsewhere the leading displacements are
distinct. The replay uses forward differences and two extra
nodes. All [132 characteristic polynomials](nested.log)
agree, with both regularity tests passing, including the
eightfold intersection at ranks $(36,36)$.
