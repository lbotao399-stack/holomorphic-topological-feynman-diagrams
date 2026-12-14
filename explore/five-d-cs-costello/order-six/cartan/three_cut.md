# The disk with two three-loop sides has strict sign

Disk **1055** in the [signed dictionary](disk_map.md) has trivalent
index 618. Its sixth-power density is **strictly negative at every
positive choice of the eighteen original lengths**, even before
averaging the two automorphisms or integrating the three mark
positions. In the normalization including $\pi^{-3}$,
$$
                          T[1055]<-3/10^{15}.
$$
This resolves the sign of the only three-loop cut left in that
power. At the other two powers the separation rule applies to
all thirteen [three-loop cuts](edge_rank.md) without the sign
assertion.

## Two three-loop vectors

For a three-row cycle basis $C$ on nine edges and two particular
routing columns $f$, use lengths $s$ and write
$$
 M=C\operatorname{diag}(s)C^t,\quad U=\det M,\quad
 L=M^{-1}C\operatorname{diag}(s)f,\quad J=U(f-C^tL).
$$
Use the two columns of $-L$ in the holomorphic volume $\Theta_3$
in [the trivalent convention](soft.md). Label indices from zero.
Let $\omega_s$ be the radial contraction of the ordered length
volume and put $\Omega=-dM\,M^{-1}\wedge dM/2$.
Define a three-entry column $P$ by
$$
 \frac{(-1)^k}{\sqrt U}
     \operatorname{Pf}(\Omega_{\widehat k})\wedge\Theta_3
       =\frac{P_k}{2U^{11/2}}\,\omega_s .                      \tag{1}
$$
The Pfaffian is a single two-form. Each $P_k$ is a homogeneous
polynomial of degree seven.

Indeed these forms kill radial scaling. After multiplying each
holomorphic block by $-M$, at each determinant factor one has the
[simple pole bound](poles.md#a-local-bound-valid-at-every-even-loop-number)
with three common one-forms $dM\,c$. A pole from the two-form
uses two, and every singular holomorphic row uses one. Thus at
most three extra powers besides the divisor $U^2$ are needed.
This argument permits a Pfaffian minor without a full even
Pfaffian. Varying the section removes its length as a possible
denominator. Under common length scaling the left form has
degree $1-3/2=-1/2$. The right radial volume has degree nine,
giving numerator degree $3\cdot11/2-9-1/2=7$.

For a second graph with cycle rows $B$, particular columns $h$
and lengths $t$, use $G,V,K,Q$ respectively for its metric,
determinant, current numerator and vector in (1).

## The cut identity

For an unmarked three-loop region put the inner nine edges first.
Orient the three crossing edges towards it, put them first on
the outer graph, and collapse the region there to a vertex. Write
$X=B_{:,0..1}^{\,t}$ for the two rows of crossing cycle currents
at the first two flags. Route the two unit inputs inside by $f$,
with positive incidence at those flags balanced at the third.
Thus the inner particular current for outer incoming currents
$p$ at the first two flags is $fp$. A compatible full cycle matrix
in this order is
$$
 \begin{pmatrix} C&0\\ X^tf^t&B\end{pmatrix}.
$$
Write $g_i$ for the three resistances of the inner response star.
If $R=f^t\operatorname{diag}(s)J$ then
$$
       U(g_0,g_1,g_2)=(R_{00}-R_{01},R_{11}-R_{01},R_{01}).
$$
This follows by minimizing the inner energy on the balanced flags.
The arms are nonnegative by [terminal elimination](star.md#proof-for-a-triangle-through-the-root).
In the outer lengths $t_i$ **add** $g_i$ to the actual crossing
length for $i=0,1,2$. Use the other six lengths unchanged. By
orthogonal lifting the full determinant is $UV$ and
$p=K_{0..1,:}/V$. Keep only the inner velocity array $w$ by
[the scale tangent restriction](soft.md#the-scale-tangent),
including the signed denominator in $w$.

Set the last inner shape length and last outer length to one,
and let $\lambda$ denote the actual last inner length. The inner
lengths are $\lambda s$, the crossing lengths $t_i-\lambda g_i$.
In the frozen orthogonal frame at each point the metric and its
differential are
$$
 \begin{pmatrix}\lambda M&0\\0&G\end{pmatrix},\qquad
 \begin{pmatrix}
 M\,d\lambda+\lambda dM&\lambda M\,dL\,X\\
 \lambda X^t dL^t M&dG
 \end{pmatrix}.
$$
The inner holomorphic differential in that frame is $\phi=-dL\,p$.
Indeed the change of incoming currents is carried by the
orthogonal lifts of outer cycles. The inner velocity column is
$v=-M^{-1}C\operatorname{diag}(s)w$.
The six inner holomorphic rows before insertion use only $dL$.
The exterior product must contain $d\lambda$, available only
in a mixed curvature entry, where it comes with $dL$. Hence an
outer insertion vanishes, as would **any** additional $dL$ in
the curvature after one inner insertion. The terminal currents
span the plane generically by the [cut argument](soft.md).
All identities after clearing denominators extend by regularity.

The mixed entry supplying $d\lambda$ is
$-d\lambda\wedge M\,dL\,X/2$.
Replace $dL$ by $-\phi p^{-1}$, then use
$\phi_{ia}\wedge\iota_v\Theta_{\rm inner}=v_{ia}\Theta_{\rm inner}$.
The sign from gathering the two inner blocks of three rows is
$(-1)^9=-1$, cancelling the minus in $Mv$.
The inner holomorphic volume is multiplied by $(\det p)^3$.
The mixed Pfaffian sign at indices $i,3+j$ is $(-1)^{i+j}$.
The other two curvature entries supply the two minors of (1)
with a factor $\lambda$ on the inner one. Including the metric
square root, the resulting density relative to positive
$d\lambda\,d^8s\,d^8t$ is
$$
 \boxed{\displaystyle
 \eta\,
 \frac{P^t C\operatorname{diag}(s)w\,\operatorname{adj}(p)XQ\,
        (\det p)^2}
      {8\sqrt\lambda\,U^{11/2} V^{11/2}} .}                      \tag{2}
$$
Here $\eta$ is minus the sign of the edge permutation times the
sign of the stacked incidence and cycle determinant in **original**
order and directions. The minus is the radial sign from omitting
edge 17. Moving $d\lambda$ across eight inner shape coordinates
costs no sign. The change to shifted outer lengths is triangular.
The only remaining $\lambda$ dependence in (2) is explicit.
Its positive range ends at $\min_{i:g_i>0} t_i/g_i$, giving
twice the square root of this endpoint in place of
$d\lambda/\sqrt\lambda$.

## The two orientations of disk 1055

Use the [replay](three_cut.py) matrices in the function called
**frames**. The following ordered lists use original vertex
numbers, with the crossing edges still shown before collapsing.

| Block | Edges in order |
|---|---|
| Inner | $(0,7),(0,8),(0,9),(1,6),(1,8),(1,9),(2,6),(2,7),(2,9)$ |
| Outer | $(3,8),(11,7),(12,6),(3,4),(3,5),(4,10),(10,5),(4,11),(5,12)$ |

The [disk transport](disk_map.md#matching-forms-with-their-signs)
gives the two inner velocities $w_6=-(a,1),w_7=(a,1)$ for $a=0,1$,
all other inner rows zero. Their average agrees with the trivalent
array. Here $\eta=1$, and $X$ takes the first two entries of $Q$.
Write
$$
 \begin{aligned}
 D&=P^t(s_7C_{:,7}-s_6 C_{:,6}),\\
 \Delta&=\det K_{0..1,:}/V,\\
 H_a&=-\frac{(aK_{11}-K_{10})Q_0+(K_{00}-aK_{01})Q_1}
                        {V\Delta}.
 \end{aligned}
$$
Every division displayed here is **polynomial**.
The [integer reconstruction](three_cut.json) gives the following
complete coefficient test.

| Polynomial | Degree | Terms | Least | Greatest | Value at ones |
|---|---:|---:|---:|---:|---:|
| $U,V$ each |3|50|1|1|50|
| $Ug_i$ each |4|30|1|1|30|
| $D$ |8|331|1|6|600|
| $\Delta$ |3|6|1|1|6|
| $H_0,H_1$ each |4|10|1|1|10|

In particular $\Delta$ is independent of the three shifted
lengths. Each monomial of $H_a$ uses these lengths with total
degree at most two. Now take $s$ to be the actual nine inner
lengths, $t$ the shifted nine outer lengths as above, and
$\mathcal U=UV$ the original determinant. Relative to the original
radial volume each oriented scalar is
$$
        -\frac{D(s)\,U(s)^2 H_a(t)\,\Delta(t)^3}
                      {8\mathcal U^{15/2}}.                    \tag{3}
$$
Indeed (2) at $\lambda=1$ gives (3) directly. The radial change
from the inner shape coordinates to the nine actual lengths
has absolute Jacobian $\lambda^8$, and (3) has inner degree
$8-11\cdot3/2=-17/2$ at fixed shifted outer lengths before this
Jacobian. Thus (3) holds for all scales. The shifted lengths are
positive. In fact expanding $U^2 H_a$ back into the actual lengths
leaves only nonnegative coefficients. Both original oriented
densities are strictly negative.

### Exact recovery

To compute (1) omit the last edge, setting its length to one.
Pick edges $i<j$ for the two-form, giving
$$
 -\tfrac12\det C_{\widehat k,\{i,j\}}\,
       C_i^tM^{-1}C_j
$$
where $C_i$ is the corresponding cycle column. Move the pair to
the front and use the determinant of the six remaining columns
$(J_e/U)\otimes C_e$ divided by $U^2$ for the holomorphic rows.
Expand in two triples and sum, with the signs of (1). Thus for
$P_k$ the numerator using $J$ and $\operatorname{adj}M$ is divided
by $U^4$. The same rule computes $Q$.

The checker takes all $6,435$ length settings $1+n_i$ on the
first eight edges with $\sum n_i\le7$ and $n_i\ge0$. It extracts
multivariate forward differences and uses the falling factorial
basis about one, triangular on this set. This recovers the whole
polynomial by the degree bound, restoring the last variable by
homogeneity. The initial evaluations of the degree at most three
polynomials use signed 64-bit integers. Their absolute term sums
at lengths eight are checked before evaluation. All larger products
and divisions use arbitrary precision integers. The replay checks
polynomial divisibility, the support and all three controls.

### A lower bound on the magnitude

For either orientation at all lengths one, the full determinant
is 4216 and the absolute cleared numerator including $1/8$ is
920160000. In logarithmic lengths take the hyperplane of sum
zero. Its Euclidean measure times $\sqrt{18}$ is projective
logarithmic measure, by taking differences with the last entry.
The ordinary radial measure also contributes the product of
all lengths, one on this hyperplane.

Use an isotropic Gaussian of variance $17/30$ in each of its
seventeen directions. The expected logarithm of the numerator
is at least the logarithm of its value at one by convexity of
logarithms of positive exponential sums. For the determinant
use the reverse estimate from concavity of the logarithm.
Every cotree has six entries and its log length sum has variance
$(6-36/18)17/30$, giving expected determinant $4216e^{17/15}$.
Applying Jensen to the integral divided by the Gaussian density
as in [the Gaussian bound](gaussian.md), its entropy term $17/2$
cancels $(15/2)(17/15)$. Consequently
$$
 -T[1055]\ge
 \frac{\sqrt{18}(17\pi/15)^{17/2}920160000}
 {\pi^3\,4216^{15/2}}>3/10^{15},
$$
where squaring and using $\pi>333/106$ suffices.

Generate the [trivalent stream](soft.md#explicit-six-loop-formula)
and run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B three_cut.py /tmp/cartan-six.jsonl | cmp - three_cut.json
~~~
