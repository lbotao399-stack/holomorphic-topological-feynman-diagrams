# The first two-hit term at pure flux

[Point operation](../../explore/twisted-holography-N4/symmetry/quantum.md) · [Independent determinant test](2026-12-14-flux-quantum.py) · [Results](2026-12-14-flux-quantum.json)

I checked the local holomorphic jet statement on the complement
of the brane. The previously computed
[unshifted scalar-square operation](../../explore/iib-bcov/operator/README.md#the-local-operator-phi22)
uses two primary scalar letters. The charged test here uses a
scalar and a tangent vector in the shifted theory. The
[primary bracket](../../explore/twisted-holography-N4/symmetry/extension.md)
was calculated with the Schouten convention.

## Length and the two Taylor operations

For a connected local marked graph at graph loop number $h$,
the interaction vertices have altogether
$2(g-h)+3(4h+1)+l$ flags. The internal edges consume
$2(5h+1)-k$ of these when $k$ point letters are hit.
Adding back the $r-k$ unhit fluctuation letters gives
$r+2g+1+l$ before inserting flux. The free coincidence
contraction of holomorphic jets vanishes since it contains
an antiholomorphic coordinate difference. In a local operation
the background insertions contribute by ordinary exterior
multiplication. Two of them vanish even after arbitrary
holomorphic derivatives, since they would require four
barred normal directions. The resulting lower bound is
$r+2g$. For one point letter and $h>0$ the sole incident
edge would be a bridge and the heat cofactor vanishes.
For $g=1,h=0,l=0$ the primary five-field vertex is zero
by conservation and positive determinant weight.
Thus no positive-genus contribution remains in lengths
below four. The first possible single-letter term from
a genus-one descendant has length four as well.

The classical variation has no constant term at the given
flux. Hence the quotient by length at least four really is
a complex. Its differential is classical, and its unary
and binary Taylor operations retain the primary symmetry
extension, including the nonsplitting test. This conclusion
does not promote filtered classes to cohomology classes of
the full quantum point algebra. Pointwise normal Dolbeault
values below are a separate test.

## Grounded determinant

Use the ordered hexagon of the scalar-square formula and
ground the marked vertex. Let the five integration vertices
have odd variables $\theta_j$ and put $\theta_0=\theta_6=0$.
For each edge insert one independent odd variable $a_e$ in
the five entries
$$
                 \theta_e-\theta_{e+1}+a_e y_e .
$$
Taking the product of the entries and extracting all six
$a_e$ on the left gives exactly the six contracted odd
volumes. Moving each $a_e$ to its required position passes
an even number of remaining entries of each preceding
edge. Append the scalar $\theta_j(v)$ as the final row.
The coefficient in auxiliary-first, vertex-major order
is therefore a single determinant of size 31. Its last
row can be written as the sum of edge differences from
$j$ through five. Each summand restores the volume on
that edge. The grounded incidence minors give
$$
           -\det(p_1,\ldots,p_5)\sum_{e=j}^5 t_e y_e(v)
$$
for the odd determinant when the times sum to one.
The heat factor is the other negative determinant. The
six signed current minors were checked separately.

The ordered integrand is quadratic in the unit-simplex
times, since each current equals its partial momentum
sum minus their time-weighted average. The normalized
simplex rule using each of six vertices with weight
$-1/14$ and each of fifteen edge midpoints with weight
$2/21$ has all first and second moments exactly. A further
interior point with six distinct times checks orientation.
I summed all 120 permutations and divided by $2\cdot5!$.
The three reduced values are $1/24,75/2,2842875/2$.
In the third fixture the vector also pairs with its own
momentum, so this checks its second contribution. In total
the replay checks 47,520 signed minors and 7,920 odd
determinants.

## Shift and residue

Write the tangent vector coefficient on the left. The
odd shift gives $\phi-\eta\mu^1$. Squaring and dividing
by two gives $\phi^2/2-\eta\phi\mu^1$. Moving the odd
differential past the left parameter cancels this minus
sign. Shifting all trace variables together preserves
the edge differences, and the flux contributes
$+\eta v_2 U$. Thus the first reduced value above has
the positive sign in (2). The ordinary closed heat
normalization multiplies it by $-\lambda^2/(2\pi i)^5$.
No multiplicity for the position of the flux remains
after the sum over permutations.

On the displayed four closed scalar lifts the corrections
already have positive barred degree. The degree-two test
therefore uses only their scalar terms. At zero tangent
position, each determinant takes one tangent derivative
of each of the first two functions, the remaining tangent
derivative hits the second, and the two functions of the
first two normal coordinates use those directions twice.
Thus the answer before the heat multiplier is
$Nw_3^2\partial_{w_3}^2 U/24$.
The radial factor is $12|w_3|^4/s^2$ times $U$ before
division by 24. Its normalized angular moment gives
$N/12$ because $\mathbb E(|w_3|^4/s^2)=1/6$.
Independently, differentiating $[w_3 U]=0$ once and twice
gives $[w_3^2\partial_{w_3}^2 U]=2[U]$.

A total normal derivative of the original marked expression
differentiates the entire output on evaluation. The scalar
and vector letters have zero background of their own. Hence
the normal classes are all $N[\partial_w^\alpha U]/12$.
The residue pairings with $w^\beta$ are diagonal, with
nonzero entries $N(-1)^{|\alpha|}\prod_i\alpha_i!/12$
at nonzero flux. The single-letter terms times a spectator
have length at least five. This nonzero length-four
product-rule defect persists under every multiplicative
automorphism of the truncated algebra, by conjugating the
Leibniz identity.

Run `python3 -B 2026-12-14-flux-quantum.py | cmp - 2026-12-14-flux-quantum.json`
from this directory.

## All genera and lower residue degrees

For $g>0$ take the symbol with $g+1$ point letters. Inclusion and
exclusion in the iterated graded commutator removes exactly the
graphs with any spectator. If deleting the point disconnects a
graph, independently dilating the components gives an extra
projective kernel, even with jet multipliers. Otherwise the
remaining graph has cycle rank $h-k+1$, so $k=g+1$ forces
$h=g$. Thus the leading length $3g+1$ on primary inputs requires
one flux, all vertices cubic. The common odd shift above works
before taking the marked derivatives. With $g+1$ undifferentiated
letters, the coefficient in the point polynomial is
$-\eta\phi^g\mu^1/g!$. With one differentiated letter keep the
polarization that differentiates each of the $g+1$ letters in
turn and averages. This normalization matters for the numbers below.

For the [three-plane identity](../../explore/iib-bcov/README.md#arbitrary-scalar-momenta-in-a-three-plane)
use $g$ donors of type $x_1$, $g$ of type $x_2$ with one distinguished
cubic, and $g$ of type $w_1$. Every nonzero triple must take one of
each, hence $(g!)^2$ unordered partitions. The remaining scalar
contributes $w_2^{2g}/(2g)!$, and the flux derivatives in every
determinant must take $w_3$. Indeed the flux momentum has no tangent
component. For the test with one $w_1$ on each tangent donor,
one gets $w_1^{2g}\partial_3^{2g}U$. Here and below $\partial_i$
differentiates the $i$-th normal coordinate. The coefficient after
differentiating $s^{-3}$ in $U$ is $(2g+2)!/2$. This cancels the
factor $(g+1)(2g+1)!$ in the denominator, leaving
$$
  \frac{(-1)^g\lambda^{2g}N g!}{(2\pi i)^{5g}2^g}
          (w_1\bar w_3/s)^{2g} U.
$$
Its class in the normal Dolbeault complex vanishes by $[w_1 U]=0$.

For the residue test with $w_1^2$ on each tangent donor and
$4g$ marked derivatives in $w_1$, one must use the fixed-position
formula **before** averaging the voltage. Each removed donor has
one column in each determinant. The cubic donor needs the extra
tangent derivative and therefore supplies the voltage. All tangent
derivative slots are forced. The normal-one donors each take two
derivatives from the determinants. Thus the marked derivative
operator acts on the remaining $2g$ squares and the flux.
Write $H_i$ for the fraction of a unit source at position $i$
reaching the selected marked spoke, and $H_B$ for the same
fraction at the flux endpoint $B$. The multinomial expansion and
$[w_1^k\partial_1^k\partial_3^{2g}U]=(-1)^kk![\partial_3^{2g}U]$
give exactly
$$
  (4g)!\prod_{i\text{ tangent donor}}(H_i-H_B)^2
          [\partial_3^{2g}U].
$$
For instance, on the spoke at $B$, the probability of using that
exit is strictly maximal at $B$ among the path vertices by the
discrete maximum principle. Its affine interpolation differs
from that maximum at almost every interior point of every edge.
The voltage on every donor is strictly positive away from ground.
This proves strict positivity on an open set. With even normal
powers $2d_i$ the identical argument replaces $4g$ by $\sum 2d_i$
and every square by its corresponding power.

There is a way to obtain every lower residue degree while staying
inside the three-plane identity. Tilt $x_1$ to $x_1+w_3$ throughout
and on one donor replace the divided square by
$(x_1+w_3)^{2+j}/(2+j)!$. The plane is now generated by the
covectors of $x_1+w_3,x_2,w_1$. In the ordered determinant with
the covector of $w_2$ and any normal flux momentum, the extra
$w_3$ makes no change since only the first row can supply $x_1$.
It also leaves the marked derivative and the voltage contraction
unchanged. The donor still vanishes normally, hence has a closed
lift. At $x=0$ it contributes $w_3^j/j!$ after the two derivatives.
Pairing against $w_3^{2g-j}$ gives
$$
  \left[\frac{w_3^j}{j!}\partial_3^{2g}U\right]
        =(-1)^j\binom{2g}{j}[\partial_3^{2g-j}U],
            \qquad 0\le j\le2g.
$$
The replay uses tilt coefficient two to check the extra $2^j$
and all residue pairings through genus six. The case $j=2g$
followed by arbitrary total normal derivatives already gives
the full principal Laurent span at each positive genus. These
are values in normal Dolbeault cohomology on closed input lifts.
This does not prove that the marked product itself defines a
class of the quantum differential.

## Exact recurrence for the first six angular coefficients

Use the [prefix fan variables](../../explore/iib-bcov/README.md#an-exact-matrix-element-of-the-scalar-differential-at-every-loop-order)
$l_i,b_i,R_i$. Write $V_i=G_{Bi}$ for the voltage with $V_g=1$.
For an edge with endpoint exit differences $x,y$ relative to $B$
and endpoint voltages $u,v$, attach the weight
$$
 f=\frac{x^2+xy+y^2}3+
    z\frac{(3x^2+2xy+y^2)u+(x^2+2xy+3y^2)v}{12}.
$$
This is the integral of the squared interpolated difference
times one plus $z$ times the interpolated voltage. Keep terms
through degree one in $z$. Multiply each omitted edge weight
of a spanning cotree by $f$. Let $C_i$ be this weighted sum on
the prefix divided by the ordinary tree polynomial, and $D_i$
the analogous sum for two-component forests separating $i$ from
ground, divided by that same polynomial times $R_i$. Thus
$C_0=1,D_0=f_0$. For the added chain edge $S$ and spoke $T$ put
$$
 Y=(1-l_i)f_S C_i+l_iD_i,\qquad
 C_{i+1}=b_i f_T C_i+(1-b_i)Y,\qquad D_{i+1}=f_T Y .
$$
For a connected final prefix the omitted spoke gives the first
term, the omitted chain and the previously split forest give
the other two. A split final prefix omits the new spoke.
These identities follow by dividing by $R_i+S+T$ for the
connected update and by $(R_i+S)T$ for the split update.
At unit weights both normalized states equal one.

The two tangent cotrees are independent at fixed times. Marking
one uniformly chosen donor on the second gives the desired
coefficient of $z$ in $C_g^2$ divided by $2g$. The normal-one
cotree has unit weight. Averaging the $g+1$ choices of marked
exit and restoring the labeled counts, the positive scalar
before the common physical factor is
$$
 \frac{(4g)!(g!)^3}{2g(g+1)}
 \sum_{\text{exit}}\int [z]C_g^2
 \prod_{i=0}^{g-1}l_i^{2(g-i)-2} b_i^{2i+1}(1-b_i)^2\,dl_i\,db_i.
$$

The implementation integrates the variables in increasing order
without storing all cotrees. Before the selected exit has appeared
the prefix exit probability is zero. Once present, denote that
probability for unit injection at the current last hub by $a_i$.
At the next step
$$
 a_{i+1}=b_i a_i+(1-b_i)\mathbf1_{T\text{ selected}},\qquad
 H_i=l_iH_{i+1}+(1-l_i)a_i,\qquad V_i=l_i V_{i+1}.
$$
These are the current splits in parallel and harmonic extension
in series. In particular $H_g=a_g$.

Carry the three products $C_i^{2-j}D_i^j$ for $j=0,1,2$.
They contain $2i+j$ factors of $f$ and all terms completing them
to $C_g^2$ require $4g-4i-2j$ more powers of exit differences.
After the exit has appeared use $a_i$ as the unit of exit
probability. Evaluate the prefix polynomials at $a_i h,a_i q$
for $H_i-H_B,H_B$, with the third variable $zV_i$, and include
$a_i^{4g-4i-2j}$ for the unfinished factors. Before the exit
use unit scale. The unit changes by $b_i$ after the chosen
exit, by $1-b_i$ when it first appears and by one otherwise.
Hence a term of degree $t+r$ in $h,q$ at the next step gains the
unit change to power $4g-4(i+1)-2j+t+r$. Negative unfinished
degrees cannot reach the final state. Integrate the resulting
powers by the elementary beta integral. At the end set $h=0,q=1$
and take the linear coefficient in $z$. The two branches for a
future or already chosen exit automatically sum the $g+1$ choices.

Only five polynomial variables occur during any transition,
with degrees bounded linearly in $g$. This gives polynomially
many rational operations. For $g=1,2,3$ the results are
$13/1260,30829/6174630,223241257516777/7724790437364000$,
in agreement with direct cotree enumeration. The
[exact record](2026-12-14-flux-quantum.json) continues through
genus six.
