# Independent checks of the angular calculation and three individual square integrals

The [angular calculation](../../explore/line-defects/4d-cs-crossing/fourth/variation/README.md)
derives the sum of the one-input line diagrams by differentiating
the two-input Ward identity. This internal review checks that argument
and separates its order-three one-input diagrams. Here the normalization
includes the sign of the rotating insertion and uses the coefficient
of the **third derivative** on the line. Testing on $z^3 X$ at line
position zero would give six times the listed values.

[Exact calculation](2026-12-13-angle-variation.py) ·
[Receipt](2026-12-13-angle-variation.json)

## Checking the two Stokes calculations

The local estimates in
[the limits proof](../../explore/line-defects/4d-cs-crossing/fourth/variation/limits.md)
apply to the angular family including the graphs with vanishing
fixed-angle integrals. The distinction is necessary for the rotating
single vertex. I checked in particular the following points.

* For a group on a line with $v$ bulk points and $m$ line points, the
  relative dimension is $d=4v+m-1$. With $k$ open slots, the internal
  form has degree $d+1-k$. For a pure bulk group these numbers are
  $d=4v-4$ and $d+3-k$. At the critical radial power, spectral rotation
  forces every external relative Taylor factor to be holomorphic.
  Every internal relative $dz$ is already used. Thus the full product
  without a radial logarithmic insertion is killed by contraction with
  radial dilation plus $i$ times spectral rotation. At a radial face
  only $k=2$ on a line, $k=1$ with the angle differential, and $k=4$
  in bulk can remain.
* For two nested clusters, dilation of the inner cluster relative to
  its own center and dilation of the entire outer cluster are linearly
  independent, including on the resolved ratio coordinates. On the
  leading coefficient their weighted versions both annihilate the
  graph form. One additional differential cannot raise the rank by two.
  Writing the consecutive scale ratios as $\delta_j$, the elementary
  bound for a product with one such differential therefore has terms
  $\prod_{j\ne i}\delta_j$ after rotation averaging. This estimate
  works by Taylor expansion in each ratio with the other ratios held
  fixed. The surviving zeroth coefficients in two distinct ratios
  vanish jointly. At most one geometric sum can cost $1/\eta$ for
  regulator exponent $\eta$. In particular the factor $\eta$ cannot
  leave a separate contribution on a corner.
* The original heat factors and their holomorphic derivatives obey
  the same bounds after extracting powers of the edge scale. Indeed,
  for an edge of scale $R$ set $u=tR^2$ in its Gaussian integral.
  On separated normalized supports all required derivatives are
  bounded by finite sums of moments $\int_0^\infty u^j e^{-cu}du$
  with $c>0$. Scaled heat bounds are held fixed during the Taylor test.
  The same argument applies after dividing distances by the length of
  a chosen pair, since the normalized separating length is bounded
  away from zero on its own scale. In particular the section used
  below for two slots of a chain is legitimate even when they are
  nonadjacent in the ordering.
* Restricting the overall link radius does not differentiate the tests.
  In a pure bulk group with spectral center $w$ the sum of squared
  spectral norms splits into the center term and a sum of squared
  relative norms. For a line group the spectral center is fixed at the
  line. Neither sum has a strictly positive holomorphic Taylor term
  in the relative coordinates. An exterior cutoff on the extreme line
  parameters is spectral independent and restricts to the same cutoff
  on a collapsed word. This is essential for sewing the angular
  family before removing the line cutoff.
* In the large-distance estimate the outgoing flags of translating
  blocks are counted at most twice. A nonsingleton pure bulk block
  with $v$ vertices has at least four outgoing flags by
  $2e\le3(v-1)-1$ on its internal edges. Singletons have three.
  Moving blocks containing line points need only one outgoing edge
  when each connected component meets both lines. Thus there is a
  strictly positive net decay exponent at every large gap even after
  allowing one growing center differential per pure bulk block.
  Components meeting only one line may be included in the finite
  Wilson box first. Their spectral character at zero regulator is
  nontrivial, so they give zero there.

The [orientation replay](../../explore/line-defects/4d-cs-crossing/fourth/variation/signs.md)
checks the increasing-radius signs and the Ward coefficient with
edge orientations explicit. In the two-input calculation the insertion
is the derivative of the sum with respect to a single coupling,
summed over slots. For the spectral translation, differentiating all
line slots simultaneously differentiates both input polynomials by
translation of the bulk variables. At fixed span the domain of each
bulk integration is the entire space. Thus finite heat cutoffs suffice
for this equality, and the differentiated estimates above pass it
to the link. The two solutions agree through order one, and at third
order their difference would be a multiple of $\partial_z^3$. The
Leibniz difference on $z^2 X/2,zY$ at zero is $-3[X,Y]$, which is
nonzero for suitable traceless inputs. Hence their third-order terms
agree. No condition from determinant fusion is used here.

## The decorated rotating vertex

Put $\lambda=N/(2\pi)$ and
$\gamma=N^2/144+N^2/(48\pi^2)+1/24$. Use the single rotating vertex
with its two line points fixed at zero and one, and differentiate
its two legs $r,s$ times in their line spectral coordinates. For
$h=r+s+1$ test with $z^h X$. Relative to the undifferentiated
normalization, the radial integral is
$$
 (r+1)!(s+1)!\int_{\mathbb R^4}
 \frac{|z|^{2h}\,d^4V}{H_0^{r+2}H_1^{s+2}},
 \qquad H_j=(x-j)^2+y^2+|z|^2 .
$$
In the two heat parameters $qu,q(1-u)$ the spectral Gaussian has
moment $h!/q^h$, and the shifted mass is
$\pi^2 e^{-qu(1-u)}/q^2$. The Jacobian is $q$. Integrating $q$
leaves
$$
 \pi^2 h!\int_0^1 u^r(1-u)^s\,du=\pi^2 r!s!.
$$
The original mass is $\pi^2$, so the exact decorated insertion
is $\lambda r!s!\,\partial_z^h/h!$ for **all** nonnegative $r,s$.
At order three the two possibilities $(2,0),(0,2)$ therefore
account for $2\lambda\gamma/3$ of the coefficient of $\partial_z^3$.
The Ward argument gives the total $\lambda\gamma$, leaving
$\lambda\gamma/3$ for the undecorated diagrams.

## The undecorated chain vanishes

The connected one-input graphs at this order have $v+m=7$.
The bulk internal count is $(3v-m-1)/2$, since the sole open
test belongs to a bulk vertex in any nontrivial connected graph.
The internal partial differential bound excludes $v\ge5$.
There must be at least $v-1$ bulk edges, hence $v\ge3$.
Two Wilson legs at one vertex already require the angular differential
to survive. At most one vertex can have such a pair. The possibilities
are therefore a three-vertex chain with the test at an end, and a
four-cycle with the test at one vertex. The replay checks all simple
labeled bulk graphs and possible test positions before ordering
their Wilson slots.

In a chain list the bulk points as $0,1,2$, with the test at $2$
and the repeated attachment at $0$. Use the two repeated slots as
the points zero and one of the line. The attachments at $1,2$ are
at $p,t$. In the moving frame the two horizontal differentials are
$dx-y\,d\theta,dy+x\,d\theta$. Write $b_i=\bar z_i$. Wedge the
six full propagator numerators in the order of the four attachments
from the line and the two internal edges $01,12$. In the relative
partial basis ordered by $(dx_i,dy_i,db_i)$ then $dp,dt,d\theta$
the resulting coefficient is
$$
 8b_0(b_1y_0-b_0y_1)(b_2y_1-b_1y_2).
$$
The replay computes this exterior product in twelve variables.

At fixed heat parameters and fixed allowed $p,t$, write $C$ for
the inverse of the bulk precision. The $y$ variables have covariance
$C/2$, and the spectral covariance between $z_i,b_j$ is $C_{ij}$.
There are no means in either group. Multiplication by $z_2^3$
and spectral averaging replace $b_j$ by $C_{2j}$ in this cubic and
multiply by $3!$. The resulting quadratic in $y$ averages to zero
because
$$
 C_{02}C_{11}=C_{01}C_{12}
$$
by tridiagonality of the precision. Thus **every ordered chain
vanishes** before the heat integrations.

## Three individual rotating square integrals

Use the vertex triples $(a,i,j),(b,j,k),(c,k,l),(X,l,i)$ with
test $X$ and Wilson labels $a,b,c$. Up to reflection of the square
the ordered representatives are $abc,acb,bac$. The ordered graph
has no nontrivial automorphism preserving the word. All four
reversals of cyclic orders together preserve the sign. The two
outer placements have identical integrals also by a half-turn of
the horizontal coordinates. Indeed the ordered parameters reverse
and negate, with positive total Jacobian sign on three positions.
The removed common translation reverses sign, canceling the sign of
the flag reversal. The angle differential is unchanged.

Denote the middle integral by $A$ and either outer integral by $B$,
including the orientation of the one-input insertion but excluding
color. Expanding all four commutators and contracting trace-dual
matrix units gives respectively the multipliers $N^3+2N,2N,2N$
of the traceless test. Scalar generators in any internal pair
commute and can be included. Since $A,B$ are independent of rank,
the already evaluated remaining sum gives
$$
 (N^3+2N)A+4NB=\frac{N\gamma}{6\pi}.
$$
The $N^3$ and $N$ terms determine
$$
 \boxed{A=\frac1{864\pi}+\frac1{288\pi^3},\qquad
 B=\frac1{864\pi}-\frac1{576\pi^3}.}
$$
This separates the three periods using the local Stokes identity
and independent color contractions. It is not an independent direct
integration of the square on its own.

## Crossing eigenvalues

As a check of the last integration, take separately the two exchange
eigenvalues $+1,-1$. Let $c_j$ denote the perpendicular eigenvalue
of $z^j[\hbar^j]R$ in that channel, and put
$\delta=N(\theta/\pi-1/2)/2$. The transport equation gives
$$
 c_4+3\delta c_3+3\delta^2 c_2+\delta^3 c_1
$$
at fourth order by expanding the translation of the spectral
separation. The replay checks both polynomials against the displayed
all-angle matrix. The argument concerns the complete coefficient
in the specified heat prescription. It leaves individual
general-angle fourth-order crossing integrals in their original series.

~~~sh
python -B 2026-12-13-angle-variation.py | cmp - 2026-12-13-angle-variation.json
~~~
