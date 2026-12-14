# Independence survives one chord integral

Fix an elementary simple triangle with $h>0$ even interior
vertices. For any **one** chord $e$, integrate the six
[directed motion densities](disk_support.md) in its positive
length with all other lengths fixed. The resulting functions
of the other lengths have rank six over the constants.
The [projective integral](disk_law.md) also preserves this rank
when two specific orbit directions are integrated together.

We prove this using a projective change of the harmonic positions.
At an interior edge the orbits of the two endpoint rescalings
turn the omitted integral into a family of straight lines with
two directions per Laplace parameter. At a boundary spoke just
one direction remains, and we use the variation of the projected
vertex in the [pressure calculation](disk_support.md#six-nonzero-loads-on-one-singular-realization).

## Full-length convention and convergence

Write $f_{AB}$ for the scalar of the directed motion against
the radial volume on all lengths $t$, using a fixed order of
chords and the same orientation for every motion. It has degree
$-3h$. Thus fixing some other edge as section leaves the
ordinary integral in $x=t_e$.

Here is a direct absolute convergence check. Use any sector
$t_1\ge\cdots\ge t_{3h}$, fix $t_1=1$ and use log ratios
$\log u_j$ with $u_j=t_{j+1}/t_j$. For grounded incidence
columns $c_i$ and $M=\sum t_i c_i c_i^{\mathsf T}$, put
$R_i=t_i M^{-1/2}c_ic_i^{\mathsf T}M^{-1/2}$. They are
positive semidefinite and sum to the identity. In the
Pfaffian, conjugating $dM$ by $M^{-1/2}$ cancels the
metric determinant. On log tangent $j$ this normalized
matrix is $\sum_{i>j}R_i$. Its commutator with any other
such matrix uses only products across the cut at $j$, by
subtracting the identity when needed. For $i\le j<l$,
$$
 \lVert R_i R_l\rVert
 \le\sqrt{t_i t_l}\,|c_i^{\mathsf T} M^{-1} c_l|
 \le \sqrt{t_l/t_i}\le\sqrt{u_j}.
$$
Indeed the intermediate expression uses two vectors of
norm at most one. The current $t_i c_i^{\mathsf T}M^{-1}c_l$
has magnitude at most one for unit injection across $l$,
by cutting a level of potential between the ends of $i$.
Here exterior vertices are identified in the grounded network.

The position columns and their motion derivatives are bounded
by the maximum principle. Their log-ratio derivatives are
$O(u_j)$ uniformly. To see this, solve for a harmonic column
by Cramer's rule. After expanding in incidences by
Cauchy–Binet, only independent $h$-subsets of columns occur
in the numerator or denominator, each with the same product
of edge weights times a constant for that subset. The greedy
basis reading the displayed edge order takes the largest
possible number from every prefix. Its monomial divides all
others in the $u_j$ coordinates. After removing it the
denominator has nonnegative coefficients and positive constant.
Hence all ordinary ratio derivatives are bounded on the cube.
Every log tangent is used once, so the coefficient is bounded
by a constant times $\min_j\sqrt{u_j}$, which is integrable
against the product of logarithmic measures by the geometric
mean bound. In particular each single chord integral exists,
and the absolute integral on any radial band
$0<m\le\sum_{f\ne e}t_f\le M_0$ is finite, with the
projective bound multiplied by $\log(M_0/m)$.

## Projective covariance

Prescribe three positive numbers $d_j$ on the exterior vertices.
Extend them harmonically to the interior. Write $d(P)$ for
the affine function with those boundary values, so $d_i=d(Y_i)$.
Use the projective map $P\mapsto P'$ which rescales the three
barycentric coordinates by $d_j$ and divides by $d(P)$.
It fixes the three corners. Change the lengths by
$$
                 t'_{ij}=d_i d_j t_{ij}.
$$
The new harmonic positions are the images of the old ones
by direct substitution, since $d_iY'_i$ and $d_i$ are harmonic.
In particular this is invertible using reciprocal boundary data.

For a graph with any prescribed boundary, the ordinary length
Jacobian of this harmonic rescaling is $\prod_i d_i^{\deg i}$
over all vertices. In logarithmic lengths it is one.
Indeed let $C$ be grounded signed incidence, $S$ its entrywise
absolute value, and $D$ the interior diagonal of $d$. The
logarithmic derivative matrix with an arbitrary orientation
of edges is
$$
 I-S^{\mathsf T}D^{-1} M^{-1} C
                  \operatorname{diag}\big(t_{ij}(d_i-d_j)\big).
$$
The last two factors times $S^{\mathsf T}$ give $MD-DM$,
including zero diagonal by harmonicity. Interchanging the
rectangular factors in the determinant leaves determinant
$\det(D^{-1}M^{-1}D M)=1$.

Consequently
$$
 f_{AB}(t')=C(d)\frac{d_A}{d_B}\,
           \prod_{i\ {\rm interior}}d_i^{-\deg i-3}\ f_{AB}(t),
 \qquad
 C(d)=\prod_{j\ {\rm exterior}}d_j^{h-\deg j}.                \tag{1}
$$
All degrees count only chords. For the form calculation use
the extended motion variable of [the support proof](support.md#an-internal-scale-direction).
The velocity transforms by $d_B/d_A$, by differentiation
along that side. The $2h$ position rows contribute
$\prod_{i\ {\rm interior}}(d_0d_1d_2/d_i^3)$ by the planar
projective Jacobian. On their common kernel the interior $d_i$
are fixed, even on the motion direction using the fixed
projective transformation of the plane. Since $M'=D M D$ by
harmonicity, the normalized curvature Pfaffian is unchanged
there. The full extended Jacobian is triangular in the
motion and length blocks, and common radial dilation is
preserved. This proves (1).

## Two interior endpoints

Remove $e=uv$ temporarily. Use the other lengths $y$ and
hold $u,v$ and the three old boundary vertices as terminals.
Eliminating the other interiors gives effective conductances
$$
             u\to j : a p_j,\qquad v\to j : b q_j,\qquad
                         uv : c
$$
for the three exterior labels $j$, with $p,q$ each summing to
one. These are the negatives of off-diagonal entries of the
Schur complement. Use all other entries as determined by the
actual network. The endpoint totals $a,b$ are positive.
For generic $y$ all three minors $p_i q_j-p_j q_i$, $i\ne j$,
are nonzero. Indeed after deleting the third exterior vertex,
4-connectivity gives two disjoint paths linking $u,v$ to
$i,j$ in some order. They do not use $e$ or exterior sides.
Take unit weights there and let all other conductances
decrease to zero. The limiting effective conductances give
two separate nonzero links, by continuity of the minimum
energy, testing any bounded extension on discarded vertices.
Thus none of the minors vanish identically. In particular
$p,q$ are independent.

A rescaling harmonic off the terminals multiplies every
effective transfer between terminals by the product of their
two assigned factors. Indeed the interior matrix and
off-diagonal terminal couplings transform by diagonal
congruence, which also gives the off-diagonal Schur entries.
Use endpoint factors $1/a,1/b$ and old boundary factors one.
This gives a unique normalized network $z$ with both totals
one. The inverse applies factors $a,b$ to that network.
The normalized profiles $p,q$ are unchanged and $c=gab$
for $g$ the normalized mutual conductance. Denote by $L_i$
the harmonic extension in $z$ of $a,b,1,1,1$. The length
change $z\mapsto y$ multiplies every remaining edge by
$L_i L_j$.

Restore $x>0$ and use the three variables
$$
 K=\frac{ab(c+x)}{ab+(a+b)(c+x)},\quad
 H=a-K,\quad J=b-K,\qquad \delta=H J-K^2.
$$
The domain is $H,J,K>0$, $\delta>0$, $K>g\delta$, by
$x=ab(K/\delta-g)$. At fixed $a,b$ one has
$dx=(ab)^2dK/\delta^2$. Put $s=p\cdot d$, $t=q\cdot d$
using just the exterior values in these products.
One has
$$
 d_u=s-(K/a)(s-t),\qquad d_v=t+(K/b)(s-t).
$$
Thus the new totals are $a'=a s d_u$, $b'=b t d_v$.
Substituting $c'+x'=d_ud_v(c+x)$ gives
$$
                 H'=s^2 H,\qquad J'=t^2 J,\qquad K'=stK.        \tag{2}
$$
In fact $a'b'+(a'+b')(c'+x')$ is the determinant of the
two-endpoint grounded matrix, so transforms by $(d_ud_v)^2$.
The normalized network $z'$ is obtained from $z$ by endpoint
factors $1/s,1/t$ and the exterior factors $d$, independently
of the three variables. In particular $g'=g/(st)$.
If $D_i$ denotes this last rescaling extended harmonically,
composition of the rescalings gives
$d_i=D_i L'_i/L_i$ at interior vertices. Composition follows
also by substituting into the harmonic equations.

### Laplace parameters

At fixed $z$ define the six functions
$$
     G_{AB}(H,J,K)=
       \frac{\prod_{i\ {\rm interior}}L_i^{\deg i+3}}{\delta^2}
                          f_{AB}(y,x),
$$
extended by zero outside their domain in the positive octant.
Formula (1) and the composition rule give
$$
   G'_{AB}(H',J',K')=C_*(d,z)(d_A/d_B)G_{AB}(H,J,K)              \tag{3}
$$
with a common nonzero scalar independent of the three variables.

The Laplace transforms $\widehat G_{AB}(\alpha,\beta,\chi)$
exist absolutely at all positive parameters for almost every
$z$. To verify this, in any local coordinates on the normalized
networks the length Jacobian proved above gives
$$
 dy=J_0(z)\prod_i L_i^{\deg' i}\,dz\,\frac{da}{a}\frac{db}{b},
$$
where $\deg'$ omits $e$ and $J_0$ is positive. Indeed the
endpoint rescalings act by translation on the two log totals
and leave the normalized coordinates fixed. The normalized
slice is smooth since those translations vary the totals
independently. Hence
$$
 J_0(z)|G_{AB}|\,dz\,dH\,dJ\,dK=
               |f_{AB}|\prod_i L_i^3\,dy\,dx.
$$
On compact sets of $z$, the $L_i$ are bounded above by
$1+a+b$. Also $\sum y_f$ is bounded below away from zero.
Indeed the graph on removing the two endpoints stays
connected, and there is an interior vertex left since
an even elementary disk has $h\ge4$. Some chord still
meets the exterior with the other end able to reach the
exterior without those endpoints. Both rescaling factors
there have a positive lower bound on compact sets.
The upper bound on $\sum y_f$ is a constant times
$(1+a+b)^2$. Since $a+b=H+J+2K$, exponential decay beats
the polynomial factor and the logarithmic band bound above,
by summing over unit intervals of $a+b$. Fubini applied to
a countable exhaustion and rational positive parameters gives
the assertion.

Suppose a combination with constant coefficients $l_{AB}$ has
zero chord integral for every choice of the other lengths.
Equivalently its combination of $G'_{AB}$ integrates to zero
along every line of fixed $a',b'$, using $dK'$. In the original
variables those lines by (2) have direction
$(-s^{-2},-t^{-2},(st)^{-1})$. The weight
$\exp(-\alpha H-\beta J-\chi K)$ is constant on such a line
when
$$
                    \chi=\alpha t/s+\beta s/t .
$$
Integrating over the lines, then the two remaining coordinates,
gives by (3)
$$
          \sum_{A\ne B} l_{AB}\,(d_A/d_B)
                      \widehat G_{AB}(\alpha,\beta,\chi)=0.     \tag{4}
$$
Only the unprimed absolute integrability is required because
the change is linear with constant Jacobian. We may use
every positive $d$ at the same $z$.

There is an open interval of attainable ratios
$r=s/t$, since $p,q$ are independent. Choose positive
parameters so that $\beta r^2-\chi r+\alpha$ has two distinct
roots in this interval. This is an open nonempty condition,
by choosing the two roots and $\beta$. Avoid the finitely
many exceptional ratios making an entry of $p-r q$ zero.
For either ratio, (4) holds on the open positive part of
the plane $(p-rq)\cdot d=0$. Clear the denominators, then
set $d_B=0$. The two terms with denominator $d_B$ give
$$
 (l_{AB}\widehat G_{AB})_{A\ne B}
         \quad\text{a multiple of}\quad (p_A-rq_A)_{A\ne B}.
$$
The two possible columns on the right are independent by
the nonzero minors above. Thus every product on the left
vanishes on an open set of Laplace parameters.

Each product consequently vanishes pointwise in the original
domain. Indeed the transforms are analytic on positive
parameters by the absolute exponential bounds. Equality at
all positive parameters implies equality of the original
functions almost everywhere, by first weighting by an
integrable positive exponential, then testing against
polynomials in $e^{-H},e^{-J},e^{-K}$ and using uniform
polynomial approximation on the closed cube. Continuity on
the domain completes the inference, also in $z$ since the
tested networks have full measure. Each $f_{AB}$ is nonzero
somewhere by [the pressure theorem](disk_support.md), so all
$l_{AB}$ vanish.

## One endpoint on the exterior

Write $e=uA$ with $A$ exterior, and call the other corners
$B,C$. Use one total $a$ at $u$ after omitting $e$,
with profile $p$ towards the three exterior vertices. In
particular $p_B,p_C>0$ by connectivity after the other two
corners are removed. Normalize $a$ to one and use the single
endpoint scaling as above. Put
$$
  K=\frac{ax}{a+x},\quad H=a-K,\quad x=\frac{aK}H,
  \qquad s=p\cdot d,\quad t=d_A.
$$
Then $dx=a^2 dK/H^2$ at fixed $a$. The full positive quadrant
$H,K>0$ is used. Now $d_u=(as+xt)/(a+x)$, so
$H'=s^2 H$, $K'=stK$, and the normalized network uses
the factor $1/s$ at $u$. The same proof with
$$
 G_{ij}(H,K)= f_{ij}(y,x)
                 \prod_{i'\ {\rm interior}} L_{i'}^{\deg i'+3}/H^2
$$
gives (4) at $\chi=\alpha t/s$ with no $\beta$ variable.
Indeed $dy$ uses $da/a$ alone and the one missing power of
$L_u=a$ again cancels. Absolute integrability follows by the
same band argument with a single removed vertex.

There is now just one ratio $r=\alpha/\chi$ in the open
interval $(p_A,\infty)$. Write $c_{ij}=l_{ij}\widehat G_{ij}$
and $n=p-r e_A$. By clearing denominators on the plane
$n\cdot d=0$ as before, we obtain
$$
              c_{ij}=m_j n_i\quad (i\ne j),\qquad
                            \sum_j m_j n_j=0 .                 \tag{5}
$$
The last equation follows by substitution back into (4).
In particular $p_C c_{BA}=p_B c_{CA}$. Since $p$ depends
only on $z$, inversion of the Laplace transform gives
$$
       Y_{uC} l_{BA} f_{BA}=Y_{uB} l_{CA} f_{CA}.               \tag{6}
$$
Here $Y_{uj}$ is the barycentric coordinate at $u$ towards
$j$. In fact both $p_B,p_C$ acquire the same factor
$a/(a+x)$ in the harmonic position of $u$.

Test (6) at the singular placement of the
[pressure proof](disk_support.md#the-leading-term-of-the-curvature).
The same common factor is removed and $f_{ij}$ is replaced
by its nonzero pressure. Postcompose the placement by an
affine shear adding a fixed planar vector times height to
each planar coordinate. All pressures are unchanged by
[the affine-chart formula](disk_support.md#independence-by-changing-the-affine-chart).
The planar position of $u$ varies over an open set because
its height is nonzero by independence with the three exterior
vertices. Therefore $l_{BA}=l_{CA}=0$.

Now $m_A=0$, and (5) gives $p_B^2 c_{CB}=-p_C^2 c_{BC}$.
The identical argument yields $l_{CB}=l_{BC}=0$. Hence all
three $m_j$ vanish, and the remaining two coefficients
vanish by Laplace inversion and pointwise nonvanishing.
This proves the rank assertion for every chord.

## Simultaneous independence for all omitted edges

The $6(3h+1)$ functions consisting of all the single chord
integrals and the original six densities are linearly independent
over the constants. We regard each omitted function as independent
of the missing variable on the full positive orthant.

Indeed $U=\det M$ and $U_e=U|_{t_e=0}$ are distinct irreducibles
over $\mathbb C$. The ordinary [tree argument](active_poles.md#the-pole-along-the-spanning-tree-polynomial)
applies after deleting one edge as well. For deletion of an
interior vertex the graph remains connected even without that
edge, since before grounding the original graph minus one
vertex is 3-connected. For deletion of ground, the graph
induced by interior vertices stays connected after deleting
any vertex as shown in the
[grounded minor proof](rooted_minor.md#the-initial-coefficient).
It has at least four vertices, so also stays connected on
removing an edge. All retained variables occur in a tree
monomial, which distinguishes the polynomials.

The original densities are rational functions times $\sqrt U$.
More precisely every denominator other than $\sqrt U$ can be
taken to be a power of $U$. The harmonic rows and curvature
have this property by inversion. Reading the projective
coefficient on a section could introduce one more variable
in the denominator, removed by varying the omitted section row.
Write $U=U_e+B_e x$. Every single chord integral is a rational
function times $\sqrt{U_e}$, by substituting
$u=\sqrt{U_e+B_e x}$ into a polynomial over a half-integral
power of $U$. Only even powers of $u$ occur and convergence
eliminates any polynomial part at infinity. Changing the sign
of one square root by continuation at its own simple divisor
therefore separates the groups in every constant relation.
Equivalently the $3h+1$ square classes are independent by
unique factorization. The rank of each group was already proved.
The generated field over the rational functions has degree
$2^{3h+1}$.

## Invariant weights

Fix one omitted edge. Let $c$ be the effective mutual
conductance between its endpoints after omitting it and
eliminating the interiors other than its endpoints, with
the exterior kept. For a spoke $uA$ this is $a p_A$.
In all cases $c>0$. An interior edge has a second path using
only interior vertices by the preceding connectivity argument.
For a spoke, remove the two other exterior vertices. The graph
is still 2-connected so the spoke has an alternate path.

Put $z_*=x/(x+c)$. For any finite linearly independent family
of bounded rational functions of $z_*$ with no poles in $(0,1)$,
take all six integrals per weight. Their rank is six times the
family size. In particular all polynomial moments of $z_*$
are independent across the six directions.

In fact $z_*$ is invariant under the projective transformations,
since the omitted-edge conductance and its effective replacement
transform by the same factor. All convergence bounds persist.
Replace $l_{ij}$ throughout by a linear combination of the
weights for that motion, carrying this factor **inside** the
Laplace transform. For an interior edge the two-plane proof
already gives pointwise vanishing of every product. The
spoke proof gives (6) with variable coefficients. To apply
the pressure test, multiply that pointwise relation by a
common rational function of $z_*$ so both coefficients have
finite limits at $z_*=\infty$, at least one nonzero if either
was nontrivial. At the singular pressure realization, elimination
of all nonroot interiors is regular by their independent Gram
rows, and
$$
                 x+c=0 .
$$
Indeed the entire three-component transfer row at $u$
vanishes. Its sum is zero by the singular grounded determinant,
and its planar moment vanishes by harmonicity. The three
corners are affinely independent. We may assume $x\ne0$.
In the Gale construction perturb one endpoint row in the
orthogonal complement of its nonneighbors. Its inner product
with the adjacent row can be made nonzero since those
nonneighbors together with that row are independent. All
open rank and pressure conditions persist. Thus $z_*^{-1}$
is regular and zero there. Applying the same shear proves a
contradiction. This removes both terms of (6) and likewise
the pair with squared barycentric factors, completing the
weighted case.

## Two spokes at one vertex

Suppose $uA,uB$ are both present. The integral over both
lengths of **each single motion** is nonzero as a function of
the remaining lengths. The same holds after multiplication by
any bounded continuous projectively invariant factor which is
nonzero on an open set. This assertion uses no rank assumption
on the six doubly integrated functions together.

Remove both spokes, of lengths $x,y$. Use the same one-endpoint
coordinates as before with total $a$ and profile $p$. In particular
$p_C>0$ at the third corner since removing $A,B$ preserves
connectivity. Put
$$
 (H,K,J)=\frac{a}{a+x+y}(a,x,y),\qquad s=p\cdot d .
$$
Then $a=H+K+J$, and $dx\,dy=a^3 dK\,dJ/H^3$ at fixed $a$.
The new variables are $(s^2H,s d_A K,s d_B J)$ since
$d_u=(as+xd_A+yd_B)/(a+x+y)$. The normalized network again
uses endpoint factor $1/s$. The proof for one spoke now uses
$H^3$ in place of $H^2$ below the length density. The ordinary
Jacobian lacks two factors $a$ from the missing spokes, and
the log measure contributes the third. This gives exactly
the same absolute Laplace bounds as before.

If the integral of a single weighted motion vanished identically,
the Laplace transform of this rescaled density would vanish
at all parameters
$$
                    \lambda(s^2,s d_A,s d_B),\qquad \lambda>0,
$$
since their exponent is constant on each plane of fixed new
total. These parameters contain an open set since $p_C>0$.
Inversion would then force the original weighted motion to
vanish identically. This is impossible by the single-motion
test and analyticity of the unweighted density.

For the repeated integral one can work first almost everywhere
by the band estimate. It also converges at every fixed positive
choice of the other lengths. In a sorted sector use the free
ratios at the gaps between the two variable lengths and the
nearest fixed lengths. Logarithmic coordinates of the two
lengths have unit Jacobian to any two independent such gaps.
The common bound by the minimum square root of all ratios
then gives integrability at zero and infinity.

## All polynomial moments on all chords

For each edge retain powers $z_*^j$ through degree $m$. Include
the original densities once. The simultaneous rank over the
constants is
$$
                         6\big(1+3h(m+1)\big).
$$
In particular this gives $222$ at $h=4,m=2$ and $330$ at
$h=6,m=2$.

To prove separation across different edges, put
$A=U_e$, $B=\partial_x U$ and $r^2=1-c B/A$ on each omitted edge.
This square is strictly between zero and one. For a spoke it is
$1-p_A$ where $A$ as a corner denotes the spoke endpoint.
For an interior edge the two-endpoint grounded determinant gives
$B/A=(a+b)/(ab+c(a+b))$.
Each moment is of the form
$$
      \frac1{\sqrt A}
        \left(R+S\,\frac{\operatorname{arctanh}(r)}r\right),
                                                                    \tag{7}
$$
for rational functions $R,S$, allowing the common constant
factors in the density. Indeed substitute
$u=\sqrt{A/(A+Bx)}$. Then $z_*=(1-u^2)/(1-r^2u^2)$.
The unweighted integrand becomes an even polynomial divided by
$\sqrt A$ with rational coefficients, by the argument for the
ordinary integral. After multiplication by $z_*^j$ expand the
polynomial in $1-r^2u^2$. The integrals
$I_n=\int_0^1(1-r^2u^2)^n du$ for nonnegative integers follow
by binomial expansion. For negative powers use
$$
 I_{-1}=\operatorname{arctanh}(r)/r,\qquad
 2(j-1) I_{-j}=(1-r^2)^{1-j}+(2j-3)I_{1-j}\qquad(j\ge2),
$$
by differentiating $u/(1-r^2u^2)^{j-1}$.

The function $c$ has neither a pole nor a zero generically at
$A=0$. For an interior edge its Schur numerator and denominator
have degrees at most $h-1$ and $h-2$, respectively. For a spoke
they have degrees at most $h$ and $h-1$. Here $cB/A=p_A$ is
nonconstant, so its degree-$h$ numerator cannot be a multiple
of $A$ since the Schur denominator is $B$. To see nonconstancy,
let the conductances on a path from the endpoint to another
exterior vertex tend to infinity, avoiding the first exterior
vertex and the third. The effective weight to the other exterior
vertex is unbounded while the weight to the first remains bounded,
by the energy principle and by the unchanged total at the first
vertex. Thus in either case $r^2$ has a simple pole along $A=0$.

Continue a proposed constant relation around a generic smooth
point of this divisor. All other groups are regular there.
Indeed the functions from omitting $f\ne e$ have all their
possible branch and pole loci independent of $t_f$, whereas
$A$ depends on $t_f$. The original density has only the
distinct determinant divisor. Near our divisor write
$\operatorname{arctanh}(r)=\operatorname{arctanh}(1/r)+c_0$
with $c_0$ locally constant on a slit neighborhood, by
differentiating. The $c_0/(r\sqrt A)$ term is single-valued
there, while the rest of (7) changes sign. Thus the combined
coefficients of this edge satisfy
$$
                    R+S\,\operatorname{arctanh}(1/r)/r=0 .
$$
The latter transcendental factor cannot be rational. Restrict
to a generic complex line on which $r^2$ is nonconstant and
pass to the compact curve of the square root. The nonconstant
meromorphic function $(r+1)/(r-1)$ has a zero, where its
logarithm has infinite additive monodromy. This contradicts
meromorphicity of $-2r R/S$ if $S$ is nonzero. Therefore
$R=S=0$ for the edge. Applying the invariant-weight result
to each edge and then the pressure theorem to the original
densities proves the rank.

## Exact controls

The [program](disk_marginal.py) computes all 648 single-chord
moments through degree two at four interior vertices for the
three elementary disks, six directions and twelve omitted
edges. The lengths in sorted chord order are $i^2+i+1$,
$i=0,\ldots,11$, except for the omitted variable.

In detail let $P=4\pi^2 U^{11/2} f$ with the
[oriented disk normalization](README.md#disk-formula).
The [local pole bound](../../cartan/poles.md#a-local-bound-valid-at-every-even-loop-number)
makes $P$ polynomial. Its degree in one length is at most
three. Indeed omit that differential and multiply the two
position blocks by $M$. As $x$ grows, ordinary columns and
curvature stay bounded, the motion column grows at most
linearly, and radial division costs $x$. This gives
$f=O(U^{-5/2})$ in this limit.
The replay interpolates at $x=1,2,3,4$ and tests also at
five. It uses the direct curvature wedge. For four chosen
length differentials its coefficient after removing the two
halves is the determinant of the four incidence columns times
the sum over three pairings, each pair using the metric
$M^{-1}$. Indeed expansion antisymmetrizes the row indices,
and the differential sign is already included in the
incidence determinant. The remaining position determinant
uses motion first and the seven complementary columns. The
last chord is the omitted radial differential in this wedge.

Writing $P=\sum p_i x^i$, the substitution for (7) gives
$$
 4\pi^2\sqrt A\int_0^\infty z_*^j f\,dx
 =\frac2{A^4 B}\sum_i p_i(A/B)^i
          \int_0^1\frac{u^{8-2i}(1-u^2)^{i+j}}
                         {(1-r^2u^2)^j}\,du .
$$
The [receipt](disk_marginal.json) stores the digest of the
twelve rows per disk and the first spoke and first interior
row in full. A row gives the chord index, $A,B,c,r^2$, then
for each motion and degree the rational pair multiplying
$1,I_{-1}$ in this last display. All degree-zero coefficients
are also checked by integrating the original polynomial
in $u$ before changing to $1-r^2u^2$.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B disk_marginal.py | cmp - disk_marginal.json
~~~
