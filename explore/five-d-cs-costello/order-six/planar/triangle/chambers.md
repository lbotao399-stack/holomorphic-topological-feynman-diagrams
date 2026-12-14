# Changing the signs of the static direction

The fixed-position formula has a local change-of-sign law. It applies
before integrating the interior positions, so it also gives identities
with arbitrary bounded measurable weights of these positions.

Label the $h$ interior vertices in all possible ways. Keep the
[static form](static.md) and the orientations of the [single-integral
formula](join.md), now with an arbitrary direction $b$ having no zero
coordinates. For $h=1$ use $\alpha^*_{1,b}=\operatorname{sgn} b$,
the oriented extension of $\alpha^*_{1,1}=1$. Order both interior
coordinate blocks by labels. For a prescribed list $Y$ of positions
write $K_h(Y;b)$ for the signed density in these positions obtained
by summing $\sigma\alpha^*_{h,b}\wedge\Theta_h$ over **all labelled**
disks. Equivalently, integrate over the fiber at $Y$ with the fiber
orientation followed by the $\Theta_h$ orientation giving the
projective orientation. Put $K_0=1$.

**Theorem.** At almost every $Y$ with all positions inside the open
triangle, $K_h$ depends on $b$ only through its coordinate signs.
If $b_+,b_-$ differ only in the sign of entry $j$, positive first,
then
$$
 K_h(Y;b_+)-K_h(Y;b_-)
       =2(-1)^h K_{h-1}(Y_{\widehat j};b_{\widehat j}).       \tag{1}
$$
The hat denotes omission, retaining the other labels in order.
In particular no chamber of nonzero magnitudes needs to be chosen.
Write $C_h(Y)$ for the arithmetic mean of $K_h$ over the $2^h$
signs. Then $C_h=0$ for odd $h$ and for even $h$
$$
 \boxed{\displaystyle \mathbb E_Y C_h=2^h h!\,A_h}           \tag{2}
$$
with independent uniform positions and the even coefficients of
the [three-point recursion](README.md). The normalization includes
the labelling and the volume of the reference triangle.

## The oriented fibers

Fix the positions generically. For each disk the fiber is the
relative interior of the polytope cut out by
$$
 \sum_e t_e=1,\qquad t_e\ge 0,\qquad
 \sum_{k\text{ adjacent to }j} t_{jk}(Y_j-Y_k)=0
       \quad(1\le j\le h).
$$
Here exterior indices in the equations mean the fixed three corners.
Keep only disks with positive solutions. We may assume all triples
are noncollinear, and simultaneously impose the following regularity
for every active edge set on any subset of labels. Whenever its
positive lengths realize the prescribed positions and its grounded
metric is invertible, the position map has full rank on a normalized
section. These are finitely many regular-value conditions for smooth
maps, since the mean equations solve by an inverse matrix. They omit
only null sets by Sard's theorem and the product measure on the labels.
At a solution the derivative of the equations with positions held
fixed is obtained from the position derivative by multiplying each
block by the negative grounded metric. Thus each full fiber has
dimension $3h-1-2h=h-1$, with the orientation stated above.

At a boundary point call a vertex inactive if it has no positive
edge. Each connected component of positive edges containing interior
vertices has to touch the boundary. Otherwise the mean equations
force a constant value on a component of at least two vertices.
Thus on the active $a$ interior vertices the grounded metric is
invertible. If $m$ edges are positive, this stratum has dimension
$m-1-2a$. Planarity and simplicity give $m\le3a$ by adjoining
the three exterior sides. Hence the only possible facets are

* a single zero edge with all vertices active,
* a single inactive vertex and a complete triangulation on all
  other vertices.

In the second case exactly three edges disappear, so the inactive
vertex was inserted into one triangle. Conversely each positive
fiber for the reduced disk gives such a facet. The missing position
lies strictly in a unique face, where its three incident weights
in fixed proportions are the positive barycentric coordinates.
To see that this facet meets positive solutions, give those three
weights a small total. Correct the other lengths by a small amount
using the full row rank of the remaining mean and scale equations.

For the first case the other diagonal is a legal flip. The positive
configuration before collapse is an embedding by the [angle
argument](envelope.md#the-moving-position-integral). With positions
held fixed the remaining directions at both ends of the zero edge
still satisfy positive equilibrium at interior vertices. Hence the
merged angles are less than $\pi$, since otherwise the directions
would lie in a closed semicircle. At exterior vertices the full
corner angle is already less than $\pi$. The merged quadrilateral
is convex. The other diagonal is absent and can be opened using
the same rank argument. The two boundary orientations cancel by
the [single-edge calculation](join.md#single-edge-faces), since
the two lists of remaining lengths, equations and position rows
agree. For the inactive-vertex facet the reduced triangle embedding
used above also follows from the angle argument.

## An ordinary signed degree

Use a single independent standard Gaussian $f_e$ for every possible
pair of labelled endpoints, with edge differences always taken in
the same order. This couples the disks without changing any marginal.
Then $W=\sum c_e\sqrt{t_e}f_e$ agrees on a common flip facet.
With probability one it is nonzero on every closed fiber. Indeed on
a stratum with $a$ active vertices the $a$ active rows have full
Gaussian rank and the stratum has dimension at most $a-1$. Solving
for $a$ Gaussian coordinates and taking a countable exhaustion in
smooth positive charts gives a null exceptional set. The cases with
$a=0$ cannot occur by the scale equation.

Map each oriented fiber to the sphere by $W/|W|$. Multiply each
domain orientation by $\sigma$. The signed sum of these maps has
boundary only in the coordinate equators. This can be interpreted
as the sum of the images of oriented polytopes as singular chains,
subdividing shared facets in the same way. No smoothness is needed
on the polytopal boundary. Denote its degree at a point of the
complement of the equators by $d_h$. It is constant on each
orthant. Use the orientation with the outward radial vector first,
including the signs $+,-$ at the two points of $S^0$.

For $\widehat b=b/|b|$ one has
$$
 K_h(Y;b)=2^h\mathbb E_f\, d_h(\widehat b).                    \tag{3}
$$
In fact for a fixed direction off the equators the roots at either
ray are almost surely regular interior points. At a boundary
stratum with all vertices active, the $h-1$ rows $LW$ have full
Gaussian rank and the dimension is at most $h-2$. On the interior
the same rank gives regularity by the regular-value theorem applied
to the projection of the incidence set to the Gaussian variables.
The absolute root-count bound from the [Gaussian argument](static.md#fixed-position-estimate)
applies also with any nonzero fixed $b$ since only the rank of
$LC$ is required. In particular one may integrate the absolute
Jacobian before taking signed expectations. Equivalently solve
for $h-1$ Gaussian entries and use ordinary change of variables on
each regular chart. This identifies (1) of the static proof on the
fiber with $2^{h-1}$ times the expected signed counts at the two
rays. The determinant of the transverse rows agrees with the
sphere orientation at the positive ray and opposes it at the
negative ray. Including the sign factor thus gives
$d_h(\widehat b)+(-1)^h d_h(-\widehat b)$. Gaussian reflection
interchanges these counts with the sphere antipodal sign $(-1)^h$,
proving (3). For $h=1$ the same formula follows immediately from
the orientation of $S^0$ and the sign of the single disk.

## The one-coordinate wall

Order the omitted label first. The change of the incidence and
cycle sign under reordering is compensated by the target sphere
orientation. Examine the boundary across the first coordinate
equator away from the other equators. The difference of the
degrees on its two sides is the boundary degree there with the
orientation of the boundary of the positive hemisphere. This is
the ordinary sphere orientation on the remaining coordinates,
since the pair consisting of the radial vector and $-e_1$ has
the same orientation as $e_1$ and the radial vector.

Only facets with the first vertex inactive contribute. Put its
three edges first in the order around the reduced triangle.
By the [insertion sign](join.md#single-edge-faces) this adds
$\sigma=-1$ relative to the reduced graph. The outward small
scale sign is $(-1)^{3+1}=+1$. The two barycentric coordinates
of the inactive vertex give its two position rows with a positive
determinant relative to the oriented share simplex, modulo the
remaining position differentials. To put them together in
$\Theta_h$ costs $(-1)^{h-1}$. Moving this pair across the
remaining fiber costs no sign. Thus the oriented boundary chain
there is $(-1)^h$ times the reduced fiber chain. On this facet
$W$ is exactly zero in the first row and is the reduced Gaussian
section in all other rows. There is one insertion per reduced
fiber at the prescribed position. This proves the degree jump
$(-1)^h d_{h-1}$, and (3) gives (1). The initial jump at $h=1$
is $-2$, since $\sigma=-1$ and the position simplex has positive
orientation before this sign.

## All sign combinations

For $\epsilon_j=\operatorname{sgn} b_j$, (1) determines every
nonconstant coefficient in the expansion in products of signs.
Also $K_h(Y;-b)=(-1)^h K_h(Y;b)$ by (3). Consequently
$$
 K_h(Y;b)=
 \sum_{\substack{S\subseteq[ h ]\\ |S|\ {\rm even}}}
 (-1)^{\binom{h+1}2-\binom{|S|+1}2}
 C_{|S|}(Y_S)\prod_{j\notin S}\epsilon_j .                   \tag{4}
$$
Indeed taking a half-difference inserts exactly the factor $(-1)^h$
and deletes one label. The remaining coefficient is the mean in
the retained signs. Odd means vanish.

Set all signs positive and average the positions. By definition
$\mathbb E K_h(Y;\mathbf 1)=2^h h!\tau_h$. Multiply (4) by
$i^{h\bmod2}z^h/(2^h h!)$ and sum in $h$. The sign and phase
in each summand become $(-i)^{h-|S|}$. The right side is
$$
 e^{-iz/2}\sum_{r\ {\rm even}}
      \frac{\mathbb E C_r}{2^r r!}z^r .
$$
By the [static formula](join.md#recombination) the left side is
$e^{-iz/2}A(z)$. This proves (2). In particular independent signs
of any common mean $s$ yield the same series with phase
$e^{-isz/2}$. No hypothesis on independence of the actual
Gaussian degree contributions is used.

## Order six

Writing $m$ for the number of negative signs, the arithmetic
[replay](chambers.py) gives the following **differences** from
the sixth sign average. These are the exact reductions to
lower integrals. Complementary counts of negative signs agree.

| $m$ | $\mathbb E K_6-\mathbb E C_6$ |
|---:|---:|
| $0,6$ | $-402623/4725+130727\pi^2/16128$ |
| $1,5$ | $-355373/14175+130727\pi^2/48384$ |
| $2,4$ | $327023/70875-130727\pi^2/241920$ |
| $3$ | $393173/23625-130727\pi^2/80640$ |

In particular
$$
 46080\,k_6^{\rm top}=
 \mathbb E C_6-\frac{402623}{4725}+\frac{130727}{16128}\pi^2 .
$$
The known part lies strictly between $-6$ and $-5$, so the upper
estimate $\mathbb E C_6\le5$ would imply strict negativity.
All sign differences remove the same undetermined mean. No
identity obtained solely by subtracting chambers determines it.
The [receipt](chambers.json) checks every half-difference and
every mean through order seven, keeping the unknown mean symbolic.

~~~sh
python3 -B chambers.py | cmp - chambers.json
~~~

## A change of sign within one disk

Even with the fixed direction $b=\mathbf1$, a single sixth-order
static integrand takes both signs. This is a statement before the
fiber integral. In the [receipt](chambers.json) the two positive
length lists for disk 539 (zero-based in [tri](tri.py)) have
respective signs $-,+$. The disk, coordinate conventions, projective
chart and orientation are identical. Thus a uniform pointwise sign
argument on individual disks would fail.

Here is the exact rational test. Use the edge order in `diags`,
the sign $\sigma$ from `orientation`, and put $C_{je}=+1$ at the
first endpoint, $-1$ at the second and zero elsewhere, retaining
interior rows only. Write $X$ for the two exterior coordinate
differences, one row per edge, and set
$$
 R=X-C^{\mathsf T} M^{-1}C\,\mathrm{diag}(t) X .
$$
For $H$ stack the two blocks $C\,\mathrm{diag}(R^a)$, deleting
the last edge column in each. This represents the position rows
up to left multiplication of each block by $-M^{-1}$, hence up to
positive determinant. Let $K$ have as rows the kernel basis of
$H$ obtained by setting the free variables in increasing order to
successive coordinate vectors. Evaluate the angular form on those
five tangent rows, multiplying by
$-\sigma\det\binom K H$ to read the oriented sign. Indeed using
the rows of $H$ as the remaining test tangents gives the positive
factor $\det(HH^{\mathsf T})$, and the radial orientation on the
slice of constant last length has sign $(-1)^{18-1}$.

Use $B=e_1^{\mathsf T}$ and the five rows
$L_j=e_j^{\mathsf T}-B$ for $2\le j\le 6$. Put
$D_u=C\,\mathrm{diag}(K_u,0)C^{\mathsf T}$ for tangent $u$.
Conditioning on $W=zb$, the doubled tangent derivative of $LW$ has
mean $zL D_u M^{-1}b$. Its covariance with the derivative in
direction $v$, modulo terms symmetric in $u,v$, is
$-L D_u M^{-1}D_v L^{\mathsf T}$. This follows directly by
subtracting the covariance through $W$ from the unconditional
covariance, the latter being symmetric in $u,v$. Expand the ordered
determinant by all partial pairings of its rows and alternate the
tangent columns. With $s=(b^{\mathsf T}M^{-1}b)^{-1}$, each odd
number $r$ of unpaired rows gives
$$
 \int_{\mathbb R} z^r\operatorname{sgn}(z)e^{-z^2/(2s)}\,dz
   =2^{(r+1)/2}\big((r-1)/2\big)!\,s^{(r+1)/2}.
$$
Only strictly positive factors have been suppressed. The replay
compares the resulting two rationals with zero exactly, and records
a digest of each rational to keep the receipt small.
