# Two heavy faces of a cube

Every strictly convergent scalar integral on the cube at integer
level $q$ with positive integer Schwinger powers summing to $5q$
is a rational combination of **ordinary multiple zeta values of
weight at most seven** if two distinct faces each have total
power at least $2q$. Call such a face heavy. This includes the
complete signed bare integral at historical index 298 and certain
original current words of every length. It sharpens the
[weight-eight alternating bound](residual.md) in this sector.
Rationals have weight zero. No independence of values is assumed.

[Exact reduction](cube_lift.py) · [Receipt](cube_lift.json)

## Negative powers at a conformal star

Write $d(X,Y)=|X-Y|^2$. A star is the integral over its centre
$Y$ with measure $d^{2q}Y/\pi^q$, a factor $d(Y,X_i)^{-a_i}$
at each of its positive arms and $d(Y,B_j)^{r_j}$ at each
remaining arm. Take $1\le a_i<q$, $r_j\ge0$ integers with
$\sum a_i=2q+R$, $R=\sum r_j$. The anchors are distinct.
The star is absolutely convergent, including at infinity.

Pair some of the $R$ numerator factors with one another, always
between distinct anchors, and attach all others to the positive
arms. More precisely take nonnegative integers $k_{jl}=k_{lj}$
for $j\ne l$, and $h_{ji}$ with
$$
 \sum_{l\ne j} k_{jl}+\sum_i h_{ji}=r_j,\quad
 K=\sum_{j<l}k_{jl},\quad H_i=\sum_j h_{ji},\quad Q=q+R-K.
$$
For each choice use an ordinary positive star in dimension $2Q$
with powers $a_i+H_i$ to the $X_i$ alone, embedding the anchors
by zero padding. They sum to $2Q$ and each is less than $Q$.
Multiply by
$$
 (-1)^K\frac{\prod_j r_j!\ \prod_i (a_i)_{H_i}}
               {\prod_{j<l}k_{jl}!\ \prod_{ji}h_{ji}!}
 \prod_{j<l}d(B_j,B_l)^{k_{jl}}\prod_{ji}d(B_j,X_i)^{h_{ji}},
 \qquad (a)_h=\frac{\Gamma(a+h)}{\Gamma(a)}.                 \tag{1}
$$
The sum equals the original star.

To prove it introduce positive Schwinger parameters with sum $T$
and fractions $u_i$. Set $\bar X=\sum_i u_iX_i$,
$P=\sum_{i<j}u_i u_j d(X_i,X_j)$ and
$L_j=\sum_i u_i d(X_i,B_j)=P+d(\bar X,B_j)$.
Generate the numerator by extracting $\prod z_j^{r_j}$ in
$\exp(T\sum_j z_j d(Y,B_j))$ and multiplying by
$T^{-R}\prod r_j!$. At fixed interior $u$, integrate $Y$ by
completing the square. The new precision is $T(1-\sum z_j)$.
The remaining exponential has exponent
$$
 -\frac{T}{1-\sum z_j}
 \left(P-\sum_j z_jL_j+\sum_{j<l}z_jz_l d(B_j,B_l)\right).
$$
Both integrations are analytic for $z$ sufficiently small at this
fixed $u$. The radial integral uses $T^{q-1}dT$ and cancels exactly
the factor $(1-\sum z_j)^{-q}$ from the Gaussian. Thus take the
coefficient in the bracket to the power $-q$, times
$\Gamma(q)\prod_j r_j!\prod_i u_i^{a_i-1}/\Gamma(a_i)$ with
the gamma denominators understood as a product over $i$.
There are $R-K$ selected terms in the expansion. The resulting
$\Gamma(Q)P^{-Q}$ with shifted simplex powers is precisely the
positive star in (1).

The expansion is safe even under further absolutely convergent
integrations. Indeed $P\le L_j$ and
$d(B_j,B_l)P\le 2(L_j+L_l)P\le4L_jL_l$. Since $u_i d(X_i,B_j)\le L_j$,
each expanded term, after removing the common simplex measure, is
bounded in modulus by a constant times
$P^{-q}\prod (L_j/P)^{r_j}$. The unexpanded star bounds this
quantity from below up to a fixed positive constant. To see this,
let $Z$ have density $\pi^{-q}\exp(-|Z|^2)$. Uniformly in the
vectors $v_j$ one has
$$
 \mathbb E\prod_j |Z+v_j|^{2r_j}\ \ge c\prod_j(1+|v_j|^2)^{r_j}.
$$
Divide each vector sum by $\sqrt{1+|v_j|^2}$. The expectation of the
resulting product is continuous on the product of closed unit
hemispheres parameterizing $(v_j,1)/\sqrt{1+|v_j|^2}$ and strictly
positive everywhere, including the equators. Now take
$v_j=\sqrt T(\bar X-B_j)$ and restrict $1/P\le T\le2/P$ in
the original radial integral with weight $T^{q-1}e^{-TP}$.
This proves the lower bound and hence the absolute convergence
of every term separately.

Each term preserves the conformal power at every external anchor.
Under inversion a positive shifted star contributes its shifted
powers at its anchors, while the explicit factors of (1) subtract
$H_i$ at $X_i$ and $r_j$ at $B_j$. This also proves the statement
for external anchors in the lower dimension.
With exactly three positive arms the shifted star reduces to a
triangle. For each raised power $b$ put $Q-b$ on the opposite
edge and multiply by $\Gamma(Q-b)/\Gamma(b)$. This follows by
inverting about the third anchor and using the ordinary two-point
integral.

## Elimination in the dual octahedron

Use the [dual position formula](../zigzag-angular/dual.md#dual-edges).
The cube powers $\alpha_e$ become the position powers on its
octahedral dual, and the overall factor is
$\prod_e\Gamma(\alpha_e)/\Gamma(q)$. Complete by a vertex $A$
at infinity, joining it to each vertex with power $2q$ minus the
incident sum. The incident sum at $A$ is itself $2q$. All seven
vertices are now equivalent for fixing any three to $0,e,\infty$,
where $|e|=1$. Indeed translations, scalings and inversion give
the [completion rule](wagner/README.md#position-integral-and-four-anchors).
This argument still works after (1), by its external covariance.
For elimination at finite anchors one may choose all three fixed
points finite, including the usual factor
$[d_{12}d_{23}d_{13}]^q$ for these three points. This is obtained
by mapping them back to $0,e,\infty$. We always choose the three
fixed points among vertices that survive the eliminations.

Let $H$ be heavy and $B$ its opposite. The remaining four vertices
are called anchors here. Eliminate $H$ by (1) with its nonpositive
link to $A$. This gives one positive four-arm star and decreases
some powers from $A$ to the anchors. Every remaining variable has
total power $2q$. Every individual direct link of positive power
between distinct remaining points has power below $q$, by local
integrability at their isolated collision. To test any pair,
choose at most one of the pair among the fixed points. Positive
shifted stars are bounded below on compact sets by restricting
their centres to distant balls. Thus a remaining variable with
only direct links has at least three positive arms.

At least one link out of $A$ is still nonpositive because the
second heavy vertex survives. There are three cases.

* With three positive arms at $A$ use (1) and the triangle rule.
  Now $B$ has just four possible links. Reduce it to a triangle
  if only three are positive, or keep it as a positive star.
* With four positive arms and a nonpositive link to $B$ use (1)
  on $A$. Its star uses only the four anchors. The new direct
  powers from $B$ go only to the anchors, so treat it as before.
* Otherwise the unique nonpositive link of $A$ goes to one
  anchor $F$. Apply (1) at $A$, leaving a positive four-arm
  star at $B$ and the other three anchors. The first star
  has legs at $F$ and these same three anchors. Fix the latter
  three at $0,e,\infty$. The variables $F,B$ in $2q$ dimensions
  carry integer hub powers and are joined by one link of
  power $g<q$.

In each of the first two cases fix three anchors at $0,e,\infty$.
The last integral is a product of at most three star functions
of the fourth anchor and rational hub powers. All stars in the
argument below have positive powers summing to twice their own
level before sending an anchor to infinity.

## The bridge between stars in different dimensions

A positive star with one anchor sent to infinity is a three-point
integral with two hubs and one variable external point. It is
axial, so write $z=x\cdot e+\mathrm i|x-(x\cdot e)e|$. Its
value is a generalized single-valued hyperlogarithm of weight
at most two in the letters $0,1,\bar z$ by the
[path theorem](../source-support/weight.md#a-path-between-two-fixed-hubs)
with one integrated point. This description as a function of
$z,\bar z$ is unchanged when the external point is restricted to
the original dimension. Multiplying by integer hub powers costs
zero weight. The final axial integration of a convergent product
uses one primitive and residues, as in the proof of Theorem 45
of [Borinsky and Schnetz](https://arxiv.org/pdf/2105.05015).
In particular three stars followed by one integration cost at
most $3\cdot2+1=7$.

In the third case, if $g=-m\le0$, expand $d(F,B)^m$ and average
over the relative transverse angle. Odd moments vanish and the
even moments are rational by the beta integral. Each resulting
term separates into rational polynomials and two star factors.
Indeed each monomial is bounded in modulus by a fixed multiple of
$(|F|^2+|B|^2)^m$. Its integral against the separated positive
factors is finite. Restricting one point to a compact ball away
from the hubs bounds the other's tail with its full $2m$ moment.
Using a disjoint distant ball similarly gives local integrability.
Thus each one-point integration costs at most three, for at most
six in total.

For $1\le g<q$ first integrate $F$. Use the
[angular identity](../source-support/weight.md#angular-identity)
with $j=q-1-g$. It expresses this integration by convolutions
with $|x-y|^{-2(p-1)}$ in dimension $2p$, $q\le p\le q+j$.
The inputs are the same axial star function times integer hub
powers. Every term converges. Near the free point the kernel is
locally integrable and the star locally bounded. At the hubs the
extra transverse powers are bounded and at infinity the radial
gain $2(p-q)$ and polynomial growth at most $2(j-p+q)$ are
covered by the extra decay $2(j+p-q)$.

Here the star itself may live in dimension **higher** than $2p$.
To justify the weight cost of two we therefore use the function
version of the unit convolution step. The precise facts needed
from Borinsky and Schnetz are Theorem 34, Lemma 97 and the
determination of the homogeneous solution in Section 25.
We give the hypotheses explicitly.

* The input is real analytic off the hubs, even across the real
  axis, and in the indicated single-valued alphabet. Its convergent
  polar log series about either hub has radial powers $s\ge2M$,
  with $M$ an integer, and angular polynomials of parity $s$
  and degree at most $s-2M$. The nonzero leading degree is $2M$.
  This follows for the star in its own dimension from the
  [endpoint calculation](../source-support/weight.md#endpoint-justification-for-the-unit-edge-step).
  The cosine with the hub axis and the radius determine the same
  two arguments in any dimension. Integral hub powers preserve
  these assertions. The inverted input has the same properties.
* Local integrability in the convolution dimension gives
  $M\ge1-p$. The output is real analytic away from the hubs by
  the Poisson equation and analytic elliptic regularity, including
  through the open diagonal. Applying the spherical integral (2)
  of that endpoint calculation **in dimension $2p$** gives powers
  $s+2$ and nonnegative harmonic degrees, with possible logarithms
  at equality. Its convergence proof uses only the stated polar
  series and integrable tail. Thus the output has a convergent
  log-Laurent expansion with each exponent at least $2-p$ at
  the finite hubs. Inverting both variables gives input
  $|y|^{-2p-2} f(y/|y|^2)$ and exterior factor $|x|^{-2(p-1)}$,
  hence each output exponent is at most $-1$ at infinity.
* These are the boundary conditions for the unit-edge Poisson
  equation. With $n=p-2$, equation (139) of Lemma 97 gives
  two single-valued primitives. The innermost divisor has
  order at most $n$ on the diagonal, acting on an input already
  multiplied by $(z-\bar z)^{n+1}$. The rational and logarithmic
  homogeneous corrections of Section 25 use only coefficients
  of these primitives, subject to the endpoint bounds and
  regularity on the diagonal. This linear determination preserves
  the weight bound counting constants, exactly as in the proof
  of Theorem 45. Uniqueness also follows because a harmonic
  difference grows strictly more slowly than $|x|^{2-2p}$ at
  either finite puncture, so the punctures are removable, and
  tends to zero at infinity. These arguments require no
  same-dimension graph realization of the input and no assumption
  of general graphical-function conjectures.

The first integration therefore gives weight at most four. Multiply
by the other star and perform the final convergent axial integral
after recombination. Its weight is at most $4+2+1=7$. This
proves the scalar bound.

## Original diagram and exact reduction

For 298 the two faces lift to cyclic lists
$(2,6,10,11,7,4,8)$ and $(3,9,5,7,11,10,6)$, both containing
three source vertices. The source convention is the
[original one](README.md#current-and-orientation-conventions).
For either face scale its $m=7$ resistances by a common parameter.
The resistance polynomial $U$ vanishes to order one. Two independent
source directions supported on the face have exterior currents of
order at least one by the trial-energy and rationality argument
for the [prism](../source-support/prism.md#original-signed-densities).
Dependent triples already give zero. In the volume determinant
omit an exterior edge. Among its 15 columns the $15-m$ exterior
ones have limiting rank at most four, since only one source
direction remains there and the cycle supported on the face
restricts to zero. The minor has order at least $15-m-4$.
At level eight multiply by $U^5$ and divide by the unscaled
omitted time to obtain the polynomial numerator, by the same
Schur complement proof with five cycles. Counting the measure
adds $m$, giving at least $15-m-4+5+m=16$ on each face.

For each extra current factor measured outside both faces with
source at 10 and sink at 11, $UY$ has order at least two on
each face. Hence at word length $l$ both sums are at least
$16+2l=2(8+l)$. Strict inequalities pass termwise from the
tree formula by additivity of minimum degree under multiplication
by powers of $U$, as in the prism proof. Series integration
adds powers on chains and preserves the estimates. Thus the
weight bound includes all these words.

Run from this directory to reproduce the receipt and optionally
save every exact coefficient outside the checkout.

```sh
python3 -B cube_lift.py --archive /tmp/298.cube.gz > /tmp/298.cube.json
diff cube_lift.json /tmp/298.cube.json
```

The [driver](cube_lift.py) starts with the original signed
degree-24 numerator of 113,021 terms. After chain integration the
53,134 power tuples all pass strict dual cuts with minimum margin
one. All 384 tree complements coincide with the dual trees. The
two heavy vertices are 4 and 5. For each input choose the cheaper
first elimination by counting assignments in (1), breaking ties
toward 4. There are 120,216 first-star terms. At the next centre
117,320 terms have four positive powers and 2,896 have three.
They give 1,558,207 path terms and 10,184 product terms before
collection.

The archive stores a tuple of powers and a signed exact coefficient
on each line. Divide **all** coefficients by $108864000=21600\Gamma(8)$.
The factor $21600$ clears the initial coefficients after including
the edge gammas. The first 278,493 rows are paths. Read five
entries $g,r,h,s,a$, followed by three groups
$(h_i,l_i,a_i,t_i)$. The star of level $8+r$ has leg $h$ at
$F$ and $h_i$ at the fixed points. The star of level $8+s$
has leg $a$ at $B$ and $a_i$ at these points. The direct powers
from $F,B$ are $l_i,t_i$ and the bridge has power $g$.
Simultaneous fixed-point permutations and endpoint interchange
are used for collection. Writing
$L_i=l_i+\max(0,h+h_i-8-r)$ and
$R_i=t_i+\max(0,a+a_i-8-s)$, the minimum over
$8-L_i,8-R_i,16-L_i-R_i-g$ is two.
The final 1,597 rows give the two ordered star power lists on
four anchors, followed by their six direct powers in lexicographic
pair order. Pin the first three anchors to $0,e,\infty$ and
integrate the fourth. These are exact finite reductions and
arithmetic bounds. Expansion into individual zeta coefficients
is still open here.
