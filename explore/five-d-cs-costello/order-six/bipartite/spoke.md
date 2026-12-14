# A missing spoke on the completed six-point graph

Use the distance powers, convergence tests and normalized position
integral $J$ in [the bond calculation](bond.md). Take the four rim
powers $01,12,23,03$ odd and at least $-5$. All remaining powers
are strictly positive and even with one of the following exceptions.

* The spoke $04$ is missing.
* The two opposite spokes $04,25$ are missing.

Include all rotations, reflections and exchanges of $4,5$. A missing
spoke has exponent zero. There are **1,401,172 labelled tuples** in these
two families, forming **88,326 orbits**. Their exact rational span is
$$
 \sqrt\pi\ \operatorname{span}_{\mathbb Q}
 \left\{1,\pi^2,\pi^4,\zeta(3)-\frac{2}{21}\pi^2\log 2,
          4\beta(4)+\frac{\pi^2}{6}\beta(2)\right\},
 \qquad \beta(s)=\sum_{j\ge0}\frac{(-1)^j}{(2j+1)^s}.
$$
This equality is between rational subspaces of the reals. The [five independent coefficient
rows](spoke.json) prove the reverse inclusion by rational matrix
inversion, with no independence hypothesis on the named periods.
The real numbers in the braces have rational span of dimension at
least three by transcendence of $\pi$.

## Enumerating and determining the values

Fix $p_{04}=0$. Enumerate the four rim powers, allowing reversal,
then $p_{02},p_{13}$. The vertex sums force
$p_{45}=p_{01}+p_{12}+p_{23}+p_{03}+p_{02}+p_{13}-26$.
The total of the two spokes at each rim vertex is 26 minus its
incident rim and diagonal powers. Enumerating $p_{14},p_{24}$
therefore fixes the remaining entries by the vertex equation at 4.
Keep only the specified powers with each edge below 13 and each
triangle sum below 26, and record their least representatives under
the sixteen actions. The [replay](spoke.py) checks equality of this
set with the unknowns in the equation list.

Use the [divergence identity](../unaligned/README.md) in the
[exact solver](reduce.py), with derivative at $x$, centre $y$
and infinity $j$, imposing $y<j$ and $y,j\notin\{0,4\}$.
Each nonzero term retains $04=0$. Indeed any increase at $04$
from differentiation would be multiplied by zero. The strict
boundary flux tests in [the bond proof](bond.md) apply also here.
The reduced systems have no distributional boundary contributions.
The first fifteen base-18 digits of each [line](spoke.txt) give the
base powers increased by five. The last three digits are $x,y,j$.
One can select rows by sparse elimination over a prime field.
The replay performs the complete rational elimination, finds a pivot
for each unknown, then independently substitutes all ten coordinates
in every selected equation and in 5,007 further equations with
different tags.

## Boundary values

The right sides have **44,133 distinct orbits**. Here are the separate
evaluations, in order of precedence.

1. With $45=0$ use [the bond boundary](bond.py) on 10,549 inputs.
2. On 11,585 inputs with a missing diagonal use
   [the diagonal boundary](direct.py). The exception with
   $02=15=35=0$, including its relabellings, has a three-valent
   vertex 5 and is assigned to the next step.
3. On 8,903 inputs eliminate a three-valent vertex. Every nonzero
   incident exponent is positive since the other two are below 13
   and the sum is 26. For each incident exponent $r$, add $13-r$
   to the edge between the other two neighbours and multiply by
   $\Gamma((13-r)/2)/\Gamma(r/2)$. The resulting powers on five
   points have vertex sums 26. For 1,836 inputs there are two odd
   incident exponents before deletion, and the replay selects
   the [odd triangle with even spokes](../unaligned/star.py).
   For the other 7,067 inputs all three incident exponents are even.
   Find a triangle with two positive odd powers followed by one
   positive even power. Use the two remaining points as zero and
   infinity. The replay checks existence and the contour conditions
   below in every case. This step includes all 458 exceptional
   diagonal inputs.
4. For the remaining 13,096 inputs choose $04=15=0$. The selected
   equations have $p_{01}>0$ in this case. At 4, use the
   [four-point reflection](../unaligned/one.md) in pairs $(1,2)$
   and $(3,5)$. All four incident powers are positive even before
   reflection. The new rim $0,1,4,5$ has three positive odd powers
   followed by a positive even power, with zero at 2 and infinity
   at 3. Besides the four reflected powers, the only changes are
   to add $p_{14}+p_{24}-13$ to $12$ and subtract it from $35$.
   The prefactor contains $\Gamma((13-r)/2)/\Gamma(r/2)$ for
   each original incident power $r$.

Steps 3 and 4 always use a positive rim for the mixed calculation,
even when the initial tuple has a negative odd exponent. The other
positions, including powers to the fixed points, may be signed.
For the purely odd rim in step 3, [the signed rim proof](../unaligned/mzero.md)
uses the finite angular expansion at the signed powers. Every use
checks the radial margins and the convergence bound for the harmonic
sum. The stated family excludes the case with a negative
$01$ exponent and double vacancy $04=15=0$. No general boundary solver for that
case is required.

## Three or four rim vertices

The [mixed transform](../unaligned/one.md) extends without a
change of the final quadrature from four rim vertices to three.
Here is the normalization and convergence check. Let $l=3$ or $4$,
$q=13/2$, and take the ordinary powers $\beta_i$ on cyclic rim
edges $i,i+1$, and $\gamma_i$ to the hub, indexed from zero.
Only the final $\beta_{l-1}$ is integral. Put
$$
 c_i=\sum_{j=0}^i(2q-2\gamma_j-\beta_{j-1}-\beta_j),
 \quad h=13-2\beta_{l-1},\quad D_i=q-1-\beta_i.
$$
The vertex sums give $c_{l-1}=0$. For each sign use the multiset
$$
 P_\pm=\{\beta_{l-1}-\beta_i\pm c_i-2k:
          0\le i<l-1,\quad 0\le k\le D_i\}.
$$
The replay verifies integral poles of multiplicity at most two and
$$
 \max(0,\max P_+)+\max(0,\max P_-)<13-h .
$$
Hence the spherical transforms have a common contour already at
degree zero, and the product is absolutely integrable by at least
two rational factors. Positive rim powers give nonnegative harmonic
eigenvalues at distinct radii. Thus the same inverse Mellin
convolution and harmonic summation apply as in the four-edge proof.
There are $l-1$ free radii, $l$ transforms and a contour Jacobian
two. Accordingly the external factor after the reflection or
deletion multiplier is
$$
 \left(\frac{2}{\Gamma(q)}\right)^{l-1}
 \left(\frac{\Gamma(q)}{2}\right)^l
 \frac{2}{\Gamma(h/2)^2}
 \prod_i\frac{\Gamma(q-\beta_i)}{\Gamma(\beta_i)}
 =
 \frac{\Gamma(q)}{\Gamma(h/2)^2}
 \prod_i\frac{\Gamma(q-\beta_i)}{\Gamma(\beta_i)} .
$$
Its power of $\pi$ is $-1$ at $l=3$ and $-3/2$ at $l=4$.
Deletion of the three even edges gives $3/2$, and reflection of
four even edges gives $2$. Both mixed branches therefore have the
common overall factor $\sqrt\pi$. For the purely odd triangle the
deletion contributes $-1/2$ and the angular factor $-1$ before
summing the $\pi^2,\pi^4$ channels. This agrees with the same
normalization.

The replay uses the exact rational word arithmetic and
[beta identity](../unaligned/one.md#exact-evaluation-of-the-last-angular-constant).
All outputs use the common ten slots of the six-point solver with
$\pi^{-3/2}$ removed. For the 88,326 interior positions only slots
$1,2,3,7,8,9$ can survive. They multiply
$\pi^2,\pi^4,\pi^6,\pi^2\zeta(3),\pi^4\log 2,\pi^2K$, respectively,
where $K=4\beta(4)+\pi^2\beta(2)/6$ and slot numbers start at zero.
Twice slot 7 plus twenty-one times slot 8 vanishes on every row.

For a separate sign control, divide by $\sqrt\pi$ and use the
[rational enclosures](../unaligned/assemble.py) from the prism
calculation, rounding outwards to multiples of $10^{-36}$.
The arctangent series and the logarithm series alternate or have
geometrically bounded tails. For the Euler transform of the
alternating cubic sum the forward differences with positive
orientation are between zero and one by the integral of
$t^j(1-t)^k\log^2(t)/2$ from zero to one. This gives the tail
bound $2^{-160}$ before the factor $4/3$. For $K$ use the
[half-angle bound](../unaligned/one_bounds.py). The minimum
certified lower endpoint is greater than or equal to
$354093981894285194344/10^{30}$, strictly positive.

~~~sh
python3 -B spoke.py | cmp - spoke.json
~~~
