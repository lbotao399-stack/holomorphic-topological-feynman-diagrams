# Two exact boundary families by reflection of a four-point integral

For the [unaligned prism](ibp.py) take the vertex order $1,2,A,B,X,Y$.
A row lists twice the position powers, first on $12,1A,1B,2A,2B,AB$,
then from $X$ to the four earlier vertices in order, then from $Y$
to those four, finally on $XY$. Each incident sum is 26. Fix three
points at zero, a unit vector, and infinity, drop the distances to
infinity and use $d^{13}x/\pi^{13/2}$ on the other three points.
In particular there is no radial factor for the unit vector here.

The [exact calculation](mzero.py) gives
$\sqrt\pi\,(\mathbb Q+\mathbb Q\pi^2)$ separately on each of the
following families. Both rational spans are sharp.

| Boundary family | Distinct inputs | Independent pairs, determinant in the indicated basis |
|---|---:|---:|
| $XY=0$ | 1,812 | $-2/82046671875$ |
| $12=0$ after assigning the first family | 2,603 | $-4358479/28810829817907200000$ |

An edge set to zero in this table means zero power. All 4,415
inputs and their signs can be recovered by running the
[second calculation](mzero_triangles.py). The [receipt](mzero.json)
includes both ordered pairs (second then first for the determinant),
the reflection counts and the hash of each ordered list of values.

## One-variable proof of the reflection

Take a four-valent integration point with strictly positive powers
$\beta_i<q=13/2$ summing to $2q$. Move the gauge if necessary so
the four neighbours are finite. The normalized Gaussian integral,
multiplied by $\prod_i\Gamma(\beta_i)$, is the projective integral
$$
 \Gamma(q)\int \prod_i t_i^{\beta_i}
 \left(\sum_{i<j}|x_i-x_j|^2t_it_j\right)^{-q}\Omega_{\log t}.
$$
Indeed fixing the sum of the four Schwinger parameters to one and
integrating their common scale gives this expression. The measure
is the product of logarithmic differentials with one scale removed.

Choose two neighbours $i,j$ and call the others $k,l$. Keep the ratios
in both pairs fixed and scale the first pair by $\lambda$, using the
second pair to set the projective scale. Put
$\delta=\beta_i+\beta_j-q$, $P=|x_i-x_j|^2t_it_j$,
$R=|x_k-x_l|^2t_kt_l$ before this scaling, and let $C$ be the sum
of the four cross terms. The scale integral is
$$
 \int_0^\infty
 \frac{\lambda^\delta}{(P\lambda+C+R/\lambda)^q}
 \frac{d\lambda}{\lambda}.
$$
The substitution $\lambda=R/(P\lambda')$ reverses the exponent
and gives the factor $(R/P)^\delta$. Thus decrease $\beta_i,\beta_j$
by $\delta$, increase $\beta_k,\beta_l$ by $\delta$, increase the
edge power $ij$ by $\delta$ and decrease $kl$ by $\delta$.
The old integral equals the new one times
$\prod_h\Gamma(\beta'_h)/\Gamma(\beta_h)$. Every new incident power
at the centre is $q$ minus its partner, hence in $(0,q)$. The two
external power changes need no positivity. The calculation holds on
distinct neighbours by positive integration and the outer integral
preserves equality. Global convergence is checked again at each
step by the strict edge and triangle cuts (complements suffice for
six balanced vertices).

Use indices starting at zero only for the following triples
(centre, first neighbour, second neighbour). The $XY=0$ entries use
$(4,0,2)$. Among the remaining $12=0$ entries, 2,416 use
$(0,2,5),(2,0,4)$ and 187 use $(1,2,4),(3,0,4)$. Each row has a
net factor $\pi^2$ times a rational number. After the reflections,
one can take the four-cycle $(A,X,B,Y)$ with hub 1 or
$(1,A,2,B)$ with hub $X$, and put the remaining vertex at infinity.
Both diagonals are absent, and all four rim powers are strictly
half-integral, possibly negative.

## Why two pole lattices give only two periods

Use the [angular calculation](../aligned/README.md) without a chord.
Write $r_i,h_i$ for the doubled rim and spoke powers, with $r_i$
joining cyclic positions $i,i+1$. Define
$$
 d_i=(11-r_i)/2,\qquad
 A_i=13-h_i-(r_{i-1}+r_i)/2,\qquad c_i=\sum_{j=0}^i A_j .
$$
The $d_i$ are nonnegative integers and $c_3=0$. Also $\sum_i d_i\ge3$
by the strict cut for the four rim points. The terminating Gegenbauer
formula works for every negative odd $r_i$ by the same polynomial
expansion at nonzero log-radius difference, with gamma factors
continued by recurrence. The angular sum at harmonic degree $n$ uses
$s=n+11/2$. Its integrated large-degree bound is
$O(s^{4-2\sum_i d_i})$, summable already for $\sum_i d_i=3$.
For a direct estimate, a rim eigenvalue at log gap $v$ has the
Euler integral with prefactor $e^{-(s-d_i)|v|}$ and integrand
$t^{s-d_i-1}(1-t)^{d_i}(1-te^{-2|v|})^{d_i}$, up to a fixed constant.
The substitution $t=e^{-u}$ bounds it by a constant times
$s^{-2d_i-1}e^{-s|v|/4}$ for large $s$. Include the multiplicity
of degree eleven and the three radial integrals with cost $s^{-3}$.
At finite degree the strict radial margins in the replay give
absolute integrability even for negative rim powers.

The list of doubled radial nodes is the multiset
$$
 \{c_i-d_i+2j:0\le j\le d_i,\ 0\le i<4\}.
$$
The start of progression $i$ differs from the previous start by
$13-h_i-r_{i-1}$, of parity $h_i$. In all cases the spoke parities
are $(0,1,0,1)$ or $(1,1,1,1)$, so exactly two progressions have
each parity. **No node has multiplicity above two.** In the
two-sided radial convolution, nodes of multiplicities $a,b$ give a
pole of order at most $a+b-1$, hence at most three. This bound does
not require coincident poles to separate. If $R$ is the rational
radial function returned by the [integer-node implementation](../aligned/wheel.py)
on $m$ doubled nodes, use $2^{2m-1}R(2s)$ for the actual nodes.
This follows by doubling the contour variable, with $2m$ linear
denominators and one differential. Translation and reflection of
the whole node set leave the convolution unchanged.

Multiply by the spherical multiplicity. The rational function is
even, and its poles are now integers or strict half-integers.
Summing from $s=11/2$ produces finite rational shifts and, at pole
order $k>1$, either $\zeta(k)$ or $(2^k-1)\zeta(k)$.
At the simple poles take a common finite upper limit first.
Reflection cancels all odd orders separately within each lattice,
including the divergent tails at order one. Retaining the finite
shifts matters because poles can fall on omitted half-integer
degrees. The only surviving infinite sum uses $\zeta(2)=\pi^2/6$.

For clarity, relative to the aligned Schwinger formula replace
its factor $\prod_e\Gamma(\alpha_e)$ by $\Gamma(13/2)$, since
the present period omits both the original Schwinger weights and
the fixed radial factor. The remaining factor is
$\prod_i d_i!/\Gamma(r_i/2)$. Together with the reflection ratios
the net power is $\pi^{1/2-2+2}=\sqrt\pi$. This proves the asserted
two-channel bound. The two nonzero determinants and the
transcendence of $\pi$ prove sharpness.

## Direct comparison for separated stars

When $XY=0$ the two centres are independent. Put one of $1,2,A,B$
at infinity so that the remaining powers at $Y$ are positive. At
most one of the four was negative. The three powers at $X$ are
integers and those at $Y$ strict half-integers. The
[three-terminal formulas](../../../circuit-general/three-point-periods/README.md)
integrate both without any reflection. Include the direct distance
powers, divide by the six incident gamma factors and undo the
unit-radius divisor. This agrees on all 6,678 admissible gauges.
The signs in both families use Machin's identity and two consecutive
alternating arctangent sums.

~~~sh
python3 -B mzero_triangles.py | cmp - mzero.json
~~~
