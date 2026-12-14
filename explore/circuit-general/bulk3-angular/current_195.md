# One arbitrary current and all dipole powers on graph 195

The [full tensor](current_195.json) gives all 48 first-current entries on
graph 195 of the [bulk3 list](../fiveloop/enum_d3.json). The same two
integrations give every one of the 48 entries with any number of extra
dipole factors. First we give the finite interpolation theorem that
works even for several arbitrary currents on any admissible purely
holomorphic graph.

## A polynomial density for arbitrary mixed insertions

Use the [single-conductance convention](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance)
on a graph with $n>0$ loops and $H$ holomorphic directions. Choose a
non-bridge, non-loop edge $e$, and put a unit injection at its tail
and a unit withdrawal at its head in the first direction. Other
directions may have arbitrary balanced sources. Denote by $\rho$
the current on $e$ in the first direction. Use the signed kernel
measure, without division by its integral.

**Theorem.** Multiply the measure by a word consisting of

* $k$ currents on $e$ in any directions,
* $h$ first-direction currents away from $e$,
* $r$ currents away from $e$ in other directions.

Allow repetitions and either orientation by linearity. The resulting
measure of $\rho$ on $(0,1)$ has density
$$
 t^{H+k-1}(1-t)^{n+h-1}\,P(t),\qquad \deg P\le r .
$$
In particular write $M_m$ for the integral of this word times
$\rho^m$. With $(x)_m=x(x+1)\cdots(x+m-1)$ and $(x)_0=1$,
$$
 \boxed{\displaystyle
 \frac{(H+k+n+h+r)_m}{(H+k)_m} M_m
 \ \text{is a polynomial in } m\text{ of degree at most }r .} \tag{1}
$$
For all $m\ge0$ its values follow from $M_0,\ldots,M_r$ by ordinary
polynomial interpolation. The required number $r+1$ is sharp already
for rational linear combinations of words on a single triangle.

**Proof.** Use projective coordinates given by fixing a resistance
different from that on $e$. At fixed remaining resistances, multiplying
the conductance of $e$ by $c>0$ sends $\rho$ to
$c\rho/(1+(c-1)\rho)$. Here $0<\rho<1$ by the positive conductance
of the alternate path. Thus $\rho$ parametrizes the entire open interval
once, smoothly. The pullback multiplier of the signed current volume is
$c^H/(1+(c-1)\rho)^{n+H}$. This is also exactly the pullback multiplier
of $t^{H-1}(1-t)^{n-1}\,dt$. Dividing the coordinate density by this
positive scalar density gives a function independent of $\rho$,
since these transformations are transitive at fixed remaining
coordinates. The resulting signed measure in those coordinates has
finite total variation by absolute convergence and the finite positive
beta integral. This argument does not require a nonzero kernel value.

Each direct current scales by $\rho'/\rho$, and each exterior dipole
current by $(1-\rho')/(1-\rho)$. For a current $y_f^i$ off the chosen
edge the conductance formula reads
$$
 (y_f^i)'=y_f^i-(\rho'-\rho)
       \frac{y_e^i}{\rho}\frac{y_f^1}{1-\rho}.
$$
Both quotients are constant on this interval, so the entire function
is affine. The limits of every current at both ends are bounded by
the largest absolute value on a spanning tree. All polynomial
coefficients for a fixed word are therefore bounded as functions of
the remaining coordinates. Integrating them proves the density claim.
For the monomial $t^j$ of $P$, the integral is the beta integral
$B(H+k+j+m,n+h)$. After multiplication by the prefactor in (1)
its dependence on $m$ is a constant times
$$
 (H+k+m)_j(H+k+n+h+j+m)_{r-j},
$$
as claimed. With $r=0$ this recovers the direct and exterior dipole
identity.

**Sharpness.** Take a cyclically oriented triangle $e,f,g$ with unit
dipoles along $e$ and $f$ in the two directions. Normalize the sum of
resistances to one and denote those on $e,f$ by $x,y$. The currents
on chord $e$ are $1-x,-y$, hence the volume is uniform up to sign.
Here $\rho=1-x$ and the second currents on $f,g$ are $1-y,-y$.
Their difference is one. Thus words of exactly $r$ exterior second
currents span $y^j$ for $0\le j\le r$. Integrating $0<y<\rho$ gives
$\rho^{j+1}/(j+1)$. After the common weight $\rho$ is removed these
span every polynomial of degree at most $r$. The first $r+1$ moments
are independent since the matrix with entries
$\int_0^1 t^{1+i+j}\,dt$, $0\le i,j\le r$, is positive definite.
Consequently fewer scalar moments cannot determine the whole sequence
by a universal linear reconstruction.

## Exact evaluation on the original directed graph

Use the [unit source frame and signs](README.md#current-and-orientation-conventions).
Here $n=5,H=3$. Slot 15 is $9\to10$. The difference of the second and
third source directions is its dipole. Thus take $\rho=y_{15}^1-y_{15}^2$
with indices $0,1,2$. One can put this dipole first by a determinant-one
change of basis, keeping the direction indexed by 0 unchanged
in the new second or third slot. If a chosen order reverses orientation,
the signed density changes by one common determinant power and all
identities continue to hold.

Let $K$ denote the bare integral and $A$ the integral of $y_{15}^0$.
The [computation](current_195.py) gives
$$
\begin{aligned}
 K&=\frac{1010077713923}{3621252096000}
 -\frac{8691393833}{3592512000}\zeta(3)
 -\frac{1210223309}{558835200}\zeta(5)
 -\frac{\zeta(3)^2}{258720}+\frac{68069}{14080}\zeta(7),\\
 A&=-\frac{336461219379451}{1738201006080000}
 +\frac{14607307878287}{8717829120000}\zeta(3)
 +\frac{218210542999}{145297152000}\zeta(5)
 +\frac{17557}{2018016000}\zeta(3)^2-\frac{12263253}{3660800}\zeta(7).
\end{aligned}
$$

For each $m\ge0$, the integrals weighted by $\rho^m$ are
$$
 K_m=\frac{(3)_m}{(8)_m}K,\qquad A_m=\frac{(4)_m}{(9)_m}A.
$$
All four graph symmetries preserve the unordered pair of endpoints of
slot 15, the only edge joining two sources. Reversal interchanges
the source and sink of the dipole and reverses the edge, preserving
$\rho$. Thus the same 153 source and symmetry equations apply to
the weighted tensor. At fixed $K_m$ their rank is 46. In the
[original elimination order](../five-loop-completion/current_relations.py)
the two free entries are the second and third directions on slot 15.
The first direction on that slot is their sum, and their difference
integrates to $K_{m+1}$. The entries are therefore
$$
 \frac{A_m+K_{m+1}}2,\qquad \frac{A_m-K_{m+1}}2.
$$
All other entries follow by back substitution. In particular the
coefficient of **any** original current, with the common weight
$\rho^m$, has the form $(3)_m/(9)_m$ times an affine function of $m$
as in (1), from just two integrated scalars altogether.
For general balanced sources on vertices 8 through 11 keep the extra
dipole fixed, multiply by the fifth determinant power and contract the
free direction with the corresponding source column. This prescription
extends polynomially to singular frames. A displacement derivative
adds a minus sign for each differentiated edge.

The [separate density calculation](../../../notes/reviews/2026-12-13-current195.md)
gives the 48 rational linear forms explicitly. For every bounded
nonnegative measurable weight positive on a set of positive measure,
their integrals have 29 positive, 12 negative and 7 zero entries.
The proof uses the same two scalar values and checks both signs and
zero components throughout the open interval.

## Calculation and checks

Start from the original 16 resistances. Integrate each series simplex
keeping the full affine flow, then eliminate vertex 3 and apply the
[complementary two-path integration](path_bare.md). The connecting
power between the two fixed points contributes its gamma factor.
The two levels give the following counts.

| Integral | Denominator power | After series | After star | Plane rows |
|---|---:|---:|---:|---:|
| Bare | 8 | 747 | 1,544 | 9,247 |
| Slot 15, direction 0 | 9 | 19,876 | 33,075 | 13,814 |

The bare scalar digest and all five entries agree with the original
[bare table](path_bare.json). At $m=0$ the 48 entries have rational
coefficient rank two, with 41 nonzero by exact Euler bounds. For
arbitrary $m$ the function `tensor(m, records)` returns the full array,
checking all 153 equations with exact rationals. The receipt includes
eight further orders through $m=97$.

~~~sh
python3 -B current_195.py | cmp - current_195.json
~~~
