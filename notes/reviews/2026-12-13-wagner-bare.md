# Independent checks on the Wagner bare integral at 320

The [replay](2026-12-13-wagner-bare.py) and [receipt](2026-12-13-wagner-bare.json)
check the [four-anchor calculation](../../explore/circuit-general/bulk3-angular/wagner/README.md).
At the three ordered unit sources and their negative sum the signed value is

$$
 -\frac{5471142973169}{1396768665600000}
 +\frac{233549486749}{11316412800000}\zeta(3)
 +\frac{859349}{28576800}\zeta(5)
 +\frac{221}{436590}\zeta(3)^2
 -\frac{553}{10560}\zeta(7).
$$

In units of $2^{-180}$ this lies strictly between
$-25615445914734605462032773504639566032312494$ and
$-25615445914734605462032773504639566032312493$.
The [rational enclosures](2026-12-13-path-bare.py) use 150 terms
of a geometric expansion of $1/(1+x)$ about $x=1/2$ for the
integral of the alternating zeta series.

## Original order and absolute bound

Use the [grounded solution](verify_20261213_bulk3_angular.py) in
the original 16-edge order. It builds an independent tree from the
last row backwards. The determinant of the completed incidence and
cycle rows fixes its orientation. Two direct signed numerator checks
pass. For two further choices of the eleven resistances invert the
parallel pair, undo the two triangles and split the original paths.
The [rational quadrature](2026-12-13-more-bare.md) uses $2\cdot
10\cdot5^2=500$ original determinants at each choice. Both values
agree with the 6,377-term scalar polynomial divided by 14,400 times
the eighth power of the tree polynomial. The minimum strict face
margin is one.

A useful separate check on normalization is that the original absolute
bare integral is at most one. Fix the last resistance to one. In
each source direction the five chord currents determine all flows by
conservation. For fixed flows the five potential consistency equations
per direction are linear in the resistances. The coefficient matrix
on the first fifteen resistances consists of the cycle rows multiplied
edgewise by the corresponding current. It is invertible at every regular
point of the chord map, by differentiating those consistency equations.
The Jacobian in log coordinates is the bare density up to orientation.
Thus regular fibres have at most one point.

For a nonzero current on any edge, cut at a potential level strictly
between its two endpoint potentials and distinct from all vertex
potentials. All crossings have strictly positive drop down the cut.
The graph has no bridge, so there are at least two crossings. The total
is one by the unit injection, giving strict magnitude below one on
each edge. If two attainable chord vectors differ by integers in
one direction, their difference on all edges is an integer circulation.
A nonzero circulation contains a directed cycle along which the first
flow is positive, since the second flow has magnitude below one.
This contradicts strict potential decrease. The image therefore fits
injectively modulo the unit lattice. Integration of the absolute
Jacobian gives the bound. This checks the sum of the three sectors,
which individually need not obey it.

## Integration by parts and boundary conditions

With the production notation, at the anchor $j$ sent to infinity
the divergence of $X-Y$ times the integrand gives the constant

$$
 16-2h-\sum_{i\ne j}a_i=a_j-h .
$$

The ratio terms are $a_i|Y-A_i|^2/|X-A_i|^2$ and
$-a_i|X-Y|^2/|X-A_i|^2$. Completing the latter term increases
$a_i,b_j$ and decreases $h,d_{ij}$ once each. The derivative has
zero flux at a finite anchor, at $Y$, and at infinity by the
respective powers $15-2a_i$, $16-2h$, $2a_j-16$ of the radius.
The completed sums are all sixteen. Complementary collision sets
have equal convergence margins, so checking pairs and triples
suffices. This applies separately to every retained summand before
integrating the other points. When lifting a unit bridge to power
two it is essential to test the spectator triple
$c_i+c_j+d_{ij}<16$ **after** increasing the selected $d_{ij}$.
The [block solver](../../explore/circuit-general/bulk3-angular/wagner/blocks.py)
includes this test in its auxiliary admissibility condition.
Its exact solve recombines the original rows on every interior
coordinate, including the reciprocal pivot factor on back substitution.

The independent numerical replay takes the resulting signed term
stream as input. For all 509,009 terms it builds a seven-by-seven
symmetric charge array, checks the seven incident sums and 21 pair
bounds, and tests all 35 triples directly. The minimum triple margin
is one. The three cases have sizes 282,145 for zero bridge, 1,912
for a common vacant slot and 224,952 for the other endpoint graphs.

## Rational triangles by a Gaussian integral

For the three finite points $P,Q,R$, write $D,E,F$ for the squared
distances $PQ,PR,QR$ respectively. Let the powers be $x,y,-m$ with
$m\ge0$. Combine the positive Schwinger parameters as
$T(1-s),Ts$. The normalized Gaussian at mean $(1-s)P+sQ$ has moment

$$
 \sum_{u=0}^{m}\binom{m}{u}
 \frac{\Gamma(8+m)}{\Gamma(8+m-u)}T^{-u}
 \big((1-s)E+sF-s(1-s)D\big)^{m-u}.
$$

Indeed applying $\exp(\Delta/(4T))$ to the polynomial
$|\cdot-R|^{2m}$ terminates at order $m$. Expand with powers
$v,j,l$ of the three summands in the parenthesis, so
$u+v+j+l=m$. The $T$ integral has shape $a=x+y-8-u$ and rate
$s(1-s)D$. The $s$ integral is a beta integral with arguments
$b=8-x+u+j+l$ and $c=8-y+u+v+l$. The coefficient of
$D^{l-a}E^vF^j$ is

$$
 \frac{(-1)^l m!\,\Gamma(8+m)\Gamma(a)\Gamma(b)\Gamma(c)}
 {u!\,v!\,j!\,l!\,\Gamma(8+m-u)\Gamma(x)\Gamma(y)\Gamma(b+c)} .
$$

When the nonpositive power is at infinity, invert about the free
anchor $z$. Writing $A=|z|^2$ and $B=|z-e|^2$ for unit pin $e$,
the new three squared distances are $1/(AB),1/A,1/B$ and the
prefactor is $A^{-x}B^{-y}$. For any finite nonpositive slot just
permute the three finite points. Completed powers below eight sum to
sixteen, so there is at most one nonpositive entry and it is at least
$-5$. This tests all 224 rational triangles, 1,008 Laurent coefficients
in total, against the triangle recurrence.

Using these contractions the replay recovers all 223,832 nonzero
endpoint coefficients before the differential identities. It checks
the remaining product plane at two formal assignments of the variables,
logarithms and dilogarithm, interchanging the zero and unit pins in
every positive triangle. Those evaluations are point checks. The
positive triangle recurrence, the sparse block reduction and the
endpoint plane construction are shared inputs.

## Plane evaluations and common vacancies

For each common vacancy split at the three other fixed anchors.
Permute the anchor labels and exchange the integrated points so that a
positive triangle can be integrated first. In every case this works.
Use the angular factor $-\Gamma(8)(z-\bar z)^{14}/14!$ for the
remaining radial integral, with the other two finite powers on this
point kept as monomials. There are 270 distinct two-point inputs
and 151 after these permutations. The
[real Euler method](../../explore/circuit-general/zigzag-angular/ladder_regulator.md)
integrates each one and verifies that its only channels are $1,\zeta(3)$.
Multiply each pair and divide by $\Gamma(8)$ and the original scalar
denominator. This reproduces all three channels of the separate
two-point result without using the wheel evaluation.

For the two-endpoint derivation the Green transfer in dimension
sixteen of one quarter Laplacian gives $h(h-7)$ at bridge powers
below seven. At seven the contact is
$-14\cdot2/(4\Gamma(8))=-1/720$. The finite auxiliary orders are
at most six, so the gradient surface exponent is at least two.
The remaining order at infinity drops by one under the bridge
increase. In the contact case the product decays at least as the
inverse eighteenth power up to logarithms. These are the flux
and integrability conditions in the
[endpoint proof](../../explore/circuit-general/bulk3-angular/wagner/endpoint_ext.md).

The replay integrates the two nontrivial planes separately with a
common discriminant regulator in each. Every Euler row is recovered
in the original coordinates of the 125 calibration pivots and every
negative Laurent coefficient cancels.

| Plane | Terms | Laurent orders | Nonzero weights |
|---|---:|---:|---:|
| Products | 4,363 | $-3$ through $0$ | 144 |
| Endpoints | 20,897 | $-5$ through $0$ | 340 |

The combined finite coefficients agree exactly with the
[production calculation](../../explore/circuit-general/bulk3-angular/wagner/320.json).
These tests establish the stated cross-checks for the bare graph at
320. They make no general claim of termination of the sparse systems.

## Replay

Supply the full checkpoints of the production calculation. Run from
the repository root.

~~~sh
(cd explore/circuit-general/bulk3-angular/wagner && python -B scalar.py /tmp/htf-v84 320 && python -B calculate.py /tmp/htf-v84/320.scalar.json)
SV_WMAX=9 python -B notes/reviews/2026-12-13-wagner-bare.py /tmp/htf-v84 | cmp - notes/reviews/2026-12-13-wagner-bare.json
~~~
