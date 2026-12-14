# Sharp support on the split triangle grids and a full edge check

Use the [prefix sampler](../../explore/circuit-general/twistor-completion/first/split_rule.py)
for the 303 nonzero historical four- and five-spoke wheel cases.
Each polynomial has degree at most five on a single block and total
degree at most ten. For $T=1,2,3$ triangles and $6-2T$ intervals
the support sizes $471,441,343$ are **minimal on the indicated
Cartesian grids**, even allowing nonsymmetric signed weights.
The proof holds in characteristic zero and over every splitting
prime above $10^9$. It does not give a lower bound on arbitrary
off-grid formulas.

## Interpolation on one block

For a triangle use barycentric coordinates $x,y,z$ of sum one
and write $h^2=15$. The seven nodes are the centroid and the
permutations of $(a,a,1-2a)$ for $a=(6\pm h)/21$. Each centroid
weight is $9/80$ and each remaining node has weight
$(155\pm h)/2400$, with corresponding signs. Direct substitution
on the symmetric basis
$$
             1,\quad e_2,\quad e_3,\quad e_2^2,\quad e_2 e_3,
 \qquad e_2=xy+yz+zx,\quad e_3=xyz
$$
gives respectively $1/2,1/8,1/120,1/30,1/420$.
These are the simplex integrals from
$\int x^a y^b z^c=a!b!c!/(a+b+c+2)!$. Permutation averaging
therefore proves degree-five exactness. The interval uses the
three-point Gauss rule with center weight $4/9$ and noncentral
weights $5/18$.

The quadratic evaluation space has dimension six on the triangle.
Indeed vanishing at the seven nodes forces vanishing on each
median because each contains three distinct nodes. The three
linear factors cannot all divide a nonzero quadratic.
A signed functional killing this quadratic space has weights
$$
       \left(\frac{4h}{147},
          \frac{-16-2h}{441},\frac{16-2h}{441}\right)
$$
per node in the centroid, positive and negative orbits respectively.
These weights kill $1,e_2$ and hence all quadratics by symmetry,
while their value at $e_3$ is $16h/27783$. Thus interpolation
uses six basis functions of degree at most two and one of degree
three. On an interval the three degrees are $0,1,2$ and weights
$1,-1/2,-1/2$ at the center and outer nodes kill the linear
space.

## Full tensor and the only freedom

The product interpolation basis reaches degree $3T+2(6-2T)=12-T$.
For two and three triangles the prescribed moments therefore fix
every node weight. All tensor weights are nonzero. For one
triangle only the product of the top-degree basis elements
exceeds ten. The tensor of the five signed functionals above
kills every monomial of degree at most ten, since a surviving
one would need degree at least $3+4\cdot2$. It spans the unique
space of adjustments.

For $j$ noncentral intervals the original weight divided by this
adjustment weight takes the values
$$
    \left(\frac49\right)^4\frac{147}{1600}
                 \left(-\frac54\right)^j(3h+\delta),
     \qquad \delta=0,-25,25 .
$$
All fifteen ratios differ. After scaling the variable part by
$4^4$, each difference is $a+bh$ with $|a|\le31250$, $|b|\le3750$.
For different $j$ the coefficient $b$ is nonzero, and for equal
$j$ distinct orbits give $a\ne0$. Thus $a^2-15b^2$ is a nonzero
integer of absolute value less than $10^9$. No stated prime
collapses the ratios. A single adjustment can delete at most one
orbit. Its size is at most
$3\max_j\binom4j2^j=96$, reached for $j=3$ in either three-node
orbit. This proves the lower bound $7\cdot3^4-96=471$, attained
by the sampler.

## Independent original-input checks

The [program](2026-12-13-split-rule.py) tests all monomials within
the degree limits in the actual prefix coordinates. For one triangle
the elementary check is
$$
             \int x^a(x+y)^b=\frac1{(a+1)(a+b+2)}.
$$
It follows by first integrating $x$ at fixed $x+y$. After canonical
ordering of blocks there are $6748,6202,5656,5110$ monomials for
zero through three triangles. The four independent primes thus
give 94,864 equalities. All thirteen block orderings occurring in
the historical data are checked against the canonical tables at
each prime.

The other check starts at the sixteen original directed edges,
grounding the last vertex. Assign the resistances by differencing
the cumulative fraction nodes and dividing by the corresponding
chain conductance. Use the grounded incidence matrix $B$, diagonal
original conductance matrix $F$, grounded source columns $\lambda$
and original cycle matrix $C$. At each node compute
$$
 L=B F B^{\mathsf T},\quad
 Y=F B^{\mathsf T} L^{-1}\lambda,\quad
 U=\det L\prod_e t_e,\quad
 \Psi_{(i,r),e}=Y_{ei} C_{re}.
$$
For the ten chain conductances $g_j$, the integrand of the
reciprocal polynomial is
$$
     \left(\prod_j g_j\right)^4 U^5
                      \det\Psi_{\widehat0}/t_0
$$
by the [original density convention](../../explore/circuit-general/series-fibres/DERIVATION.md).
Multiply by one and by each of the six prefix entries separately.
No reduced source routing or reduced determinant is used here.
On every one of the 303 input graphs all seven signed sums agree
with the sampler, using 140,271 full Laplacian solves. See the
[receipt](2026-12-13-split-rule.json).

~~~sh
python3 -B 2026-12-13-split-rule.py | cmp - 2026-12-13-split-rule.json
~~~
