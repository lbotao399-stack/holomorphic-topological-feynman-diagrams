# Lifting an on-shell density in the eleven-dimensional theory

Work with the untwisted minimal classical theory in the
[oriented comparison](../../../../notes/reviews/2026-12-13-cyclic-symbol.md).
Use formal Taylor series at a flat nondegenerate metric, zero potential
and zero gravitino. Locality means a finite number of jets in every
field degree, with constant coefficients. The frame formulation is
equivalent here. Locally split off the Lorentz frame by using a
symmetric vielbein and rotating the spinors with it. The Lorentz
coordinate and its differential, and their duals, form contractible
pairs since the coefficient of the Lorentz parameter is invertible.
Equivalently one can retain this algebraic gauge symmetry in the
resolution below.

**Claim.** Suppose a bosonic, ghost-number-zero local density of
engineering dimension eight, including its fermion dependence, is
invariant on the stationary jets up to a divergence under the
ordinary local symmetries. Here bosonic means total parity even.
Stationary jets impose the classical equations and all their
derivatives in the supercommutative jet algebra, including its odd
variables. Suppose the density is given by natural tensors of the
metric, flux, gravitino and their derivatives, allowing also
$C\wedge X_8$. Then it admits a full local classical Batalin–Vilkovisky
cocycle at first order in the correction parameter. It can be chosen
with natural Euler derivative in the gravitino antifield on the
background required in the [flat criterion](../walker/local.md#theorem).
The lift can be evaluated at a finite constant supersymmetry ghost.
The claim concerns every field order at **one** correction order.

This is the local lifting argument of
[Barnich, Brandt and Henneaux, Theorems 6.3 and 7.1](https://arxiv.org/pdf/hep-th/0002245#page=42).
We verify the resolution, the covariance needed at the first step
and convergence in the relevant completion explicitly.

## 1. Exactness on the positive antifield degrees

Give physical antifields resolution degree one. Antifields of ghosts
of ghost number $j$ have resolution degree $j+1$. All fields and
ghosts have resolution degree zero. Decompose the classical
differential $s=\delta+\gamma+s_1+\cdots$ by changes of this degree
$-1,0,1,\ldots$. This follows by ghost number for the minimal
action. The part $\delta$ kills fields and ghosts, imposes the
Euler equations on physical antifields and implements the Noether
identities and their relations on the remaining antifields.
In particular it has no dependence on the ghosts. We require
exactness for ordinary local functions before taking the quotient
by total derivatives.

First linearize at the untwisted zero background. Individual jet
coordinates span modules over the polynomial ring in one formal
eleven-momentum $p$. Derivatives multiply this momentum. For the
free equations use the quadratic terms and gauge generators in
[Michishita (2.1)–(2.9)](https://arxiv.org/pdf/1606.08171#page=3).
On the equation slots the syzygies are the kernels of the kinetic
symbols, with field-dual identification by the nondegenerate metric
and spin pairing. Transposition and momentum reversal leave the same
kernel description because the operators are variational.

1. For the metric the kernel is $p_{(a}v_{b)}$ with $v$ arbitrary.
   Over the fraction field $p^2\ne0$ and one may use a frame along
   $p$ after scalar extension. Gauge removes every component along
   that axis. The transverse symbol up to a nonzero factor is
   $h_{ij}-g_{ij}\operatorname{tr}h$, invertible on ten-dimensional
   symmetric tensors. The gauge map is injective. At each height-one
   prime of the polynomial ring some coordinate $p_a$ is a unit.
   The diagonal $aa$ and then the $ab$ entries recover all $v_b$
   there. Thus a polynomial solution has polynomial parameter since
   in a unique factorization domain a fraction regular at all such
   primes is polynomial.
2. For the gravitino the kernel is $p_a\chi$. The transverse
   Rarita–Schwinger symbol after removing the longitudinal component
   and an invertible Clifford factor is
   $\Gamma_i\Gamma^j\psi_j-\psi_i$. Contraction with $\Gamma^i$
   gives $9\Gamma^j\psi_j$ and hence zero kernel. Recover $\chi$ at
   each prime using any unit component of $p$ as before. The
   parameter has no identity.
3. For the three-form the symbol, up to sign, is
   $\iota_{p^\sharp}(p\wedge-)$, where the metric raises the
   momentum. Wedging with $p$ gives $p^2 p\wedge-$, so the polynomial
   kernel equals $\ker(p\wedge-)$ even at the level of modules.
   The coordinate Koszul complex is exact below exterior degree
   eleven. Hence the kernel equals $p\wedge\Lambda^2$ and the
   relations are precisely the preceding one-form and scalar
   stages, ending injectively. These are the actual gauge stages.

This proves exactness at every positive resolution degree in the
linear span of the jet coordinates. Only the proof of the ranks
used a fraction field. Splittings on polynomial jets can be taken
as vector-space splittings in each finite homogeneous degree, with
the derivative shifts given by the differential. In the free
symmetric superalgebra each contractible pair gives a contraction
by the reverse substitution divided by the total number of paired
letters, summing over all pairs before dividing. The untouched
variables have resolution degree zero. This proves free exactness
including all fermion signs.

In the nonlinear theory the remainder of $\delta$ raises total
field and antifield count strictly at the initial **untwisted**
background. At a closed term of positive resolution degree, solve
its lowest homogeneous part by the free argument, subtract its
full $\delta$ image, and repeat. Each homogeneous coefficient
stabilizes and no inverse spacetime derivative is used. The
splittings may be taken equivariant under the complex spin group
by complete reducibility on finite-dimensional homogeneous slices.
Work at fixed engineering dimension, ghost numbers, resolution
degree and polynomial order for those slices. The resulting
primitives are translation invariant and have the required weights.

## 2. The first antifield and naturality

Write the untwisted density as $a_0$, and integrate derivatives
off the arbitrary gauge parameters in $\gamma a_0$. For diffeomorphisms,
Lorentz rotations and the potential gauge symmetry the resulting
coefficients vanish identically by naturality and $dX_8=0$.
For supersymmetry the coefficient is a natural spinor density $P$.
For the exceptional Chern–Simons term, variation of a trace of
curvature powers is the exterior derivative of the trace with one
curvature replaced by the connection variation, times the power.
This follows from the covariant Bianchi identity. The connection
variation is tensorial. Integration by parts consequently leaves
only flux and the variation of the potential, so $P$ is independent
of the undifferentiated potential. Use the torsion-free metric
connection here. Changing a natural connection in the characteristic
polynomial gives the same statement by integrating the variation
along the affine segment of connections.

The on-shell divergence identity implies $P=0$ in the stationary
jet algebra. Indeed the Euler derivative with respect to an
arbitrary supersymmetry parameter kills divergences and preserves
the differential ideal of the physical equations, which do not
depend on that parameter. By definition of this ideal we can write
$P$ as a combination of the equations and their derivatives.

We explain why the coefficients in this last assertion can be
made natural, a stronger requirement than linear spin covariance.
At a point take geodesic normal coordinates, a spin frame parallel
along the radial lines, and radial gauge for $C$. These choices
are made **after** taking the arbitrary-parameter Euler derivative.
Rewrite partial derivatives of the equations as covariant ones
plus lower orders, invertibly by the triangular derivative
filtration. Evaluate the ideal identity in the chosen frames.
All coefficient jets in this frame are polynomials in covariant
derivatives of curvature, flux and gravitino. In detail, the
connection in radial gauge is obtained by contracting its
curvature with the radial vector and dividing each homogeneous
coefficient by its positive form-plus-polynomial degree. The
torsion-free structure equation then determines the frame in
the same fashion using its fixed radial contraction. The same
radial formula for $dC$ determines $C$. Symmetrized covariant
Taylor coefficients of the tensors agree along each ray with
ordinary Taylor coefficients in a parallel frame. This constructs
the claimed polynomial substitution order by order, using the
frame for changes of coordinate indices. The nonzero constant
frame is fixed once, and all remaining input jets have positive
engineering dimension. Only finitely many terms can occur at
the fixed dimension. Equivariantize the resulting identity under
the residual spin group by averaging over its compact real
form. This leaves the target unchanged. Each equivariant tensor
polynomial in a normal frame gives a natural tensor in arbitrary
frames. Since the equation jets and $P$ are natural, the resulting
identity holds at every point in every frame.

Multiply the identity by the supersymmetry ghost and integrate
covariant derivatives off the equations, keeping the signs for
the odd equations. Replace each equation by its physical antifield,
using the negative of this expression. The resulting $a_1$ solves
$$
 \delta a_1+\gamma a_0=0\quad\text{modulo total derivatives}.
$$
In particular its Euler derivative in the gravitino antifield is
a natural tensor, including at a parallel spinor ghost on a
flux-free background. In metric variables one may express the
spinor transformations in an orthonormal frame throughout. Any
Lorentz compensation acts trivially on $a_0$ and does not change
$P$.

## 3. Higher antifields, and shifting the spinor

Suppose the lift solves the cocycle equation through resolution
degree $k-1$ with $k>0$. At degree $k$ the residual density of
ghost number one is $\delta$-closed modulo total derivatives by
$s^2=0$. It has positive pure ghost number $k+1$, counting
ordinary ghost variables with their original positive ghost
numbers. Its derivative with respect to each ghost in the Euler
sense is $\delta$-closed **as a local function**. This follows
from commutation up to the graded sign and from annihilation of
divergences. Apply Section 1 and integrate the resulting primitives
back by multiplying by the corresponding ghosts. For a term with
$j>0$ ghost letters, including derivatives, the sum of ghosts
times the respective left Euler derivatives gives $j$ times the
term after integration by parts. The differential $\delta$
preserves this count. Division by $j$ and the sign for commuting
$\delta$ across each ghost therefore give a local integrated
primitive. Subtracting it cancels the residual by adding $a_{k+1}$.
This induction does not assume an off-shell closed gauge algebra.

The resolution construction is a priori a formal one. In a
ghost-number-zero coefficient with $n$ nonconstant letters after
shifting the supersymmetry ghost by the vacuum, each surviving
antifield supplies at most four units of negative ghost number.
Each inserted vacuum uses one positive unit. No more than $4n$
vacua can occur, and the resolution degree is at most $4n$.
Thus only original orders at most $5n$ are needed for any fixed
shifted order. The same bound with one extra permitted positive
unit works for the differential. All operations therefore
specialize to the fixed ghost without an infinite sum at any
arity. At zero ghosts and antifields the original density is
unchanged. At the background of the flat test, degrees at least
two cannot contribute to the gravitino-antifield Euler derivative
since an antifield of degree one was removed and a positive degree
would remain. This proves the claim.

The [finite symbol checks](lift.py) test the three operators,
their gauge generators, and their exact counts through eight
derivative orders. They supplement the module proof of exactness
at all orders.

~~~sh
python -B lift.py | cmp - lift.json
~~~
