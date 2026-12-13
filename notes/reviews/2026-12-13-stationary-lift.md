# Stationary lift and finite spinor shift

The [lift](../../explore/sugra-11d-qme/curvature-coupling/superspace/lift.md)
passes the following checks in the minimal metric formulation.
The hypothesis is a density of mass eight invariant up to divergence
for arbitrary local parameters in the **stationary jet algebra**,
the quotient by the equations and their derivatives including odd
fields. Testing invariance on bosonic backgrounds alone would leave
this hypothesis open. The result gives a classical cocycle at first
order in the correction. It assumes the on-shell density and does
not construct an interacting equivalence with the twisted model.

[Independent script](2026-12-13-stationary-lift.py) and
[exact output](2026-12-13-stationary-lift.json) use Python with
python-flint. Run in this directory.

~~~sh
python3 -B 2026-12-13-stationary-lift.py | cmp - 2026-12-13-stationary-lift.json
~~~

## Polynomial primitives before the quotient by divergences

Use [Michishita, equations (2.1)–(2.9)](https://arxiv.org/pdf/1606.08171#page=3)
and the [oriented null frame](2026-12-13-cyclic-symbol.md).
The pairing identifies the linear equation slots with the fields.
Passing to the variational transpose introduces the momentum reversal
and the graded signs, which leave the kernel statement unchanged.

Take a homogeneous polynomial of degree $r$ in the formal derivative
variables $p_i$. Over the fraction field one may take the axis along
$p$. On the transverse ten-space the metric symbol after a nonzero
scalar is trace reversal, whose trace eigenvalue is $1-10=-9$.
The spinor-valued one-form symbol after an invertible Clifford factor
is $\Gamma_i\Gamma^j\psi_j-\psi_i$. Its Clifford contraction gives
$9\Gamma^j\psi_j$. Thus the two kernels consist respectively of
$h_{ij}=p_i v_j+p_j v_i$ and $\psi_i=p_i\chi$. In each case the
parameter is unique and homogeneous of degree $r-1$.

Here is a polynomial recovery formula independent of prime-wise
denominator arguments. With $D_i=\partial/\partial p_i$, Euler's
homogeneity formula gives
$$
 \sum_iD_i h_{ij}=(11+r)v_j+p_j\sum_iD_i v_i,\qquad
 \sum_{i,j}D_jD_i h_{ij}=2(10+r)\sum_i D_i v_i.
$$
Consequently
$$
 v_j=\frac{1}{11+r}
 \left(\sum_iD_i h_{ij}-\frac{p_j}{2(10+r)}
       \sum_{i,k}D_iD_k h_{ik}\right),\qquad
 \chi=\frac{1}{10+r}\sum_iD_i\psi_i.
$$
This also forces zero at $r=0$. Differentiating a formal momentum
extracts jet coefficients and involves no inverse spacetime operator.

For a three-form $\omega$, wedging its kinetic equation with $p$
gives $p^2 p\wedge\omega=0$, so $p\wedge\omega=0$ over the polynomial
ring. If $e_i$ denotes the basis dual to the covectors used for
$p_i$, put $K=\sum_i D_i\iota_{e_i}$. On exterior degree $b$,
$$
 (p\wedge)K+K(p\wedge)=(11+r-b)\operatorname{Id}.
$$
On the kernel at $b=3,2,1$ divide $K$ by this positive integer
to obtain the preimage. The kernel at $b=0$ is zero. Thus the
three consecutive gauge stages exhaust the relations.

The independent integer matrices use exterior creation, twice
contraction and negative exterior parity for the eleventh Clifford
generator, with all trace corrections in the degree-three Clifford
product. I checked the Clifford identities, the zero compositions
and these ranks.

| $p^2$ | Metric | Gravitino | Three-form | Gauge ranks | Remaining form stages |
|---:|---:|---:|---:|---:|---:|
| 1 | 55 | 320 | 120 | 11, 32, 45 | 10, 1 |
| 17 | 55 | 320 | 120 | 11, 32, 45 | 10, 1 |
| 0 with $p\ne0$ | 11 | 192 | 36 | 11, 32, 45 | 10, 1 |

At null momentum the extra kernel dimensions modulo gauge are
$66-11-11=44$, $352-192-32=128$ and $165-36-45=84$.
They do not give polynomial syzygies. Writing $M_r=\binom{10+r}{10}$
for $r\ge0$ and $M_r=0$ otherwise, the polynomial primitives give
ranks $66 M_r-11 M_{r-1}$, $352 M_r-32 M_{r-1}$ and
$165 M_r-55 M_{r-1}+11 M_{r-2}-M_{r-3}$.
These reproduce all nine rows of the [prolongation check](../../explore/sugra-11d-qme/curvature-coupling/superspace/lift.json).

## From functions to densities

Split the free jet complex into pairs $u,\delta_0u$ and untouched
degree-zero coordinates, where $\delta_0$ is the linear equation
differential. The odd derivation taking each $\delta_0u$ back to $u$
and killing all other generators has anticommutator with $\delta_0$
equal to the number of paired letters. This follows on generators
and hence on products, even for nilpotent odd variables. Positive
resolution forces at least one paired letter.

At the unshifted flat origin the nonlinear terms of the equation
differential $\delta$ strictly raise arity. Successively cancel the
lowest remaining homogeneous part by the full differential of its free
primitive. At fixed mass, arity and prescribed ghost and resolution
degrees there are finite-dimensional spaces of jets. The resulting
contraction is local in the arity completion. No commutation of the
chosen linear splittings with total derivatives is needed.

At resolution degree $k>0$ the residual in the cocycle equation has
ghost number one and pure ghost number $k+1$. In particular it
contains actual ghosts. Take a piece $R$ with $j>0$ ghost letters,
counting a differentiated ghost once irrespective of its ghost
number. The differential $\delta$ preserves this count and is
independent of ghosts. The left Euler derivative $E_c$ for any ghost
$c$ kills a divergence and graded commutes with $\delta$. Hence
$\delta E_c R=0$ as a function. For primitives $\delta U_c=E_c R$,
$$
 \delta\left(\frac1j\sum_c(-1)^{|c|}c\,U_c\right)
   =\frac1j\sum_c c E_cR
   =R\quad\text{modulo a divergence},
$$
where $|c|$ is the parity. The last equality is ordinary integration
by parts on the ghost jets. This explains precisely where ghost
dependence enters [Barnich, Brandt and Henneaux, Theorems 6.3 and
7.1](https://arxiv.org/pdf/hep-th/0002245#page=42). The argument
would not justify dropping ghost-free characteristic cohomology.

## Covariance of the first correction

The Euler derivative in the arbitrary supersymmetry parameter
preserves the stationary ideal because none of the equations uses
that parameter. It removes the divergence before any specialization
to parallel spinors. In $C\wedge X_8$ the connection variation
is tensorial and the covariant Bianchi identity makes
$\delta X_8$ the exterior derivative of the characteristic polynomial
with one curvature replaced by the connection variation, summed
over its positions. After integration by parts the undifferentiated
potential drops out, leaving its variation and the flux.

One can change ordinary derivatives of the equations to covariant
ones by a triangular change with identity diagonal. In geodesic
coordinates, parallel frame and radial gauge the curvature and flux
determine each positive-order jet of the connection and potential
by contraction with the radial field, followed by division by the
form degree plus the polynomial degree. The torsion-free equation
does the same for the frame after fixing its radial contraction.
The remaining tensor jets follow by parallel Taylor expansion.
All nonconstant normal data have positive engineering degree,
so at fixed mass this is a finite polynomial substitution.
Averaging the coefficient identity over the compact spin group
therefore preserves the target and yields equivariant coefficients.
Restoring tensors gives the equation-ideal identity in arbitrary
frames. Covariant integration by parts followed by replacing the
equations by their physical antifields gives the required first
primitive with the negative sign in the cocycle equation.

Locally the symmetric vielbein and its rotating spin frame split
the algebraic Lorentz symmetry. The infinitesimal Lorentz parameter
acts invertibly on the frame rotation coordinate, so this coordinate
and its differential can serve as a pair, with the dual pair on
antifields. A compensating rotation acts trivially on the original
density. Its change of the gravitino variation is linear in the
gravitino and vanishes at zero gravitino. Higher resolution terms
still have positive resolution after one gravitino-antifield Euler
derivative and vanish on the antifield-free test background.
Naturality of this derivative needs no assertion of uniqueness
or manifest covariance for every higher primitive.

## Uniform integer bounds after splitting the Lorentz pair

Use the [ordinary engineering masses](../../explore/sugra-11d-qme/curvature-coupling/even-weights/engineering.md#engineering-dimensions-before-and-after-twisting)
before the spinor shift. For this count take mass plus **one full**
original ghost number as auxiliary degree. A variable of mass $d$
and ghost number $g$ has antifield of mass $2-d$, ghost number
$-1-g$ and resolution $g+1$. Thus the antifield contributes
$1-d-g$ to the auxiliary degree.

| Variable | $d$ | $g$ | Antifield auxiliary degree | Antifield resolution |
|---|---:|---:|---:|---:|
| Metric and potential | 0 | 0 | 1 | 1 |
| Gravitino | $1/2$ | 0 | $1/2$ | 1 |
| Diffeomorphism and two-form ghosts | $-1$ | 1 | 1 | 2 |
| Supersymmetry ghost $\xi$ | $-1/2$ | 1 | $1/2$ | 2 |
| One-form ghost $c_1$ | $-2$ | 2 | 1 | 3 |
| Scalar ghost $c_0$ | $-3$ | 3 | 1 | 4 |

Every variable has nonnegative auxiliary degree and every antifield
costs at least one quarter of its resolution. The unsplit Lorentz
ghost antifield would have zero auxiliary degree, so its elimination
matters here. Count all derivatives by $D$, all antifield resolution
by $R$ and all $\xi$ letters by $s$, including differentiated ones.
For a mass-eight monomial of original ghost number $g$ the two
constraints are
$$
 D+\frac R4+\frac s2\le 8+g,\qquad s\le R+g .
$$
For the density $g=0$ this gives
$$
 D\le 8,\qquad R\le 32,\qquad 3s\le 32,\quad s\le 10.
$$
For its differential $g=1$ the corresponding bounds are
$D\le9$, $R\le36$, $3s\le37$, $s\le12$.
All primitive steps preserve the ordinary engineering mass. In the
metric description a putative density primitive above resolution
32 must vanish by its degree, so the corresponding residual is
already a divergence. This proves termination in resolution as well
as a uniform bound on the number of constant spinor substitutions.
The arity completion remains necessary for the metric and potential
of mass zero.

### Examples attaining the three density bounds separately

These examples are flat spin-equivariant local polynomial cochains.
They show sharpness of the grading count, without claiming that
such terms are forced in a cocycle. Use the fixed flat volume to
identify densities and their coefficients, and use the flat
metric to raise indices. Write $h$ for the metric fluctuation,
$\Box$ for the flat Laplacian and $\psi$ for the gravitino.

* $D=8$ occurs in $(\Box^2\operatorname{tr}h)^2$.
* $R=32$ occurs in $(c_0^*)^8(c_1\cdot c_1)^8$. The scalar ghost
  is odd, hence its antifield is even. The one-form ghost commutes.
  The mass is $8\cdot5-16\cdot2=8$ and the ghost number is
  $-8\cdot4+16\cdot2=0$.
* For $s=10$ form the vector
  $w^i=C^i{}_{jk}h^{j\ell}C_{\ell ab}C^{kab}$
  and set $w_r=h^r w$ for $0\le r\le4$, treating $h$ as an
  endomorphism. Use the invariant spinor pairing $B$ normalized
  by $B(1,e_1\wedge\cdots\wedge e_5)=1$ in the exterior model,
  and Clifford multiplication $\Gamma$. The cochain is

$$
 \left(\prod_{r=0}^4 \xi^*(\Gamma(w_r)\xi)\right)
 B(\xi,\psi(w_0))
 B\big(\xi,\Gamma(w_0)\Gamma(w_1)\Gamma(w_2)
             \Gamma(w_3)\Gamma(w_4)\xi\big)^2 .
$$

The five odd antifields and one odd gravitino give even parity.
The mass is $5\cdot5/2+1/2-10/2=8$ and the ghost number is
$10-5\cdot2=0$. To check survival after replacing all ten spinors
by the vacuum, use null basis vectors $e_i,f_i$ for $1\le i\le5$
paired by $\langle e_i,f_j\rangle=\delta_{ij}$ and a unit vector
$t$ perpendicular to them. Let $h$ have eigenvalue $i$ on
$e_i,f_i$ and $6$ on $t$. Set
$$
 C(e_i,f_i,t)=C(f_i,e_{i+1},f_{i+1})=1
$$
with cyclic indices, zero elsewhere up to antisymmetry. Then
$w=-10e_1-8e_2-6e_3-4e_4-2e_5$. The determinant of the five
vectors $w_0,\ldots,w_4$ on their isotropic span is
$$
 (-2)^5\,5!\,1!\,2!\,3!\,4! = -1105920.
$$
At $\xi=1$ the vectors $e_i$ act by exterior multiplication.
Thus the ordered product of the five odd antifields gives this
determinant on their five independent entries, and the last
pairing squared contributes its square. With the independent
gravitino coordinate $B(1,\psi(w_0))$ the coefficient is exactly
$$
 (-1105920)^3=-1352605460594688000 .
$$
This explicit substitution tests nonvanishing of the flat polynomial
and uses no field equations.
