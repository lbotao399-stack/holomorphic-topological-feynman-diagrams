# A nonintegrable pulsating string and a change of mass in scattering

**[P+C]** At each $0<s=x_+^4<1$ the classical bosonic string
in the [symmetric massive IIA solution](periods.md) has a
consistent two-degree-of-freedom reduction with no additional
single-valued meromorphic integral near the complex pulsating
orbit below. A separate null-cusp calculation violates elastic
factorization. The first argument uses only the classical equations.

## Circular string

Use global $\mathrm{AdS}_3\subset\mathrm{AdS}_4$ with signed
radius $q=\sinh\rho$ and let the azimuth wind once around the
closed string. The other variables, global time $t$, $q$ and
internal radial position $y=x/x_+$, depend only on worldsheet
time. In conformal gauge, after dividing out the string tension
and spatial period, the Lagrangian is

$$
 \frac{H(y)}2\left[-(1+q^2)\dot t^2+
       \frac{\dot q^2}{1+q^2}-q^2+\frac{\dot y^2}{g^{yy}}\right].
$$

Here $H=e^{2A}/4$ and $g^{yy}$ is the divided inverse radial
metric in [the string calculation](strings.md).
The AdS subspace is totally geodesic, the azimuth equation
is automatic and the other internal angles are unsourced.
The internal NS three-form cannot contribute since the spatial
tangent is in AdS. The mixed Virasoro constraint vanishes.
A signed $q$ continues the embedding through a collapse by the
two Cartesian components $q\cos\sigma,q\sin\sigma$.

Fix the conserved time momentum $p_t=-E$ and remove the cyclic
coordinate. The other Virasoro constraint is the zero surface
of the reduced Hamiltonian

$$
 \mathcal H=\frac{1}{2H}
 \left[(1+q^2)p_q^2+g^{yy}p_y^2-\frac{E^2}{1+q^2}\right]
 +\frac{H}2 q^2.
$$

The equatorial solution has $y=p_y=0$. With $e=E/H(0)>0$
its orbit and the transverse displacement $\eta=\delta y$
satisfy

$$
 \dot q^2=e^2-q^2-q^4,\qquad
 \ddot\eta+\frac{s(2-s)}3 q^2\eta=0 .
 \tag{1}
$$

In fact $\partial_y^2\mathcal H=H''(0)q^2$ on this orbit
by the constraint, $\dot\eta=g^{yy}(0)\delta p_y/H(0)$, and
$g^{yy}(0)H''(0)/H(0)$ is precisely the equatorial string mass
square. Energy and phase perturbations drop out at linear order.

## Monodromy without exceptional rational indices

Denote the coefficient of $q^2$ in (1) by
$\nu(\nu+1)=s(2-s)/3$ with $0<\nu<1/3$.
Set $X=-q^2-1/3$. Then

$$
 \dot X^2=4X^3-4(1/3+e^2)X-8/27-4e^2/3,\qquad
 \ddot\eta=\nu(\nu+1)(X+1/3)\eta.
$$

The cubic has distinct roots $-1/3$ and
$1/6\pm\sqrt{1+4e^2}/2$. Its compact curve is a torus
with one double pole of $X$, with leading coefficient one
in the time coordinate. The indicial roots at the pole are
$-\nu,1+\nu$. The constant Wronskian puts the monodromy in
$SL(2,\mathbb C)$. Let $A$ denote continuation around the real
oval traced by $q^2$ and $B$ around a complementary cycle
intersecting it once. Their commutator goes around the pole,
up to conjugation and inversion, hence

$$
 \operatorname{tr}(ABA^{-1}B^{-1})=2\cos(2\pi\nu)<2 .
 \tag{2}
$$

For every energy in the explicit interval

$$
 0<e\le \frac{\sqrt{\nu(\nu+1)}}8
$$

the real trace satisfies $\operatorname{tr}A>2\cos(\pi\nu)$.
To see this, let $r>0$ solve $r^2(1+r^2)=e^2$ and insert
$q=r\sin\theta$ in the oscillation between zero and the
positive turning point. The period of $q^2$ is

$$
 T=2\int_0^{\pi/2}\frac{d\theta}
              {\sqrt{1+r^2(1+\sin^2\theta)}}\le\pi .
$$

The potential in (1) is bounded by $\nu(\nu+1)e^2$.
For the initial data $(1,0)$ integrate the equation twice
and iterate the resulting integral with kernel $t-u$ on
$0\le u\le t$. The absolute value of term $j$ at $T$ is
bounded by $(T e\sqrt{\nu(\nu+1)})^{2j}/(2j)!$.
The same bound holds for the derivative of the solution with
data $(0,1)$. Thus with $x=T e\sqrt{\nu(\nu+1)}$,

$$
 |\operatorname{tr}A-2|
 \le 2(\cosh x-1)
 \le 2x^2<4\nu^2\le2(1-\cos(\pi\nu)).
$$

Here $x\le\pi\nu(1+\nu)/8<\pi\nu/6<1$ and
$\sin(\pi\nu/2)\ge\nu$.

Equations (1)–(2) force the monodromy to be Zariski dense
in $SL(2,\mathbb C)$. Indeed they imply

$$
 \operatorname{tr}(ABA^{-1}B^{-1})<(\operatorname{tr}A)^2-2,
 \qquad \operatorname{tr}A>0.
$$

* A group preserving a line is triangular and has commutator
  trace two.
* A group preserving a pair of lines must have $A$ diagonal
  in that pair, since a matrix exchanging the lines has trace
  zero. If $B$ exchanges them the commutator is $A^2$, and if
  it fixes them the commutator is the identity. Both fail.
* A finite group is unitary for the average of a positive
  Hermitian form. Diagonalize $A$ with entries
  $e^{i\alpha},e^{-i\alpha}$. Direct multiplication gives
  commutator trace $2-4\sin^2\alpha\,|B_{12}|^2\ge (\operatorname{tr}A)^2-2$, also excluded.

These exhaust proper algebraic subgroups. A nonzero proper
Lie subalgebra of $\mathfrak{sl}_2$ has dimension one or two
and is solvable. Its common invariant lines form one line
or a pair by triangularization and the presence of a nonscalar
matrix. The group normalizes its Lie algebra. Dimension zero
gives the finite case.

Passing from $(X,\dot X)$ back to $(q,\dot q)$ is a finite
cover off finitely many points. Puncturing further at coordinate
singularities retains the original monodromy image before lifting.
The lifted image has finite index, so density is unchanged since
the connected algebraic group cannot be a finite union of proper
closed cosets.

Finally take a putative nonconstant meromorphic first integral
on the reduced energy surface near the continued orbit. Restrict
to a transverse section and take the leading homogeneous quotient
of its numerator and denominator in the two transverse variables.
Subtract a constant first if this quotient is constant. Analytic
continuation of the first integral around each return path implies
that this nonconstant rational quotient is invariant under the
linear return maps (1). The dense group would then preserve it,
impossible since $SL(2,\mathbb C)$ acts transitively on nonzero
vectors. The same test applies to a commuting integral independent
of $\mathcal H$ near that surface. After removing any pole along
$\mathcal H=0$, subtract successive constant multiples of powers
of $\mathcal H$ and divide by those powers until the restriction
is nonconstant. If this never occurs the integral is locally a
function of $\mathcal H$ alone.

## Independent scattering test

For the null-cusp string at the equator, use the units of
[Wulff (3.1)–(3.6)](https://arxiv.org/abs/1903.08660).
The coefficient $a$ of twice the squared proper displacement
in $H/H(0)$ is one quarter of the Hessian in (1),

$$
 a=\frac{s(2-s)}{12}\in(0,1/12).
$$

Take two transverse AdS excitations $z$ of squared mass $1/2$
into two internal radial excitations $x$ of squared mass $a$.
In the continued light-cone variables $p_+p_-=m^2$ choose

$$
 (p_{1+},p_{2+})=(1,1/2),\qquad
 (p_{3+},p_{4+})=
 \left(3/4+\sqrt{9/16-a},\ 3/4-\sqrt{9/16-a}\right).
$$

The outgoing product is $a$ and both sums of plus and minus
momenta are $3/2$. In Wulff's tension $g$, the two terms are

$$
 \mathcal A_c=-\frac{2a}{g}(1+i/2)(1-i/2)
             =-\frac{5s(2-s)}{24g},
 \qquad \mathcal A_s=0
$$

since $1-2p_{1+}p_{2+}=0$. The nonzero amplitude changes both
masses. This directly excludes elastic factorization about the
null cusp. Inferring absence of a full worldsheet Lax connection
from that test would require the factorization assumption in
Wulff §1. The meromorphic obstruction above concerns the
specified Hamiltonian reduction independently of this assumption.

Run `python subject/physics/abjm/worldsheet.py` with SymPy.
[Calculation](worldsheet.py) · [Output](worldsheet.log)
