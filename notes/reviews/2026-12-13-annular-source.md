# Independent check of the annulus as a puncture source

The [backreaction](../../explore/twisted-holography-N4/annular-ward/backreaction.md)
reproduces the coefficient of the [marked trace](../../explore/twisted-holography-N4/annular-ward/README.md)
using its prescribed disk charge. My checks separate the unit period, the two
tangent Hamiltonian derivatives and the final marked contact. The period
fixes the background. A second input, the multiplicative character of
a line of unit winding, fixes the mixed connection response.

## Which unit on the puncture?

Write $w_j=x_j+\mathrm i y_j$, $s=\sum |w_j|^2$, $q=2\pi\mathrm i$ and
$R=\sum\bar w_j\partial_{\bar w_j}$. The real orientation has the pairs
$(x_j,y_j)$ in order. The determinant of the six rows of
$d^3\bar w\,d^3 w$ is $8\mathrm i$. For
$U=-2s^{-3}\iota_R d^3\bar w$, a radial step $\chi(s)$ from zero to one
therefore gives
$$
 \frac1{q^3}\int\bar\partial\chi\wedge U\wedge d^3w
 =\frac{-2(8\mathrm i)}{q^3}
   \int_0^\infty \frac{\chi'(s)}{s^2}\frac{\pi^3 s^2}{2}\,ds=1.
$$
The same compactly supported computation by parts against $w^\beta$
gives $(-1)^{|\alpha|}\alpha!\,\delta_{\alpha\beta}$ for
$\partial_w^\alpha(\bar\partial\chi\wedge U)$, since phase averaging
kills every nonconstant holomorphic monomial. Derivatives must hit
the whole shell.

I used the unit-period condition of
[Costello–Li, §9.1, pp. 47–48](https://arxiv.org/pdf/1606.00365#page=48).
In the displayed ordinary wedge and real orientation the unit five-form
is $U\wedge d^3w/q^3$, whose coefficient on
$s^{-3}d^3 w\wedge\iota_R d^3\bar w$ is $1/(4\mathrm i\pi^3)$.
The printed coefficient $3/(4\mathrm i\pi^3)$ in that reference
would give period three in these conventions. This discrepancy does
not enter the above direct integral.

There is a separate sign in comparing the previous angular representatives.
For the ordered three-chart cover take $\rho_i=w_i\bar w_i/s$ and
$\alpha=1/(w_1w_2w_3)$. The first Čech primitive has
$b_{23}=\rho_1\alpha$ and cyclic entries. A primitive of its Dolbeault
derivative has $c_1=(\rho_3\bar\partial\rho_2-\rho_2\bar\partial\rho_3)\alpha$.
With total differential $\delta+(-1)^p\bar\partial$ in Čech degree $p$,
the smooth representative left over is
$$
 -\bar\partial c_1=2\alpha\,\bar\partial\rho_2\wedge\bar\partial\rho_3=-U .
$$
Thus the old angular representative and the present unit link have
opposite signs. The compensation in the Laurent dictionary must apply
to the entire degree-two row, including all its holomorphic derivatives.

## Tangent complement and fixed flux

Set $\lambda=A/q$ on one line. The even Hamiltonian derivation on
tangent polyvectors translates $\xi_i$ to $\xi_i-\partial_i\lambda$
in the time-one action. Put $a=\partial_1\lambda$, $b=\partial_2\lambda$,
both odd. Keeping coefficients on the right gives
$$
 (\xi_1-a)(\xi_2-b)=\xi_1\xi_2+\xi_2a-\xi_1b+ab .
$$
Intertwining divergence with $d_z$, with $\xi_1\xi_2$ sent to one,
sends this to
$$
 1+dz_1a+dz_2b-dz_1dz_2ab=\exp(d_z\lambda).
$$
In particular the scalar term has a positive sign on the field and a
negative sign on the tangent two-form. The Hamiltonian commutes with
$\bar\partial+t\Delta$ by holomorphicity and zero divergence of
$\lambda$. Every field factor has two antiholomorphic normal legs,
so every nonlinear product of two such factors vanishes in three normal
directions, also with the cutoff present.

On a stack of traceless inputs the sum of the first responses vanishes.
The second gives $U\operatorname{Tr}(\partial_1A\partial_2A)/q^2$.
It is closed for $D=\bar\partial+t\Delta+N\{U\xi_1\xi_2,-\}$.
If its coefficient is nonzero, any $D$ primitive in nonnegative powers
of $t$ would at $t^0$ require a Dolbeault primitive of its scalar
component. A bracket with the background keeps at least one tangent
vector. The nonzero link contradicts such a primitive. Conversely the
line's second response times $t$ is $D$ applied to
$\lambda\{\lambda,U\xi_1\xi_2\}/2$. The same identity holds for the sum.
This also explains why treating the line-by-line transformations as
one common gauge action on $NU\xi_1\xi_2$ would give a wrong inference
about exactness.

## Absolute scale and scope

The punctured field equation admits replacing $\lambda$ by $c\lambda$
for any complex $c$ if one also changes the shell charge. The rank term
does not distinguish these choices. For the marked annulus the chosen
Chern character fixes the linear curvature term by the integral $q$
of a unit transition derivative. If the quadratic coefficient is $b_2$,
multiplicativity on two line curvatures gives $2 b_2=1/q^2$. The
dual boundary takes the negative connection. The annular source has one
copy of the normal link and the tensor-product character. Removing its
constant $N^2$ term leaves the original flux $N$ unchanged.

The quadratic invariant is fixed by its diagonal restrictions because
each matrix in a dense set is conjugate to a diagonal and the
polarization is symmetric in the color labels. It equals
$2N\operatorname{Tr}XY-2\operatorname{Tr}X\operatorname{Tr}Y$.
On traceless inputs the scalar complement, seam, $A=\mathrm i g c$,
$q^{-2}$, $\Omega=2dz_1dz_2$, trace and spinor conversion together give
$$
 (-1)(-1/2)(-g^2)\frac{-1}{4\pi^2}\frac12(2N)\frac18
 =\frac{g^2N}{64\pi^2}.
$$
The [heat comparison](2026-12-13-annular-heat.md) fixes the marked
contact and its conversion to the cochain. The [superfield audit](2026-12-13-annular-quadratic.md)
fixes the translated signs. With a normal polyvector argument the
generator $C(z,\xi_w)/q$ still has zero divergence. Differentiation by
$\{-w_i,-\}$ differentiates $\xi_{w_i}$ from the left and kills the
bare flux. The equal brane derivatives therefore extend by the
graded Leibniz rule, with one minus per translation through the odd
Ward operation. This checks the specified orbit of the source.
It does not derive the marked boundary condition from the unmarked
closed action or supply a higher-loop dictionary.

## Replay

The [test](2026-12-13-annular-source.py) checks the nine Čech minors,
the real-frame determinant, nine radial transitions and all 625 pairs
of odd gradients on the indicated integer grid by direct exterior
multiplication. I also obtained byte equality in the original
backreaction replay.

~~~sh
python -B 2026-12-13-annular-source.py | cmp - 2026-12-13-annular-source.json
~~~
