# Audit of the cyclic linear comparison

I checked the [linear symbols](../../explore/sugra-11d-qme/curvature-coupling/linear/symbol.md),
their [constant reduction](../../explore/sugra-11d-qme/curvature-coupling/linear/zero.md)
and the relation to the [metric homotopy](../../explore/sugra-11d-qme/curvature-coupling/walker/gauge.md).
Both original replays passed. I also changed the real Clifford
generator to its negative in the linear replays, retaining the
specified basis of the exterior spinors.

## Physical conventions

Use [Michishita, equations (2.1)–(2.6)](https://arxiv.org/pdf/1606.08171#page=3)
and [Appendix A](https://arxiv.org/pdf/1606.08171#page=16).
Denote that paper's Clifford orientation by $\sigma_{\rm M}$.
It is distinct from the [phase of the exponential](../../explore/sugra-11d-qme/curvature-coupling/walker/calibration.md).
In the oriented null frame $dz^1,\ldots,dz^5,dy_1,\ldots,dy_5,dt$
the metric determinant is $-1$. Choose volume coefficient $+1$.
Equation (A.6), or (A.2) with the timelike index lowered, gives
the product with all eleven indices down as $-\sigma_{\rm M}$.

Write $N_i$ for exterior occupation in direction $i$.
With $\Gamma_i$ creation and $\Gamma_{\bar i}$ twice contraction,
$\Gamma_{i\bar i}=2N_i-1$. Ordering the five pairs takes ten
transpositions. Thus on exterior degree $j$ the lower Clifford
volume equals
$$
 \prod_i(2N_i-1)\,\tau(-1)^j=-\tau
 \qquad\text{for }\Gamma_t=\tau(-1)^j.
$$
It follows that $\tau=\sigma_{\rm M}$. Equations (2.1) and
(A.4)–(A.5) give the oriented coefficient
$\sigma_{\rm M}3!(4!)^2/144^2=\sigma_{\rm M}/6$ on
$C\wedge dC\wedge dC$. The convention of
[Haupt, Lukas and Stelle, equation (2.2)](https://arxiv.org/pdf/0810.2685#page=7)
therefore requires $\tau=\sigma_{\rm M}=-1$.

One can check this sign directly in the second source.
Its [equations (A.3)–(A.5)](https://arxiv.org/pdf/0810.2685#page=44)
and [(A.10)](https://arxiv.org/pdf/0810.2685#page=45) give
$\Gamma^0=-\mathrm i\gamma^{(11)}=\gamma^1\cdots\gamma^{10}$,
so that the lower Clifford volume is $+1$. The change of the
ten spatial covectors to the ordered complex ones has determinant
$(-\mathrm i)^5=-\mathrm i$. Taking $dt=\mathrm i\,dx^0$
gives the indicated complex metric and preserves the ordered
eleven-volume, since bringing the real leg past ten indices is
even. This is a complex change of frame. It does not change the
phase multiplying either action.

The fermionic coefficients also agree after conversion.
Use complex bilinear spin pairings with ratio $r=B_{\rm H}/B_{\rm M}$
on the identified spin module, absorbing the chosen normalization
of charge conjugation. This keeps track of the bar conventions
following equation (2.5) and in (A.3) of Michishita. Set
$$
 \psi_{\rm M}=A\psi_{\rm H},\qquad
 \xi_{\rm M}=2A\xi_{\rm H},\qquad A^2=-2\mathrm i r
$$
for the gravitino and supersymmetry parameter or ghost. The dual
variables scale inversely. The coefficients of the bilinears in
the metric and three-form transformations are converted by
$\mathrm i\,2A^2/(4r)=1$. The gravitino derivative acquires
the factor two and the flux coefficient becomes $2/288=1/144$.
The kinetic coefficient is $-\mathrm i A^2/(2r)=-1$.
These are precisely the rows used from (2.5) and (2.8) of
Haupt, Lukas and Stelle. With a common normalized pairing take
$r=1$. With the explicit extra factor $\mathrm i$ on the same
Majorana row take $r=\mathrm i$ and $A^2=2$. No rescaling of
the bosonic three-form enters this convention change.

## Independent spinor paths

Write $|i_1\cdots i_j\rangle$ for the indicated ordered exterior
product and let $|0\rangle$ be the vacuum. The flux operator in
the symbol test has the relative coefficient $-3$ because
antisymmetrizing the initial Clifford generator subtracts one
contraction and the second term subtracts $8\cdot3!/4!=2$ more.

For the scalar path with ordered indices $1,\ldots,5$ the input
flux $dy_1\,dy_2\,dy_3\,dy_4$ gives, up to the common path factor,
$$
 w_{\bar i}=-(-1)^{i-1}|1\cdots\widehat i\cdots4\rangle
 \quad(1\le i\le4),\qquad
 w_5=|12345\rangle,\qquad w_t=\tau|1234\rangle .
$$
The first four entries are $2-3=-1$ times their contraction
sign. Pair through $\Gamma^{t\bar5\rho}$ against $|0\rangle$
in slot $t$. Each of the first four terms contributes $\tau$,
the fifth gives $-\tau$ by the antisymmetrized pair
$\Gamma^{\bar5\,5}$, and the real slot gives zero. The sum is
$3\tau$.

For the potential path the flux $dz^1\,dy_2\,dy_3\,dy_4$
has zero Clifford action on the vacuum. Only the contraction
$w_1=-3|234\rangle$ remains. On this spinor
$\Gamma^{\bar1\bar5\,1}$ acts as creation in direction five,
since its other term ends in contraction in direction one.
It gives $+3|2345\rangle$. Pairing with $|1\rangle$ in slot
$\bar1$ gives $-3$. This last number uses the fixed unit right
spinor of the replay. Its production by the spin connection
from the diffeomorphism variation carries the additional
factor $\tau$ since it contains $\Gamma^{\bar1 t}$.
Indeed [the symmetric metric derivative](https://arxiv.org/pdf/1606.08171#page=4)
on the chosen input has only $h_{\bar1\bar1}=-2$.
Its real derivative gives precisely the indicated nonzero
spin connection without compensating antisymmetric frame rotation.

The replay with $\tau=-1$ returned ranks $(16,121,6,35)$ for
the four algebraic matrices, 768 surviving coordinates and
values $-3,-3$ in the two fixed right-spinor tests on all 120
ordered frames after their permutation signs. Thus the linear
nondegeneracy statements in the positive-parity convention
apply equally with the physical orientation fixed above.

## Polynomial reduction and pairing

At fixed doubled mass the positive-order perturbation followed
by the algebraic contracting homotopy raises that mass by at
least two. The perturbation inverse is a finite polynomial.
Exterior degree on the six residual symbols gives a free module
by pairing their top product with the twelve generators. The
dimension is $12\cdot64=768$. Integration by parts cancels
the initial minus in the differential pairing identity for each
first-order matrix. With the scalar last ghost odd, moving its
holomorphic derivative to the other argument introduces a minus.
Crossing the six nonholomorphic generators preserves it.
This gives
$$
 \omega(\gamma(p),\Theta X(v))
 =-p(v)\omega(\beta,\Theta\nu).
$$
The lower pairing with four exterior factors vanishes by choosing
$p$ nonzero on one vector and zero on the other.

In the higher-order reduction, normal-ordering contractions to
the right gives the ordinary Koszul contraction of nonholomorphic
momenta against those contractions. Its homotopy supercommutes
with the holomorphic part since that part acts only on the
generator module. At order two the displayed even operator in
the source proof gives the required commutator. In particular
crossing three or five exterior factors is odd and
$R(p,p)=0$, so the two coefficients involving $T(p)$ must agree.
No residue remains at higher orders by the character check.

Finally the pulled-back pairing differs by a self-adjoint chain
operator $1+N$ whose nonidentity part raises doubled mass by two
or more. The interval $[-3,6]$ gives $N^5=0$. The polynomial for
$(1+N)^{-1/2}$ is therefore exact and preserves the differential.
On the complement a self-adjoint contraction $k$ can be replaced
by $kDk$. The homotopy identity follows from $DkD=D$, its square
vanishes by $Dk^2=k^2D$, and reversing the three odd operators
cancels the minus in $D^\dagger=-D$. These arguments require no
inverse momentum or unexplained relative kinetic normalization.
