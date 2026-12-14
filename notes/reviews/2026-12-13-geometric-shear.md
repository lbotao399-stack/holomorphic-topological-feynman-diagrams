# Full classical superfield and the coefficient action of normal shears

This checks the [geometric shear](../../explore/twisted-holography-N4/annular-handle/unmarked/geometric-shear.md)
and extends its classical comparison to every derivative-free
superfield coefficient and every homogeneous polynomial normal
vector field of positive degree and divergence zero. We work in
the full matrix theory. No identification of the ambient vector
field with a Laurent state is required.

## Flux sign

Write $\omega=d^3\bar w$, $\bar E=\sum_i\bar w_i\partial_{\bar w_i}$
and $s=\sum_i w_i\bar w_i$. For a linear form $\ell$ let
$\iota_\ell$ contract the constant barred vector of entries
$\ell_i$. Then
$$
 \bar\partial(s^{-2}\iota_\ell\iota_{\bar E}\omega)
    =-2s^{-3}\ell(w)\iota_{\bar E}\omega=\ell(w)U .
$$
Indeed the derivative of the double contraction contributes
$-2s^{-2}\iota_\ell\omega$ and the derivative of the radial
factor contributes the opposite term along with the displayed
right side. Take a constant vector $v$ with $\ell(v)=0$ and put
$V=(-1)^d\ell(w)^d v\cdot\partial_w$ for $d\ge1$.
For the primitive
$$
 b=(-1)^d\ell(w)^{d-1}
       (v\cdot\partial_w)(s^{-2}\iota_\ell\iota_{\bar E}\omega)
$$
we obtain $\bar\partial b=V U$, because $v\cdot\partial_w$
annihilates $\ell(w)$. The [Schouten signs](../../explore/twisted-holography-N4/annular-handle/unmarked/protected.md#from-a-current-to-its-regular-symmetry)
give $\{U P_{\rm tan},V\}=-(V U)P_{\rm tan}$ with $P_{\rm tan}$
the constant tangent bivector. Thus the flux lift is
$V+NbP_{\rm tan}$. Both terms have zero divergence. The second
term brackets trivially with the flux by the repeated tangent
directions.

## The universal conjugation and its coefficients

Let $\theta_i$ act by contraction on the Koszul resolution,
$e_i$ by exterior multiplication, and $e_\ell=\sum_i\ell_i e_i$,
$\theta_v=\sum_i v_i\theta_i$. Use the
[original odd expansion](../../sources/LLC_main.tex#L192) with the
constant and top scalings absorbed in $\tilde c,\tilde b$.
$$
 C=\tilde c+\sum_i\theta_i\gamma^i
     -\tfrac12\sum_{i,j,k}\epsilon^{ijk}\theta_i\theta_j\beta_k
     +\theta_1\theta_2\theta_3\tilde b .
$$
Set $D=w\cdot\theta+C-Q_0$ on the universal module and
$R=[e_\ell,C]$ with graded brackets. The equality $Q_0 C=C^2$
gives $D^2=0$. From $[D,e_\ell]=\ell(w)+R$ we get $[D,R]=0$.
Also $[D,\theta_v]=0$ and $[e_\ell,R]=0$. Hence
$$
 \left[V+(-1)^d e_\ell\theta_v
             \sum_{a=0}^{d-1}\ell(w)^{d-1-a}(-R)^a,D\right]
                  =\theta_v R^d.                                \tag{1}
$$
The contribution of $e_\ell\theta_v$ is
$-(\ell(w)+R)\theta_v$, giving the telescoping powers.
The second commutator vanishes since $\ell(v)=0$ and
$\theta_v^2=0$, so conjugation gives exactly this increment
times the parameter. The increment commutes with $D$ in the
graded sense. In particular its induced variation of $C$ is
compatible with the classical differential.

Write $X=\sum_i\ell_i\gamma^i$ and $B_v=\sum_i v_i\beta_i$.
The full coefficient variation from (1) is
$$
 \delta\gamma^i=v_iX^d,\qquad
 \delta\beta_j=-\ell_j\sum_{a=0}^{d-1}X^a B_v X^{d-1-a},\qquad
 \delta\tilde c=\delta\tilde b=0.                                \tag{2}
$$
Indeed the degree-one part of $R$ in the contraction variables
is $-\sum_{i,j,k}\ell_i\epsilon^{ijk}\theta_j\beta_k$.
For the degree-two term of $\theta_v R^d$ use
$\sum_j\epsilon^{ijh}\epsilon^{ajk}
=\delta^{ia}\delta^{hk}-\delta^{ik}\delta^{ha}$.
The first term drops by $\ell(v)=0$ and the second gives (2)
with the minus sign in the expansion of $C$ retained.
There can be no top component. Both $\theta_v$ and $R$ are
annihilated by contraction-variable differentiation in direction
$\ell$, so lie in the exterior algebra on the two remaining
directions. The trivial case $\ell=0$ follows directly.

This is exactly the tree matter bracket of the physical current
$\tau^{-1}\operatorname{Tr}(B_v X^d)$, $\tau=1/2$. Differentiating
at a partner gives the positive scalar variation by matrix
completeness. The scalar derivative contributes the negative
cyclic derivative on partners, accounting separately for all
$d$ positions. Both $X$ and $B_v$ are fixed, so the finite
coefficient transformation also has no further increments.
This argument establishes the classical identities on the letters
without an assertion of an undeformed product on higher rows.

The orientation of this comparison matters. It concerns the
orbit of the **universal coefficients** by conjugation.
For $Y(z)=\ell(z)^d v$ the ambient vector is $V_Y=Y(-w)\cdot\partial_w$,
hence displaced tags vary by $-Y\cdot\partial_z$. In particular
$[V_Y,V_Z]=-V_{[Y,Z]}$ with the usual vector field bracket.
At $d=1$, the coefficient substitution $\delta\gamma^i=\gamma^j$
comes from $-w_j\partial_{w_i}$. The action on linear Laurent
**state labels** in the cited comparison uses the transpose
$-w_i\partial_{w_j}$ for the current $\operatorname{Tr}(\beta_i\gamma^j)/\tau$.
These are distinct conventions for the two actions. The present
identity concerns simultaneous transformation of the brane and
the external polynomial background.

## Span and a finite list of directions

For any homogeneous divergence-free $Y$ of degree $d\ge1$ the
infinitesimal flux lifts, universal lifts and (2) extend by linear
combination. In particular the resulting universal increment is
$\sum_i\theta_i\operatorname{Sym}Y_i(R_1,R_2,R_3)$ for
$R_i=[e_i,C]$, averaging all orders inside each monomial.
To justify this, the fields $\ell(z)^d v$ with $\ell(v)=0$ span
the kernel of divergence. A functional on the field space is
given on such pure powers by $T(\ell)\cdot v$ for a homogeneous
vector polynomial $T$ of degree $d$. Annihilation of these
fields requires $T_i\ell_j=T_j\ell_i$. Coprimality of distinct
coordinate polynomials forces $T_i=\ell_i f(\ell)$ for a common
homogeneous polynomial $f$ of degree $d-1$. These are exactly
the functionals from the dual of divergence, since divergence
of $\ell(z)^d v$ is $d\ell(v)\ell(z)^{d-1}$. The dimension of
the span is therefore $3\binom{d+2}2-\binom{d+1}2$.

In fact take only $\ell=(1,a,b)$ and the two choices
$v=(-a,1,0),(-b,0,1)$ for nonnegative integers $a+b\le d+1$.
The two functional values are polynomials of degree at most $d+1$
in $a,b$. Vanishing on this triangular grid implies identical
vanishing by interpolation in the falling-factorial basis.
The two vectors span the kernel of $\ell$ on that chart.
Homogeneity and polynomial continuation complete the proof.

## Quantum rigidity check

The [derivation argument](../../explore/twisted-holography-N4/annular-handle/unmarked/geometric-shear.md#lifting-invariant-derivations-without-poles)
works with exterior coefficients. Alternatively on the chart of
distinct first scalar values differentiate the monic polynomial
having those values as roots. Its derivative at each root is a
unit there and fixes each variation uniquely. The mixed power
sums then fix all other variations by the Vandermonde system.
They generate after localization by interpolation and permutation
averaging, with odd coefficients kept in order. A second scalar
chart has relatively prime discriminant in the even coordinate
ring. The two expressions agree on their intersection, hence
each coefficient of every exterior monomial is polynomial.
For a shear in coordinate direction $i$ the normal weight there
is $-1$ since the defining linear form is independent of that
coordinate. At loop order $r\ge1$ even a scalar of species $i$
would require residual degree $-r$ in that coordinate.
Thus no deformation of the labeled generator action is possible
under the stated character and derivation hypotheses. Ordinary
multiplication agrees on the minimum row with the marked product
by its [partner count](../../sources/LLC_main.tex#L349).

The [direct check](2026-12-13-geometric-shear.py) expands (1)
as free matrix words with all exterior signs and compares every
word to the two independently computed cyclic derivatives through
degree six on four shears. It also tests the finite lists through
degree twenty by ranks modulo $65537$, meeting the characteristic
zero upper bounds. Reproduce the [record](2026-12-13-geometric-shear.json)
from this directory.

~~~sh
python3 -B 2026-12-13-geometric-shear.py | cmp - 2026-12-13-geometric-shear.json
~~~
