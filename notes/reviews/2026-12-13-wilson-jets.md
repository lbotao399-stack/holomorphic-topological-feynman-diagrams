# Independent checks of the finite chamber systems and the fourth-order moments

The [ordered integrals](../../explore/line-defects/4d-cs-crossing/chambers/README.md)
have two independent homogeneities. In the notation of the
[angular construction](../../explore/circuit-general/rational-pole-closure/wilson/README.md)
the numerator minus denominator degrees are
$J+v(h+J)-v-(v+1)(h+J)=-v-h=-E$ and $v-2E=-2v-l=-D$.
Including the ordinary volume in both blocks cancels these degrees.
The two maxima can be removed separately by translations of logarithmic
ratios. Every mixed gap monomial from an individual $X_eY_e$ in $H_1$
has exponent halfway between two squares in $H_0$. These are present
because the signs of the involved gaps are fixed in each difference.
Consequently a perturbation of the coefficients in the deformation
is bounded in absolute value by a constant times $UT H_0$ on the whole
orthant. Uniformity on compact subdisks in $c$ follows from
$|H_0+cH_1|\ge(1-|c|)H_0$. At a rational angle, redoing the deformation
after specialization avoids using a rational coefficient row with an
unremoved singularity. These checks justify using the
[normalized volume bound](2026-12-13-rational-poles.md) separately
for each ordering and also for the angular derivatives within it.

The same bound applies to the rational dimension of the joint Taylor
data of these analytic moments at the perpendicular angle. Indeed,
choose a basis of moments over $\mathbb Q(c)$, and express its
derivative in this basis. Each entry has a polynomial differential
equation and thus finitely many exceptional Taylor indices. Expand
the vector in a rational basis of its Taylor constants. The rational
series columns solve the same system and are independent over
$\mathbb Q((c))$ by the shortest-relation argument in the volume
proof. All other moments are rational-function combinations, so their
coefficients introduce no new constants. This concerns the angle after
the common trigonometric and spectral factors have been removed.

## Angular coefficient test

At order $k$ in $c$, binomial expansion under the single-exchange
integral followed by $x=u^2$ gives
$$
 [c^k]R_a(q)=\frac{(-2)^k}{2}\binom{q+k-1}{k}
 B\left(\frac{a+k}{2},\frac{2q-a+k}{2}\right).
$$
Here $B$ is Euler's beta integral. Keep the factor of $\pi$ separately
when $a+k$ is odd. The [calculation](2026-12-13-wilson-jets.py)
checks both adjacent-level equations and
$R'_a(q)=-2qR_{a+1}(q+1)$ on 31,360 coefficients. It also tests the
inhomogeneous equation at $q=a=1$ through degree 79.

## The shared-label integral

I checked the change to the fractions $x,u,v$ in the
[perpendicular proof](../../explore/circuit-general/rational-pole-closure/wilson/perpendicular/README.md)
by retaining $s=u_a+u_b$. The four positive inputs become
$(sx,s(1-x),su/(1-u),sv/(1-v))$. The Jacobian is
$s^3/[(1-u)^2(1-v)^2]$, giving exactly the density in Section 4.
In the tail primitive the substitution $t=(1-z)/(1-uz)$ gives
$(1-u)^{-D} t^{N-D-1}(1-t)^{D-1}\,dt$ with the bounds reversed.
The divided logarithm is integrable since the contribution on each
triangle has a positive scale exponent $2k+d+n$.

For equation (8), use the partial fractions
$$
 \frac{L!}{\prod_{i=0}^L(y+i)}
 =\sum_{n=0}^L\frac{(-1)^n\binom Ln}{y+n}.
$$
They agree at every simple pole and vanish at infinity. Put $y=2k+d$.
When $d+n$ is even, $1\le(d+n)/2\le L-1$, so that pole is
cancelled by $\prod_{j=1}^{L-1}(k+j)$. The degree difference stays
two, killing the sum of the remaining residues. Thus the common
trigamma sum cancels. This proof also works when $d=1$ or $L-1$.
The calculation clears denominators and checks every residue for
all 780 pairs $1\le d<L\le40$.

Finally, let $F$ be the product of any two labelled angles on triples
out of four, divided by $\pi^2$. For independent unit-rate gamma
variables of shapes $m_i$, let $\mathbb E_m$ denote expectation.
The common scale is independent of the fractions and has mean
$\sum m_i$. Since $F$ is homogeneous of degree zero,
$$
 \sum_i m_i \mathbb E_{m+e_i} F
 =\mathbb E_m[(\textstyle\sum u_i)F]=(\textstyle\sum m_i)\mathbb E_m F .
$$
The increase by $e_i$ adds one to the $i$th shape. This identity
uses the density directly. I applied it to the reported moments
**before** forming chamber probabilities, checking all three
rational coefficients on 10,080 products including coincident
triples. This tests the moment implementation by a different
identity. The starting joint maxima still use the original bare
four-exchange calculation.

~~~sh
python3 -B notes/reviews/2026-12-13-wilson-jets.py | cmp - notes/reviews/2026-12-13-wilson-jets.json
~~~
