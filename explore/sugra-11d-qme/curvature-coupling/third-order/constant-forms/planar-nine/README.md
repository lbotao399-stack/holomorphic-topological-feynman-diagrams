# A strict discrepancy on nine forms and an explicit boundary

At the normalized [seven-input primitive](../ward.md) the mixed
curvature bracket and the two-loop theta sum do **not** cancel as
integrated strict cochains. Use axes numbered $0$ through $4$ and take
the following conserving waves. A form in the table has value
$p\wedge\alpha$ at momentum $p$.

| Inputs | Momentum | Polarization |
|---|---|---|
| One vector | $(1,0,0,0,0)$ | $(0,-1,0,0,0)$ |
| One form | $(0,1,0,0,0)$ | $e^2$ |
| One form | $(2,3,0,0,0)$ | $e^3$ |
| One form | $(-3,-4,-3,-3,0)$ | $e^4$ |
| Three forms | $e^2$ | $e^4$ |
| Three forms | $e^3$ | $e^4$ |

The theta sum vanishes diagram by diagram because all momenta span
only four dimensions. The [ten-column determinant](../../../../collaboration/endpoint_moment.md)
has rank at most eight. On the same waves the fully polarized bracket is
$$
  \{J,K\}=31\,104\,g^4.
$$
Thus the difference persists at nonzero
[calibrated coupling](../../../walker/calibration.md). By the
[determination theorem](../reverse.md) the three full intermediate
sectors of the calibrated sum must each be nonzero as well.

This is **not** a cohomology discrepancy. We give a local boundary
of the prescribed weight agreeing with this bracket on an entire
family including the displayed point. Every Ward solution
with the physical degree and the derivative bounds below agrees on
this family with some boundary. These inputs alone cannot detect
the obstruction class.

## Six transverse waves and four planar labels

Decompose the covector space as a plane and a transverse three-space,
with ordered volume forms $e^0\wedge e^1$ and
$\omega=e^2\wedge e^3\wedge e^4$. Take four planar momenta
$p_0,p_1,p_2,p_3$ of sum zero. Use the vector
$u_0=(p_{0y},-p_{0x},0,0,0)$ on the first momentum and the
three transverse potentials $\alpha_1,\alpha_2,\alpha_3$ on the
other momenta. Add six forms $q_i\wedge c_i$ with transverse
momentum and potential, $1\le i\le6$. Balance by subtracting
$\sum_i q_i$ from the third form momentum. More generally distribute
that correction arbitrarily over the four planar labels.

Consider the nine-form sector of a special-linear invariant cochain
in the [constant insertion problem](../README.md) with 27 momentum
powers on potentials and vectors together. Assume each of the six
transverse slots carries at least two powers of its momentum in a
density representative. These assumptions hold for both contributions.
For the graph use [the longitudinal factors](../../../../collaboration/gamma_ward.md)
and the ten-column determinant. For the mixed bracket the primitive
has the derivative bound termwise. The three- and five-form vertices
each have two determinants of four conserved momenta and one
potential. Choose the four external momenta in both determinants,
omitting the sewn momentum. This supplies two powers per
external form on that side as well.

The determinant exponent is $(27+9-1)/5=7$. Hence precisely
$3\cdot7=21$ transverse covector indices are needed with the vector
in the plane. The nine potentials and two powers per transverse
momentum already supply all 21. Thus **all transverse corrections
on the four planar labels drop out**, and the six transverse waves
are used at exactly the indicated orders. This gives actual values
at finite momenta without any limiting prescription.

Identify $q_i\wedge c_i=\iota_{v_i}\omega$ and form the traceless
endomorphism $M_i=v_i\otimes q_i$ on the transverse vector space.
Dependence on these six jets is symmetric multilinear in the $M_i$.
Indeed every form enters by its field strength with one more
derivative at this order. Rank-one traceless matrices span
the traceless endomorphisms, by using off-diagonal matrix
units and $(e_i+e_j)\otimes(e^i-e^j)$.

Write $[ij]$ for the planar determinant of $p_i,p_j$. Define
$$
 t=([12],[20],[01],0),\qquad
 R=\prod_{i<j}(t_i-t_j)\sum_{i<j}(t_i-t_j)^2,\qquad
 W=\det_\omega(\alpha_1,\alpha_2,\alpha_3).
$$
Here $\det_\omega$ is the coefficient of $\omega$ in the exterior
product. Put $M=\sum_{i=1}^6 s_i M_i$ with commuting variables $s_i$.
Define the two scalar functions
$$
 U=[s_1\cdots s_6] (\operatorname{tr}M^2)^3,\qquad
 V=[s_1\cdots s_6] (\operatorname{tr}M^3)^2.
$$

**Claim.** With $g\ne0$ the restriction of the nine-form sector
has the form
$$
 WR(aU+bV). \tag{1}
$$

Use the Ward identity on ten forms with a constant
transverse two-form $f$, temporarily using a fourth transverse
potential $\alpha_0$ in place of the vector. The six transverse
waves wedge to zero with $f$. At each planar label the induced
vector is $(p_{iy},-p_{ix})$ times the coefficient
of $\omega$ in $f\wedge\alpha_i$. The correction in the momentum
has no effect. The sign is the same for all four choices because
all other arguments are even. Thus the four responses $T_i$ with
one vector obey
$$
 \sum_i\alpha_i\,T_i(\alpha_{\ne i})=0 .
$$
If the other three potentials are dependent, take $\alpha_i$
outside their span. This forces $T_i$ to vanish.
Multilinearity then gives $T_i=(-1)^i\det_\omega(\alpha_{\ne i})$
times a common coefficient by the unique relation of four generic
covectors in three dimensions. Symmetry in the three form slots
makes that coefficient alternating in the four planar momenta.

Its planar degree is $27-12+1=16$, including the vector. The
planar invariant polynomials on three free momenta are generated
by their three pair determinants. Thus we need degree eight in the
three differences parametrized by $t$ modulo simultaneous translation.
A permutation of the four labels permutes $t$ modulo translation
and multiplies it by the permutation sign. This follows by the
three adjacent exchanges using momentum conservation. The extra
sign disappears in degree eight. Every alternating polynomial is
divisible by the six-factor Vandermonde product, and the remaining
translation-invariant symmetric quadratic is unique up to scale.
This gives $R$. Finally, on the diagonal of the six jet arguments,
a conjugation invariant of a traceless three-by-three matrix is a
polynomial in its second and third traces. This follows by restriction
to the dense set of matrices with three distinct eigenvalues.
Degree six gives the two displayed terms, proving (1).

## Two exact tests

Use $\alpha_1,\alpha_2,\alpha_3=e^2,e^3,e^4$ in order.
Take three copies of each of $(q,c)=(e^2,e^4),(e^3,e^4)$ for
the first test, two copies of each of
$(e^2,e^3),(e^3,e^4),(e^4,e^2)$ for the second. The respective
$(U,V)$ are $(-288,0)$ and $(0,72)$. The first matrix has second
trace $-2ab$ on the sums $a,b$ of the two groups of variables.
The second matrix has third trace $3abc$ on the three group sums.
Coefficient extraction gives $-8(3!)^2$ and $9(2!)^3$.

The [sewing replay](sewing.py) uses the full corrected momenta in
the original [vertices](../../../README.md#closing-the-vertex-under-the-cubic-differential)
and all [primitive coefficients](../ward.json). The two possibilities
are $J_3$ acting on the potential derivative of $P_7$, and $P_5$
acting on the potential derivative of $J_5$. Subscripts count
forms. As in the [one-potential normalization](../../README.md#the-term-that-enters-the-pairing),
insert the differentiated current first in the vector arguments.
In both cases the insertion moves past no external odd letters.
The source bracket sign cancels the primitive's canonical sign,
leaving minus the sum of the two compositions with $g^4$ restored.
There are $\binom93=84$ and $\binom94=126$ assignments, respectively.
The first can equivalently be implemented by contracting the
first vector derivative of $J_3$ into the sewn potential of $P_7$.

At the displayed momenta $t=(-2,-3,1,0)$ and $R=2880$.

| Transverse inputs | $J_3$ on $P_7$ | $P_5$ on $J_5$ | $\{J,K\}/g^4$ |
|---|---:|---:|---:|
| First | $-243648/5$ | $88128/5$ | $31104$ |
| Second | $0$ | $0$ | $0$ |

Consequently throughout the family
$$
 \{J,K\}=-\frac{3g^4}{80}WRU . \tag{2}
$$
The graph vanishes on the first transverse inputs. The complete
[five-shape calculation](theta.md) on the second gives the unrooted
two-loop response throughout the family,
$$
 -\frac{323g^5\hbar^2}{1366386278400\,\pi^{10}}WRV.
$$
The two responses therefore span the full space in (1).

## Explicit primitives at the two-loop weight

Use fresh labels $0,\ldots,8$ within each nine-input primitive.
Let $F_i=p_i\wedge c_i$. In this section square brackets around
forms and momenta mean the coefficient of the full ordered volume
in their wedge product. All symmetrizations and antisymmetrizations
below are **sums**, without factorial denominators.

On nine forms let $B_9$ be the symmetrization of
$$
 [F_0 F_3 p_1][F_1 F_4 p_0][F_2 p_0 p_3 p_4]
 \prod_{i=5}^8 [F_i p_{\pi(i)}p_1p_2],
 \quad (\pi(5),\ldots,\pi(8))=(6,5,8,7).
$$
For $B'_9$ replace $p_3 p_4$ in the third determinant by $p_5 p_6$
and use the list $(7,8,3,4)$ instead.

On two vectors and seven forms let $B_7$ be the alternating sum on
the two vectors and symmetric sum on the forms of
$$
 F_2(u_0,u_1)\prod_{i=3}^{8}
 [F_i p_{\pi(i)}p_{j_i}p_{(j_i+1)\bmod 3}],
 \quad
 (j_3,\ldots,j_8)=(0,0,1,1,2,2),
 \quad
 (\pi(3),\ldots,\pi(8))=(4,3,6,5,8,7).
$$
For $B'_7$ use $(4,5,3,7,8,6)$ instead.
All four are local field-strength polynomials. They carry 26 and
25 momentum powers respectively, giving principal weights
$2\cdot26-3\cdot9=25$ and $2\cdot25-3\cdot7-2\cdot2=25$.

Write
$$
 L=\sum_{\rm cyc(1,2,3)}[01][23]^7,\qquad
 H=\sum_{\rm cyc(1,2,3)}[01]^7[23].
$$
Then $L+H=7R$. Indeed the sum is alternating in the four labels,
so its scalar multiple of $R$ is fixed by the same planar sample.
On our family the nine-form parts of the differentials are
$$
\begin{aligned}
 Q_g B_9&=-WUL, &
 Q_g B'_9&=W(2V/3-U/4)L,\\
 Q_g B_7&=-2gWUH, &
 Q_g B'_7&=-2gWVH .
\end{aligned} \tag{3}
$$

For the first line only the Lie derivative on one of the three
planar forms contributes. The term $-\mathcal L_{u_0}$ on the
potential at $p_j$ supplies the multiplier $[0j]$ since the
potential annihilates the vector. There remain three planar waves
of total planar momentum zero. They must occupy positions $0,1,2$
in the monomial because these and only these carry more than two
momentum powers. The same 21-index count applies after the fusion.
The planar invariant is a seventh power of the bracket of two of
the three momenta, alternating under permutation. Thus the three
polarizations enter by their transverse determinant. The two normal
constants are fixed by the same pair of tests.

For the second line only two-form fusion into a vector contributes.
Insert it first in the two vector arguments, as follows directly
from varying a product of two odd letters. Two transverse waves
wedge to zero. A mixed fusion gives a planar vector, killed together
with $u_0$ by $F_2$ for every slot choice. For fusion of planar
labels $k,l$, only the transverse part of the new vector survives.
That part is $-g[kl] (\alpha_k\wedge\alpha_l)^\sharp$ in the transverse
volume convention. Slot 2 must be the remaining planar form $j$.
Its evaluation on the fused vector followed by $u_0$ supplies
$-g[kl][0j] W$ for cyclic $j,k,l$. The other six brackets contain
two planar factors each, yielding $[0j]^6$ since the three planar
momenta now sum to zero. Transverse shifts in them wedge to zero.
The two normal constants are again fixed by the two tests. The
[receipt](sewing.json) checks the three fusions separately for each
of three different planar frames, also in the first line.

Equations (2) and (3) give the following exact restriction identity.
$$
 \left.\{J,K\}\right|_{\rm family}
 =\left.Q_g\left(\frac{3g^4}{560}B_9+
                 \frac{3g^3}{1120}B_7\right)\right|_{\rm family}.
$$
The other independent direction $7WRV$ is the restriction of
$$
 Q_g\left[\frac32(B'_9-B_9/4)-\frac{B'_7}{2g}\right].
$$
Both directions in (1) are therefore realized by boundaries.
These primitives need not preserve the constant insertion condition
on other sectors after taking the differential. No equality of
global cohomology classes follows.

## Replay

Run in this directory with a C++17 compiler and Python with python-flint.
Signed overflow traps are enabled in the orbit calculation, followed
by arbitrary-precision rational coefficient contractions.

~~~sh
g++ -std=c++17 -O3 -ftrapv evaluate.cpp -o /tmp/planar-nine
python3 -B sewing.py /tmp/planar-nine | cmp - sewing.json
~~~

The [independent calculation](../../../../../../notes/reviews/2026-12-13-planar-nine.md)
uses the full conserving shift even on the boundaries, summing
the unrestricted permutations and all form fusions.
