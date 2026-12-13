# A convergent determinant series for the full sixth-order detector

Take the normalization $i_6/(\epsilon\pi\nu)^3$ of the
[order-six assembly](../README.md). The formulas below compute all
four coefficients of $N^j$, $j=0,2,4,6$, by a convergent series
with a geometric error bound. The first lattice sum has been evaluated
on **all 37,126 pending assignments**, including the eight mixed
assignments. No large numerator polynomials or sector enumeration
are required to evaluate a term.

This is an arithmetic representation. Its present error bounds
are broad. In particular, the first sum determines neither the sign
nor a narrow interval for any full coefficient. Higher levels have
a very large cost even with geometric convergence. The remaining
finite-period count in the [last assembly](../links/repeated.json)
is unchanged.

## Physical inputs and results

Let $P_j$ be the three-channel polynomial from the finite channels
of that assembly, in the order $1,\pi^2,\pi^4$. Use its remaining
stream together with the eight surviving assignments of
[the two-arm calculation](../six-core/assembly.py). Each pending
row $a$ specifies a graph, permutation of the determining sources
and rational colour weights $w_{aj}$. These weights already
include the alternating sign and symmetry factor. The [sample
calculation](sample.py) checks the digest of the stream and
reconstructs the eight extra assignments from original weights.
It obtains 4,024 graphs and 95,087 nonzero rank weights.

Write $I_a$ for the bare geometric period of an assignment,
including the Gaussian $-1/2$ per pairing and the square root of
the metric determinant. The full coefficient is
$$
 P_j+\frac{1}{64\pi^3}\sum_a w_{aj}I_a .
$$
By the [Gaussian-section bound](count.md), $|I_a|\le64\pi^3$.
Thus the full coefficient differs from $P_j$ by at most
$M_j=\sum_a|w_{aj}|$. The [interval receipt](grid.json) gives
outward rational enclosures. The final column here is **only the
first lattice correction**, with $P_j$ omitted.

| $j$ | $M_j$ | First correction multiplied by $10^{24}$ |
|---:|---:|---:|
| 0 | $2841920/3$ | $[170118548014,170118548015]$ |
| 2 | $4201000/3$ | $[289335648723,289335648724]$ |
| 4 | $389278/3$ | $[-11999091026,-11999091025]$ |
| 6 | $667/3$ | $[-1536000822,-1536000821]$ |

## Lattice functional

In original segment order, write $D_a(t)$ for the signed rational
coefficient computed by the [original incidence algorithm](../k4/original.py)
on facet 18. Its convention includes division by the omitted length.
If the six-cycle metric is $M=C\operatorname{diag}(t)C^{\mathsf T}$
put $U=\det M$. Define
$$
 f_a(x)=\frac{D_a(t)}{\sqrt U}\prod_{e=0}^{18}t_e,
 \qquad t_e=\exp(x_e),\quad x_{18}=0 .
$$
The density is invariant under multiplying all nineteen lengths by
one positive scalar. This follows from homogeneity and horizontality
of the [original exterior forms](../k4/original.md#cycle-orientation-and-the-two-original-time-facets).
The integral in the 18 free logarithms is $I_a$.

At integer level $n\ge1$ take
$$
 h=2\log(1+1/n),\qquad R=2n^2-2,\qquad
 A_{a,n}=h^{18}\sum_{k}f_a(hk).
$$
Here $k$ runs over integer vectors with last entry zero, with
$\max k-\min k\le R$. Equivalently subtract the minimum to obtain
a vector $b$ with entries in $[0,R]$ and at least one zero. The
integer resistances
$$
 t_e=(n+1)^{2b_e}n^{2(R-b_e)}
$$
give the required value, with one square root of a positive integer.
There are exactly $(R+1)^{19}-R^{19}$ nodes. In particular level
one is a single sample on each graph at all unit lengths.
The series is
$$
 I_a=A_{a,1}+\sum_{n\ge1}(A_{a,n+1}-A_{a,n}) .
$$
The bound below proves absolute convergence in this grouping.

## A complex strip estimate

Use the strip $|\operatorname{Im}x_e|\le1/2$ in every coordinate.
For $s_e=|t_e|$ put $M_s=C\operatorname{diag}(s)C^{\mathsf T}$
and $U_s=\det M_s$. The real part of
$M_s^{-1/2} M M_s^{-1/2}$ is at least $(7/8)I$, since
$\cos(1/2)\ge7/8$. Consequently its least singular value is at
least $7/8$ and $|U|\ge(7/8)^6U_s$. The square root extends
holomorphically from the real chart since the strip is simply
connected and the same argument works on a slightly larger strip.

Let $\kappa=8/7$ on the strip and $\kappa=1$ on the real chart.
The tree formula writes an edge current as a ratio of a signed
sum of tree-complement monomials to $U$. Each tree current is a
subset sum of sources, hence has magnitude at most two in each
original component. The bound is $2\kappa^6$ for each current.
A covariance between edges $e,f$ has magnitude at most
$\kappa/(2\sqrt{s_es_f})$, including its Gaussian factor.
Indeed $M_s^{-1/2}C\operatorname{diag}(\sqrt{s})$ has orthonormal
rows. These estimates extend the [real sector argument](../../../circuit-general/bulk-fourier/README.md#absolute-convergence-at-every-corner).

To bound a point, use the facet omitting an edge with largest
absolute length and rescale to make its absolute length one.
Use the same phases, since it is enough to multiply by a positive
scalar and switch the omitted differential. Horizontality follows
from the voltage equations and from contraction of the skew
two-form matrix with the radial vector giving zero. For each
ordered partition of the other eighteen edges into three sets of
six, the first two holomorphic minors require disjoint cotrees
$I,J$ (complements of spanning trees), and have absolute cycle
determinant one. The last six slots give the corresponding cycle
minor times the sum over fifteen Wick pairings of the covariances.
This follows also by expanding the wedge of the six linear forms
$\sum_e C_{ie}\xi_e\,dt_e$ and pairing the formal variables $\xi$
with those covariances. Up to the constant
$15\,2^{12}\kappa^{90}/8$, the absolute contribution is bounded by
$$
 U_s^{-5/2}\sqrt{\prod_e s_e}\,\sqrt{s_I s_J},
 \qquad s_I=\prod_{e\in I}s_e.
$$
The exponent of $\kappa$ is $72+3+15$ from currents, covariances,
and $U^{-5/2}$. Since $2\sqrt{s_I s_J}\le s_I+s_J$, summing over
the disjoint pairs costs at most $\binom{12}6 U_s$.
Define $C_0=15\binom{12}6 2^{12}/8$.

Order the absolute lengths increasingly. For prefix $j$ let
$d_j$ be its cycle rank, and let $\delta_j$ be the difference
between successive ordered real logarithms. A greedy spanning tree
attains the minimum cotree count $d_j$ in every prefix simultaneously.
Thus
$$
 |f_a(x)|\le C_0\kappa^{90}
 \exp\!\left(-\tfrac12\sum_{j=1}^{18}(j-3d_j)\delta_j\right).
$$
Each $j-3d_j$ is positive by tightness on each connected component
with edges. For a component using all vertices but missing edges
the strict inequality follows from the full count 19. The smallest
possible positive integers in the respective congruence classes
modulo three are $1,2,3$ repeated six times. The maximum bound at
fixed spread $W=\max\operatorname{Re}x-\min\operatorname{Re}x$
is $C_0\kappa^{90}e^{-W/2}$. Integrating the stronger bound in
the ordered spacings, with unit absolute Jacobian on each chamber,
gives the uniform strip integral estimate
$$
 C_0\kappa^{90}\frac{19!\,2^{18}}{6^6}.
$$

## Explicit truncation error

With frequency factor $\exp(-\mathrm i\,\xi\cdot x)$, shift each
coordinate contour by $-\mathrm i\,\operatorname{sgn}(\xi_e)/2$.
The spread estimate gives exponential decay in the maximum absolute
coordinate since one coordinate is fixed at zero. It justifies the
shifts by rectangular contours and dominated convergence. The
Fourier transform is bounded by the strip integral estimate times
$\exp(-\|\xi\|_1/2)$. The periodization at spacing $h$ is continuous
by uniform convergence on compact sets, and the Fourier series is
absolutely convergent by this estimate. Its constant term gives
$I_a$ after multiplication by $h^{18}$. The sum of the other
terms at zero has absolute value bounded by
$$
 E_1=C_0(8/7)^{90}\frac{19!\,2^{18}}{6^6}
 \left[\left(\frac{1+4^{-n}}{1-4^{-n}}\right)^{18}-1\right],
$$
since $\exp(-\pi/h)\le\exp(-3n/2)<4^{-n}$.

For positive integral spread $j$ the number of samples is
$$
 B(j)=(j+1)^{19}-2j^{19}+(j-1)^{19}.
$$
Put $r=n/(n+1)$, so their real bound per sample is $C_0r^j$.
For a polynomial $B$ use the forward difference
$\Delta B(x)=B(x+1)-B(x)$. Newton expansion about $R+1$ and the
binomial series give
$$
 \sum_{j>R} B(j) r^j =
 r^{R+1}\sum_{a=0}^{17}
      (\Delta^a B)(R+1)\,n^a(n+1).
$$
The sum is nonnegative and finite apart from its prefactor.
Since $(1+1/n)^n\ge2$ and $r^{-1}\le2$, the entire omitted
lattice contribution including $h^{18}$ is bounded by
$$
 E_2=C_0 (2/n)^{18}\,2\cdot4^{-n}
 \sum_{a=0}^{17}(\Delta^a B)(R+1)\,n^a(n+1).
$$
Hence $|I_a-A_{a,n}|\le E_1+E_2$. This is bounded by a polynomial
in $n$ times $4^{-n}$. The corresponding normalized error at rank
power $j$ is at most $M_j(E_1+E_2)/(64\pi^3)$.

The [lattice evaluator](grid.py) encloses every remaining elementary
constant by rational intervals. Each $x/\sqrt d$ with rational $x$
uses integer square roots on squared scaled numerators. The mesh
uses $h=4\operatorname{arctanh}(1/(2n+1))$ with a geometric bound on
the positive series remainder. The interval for $\pi$ uses
$16\arctan(1/5)-4\arctan(1/239)$ with alternating remainders.
After summing graph contributions the program intersects the
residual interval with $[-M_j,M_j]$ and adds the finite channels.
For general levels the number of fractional bits for the radicals
includes $2n$ and the bit length of the number of graph samples.
The number of terms in each elementary series grows at least as
$n$. These rational rounding errors also tend to zero geometrically,
since the number of samples and the real density bounds grow at
most polynomially in $n$.

At fixed order the number of samples grows as a polynomial of degree
36 in $n$. For example $n=131$ makes both analytic errors combined
smaller than $2^{-64}$ in every normalized channel. It requires
an 83-digit node count **per graph**. This level has not been run.
The implementation supplies an explicit finite algorithm for any
index and a separate accelerated first level.

## Central arithmetic and replay

At unit lengths the normalized logarithmic sample has rational
numerator $D_a(1)$ and denominator $\sqrt U$. There are 12 currents,
3 covariances and a common factor $U^{-2}$. Consequently
$Z=8U^{17}D_a(1)$ is integral by the adjugate formula. The real
estimate gives $|Z|\le 8C_0 U^{18}$, with
$1\le U\le\binom{19}6$. The sample program uses the
[signed finite-field algorithm](../color-spans/values.cpp),
substituting a loop over primes for its fixed modulus and a driver
for the physical assignments. All eleven primes exceed the bound
on $U$, and their product exceeds twice the bound on $|Z|$.
Changing pivots modulo a prime is harmless, since a rank-deficient
holomorphic block gives zero in that field. The symmetric Chinese
remainder therefore gives the signed integer uniquely. Seven
original rational comparisons are included.

There are 34,797 nonzero samples among the 37,126 assignments.
Grouping $U=x^2 d$ by its squarefree part leaves 1,583 nonzero
rows in [the sample archive](sample.json). Each row
$[d,a_0,a_2,a_4,a_6]$ contributes $a_j/\sqrt d$ before
multiplication by $h^{18}/(64\pi^3)$. The archive also hashes the
uncombined signed rational numerators and determinants.

From this directory, use the stream emitted by the
[repeated-mark calculation](../links/repeated.md).

~~~sh
python3 -B sample.py /tmp/htf-repeated-pass.jsonl
python3 -B grid.py
~~~

To generate a rational enclosure directly without the accelerated
first-level table, import the function called interval from
[grid.py](grid.py) and give it the stream path as a Python Path and
a positive integer index. The other functions expose single points,
the integer lattice, both error bounds and sufficient indices.
The code uses a C++17 compiler only for the accelerated sample.
The [existing general period series](../../../circuit-general/topological-completion/README.md#rational-series-for-half-integer-poles)
expands a polynomial in dominant-tree charts. The present lattice
uses original signed determinants at integer lengths and sums over
a translation quotient of one lattice for the whole detector.
