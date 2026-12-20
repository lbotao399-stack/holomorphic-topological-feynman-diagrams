# Cubic curvature obstruction on the eleven-dimensional graph cycle

Normalize $J$ by the [unit fourth Chern symbol](../README.md), without
its physical scalar. Let $K$ be an even full-wedge
[second-order primitive](../second-order/README.md) with
$Q_g K=-\{J,J\}/2$. Thus the tree action with deformation parameter
$\lambda$ starts with $I+\lambda J+\lambda^2 K$. In the flat
translation-invariant invariant local problem the next obstruction
pairs on the [conserving three-plus-six cycle](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
as
$$
 \boxed{\langle\{J,K\}\rangle=3\,483\,648=252\cdot24^3.}
$$
The 77-polarization cycle gives the same answer multiplied by the
[established change of cycle](../../collaboration/current_complex/mixed_six_conserving.py).
This is a nonzero obstruction at third order in a purely classical
deformation. On the measured line it cancels the unrooted two-loop
graph **if** the two physical coefficients are related by the
[stated calibration](../walker/calibration.md). Neither the physical
normalization nor any graph value is used to choose $K$.

The [strict seven-input solution](constant-forms/ward.md) now fixes
all four form counts in the differentiated field-strength complex.
An [independent evaluation](../../../../notes/reviews/2026-12-13-strict-primitive.md)
reproduces both cycles. For nonzero coupling the ten-input comparison
on this locus reduces to [a single full intermediate sector](constant-forms/reverse.md)
with three, five or seven forms. The [higher-count tests](constant-forms/detectors.md)
give the same cancellation on selected linear combinations.
They do not evaluate any of these entire sectors.

The [weight-fifteen calculation](uniqueness/README.md) bounds
the absolute degree-fifteen group in the field-strength complex
between dimensions one and 36,774. A [rank calculation](uniqueness/relative12/README.md)
eliminates all 12,994 relative cochains in degree twelve from
cohomology. The [incoming minors](uniqueness/penultimate.md)
reduce the relative support to degrees thirteen through eighteen.
They also reduce the degree-fifteen calculation to one positive-jet
cohomology group on the five-translation row. The [orbit calculation](uniqueness/orbit.md) and
[bracket minors](uniqueness/brackets/) complete the calculation,
giving dimension one. The [full local comparison](comparison.md)
gives cancellation in cohomology at the calibrated coupling,
including all five sectors and the density lift.

The [constant two-form restriction](constant-forms/README.md)
determines the higher sectors of a closed horizontal ten-input graph
from the complete one- and three-form sectors. The
[conserving version](../../../../notes/reviews/2026-12-13-constant-forms.md)
also applies in arity eight. This does not infer uniqueness from the
single pairing.

## The term that enters the pairing

The ordinary degrees of $J,K$ before full-wedge integration are five
and seven. At the one-potential input their determinant exponents
are one and two. Their bracket has degree ten and exponent three.
The bracket consumes one potential, so the only terms needed are the
one-potential terms of both actions. With the
[formal restoration of $g$](../second-order/README.md#3-from-the-bracket-to-a-local-primitive)
both occur at $g^0$. The bare two-loop answer on the same test is
at $g^1$. We keep $g$ explicit in the comparison.

For transverse waves $u_i\exp(p_i z)$ define the four-input
vector $j$ by
$$
 c(j(1,2,3,4))=\det(p_1,p_2,p_3,p_4,c)
                  \det(p_i(u_k))_{i,k=1}^4 .
$$
Its momentum is the sum of the four momenta and it is transverse.
The determinant with the potential $c$ last agrees with putting $c$
first. This is the fully polarized derivative of $J$ in its potential.
For alternating currents $A,B$, write $A\circ B$ for inserting $B$
into the first input of $A$ and summing over all subsets $S$ of the
size $r$ of $B$. Order both the subset and complement increasingly.
With zero-based positions the sign is
$(-1)^{\sum_{i\in S} i-r(r-1)/2}$. The inserted wave has the summed
momentum. Equivalently substitute the sum of odd labeled vector waves
and take the coefficient of their ordered product. This accounts
for all multiplicities, including the choices of varied slot.

We solve for a six-input current $P$ by the two equations
$$
 dP=j\circ j,\qquad \operatorname{div}P=0 .
$$
Here the differential is the one in the
[one-potential current complex](../../collaboration/current_complex/README.md#order-g-obstruction-in-the-current-complex).
On the seven exponential inputs $v_i$ it is
$$
 (dP)(v_0,\ldots,v_6)=
 \sum_i(-1)^i[v_i,P(\widehat i)]
 +\sum_{i<k}(-1)^{i+k}P([v_i,v_k],\widehat i,\widehat k).
$$
The hats omit the indicated slots. The bracket polarization is
$p_k(u_i)u_k-p_i(u_k)u_i$ at momentum $p_i+p_k$.
The divergence equation contracts the output with its total momentum.

### Signs and dependence on the second-order primitive

Let $\sigma$ be the canonical sign such that the Hamiltonian
derivation of $J$ sends the vector to $\sigma j$ in the strict
one-potential computation. In the convention
$\{\mu^a,\gamma_b\}=-\delta^a_b$, with the action on the left,
$\sigma=1$. A functional with one-potential current $L$ and no
scalar sends the vector to $\sigma L$. Its bracket with $I$ has
current $dL$ because the terms on the vector are
$QL+X\cdot\partial L-(\partial X)L$. The scalar variation vanishes
when $L$ is divergence-free. By the graded Jacobi identity the
Hamiltonian derivation of $\{J,J\}/2$ is the square of that of $J$.
Its vector value is $\sigma^2 j\circ j$, so its current is
$\sigma j\circ j$. Consequently $K$ can be represented on the
specified slot by $L=-\sigma P$, with zero scalar. The mixed bracket
has current
$$
 \sigma(L\circ j+j\circ L)=-(P\circ j+j\circ P).
$$
In particular reversing the common canonical sign does not change
the last formula. The actions are even, so the two cross terms in
the half self-bracket give coefficient one at order $\lambda^3$.

These identities can be evaluated on strict fields. Both currents
preserve the divergence condition, and both scalar derivatives vanish
there. Thus density-scalar contractions vanish, and a divergence-ideal
correction to a vector derivative is a gradient annihilated by the
opposing potential derivative. Equivalently the two Hamiltonian
derivations act tangentially on the vector and density coordinates
on this restriction. This is why solving the divergence equation
alongside the current equation matters here.

To verify that the chosen current is allowed, start with any full
second-order solution from [the existence proof](../second-order/README.md).
Its one-potential restriction differs from the specified solution
by a $Q_0$ cocycle. In degree seven and exponent two this group is
zero, including scalar, translation and linear slots. Indeed
[the two diagonal calculations](../weight-two/README.md) give
current ranks $24+140=164$ and scalar rank $7$ on seven columns.
The [density homotopy](../density.md) lifts the comparison off strict
fields. Subtracting the full $Q_g$ of the resulting primitive
implements the desired change and preserves the equation at every
potential weight. Higher-weight changes do not enter our test.
The same argument for the difference of any two solutions proves
independence of the pairing. Its bracket with $J$ changes by a
boundary, since $Q_g J=0$. Other degrees and exponents miss the
test by the two grading equations. The mixed bracket is closed by
Jacobi, since $Q_gK=-\{J,J\}/2$.

## Exact construction of the six-current

Use determinants of five momenta and of four momenta with a final
test covector, times six pairings
$\prod_i p_{f(i)}(u_i)$ for a function with no fixed points. Require
at least two occurrences of each momentum. Alternate by simultaneous
relabeling, retaining each distinct signed term once and discarding
opposite-sign stabilizers. This gives 368 columns. The
[receipt](result.json) records each nonzero coefficient by its
zero-based column, the two subset masks for the determinants,
and the map $f$. The first triple is $f(0)+6f(1)+36f(2)$ and the
second is $f(3)+6f(4)+36f(5)$. The final two entries give the
number of distinct terms and the coefficient numerator with
common denominator $520$.

The [integer calculation](assembly.cpp) forms both systems on
transverse waves and supplies **independent** test columns for the
entire output spaces. The differential is relative because the
cochains are invariant and vanish on linear and constant fields.
The insertion $j\circ j$ is also relative since the inner and
outer arguments each receive at least two derivatives. Divergence
retains the same lower bound on each Taylor order. Thus the exact
output dimensions are those of relative invariant currents on
seven positive jets at total Euler degree nine, and scalars on
six positive jets at degree ten. We recompute these dimensions by
[the integer weight recursion](../../../../notes/reviews/2026-12-13-odd-current.md).

| Output | Wave tests | Invariant test columns | Rank modulo 1229 | Dimension |
|---|---:|---:|---:|---:|
| Current on seven vectors | 390 | 630 | 358 | 358 |
| Scalar on six vectors | 95 | 256 | 74 | 74 |

The auxiliary seven-vector columns are alternating products of
the same kind as above, using seven pairings. For scalars the second
determinant uses five momenta. The same input waves are used on
each side of its corresponding equation. These ranks prove
injectivity of both evaluation maps in characteristic zero,
regardless of the choice of sampled columns. There are no
assumptions about a derivative cutoff beyond the forced degrees.

The 368 trial columns give differential and divergence matrix ranks
$140$ and $71$ modulo 1229, with combined rank $147$. The
[solver](solve.py) takes the pivot rows and columns of that matrix,
solves the resulting nonsingular system over the rationals and checks
all 485 equations exactly. It finds 140 nonzero coefficients.
The independent output tests prove the polynomial equations on all
waves. The cycle tests enter only after this solution has been fixed.

## Both cycles

Use the original polarizations and weights from the
[60-term](../../collaboration/current_complex/mixed_integration/six_conserving_nodes.py)
and [77-term](../../collaboration/current_complex/mixed_integration/six_vector_nodes.py)
fixtures. The first three waves have planar momenta $s\,dx,t\,dy,a\,dx$
and polarizations $e_y,-e_x,e_y$. The third also has the marked
transverse momentum. The final one-form test is $dx$.
In each nine-input composition the determinant exponent three
requires exactly three occurrences of $dx$ among the planar
momenta, since the test supplies one lower $x$ index and there is
one upper $x$ index. It requires five occurrences of $dy$.
Thus the degrees in $s,a$ add to three and the degree in $t$
is five. The first input has at least two derivatives. It follows
that evaluating at $s=t=1$ and taking the difference $a=1$ minus
$a=0$ extracts precisely $s^2 t^5 a$. Subtracting the constant
term in the marked transverse function makes no change, since a
purely planar third argument of order one gives zero.

For each assignment compute all $\binom94=126$ placements in
$P\circ j$ and $\binom96=84$ in $j\circ P$. For the latter
apply the transpose of the outer four-current to the test
covector. The receipt includes both numerators for every assignment.
The weighted sums on the 60-term fixture are
$$
 \langle P\circ j\rangle_{\rm wave}=-128,\qquad
 \langle j\circ P\rangle_{\rm wave}=928/5 .
$$
The [planar cycle and Taylor factor](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
is $-7\cdot3!6!2!=-60480$. Hence the actual bracket pairing is
$$
 (-60480)\left[-\left(-128+\frac{928}{5}\right)\right]
 =3\,483\,648 .
$$
The [exact ratio](../../collaboration/current_complex/mixed_six_conserving.py)
of 77-term to 60-term pairings is verified on the separately evaluated
sums without rescaling either input. The cycles test a common
cohomological direction.

## Comparison with the graph

With $\hbar$ the graph expansion parameter, the two contributions
on the normalized cycle sum to
$$
 3\,483\,648\,\lambda^3-
 \frac{63g\hbar^2}{256\pi^{10}} .
$$
Thus the pairing vanishes on
$\lambda^3=g\hbar^2/(1024\pi^{10}\cdot24^3)$.
This is an equality on a relation among the parameters. It differs
from adding an ordinary integer-loop one-loop counterterm, which
was tested in the [odd-weight theorem](../weight-two/README.md).
The physical comparison requires the [normalization hypotheses](../walker/calibration.md).
The [dimension computation and lift](comparison.md) supply the
additional input needed for the local master equation at this order.

The [independent dual calculation](../../../../notes/reviews/2026-12-13-curvature-cube.md)
recovers both summands on each cycle without solving for the current.

## Replay

Use Python with python-flint and a C++17 compiler supporting signed
128-bit integers. Compile with checked signed arithmetic. The C++
calculation checks each conversion of a 128-bit orbit sum to a
64-bit matrix entry. The final rational solve and both cycle
contractions use arbitrary-precision integers.

~~~sh
g++ -O3 -std=c++17 -ftrapv assembly.cpp -o /tmp/curvature-third
python -B solve.py /tmp/curvature-third | cmp - result.json
~~~
