# A loop-uniform bound from a Gaussian section

Consider the original zero-topological-source geometric kernel with
one topological direction, $H$ holomorphic directions, even loop
number $L>0$, and $(H+1)L+1$ edges. Use the
[cycle convention](../../../../code/htk/CONVENTIONS.md) with
$-1/2$ in each Gaussian pair, before any heat or colour factor.
Assume the graph is connected and bridgeless. For real balanced
sources $\lambda_v^a$ define
$$
 m_a=\sum_v\max(\lambda_v^a,0).
$$
Then at zero displacement the integral of the **absolute density**
is bounded by
$$
 \boxed{\displaystyle
 \pi^{L/2}\prod_{a=1}^{H} m_a^L .}
$$
In particular this bounds the absolute value of the kernel.
For a word of edge currents multiply the bound by an extra $m_a$
for each letter in direction $a$. A determinant-one linear change
of the source coordinates leaves the absolute bare density invariant,
so the bare estimate can use any such frame.

## The current volume

Use a fundamental cycle basis $C$ with rows indexed by cycles.
Choose the signs on the chords so their current coordinates
$\ell^a\in\mathbb R^L$ determine the full flows $y^a$ by a fixed
affine map with linear part $C^{\mathsf T}$. For positive resistances
$t$, put $M=C\operatorname{diag}(t)C^{\mathsf T}$ and $U=\det M$.
Each flow is uniquely determined by source conservation and
$C\operatorname{diag}(t)y^a=0$. The latter means that the voltage
drops are potential differences.

If $m_a=0$, all currents in that component vanish and the claim
follows. Otherwise every edge satisfies $|y_e^a|<m_a$. For a nonzero
flow on the edge take a level strictly between the endpoint
potentials and unequal to every vertex potential. Every edge across
the resulting cut has positive flow from higher to lower potential.
There are at least two such edges, since there are no bridges.
Their sum is at most $m_a$ by conservation.

The attainable chord vectors in this component inject into
$\mathbb R^L/m_a\mathbb Z^L$. Indeed if two differ by $m_a$
times a nonzero integer vector, their flows differ by $m_a$
times a nonzero integral circulation. Orient its support by its
sign. The first flow is strictly positive on every oriented edge
of that support by the preceding strict inequality for the second.
The circulation contains a directed cycle. A flow strictly decreasing
a potential on every edge of that cycle is impossible.
Consequently attainable chord volume is at most $m_a^L$, by
translating its pieces into a single fundamental cube.
The joint image lies in the product of these sets. The sets are
measurable, for instance by exhausting the positive chart by compact
sets and taking their continuous images.

## A signed determinant as a zero count

Fix the final resistance to one. Differentiating the voltage equations
gives
$$
 d\ell^a=-M^{-1}C\operatorname{diag}(y^a)\,dt .
$$
Thus the $HL$ chord differentials account for all holomorphic factors
including $U^{-H}$. With $\Omega=dM\,M^{-1}\wedge dM$, the remaining
form is $\operatorname{Pf}(-\Omega/2)/\sqrt U$ up to orientation.

Introduce an independent standard real Gaussian $f$ on the edges.
Use the random section
$$
 W(t,f)=C\operatorname{diag}(\sqrt t)f .
$$
Its covariance is $M$. Given $W=0$ the covariance of $f$ is
$I-\operatorname{diag}(\sqrt t) C^{\mathsf T}M^{-1}
 C\operatorname{diag}(\sqrt t)$, by elementary Gaussian elimination.
At fixed $f$, $dW_i=\tfrac12\sum_e C_{ie}f_e\,dt_e/\sqrt{t_e}$.
The diagonal covariance term drops from the wedge, giving
$$
 \mathbb E[dW_i\wedge dW_j\mid W=0]=-\Omega_{ij}/4 .
$$
Wick expansion pairs the $L$ one-forms, with the permutation sign
from their wedge. Multiplying by the density of $W$ at zero gives
$$
 (2\pi)^{-L/2} U^{-1/2}\operatorname{Pf}(-\Omega/4)
  =(4\pi)^{-L/2}U^{-1/2}\operatorname{Pf}(-\Omega/2).
$$

Wedge with the chord differentials and take absolute values after
the conditional expectation. By the triangle inequality the original
absolute integral divided by $(4\pi)^{L/2}$ is bounded by the
integral over chord values of the expected number of **regular**
positive solutions to the prescribed chord equations and $W=0$.
Here regular means that the derivative in the free $t$ variables
of the combined chord and $W$ map is invertible.

To see this count directly, solve $W=0$ for the $L$ Gaussian
coordinates on the chords, $f_P$, in terms of $t$ and the other
coordinates $f_F$. The matrix $\partial_{f_P}W$ is invertible
everywhere on the positive chart. Disintegrating the Gaussian
density at $W=0$ introduces the factor
$|\det\partial_{f_P}W|^{-1}$ in $df_F$. The absolute Jacobian
of the square map
$$
 (t,f_F)\longmapsto
 \big((\ell^a)_a,f_P(t,f_F),f_F\big)
$$
is precisely the absolute combined chord and $W$ determinant in $t$
times this factor, by implicit differentiation. Its singular set
contributes zero to the Jacobian integral. Cover the regular locus
by countably many open sets of local invertibility and make them
disjoint by taking the first occurrence. Ordinary change of variables
on each gives the claimed regular multiplicity, with the original
Gaussian density in $f$. All integrations in this bound are of
nonnegative functions.

## Counting positive roots

At fixed chord values the currents $y^a$ are fixed. Set
$x_e=\sqrt{t_e}$, with the last $x_e=1$. The equations are now
$$
 C\operatorname{diag}(x^2)y^a=0\quad(1\le a\le H),\qquad
 C\operatorname{diag}(f)x=0.
$$
At a solution the first derivatives of the voltage equations
are the chord derivatives multiplied by invertible blocks $-M$.
The square-root substitution also has invertible derivative at
positive points. There are $HL$ quadrics and $L$ linear equations.

For completeness the number of distinct regular real roots is at
most $2^{HL}$ even if other solutions form positive-dimensional
sets. The linear equations have full rank if there is a regular
root, so eliminate $L$ coordinates. For $d=HL$ remaining variables
deform the $d$ quadratic polynomials by linear interpolation to
$x_1^2,\ldots,x_d^2$. At parameter one their top homogeneous
parts times monomials of degree $j-2$ span all degree-$j$ monomials
except the squarefree ones. Adjoin those squarefree monomials.
For $2\le j\le d+1$ the combined matrices thus have full row span
in the degree-$j$ space except at finitely many parameters by
nonzero minors. Away from these exceptions the affine quotient
is spanned by squarefree monomials, by lowering degree successively
and using the degree-$d+1$ reductions in all higher degrees.
Its dimension is at most $2^d$. Evaluation at any finite set of
distinct real roots is surjective onto their coordinate values by
polynomial interpolation, so that set has size at most $2^d$.
Any finite set of regular roots of the original system persists
under sufficiently small real perturbations by the implicit
function theorem. This proves the assertion at parameter zero.

Average over the $2^{(H+1)L}$ sign choices for all Gaussian
coordinates except the final one. The Gaussian law is unchanged.
For a fixed $f$, the positive roots of the sign-changed systems
correspond to disjoint orthants of regular real roots of the
original system by the same sign changes on $x$. Their total is
at most $2^{HL}$, so the expected positive count is at most
$2^{-L}$. Multiplication by $(4\pi)^{L/2}$ and the chord volume
proves the bound.

## The sixth-order detector

The four sources in the [order-six calculation](../k4/original.py)
are $(1,0),(0,1),(1,1),(-2,-2)$. Subtract the second component
from the first, keeping the second component. This determinant-one
change gives masses 1 and 2. With $L=6$ each absolute geometric
integral is at most $64\pi^3$. This is exactly one unit after the
six-loop heat normalization and the determining divisor.
The bridgeless condition follows from the [tight original census](../census/README.md#completeness-of-the-original-graph-domain).
