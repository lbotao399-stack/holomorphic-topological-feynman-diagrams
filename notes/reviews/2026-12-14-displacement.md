# Check of the initialized graph system and all displacement orders

[Initial system](../../explore/circuit-general/rational-pole-closure/initial.md) ·
[Integer heights and constants](../../explore/circuit-general/rational-pole-closure/seeds.md) ·
[Displacement recurrence](../../explore/circuit-general/rational-pole-closure/displacement.md)

The three arguments give a finite evaluation with explicit initial data,
for each fixed admissible graph and rational congruence class. In
particular they handle an entire line of displacements, including all
Taylor orders. The connection from the initial point to unit weights
can still contain new periods. The arguments do not identify a multiple
zeta alphabet for that connection.

## Initial system

I checked the valuation and constant-term arguments including the
following points where degeneracy can affect the answer.

1. For a power vector $x$ written in an assigned simplex, the perturbation
   into that simplex makes all coordinates positive. A zero coordinate
   requires a strictly positive perturbing component. Therefore a point
   at coordinate one with this component positive can be lowered to zero,
   and all other decreases require a coordinate greater than one. The
   lowered point keeps its simplex and stays interior. The columns have
   first coordinate one, so each step removes exactly one unit of pole.
   The finite count of half-open representatives is the index of the
   column lattice, including at nonintegral translates.
2. Put $y=x-u_i$ and use a dual row taking value one on $u_i$ and zero
   on the other columns of the assigned simplex. The coefficient of
   the unknown at $x$ is one after dividing by the pole of $y$.
   If $h(y+u_j)=h(y)+w_j$, both inequalities
   $L(y)\le h(y)$ and $L(u_j)\le w_j$ for the new active form must be
   equalities. When $j$ is outside the old simplex this is a different
   active form at $y$, with strictly smaller slope on the perturbing
   direction. Ties between slopes of unrelated cells do not obstruct
   inversion. This proves triangularity at zero and regularity of the
   lowering rows there. Subtracting the row for the old supporting
   form in the logarithmic derivative cancels the diagonal exactly.
3. The perturbed column series (5) can be checked without expanding the
   integrand globally. The terms from inside a simplex give the vector
   $X+\sum_j k_j u_j$ by gamma recurrence. For outside columns,
   shifting one index upward supplies $-k_j u_j$ without changing the
   congruence condition. The weighted row then has multiplier
   $L_M(X)-\sum_j k_j(w_j-L_M(u_j))$, the negative logarithmic
   derivative. The convergence estimate is uniform on a small
   perturbation circle because the rational shifts have bounded
   denominator and each perturbing component is nonzero. For the gamma
   growth, sum the positive integer factorial arguments and compare
   with the sum of the absolute negative arguments plus $\sum_j k_j$.
   Their difference is bounded by the number of coordinates up to a
   constant for the finite input list. The factorial quotient is thus
   bounded by a polynomial times a multinomial exponential.
4. For the positive perturbation, scaling the assigned simplex variables
   by the active monomials in the extra gamma integral gives the positive
   limit $\prod_i\Gamma((M^{-1}X)_i)/(|\det M|\Gamma(Q))$.
   Only one perturbed series column survives on each box row, and the
   congruence classes run exactly once in the box. Hence the fundamental
   matrix has a nonsingular limiting diagonal after permutation, and
   comparison fixes every coefficient to one. At fixed sufficiently
   small positive parameter the original integral is analytic across
   zero perturbation by strict exponential decay. Uniform convergence
   on the circle now permits the constant Laurent extraction. At exponent
   zero only active simplices with all outside indices zero survive.
   Keeping log degree zero gives precisely (3). The recurrence at
   positive power $k$ has inverse
   $\sum_{j\ge0}(A_0-\partial_l)^j/k^{j+1}$, finite on bounded log
   degree. The sector keeping the real part of every denominator term
   positive supplies continuation even past apparent rational poles.
5. At zero the support of the optimum cannot shrink under a lowering
   row. The only such removal would have a zero coefficient. A
   derivative row strictly increases the support size on every retained
   term. For the matching lower bound, fix the positive support $B$.
   The face of dual optimizers is compact by interiority, and making
   the unused equalities of one active simplex strict gives relative
   dimension $E-\operatorname{rank}B$. Scaling just these orthogonal
   directions by $-\log z$ leaves a limiting indicator on the face.
   The maximum linear growth there in any unit direction is positive
   uniformly by compactness. The part outside a ball of radius
   $C(1+|v|)$ is then bounded by a double exponential, for $v$ in the
   span of $B$. The tangential gamma densities have all polynomial
   moments in $v$. On this span the change to $B^{\mathsf T}v$ has
   Jacobian $\sqrt{\det(B^{\mathsf T}B)}$, giving the positive
   coefficient (8). This proves the exact nilpotence index, including
   at coincident optimal faces.

## Unimodular heights and seed weights

The elementary construction for cotrees works in the original lattice.
For a noncommon tree edge the second tree provides a path crossing the
first cut, and swapping a crossing edge preserves both trees. A segment
differing by more than one swap therefore cannot be a polytope edge.
Taking complements gives the same exchange directions. The directions of
a face impose exactly the zero-sum conditions on their connected blocks.

On the two slices at each step a common direction would be a circulation
of the bipartite graph of blocks. A nonzero circulation requires a cycle,
including the two-edge case. Alternating unit weights on that cycle have
nonzero pairing with the dyadic lifting because the highest power exceeds
the sum of the smaller powers. This contradicts the shared affine support.
The two direction spaces are therefore independent. Joining spanning
forests of their coordinate differences still gives a forest. These
columns are saturated by integer leaf elimination, and a joining column
has omitted-slice coordinate one. This proves saturation of the join.
The next split restricts to faces of the original slices, with all
fixed earlier coordinates supplying at most an affine function.
The stated integer base exceeds twice the determinant coefficient
bound plus one. Its leading nonzero digit determines every support
test, including tests restricted to independent coordinates in faces.
Restoring the deleted coordinate by the fixed total preserves the
affine lattice.

For an integral box all positive coordinates in any active simplex are
one, by uniqueness of the optimum. At least two are positive because
a single column lies on the boundary. Hence the pole order of the
gamma product is at most $E-2$. For a strict half pole with integral
full powers the half columns occur an odd number of times and their
indicator sum is even on every edge. One half column is impossible.
Three cover exactly $3n/2$ distinct edges when $n$ is the loop number.
Interior powers need all edges, hence at $E>3n/2$ there must be a fourth
positive coordinate if there are only three halves. These counts give
weight at most $E-k$ after extracting $\pi^{(r-1)/2}$ for $k$ positive
and $r$ half coordinates. Gamma recurrence adds rational coefficients,
duplication adds $\log 2$, and the Euler constant cancels by the sum
of coordinates. The log coefficients at power zero are obtained by
the same Laurent calculation, and the rational recurrence preserves
these bounds. In particular $E=15,n=6$ allows weight through eleven
and nilpotence index at most twelve.

## Displacements and the direct-edge test

The current exponential has the stated minus sign from the
[reduced kernel](../../code/htk/CONVENTIONS.md#2-reduced-kernel).
The tree formula makes its exponent a convex combination of the
tree exponents on positive resistances. The exponential remainder
therefore integrates against the absolute bounds for the collected
monomials. At one real direction the determinant, the $nH$ holomorphic
current slots and the $n/2$ inverse metrics give pole
$H+1/2+nH+n/2$. Their numerators have integral powers. Positive
extra current orders shift by cotree columns, preserving the same
translate and interiority. The real Fourier assertion here uses the
local-limit estimates. It does not set the exponential of real
momenta to one at finite cutoff.

For the factorial-weighted kernel the deformation by $1-sb_j$
preserves rational lowering over the joint field since every needed
finite matrix specializes at $s=0$ to an invertible matrix over the
height parameter. Thus the first $V+1$ Euler rows including the
zeroth have a dependence. Clearing its denominators and dividing out
the maximal common factor of $z-1$ before specialization is legitimate
because the row integrals themselves are analytic at $(s,z)=(0,1)$.
After cancellation of a common power of $s$ the coefficient of the
lowest shift is a nonzero polynomial of degree at most $V$. At most
$V$ nonnegative integer indices can require initial data, at arbitrary
locations. For the ordinary equation the coefficient at order $m$ from
shift $k$ has the extra multiplier
\[
 \prod_{i=1}^{B-k}(m-k+q-i)
       =\frac{\Gamma(m-k+q)}{\Gamma(m+q-B)} .
\]
The product itself applies at gamma poles. Thus the displayed ordinary
equation and the initial-data recurrence are compatible.

For the two-loop split $H+1,H+1,1$, move the two final long edges last.
There are $H+2$ inversions. The cycle sign raised to $H+1$ is positive,
the fractions contribute $(-1)^H$, and the interleaved holomorphic
blocks give $(-1)^{H(H-1)/2}$. At direct resistance one, integrating
the two long totals independently of their simplex fractions gives
\[
 \begin{aligned}
 \int_0^\infty\!\!\int_0^\infty
       \frac{x^H y^H\,dx\,dy}{(xy+x+y)^{H+3/2}}
 &=\mathrm B(H+1,1/2)\,\mathrm B(H+1/2,1/2)\\
 &=\frac{2\pi}{2H+1}.
 \end{aligned}
\]
Including the real contraction and both simplex volumes gives
$(-1)^{H(H+1)/2}\pi\det A\det B/((2H+1)(H!)^2)$.
Inverting the totals gives the direct conductance fraction a density
$(H+1/2)w^{H-1/2}$. Its $m$th moment is $(2H+1)/(2H+2m+1)$.
The two simplex moments give exactly the two divided differences
in (6), since the divided difference at $H+1$ nodes of the
$(H+j)$th power is their complete homogeneous polynomial of degree
$j$. Multiplying by $(H+3/2)_m$ instead replaces the denominator
factor by $(H+1/2)_m$, as used in (7).

For generic distinct nonzero sums $d_{ij}$ the monodromy at each
$-1/d_{ij}$ isolates one shifted half-power, proving order $(H+1)^2$
for the weighted equation. For the ordinary kernel the inhomogeneous
Euler derivative isolates all exponentials by the Vandermonde
matrix. The one remaining generator cannot be a rational combination
of them. A coefficient in such a relation would satisfy
$(2s\partial_s-2H+1-2sd_{ij})R=\mathrm{const}\ne0$.
At a nonzero finite pole the derivative dominates. At zero the local
exponent $H-1/2$ excludes any pole. No polynomial has the required
highest term. This gives order $(H+1)^2+1$ and verifies the stated
genericity requirement.

## Exact controls

I replayed all three commands from the rational-pole-closure directory.
The first two compare the archived computations with their full output.
The third is the separate lower-face, dual area and Laurent check
[recorded here](2026-12-14-initial.md).

~~~sh
python3 -B initial.py | cmp - initial.json
python3 -B displacement.py | cmp - displacement.json
python3 -B ../../../notes/reviews/2026-12-14-initial.py | cmp - ../../../notes/reviews/2026-12-14-initial.json
~~~

The two tetrahedron triangulations have volumes $30+2\cdot6=42$ and
$42\cdot1=42$. The first gives ranks $19,8,1,0$ of the positive powers
through the fourth of the residue matrix, with 1,764 multiplication
and logarithmic derivative checks and 294 differential rows. The
second uses the explicit dyadic heights. At $H=1,\ldots,8$ the direct
split checks three current and density samples each, 728 coefficient
identities for each of the two normalizations and 516 differential
coefficients. All comparisons were exact.
