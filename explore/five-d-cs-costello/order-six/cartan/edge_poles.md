# Separate edge insertions on the fourteen six-loop cores

For each of the 1,143 placements in the [folded expansion](fold.md),
the velocity contributions can be separated on the fifteen edges.
After clearing the known determinant denominator and the marked
lengths, the contribution of an insertion on edge $e$ is **$T_e$
times a homogeneous polynomial of degree 26, of degree at most
four in every variable**. Every monomial after restoring the length
factors is absolutely integrable on its own. This works for arbitrary
constant velocities on the edges, before adding any other insertion,
placement or rank power.

## The polynomial with the insertion length removed

Use the original scalar and measure conventions of the
[core integral](core.md#the-scalar-densities), including the repeated
length factors on [ordered pairs](fold.md#six-loops-with-ordered-marks).
Let $m_i$ be the number of marks on edge $i$. Let $M$ be the
cycle metric with columns $c_i$ of the cycle matrix, and
$U=\det M$. Write $w_e$ for the constant two-vector from
[removing the velocity jumps](velocity.md). For one placement
with signed scalar denominator $D$ write the density after position
integration, apart from the common radial measure and $1/(6\pi^3)$, as
$$
 \frac{\prod_i T_i^{m_i}}{D U^{15/2}}\sum_e T_e Q_e(w_e;T).
                                                               \tag{1}
$$
Thus $Q_e$ is linear in $w_e$. It uses the same signed prescription
as the physical row with just this one constant edge velocity, with
the additional factor $T_e$ taken outside.

In the holomorphic determinant with the two cycle metric factors
cleared, use the insertion column $c_e\otimes w_e$. Each mandatory
position column contributes $T_i c_i\otimes p$, up to the orientation
sign, where $p$ is a routing jump. Pull the $T_i$ factors out as
in (1). The other eight holomorphic columns have the form
$c_i\otimes Y_i$ with $Y_i$ the two averaged edge currents.
The six curvature differentials use only total lengths.

Take the radial section by omitting the differential of any
one edge $s$. This divides the resulting scalar by $T_s$.
The insertion with $T_e$ removed preserves horizontality since
the remaining holomorphic differential kills simultaneous scaling,
as does the curvature. The [pole proof](poles.md#a-local-bound-valid-at-every-even-loop-number)
therefore applies without modification to any such constant insertion.
In particular its clearing of the two holomorphic metric factors
and five further determinant powers uses only that the multiplied
insertion column is polynomial. The pulled-out position factors
are also harmless. Before cancellation $Q_e$ has possible
denominators only $U$ and $T_s$ by the displayed columns, so the
pulled-out factors are unnecessary for the pole argument. Varying
$s$ removes the section divisor. Thus $Q_e$ is polynomial at
every fixed set of fractions. Position integration preserves this.

The cleared expression contains $U^5/T_s$ and three pairings
$c_i^t M^{-1}c_j$ per summand. Indeed the six selected curvature
edges $K$ contribute the determinant of their six columns times
a signed sum of the fifteen products given by pairing them up.
To see this expand the Pfaffian of
$-dM\,M^{-1}\wedge dM/2$ with
$dM=\sum_i c_ic_i^t dT_i$. Each ordered list of six distinct
columns enters antisymmetrically in the cycle indices, giving
the determinant. For fixed unordered pairs the two orders inside
each pair and all orders of the three pairs give the same sign
after wedging the differentials. These multiplicities cancel the
Pfaffian averaging factor. Thus each pairing occurs with absolute
coefficient $1/8$ times the determinant, and $K$ must be a cotree.
Homogeneity gives $5\cdot6-1-3=26$.

## A degree bound for every subset

For a nonempty proper subset $S$ of the edges let $s_0=|S|$ and
$r(S)$ be the rank of its cycle columns. Put
$$
 \begin{aligned}
 d &= \sum_{i\in S}m_i+\mathbf 1_{e\in S},\\
 k &= \max\{6-r(E\setminus S),\ s_0-1+d-2r(S)\},\\
 b(S,d)&=\min\{4s_0,\ 5r(S)-1-\lceil k/2\rceil\}.
 \end{aligned}
$$
Here $E$ is the entire edge set. Then
$$
                     \deg_S Q_e\le b(S,d).                     \tag{2}
$$
Use the degree in the indicated variables together.

**Proof.** Omit a length differential in $S$, and multiply all
lengths in $S$ by a real number $L\ge1$. The determinant is a
cotree sum, of degree $r(S)$ in these variables by extending an
independent subset to a basis. Every averaged current is bounded
in magnitude by one in each component by the unit-current cut
argument of [the five-loop reconstruction](lift.md#recovering-the-polynomial-numerator).
A pairing with either edge in $S$ has a bound by a constant divided
by $L$. Indeed in the decomposition into the span of $c_i$ for
$i\in S$ and its orthogonal complement, only the first diagonal
block of $M$ grows, with positive definite linear part there.
The complementary principal block is fixed positive definite
when present. Taking its Schur complement gives the asserted
bound on the first block row of the inverse. All pairings stay
bounded.

Let $k'=|K\cap S|$. A curvature basis forces
$k'\ge6-r(E\setminus S)$. The holomorphic determinant has
$s_0-1-k'+d$ columns in the tensor product of the $S$ span with
the two-dimensional momentum space. This number cannot exceed
$2r(S)$ in a nonzero term. Thus $k'\ge k$, and at least
$\lceil k/2\rceil$ of the pairings in every term gain one
inverse power of $L$. With $U^5/T_s$ this proves the second
bound in (2). The singleton version gives individual degree at
most four, hence the other bound. Positive length parameters can
be chosen arbitrarily, so these growth bounds are polynomial
degree bounds.

## Separate convergence

In a monomial with exponents $n_i$ in $Q_e$ the logarithmic
powers after restoring (1) are
$\alpha_i=n_i+m_i+1+\mathbf 1_{i=e}$. Their sum is 45.
The [exact replay](edge_poles.py) checks
$$
       15r(S)-2(b(S,d)+s_0+d)\ge1                              \tag{3}
$$
for every edge choice in every placement and every nonempty
proper subset. This proves absolute integrability by the
[ordered gap calculation](cube_sector.md#sector-gaps), now
with fifteen edges and six-edge cotrees. In fact a monomial
times $\exp(\delta(\max_i\log T_i-\min_i\log T_i))$ remains
integrable for every real $\delta<1/2$.

For (3) use $r(S)=s_0+1-c(E\setminus S)$, counting components
including isolated vertices. The [receipt](edge_poles.json)
accounts for $1143\cdot15\cdot32766=561773070$ tests. For
each subset, each placement with $p$ marks in it contributes
$15-s_0$ tests at $d=p$ and $s_0$ at $d=p+1$. Even allowing
arbitrary $d=0,1,2,3$ gives a positive gap. The only exceptions
if one allows $d=4$ have $(s_0,r(S))$ equal to $(1,1),(3,2)$
or $(9,4)$, in the order counted in the receipt. None has
all three marks in a placement from this stream.

## Integer grid bounds

For one standard basis vector in $w_e$ the [position degree
argument](velocity.md#short-position-rules) gives degree at
most five per marked edge and at most eight overall. Taking
the least common multiple of all allowed position moment
denominators gives $d_0=21600$ on distinct marks and
$d_0=151200$ on ordered pairs. For a triple of powers $i,j,k$
these denominators are $(i+1)(j+1)(k+1)$ and
$(i+j+2)(j+1)(k+1)$ respectively, with $i+j\le5$
in the ordered case. The Pfaffian denominator is eight.
All other pre-cancellation denominators are powers of the
primitive determinant and section polynomials. Gauss's lemma
then yields
$$
                         8d_0 Q_e\in\mathbb Z[T].
$$

On the grid $1,\ldots,5$ of the fourteen free lengths, with the
remaining length one, the number of cotrees $\tau$ is at most
2000. The pairings have magnitude at most one by the Gram bound
and the holomorphic determinant has magnitude at most $12^6$
by the column norm bound. The position domains have volume at
most one. Thus the absolute value of the cleared polynomial is
bounded by
$$
         d_0 (\tau\cdot5^6)^5\,\tau\cdot15\cdot12^6 < 2^{179}.
$$
This is a reconstruction bound. It does not assume that the
large tensor grids have been evaluated.
