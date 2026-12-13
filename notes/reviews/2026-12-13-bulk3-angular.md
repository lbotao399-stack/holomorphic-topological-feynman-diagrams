# Independent check of the five-loop eight-vertex reductions

The [angular construction](../../explore/circuit-general/bulk3-angular/README.md)
and the [residual construction](../../explore/circuit-general/bulk3-angular/residual.md)
give finite formulas at **every finite order** in the original currents.
The following counts refer to the gaps at the entrance to the calculation.
The original sources are balanced and supported at the four marked
vertices. The scalar statement on V8_1 below allows every convergent
integer power tuple, independently of these source restrictions.

| Route | Bare gaps | First-current gaps | Upper bound |
|---|---:|---:|---|
| V8_1 dual path | 117 | 120 | Five generators through weight seven |
| V8_2 with one star | 34 | 39 | Same |
| V8_3 with two stars | 21 | 21 | Same |
| V8_2 residual | 23 | 32 | Alternating Euler sums through weight nine |
| V8_3 residual | 17 | 17 | Same |
| V8_4 residual | 87 | 90 | Alternating Euler sums through weight ten |
| Total | 299 | 319 | |

Two different sharpness claims hold. For each prescribed positive
word length and ordered list of directions, varying the edges and the
graph among the 180 angular routes realizes the rational span of
$$
 1,\quad\zeta(3),\quad\zeta(5),\quad\zeta(3)^2,\quad\zeta(7).
$$
The same span is attained by V8_1 scalar periods at each integer
level $q\ge3$. Neither claim assumes that the five real numbers are
independent. The conclusion for the remaining 139 graphs is an upper
bound. The explicit historical tables remain partial.

## Transfers, absolute convergence and insertions

I replayed the route, transport, gluing and residual checks. The
[independent program](verify_20261213_bulk3_angular.py) traces each
whole subdivided path from one trivalent endpoint to the other on the
319 inputs. For each chosen center it checks that no source is adjacent,
no second center is adjacent and the exterior stays connected on all
remaining vertices. The six different terminal slot maps pass 3,102
tests of **squared grounded incidence minors**, one for each candidate
tree, taking complements exactly on the reciprocal maps.

Every path share is interior, and the terminal resistance on a series
path is its sum. A parallel pair with resistance $R$ has the unique
positive lifts $R/u,R/(1-u)$ for $0<u<1$. Each inverse star with
side resistances $x,y,z$ has arms $xy/P,xz/P,yz/P$, where $P=x+y+z$.
The absolute Jacobian $xyz/P^3$ is also the ratio of the products of
the old and new resistances. Thus a star preserves **absolute log
volume**. Absolute log volume is used with the already signed density.
In chord coordinates the sign of the coordinate change must instead
be included with the oriented wedge. These conventions agree in the
360 original-point checks of [transport.json](../../explore/circuit-general/bulk3-angular/transport.json).

At a stage with $m$ edges there are $m-1$ resistance directions and
$16-m$ share directions in the current determinant. The tree expansion
of the resistance columns, including the constant column, requires $m$
affinely independent indicators of tree complements. On any proper
nonempty edge set $A$ of cycle rank $h(A)$, each indicator has at
least $h(A)$ ones. Equality for all $m$ would give a second independent
affine restriction. Thus the full exponent sum on $A$ is at least
$q h(A)+1$ at level $q=16+r$, with $r$ insertions. The share columns
and every inserted current, including every repeated mark on a removed
edge, furnish tree averages with polynomial share coefficients. Their
extra indicators preserve this strict inequality. In an ordered
resistance sector a greedy tree attains all initial-segment minima at
once. Every successive ratio in log volume therefore has a strictly
positive power. Bounded polynomial shares and finitely many trees give
absolute convergence.

The lower level $q=8+r$ uses the original linear determinant plus
one extra tree denominator per mark. At each star a spurious inverse
power of $P$ cancels in the collected numerator. The higher-level
formula has no such denominator, and the tree polynomial cannot be
divisible by $P$. Indeed multiaffinity would then force every monomial
to contain precisely one side. An exterior spanning tree omits all
three. The comparison is valid before fixing the common scale, or
with one exterior edge fixed. For any proper edge set, choose the
scale exterior to that set. The least-degree part of a nonzero
collected numerator under common shrinking of the set is nonvanishing
on an open set of ratios and exterior data. Failure of the strict
inequality there would contradict absolute convergence of the whole
density. This proves the individual inequalities *after collection*,
also before a parallel beta integral. It would be invalid to integrate
uncancelled perimeter denominators by this argument.

For a direct map the target Schwinger powers are unchanged. On a
reciprocal map they are replaced by $q-\alpha_e$ in matched slots,
where $\alpha_e$ is the terminal Schwinger power. In both cases the
position powers are $q$ minus the target Schwinger powers. The position
conversion contributes the product of their gamma factors divided by
$\Gamma(q)$ exactly once. Restoration of arbitrary balanced sources
uses multilinearity of the five cycle blocks and of each insertion.
Polynomiality includes singular source frames.

## Residual graphs

The first beta integration of an edge of power $a$ leaves only
coordinate divisors and the two factors $U_1,U_0$ of the graph cut,
defined by $U=xU_1+U_0$. Its scale degree is $q-a>0$. The cut is
convergent directly by the positive beta identity. The use of
[Panzer, Theorem 1.2 and Section 4](https://arxiv.org/pdf/1305.2161)
depends on the polynomial reduction and limiting alphabet for
four-loop propagators. Merely continuing indices perturbatively near
one would not justify arbitrary positive integer powers here. The
divisor set is unchanged by higher poles and polynomial numerators.
The usual rational partial fractions and regularized primitives
therefore cost at most one weight per remaining variable, or ten in
all. The V8_4 result relies on the published reduction.

For V8_2 and V8_3 the first three resistances are the arms of one
vertex. In the [ordered replay](../../explore/circuit-general/bulk3-angular/residual.py)
the positive shifts $u,v,w$ come from polynomial identities. After
$s=1/(x+u)$ and the two corresponding substitutions, the only
denominator in the box is the $q$-th power of the sum of the three
variables. The radial exponent in log volume is at least
$2q-a-b-c>0$ by the three-loop complement inequality. The binomial
expansion is finite. Integrating powers of the shifted sum can produce
a logarithm only at exponent $-1$. Once produced it has polynomial
multipliers at each subsequent step. The three integrations together
cost at most one weight. Endpoint argument factors occur in the
third-step divisor list up to monomials. The remaining eight
integrations give the bound nine.

The compatibility calculation uses a single order on each graph as
in [Panzer, Chapter 3, Section 3.6](https://people.maths.ox.ac.uk/panzer/paper/phd.pdf),
without any intersection over incompatible reduction orders. Leading
nonzero root coefficients in the nested limits are $1$ and $-1$.
One may fix small generic phases first. The original positive tree
monomials then have real part uniformly bounded below by a positive
multiple of their magnitude, and the strict sector estimates allow
the contour rotation. Identical positive leading monomials have one
common leading phase, which can be kept off the ray. The real part
retains only even powers of $i\pi$ with the real alternating sums.
This is a statement about the alphabet and weight, with no further
reduction of alternating sums assumed.

## Original-density cubature and exact final moments

I used all four physical inputs of the
[rank calculation](../../explore/circuit-general/bulk3-angular/direct_rank.md)
and both free entries of the full [307 tensor](../../explore/circuit-general/bulk3-angular/direct_307.md).
The following tests address two different stages.

| Original index and slot | Target monomials | Plane monomials | Laurent powers tested |
|---|---:|---:|---|
| 236 bare | 4,858 | 8,819 | $-5$ to $0$ |
| 286 bare | 1,278 | 15,671 | $-7$ to $0$ |
| 288 bare | 2,087 | 13,186 | $-7$ to $0$ |
| 307 bare | 3,328 | 9,967 | $-6$ to $0$ |
| 307 slot 46 | 128,422 | 15,410 | $-6$ to $0$ |
| 307 slot 47 | 148,106 | 14,945 | $-6$ to $0$ |

**From the original graph to the terminal.** At two positive integer
terminal points I integrated the entire fibre by rational cubature
on the original 16-edge graph. I built a reverse-order tree, oriented
the cycle basis by requiring positive determinant when stacked below
the transposed grounded incidence, solved for the currents and used
the original component-major signed minor. The calculation inverts
the full paths, private triangles and parallel share, with their
absolute log-volume Jacobians. It uses no star polynomial division
or chain integration routine. The result agrees at both points with
each complete Schwinger archive, evaluated by a separate terminal
weighted incidence determinant. Two points check the implementation.
The transfer identity at arbitrary points follows from the preceding
argument.

Each input has two chains containing two interior sources apiece.
On one chain use resistance fractions $(1-m,m-n,n)$ with $0<n<m<1$.
This supplies the factor $1/((1-m)(m-n)n)$ in log volume. The
parallel share $u$ contributes $1/(u(1-u))$. To see the degree of
the transformed density, use the chord Jacobian. When $(m,n)$ varies
on any line with direction $(a,b)$, the change in the original
currents is the response to transferring
$a\lambda_{\rm first}+b\lambda_{\rm second}$ between the endpoints.
Indeed moving an interior source fraction changes the two endpoint
weights oppositely, and the direct lift along the path changes by
the same through-current on all segments. Thus all line-dependent
parts of derivative columns lie in a subspace of dimension at most
five, one fixed direction in each cycle. The derivative along the
line already occupies one such column. The determinant degree is
at most four along every line and hence at most four in both
variables together. The same argument applies on the second chain.

Changing $u$ sends a through-current around one fixed circuit between
the private and parallel sides. Its derivative and all $u$-dependent
parts of the other columns lie in the three directions on that circuit.
The determinant degree in $u$ is at most two. One extra current raises
these bounds to five on each triangle and three on the interval.
The rule uses the exact moments
$$
 \int_0^1 dm\int_0^m dn\,m^a n^b=\frac{1}{(b+1)(a+b+2)},\qquad
 \int_0^1 u^j\,du=\frac{1}{j+1}.
$$
The $21^2\cdot4=1,764$ evaluations per point suffice, including
the first currents. All nodes are interior.

**From the plane to the period.** The calibrated
[real Euler equations](../../explore/circuit-general/zigzag-angular/ladder_regulator.md)
give a different last integration from the complex boundary method.
The plane construction and the low-level scalar references are shared
inputs. I checked all 43 linear identities directly against the
unreduced calibration rows. All 37 negative Laurent coefficients
vanish and all six finite parts agree channel by channel. The
[receipt](2026-12-13-bulk3-angular.json) records the witness digests.
Each of the 288,079 target tuples passes strict convergence, with
minimum integer margin one. For this check it suffices to test both
single-edge bounds and proper connected induced subgraphs containing
cycles. Indeed filling in missing edges of a connected component
strictly decreases the margin since each added power is below $q$.
Trees are automatic, disconnected margins add, and a connected
spanning proper subgraph has positive margin by completing it to
the full graph of margin zero.

For 307 I transported each source dipole by permuting both endpoints.
The sign of the source permutation from the vertex order cancels its
fifth power from the determinant. The remaining sign is the parity on
the eight trivalent vertices times the product of all edge reversals.
Together with the individual edge orientation and the affine vertex
equations this gives 420 rows including repetitions and zero rows,
of rank 46. Every residual is zero. Fixing the bare multiplier and
slots 46, 47 gives rank 49. Slot 47 is exactly $3/8$ of the bare
answer, as required by the conductance rescaling with three directions
and five loops.

As a separate sign calculation I used Euler–Maclaurin at 64 through
the term with Bernoulli number $B_{24}$. The absolute error for each
$\zeta(s)$ is at most the magnitude of the last correction, by the
integral remainder and $|B_{24}(x)|\le |B_{24}|$ on the unit interval
from the Fourier series. The resulting rational intervals verify all
52 signs, including two exact zero dictionaries.

## Physical and scalar lower bounds

I evaluated the three determinants of the
[physical coefficient matrices](../../explore/circuit-general/bulk3-angular/direct_rank.json)
by rational elimination, using all four bare rows followed by edge
$0\to2$ of graph 307 in the prescribed first direction. The results
are
$$
 (1,1,2)\,
 \frac{706166458271248690868877346547}
 {18514572123101448867256621023495192576000000000000000}.
$$
At a prescribed position of direction $a$, the two signed incident
currents at vertex $8+a$ sum to one. Multiplication by these identities
turns each bare row and the fifth row into a signed sum of words with
precisely the required list of directions. This proves the stated
physical sharpness for the union of the routes.

For the separate V8_1 scalar claim, I integrated rows $0,1,2,3,13$
of the [level-three table](../../explore/circuit-general/fiveloop/tables/V8_1_q3.json)
on the six-vertex reciprocal path with hubs 2 and 3. The position
powers are the original Schwinger powers. The five rows agree
exactly, and the determinant in the column order at the start is
$-245/1024$. For a spanning tree $\tau$ write $b_\tau$ for the
indicator of its complement. Multiplying numerator and denominator
by the tree polynomial gives
$$
 I_q(\alpha)=\sum_\tau I_{q+1}(\alpha+b_\tau).
$$
Every summand is bounded by the original positive integrand. This
proves the scalar lower bound at every higher level. Twelve positive
powers must sum to $5q$, excluding smaller integer levels. The
[sequential upper bound](../../explore/circuit-general/zigzag-angular/dual.md)
supplies the other inclusion.

## Replay

From the repository root, with NetworkX and python-flint, run

~~~sh
python -B notes/reviews/verify_20261213_bulk3_angular.py \
  | cmp - notes/reviews/2026-12-13-bulk3-angular.json
~~~

The default rebuilds the scalar and plane inputs. The optional
--cache directory can contain regenerated scalar and plane files.
The verifier checks them against the integration hashes. The --quick
option omits the real Euler integration and gives a shorter report.

## Assessment

I support a **single A2 increment of 1/8**, from 4.625 to 4.75,
for the finite all-order reduction of the remaining supported-source
bulk3 graphs and the sharp physical span on the 180 angular routes
together. The 139 residual cases have the weaker alternating-sum
bound, and most individual bare values and first-current tensors
still lack expansions. The first-current reconstruction here is
complete only for graph 307. The four original controls, the V8_1
scalar lower bound, previously credited seven-vertex results and the
independent checks carry no separate increment. This assessment
concerns the mathematical result at the stated source support.
