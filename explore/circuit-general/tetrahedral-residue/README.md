# A determinant for the irrational part of every integer tetrahedron

Take six positive integer Schwinger powers $a_e$ on the tetrahedron.
Let $q$ be an integer with $\sum a_e=3q$. Require $a_e<q$ and the
sum around each triangle strictly greater than $q$. These are precisely
the strict convergence conditions. In the
[projective convention](../../nonSP/verify/k4_periods/README.md#reduction-to-two-bubble-products)
use
$$
 I_q(a)=\int_\Delta U^{-q}\prod_e t_e^{a_e-1}\,\Omega,\qquad
 U=\sum_{T\ {\rm spanning\ tree}}\prod_{e\notin T} t_e .
$$
Here $\Delta$ has $\sum t_e=1$ and $\Omega$ eliminates the last variable
with ordinary positive measure. Write $[\zeta(3)]I_q(a)$ for the unique
coefficient of $\zeta(3)$ over the rationals, using the two-channel
theorem and Apéry's irrationality theorem.

## Coefficient theorem

Put $n=q-2$. On four vertices numbered $0,1,2,3$ put
$m_{ij}=a_{\overline{ij}}-1$, where the overline denotes the edge
joining the other two vertices. Add vertex 4, filling each new edge
so the sum at each old vertex is $2n$. The new vertex has that sum
as well by homogeneity. In particular
$m_{i4}=\sum_{e\ni i}a_e-q-1$. For a symmetric five by five matrix
$X$ of variables $x_{ij}$ above the diagonal, with zero diagonal,
$$
\boxed{\displaystyle
 [\zeta(3)]I_q(a)
 = \frac{6\prod_e(a_e-1)!}{(q-1)!(2q-3)!}
      [x^m]\left(\frac{\det X}{2}\right)^n .}                   \tag{1}
$$
Take the coefficient to be zero for any negative exponent.
Consequently a vertex with incident sum at most $q$ gives a
**rational** period. Otherwise every completed label is between
zero and $n$. In this range the first rational exceptions occur at
$q=19$. There are six orbits under permutations of the five vertices.
The distinction matters even for a single monomial with positive
integrand.

With one half-integral power the [square root at infinity](odd.md)
plays the same role for the cubic power of pi. The
[independent angular calculation](../../../notes/reviews/2026-12-13-odd-tetrahedron.md)
also proves a square symmetry and an infinite family with vanishing
cubic coefficient.

When $2q-3$ is prime the [Gaussian congruence](prime.md) rules
out all exceptional cancellations. At arbitrary $q$, the
[incident-pair criterion](incident.md) leaves exactly four classes
with some incident pair of sum at most ten, with no dimension cutoff.

### Dropping to dimension four

Use the cut at edge 01, writing the powers in order $01,02,03,12,13,23$
as $f,a,b,c,h,e$. In the [cut formula](../../five-d-cs-costello/order-six/k4/period.md#cut-and-normalization)
fix $p^2=1$. With loop vectors $k,l$, let $K_D$ integrate
$$
 (k^2)^{-a}((p-k)^2)^{-b}(l^2)^{-c}((p-l)^2)^{-h}((k-l)^2)^{-e}
$$
against $d^Dk\,d^Dl/\pi^D$. Then
$I_q=\prod_j\Gamma(a_j) K_{2q}/\Gamma(q)$.
To keep the homogeneity visible set
$$
 (u,v,w,r,s,t)=(p^2,k^2,(p-k)^2,l^2,(p-l)^2,(k-l)^2).
$$
Four times the Gram determinant of $p,k,l$ is
$$
 P=4uvr+(u+v-w)(u+r-s)(v+r-t)
       -u(v+r-t)^2-v(u+r-s)^2-r(u+v-w)^2.
$$
Equivalently this is $\det X/2$ when the old edges in lexicographic
order have variables $(u,v,r,w,s,t)$ and the four new edges are
set to one. This follows by subtracting the first row and column
from the other three old rows and columns. The old labels thus
give the cut ordering after the simultaneous reversal $i\mapsto3-i$
of the old vertices and the opposite-edge assignment.

For $D=4-2\epsilon$ the dimension change is
$$
 K_{D+2n}[1]=
 \frac{\Gamma((D-1)/2)\Gamma((D-2)/2)}
      {4^n\Gamma((D-1)/2+n)\Gamma((D-2)/2+n)}
                K_D[P^n] .                                      \tag{2}
$$
Brackets here specify a polynomial numerator. Indeed fix the two
components along $p$. For the two remaining vectors in dimension
$D-1$ use their squared lengths and inner product. Integrating
directions gives the power $(D-4)/2$ of their two by two Gram
determinant and the factor
$\pi^{-3/2}/(\Gamma((D-1)/2)\Gamma((D-2)/2))$ including the two
longitudinal measures. The determinant equals $P/4$ at $u=1$.
The prefactor in (2) is regular at zero with value $1/(2n+1)!$.

One can expand the right side before continuing. Temporarily take
$D$ real and sufficiently large compared with $n$, with all five
denominator powers near $D/4$. The two large-momentum tests for a
single loop and both together, and the local collision tests, have
strict margins growing linearly in $D$, so every shifted monomial
converges there. In particular each finite single line has power
below $D/2$, each finite three-line collision has sum below $D$,
each loop at infinity sees three powers of sum above $D/2$, and
the total exceeds $D$. Two large momenta at bounded separation see
four powers of sum above $D/2$. These same inequalities hold at
$D+2n$ before expanding. Continue in dimension and powers by the
[ordered Schwinger sectors](../../five-d-cs-costello/order-six/k4/period.md).
The integrated identity is meromorphic. Only the initial, unexpanded
left side needs to be regular in the target dimension.

### Only the unit kite contributes

Here is the pole argument for (2). For the five shifted integer
indices at $D=4-2\epsilon$ divide every integral by the common factor
$$
 F=\frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^4}
          {\Gamma(1-2\epsilon)^2}.
$$
It has value one at zero. Except for the five unit indices, all
coefficients through the finite part after division are rational,
and there are at most two pole orders.

First suppose a line has nonpositive index. Expand its polynomial
numerator. For a fixed polynomial degree take the four other
powers near $3D/10$ with $D$ sufficiently large before continuing.
One-line and triple collisions then have positive margins, as do
both ultraviolet tests, even after expanding the polynomial.
For a missing middle line integrate the two loops as
tensor bubbles. For a missing side line integrate that loop as
a bubble with external momentum $l$ or $p-l$, and then the other
loop. Dot products against the external vector can be replaced by
squared distances. For clarity, for two denominators with powers
$i,j$ and separation $Q$, use the parameter $x$ for the second
denominator and shift the variable by $xQ$. The term with $2d$
centered vector factors and $b$ factors of $xQ$ has, per metric
pairing, scalar coefficient
$$
 \frac{\Gamma(i+j-D/2-d)\Gamma(D/2+d-i+b)\Gamma(D/2+d-j)}
 {2^d\Gamma(i)\Gamma(j)\Gamma(D+2d+b-i-j)}
                  (Q^2)^{D/2+d-i-j}.                           \tag{3}
$$
This follows by the Gaussian pairing and the beta integral. Odd
centered terms vanish. The formula first applies with the other
four powers variable, and continues to their integer values.
A nonpositive integer bubble power gives zero for generic $D$
by the reciprocal gamma factor. Thus it also handles multiple
missing lines.

For a first bubble with positive integer $i,j$ the three numerator
arguments at zero have pairwise sums $j+b$, $i$ and the last
denominator argument, respectively. Two poles can only occur in
the latter pair, in which case a denominator pole cancels one.
The other bubble is either of this form or has a shifted power
$j=j_0+\epsilon$ and integer $i$. For the latter scalar bubble
take $b=d=0$. Two simultaneous poles with sum $j_0\le0$ also
lose one to the factor $1/\Gamma(j)$, and the pair with sum $i$
cannot occur for $i>0$. Three numerator poles cannot then occur.
The resulting products have poles of order at most two. Gamma
recursion gives, after removing $F$, rational functions or rational
functions times
$$
 \frac{\Gamma(1+2\epsilon)\Gamma(1-2\epsilon)^2}
      {\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)\Gamma(1-3\epsilon)}.
$$
The ratio has constant one and zero linear and quadratic terms by
the [two-bubble computation](../../nonSP/verify/k4_periods/README.md#reduction-to-two-bubble-products).
This proves the claim for the boundary.

For positive indices with at least one greater than one, exchange
the loops if necessary to make $a+b+2e>4$. In the same
[triangle recurrence](../../nonSP/verify/k4_periods/README.md#reduction-to-two-bubble-products)
the divisor $D-a-b-2e$ is regular and nonzero at zero. Every child
increases $a+b$ by one. As long as it stays positive on all lines
it has $a+b\ge3$ and $e\ge1$, so the divisor stays nonzero.
The sum $c+h+e$ decreases until a boundary is reached. This proves
the claim for all such terms.

Finally the five unit indices give $6\zeta(3)$ at $D=4$ by the
[three-spoke radial integral](../../nonSP/verify/full_ward/README.md).
To obtain them in (2) requires the exponents of $v,w,r,s,t$ to be
$a-1,b-1,c-1,h-1,e-1$. Since $P^n$ has degree $3n$, the exponent
of $u$ is then $f-1$. The determinant power has total degree $2n$
at every vertex, so restoring the four variables set to one forces
exactly the remaining labels of (1). All poles of the combined
expression cancel by convergence. Multiplication back by $F$ does
not change the finite value of that combination. This proves (1).

## Exact counts at arbitrary denominator power

Call the chart admissible when all ten completed labels lie in
$[0,n]$. The number of **labelled** admissible charts is
$$
 L(n)=\binom{n+5}5+6\binom{n+4}5+16\binom{n+3}5
                +6\binom{n+2}5+\binom{n+1}5 .                  \tag{4}
$$
Indeed the polytope for $n=1$ has dimension five, since the row
equations are independent and constant $1/2$ is strictly feasible.
At a vertex the edges strictly between zero and one have independent
incidence columns, or there would be a two-sided perturbation.
No vertex meets just one fractional edge, by the integral row sums.
Thus every nonempty component of these edges is a cycle, since the
number of edges cannot exceed the number of vertices. Even cycles
admit an alternating perturbation. Each remaining odd cycle has
all entries $1/2$. There can be only one on five vertices, which
contradicts the integral sum of all edges. So every vertex is integral.

For completeness the lattice count is polynomial of degree at most
five for $n\ge1$. Triangulate with the given vertices, for instance
by recursively coning the first vertex to the facets missing it
using the same ordering on every face. Partition into relative
interiors of the resulting simplices. In the cone on a $d$-simplex
with generators $(v,1)$, write each positive coefficient as a
nonnegative integer plus a remainder in $(0,1]$. Each lattice
point in the remainder parallelepiped, of height $1\le j\le d+1$,
contributes $\binom{n-j+d}d$ at height $n$. This is a polynomial
even at the initial positive heights where it vanishes. To get
the six required counts one may choose the first four incident
labels of sum $2n$, and the next two independent entries. The
other edge at the second vertex is forced, and the three residual
degrees determine the final triangle by half differences.
For $n=1,\ldots,6$ the counts are $12,73,284,835,2036,4347$,
also verified by the orbit calculation below. This gives (4),
valid at zero as well.

The remaining strict charts are all rational by (1). Their number is
$$
               4\left(3\binom{q+1}5+\binom q3\right).          \tag{5}
$$
Two incident sums cannot both be at most $q$, since their sum
is $3q$ plus their common edge minus its opposite. Fix the
unique low vertex. For its three incident powers $s_i$ and the
complements $c_i$ of their opposite powers in $q$, both triples
are positive compositions of the same $3\le S\le q$. The other
star inequalities say $s_i+c_i<S$. Two violations cannot coexist.
At a fixed index the count of violations is
$\sum_{u,v\ge1,\ u+v\le S-2}uv=\binom S4$ on setting
$u=S-s_i-1$, $v=S-c_i-1$. Hence the count at $S$ is
$\binom{S-1}2^2-3\binom S4=3\binom S4+\binom{S-1}2$,
which sums to (5).

## First cancellation and finite census

The [orbit computation](orbits.cpp) builds powers of the determinant
by its 22 terms. Twelve are five-cycles with sign plus and ten are
a doubled edge and a triangle with sign minus. The two orientations
account for the division by two. Keep the lexicographically largest
edge list in each orbit, with the **sum** of the coefficients over
its distinct labellings. Any representative gives the same counts
of target orbits on multiplication by all 22 terms, by permutation
symmetry. Thus one multiplies the orbit sum itself by each sign and
accumulates at the next representative. Keep every key, even with
zero coefficient or an edge above the current admissible bound.
The total coefficient sum at step $n$ must be $2^n$ by evaluation
at all ones.

Every admissible key occurs. Orient an Euler circuit in each component
of its $2n$-regular multigraph. The bipartite graph from tails to
heads is $n$-regular and hence splits into perfect matchings by Hall's
condition and induction. Each matching is a derangement on five
vertices and gives a base term above. This proves completeness even
in the presence of exact cancellations. Conversely a simple
five-cycle with all multiplicities $n$ has coefficient one for
every $n$, since no other term is supported there.

The [exact census](tetrahedron.json) covers 1,360,374 admissible
orbits, or 158,387,060 labelled charts, through $q=40$. Precisely
58 orbits have zero coefficient. All values of $q$ with any
cancellation in this range are listed below.

| $q$ | Admissible orbits | Rational orbits |
|---:|---:|---:|
|19|4,347|6|
|21|7,228|12|
|26|21,445|4|
|34|84,047|12|
|36|112,418|12|
|40|192,109|12|

For example take completed labels in lexicographic order
$(15,13,4,2,0,10,9,9,12,11)$, with the fifth vertex omitted.
The original six powers are $(10,11,1,5,14,16)$ and
$$
      I_{19}(10,11,1,5,14,16)=\frac{19}{123245693835264000}.
$$
The [independent calculation](../../../notes/reviews/2026-12-13-tetrahedral-residue.md)
uses angular Laurent coefficients through the first cancellation.
The [program](tetrahedron.py) also integrates all five charts of
each of the 58 exceptional orbits and compares all 22,380 strict
labelled integrals through $q=9$ against the coefficient theorem.
In particular it checks the entire weight-three column of the
[twistor first-current table](../twistor-completion/first/channels.py).
Of 11,768 entries there, 3,360 are rational by (5) and the other
8,408 are irrational.

Under [simultaneous complementation](complement.md) and the
permutations and inversions, the 58 exceptional orbits reduce to
seven classes with different normalized rational periods.

## Original current words on subdivisions

There is a direct polynomial test for the irrational part before
integrating the series fractions. Take a subdivision of the
tetrahedron and a homogeneous numerator $N(t)$ at denominator
power $q$. Require the strict inequalities on every nonzero
monomial, as for the
[original finite current words](../../nonSP/verify/k4_periods/README.md#schwinger-numerator-and-convergence).
Use $P$ above with the six variables in Schwinger edge order.
On each path of length $b$ replace the corresponding variable
power $x^j$ by the sum of **all** monomials of degree $j+1-b$
in the $b$ individual variables of that path, each with coefficient
one. A negative degree gives zero. Apply these six linear operations
to $P^{q-2}$ and denote the resulting polynomial by $W(t)$. Then
$$
       [\zeta(3)]\int_\Delta\frac{N(t)}{U^q}\,\Omega
       =\frac{6}{(q-1)!(2q-3)!}\,N(\partial_t)W(t).              \tag{6}
$$
Indeed for a monomial of exponents $k_e$ the effective power on
a path is $a=\sum_e(k_e+1)$. Its series factor
$\prod_e k_e!/(a-1)!$ cancels the path factorial in (1).
The extension of $P^{q-2}$ copies exactly the required coefficient
to every such monomial. Both degrees equal $3q$ minus the number
of original edges, so the derivatives give precisely the remaining
factorials and a constant result. In particular this test is valid
on the signed sum itself. It detects cancellations across different
power assignments.

Reproduce with Python, python-flint, GMP and a C++17 compiler.

~~~sh
python3 -B tetrahedron.py | cmp - tetrahedron.json
~~~
