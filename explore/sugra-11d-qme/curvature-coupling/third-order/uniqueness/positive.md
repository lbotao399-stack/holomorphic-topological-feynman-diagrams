# A positive-jet filtration of the weight-fifteen obstruction

The [decomposable orbit calculation](orbit.md) computes the endpoint
quotients below and reduces the obstruction to two bracket ranks.

Use [the relative and absolute comparison](README.md) at unit
cubic coupling. The group at issue is the ordinary degree-fifteen
cohomology of the formal field-strength Lie superalgebra
\(E(5|10)\) at principal weight fifteen. It contains the
[eleven-dimensional graph class](../../../collaboration/current_complex/README.md#nonzero-absolute-arity-fifteen-projection).
We reduce the upper bound from \(36\,774\) to
\(29\,094\). In particular the last possible number of positive
letters, twelve, contributes at most 51. This is a bound on the
**whole** obstruction group. The calibrated cubic correction
and the two-loop graph could still differ in directions invisible
to the measured cycle.

## Reverse the order of the two Koszul calculations

From [relative degree twelve](relative12/README.md) and the
[punctured comparison](README.md#comparing-absolute-and-relative-complexes-at-the-origin),
the requested group is the relative cohomology in degree five of
the all-negative Laurent row. The shift by ten accounts for the
constant two-form coordinates. Recall its letters.

* \(s\) counts the exterior translation variables, the constant
  vector fields, with \(0\le s\le5\). The trace-zero linear
  vector variables are omitted and all tensors are invariant
  under \(SL_5\).
* \(m\) counts positive letters, namely divergence-free vector
  jets \(X_j\) of order \(j\ge2\) and closed two-form jets \(F_j\)
  of order \(j\ge1\). Their costs are \(2j-2\) and \(2j-1\).
  They occur in exterior and symmetric powers respectively.
* \(b\ge0\) indicates total Laurent degree \(-10-b\) in the ten
  coordinates of the constant two-form \(f\). Its coefficient
  space is dual to degree-\(b\) polynomials in \(f\).
  Multiplication by a coordinate acts by transpose, sending
  \(b\) to \(b-1\). This is the **full** symmetric power before
  passing to the decomposable cone.

The ordinary row degree and positive cost are therefore
\[
       q=m+s-10-b,\qquad
       \sum\text{costs}=5+2s-b .                              \tag{1}
\]
Filter by at least \(m\) positive letters. This is a finite
filtration since each letter costs at least one. To check it,
expand the relative differential \(Q\) by the two fields
entering each bracket. The three parts leaving \(m\) unchanged
are

1. translation transport on positive letters, raising \(s\)
   by one,
2. action by \(f\) between positive letters, preserving \(s\),
3. replacement of a translation by the vector dual to
   \(f\wedge f/2\), lowering \(s\) by one.

The action on Laurent coefficients from transport of \(f\) uses a
translation and \(F_1\) and thus raises \(m\). Similarly a bracket
of two positive letters raises \(m\) in the cochain differential.
This last distinction matters when comparing **different**
numbers of positive letters.

Within the fixed-\(m\) complex use the filtration by at most \(b\).
The three terms lower \(b\) by zero, one and two respectively.
Thus the leading differential is the cochain Koszul differential
for translations. Polarize the positive letters. The momentum
module for an \(X\) slot is the vector coefficient modulo its
momentum line, truncated to orders at least two. The module for
an \(F\) slot consists of potential coefficients annihilating its
momentum, also truncated to orders at least two, since the field
strength already consumes one momentum. Each of these modules
contributes at least one to the total-momentum depth bound, capped
at five. Indeed in the [momentum lemma](README.md#a-momentum-vanishing-lemma)
the untruncated bounds are four and two, and both truncations
have finite-length quotient. The long exact sequence applied to
the last slot gives the increment at least one. Graded slot
symmetry and linear invariants are exact in these finite pieces.

For \(q=4,5,6\), (1) forces \(m\ge9\), so only \(s=5\)
survives this Koszul differential. It gives the quotient of
the symbol by total momentum. Within fixed \(m\), taking the
five-translation coefficient modulo total derivatives is a chain
map to this quotient with just the second differential above.
Indeed the only other source into \(s=5\) is a total derivative.
It is an isomorphism on cohomology by the bounded \(b\) filtration.
In particular the differential on this quotient squares to zero.
We do not need a chain map from the entire Laurent complex at once.

Let \(C_{m,b}\) denote these balanced invariant symbols with
\(m\) slots, cost \(15-b\), and the indicated Laurent coefficient.
The map
\[
                  C_{m,b}\longrightarrow C_{m,b-1}            \tag{2}
\]
is the constant two-form action followed by lowering the symmetric
degree. For the vector argument the action makes a form by
\(\mathcal L_X f\), and for the form argument it makes a vector
by the volume dual of \(f\wedge F\). All slots retain their
minimum orders. The resulting cohomology gives the first page
of the \(m\) filtration. Thus in degree five we need only
\[
        m=10+b,\qquad m\le15-b,\qquad b=0,1,2 .
\]
No vanishing assumption on later differentials is required for
our upper bound.

## Dimensions before applying (2)

The relevant dimensions, grouped by the number of two-forms, are

| \(m\) | \(b\) | Five | Seven | Eight | Nine | Ten | Eleven | Total |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0 | 2,999 | 7,745 | 0 | 2,063 | 0 | 0 | 12,807 |
| 11 | 1 | 0 | 0 | 11,243 | 0 | 4,993 | 0 | 16,236 |
| 12 | 2 | 0 | 0 | 0 | 0 | 0 | 2,338 | 2,338 |

The [character calculation](positive.py) also records every term
of the balanced row for \(8\le m\le15\). At fixed \(m,b\) and
form count \(w\), use the alternating sum of the six \(s\) spaces,
with positive sign at \(s=5\), by the proven Koszul exactness.
For each \(s\) take every partition of \(5+2s-b\) into \(m\)
positive costs. In the torus convention of the [character table](README.md#how-to-verify-the-character-table),
\(V\) denotes the five-dimensional coordinate character in the
direction of a lower index. A vector jet contributes
\(\operatorname{Sym}^j V\otimes V^\vee-\operatorname{Sym}^{j-1}V\)
and a form jet contributes
\(\operatorname{Sym}^{j+1}V\otimes V-\operatorname{Sym}^{j+2}V\).
These subtract the trace and impose closedness. Take exterior
powers of repeated vector jets and symmetric powers of repeated
forms. Multiply by
\[
        \Lambda^s V^\vee \otimes
                   \operatorname{Sym}^b(\Lambda^2 V^\vee).
\]
The inverse product of the ten Laurent coordinates is trivial
on this group.

Before the Weyl factor, the total exponent is
\(5(1+w-b)/2\). Remove \((1+w-b)/2\) from each exponent.
The negative exponents after the Weyl factor have magnitude at
most \(4+(1+w-b)/2+m-w+\mathbf1_{s>0}+b<17\),
checked per partition. As the total is zero the seventeenth-root
average is exact. The replay uses the same cyclic group-ring
digit calculation as the earlier table, summing on unordered
distinct roots with product one. Each coefficient bound uses
the sum of dimensions at the identity times the number of root
sets and the shifted Weyl bound \(18\cdot2^{20}\). The common
digit width exceeds these bounds, and a common shift of all
seventeen digits has zero value at a primitive root.

## Two adjacent ranks at twelve letters

The adjacent groups in the same fixed-\(m\) calculation are
\[
 \dim C_{12,3}=334,\qquad
 \dim C_{12,2}=2338,\qquad
 \dim C_{12,1}=5666 .
\]
Cost counts force only \(F_1\) at \(b=3\), and one \(X_2\) with
eleven \(F_1\) at \(b=2\). For the outgoing test use just the
two-\(X_2\), ten-\(F_1\) component. In all three components the
order of **every** slot is minimal. Translation relations cannot
change a coefficient there, because they differentiate at least
one positive letter and therefore raise its order above the minimum.
Consequently the following evaluations are well-defined on the
balanced quotient. In particular constant-form conversion
of a source \(X_2\) into \(F_2\) is absent on our tests.

Use coordinates zero through four. Write \(B_{ij}\) for the
first-order form \(z_i\,dz_i\wedge dz_j\), and \(Y_{pu}\) for
the quadratic vector \(z_p^2\partial_u/2\) with \(p\ne u\).
The former is closed and the latter divergence-free. For
\(f=dz_u\wedge dz_t\) the replacement of a form slot in
the differential is
\[
                    \mathcal L_{Y_{pu}} f=B_{pt} .
\]
Here \(t=p\) gives zero, and a basis form with no \(u\) index
also gives zero. This identity accounts for the whole differential
on the tested component, up to a common sign.

The two files [incoming](positive3.txt) and [outgoing](positive2.txt)
start with the source \(b\) and minor size. Tests are listed first,
then the contraction words. Interpret the source as a homogeneous
coefficient in \(b\) symmetric **bivector** arguments, dual to the
constant form variables. In Laurent residue pairing, multiplying
by \(f_{ij}\) corresponds to inserting the coordinate bivector
\(\partial_i\wedge\partial_j\) into the corresponding symmetric
tensor, by contraction against its coordinate covector. More
explicitly, evaluate the source polynomial on a repeated bivector
whose entries are formal variables dual to the \(f_{ij}\). Act by
partial differentiation in the corresponding entry and polarize
the remaining polynomial. This gives the transpose of multiplication
under the differential pairing. Normalizing the polarization by
factorials only rescales a whole minor by units.

A word starts with two labels for the lower vector indices for
\(b=2\), ignored for \(b=3\). Its remaining \(9+b\) triples are
the derivative index followed by the two skew indices of an
\(F_1\). Labels zero through five each occur five times. Read these
as six alternating volumes in occurrence order. Each remaining
label occurs once and is paired with an upper index. These are the
\(b\) bivectors in order, starting at label six, then the vector
index if present. Thus the words are actual invariant cochains.
Use one repeated form variable in all form slots. Sum all
permutations of the bivectors and both skew orientations with
their signs.

A test begins with \(p,q,u,v,a,b',c,d\). In the first term take
the vector entering the form replacement to be \(Y_{pu}\), and
for the outgoing map the other vector to be \(Y_{qv}\). The
remaining bivectors have ordered indices \((a,b')\) and, only
for the incoming map, \((c,d)\). Sum \(t\notin\{p,u\}\), inserting
the bivector \((u,t)\) and varying the repeated form in the
direction \(B_{pt}\). For the outgoing map subtract the term
with the two vectors exchanged, since the vector slots are odd.
Read the coefficient of the form monomial indexed by the
remaining \(8+b\) pairs \((i,j)\) on the test line, each pair
standing for \(B_{ij}\). In taking the directional derivative,
if the extra pair \((p,t)\) brings its multiplicity to \(h\),
multiply the extended coefficient by \(h\). There is no extra
factor for the permutations of identical pairs.

The [replay](positive.cpp) tracks the sign of each volume by
its already occupied indices. It rejects invalid labels and
invalid waves, and performs elimination modulo 1009 with integer
arithmetic. The entries are evaluations of rational differentials
on rational cochains with all multiplicative normalizations
invertible modulo this prime. The nonzero minor at size 334
and the nonzero minor at size 1,953 therefore prove rank lower
bounds over characteristic zero. Since successive differentials compose to zero
in the balanced quotient, at most \(2338-334-1953=51\) dimensions
survive here. The first rank proves injectivity, while the second
is a lower bound. No class is inferred from the remaining 51.
Summing all three bounds gives \(12807+16236+51=29094\).

The same table gives bounds throughout the remaining possible
relative support. At degree \(d\) sum \(\dim C_{d-5+b,b}\)
over \(0\le 2b\le20-d\). Deduct 334 at \(d=14,15\) and 1,953
at \(d=15,16\) from the two proved ranks, once from the source
dimension and once from the target. The fixed-\(m\) argument
still applies since \(m\ge8\) throughout these six degrees.

| Relative degree | 13 | 14 | 15 | 16 | 17 | 18 |
|---:|---:|---:|---:|---:|---:|---:|
| Upper bound | 61,951 | 48,375 | 29,094 | 13,882 | 5,914 | 1,517 |

These are upper bounds before using the remaining action maps or
higher differentials. The earlier vanishing results outside this
interval remain in force.

Run in this directory with C++17 and Python. The [receipt](positive.json)
includes both residues and the first six rows and columns of
both matrices. One may optionally add `-fopenmp`
to the compiler flags to parallelize the independent matrix rows.

~~~sh
g++ -std=c++17 -O3 -march=native -Wall -Wextra positive.cpp -o /tmp/positive-row
python3 -B positive.py /tmp/positive-row | cmp - positive.json
~~~

For a shorter check, append `--sample` to the Python command and
omit the pipe to `cmp`. This recomputes the character counts, verifies
both witness files against the recorded hashes, validates all
words and waves, and recomputes the two \(6\times6\) blocks.
Only the full command recomputes the determinants.
