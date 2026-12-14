# Review of the higher cubics in five-dimensional Chern–Simons theory

I checked the new [higher-order section](../5d-cs-all-orders/sections/higher_coefficients.tex)
and its [seven-row table](../5d-cs-all-orders/sections/six_table.tex)
against the earlier definitions of $D$, $a$, $\mu$ and the cyclic
differential. I found no mathematical objection to the fifth cubic, the
two formal rank results, the finite-rank logarithm or the twenty
determined coordinates of the sixth-order sum. I recommended distinguishing
the 532 mode requests from their 432 nonzero entries. The revised text
does this.

This is an internal proof and arithmetic review of a manuscript revision.
I contributed to the underlying sixth-order tensor calculation. An
[independent tensor review](2026-12-13-tensor.md) includes a different
pointwise rank check. I did not write the revised manuscript section
or its table generator. My [replay](2026-12-13-five-cubics.py) imports
no project evaluation modules. It takes the existing individual
integral values and integrated theta polynomials as inputs. It checks
the uncollected-to-collected counts, the degree and convergence
constraints of every stored coefficient, the complete addition and
the formal identities. A new evaluation of the individual four-loop
periods and the earlier proof of local closedness are outside this
review. The [fifth-order calculation](../../explore/five-d-cs-costello/order-five/)
has its own [integration review](../../explore/five-d-cs-costello/order-five/independent-review.md).

## Fifth order

The determinant in the paper's $D$ already contributes one power
of incoming momentum determinant. Thus $i_5$ uses four more powers.
After removing $a\mu^2$, direct contractions on the cyclic input
give tree multipliers $14,-4$ and theta multipliers
$$
 -557N^2/3960,\qquad -8821N^2/249480,\qquad
 6101N^2/249480-5491/20790 .
$$
The last multiplies $a^2/\mu=-N^2/4$. Each marked four-loop
determinant supplies at most one further power per resistance.
Indeed in the bordered determinant all variations of a given
resistance have the same left cycle column. Multilinearity removes
the quadratic and higher variations. Total degree becomes thirteen
after multiplying by the bare polynomial. Homogeneity and the
separate degree bound three justify the stated interpolation.
A scalar term in the inverse pairing would put an identity at a
commutator endpoint because only one vertex is marked.

I checked the individual numerator hashes in all fifty value files.
The 3,570,572 terms counted before collection give 418,530 nonzero
coefficients after collection. Each recorded monomial has degree
thirteen with all entries in $[0,3]$. Adding one and the subdivision
degree in each slot gives positive indices of sum 26. For all
$418530\cdot510$ proper nonempty edge subsets of these rows,
twice the index sum exceeds thirteen times the supported cycle rank.
The counts of rows with least doubled margins $1,2,3,4$ are
$121099,251392,30926,15113$. This checks convergence even before
combining terms with equivalent scalar indices.

Adding all fifty individual graph values, prior to division by 30,
gives
$$
 N^2\left(-\frac{461057}{133650}+\frac{464839\pi^2}{1330560}\right)
 +N^4\left(\frac{760981}{3402000}-\frac{130727\pi^2}{5806080}\right).
$$
The cyclic differential is $32-2=30$. The sum including the lower
sectors, divided by 30, agrees in every coefficient. The implication
for the entire cochain uses the preceding invariant exactness theorem.
The evaluation alone would not establish exactness.

## Rank endpoints

An alternative regularity check on the cyclic test is to count the
initial identity flags only. Let $d_j$ count anticommutators with
exactly $j$ such flags and let $r$ scalar edges be selected.
The total number of odd vertices is $k=\sum_{j=0}^3d_j$ and
$2r=d_1+2d_2+3d_3$. Each fully flagged vertex gives a trace of
the identity. The rank power is bounded below by
$$
 k-r+d_3=d_0+(d_1+d_3)/2\ge0 .
$$
The rest uses the full matrix pairing and cannot introduce a pole.
In the ribbon count, subtraction of the one nonempty boundary and the
$r$ inverse rank factors gives $2c-2g+\ell-2-2r$ for $c$ components,
genus $g$ and loop number $\ell$. Adding the vertex powers gives
the asserted bound and parity. In particular an odd numerator has a
factor of $N$ before dividing by $a$.

On the second test, process vertices with three or two flags first,
sending out one identity at a two-flag vertex. An identity meeting
another identity at a vertex already bearing two flags gives the
three-flag case. A propagated identity reaching an external unshifted
$E_{11}$ consumes that slot. Once no multi-flag vertex remains, each
single flag just joins the two remaining slots by a pairing. Thus
the paper's dynamic count subtracts one pending flag at a two-flag
vertex and three at a three-flag vertex, with $s+q\le2$ for the
external shifts and terminations. This proves the stated lower bound
$(k+m-s-q)/2$. With $k=1$ a scalar edge would have to start and end
at the sole odd vertex, contrary to tightness. The potentially
constant terms have no untouched odd vertices and retain at least four
commutators.

To see the sign in the supertrace test, cut each nonempty word just
before $E_{12}$ if present. That word contains $E_{21}$ as well.
Its trace starts at the even index. A cyclic rotation exchanging
the order of the two odd units changes both the graded permutation
and supertrace sign. All remaining external units are even. Thus the
supertrace tensor evaluates the terms with zero empty circles using
a common external sign. A closed empty index circle contributes zero.
The only nonzero graded commutator trace uses one noncentral diagonal
and the two odd units. Since the internal dual of that diagonal is
central, there can be at most two such vertices. This excludes the
constant contribution from positive loop number.

For the trees the script represents the two distinguished coordinates
and one common diagonal coordinate of multiplicity $N-2$. The three
constant traces are
$$
 -4bCS+8b^2S^2,\quad C^2-4b^2S^2,\quad -C(2x)+2bS(2x).
$$
Their sum yields the doubling equation. Its recurrence also checks
through degree 100. In particular $\mu^3k_6(0)=1/(188743680\pi^{12})$.

## Oriented logarithm

At leading rank the first scalar cut through a positive-loop graph
keeps it connected. This loses at least two powers in the preceding
boundary count. Only uncut genus-zero terms remain. Contracting a
spanning tree adds the polygon determinants because the two lists
left by a gluing have opposite total momenta. A remaining chord cannot
separate two external letters on the single external boundary. Its
empty side has total momentum zero, allowing its removal without
changing the sum. Thus the common exponential factor depends only on
the external polygon. With that factor removed, the first possible
nonlinear odd term has the nonzero tree multiplier $2^n-2$. This
justifies the all-order parity argument.

The check computes the odd logarithm from $F_N'=F_N(\log F_N)'$,
separately from the manuscript's inverse hyperbolic tangent expansion.
The fifth coefficient is
$$
 \frac{2}{15}+N^2\left(\frac{5717\pi^2}{266112}
                       -\frac{1638293}{7484400}\right).
$$
The two consecutive alternating-series bounds from
$\pi=4(\arctan(1/2)+\arctan(1/3))$ imply $986/100<\pi^2<987/100$.
The slope is negative. At $N=4$ the lower bound is
$151561/7484400$, and at $N=5$ the upper bound is
$-1819637/47900160$. The argument change adds $u+v$ because the
third coefficient is $1/3$. At rank two the odd trace representatives
are dependent, so the result concerns the chosen orientation
coefficients. It gives no nonzero odd cubic there.

There is a useful consistency check at every order. Writing $C_N,S_N$
for the even and odd generating series of the scalar coefficients,
$$
 L_N=\frac{\operatorname{artanh}(bN S_N/C_N)}{bN}.
$$
At rank zero this specializes to $\tan z$ by the constant theorem.
In degree $2j+1$ with $j\ge1$ the candidate coefficient of $N^{2j}$
comes from $(\log F(z)-\log F(-z))/(2b)=z$, by the planar result.
Hence the degree in $N^2$ is at most $j-1$. The fifth coefficient
saturates this bound. The expansion of the leading relation gives
$50851/40824000-130727\pi^2/1114767360$ for the difference at orders
seven and six.

## Sixth-order table and scope

I independently contracted the tree factors as ordinary matrix products
with the scalar inverse-pairing subtraction, using three directed
four-cycles and three disjoint pairs of two-cycles. Combined with
1,548 theta entries, the six polynomial tests agree identically in the
three momentum determinants, the formal rank and $\pi^2$. Each of
the 56 printed rational numbers agrees with the inferred seven-row
table. The four momentum columns at each matching are independent,
and the cyclic values are $(64,-88,-152,0)$. In the rank bounds the
common column contributes five and the other columns contribute
six each. The three independent missing powers leave twenty fixed
coordinates. No value of $c_2,c_4,c_6$ follows from this comparison.

[Exact results](2026-12-13-five-cubics.json) can be reproduced here with

~~~sh
python -B 2026-12-13-five-cubics.py | cmp - 2026-12-13-five-cubics.json
~~~

## Manuscript recommendation

I support a bounded **D1 increment of $1/8$ from $37/8$ to $19/4$**
on acceptance of the integrated build. The manuscript now proves the
formal rank endpoints, derives a finite-rank corollary with an exact
sign transition, and provides an independently checked arbitrary-input
table that separates the three missing coefficients. This recommendation
is for the proof presentation and verification of the revised paper.
It awards no additional scientific credit for the earlier graph results.
I reserve the remaining $1/4$. The review is internal and leaves
author decisions, external review and hosted publication unresolved.
I did not change a score.
