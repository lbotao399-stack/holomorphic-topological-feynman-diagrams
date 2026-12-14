# Simultaneous charge failures on nine side graphs

[Short check](2026-12-14-z5-side-joint.py) ·
[Output](2026-12-14-z5-side-joint.json) ·
[Joint signs and real counts](2026-12-14-z5-side-joint-long.json)

Use a common projective charge $[a:b:c]$, giving the input
$(a,b,c,-a-b-c)$ on vertices $8,9,10,11$ of the nine graphs
$82,83,84,94,95,96,144,170,185$. Work with first currents in the formal
basis $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$, with no bare value supplied.
There are two lists of tests.

* For each of the 126 choices of five graphs take the
  [five mixtures](2026-12-13-z5-side-five.md) with the following four
  alterations. Order the five-subsets lexicographically, numbering both
  subsets and rows from zero. Increase the weight of label 13 by 512
  in rows $(22,1),(26,1),(108,1),(114,2)$ of this list. The maximum
  absolute weight stays at most 4,060. The adjusted mixtures still
  depend only on the five-subset.
* For each of the 84 choices of six graphs take the
  [six readings](2026-12-13-z5-side-fields.md) of a single common label,
  once for each of the 16 original labels. This gives 1,344 tests.

**Over the algebraic closure at most two of the 1,470 tests fail at any
charge.** Every pair of five-graph tests fails simultaneously at exactly
25 simple points, all in one orbit of degree 25. The 7,875 pairs therefore
give exactly 196,875 different double failures. A six-graph failure is
always isolated from all other tests. There are 20,160 such points.
Each individual defect has rank four.

Every test succeeds over number fields of degree indivisible by five.
Over number fields of degree indivisible by 25 there is at most one
failure. Each bound is sharp. A single failure occurs over a degree-five
field on $c=0$ and any prescribed double failure occurs over a degree-25
field. Each of these odd-degree orbits has a real point, so two is also the
exact maximum over the reals. These degree claims describe fields of
definition of projective points. They impose no extra algebraic assumption
on the zeta values.

## Reconstructing the tests

The script reads the nine current tensors directly, clears the rational
denominators of each row, then expands determinants by occupied column sets.
For both lists of five-graph mixtures, before and after alteration, it
performs the supplied invertible column operations and takes the primitive
integral part of every quintic determinant $F$. The original polynomial
digest matches the archived list. The following checks work separately
on both lists.

The binary restriction $f(t)=F(t,1,0)$ modulo two is irreducible of degree
five. In its residue field let $\alpha$ be the class of $t$ and take
$\beta=-F_c(\alpha,1,0)/f'(\alpha)$. The representative of $\beta$ has
degree at least two. The quintic $F(\alpha y+\beta,y,1)$ vanishes at six
distinct field elements, hence identically. The five conjugate linear
factors and the leading coefficient give
\[
 F(a,b,c)=\operatorname{Norm}_{\mathbb F_{32}/\mathbb F_2}
                  (a-\alpha b-\beta c)\pmod2.
\]
The four changes leave all reductions unchanged, with 88 distinct forms.
For a number field of degree indivisible by five, the sum of ramification
indices times residue degrees gives a place above two whose residue degree
is indivisible by five. The three elements $1,\alpha,\beta$ stay independent
over this residue field by coprimality. Scaling any putative projective
zero to integral coordinates, one a unit, now contradicts the norm identity.
Over characteristic zero a second prime at most 101 gives a transposition
after taking an odd power on the binary restriction, hence group $S_5$.
Smoothness of the ternary quintics follows by rank 66 of the degree-ten
multiples of their three derivatives modulo $2^{61}-1$. At rank at most
three the determinant and all its derivatives would vanish.

## Six-row intersections and exclusion of the quintics

For each six-row matrix of linear forms, take the six signed maximal
minors. Their restrictions at $b=0$ span all binary quintics. In the chart
$b=1$ the quotient by the minors therefore has dimension at most 15, spanned
by monomials of degree at most four. In homogeneous degree $d\ge6$ the
five linear relations supplied by the columns are independent over the
polynomial ring by generic rank five. The quotient dimension is at least
\[
 \binom{d+2}{2}-6\binom{d-3}{2}+5\binom{d-4}{2}=15 .
\]
There is no point at infinity, so these bounds give length 15 in the chart.
Equivalently, the six leading terms reduce any homogeneous degree down to
the 15 listed monomials times appropriate powers of $b$. At large degree
multiplication by $b$ is surjective and hence an isomorphism.

Take the determinant of the six rows of coefficients of powers $c^0$
through $c^5$ at $b=1$. Its degree in $a$ is at most
$5+4+3+2+1=15$, so 16 samples suffice. Any common zero of the minors
gives a root. This independent eliminant calculation gives the archived
polynomial digest. The finite field tests below certify irreducibility of
degree 15. Thus all 15 conjugates occur, exhausting the length and giving
simple points. A rank below four would force all differentials of the
minors to vanish there. The product of the 1,344 eliminants is squarefree
modulo $2^{61}-1$ with full degree 20,160, excluding any overlap.

A rational quintic vanishing at one such point vanishes at all 15.
Hence it lies in the span of the six minors. Indeed one can subtract a
unique linear combination of the minors to kill the degree-five part in
the chart and the remaining 15 monomials are a basis of the reduced
quotient. All $126\cdot1344=169344$ residual vectors are nonzero modulo
the same large prime after the degree-five subtraction. This excludes
every intersection between the two lists.

## Pair resultants

For each pair in the adjusted list take the resultant in $y$ of
$F_i(x,y,1),F_j(x,y,1)$. Both coefficients of $y^5$ are nonzero constants.
The degree in $x$ is at most 25 by homogeneity of the binary resultant in
the substitution $y=xv$. Thus 26 evaluations suffice. The product over
all pairs has full degree 196,875 and is squarefree modulo $2^{61}-1$.
The degree-25 coefficient of each resultant is the binary resultant
at infinity, so no intersection is lost there. Each root gives at least
one common point. Bézout's degree 25 makes all 25 points simple with
distinct first coordinate. Squarefreeness of the product separates even
the first coordinates of different pairs, excluding triple intersections.

For degree 25 take squarefree full-degree factorizations at primes from
29 through 743. For degree 15 independently refactor at the primes in
the six-reading certificate. In each case a possible smaller rational
factor would have degree a subset sum in every list of factor degrees.
The intersection of these subsets up to half the degree contains only
zero. This proves transitivity. For degree 25 each group has an element
whose order has a prime divisor above five. For degree 15 there is an
11- or 13-cycle. Neither is possible for a nontrivial block system since
all block sizes and numbers of blocks would be at most five. In each
group a cycle profile with unique even cycle of length two supplies a
transposition after an odd power. In a primitive group the connected
components of the graph of conjugate transpositions are blocks. The
graph is therefore connected and generates the whole symmetric group.


## Joint fields and reality

The extended check uses the 126 adjusted binary sections and the
1,344 and 7,875 eliminants above. It gives the full product of groups
\[
                 S_5^{126}\times S_{15}^{1344}\times S_{25}^{7875}.
\]
The script forms the integral discriminants in this order, takes their
quadratic characters at the first 9,500 primes above $10^9$, and removes
any prime dividing a discriminant. None require removal. Binary elimination
gives rank 9,345. In adjoining any further factor, a nontrivial Galois
intersection would contain its sign field, since every nontrivial quotient
of any of these symmetric groups maps onto the group of order two.
But every quadratic subfield of the previous product is given by products
of signs, contradicting that rank. All field assertions use splitting
fields over the rationals. A root of a degree-15 or degree-25 eliminant
already defines its charge since the remaining coordinate is unique.

| Polynomial | Number | Degree | Real points in total | All roots real |
|---|---:|---:|---:|---:|
| Adjusted section at $c=0$ | 126 | 5 | 506 | 71 |
| Six-graph eliminant | 1,344 | 15 | 14,534 | 91 |
| Two adjusted tests | 7,875 | 25 | 128,473 | 234 |

The last column counts polynomials. In particular every pair of adjusted
tests has at least **three** simultaneous real failures. To count real
roots, split the two rays at zero and apply Descartes' rule of signs.
When the variation exceeds one, apply $x=1+2t$ and $x=t/(2+t)$ separately,
clearing the denominator on the latter. These halve the interval in the
coordinate $x/(1+x)$. No rational boundary is a root. The calculation
ends with variations zero or one and checks the sign of each discriminant
against the parity of the number of conjugate nonreal pairs.

Run from this directory. The first command contains the rank and position
checks. The second independently rebuilds the integral polynomials for
the joint field and real results. It takes longer.

~~~sh
python3 -B 2026-12-14-z5-side-joint.py | cmp - 2026-12-14-z5-side-joint.json
python3 -B 2026-12-14-z5-side-joint.py --long | cmp - 2026-12-14-z5-side-joint-long.json
~~~
