# Every Wilson jet on the fourth-order one-sign and unordered links

Take undeformed order $h_0=4$ in the
[linear Wilson connection](../links.md#1-which-terms-enter-the-recursion).
Keep each of the following scalar integrals separately, before the
color sum, lower coupling multipliers and symmetry factors.

* On four Wilson slots take the longitudinal multiplier
  $\operatorname{sgn}(x_j-x_i)$ for any pair $i<j$.
* On three Wilson slots take multiplier one.

These are the two nonpath cases with $h_0=4$ in the first step
below the leading power in the
[Gaussian sign bound](../gaussian.md#3-why-there-are-few-sign-variables).
A constant weight on four slots integrates to zero by longitudinal
parity. The statement here allows arbitrary **nonnegative**
derivative orders $j_a$ at the Wilson slots, with
$J=\sum_a j_a$, and both test powers $p,q>0$ with
$p+q=4+J$. In particular it applies when every derivative order
is even as in the connection recursion.

**Result.** Multiply any such scalar integral by $\pi^3$.
It is given by the [finite word formulas](README.md) and
[triangle formulas](triangles.md) on the following seven graphs,
independently of the jet orders. A row counts a marked shape,
meaning one fixed representative before ordering the slots, with
a specified sign pair at four slots. Pairs are kept even when a
graph automorphism relates them.

| Graph | Marked shapes | Period bound |
|---|---:|---|
| 0 | 4 | zero |
| 1 | 16 | level four through weight six |
| 2 | 4 | $\pi$ times level two through weight four |
| 3 | 32 | algebraic letters through weight six |
| 4 | 16 | level four through weight six |
| 5 | 23 | level twenty-four through weight seven |
| 6 | 7 | level four through weight seven |

There is also a **sharp transverse pole rule**. Use the cycle
determinants $X,H,Y$ of the [resistance formula](../resistance.md)
and the smoothed numerator in (1) below. After the two split
integrations the following statements hold as polynomial identities,
before any further heat integrations.

* All four markings on graph 0 vanish for every word.
* The 78 markings on graphs 3 through 6 have numerator divisible
  by precisely $Y^1$ for every word and every test split.
* On graphs 1 and 2 call one test the distinguished test according
  to the table below. If its power is one the numerator vanishes.
  For every other split the numerator is divisible by precisely
  $Y^2$, with one exception. On graph 2 it is divisible by precisely
  $Y^3$ when the distinguished power is twice the other power.

The last case already occurs on the split $4,2$ at $J=2$ in
distinguished order. Here “precisely” means that the next power
does not divide in the polynomial ring. The effective exponents
of $Y$ in the denominator are respectively $9/2+J,\ 7/2+J$ and
$5/2+J$. No conclusion about cancellation of different markings
or vanishing of their final integrals is required.

| First original index | Distinguished test | Graph 2 pair after reanchoring |
|---|---|---|
| 168 | first | $1,3$ |
| 204 | second | $1,3$ |
| 228 | second | $1,2$ |
| 240 | first | $1,2$ |

## Shapes and exclusions

Use the same [reference enumeration](../gaussian.py), namely
**shapes()**, with both test flags at bulk vertices. This implements
the original connectedness, exterior-dimension, distinct-incidence
and radial tests. Two-slot zeros, the five-slot path family and
terms at other undeformed orders are outside the table. We do
not include individual ordered chambers with two residual signs.
Among the three- and four-slot shapes discard only adjacent test
vertices and equal neighbor sets by the
[two convolution zeros](../gaussian.md#1-two-further-zero-families).
Those identities commute with the endpoint derivatives. In
particular keep the two square shapes whose first-test power one
would have allowed a further exclusion. No color test is applied.

This leaves 12 four-slot and 30 three-slot representatives, hence
$12\cdot6+30=102$ rows. Reanchor to put an unsplit Wilson spoke
first. This is possible because each of the two degree-two test
vertices can meet at most one Wilson spoke. In the
[receipt](jets.json) each row gives the original shape index, the
permutation listing old slot labels in the new order, the increasing
pair in that order or the empty tuple, the canonical graph number,
and the certificate data described below. Reverse a sign if a
specified ordered pair is reversed during relabelling. The derivative
orders move with their slots.

## The numerator before choosing a word

Retain the definitions of the [cycle currents and the exterior
partition](../resistance.md#cycle-variables). Denote the two
spectral source variables by $\sigma,\tau$. Suppress each
test vertex, calling the two resulting edge resistances
$\alpha_x,\alpha_y$. On the first such edge the split position
$s$ goes from zero at its initial endpoint to one at its final
endpoint, in resistance fractions. Use $t$ on the second edge.
Thus $0<s,t<1$ and the Jacobian is $\alpha_x\alpha_y$.
Let $\alpha_0$ be the resistance of the reference spoke.

For a source of unit strength going to the transverse ground,
write its current vector with denominator $Y$. Form a numerator
vector on the reduced edges by adding

* $\sigma$ times the interpolation with weights $1-s,s$ of
  the current numerators for the endpoints of the first edge,
* $\tau$ times the corresponding interpolation at $t$ on the second.

The vector is denoted by $I$. This follows by eliminating the test
position on a two-edge series network. On the first split edge
the actual two consecutive numerator currents, in its reduced
orientation, are
$$
              I_x-(1-s)Y\sigma,\qquad I_x+sY\sigma.
$$
They have jump $Y\sigma$ and weighted mean $I_x$ with the two
resistance fractions, verifying the formula. Similarly use
$Y\tau$ and $t$ on the second edge. For each Wilson derivative
take the numerator of the **original** spoke current in orientation
from the slot to the bulk, using the corresponding half if split.
Denote it by $L_a$. Each has form
$L_a=x_a(s)\sigma+y_a(t)\tau$ with affine coefficients.

Construct a quadratic $Q(\sigma,\tau)$ as follows.

1. At each test use the first of the two original edge indices
   as the deleted row. Retain just exterior determinants in which
   both deleted rows are in the spectral group. Multiply by the
   product of their jump signs, $+1$ if directed out of the test
   and $-1$ otherwise for each. The other two spectral edges
   $b,c$ both contribute their reduced currents $I_b I_c$.
2. Multiply by the sum of three pair products of entries of
   the transverse cycle matrix $K$ on the four real transverse
   edges. On four slots multiply by the longitudinal numerator
   current from $j$ to $i$ on the one longitudinal edge. On
   three slots use instead the longitudinal $K$ entry of the
   two longitudinal edges.
3. Sum these terms with the original signed determinants and
   divide by $\alpha_0$.

The original full determinant has two equal circulation blocks
on the two edges of each suppressed test, after aligning directions.
Subtracting rows leaves only a spectral jump. The two cycle rows
are dependent in that block, so the partner cannot also be there.
This is the [two-jump argument](../resistance.md#removing-both-tests).
The extra $L_a$ factors are common to the whole determinant, even
when the differentiated spoke meets a test. The two jumps have
already used one copy of each spectral variable. The resulting
scalar integral times $\pi^3$ is
$$
 \int_{\rm pr}\frac{\mathcal N}{X\sqrt H\,Y^{11/2+J}},\qquad
 \mathcal N=
 \frac{\epsilon(-1)^{1+J}p!q!\,\alpha_x\alpha_y}
      {2^{v+1+\mathbf1_{\{l=3\}}}}
 [\sigma^{p-1}\tau^{q-1}]
 \int_0^1\int_0^1 Q(\sigma,\tau)\prod_a L_a^{j_a}\,ds\,dt .
 \tag{1}
$$
Here $v$ counts original bulk vertices, $l$ counts Wilson slots
and $\epsilon$ is the original flag sign. The
[Gaussian normalization](../gaussian.md#2-the-exact-gaussian-formula)
gives $2^{1-v}$ and the two transverse pairs give $1/4$.
The extra $1/2$ at three slots is the longitudinal pair. Each
additional derivative supplies its sign and a factor $1/Y$
after the conductance cancels the edge resistance.

The quotient in step 3 is polynomial in every coefficient.
Indeed the [joint convergence estimate](../links.md#joint-decay-estimate)
applies before the split integrations. Take $J=0$ and the three
possible positive splits to test all quadratic coefficients.
A nonzero restriction of the numerator before division at
$\alpha_0=0$ would give a logarithmic or worse absolute divergence
on an open set of the other variables, since all determinant
polynomials remain bounded there. This is impossible. The
[replay](jets.py) also checks every division directly. After
extracting the displayed coefficient, split degrees are at most
$p-1,q-1$ separately. Thus the remaining integral in the numerator
is just the rational rule $s^i t^j\mapsto1/((i+1)(j+1))$.
Absolute convergence and the polynomial criterion in
[the sector proof](README.md#exponents-forced-by-convergence) now
justify using the word formulas for (1).

## Uniform sharpness certificates

Only ten polynomials need to be tested per marking. Indeed the
coefficient of $\sigma^a\tau^{2-a}$ in $Q$ has degree at most $a$
in $s$ and $2-a$ in $t$. The replay constructs all ten coefficients
over the integers, before assigning a jet word. For graph 0 all
vanish. For the remaining rows the following argument uses signed
integer substitutions **only to test polynomial divisibility**.
No signed resistance enters an integral.

At a witness where $Y=0$ and all resistances are nonzero, the
replay checks that the $L_a$ are proportional by nonzero rational
constants. For each $a$ the two affine functions $x_a(s),y_a(t)$
have the same strict sign in the open square. This is checked by
their endpoint values. Thus, after a common sign, the coefficient
of any degree of $\sigma$ from 0 through $J$ in the jet product
is strictly positive throughout the open square. For the quadratic
and cubic polynomials below the replay uses the same sign check
in the Bernstein basis. In bidegree $(h,k)$ the coefficient at
position $(a,b)$ of $\sum c_{ij}s^i t^j$ is
$$
 \sum_{i\le a,\ j\le b}c_{ij}
   \frac{\binom ai\binom bj}{\binom hi\binom kj}.
$$
The basis consists of products of binomial terms
$\binom ha s^a(1-s)^{h-a}$ and $\binom kb t^b(1-t)^{k-b}$.
Nonzero coefficients of one sign, with zeros allowed elsewhere,
give strict sign inside.

**Graphs 3 to 6.** The coefficients of $Q$ are divisible by $Y$,
and on the witness $Q/Y$ equals a nonzero rational multiple of
$L_0^2$. These are direct polynomial division and ten scalar
equalities. To reconstruct the point use the integer $b$ in
the certificate and put $d_j=(j+1)^2+b(j+1)+1$ for reduced edges
$j\ge1$. With those entries fixed write $Y=c_0+c_1\alpha_0$.
The witness has entries $-c_0,c_1d_1,c_1d_2,\ldots$ in the reduced
edge order. It satisfies $Y=0$ by homogeneity. The other certificate
entry is the rational multiplier. Every target coefficient after
one division is therefore strictly signed throughout the open split
square, proving exactness after integration for all orders.

**Graphs 1 and 2.** For the rest of the proof use $\sigma,p$
for the distinguished test, swapping the two sources and their
split parameters when necessary. The replay checks
$$
                 Q=Y^2(A\sigma^2+B\sigma\tau)
$$
as an identity with $A,B$ polynomials. This explains the missing
extreme power $p=1$ immediately. The signed witnesses for these
cases are listed in **SPECIAL** in the replay, with the two
test-reversed representatives using the same assignments.
On graph 1, $A$ and $B$ have the same strict sign on the open
square. At least one of their contributions to (1) is present for
every $p\ge2$, so two divisions are sharp.

On graph 2 a further identity holds for each spoke,
$$
                    2A y_a+B x_a=Y\,T_a .                    \tag{2}
$$
The replay verifies all sixteen polynomial divisions. At the first
witness $A$ has strict sign. The two contributions at this point have
a fixed ratio before the split integrations, since $B=-2A y_0/x_0$
and every spoke is proportional to the first. Up to a nonzero
multiple and a strictly signed factor, the target coefficient after
two divisions is
$$
               \binom J{p-3}-2\binom J{p-2}.
$$
Take out-of-range binomial coefficients as zero. The formula also
holds for $p=2$ by factoring $x_0^{p-3}y_0^{q-1}$ on the open square.
For $p\ge2$ cancellation occurs exactly at $p=2q$, using
$p+q=4+J$. In particular the endpoint splits with just one
contribution cannot cancel.

Assume $p=2q$. Then $q\ge2$. Temporarily label the $J$ derivative
factors separately, including repetitions. Sum over a marked factor
$a$ and over sets of $p-3$ other factors. Multiply the left side of
(2) by the $x$ coefficients on the selected set and the $y$
coefficients on the remaining unmarked factors. Each original
$A$ term is counted $2(q-1)$ times, and each $B$ term $p-2$
times. These are equal, so (2) proves divisibility by one
additional $Y$ over the polynomial ring.

For sharpness use the second witness in **RESONANCE**. The
$L_a$ have the same properties as before. Every
$\operatorname{sgn}(x_a)T_a$ has strict sign in the open square,
common to all spokes, by the cubic Bernstein test. Each summand
after the third division has that sign times the product of the
signs of all $J$ factors. There is at least one summand. This
proves nonvanishing after the integrations, hence exactness of
the third division. In the certificate the first two entries
record the signs of $A,B$ at the first witness and the third
entry, when present, records the common adjusted sign at the second.

## Replay and direct control

The functions **shapes()**, **Piece**, **base**, **dress** and
**moment** implement (1). A **Piece** with no assigned resistances
uses multivariate polynomials. With positive integer resistances
it gives exact rational values without expanding those polynomials.
For a reproducible example at the first marking use

~~~python
from jets import shapes, Piece, pairs

index, graph, order = next(shapes())
piece = Piece(graph)
pair = pairs(graph)[0]
H, Q = piece.base(pair)
jets = [0] * graph.l
numerator = piece.moment(piece.dress(Q, jets), jets, 2)
~~~

The replay independently compares (1) with the original full
[Gaussian calculation](../gaussian.py) at positive reduced
resistances $1+i+i^2$ in zero-based order. It uses the bare split
$(2,2)$, one derivative per slot with first power three, and two
derivatives on each of slots zero and two with first power four.
For split $(p,q)$ use $p$ by $q$ open equally spaced nodes with
integrated Lagrange weights, exact for the two degrees just proved.
The resulting 3,480 node evaluations test the jump factors,
individual half-edge currents, signs and factorials. The universal
claim follows from the polynomial construction and signed witnesses
above.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B jets.py | cmp - jets.json
~~~
