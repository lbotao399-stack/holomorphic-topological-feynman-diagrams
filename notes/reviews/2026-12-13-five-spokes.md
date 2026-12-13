# Five spokes, the ordered trace and the six-slot correction

This is an independent check of the [fivefold calculation](../../explore/taxonomy/10d-order-four/README.md)
and its [Stokes argument](../../explore/taxonomy/10d-order-four/ward.md).
The [previous support result](../../explore/circuit-general/high-four/README.md)
finds nonzero individual graph values with freely chosen labels. Here
the observable is a fixed color contraction of the supercharge and its
square. The assignments, signs and cancellations in that observable
require a separate check.

## The directed word at arbitrary order

Order a directed matrix-unit cycle with $n+1$ input derivatives $D$
followed by $3n+2$ output ghosts $S$. At this operator order the interactions
are a trivalent tree with labelled leaves after cutting off the insertion.
Only embeddings giving this boundary word contribute. Indeed the two
orders in each commutator give the two possible cyclic orders of the
flags there. The trace of a product using each edge of the directed
cycle once requires precisely the stated order up to cyclic shift.

Follow the tree path from the last input around the outputs to the first
input. Every output lies along that side of the path. A branch on that
side with only outputs would give a terminal pair of outputs at one
vertex, forbidden by sparsity in positive order. On the other side a
branch with only inputs would have a terminal pair of identical spokes,
also forbidden. Thus all $4n+1$ interaction vertices are on the path.
Successive spoke vertices are separated by at least four edges since
closing with the two spokes gives a cycle of length at least six. There
are $4n$ path edges in total. The spoke vertices are therefore exactly
$0,4,\ldots,4n$. Conversely this path is admissible. A connected
subset containing the insertion and forming $b$ independent cycles
needs at least $b+1$ spokes and $4b$ path edges, by adding the bounds
for the separate intervals. This suffices also with extra edges or
disconnected pieces.

Use forward path orientation, then spokes toward the insertion. For
outputs in increasing order and inputs in decreasing path order the
color sign is positive. In the convention of
[the ordered ghost calculation](../../explore/taxonomy/10d-order-three/README.md#rooted-graphs-and-signs)
the local flags are incoming, output, outgoing on an ordinary interior
site, and incoming, outgoing, spoke on an interior spoke site. At the
ends they are output, outgoing, spoke and incoming, output, spoke.
These orders read out the directed word. Reversing the path accounts
for the second labelling of the same unoriented tree, cancelling the
order-two symmetry divisor. Relabelling changes the incidence and
the odd vertex signs together.

For a direct Wick check, remove the $4n$ path pairs first. The
$n$ interposed spoke flags give $(-1)^n$ since pair removals commute.
Remove the spoke pairs $j=n,\ldots,0$ next. The head crosses
$3n+3+j$ letters, the tail $4j+1+\mathbf1_{j=n}$. Their total parity
is $1+\binom{n+1}2$. Including the operator weight $(-1)^n$ relative
to the original kernel, the directed multiplier is
$(-1)^{1+\binom{n+1}2}$. At $n=4$ the permutation to the earlier census
graph 9552 has 55 inversions and eight edge flips. Its kernel sign
is therefore reversed.

## Integrating by the two endpoints of every determinant

Write $L_i$ for the sum of the output momenta through site $i$.
Let $Z_j$ be the sum of the first $j$ spoke currents counted along the
path, so $Z_0=0$ and $Z_{n+1}=L_{4n}$. In block $r=1,\ldots,n$
place the previous effective resistance and the four successive path
resistances in ratios $x_{r,0},\ldots,x_{r,4}$ summing to one.
For their sum $v$ and next spoke resistance $w$ set
$\eta_r=w/(v+w)$. The new effective resistance is $t'=v\eta_r$.
The Jacobian of $(v,w)=(t'/\eta_r,t'/(1-\eta_r))$ in $(t',\eta_r)$
is positive. The four ratio coordinates pass each last resistance
without a sign. Thus scale first and blocks $(x_{r,1},\ldots,x_{r,4},\eta_r)$
in increasing order give positive orientation. Take the first $n$
spokes as chords. The last spoke crosses those $n$ edges into the
tree and the grounded tree determinant equals one. The sign $(-1)^n$
therefore cancels the voltage differential sign. Cumulative addition
from the spoke currents to $Z_1,\ldots,Z_n$ has determinant one.

Voltage elimination gives, with $B_0=0$,
\[
 B_r=x_{r,0}B_{r-1}+\sum_{i=1}^4 x_{r,i}L_{4r-5+i},
 \qquad Z_r=(1-\eta_r)B_r+\eta_r Z_{r+1}.
\]
In the exterior product remove $\eta_r dZ_{r+1}$ from $dZ_r$.
The blocks left are lower triangular since $B_r$ depends only on
earlier and present simplices. The diagonal block contributes
$(1-\eta_r)^4$ times the oriented affine determinant on
\[
 (B_{r-1},L_{4r-4},L_{4r-3},L_{4r-2},L_{4r-1},Z_{r+1}),
\]
meaning the determinant of the last five vectors minus the first.
Here the final column $Z_{r+1}-B_r$ can use $B_{r-1}$ in place of
$B_r$ by subtracting the preceding columns.

The [independent integrator](2026-12-13-five-spokes.py) expands both
endpoints as convex combinations. On the left it follows the
$x_{j,0}$ factors backward until selecting a path point or the
origin. On the right it follows the $\eta_j$ factors forward and then
the $x_{j,0}$ factors back to a chosen later point. Paths reaching
$B_r$ on that return contribute zero since $B_r$ belongs to the
affine span of the preceding five entries. This produces integer
determinants and nonnegative monomial weights. For the dense test
the four blocks have $19,44,32,12$ nonzero endpoint pairs and the
product has $75\,388$ monomials before integration.

For each monomial the integrations are independent. A simplex of
powers $b_i$ contributes $\prod_i b_i!/(4+\sum_i b_i)!$ and an interval
with powers $e,f$ on $\eta,1-\eta$ contributes
$e!(f+4)!/(e+f+5)!$. A single extra factor affine separately in each
block can be evaluated at the means $(1+b_i)/(5+\sum b_i)$ and
$(1+e)/(6+e+f)$. This gives all first derivatives at once.
It also handles the six-slot determinant below. When a block affects
two incident current columns, its variations in those two columns
are scalar multiples of the same variation. Indeed each later
$B$ inherits the same variation multiplied by a product of
$x_{j,0}$, and each earlier $Z$ inherits the affected $Z$ through a
product of interval ratios. Thus the quadratic alternating term
vanishes. This mean substitution is only used for these affine
insertions.

For the ordinary all-order nonvanishing argument, let $j$ be the
number of outputs through the present site and choose
$L_i=(j,j^2,j^3,j^4,j^5)$. Every endpoint term is a nonnegative
Vandermonde determinant by ordering, and the contribution from the
origin and final endpoint is strictly positive on the positive chart.
Each spoke current has strictly positive components there too.
For $j>0$, the current is $(1-\eta_j)(Z_{j+1}-B_j)$, and $Z_{j+1}$
averages $B_j$ with later cumulative points including the strictly
larger last one. The first current is $Z_1$. Thus this assignment
works at all finite jet orders.

## The square

Normal order the odd triples to internal tail-head pairs and the word
$S,D$. Wick removal has a minus for each internal pair and each spoke,
including the classical one. In composing outer and inner words
$S_oD_oS_iD_i$, each chosen hit uses the positive adjacent contraction
in $D_j S_k=\delta_{jk}-S_k D_j$. Moving the selected pairs to the
front with the derivatives first gives exactly the permutation sign
for any number of hits. Exchanging two pairs is even. Passing to the
inside-first vertex order exchanges the two odd vertex blocks once.
Together with the two Wick multipliers the resulting sign is
$(-1)^{n+1}$. The script tests all 27,474 partial matchings of two
lists of lengths zero through six against direct left derivatives.
Input momenta are even and do not affect these permutations.

For an inside set of $5b+1$ edges the outward normal and moving the
outside radial coordinate past the inside block give $(-1)^{5b+2}$.
The $b$ inside chords crossing the odd number of outside tree edges
give the compensating sign. In an ordered resistance sector the
tree expansion has a common prefix monomial, attained by a single
greedy tree for all prefixes. After division the denominator is
nonzero on the closed cube. Stokes therefore applies with all marks
and no extra corner terms. At a face the outside differentials must
fill their projective block while the inside ones fill the other.
A disconnected inside edge set leaves an unused relative scale.
This recovers both the tight edge count and the face decomposition.
A shrunk single edge away from the root gives Jacobi. At the first
surviving operator order there is only one internal cycle, and tightness
forces the six-cycle. The tree quotient has $a=n-1$ loops.

Order the six inside vertices cyclically and close from 5 to 0.
The final chord current at total resistance one is
$-\sum_{i<5}t_i\sum_{j\le i}\lambda_j$ for the six inward loads
$\lambda_j$. The last omitted time gives the same negative sign as
the five derivatives. Hence the integral in the chord convention is
$\det(\lambda_0,\ldots,\lambda_4)/120$. The closing pair crosses
seven other slots, giving a minus. In the adjoint trace only the
two unmixed orders realize the single directed matrix cycle. Each
of the six branches has a nonempty disjoint leaf set, so no split
trace survives. The two senses and six rotations cancel the
stabilizer twelve. This gives the factor $-N/120$ at matrix size $N$.

At quotient site $h$ insert three additional outputs. Their slot
permutation crosses $\lceil h/4\rceil$ earlier spokes and whole pairs.
Moving the even six-slot block past $h$ ordinary sites gives only the
incidence sign $(-1)^h$. Combining with the outer chord sign $(-1)^a$,
the sign $(-1)^n$ from Stokes and the negative hexagon gives
$(-1)^{\binom{a+1}2+h+\lceil h/4\rceil}$. The inward loads in cyclic
order are the incoming path current if present, the outputs at the
site, minus the outgoing path current if present, then minus the spoke
if present. They sum to zero.

## Repeated fifth derivatives

Take the special outputs $e_1,(e_2,e_3,e_4)^{a+1},e_5$ with the first
$e_2$ changed to $e_2+t e_1$. Here the $e_i$ are coordinate vectors.
At $h=0$ the flag determinant equals $\prod_i\eta_i$, and every path
block contributes $(1+t)\prod_{i<r}x_{i,0}\prod_{i>r}\eta_i$ before
the common interval power. At $h=1$ the flag determinant becomes
$-t\prod_i\eta_i$. The first block has coefficient two from the
combined increment $t e_1+2e_2+e_3+e_4$. Each later block uses
$W=(1+t)x_{1,0}+t x_{1,1}$ in place of its first backward factor.
The simplex moment ratio for $W^b$ against $x_{1,0}^b$ is
$(1+t)^{b+1}-t^{b+1}$ by the binomial theorem.

At $h=4j>0$ the flag determinant becomes
$(1-\eta_j)W\prod_{2\le i\le j}x_{i,0}\prod_{i>j}\eta_i$, also at
$j=a$. All other sites have four outputs in a three-plane.
Each repeated derivative of the last input in direction five adds
$\prod_i\eta_i$. For $k$ repetitions the relative interval factor
against the site-zero interval integral is
\[
 \frac{5}{j+k}\prod_{i=1}^{j-1}\frac{i+k+5}{i+k}
 =\frac{\binom{j+k+4}4}{\binom{k+5}5}.
\]
The extra simplex powers give $\binom{a-j+4}4/\binom{a+4}4$.
At $k=0$ the alternating convolution has generating function
$(1-x^2)^{-5}$. For $k\ge1$ expand
$\binom{j+k+4}4=\sum_{r=0}^4\binom{k+3-r}{4-r}\binom{j+r}r$.
This follows by taking the coefficient of $z^4$ in
$(1-z)^{-j-1}(1-z)^{-k}$.
Each sum over $j$ then has generating function
$(1-x^2)^{-1-r}(1-x)^{-4+r}$.
Its degree-$a$ coefficient counts compositions into five nonnegative
parts with the first $1+r$ even, strictly fewer than all compositions
for $a\ge1$. Consequently the normalized alternating factor is
strictly below one. At $t=1$ the combined expression after the
common signed factor is strictly below
$2^{a+1}-1-3(2^a-1)=2-2^a\le0$ for $a\ge1$.

## Numerical checks

At the fourteen dense waves in the [receipt](2026-12-13-five-spokes.json),
the directed order-four value is $16438431257/15362887680000000$.
Its first derivative in the first component of the first input is
$-38888528941487/27874423406592000000$. All 25 first derivatives
are in the receipt. The thirteen six-slot values give
$-1700922566543/2633637888000000$ after division by $N$.
The replay also checks 81 site evaluations for $a=1,2,3$ and
$t=0,1,2$. These computations certify specific color coefficients
and the indicated uniform family. They do not sum unrestricted
external colors or the lower orders of the square.

~~~sh
python -B 2026-12-13-five-spokes.py | cmp - 2026-12-13-five-spokes.json
~~~
