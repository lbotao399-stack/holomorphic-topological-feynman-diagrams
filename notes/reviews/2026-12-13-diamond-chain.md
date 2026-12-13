# Review of the two-ended diamond chains

The [geometric formulas](../../explore/five-d-cs-costello/order-six/diamonds/chain/README.md)
pass an independent signed check and a separate calculation of integrated currents.
The labels here follow that document. Its common factor
$([p_0,p_1][p_2,p_3])^{s+1}$ is included in the signed tests and removed in the integral tables.
The calculation concerns one labelled geometric kernel for each $s\ge 2$.
Colour, heat factors and assignment sums remain outside it.

## Original density and sign

The [replay](2026-12-13-diamond-chain.py) builds the directed graph from its vertex numbers.
For $s=2,3,4,5$ it solves a grounded Laplacian at integer lengths with
$p_0=(1,0),p_1=(-1,1),p_2=(2,3),p_3=(-2,-4)$.
It uses the [earlier exterior-form routine](2026-12-13-towers.py) on the full cycle lattice.
That routine fixes the orientation by a stacked incidence determinant.
It computes the exterior Pfaffian on the simultaneous kernel of all
$2(2s+2)$ holomorphic rows and the differential of the sum of lengths.
All four results agree with the determinant power in the
[density proof](../../explore/five-d-cs-costello/order-six/diamonds/chain/density.md).
The [receipt](2026-12-13-diamond-chain.json) gives $U$, the signed product
$t_1t_3t_7\prod_i L_i$, and the value before division by $\sqrt U$.

For the general orientation, the chord slots sum to an even number.
Moving them to the end in cycle order contributes parity
$\binom{2s+2}{2}+1$, including the swap of slots $0,1$.
Counting inversions in the rooted child list gives
$20s+2+(4s-3)+(s-1)+3\binom s2$.
The terms count the five initial exterior vertices, $b_s$, the
interchanges within triples and the delayed $d_i$.
There are $s+2$ edges directed away from the root.
The three parities together give $\binom{s+1}2$ modulo two.
From the metric cofactors there are $s+1$ opposite pairs,
the singleton $\eta_2$ has sign factor $(-1)^{s+\binom s2}$,
the differential determinant a minus sign and $(\prod x)^s$
the sign factor $(-1)^{s(s-2)}$.
Their total is again $(-1)^{\binom{s+1}2}$.
Thus the original density has the stated positive multiplier.
The distinct-root hypothesis in the metric decomposition suffices
because the proof exhibits a nonsingular algebraic specialization and
the cleared identity is polynomial.

## Independent integration

The replay enumerates spanning trees of the **whole** graph by including
or omitting each edge, excluding cycles. A grounded incidence Gram
determinant checks the count. On a tree rooted at $X_3$, add the charges
in each subtree and change the sign when its parent edge points away
from the root. All omitted edges carry zero. The three free charges
are $p_0,p_1,p_2$. If their integrated coefficients are $a,b,c$,
the corresponding coefficients on $P,(p_0-p_1)/2,(p_2-p_3)/2$
are $((a+b-c)/2,a-b,c)$.

For a word of length $k$ the replay chooses one full tree per letter
and combines equal exponent lists. Each omitted edge increments its
index by one. Start with index $s+1$ on $t_1,t_3,t_7$ and one
elsewhere, before the square expansions. Set $Q=s+7/2+k$.
The end paths use simplex factors, the left parallel pair one beta
integral. For the next square with incoming index $m$ and four
outer indices $a_1,\ldots,a_4$, form
$x=m+\sum a_j-2Q$. This expression is independent of the term of
$L_i^s$ under expansion. For link indices $a,b$ set $y=Q-a-b-x$.
Use the effective resistance of the left side as unit.
The two link integrations and the right scale integration give the
factor
$$
 \frac{\mathrm B(a,Q-a)\,\mathrm B(b,Q-a-b)\,\mathrm B(y,x)}
 {\mathrm B(Q-x,x)\,\mathrm B(y,Q-y)} .
$$
Here $\mathrm B$ denotes Euler's beta function. The denominator divides
out the extra edge integrations closing the two sides, with indices
$Q-x,Q-y$. Use the latter as the next incoming index. The final
square has its incoming edge on $c_s d_s$.
The [position-space integral](../../explore/circuit-general/cores/odd_three_point.py)
evaluates each completed tetrahedron by one trivalent star.
This supplies a check independent of the local forest states and
momentum recursion. All 436 distinct signed square sums in the replay
use this route.

| Squares | Loops | Trees | Trees with nonzero integrated weight | First-current source channels |
|---:|---:|---:|---:|---:|
| 2 | 6 | 3,840 | 3,840 | 57 |
| 3 | 8 | 61,440 | 32,424 | 75 |

All 132 channels and both bare integrals agree coefficient by coefficient.
The receipt uses powers $\pi^{s+1+2j}$ beginning at $j=0$.
Five further products pass. They include the worked two-letter example
with $2{,}048\cdot1{,}152=2{,}359{,}296$ contributing ordered tree
pairs, a repeated edge, a link with a reversed-square edge, a
three-letter product and an eight-loop two-letter product.

## Scope of the transfer proof

In the [transfer argument](../../explore/five-d-cs-costello/order-six/diamonds/chain/transfer.md),
one boundary current suffices since the pair sums to $P$. A signed
subset sum of balanced injections is another subset sum by taking the
complement. One connectivity bit thus gives at most $30$ states per tree.
Among $k$ trees, if $c$ boundary pairs are joined and the processed side
has $h$ cycles, the number of omitted edges is $kh+k-c$.
This proves the closing-index shift by $c$ and accounts for the
intermediate weights. Every monomial gains a product of tree
probabilities, each between zero and one. The bare positive monomial
integrals therefore control absolute convergence at any finite length.
The proof establishes a rational **upper bound** on the span of powers
of $\pi$. The tests here do not imply sharpness of this bound.

Run from the repository root and compare the printed JSON to the receipt.

~~~sh
python -B notes/reviews/2026-12-13-diamond-chain.py | diff -u notes/reviews/2026-12-13-diamond-chain.json -
~~~
