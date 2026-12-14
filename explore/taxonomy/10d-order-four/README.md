# Fourth order and the exact order of curvature on the fivefold

The [four-input calculation](lower/README.md) goes one operator order
below the leading symbol. It gives the full four-loop period span
on one list of thirteen waves at every positive total jet length.

In bare ten-dimensional holomorphic Chern–Simons theory put
$Q=\sum_{n\ge0}\hbar^n Q_n$, stripping the [common loop factor](../10d-order-three/README.md).
Write $(Q^2)_n=\sum_{a+b=n}Q_aQ_b$.
Count derivatives as an operator on odd ghost jets, one for each
ghost letter acted upon. In the defining trace pairing of
$\mathfrak{sl}_N$ or $\mathfrak{gl}_N$, **$Q_n$ has order $n+1$
for $N\ge4n+3$ and $(Q^2)_n$ has order $n$ for $N\ge4n+2$**,
at every $n\ge1$. These statements include the full theory sum
at the indicated order in ghost derivatives. In particular the
curvature is nonzero at every positive loop number in stable rank.
The result concerns the bare open theory, before coupling other sectors.

[Ward proof for arbitrary colours, derivative hits and jets](ward.md) ·
[Ordered path integral](path.py) · [Fourth-order calculation](four.py) ·
[Exact receipt](four.json) · [Independent verification](../../../notes/reviews/2026-12-13-five-spokes.md)

## Exact fourth-order matrix elements

Take a cyclic sequence of distinct matrix units
$E_{12},E_{23},\ldots,E_{m-1,m},E_{m1}$.
The first letters, denoted $D$, specify an ordered product
of linear ghost components $\operatorname{tr}(E_{ij}c)$.
The remaining letters, denoted $S$, specify ordered output waves
with those matrix colours, each carrying its own odd parameter.
Extract the coefficient of the parameters in the displayed order
at the origin. A wave of momentum $p$ has its holomorphic derivative
in coordinate $i$ equal to $p_i$ times that wave. A surviving
undifferentiated input letter would pair two of the distinct
matrix units, giving zero. Thus these matrix elements test the
full operators.

With $e_1,\ldots,e_5$ the coordinate momenta, take the fourteen
output momenta
$$
 e_1,\quad(e_2,e_3,e_4)^4,\quad e_5 ,
$$
where the exponent repeats the ordered triple. For the second
row only, replace the second momentum by $e_1+e_2$.

| Operator | Directed colour sequence | Complete coefficient |
|---|---|---:|
| $Q_4$ | $D^5 S^{14}$ | $-1/3840721920000000$ |
| $(Q^2)_4$ | $D^4 S^{14}$ | $-N/5225472000000$ |

At the same [dense fourteen-wave input](four.json) for both rows
the answers instead are
$$
 \frac{16438431257}{15362887680000000},\qquad
 -\frac{1700922566543\,N}{2633637888000000}.
$$
Every one of the thirteen terms of the second row is then
nonzero. All twenty-five first derivatives of the five inputs in
the first row are given separately. For example, acting in the first
holomorphic direction on the first input gives
$-38888528941487/27874423406592000000$.

The [four-loop census](../../circuit-general/high-four/census/README.md)
has 53,260 two-spoke, 27,097 three-spoke, 4,526 four-spoke and 255
five-spoke classes on the fivefold. Only the last group has enough
derivatives for the first row. The second row includes the contribution
of the interaction cycles and multiple derivative hits in the square,
through the [single-hexagon formula](ward.md#the-six-slot-tensor).
The argument gives the maximal derivative parts of the operator and
its square. Lower derivative parts remain separate problems.

## Directed colours and the unique path

At maximal derivative order the ordinary graph is an interaction
tree. For the curvature the Ward formula instead leaves an interaction
tree with one six-valent vertex. Temporarily write $a$ for the loop
number of this rooted tree, so the physical order is $a$ or $a+1$.
It has $4a+1$ interaction vertices and $a+1$ spokes.

Contract at ordinary trivalent vertices by
$\operatorname{tr}(X[Y,Z])$. The trace inverse on internal edges
joins the nested brackets. The traceless restriction gives the
same result since an identity in a bracket gives zero. The
six-slot tensor involves the adjoint trace of six such branches.
Expanding the adjoint actions into left and right multiplications
gives either two nonempty traces or a single trace times $N$.
No proper nonempty subset of the directed units closes, so every
split trace vanishes. Each branch contains at least one external
slot. The surviving orders are the six rotations in the left trace
and the six reversed rotations in the right trace. The right sign
is positive because there are six actions. The factor twelve
cancels the hexagon divisor. With the cyclic order of the six
flags specified by the exterior word, the inserted tensor is
therefore $-N/120$ times the determinant of the first five
inward momenta.

An ordinary commutator chooses the two possible cyclic orders with
opposite signs. A trace on the directed units is nonzero exactly
when its leaf order is the specified cyclic order. In such a planar
tree all $S$ leaves are on the same side of the path from the last
$D$ to the first $D$. More precisely, a branch leaving this path
towards the $S$ interval cannot have an interaction vertex. That
branch would have no spoke, hence would be attached by a bridge,
which is excluded by the tight edge inequality on the remaining
graph. On the other side a nontrivial branch containing only $D$
leaves would have a deepest vertex with at least two spokes to
the same insertion, also impossible by the inequality. Thus all
interaction vertices lie on the path. Every spoke is direct.

Successive spokes at distance $l$ form a cycle of $l+2$ edges,
so $l\ge4$. Since the $a$ intervals have total length $4a$,
each distance is four. Number the vertices $0,\ldots,4a$ in the
direction of increasing output order. There is a spoke at
$0,4,\ldots,4a$, so the input letters occur in reverse path
order. Each endpoint carries one output and each vertex off the
spokes carries one. For the curvature at a position $h$ add
three outputs at that vertex, in their given order. All these
trees satisfy sparsity. A connected interval containing $s$
spokes contains at least $4(s-1)+1$ vertices. This suffices for
the subset inequality component by component. At $a=0$ the tree
is a single six-valent vertex with one spoke and five outputs.

With all leaves labelled the planar assignment is unique up to
isomorphism. For the ordinary path the two descriptions by
reversal have the same contribution and cancel the unlabelled
stabilizer divisor. For the inserted path the order at the
six-valent vertex is fixed by the six consecutive nonempty
branches of the cyclic trace. Counting labelled assignments
automatically accounts for permutations of repeated output
slots on that vertex.

### Signs

Orient each path edge forward, then the spokes toward the
insertion in path order. Use the vertex flags in order incoming,
outputs, outgoing path, spoke, omitting missing flags.
These cyclic orders give the desired trace with the positive
term of each bracket. Take the tree consisting of all path edges
and the final spoke. The signed minor is $(-1)^a$ from moving
the final spoke across the other $a$ spokes, with triangular
grounded matrix of determinant one.

To put the internal pairs first costs a minus at each of the
$a$ nonfinal spokes, since its flag separates the two ends of
the outgoing edge. To put the other outputs before the
derivatives costs
$\sum_{j=0}^{a-1}(3(a-j)+1)$ inversions.
The left derivatives in path order act on the reversed input
list without further sign. The resulting slot sign is
$(-1)^{a(a+1)/2}$. The ordinary normal multiplier
$(-1)^{a+1}$ and signed minor give the total sign
$(-1)^{1+a(a+1)/2}$ multiplying the path Jacobian.

With three extra outputs at $h$ there are
$\lceil h/4\rceil$ preceding spokes. The slot sign changes by
$(-1)^{\lceil h/4\rceil}$. Moving the collapsed vertex from
first to position $h$ gives $(-1)^h$ on the grounded form.
The [Ward multiplier](ward.md#faces-away-from-the-insertion)
$(-1)^{a+1}$, the signed minor $(-1)^a$ and the minus of the
hexagon cancel. The multiplier on this inserted path is
$$
 \frac{N}{120}(-1)^{a(a+1)/2+h+\lceil h/4\rceil}.
$$

## Integration with every original current retained

For vertex $i$ let $L_i$ be the sum of all output momenta
through that vertex. Let $Z_r$ be the sum of the first $r$
spoke currents, with $Z_0=0$ and $Z_{a+1}=L_{4a}$. Conservation
gives the spoke and path currents respectively,
$$
 z_j=Z_{j+1}-Z_j,\qquad y_i=L_i-Z_{1+\lfloor i/4\rfloor}.
$$
For each $1\le r\le a$ use a five-way simplex $x_{r,0},\ldots,x_{r,4}$
and an independent interval $0<\eta_r<1$. Define $B_0=0$,
then compute the first recurrence forwards and the second backwards,
$$
 B_r=x_{r,0}B_{r-1}+\sum_{\ell=1}^4 x_{r,\ell}L_{4r-5+\ell},
 \qquad Z_r=(1-\eta_r)B_r+\eta_r Z_{r+1}.
$$
To see this, combine the preceding effective resistance and the
next four path resistances in series. Their ratios to the sum $v$
are the five $x$ coordinates. The voltage along this route from
the insertion to vertex $4r$ is $v(B_r-Z_r)$. The new spoke of
resistance $w$ gives voltage $-w(Z_{r+1}-Z_r)$ in that direction.
Equality gives $\eta_r=w/(v+w)$ and effective resistance
$u=vw/(v+w)$. The formulas $v=u/\eta_r$, $w=u/(1-\eta_r)$
give the positive inverse. Fix the last effective resistance to
one to remove the overall scale. Radial variable first, then
$x_{r,1},\ldots,x_{r,4},\eta_r$ at each step gives positive
orientation. Indeed each series split is positive, the Jacobian
of $(v,w)$ in $(u,\eta_r)$ is positive, and moving a spoke
past four path edges or a ratio block past four variables is even.

Cotree currents are the first $a$ spokes. Replacing their
differentials by $dZ_1,\ldots,dZ_a$ has determinant one.
In each block subtract $\eta_r dZ_{r+1}$ and divide by
$1-\eta_r$. This gives
$dB_r+(Z_{r+1}-B_r)d\eta_r/(1-\eta_r)$.
Subtract $x_{r,0}$ times the preceding such block, simultaneously.
The remaining dependence on preceding variables is confined to
the preceding interval differential. The resulting lower triangular
determinant gives the signed density in these positive coordinates,
$$
 \prod_{r=1}^a(1-\eta_r)^4
 \det\big(L_{4r-4}-B_{r-1},\ldots,L_{4r-1}-B_{r-1},
                         Z_{r+1}-B_{r-1}\big).
$$
Replacing $B_r$ by $B_{r-1}$ in the final column changes it by
a combination of the first four columns. For the six-slot
insertion also multiply by the determinant of the first five
members of this list at $h$,
$$
 (y_{h-1}\text{ if }h>0,\quad
     \text{all output momenta at }h,\quad
    -y_h\text{ if }h<4a,\quad
    -z_{h/4}\text{ if }4\mid h).
$$
The list sums to zero. For any finite input jets multiply the
original spoke components, with repetitions in the prescribed
positions. Path current insertions can also be retained.

Expand the polynomial without the displayed fourth powers.
If the exponents at a block are $b_0,\ldots,b_4,e,f$ on its
five simplex coordinates, $\eta_r$ and $1-\eta_r$ respectively,
replace the monomial by
$$
 \frac{\prod_{i=0}^4 b_i!}{(4+\sum_{i=0}^4 b_i)!}
 \frac{e!\,(f+4)!}{(e+f+5)!}.
$$
Multiply over the blocks and sum with the indicated signs.
This is a finite rational algorithm on all rational momenta,
with no genericity condition or remaining integral.

## Nonzero towers including arbitrarily long derivative words

Use $k\ge0$ holomorphic derivatives in the fifth direction on the
last input. They insert $(z_0^5)^k$, where the superscript on the
current denotes its fifth component. First take the periodic
momenta $e_1,(e_2,e_3,e_4)^n,e_5$ for $Q_n$.
Through the path before the final endpoint every $L_i$ has
first component one and fifth component zero. Within each
block the three successive differences are $e_2,e_3,e_4$.
Consequently its determinant equals
$$
 \prod_{s<r}x_{s,0}\prod_{s>r}\eta_s .
$$
The first product is the first-coordinate gap from $B_{r-1}$ to
one. The second is the fifth component of $Z_{r+1}$.
The marked current has fifth component $\prod_s\eta_s$.
Define the positive product, including the empty product one,
$$
 M(a,k)=\prod_{j=0}^{a-1}
 \frac{24\,j!\,(j+k)!}{(j+4)!\,(j+k+5)!}.
$$
The ordinary $D^{n+1}S^{3n+2}$ coefficient is therefore
$$
 (-1)^{1+n(n+1)/2} M(n,k).
$$

### Curvature

Set $a=n-1$ and use the same ordered momenta, now with the second
one replaced by $e_2+t e_1$. The complete $D^n S^{3n+2}$
coefficient of $(Q^2)_n$ equals
$$
 \frac{(-1)^{a(a+1)/2}N}{120}
 M(a,k)\prod_{r=1}^a\frac{r+k}{r+k+5}
 \left[
 R(a,k)\big((1+t)^{a+1}-t^{a+1}\big)
       -3t\big((1+t)^a-t^a\big)
 \right],
$$
where
$$
 R(a,k)=1+\sum_{j=1}^a(-1)^j
  \frac{\binom{a-j+4}4\binom{j+k+4}4}
       {\binom{a+4}4\binom{k+5}5}.
$$
For $a=0$ the one vertex gives $N/120$ immediately.
For $a\ge1$ divide out the prefactor to compute the bracket.

At a nonspoke position other than $h=1$ the four consecutive
output momenta at the inserted vertex lie in the span of
$e_2,e_3,e_4$, so the determinant vanishes.
At $h=0$ the first four outputs are absorbed at the start.
The inserted determinant is $\prod_s\eta_s$ and each path
determinant acquires the factor $1+t$. This gives $(1+t)^a$.

For the remaining positions put $u=x_{1,0}$, $v=x_{1,1}$,
$W=(1+t)u+t v$. Only $L_0$ in the first block has first
component one, the other three have first component $1+t$.
Hence the first-coordinate gap at later blocks replaces $u$ by
$W$. The integrated ratio for replacing $u^b$ by $W^b$ is
$$
 \sum_{\ell=0}^b(1+t)^{b-\ell}t^\ell
       =(1+t)^{b+1}-t^{b+1}.
$$
Here the binomial expansion factors cancel the ratios of the
simplex factorials.

At $h=1$ the four output momenta are
$e_2+t e_1,e_3,e_4,e_2$. Their flag determinant including the
incoming path current is $-t\prod_s\eta_s$. The first path
determinant acquires a factor two from the combined increment
$t e_1+2e_2+e_3+e_4$. This gives
$-2t((1+t)^a-t^a)$.

At $h=4j$, $1\le j\le a$, the extra three outputs are
$e_2,e_3,e_4$ and the inserted determinant is
$$
 (1-\eta_j) W\prod_{2\le i\le j}x_{i,0}\prod_{i>j}\eta_i .
$$
Indeed eliminating the three middle coordinates leaves the
first and fifth coordinates of the two remaining flags. Substitute
$Z_j=(1-\eta_j)B_j+\eta_j Z_{j+1}$ to obtain the formula,
also at the terminal spoke with last output $e_5$.
The simplex replacement now uses $b=a$. At $t=0$ the ratio to
the $h=0$ weight comes from inserting $x_{i,0}$ for $i\le j$,
removing $\eta_i$ for $i<j$, and replacing $\eta_j$ by
$1-\eta_j$. It is
$$
 \prod_{i=1}^j\frac{a-i+1}{a-i+5}
 \prod_{i=1}^{j-1}\frac{i+k+5}{i+k}
 \frac5{j+k}
 =
 \frac{\binom{a-j+4}4\binom{j+k+4}4}
      {\binom{a+4}4\binom{k+5}5}.
$$
The sign is $(-1)^j$. Adding these terms to those at $h=0,1$
gives the claimed bracket.

### Strict signs

At $k=0$ multiplying the two binomial series gives
$$
 R(a,0)=\frac{[x^a] (1-x^2)^{-5}}{\binom{a+4}4}
 =\begin{cases}
 0 & a\text{ odd},\\
 \binom{a/2+4}4/\binom{a+4}4 & a\text{ even}.
 \end{cases}
$$
For $k\ge1$ expand
$$
 \binom{j+k+4}4=\sum_{r=0}^4
        \binom{k+3-r}{4-r}\binom{j+r}r .
$$
This follows by multiplying the two series for
$(1-x)^{-k}$ and $(1-x)^{-j-1}$ and extracting $x^4$.
The alternating convolution for each $r$, now including $j=0$,
is the coefficient of $x^a$ in
$$
 (1-x)^{-5}(1+x)^{-r-1}
   =(1-x^2)^{-r-1}(1-x)^{-(4-r)}.
$$
It counts ordered decompositions of $a$ into five nonnegative
parts with the first $r+1$ parts even. For $a\ge1$ this count
is strictly below $\binom{a+4}4$, the $j=0$ summand.
The weights are positive, so $R(a,k)<1$ for every $a\ge1$.
With $t=1$ the bracket is strictly below
$2^{a+1}-1-3(2^a-1)=2-2^a\le0$.
This proves nonvanishing at every derivative length on exactly
the same waves. At $n=4,k=0$ the bracket is $-21$.

## Reproduction and scope

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B four.py | cmp - four.json
~~~

The replay uses Python, python-flint and the dependencies of the
[third-order colour calculation](../10d-order-three/matrix_cycle.py).
It reconstructs the 255 maximal-spoke rooted graphs, with 123 tight
and 132 general series-parallel reductions. Expanding the commutators
against the directed sequence selects exactly two assignments of
census graph 9552. Their original kernel values both equal the
reported dense ordinary entry and their weights are both $1/2$.
The path formula reproduces this result with 123,159 expanded
monomials. For first currents each monomial changes the simplex
and interval weights. Conditional expectations propagate through
both recurrences since each barycentric vector is independent of
the preceding $B$ and each interval is independent of both terms
it combines. This computes all twenty-five entries in one pass.

The replay checks 2,128 choices of derivative-output pairings
across fourth-order products, containing 5,084 contracted pairs.
It compares every inserted position with the periodic formulas
through $n=4$ at $k=0,1,3$ and $t=0,1,2$ for $n\ge2$.
The [independent calculation](../../../notes/reviews/2026-12-13-five-spokes.md)
reconstructs the moments from convex endpoints.

The functions in [four.py](four.py) give the all-order periodic
numbers and a separate evaluator for an arbitrary cyclic trace
pattern of five inputs and fourteen outputs on distinct units.
For the latter sum the contributions of every graph returned by
the maximal-spoke iterator. This algorithm can require large
intermediate polynomials. The numerical claims here use the
specified consecutive pattern. For other colours use the
ordinary tree contraction with its inverse pairing and the
labelled convention of [the Ward calculation](ward.md).
