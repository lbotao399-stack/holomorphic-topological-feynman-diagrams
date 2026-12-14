# Two choices of prism face and a contracted rim

Apply the [prism construction](prism.md) on core 59 to **all
three powers of rank**. The rule below evaluates 167 of the 208
distinct monomials of the degree-28 face after combining all
1,036 words. In the [paired normalization](periods.md#1-combined-answer),
the resulting coefficients are
$$
\begin{aligned}
 \Delta c_2&=-\frac{10745688207143268264848118683}{18507324392094592454400000000}
   +\frac{557159087948711481861611}{9470837092010950656000000}\pi^2,\\
 \Delta c_4&=\frac{11779655261307087684163}{821726024735024640000000}
   -\frac{374314642445972556379}{257709852843835392000000}\pi^2,\\
 \Delta c_6&=-\frac{3723302687189220221}{36785255928220800000000}
   +\frac{39603745171}{3861725868000000}\pi^2 .
\end{aligned}
$$
These totals **include** the six terms of the previous calculation,
which exhaust this face at the sixth rank power. Each recorded power
vector includes contributions from every word with that vector. The
41 remaining vectors on the face are listed explicitly. Lower faces
and all other cores remain separate.

Put $s=N^2$ and $Q(s)=\Delta c_2+s\Delta c_4+s^2\Delta c_6$.
The [receipt](prism_lower.json) gives the floors of the three
coefficients scaled by $10^{40}$ from rational bounds on $\pi$.
The coefficient signs are $-,+,-$. Substitution in the integer
intervals gives
$$
 \begin{array}{c|rrrr}
 s&1&4&169&196\\ \hline
 \operatorname{sign}Q(s)&-&+&+&-
 \end{array}
$$
so the integrated contribution $N^2 Q(N^2)$ is positive for integer
ranks 2 through 13 and negative from 14 onward.

## Complete search on the face

The [replay](prism_lower.py) reuses the minimum cost in the
[position polynomial](periods.md#2-rational-construction-of-the-output).
The weight vector is minus one on $0,1,6,7,12,14$ and zero elsewhere.
Those six indices form a dual tree, so the least cotree cost is
$-6$. Removing six powers of the initial cotree polynomial and
the section variable adds $37$.

For each of the two marked edge pairs take the four endpoints
of its edges. For a given ordinary edge the three components of
its [two-tree numerator](leading.py) all vanish for a term
exactly when all four marked endpoints are on the same side of
the cut. Indeed the three differences compare the two endpoints
of each marked edge and one endpoint across the two edges.
Thus the least cost among the other terms bounds that numerator
from below. Sum these costs over each group of four edges for
which adjoining the marked pair gives a cotree. Include the costs
of the pair itself. On the six remaining indices take the minimum
over pairings of the corresponding inverse metric costs. The
three disjoint sets partition the fourteen free indices, and
the six remaining indices must themselves be a cotree. Caching
this calculation by the two marked pairs gives

| Lower bound on cost | $-28$ | $-27$ | $-26$ | $-25$ | $-24$ | $-23$ | $-22$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Words | 66 | 198 | 233 | 300 | 202 | 22 | 15 |

Compute all determinant ties on the first 66 words with signs.
The nonzero supports have sizes $208,150,6$ after the recorded
rank weights, with union of size 208. The respective numbers
evaluated below are $167,123,6$.

## Reduction and selection

Keep the link labels and logarithmic powers $a_i$ of
[the two-star calculation](prism.md#the-initial-face-and-two-stars).
The two incident sums are $15+n$ and $19-n$ with $1\le n\le3$.
Take the splits $(j,k,l)$ of $n$ and $(p,r,h)$ of $4-n$ with
the previous multinomial factors. Merge on links
$12,13,23,24,25,45$ in that order. The original powers and
the opposite arm powers in the same order are
$$
 (a_2,a_4,a_{11},a_8,a_9,a_{13}),\qquad
 (a_{14},a_0,a_1,a_{12},a_6,a_7).
$$
If these entries are $x,y$ and the split entry is $z$, the
resulting link power is $x+q-y+z$, with multiplier
$\mathrm B(x,q-y+z)$ at $q=15/2$. Links $14,34,35$ keep powers
$a_5,a_3,a_{10}$.

Apply the [inversion at 2](prism.md#change-which-vertex-is-at-infinity)
and call the resulting powers $c$. Use a split pair if

1. all powers belong to $[0,q)$ with at most one zero,
2. possibly after interchanging $1,5$ and $3,4$ simultaneously,
   $c_{01}>0$ and $q-c_{13}-c_{14}-c_{34}\ge0$.

Use the original labelling whenever it works. Include a monomial
only if **every** split pair passes. The second condition makes
the final star exponent a nonnegative integer by parity. The
relabeling exchanges the prism faces available for elimination.

## Zero power without continuation

An absent position link is omitted directly, with no gamma
factor for it. In the dual this contracts the corresponding edge
since complementing trees changes deletion to contraction. The
only possible absent links here are $03,04,05$. The corresponding
prism edges are $LA,BE,EL$ in the [previous labels](prism.md#the-dual-prism).
None touches the vertex $C$ that will be eliminated, and the
three neighbours of $C$ stay distinct. Thus its elimination is
unchanged, then one identifies the two rim endpoints, deletes
that rim edge and merges the two spokes. For spoke powers $x,y$
this gives $\mathrm B(x,y)$ and power $x+y$. This uses the
ordinary logarithmic change to their sum and fraction, even when
one of the spokes has just been generated. The code uses doubled
power 15 as a marker for the contracted rim edge. It is removed
before integration.

There are 18,559 four-edge rims and 283 three-edge rims, with
4,064 and 131 distinct lists of powers. In either case the
remaining spokes have two half-integer gamma factors. The gamma
quotient from the inversion still supplies $\pi^2$. These cancel
the overall detector normalization with the additional $\pi$
from the spokes as before.

For a rim of length $k=3$ or $4$, the angular trace has the same
multiplicity $M(s)$ at $s=n+13/2$ and the product of its $k$
eigenvalues. The normalized position formula contributes
$2^{k-1}/\Gamma(q)^k$ outside the radial integrals, in addition
to the link gamma factors. The $k$ Laplace transforms give
$\Gamma(q)^k 2^{k+2\sum D_i}\prod_i D_i!/\Gamma(\beta_i)$.
Rescaling the radial contour and its $2(k+\sum D_i)$ factors
contributes $2^{1-2(k+\sum D_i)}$. Thus the same residue
calculation works for either rim length. The absolute grouped
bound is
$$
 O\bigl(s^{13-k-2\sum D_i-(k-1)}\bigr),
 \qquad D_i=13/2-\beta_i .
$$
Here $\sum D_i\ge5$ at $k=3$ and $\sum D_i\ge4$ at $k=4$.
The minimum doubled cut margin is two and the largest opposite
node gap is six. The rational summands are even with poles
of order at most three. The same two lattices give the rational
and $\pi^2$ terms in the displayed answer.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B prism_lower.py | cmp - prism_lower.json
~~~
