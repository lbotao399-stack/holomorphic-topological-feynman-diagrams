# Independent first-current contractions for the four- and five-spoke wheels

For each graph below the [check](2026-12-13-twistor-wheels.py)
reconstructs the bare channels and all 48 first moments from the
archived prefix polynomials and compares every entry with the
[wheel calculation](../../explore/circuit-general/twistor-completion/first/wheels.py).
The [receipt](2026-12-13-twistor-wheels.jsonl) gives the off-grid
checks, exact bare coefficients and a digest of all the original
current coefficients in their stored order.

| Graph | Terms | Production nodes | Independent determinant evaluations | Core trees | Dual histograms |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 244 | 42361 | 756 | 2700 | 114 | 1235 |
| 250 | 25774 | 756 | 3600 | 114 | 1427 |
| 259 | 30649 | 471 | 2430 | 114 | 1419 |
| 263 | 26456 | 441 | 2700 | 114 | 1597 |
| 435 | 118780 | 714 | 2430 | 121 | 3989 |
| 536 | 8635 | 756 | 2700 | 121 | 4142 |
| 547 | 13818 | 756 | 2700 | 121 | 5601 |
| 551 | 3411 | 784 | 3000 | 121 | 2313 |

On every prime in each archive the
[original determinant check](2026-12-13-twistor-first.md)
is repeated at a fresh point, using a product rule on all chain
simplices and grounded Laplacians on 12 vertices. The seven outputs
are checked against direct substitution in the archived polynomials.
The production rules at 259 and 263 use the accelerated triangle
formula. The other six retain the earlier node counts. All eight
are checked by the same independent procedure.
These checks sample the geometric reconstruction. The contraction
below uses **every** nonzero prefix coefficient.

For each of the five deleted chains choose the missing original
edge. Solving the remaining original incidence system gives the
integer flow. Take the last edge as the base choice and use the
differences of solves for consecutive omissions as coefficients
of the successive prefix fractions. This is valid because the
contribution of changing the omitted edge of one chain is
independent of omissions on other chains. Its change in current
is a circulation on the unique cycle formed by that chain with
the intact core tree, with the value fixed by the intervening
source. Thus a constant and six linear terms suffice. Integrate
these seven coefficients with the scalar powers increased by one
on the five deleted chains.

Reduce series pairs first, then parallel pairs when necessary.
For the residual wheel take its planar dual and replace every
power by nine minus its former value, by the
[tree-complement substitution](../../explore/circuit-general/zigzag-angular/dual.md#dual-edges).
The new spoke $S_i$ crosses rim edge $i$. The new rim edge $R_i$
crosses spoke $i+1$. For the
[angular sum](../../explore/nonSP/verify/full_ward/README.md)
use runs of $R_i$ consecutive integers starting at $L_i$ given by
$$
 L_0=0,\qquad L_{i+1}-L_i=S_{i+1}+R_i-9 .
$$
This follows by differencing the lower endpoints of the pole runs.
Check closure, total rim power greater than nine and range of
occupied integers at most seven. Translate the runs to start at
zero and count their multiplicities $N_a$. Reflecting the whole
histogram is allowed.

An independent way to compute all simple and repeated pole
coefficients uses the expansion at infinity. Put $N=\sum_a N_a$.
For $0\le d<N$ solve the integer matrix equations
$$
 \sum_{a,k\le d+1} \binom d{k-1} a^{d+1-k} c_{a,k}
       = [d=N-1],\qquad 1\le k\le N_a .
$$
The left side is the coefficient at $w^{-d-1}$ of
$\sum_{a,k} c_{a,k}(w-a)^{-k}$. These equations determine
$\prod_a(w-a)^{-N_a}$ uniquely since any difference after clearing
denominators would be a polynomial decaying at infinity. Each
rational solve is checked by integer matrix multiplication.

Contract the symmetric square of this solution with the fixed
bilinear forms below. For the pair $(a,k),(b,t)$ put
$h=a-b$, $r=k+t-1$. Expand
$$
 M(x+h)=\frac{2(x+h)^2}{16!}\prod_{j=1}^7((x+h)^2-j^2)
       =\sum_i m_i x^i .
$$
The entry for this pair in the channel vector is
$$
 (-1)^{N+t}\binom{k+t-2}{k-1}\!
 \sum_{i=0}^{r-1}m_i
 \left(\zeta(r-i)-\sum_{u=1}^{7-h}\frac1{u^{r-i}}\right).
$$
Indeed these are the principal parts of
$M(s)/(s-h)^r$ summed from $s=8$. Polynomial parts cancel by
convergence of the full angular summand. The weight-one symbol is
formal and its total coefficient vanishes. All even positive
channels and weight nine vanish in every histogram. Include
$\prod_i \Gamma(9-S_i)\Gamma(R_i)$ and the beta factors of the
series and parallel reductions. The last contraction uses separate
arbitrary-precision integer columns, with a common denominator
restored after the tree sum.

From this directory, with the prefix archives and wheel outputs
in the indicated folder, reproduce the receipt by

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-twistor-wheels.py /tmp/htf-wheels 244 250 259 263 435 536 547 551 | cmp - 2026-12-13-twistor-wheels.jsonl
~~~
