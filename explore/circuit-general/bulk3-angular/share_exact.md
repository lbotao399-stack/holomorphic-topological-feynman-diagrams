# Closing the final 91 upper bounds by exact coefficient elimination

[Theorem and table](share_space.md) · [Program](share_exact.py) ·
[Per-graph records](share_exact.json) · [Independent audit and full control on 116](../../../notes/reviews/2026-12-13-share-exact.md)

After the cuts, harmonic bounds and loaded configurations, the sum
of the upper bounds is 49,305. We remove the last 553 excess
dimensions without using any relation among periods.

All 91 graphs here have one mark on each of four distinct chains.
The [projective minor](../../nonSP/verify/k4_periods/README.md#schwinger-numerator-and-convergence)
at five loops and three current components has the form $P/U^8$
in the original projective volume. The homogeneous numerator $P$
is the [24 by 24 linear determinant](../../nonSP/verify/k4_periods/current_minor.py)
up to a nonzero rational constant. Expanding by complementary minors
in [the path solver](path_minor.py) gives its coefficients. Both the
Kirchhoff polynomial and the Jacobian for passing from projective
segment volume to total lengths and ordinary shares are independent
of the shares. Indeed each series subdivision duplicates its cycle
column up to sign, and the two-variable change
$(R,s)\mapsto(Rs,R(1-s))$ has absolute determinant $R$. The radial
scaling vector varies only the lengths. Consequently $P$ gives
exactly the wanted share rank. It is legitimate to use all twelve
lengths before fixing scale since all terms have the same total degree.

## The four changes of basis

Use segment variables $rx,r$ on each marked chain, with independent
$r,x$ on different chains. The two exponents $a,d-a$ give
$r^d x^a$, so this change collects the terms at equal length powers
without any expansion. The determinant has 221,477,605 nonzero
terms over the 91 graphs and 30,061,612 groups of length exponents.
The program checks $0\le d\le4$ separately on every marked chain
in each group. In ordinary shares the required coefficient is
$s^a(1-s)^{d-a}$. Under the fixed automorphism
$$
 p(s)\longmapsto (1+x)^4 p(x/(1+x))
$$
of polynomials of degree at most four this becomes
$x^a(1+x)^{4-d}$. In particular it would be wrong to drop the
factor with exponent $4-d$ when comparing different groups.
In four variables the result has 625 slots. Componentwise exponent
addition in the binomial expansions is encoded in base five. No
component reaches five. Signs and common nonzero integer contents
of whole groups can be removed freely. The rank of these rows is the
desired dimension because evaluation on positive lengths detects
any nonzero polynomial in the lengths.

## A single exact integer zero test for each group

First perform fraction-free sparse elimination on selected rows,
keeping the largest occupied coordinate as pivot. Each new pivot
gives an independent row. Selection stops at the independently
observed lower rank. This choice only speeds up the computation.
A smaller basis would fail the second pass.

Take the quotient by this row space. In increasing index order,
send a nonpivot unit vector to a new free basis vector. For a pivot
solve its triangular relation in the preceding vectors over the
rationals. Thus the kernel of this map is exactly the candidate
row space. Multiply the entire matrix by a common denominator.
Let $H$ be the largest absolute entry or one, whichever is larger,
and use radix
$$
 B=2^{43+\operatorname{bitlength}(H)}.
$$
Replace a quotient column $(v_j)$ by $\sum_j v_j B^j$ and use these
integers for the whole second pass. The largest primitive group
mass, the sum of absolute values before the binomial expansions,
is **8,276**. The program enforces a strict bound of $2^{27}$.
Each expansion multiplies mass by at most $2^{16}$ across all four
marks. Hence every signed quotient coefficient has absolute value
strictly below $2^{43}H<B$. If its packed integer vanishes,
reduction modulo $B$ makes the constant coefficient zero. Divide by
$B$ and iterate. Thus the test is exact over the integers even with
negative coefficients. There is no modular inference for the upper
bound. Every group passes, giving exact sum **25,704** on this subset.

## Reproduction and checkpoints

Run from this directory with assertions enabled. The listed trees
come from the two bare evaluations where available and from the
[additional tree list](share_trees.json) otherwise. Graphs 175 and
210 previously used segment differences, so their old term counts
are in a different basis.

~~~sh
python3 -B share_exact.py 113 115
python3 -B share_exact.py --cache /tmp/share-replay | cmp - share_exact.json
~~~

Use a fresh cache for an independent run. The first command is a
small calculation without a cache. The second expands the full
list and writes one record atomically per completed graph.
Repeating it reuses the records after checking graph, rank and
tree. An uncached replay with no arguments recomputes everything.
The [independent test](../../../notes/reviews/2026-12-13-share-exact.md)
checks all 50,625 exponent patterns, every quotient position and
3,100 perturbed inputs. It also compares the change of basis with
a direct ordinary-share determinant and dense elimination on a
separate graph.
