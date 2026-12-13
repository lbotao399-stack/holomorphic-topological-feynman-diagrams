# A paired anchor sum of minus one

This extends the [seven-vertex calculation](README.md) at dimension
16. The extension handles a literal numerator on the link between two
otherwise independent pairs. Its exact contribution is a signed sum
of ordinary two-point products.

## Shifts

Use the same four anchors, linked vertices $X,Y$, spectator $T$, powers
$a,b,c,d$ and link $h$ as in the [original setup](README.md#position-integral-and-four-anchors).
Write $n_i=a_i+b_i$. The original interior equations allow one
negative $a_0$ after a permutation, with $n_0\ge0$. We add
$n_0=-1$, keeping $b_0>0$ and every $a_i,b_i$ with $i\ne0$ positive
in the interior. Since $b_0\le7$, this requires $a_0\ge-8$.

Use the same divergence rows and strict pair and triple cuts. In a
fixed-$h$ term each $n_i$ is unchanged. When lowering $h$, increase
two different $n_i$ by one and decrease the power between those
anchors by one. Thus no lower daughter needs a new value below $-1$.
For an auxiliary rise from one to two we choose only a pair avoiding
the negative sum. At $h=1$ put the sorted list $(-1,10,10,11)$ at
stage eight, all other lists with first entry $-1$ at stage seven.
The stage selects which coordinates must cancel immediately. The
[elimination](blocks.py) still checks the rational identity on all
nonterminal coordinates and the [sweep](cascade.py) checks strict
priority decrease for every unresolved interior.

The ordinary choices are unchanged. For $n_i\ge0$ the old lower
bound $\max(-7,n_i-7)$ and the new $\max(-8,n_i-7)$ are equal.
The auxiliary minimum is $\min(0,n_0)$, hence zero on an ordinary
signed parent. The strictly positive case keeps minimum one as
before. Each allowed auxiliary daughter only increases its sums
when returning to $h=1$. Therefore no ordinary solve reaches the
new stages. The two extra empty priority bins in the one-pass mode
emit no records.

The [driver](signed.py) separates the initial terms by the sorted
four spectator powers $c$. All reductions through the first
single-parent sweep preserve this multiset. Collect the remaining
terms before the sweeps allowing spectator moves. This reduces
maximum memory without imposing a restriction on the latter sweeps.
As in the ordinary calculation only the original Schwinger tuple
carries the product of Gamma factors.

## The numerator on a vacant slot

When $h=0$ use the ordinary product calculation. For $h>0$ if a zero
entry of either list lies opposite a positive power, choose that
vacancy for the [usual endpoint integral](terminal.py).
If the remaining link is negative, after interchanging $X,Y$ when
needed we have
$$
 a_i=0,\qquad b_i=-1.
$$
Call the corresponding anchor $Z$. Place the other three anchors at
$0,e,\infty$ with $|e|=1$. There is no $XZ$ edge. The only coupling
between the two integrations $(X,Y)$ and $(T,Z)$ is $|Y-Z|^2$.

Delete slot $i$ from $a,b,c$, denoting the resulting triples by
$a',b',c'$, and write $d'=(d_{ij})_{j\ne i}$ in the same order.
For a pair of integrated points let $S(p,q,h)$ denote the
two-point integral with powers $p,q$ to $0,e,\infty$ and power $h$
between the points, in measure $d^{16}x/\pi^8$ per point.
Write $e_j$ for the unit shift of a triple at $j\in\{0,1,\infty\}$.
Define the scalar moments
$$
 L_j=S(a',b'-e_j,h),\qquad R_j=S(c',d'-e_j,c_i).
$$
Before the shifts $\sum b'=17-h$, $\sum d'=17-c_i$.
After each shift all integrated vertices have incident sum 16.
The strict cuts checked in [the driver](signed.py) give every
individual power below eight and
$$
 a'_j+b'_j+h<16,\qquad c'_j+d'_j+c_i<16.
$$
The driver requires $c_i>0$ for this step. The shifts only decrease these sums. With three anchors fixed, the
only possible collision clusters consist of one or two integrated
points and at most one pin. These are precisely the pair and triple
bounds just verified, including infinity by inversion. Thus each
scalar moment is absolutely convergent. The first vector moments
also converge by $|Y|\le 1+|Y|^2$ and $|Z|\le1+|Z|^2$.

The three insertions on the left are respectively $|Y|^2$, $|Y-e|^2$
and $1$. Rotations preserving $e$ force the first vector moment of
$Y$ to be $e(L_0+L_\infty-L_1)/2$. The same formula holds on the
right for $Z$. Expanding the squared link distance and using
independence gives the position period
$$
 \begin{aligned}
 &L_0R_\infty+L_\infty R_0
 -\tfrac12(L_0+L_\infty-L_1)(R_0+R_\infty-R_1)\\
 &\qquad=\frac12\sum_{j,l\in\{0,1,\infty\}}(1-2\delta_{jl})L_jR_l.
 \end{aligned}
$$
The second form makes simultaneous permutation invariance manifest.
Each $S$ uses the existing two-point implementation. Divide the
product sum by $\Gamma(8)$ once, as for the case of a zero link.
This factor is independent of the six moment shifts.

## Ordinary-system replay

The [ordinary check](signed_check.py) compares the new solver with
a [digest of the original solver](signed_check.json). It visits all
79 keys of the ordering table and three pair-power lists at each
key. Those lists select test cuts, without assuming that each list
is itself a completed period. The digest records the ordered input
coordinates, priority, auxiliary choices, all active equations,
their emitted terms, pivots and free dimensions. It agrees for
2,762 input coordinates, 237 choice lists, 236 auxiliary systems
with 182,489 rows, 3,051 pivots and 909 quotient coordinates.

~~~sh
python3 -B signed_check.py | cmp - signed_check.json
~~~

## Packing the normalized terms

When $h=0$ the positions $X,Y,T$ are independent at fixed anchors.
We may exchange $X,Y$ and permute the four anchors before triangle
expansion. The implementation sorts the anchors on $(c_i,a_i,b_i)$
and transforms the inter-anchor powers by the same permutation.
When a batch reaches 150,000 triangle labels its sum is multiplied
separately.
Identical Laurent rows are added with their full rational coefficient
and denominator before plane integration.

For the terminal path the three pinned anchors may be permuted, by
the same change of pins used in the original calculation. Apply a
single permutation to both endpoints, including their recovered powers
at infinity. Each endpoint pair is admissible before and after this
step. The link and the ten visible powers are stored as signed bytes
until the rational sum is complete. The endpoint JSON is streamed as a
list with extra line breaks. Its digest uses the compact list, just
as in the other calculations. Group endpoint pairs by initial link
power and carry each of those groups through the endpoint identities
including its shifted descendants. Sum matching Laurent coefficients
before the final angular integration.

## Reproduction

From this directory generate the signed scalar input, then run
the memory-bounded driver. The directory in this example keeps
the generated inputs and the larger intermediate files outside
the source tree. The cache is optional.

~~~sh
archive="$(mktemp -d)"
python3 -B scalar.py "$archive" 401
export HTF_ENDPOINT_CACHE="$archive/cache"
python3 -B signed.py "$archive/401.scalar.json" --stop reduced
python3 -B signed.py "$archive/401.scalar.json" --resume reduced --stop prepared
python3 -B signed.py "$archive/401.scalar.json" --resume prepared
~~~

The three stages can instead be run by a single call without
`--stop` or `--resume`. Separating them allows the allocator to release
all intermediate storage. Both resumes verify the original scalar
digest and the relevant intermediate hashes.

## Historical index 401

The scalar archive has 318,226 entries with common denominator 21,600.
The fixed finite anchors are vertices $1,2,7$, the pair is $3,5$
and the spectator is $4$. Exactly 370 initial tuples have
$n_\infty=-1$. All other paired sums are nonnegative.
The high-stage systems and the coordinates left by the first
single-parent sweep are as follows.

| Sorted spectator powers | Scalar entries | Systems | Remaining coordinates |
|---|---:|---:|---:|
| $1,4,5,6$ | 141,204 | 36,787 | 9 |
| $1,3,5,7$ | 55,644 | 21,556 | 7 |
| $1,5,5,5$ | 54,850 | 14,283 | 4 |
| $1,4,4,7$ | 37,344 | 13,770 | 6 |
| $1,3,6,6$ | 16,270 | 7,963 | 2 |
| $1,2,6,7$ | 11,378 | 7,910 | 7 |
| $1,1,7,7$ | 1,536 | 1,636 | 8 |
| Total | 318,226 | 103,905 | 43 |

The pooled, promoted and [inverse spectator](inverse.md) sweeps leave
14, 4 and 0 coordinates. All 6,516,590 emitted terms pass the
strict cuts. There are 15,298 ordinary two-point products,
2,586 first-moment products, 3,938,597 independent triangle
products and 2,560,109 endpoint terms. The triangle products reduce
to 144,000 labels and 16,753 Laurent rows. After combining exact
coefficients the endpoint counts at initial powers $1$ through $7$
are respectively 32,484, 66,531, 137,612, 318,543, 476,111,
458,111 and 377,824, for a total of 1,867,216.

The [endpoint identities](endpoint_ext.md) pass in 88 blocks. The
second derivative shifts consist of 2, 19 and 119 at powers 4, 5
and 6, followed by 279 contact terms at power 7. The endpoints give
32,613 Laurent rows. Integrating the combined 49,366 rows leaves
zero diagonal remainder. Adding the two-point products gives the
[exact bare value](401.json) in the original orientation at unit
sources,
$$
 \frac{296616679553}{28158856298496000}
 +\frac{1483745671}{162956344320000}\zeta(3)
 +\frac{7901}{2619540000}\zeta(3)^2
 -\frac{2787973}{113164128000}\zeta(5)
 -\frac{23}{79833600}\zeta(7).
$$
The value multiplied by $10^{28}$ lies strictly between
$48\,693\,529\,449\,263\,510$ and
$48\,693\,529\,449\,263\,511$.
The [check](signed_check.py) adds the archived contributions and
uses the first 128 terms of Euler's transformation for the alternating
zeta series. Each forward difference in that series is between zero
and one by the integral of $e^{-t}(1-e^{-t})^j t^{s-1}/\Gamma(s)$.
The discarded transformed tail is therefore bounded by $2^{-128}$
before dividing by $1-2^{1-s}$. For other balanced source triples
apply the fifth power of the source determinant.

The [independent signed-link review](../../../../notes/reviews/2026-12-13-wagner-signed.md)
checks the first moments, endpoint assembly and both angular sums.
