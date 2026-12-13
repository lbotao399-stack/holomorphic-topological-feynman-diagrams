# Matching a prescribed physical representative

**Theorem.** Normalize one-flavour Berezin integration by dividing by $2!$. At physical rank two every centered quantum completion of the threshold trace polynomial, homogeneous in the [original charges](../../threshold-quantum/REPORT.md), is the exact image of a quantum cycle with the [same 8,610-term classical lift](README.md). This includes the four [archived coefficients](../../threshold-quantum/s6_O_exact.json). Stabilization gives the identical statement with $(2!)^k$ as divisor at every $k\ge1$.

Centered means that the answer is unchanged under adding arbitrary scalar matrices to the letters. The leading trace polynomial is $-\mathcal O_0/16$ in the [Pauli normalization](../../threshold/README.md#the-three-fermion-calculation). This is precisely the sum used by [the archived solver](../../threshold-quantum/s4_chain.py) in `O0_poly`. Multiplying all orders and the input lift by $-16$ gives the result for $\mathcal O_0$ in that normalization.

## A centered starting point

Use the construction in [the one-flavour proof](README.md) with the following change to its bilinear $T_1$ only. For each of the two terms replace
$$
 \operatorname{tr}(UV)\quad\text{by}\quad
 \operatorname{tr}(UV)-\tfrac12\operatorname{tr}(U)\operatorname{tr}(V).
$$
Both added products are closed. On each central letter the tree variation vanishes by cyclicity, and a positive fan differentiating one of these traces has a central spoke in a commutator. Thus all equations for the primitive continue to hold.

After taking the Berezin image only its zero-antifield terms matter. The marked products do not act on the endpoints. This leaves the centered bilinear, the cubic $\operatorname{tr}(\beta_2\beta_1^2)$ and centered quadratic traces with their cyclic rotations. The cubic is centered because the three letters are odd and $\operatorname{tr}(\beta_1^2)=0$. The common-root terms also start from centered insertions. Differentiation of a centered insertion, translation of its jets, and contractions between such insertions preserve independence of the central variables. A surviving physical field on a cubic interaction vertex has zero central part in its contraction by the commutator. Consequently the image of the starting lift is centered at every order.

For order $r=1,2,3,4$ the three odd-coordinate counts, the two jet counts and the physical word length of the image are
$$
 (4-r,4-r,4-r;r,r),\qquad 7-r.
$$
In fact the order-$n$ marked product has $n$ cubic vertices and $2n$ physical contractions, changing length by $3n-4n=-n$. In the common-root homotopy there are $n-1$ cubic vertices and $2n-1$ physical contractions, giving $-n-1$ on eight input letters. Both operations lower each odd count by $n$. The [current integral](../../../../../sources/LLC_main.tex#L3021) has $n$ chord measures, each with one current differential in both directions. The current solution is linear separately in the corresponding external momenta. The measures thus add $n$ derivatives in each direction while every derivative on contracted input letters is restored by its current insertion. This proves the jet count, also for the two-mark graphs with the same number of chords.

## Exact ranks at the coefficient lengths

Take the physical traceless complex and keep the above five charges fixed in row $r$. The outgoing map is $Q_0$ on length $7-r$. The incoming and preceding maps start one and two letters earlier. The products used here have centered quadratic generators, possibly with arbitrary jets allowed by the row. All ranks below are exact over $\mathbb Q$.

| $r$ | Dimensions before, at and after | Preceding rank used | Incoming | Incoming with products | Outgoing | Cohomology |
|---:|---|---:|---:|---:|---:|---:|
| 1 | 1000, 3213, 4533 | 130 | 870 | 1042 | 2171 | 172 |
| 2 | 2210, 6340, 9530 | | 1929 | 1929 | 4411 | 0 |
| 3 | 388, 1907, 2542 | 59 | 329 | 510 | 1397 | 181 |
| 4 | 11, 29, 51 | | 10 | 10 | 19 | 0 |

The [calculation](prescribed.py) counts singlets by weight-zero minus weight-one multiplicity in the colour Cartan grading. It constructs products of quadratic and cubic traces in matrix entries with the parity of each actual Taylor letter. The number of independent columns modulo $2147483647$ reaches each Cartan count, so these columns also give rational bases. For each pair of letters the script computes the tree variation in **free cyclic words** with graded rotations. It eliminates those columns over the rationals and clears denominators. It then enumerates all products of these closed quadratic generators in the two even lengths. The order-one row uses 96 distinct generators giving 388 nonzero product candidates. The order-three row uses 222 generators giving 204 nonzero candidates.

The script tests the incoming columns, incoming columns augmented by those products and outgoing columns on independent matrix coefficients. Each nonzero minor modulo the prime is a rational rank lower bound. The augmented columns are rational cycles. The augmented and outgoing lower bounds sum to the exact middle dimension in every row. At the two even lengths the preceding and incoming lower bounds also sum to the dimension before. Hence all ranks in the table are forced and the products span the cohomology.

### Free quantum representatives

The quadratic generators are closed already as free quantum traces with empty trace set to two. Their classical variations were tested before evaluation, and the centering terms are separately closed. For a two-spoke fan, the trace-dual completeness identity gives, with the commutators acting on the colour generators and with the output fields in the indicated order,
$$
 \sum_{a,b}\operatorname{tr}(t_a t_b)
 \operatorname{tr}([t^b,[t^a,U]]V)
 =2\big(N\operatorname{tr}(UV)-\operatorname{tr}(U)\operatorname{tr}(V)\big).
$$
Here $t^a$ is trace-dual to $t_a$. Thus the free first variation at $N=2$ is itself a linear combination of centered quadratic traces. These are independent modulo graded cyclicity after evaluation on traceless two-by-two matrices. Distinct unordered letter pairs have distinct multidegrees and on each permitted pair the trace metric is nondegenerate. The repeated odd case is already zero by cyclicity.

The [exact Taylor fan](../../threshold-quantum/qn.py) vanishes on every one of the indicated generators, tested on full component polynomials with one extra jet allowed in each direction. If an odd-coordinate count is zero, this follows directly from the charge shift. By the preceding independence this establishes the free equality. Higher fans require at least three inputs. It follows by the marked Leibniz rule that every tested product has a free quantum lift given by iterated marked products. They stay centered on evaluation, by the argument for the starting point.

## Matching the coefficients

Suppose the normalized image agrees with the prescribed answer below order $r$. Both are cycles, so the desired difference at that order is a centered $Q_0$-cycle. By the table it has the form
$$
 Q_0 P+\sum_i a_i V_i
$$
where the $V_i$ are the ordinary quadratic products just tested. For $P$ take any expression by traces of traceless matrices, and write $\widetilde P$ for its free lift by replacing each letter $X$ by $X-\tfrac12\operatorname{tr}(X)1$. Denote the free marked completions of the products by $\widetilde V_i$. Add to the meson cycle
$$
 \hbar^r\Big[D(m^2\widetilde P)+m^2\sum_i a_i\widetilde V_i\Big],
 \qquad m=\bar\psi\psi .
$$
The first term is closed by the square of the gauged differential. The second is closed by the [vacuum stabilization identity](../README.md#descent-before-imposing-physical-trace-identities), including when a generator uses the top-index letter. Normalized integration intertwines $D$ with the physical differential and gives exactly the desired difference at order $r$. The later coefficients are still centered with the required charges and lengths. For the boundary term this uses the shift $1-n$ of the length under the order-$n$ fan.

After four steps no further charge is possible. This proves equality of physical cochains. It supplies a finite lifting prescription, without requiring that the first marked completion already equals the archived one. For rational targets one can take rational chains since the differential, integration, fixed leading terms and target give a finite rational linear system with a solution.

## Reproduction

Run `python -B prescribed.py` for the [rank certificate](prescribed.json). Use `--write` to regenerate it. The independent option `python -B prescribed.py --archive` reads all four rational trace lists and tests the physical equations on complete traceless matrix polynomials, without any modular reconstruction files.
