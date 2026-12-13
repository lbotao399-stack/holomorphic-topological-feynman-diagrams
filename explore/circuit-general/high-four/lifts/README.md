# Signed subdivision and the exact bare integrals

The [four-loop support theorem](../README.md) uses the [first 12,403 integrals](values.jsonl.gz) and [170 additional assignments](supplement.jsonl). For a quick lookup or direct evaluation, run from this directory.

~~~python
from bare import bare, witness
sources, coefficients = witness(4, 505)
assert bare(4, 505, sources) == coefficients
print(*coefficients)
~~~

This gives $-1/1990656000,0,0$ in the order $1,\zeta(3),\zeta(5)$. Graph indices start at zero within each dimension, in the [census](../census/README.md). The first call retrieves a nonvanishing example. The second recomputes the original integral for the supplied balanced rational rows in original vertex order. It clears denominators and uses homogeneity of degree $4D$. Direct dense inputs can have very large intermediate determinants. The archive uses the smaller parent calculations below.

## Removing four subdivision vertices at a time

Let $D$ denote the complex dimension, $t$ the positive edge resistances and $C$ the four oriented integral cycle rows in the [repository convention](../../../../code/htk/CONVENTIONS.md). The determinant of $C\operatorname{diag}(t) C^{\mathsf T}$ is $U$. Write the density as $P_D/U^{D+4}$. If $Y$ is the current, the numerator is
$$
 P_D=\frac{U^4}{\sum_j t_j}
 \det\begin{bmatrix}1\\ (C_{rj}Y_j^a)_{a,r}\end{bmatrix}_{j}.
$$
The upper row consists of ones. The degree is fifteen. For polynomiality, [the linear minor](../../../nonSP/verify/k4_periods/current_minor.py) uses constant columns $C_j\otimes(C_j,Y^0_j)$, where $Y^0$ is a tree flow, and fifteen length-linear columns. Eliminating the constant columns yields a determinant of size fifteen, with the pivot minors and column signs retained. The [direct cofactor](chart.py) independently computes its value at a positive integer point. [Column elimination](minor.py) expands a sparse column first and accumulates the signed minors on row subsets.

Suppose a base of dimension $d$ is decorated by another $4(D-d)$ bivalent vertices. Assign the latter sources in a common $(D-d)$-plane. Let $T_e$ sum the target resistances on the path over base edge $e$. In coordinates adapted to the plane, the first $d$ currents are constant along each oriented path and are the base currents in the quotient. Subtract each preceding path column from its successor in the determinant, using simultaneous differences. The differences have zero entries in the top and quotient rows. For an inserted vertex $v$ on edge $e(v)$ the remaining column has entries $C_{r,e(v)}\lambda_v^a$ in the new directions. Consequently
$$
 P_D(t)=\sigma\det[C_{r,e(v)}\lambda_v^a]_{(a,r),v}\, P_d(T).
$$
Here $\sigma$ includes column order and the change to a positive cycle basis. This identity permits arbitrary mixing of the added sources within the plane and arbitrary components in that plane at the old vertices, subject to balance. A common linear change of source coordinates multiplies the numerator by the fourth power of its determinant. The [orientation proof and independent reconstruction](../../../../notes/reviews/2026-12-13-lifts.md) compute both signs and all original current components from the edge partition.

The [parent search](parents.py) decrements four chain lengths on a cotree, tests admissibility one dimension lower and repeats while possible down to dimension three. The [frame construction](frames.py) chooses one predecessor at each stage. Each removed group is assigned $1,1,1,-3$ in its own direction. Its factor has magnitude three by unimodularity. A nonzero cofactor fixes the overall sign.

| Dimension | From three | From four | From five | First-frame zero integrals |
|---|---:|---:|---:|---:|
| 4 | 1,751 | 47 | 0 | 35 |
| 5 | 10,182 | 402 | 21 | 135 |

This needs only 170 three-dimensional, 47 four-dimensional and 21 five-dimensional parent polynomials. The compressed [frame rows](frames.jsonl.gz) list dimension, graph index, skeleton index, parent lengths, seed for the base sources, target-to-parent edge map, signed multiplier and bivalent source rows. Branch sources are zero. The [value rows](values.jsonl.gz) list dimension, graph index and the three rational coefficients. A supplement row replaces the seed by the explicit parent bivalent rows and appends the three coefficients as one list. The first-frame zeros remain in the archive.

## Two exact integrations of the fibres

For a skeleton chain let $a_i$ be the number of target segments over its $i$th parent edge. Summing the segment times leaves $T_i^{a_i-1}/(a_i-1)!$ in that variable. For parent exponents $b_i$ set $\alpha=\sum_i(a_i+b_i)$. Use the normalized scalar period
$$
 S_q(\alpha_1,\ldots,\alpha_m)=
 \frac{1}{\prod_j(\alpha_j-1)!}
 \int_{L_m=1}\frac{\prod_j L_j^{\alpha_j-1}}{U(L)^q}\prod_{j<m}dL_j,
 \qquad q=D+4 ,
$$
where each $L_j$ is a chain total. If the monomial uses edge times $T_i$, the chain contributes
$$
 \prod_i\frac{(a_i+b_i-1)!}{(a_i-1)!}
$$
multiplying this normalized period. This is the Dirichlet integral at fixed $L_j$ with its denominator absorbed into $S_q$.

If the variables instead are suffix sums $Z_i=\sum_{k\ge i}T_k$, put $B_i=\sum_{k\ge i}(a_k+b_k)$. For a chain of length $l$ the factor becomes
$$
 \frac{(\alpha-1)!}{(a_l-1)!}
 \prod_{i=1}^{l-1}\frac{(B_{i+1}-1)!}{(B_{i+1}+a_i-1)!}.
$$
Indeed $T_i=Z_i-Z_{i+1}$, so integrating from the last suffix back to the first gives the displayed beta factors. The ratio is an integer because expanding the suffix powers in ordinary times gives a sum of ordinary weights with nonnegative integer multiplicities.

Each resulting scalar integral converges separately. On a set of skeleton chains of cycle rank $h$, simultaneous scaling by $x$ gives order $h$ for $U$. The tree expression bounds the currents. Omitting a cofactor column outside the set therefore forces every monomial of $P_d$ to have weight at least $4h$ on the set. Invertible linear substitution within each chain preserves that lower bound. Sparsity supplies at least $Dh+1$ edges on every proper nonempty set. The resulting weights strictly exceed $qh$. Conversely, taking all but one chain gives degree at most three in the remaining chain since deleting that chain leaves cycle rank three.

The [push-forward](collapse.py) packs these degrees in base four. With $a_i\le3$ the ordinary rising factorials are bounded in product by $5^{15}$. The suffix case uses chain factorials through $7!$ and checks the cumulative products. An absolute bound on each grouped sum is checked before signed integer accumulation. [Integration](integrate.py) uses the existing [exact scalar tables and reductions](../../assembly/periods.py). The [first pass](results.json) has 8,347,331 parent monomials and 2,075,901 nonzero grouped coefficients. The [independent scalar replay](../../../../notes/reviews/2026-12-13-primitive.md) checks all 554,237 distinct scalar requests and 23,512,666 inequalities.

## Recovering all 170 cancellations

For 135 cases, changing the cotree or moving the new bivalent vertices along their selected chains suffices with an existing parent. The remaining 35 use a four-dimensional parent with new directions formed by successive differences around a list of coordinate vectors and zero. Their raw rows are included so no search is needed. Changing where a subdivision is made changes the individual $a_i$ even when the total chain length is fixed. It can therefore break a cancellation in the Dirichlet moments. [Full recomputation](supplement.py) uses suffix coordinates for all 34 distinct supplementary parents, including split chains. The [receipt](coverage.json) records 626,512 monomials and 42,855 grouped terms.

The sign test uses the alternating zeta series divided by $1-2^{1-s}$. The $n$th Euler difference of $k^{-s}$ starting at one is the integral of $(1-u)^n(-\log u)^{s-1}/(s-1)!$ on $0<u<1$. It lies between zero and one. After 160 terms the omitted part is bounded by $2^{-160}/(1-2^{1-s})$. [Independent Euler–Maclaurin bounds](../../../../notes/reviews/2026-12-13-lifts.md) check the merged values separately.

For **arbitrary finite current words**, use the [path formula with all original edge signs](../../../../notes/reviews/2026-12-13-lifts.md#every-original-current-along-a-path) before integrating fractions. Each additional current raises the pole by one and adds one tree complement, keeping every strict inequality. The [integer-pole theorem](../../k5-boundary/four_dimensions.md#the-four-loop-cores-and-sharpness) gives the same three-constant upper bound. The archived triples here are bare evaluations. The [support theorem](../README.md) proves existence of nonzero inserted words at every length.

## Reproduction

From this directory use Python 3.12, NumPy, python-flint and the repository graph dependencies. Use a fresh temporary directory for a full rebuild. Reusing a directory resumes completed parent, contracted and skeleton files. No large temporary numerator is needed from the repository.

~~~sh
work=$(mktemp -d)
python3 -B frames.py
python3 -B minor.py "$work"
python3 -B tails.py "$work"
python3 -B collapse.py "$work"
python3 -B integrate.py "$work"
python3 -B supplement.py
python3 -B bare.py
python3 -B ../../../../notes/reviews/2026-12-13-primitive.py "$work"
python3 -B ../../../../notes/reviews/2026-12-13-lifts.py
python3 -B ../../../../notes/reviews/2026-12-13-four-periods.py
python3 -B ../../../../notes/reviews/2026-12-13-all-supports.py
~~~

`frames.py` and `integrate.py` compare uncompressed bytes. The primary receipts and orientation checks use deterministic integer arithmetic. Run the [census checks](../census/README.md#replay-and-file-format) separately.
