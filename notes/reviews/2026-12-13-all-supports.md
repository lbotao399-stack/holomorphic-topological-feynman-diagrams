# Complete source supports and insertion spokes at four loops

Every admissible four-loop graph on the fourfold and fivefold has an explicit integer assignment with **nonzero integrated bare value** on every support containing the bivalent vertices. An omitted bivalent vertex forces the whole form to vanish. This is an exact criterion for existence on the prescribed support. It does not assert nonvanishing at every special assignment.

For each such graph and support the same assignment works for **every** finite list of supported vertices with prescribed current components. For each position in the list, some incident edge can be chosen so that the complete integral of the word is nonzero. In particular every eligible insertion admits nonzero words of every length using **only its spokes**. The assertion concerns graph kernels before theory-specific color and field contractions.

| Orbits up to isomorphism | Fourfold | Fivefold | Total |
|---|---:|---:|---:|
| Unrooted graphs | 1,798 | 10,605 | 12,403 |
| Graphs with nonvanishing source supports | 66,375 | 451,124 | 517,499 |
| Degree two insertions | 4,485 | 53,260 | 57,745 |
| Degree three insertions | 3,388 | 27,097 | 30,485 |
| Degree four insertions | 817 | 4,526 | 5,343 |
| Degree five insertions | 63 | 255 | 318 |
| Eligible insertions | 8,753 | 85,138 | 93,891 |

## Independent integration of all 170 replacement assignments

The [first archive](../../explore/circuit-general/high-four/lifts/values.jsonl.gz) had 170 zero rows. The [supplement](../../explore/circuit-general/high-four/lifts/supplement.jsonl) gives alternative sources at precisely those indices. The [replay](2026-12-13-all-supports.py) directly integrates all 170 assignments on the [original graphs](../../explore/circuit-general/high-four/census/README.md). It reads the target vertex sources and compares the resulting triples in $1,\zeta(3),\zeta(5)$, where $\zeta(s)=\sum_{m=1}^{\infty}m^{-s}$. The lower-dimensional graphs, their sources, the grouping of split edges and the lift scales play no part in this replay. It shares the existing [scalar-period backend](../../explore/circuit-general/assembly/periods.py). For the first archive the [earlier review](2026-12-13-four-periods.md) directly checked 21 representative integrals, including four of the original zero values.

| Target dimension | Replacement integrals | Original determinant monomials | Collected scalar terms | Augmented cofactor checks |
|---|---:|---:|---:|---:|
| 4 | 35 | 282,976 | 5,708 | 70 |
| 5 | 135 | 1,950,229 | 37,147 | 270 |
| Total | 170 | 2,233,205 | 42,855 | 340 |

For complex dimension $D$ use the original $4D+1$ ordered edges, oriented reduced edge-by-vertex incidence $B$, positive cycle matrix $C$ with four rows, positive times $t_e$ and balanced vertex sources $\lambda$. With the last source omitted in the first matrix equation,
$$
 B^{\mathsf T}y=\lambda,\qquad C\operatorname{diag}(t)y=0,\qquad
 U=\det(C\operatorname{diag}(t)C^{\mathsf T}).
$$
Let $\Psi_{(i,a),e}=y_e^i C_{ae}$. The [fifteen-column determinant](2026-12-13-four-periods.md#direct-integration-on-the-original-graphs) computes the homogeneous degree-fifteen numerator $P$ in the original density $P/U^{D+4}$. The algorithm chooses coordinates anew for each target. Pick four edges on different chains with unimodular cycle submatrix $F$ and replace $C$ by $F^{-1}C$, adjusting the first cycle sign if $\det F<0$. This is an integral basis change of determinant one. A particular flow $y^0$ for the same sources can be made zero on the four chosen edges by subtracting $(F^{-1}C)^{\mathsf T}$ times the four flow rows there. This subtraction preserves incidence since $CB=0$. The code chooses a sparse determinant among these presentations. Every choice yields the same oriented numerator.

As a check the original incidence system is solved again in the initial cycle basis at $t_e=b^e+2b-1$ for $b=2,3$ and zero-based edge indices. With all time columns retained the exact comparisons are
$$
 \left(\sum_e t_e\right)P(t)=U^4\det\begin{pmatrix}\mathbf1^{\mathsf T}\\ \Psi\end{pmatrix}\ne0.
$$
For integration, expand each suffix power into individual choices of original edge variables. A chain of length $\ell$ with resulting exponents $h_i$ has moment $\prod_i h_i!/(a-1)!$ multiplying the chain time to power $a-1$, where $a=\ell+\sum_i h_i$. The scalar levels are $D+4$. All triples agree exactly. The [receipt](2026-12-13-all-supports.json) hashes the stream of graph indices, monomial counts, scalar counts, both numerator evaluations and the three coefficients.

## Uniform integer assignments for all supports

Take the [original source rows](../../explore/circuit-general/high-four/lifts/frames.jsonl.gz) except for those replaced in the supplement. Each assignment has its nonzero rows exactly at the bivalent vertices. The rational finite-difference bounds of the [first replay](2026-12-13-four-periods.md#signs-of-the-full-archive) apply to the whole combined table.

| Dimension | Positive | Negative | Zero | Strict lower bound on absolute value |
|---|---:|---:|---:|---:|
| 4 | 924 | 874 | 0 | $2^{-44}$ |
| 5 | 5,330 | 5,275 | 0 | $2^{-56}$ |

Given any additional set of branch vertices, assign $x$ in the first coordinate and zero in the others at each such vertex. Subtract their total at the last bivalent vertex. The bare value $p(x)$ has degree at most four since only one component block of the four-cycle matrix $\Psi$ varies and each of its four rows varies linearly.

For $j=0,\ldots,4$, each original current at $x=j$ is bounded in absolute value by $\sum_v\max_i|\lambda_v^i|+8s\le64$ for the original sources and $s$ branch vertices. The code tests this inequality on every graph. As in the [change of variables proof](2026-12-13-four-periods.md#exact-transfer-to-arbitrary-supports-and-spoke-insertions), the regular cotree-current map is injective since the currents determine a unique positive resistance ray by $\Psi t=0$. Its absolute Jacobian integral is bounded by the volume $128^{4D}$ of the enclosing box. Lagrange interpolation at $0,1,2,3,4$ therefore gives
$$
 |p(2^{-256})-p(0)|\le 31\cdot128^{20}2^{-256}<2^{-57}.
$$
Every row retains its sign.

Use $x=2^{-256}$. On each resulting vertex source with entries numbered $0,\ldots,D-1$, take the following $D$ integer entries, in increasing order of $j$,
$$
 2^{256}\sum_{i=0}^{D-1} j^i\lambda_v^i,\qquad j=2,\ldots,D+1 .
$$
Here $\lambda_v$ includes the added and balancing terms. The determinant of the unscaled Vandermonde matrix is $\prod_{2\le a<b\le D+1}(b-a)$. Changing all source coordinates multiplies the bare integral by the fourth power of the determinant of the full transformation. The replay checks that every original bivalent row before adding $x$ has all Vandermonde entries nonzero integers, including the mixed-sign replacements. Scaling makes their absolute values at least $2^{256}$. Compensation subtracts at most six from each coordinate of one row. Each newly supported vertex has all coordinates one. The exact support and balance are preserved.

The replay enumerates every [support orbit](../../explore/circuit-general/high-four/census/masks.py) and every eligible insertion. The support digest includes the unscaled transformed bivalent entries followed by each supported vertex set and its stabilizer order. Conversely a zero bivalent source forces two columns of $\Psi$ to coincide, giving a second null vector independent of the positive time vector. Hence every maximal cofactor vanishes whenever any bivalent source is missing.

## Every order of spoke insertions

Write $\epsilon_{ve}$ for $+1$ on outgoing edges and $-1$ on incoming edges. Prescribe at position $h$ a supported vertex $v_h$ and component $i_h$. With the final integer sources, incidence gives
$$
 \prod_{h=1}^k\sum_{e\ni v_h}\epsilon_{v_he}y_e^{i_h}
 =\prod_{h=1}^k\lambda_{v_h}^{i_h}\ne0.
$$
The integral of the right side against the original form is a nonzero multiple of the bare value. Expanding on the left gives a finite sum of absolutely convergent [current words](../../explore/circuit-general/holomorphic-cube-api/README.md), so at least one choice of the incident edges works. Taking every $v_h$ equal to the insertion gives the spoke restriction.

The same existence conclusion holds for an arbitrary prescribed finite list of nonzero linear functionals in place of components, allowing the frame to depend on the list. Multiply coordinate $i$ by $t^i$ at every vertex. Each functional evaluated on its designated source is a nonzero polynomial of degree at most $D-1$, because all coordinates of that source are nonzero. Some positive integer $t\le k(D-1)+1$ avoids the roots of every one of these polynomials. This diagonal transformation is invertible, so the same incidence argument applies.

Run `python -B notes/reviews/2026-12-13-all-supports.py` from the repository root to verify the receipt.
