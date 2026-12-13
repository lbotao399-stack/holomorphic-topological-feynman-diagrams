# Complete bare values on the first eight-vertex bulk3 family

The [table](path_bare.csv) gives all 117 outstanding bare integrals on V8_1. Each row uses the actual directed graph from the [five-loop list](../fiveloop/enum_d3.json), in zero-based order. The three additional V8_1 cases in the [angular routes](routes.json) were already zero. At source sites 8, 9 and 10 take the three coordinate rows, and at site 11 take their negative sum. At arbitrary balanced rational sources on the four sites multiply the table by
$$
 \det(\lambda_8,\lambda_9,\lambda_{10})^5.
$$
This follows from [the five cycle blocks](README.md#current-and-orientation-conventions), including on the singular locus. The columns labelled 1, z3, z5, z3*z3, z7 mean the coefficients of
$$
 1,\quad \zeta(3),\quad \zeta(5),\quad \zeta(3)^2,\quad \zeta(7).
$$
The [full records](path_bare.json) include the edges, cycle trees, star centers, target permutations, numerator and plane hashes, boundary terms, simple poles and signed answers. The [second evaluation](../../../notes/reviews/2026-12-13-path-bare.md) gives exact comparisons on each chart and separate real-integral checks.

## Bare values already give the entire period span

In the displayed column order the submatrix on 69, 71, 73, 76 and 97 has determinant
$$
 -\frac{52180262163362191324921871}
 {12182802167180552347995741252040104345600000000000000000}.
$$
Consequently the rational span of the **bare** values on this single family contains all five displayed numbers, even if there are arithmetic relations among them. The table gives the converse inclusion. This is true in every nonsingular rational frame by the common determinant factor.

There is also an all-orders consequence in the unit frame. Slots 14 and 15 on these same five graphs are the incoming edges $7\to11$ and $10\to11$. For each component their two currents sum to one by the conservation equation at 11. For any prescribed ordered list of components, multiply the corresponding sums and integrate against the signed bare density. This expresses each of the five independent coefficient rows as a sum over choices from the **same two edge slots** at every insertion. The general [angular theorem](README.md) gives the reverse inclusion for such words. Thus these two slots alone attain the full span at each length for each ordered component list. This deduction does not give the individual first-current tensors.

## Signed series and complementary minors

The [generator](path_bare.py) starts with the signed full $24$ by $24$ linear minor of the original resistance numerator at level eight. For a series chain with powers $p_e$ in ordinary measure the integrated monomial in its total length $R$ is
$$
 R^b\,\frac{\prod_e p_e!}{b!},\qquad b=\sum_e(p_e+1)-1 .
$$
The formula is the simplex integral after writing each length as $R$ times a share. The spanning-tree polynomial depends on the chain only through the sum. The program streams monomials in lexicographic order. For each nontrivial chain it clears a common $7!$, checking $b<7$. At graph 175 the two-segment coordinates are instead $R$ and the second length $s$. A term $R^a s^d$ contributes $R^{a+d+1}/(d+1)$. This chart gives 11,215,817 terms before the share integral and 287,206 after it.

For large determinants the [complementary expansion](path_minor.py) stops the subset recursion with five or ten rows still to place. A perfect matching first allows block-triangular factorization when available. At each step expand along a row with few columns shared between the used rows and the remaining rows. Discard any prefix omitting a column absent from the suffix. The exponent of the prefix sign increases by the number of remaining rows smaller than the chosen row and the number of earlier columns larger than the chosen column. For a surviving column set $S$ the additional sign when appending the complementary minor in increasing order is
$$
 (-1)^{\#\{(i,j):i\in S,\ j\notin S,\ i>j\}} .
$$
This counts precisely the remaining cross inversions. The smaller determinant supplies all permutations within the suffix. The certificate includes two direct checks against the original density per graph.

### Integrating before collecting at 202 and 203

The numerator on these two graphs admits a smaller intermediate representation. Substitute $R(1-u),Ru$ on each of four divided chains. The degree of **every minor** in any one share is at most four. In the full linear matrix let $c$ denote the common five-entry cycle column on a pair, after orienting both segments in series. Write $b_e$ for the same column augmented by the three particular flows. A row is indexed by a null tensor $N$ satisfying $c^{\mathsf T}N b_e=0$ on each of these edges. Its contribution in matrix position $(r,s)$ is the length times $(N b_e)_r c_s$. Varying the share therefore gives a row proportional to
$$
 N(b_2-b_1)\otimes c,\qquad c^{\mathsf T}N(b_2-b_1)=0 .
$$
The space of such rows has dimension at most four. Omitting a matrix position or taking a submatrix cannot raise the rank. Multilinearity proves the degree bound.

For the first share, if the two complementary determinants have coefficients $a_i,b_j$ in that share, compute their integral directly as $\sum_{i,j}a_i b_j/(i+j+1)$. Integrate the remaining three shares by evaluating polynomial antiderivatives at one with zero constant. Each denominator divides $9!$ since even a product of two degree-four minors has degree at most eight. The independent Jacobian factor $R$ for each share is then applied once. In these two cases the numerator hash records the integrated coefficients before the four $R$ factors, multiplied by $(9!)^4$. The two unintegrated point tests instead use fresh integer determinants. The [independent cubatures](../../../notes/reviews/2026-12-13-path-bare.md) test the integrated expressions in the terminal chart.

## Terminal evaluations

| Number | Terminal | Operation |
|---:|---|---|
| 51 | Z5 | Two unmarked stars and the three-link convolution |
| 31 | V7_2 | One star and two path factors |
| 22 | V7_0 | One star and two path factors |
| 12 | V7_2 with edge 05 | One star, reciprocal lengths and two path factors |
| 1 | Six-vertex dual path | No unmarked star, endpoint integration |

The [star change of variables](../bulk3-star/README.md) includes the full sum for every perimeter power and the parallel beta integrals. The program tests the whole set of spanning trees for each subsequent edge map. For a direct map the target Schwinger powers are unchanged. For a complementary one replace each power $a$ by $8-a$ on the matched edge, as in the [gluing formula](README.md#exact-gluing-and-evaluation).

The extra edge 05 on the 12 reciprocal targets joins the two vertices fixed a unit distance apart in the [paired layout](../zigzag-angular/paired.py). With the original eleven slots followed by 05, the path order is
$$
 (5,4,6,0,1),\quad(8,7,9,2,3),\quad 10,\quad 11 .
$$
For target position powers $\beta_j$ this last edge gives the factor $\Gamma(\beta_{11})$ and its distance power is one. Keep its power in every convergence test, and insert the gamma factor before grouping the two spectral shapes. Graph 163 requires the [endpoint identities](path-end/README.md), including the unit-power divergence calculation. Two different choices of endpoint functions give the same answer there. The common final integration uses the single-valued primitive on the plane, retaining all boundary and simple-pole terms.

## Reproduction

From this directory with Python, python-flint and NetworkX, the first command checks the recorded routes, table, exact signs and determinant. The other commands rebuild the underlying integrals and verify the intermediate hashes. Use a fresh directory for a complete replay. Individual indices may follow the directory argument. Files are written atomically and an interrupted run can resume from the saved scalar record. For long runs the shell loop starts a fresh process for each graph, releasing all cached moments between graphs.

~~~sh
python -B path_table.py
for i in $(python -B -c 'from path_bare import routes; print(*sorted(routes()))')
do
    python -B path_bare.py /tmp/path-original "$i" || exit 1
done
python -B path_table.py /tmp/path-original
~~~
