# Admissible four-loop graphs in complex dimensions four and five

There are **1,798** and **10,605** unrooted graphs. Their graph forms are generically nonzero precisely when every bivalent vertex can carry a source. This gives **66,375** and **451,124** orbits of graphs with allowed nonzero source supports. For each such support there is a common integer assignment for which, at **every prescribed length at least eight**, some word in the original currents integrates to a nonzero value. The bound often drops below eight. The proof below uses a positive integral of a polynomial in the currents.

| Count up to isomorphism | Fourfold | Fivefold |
|---|---:|---:|
| Unrooted | 1,798 | 10,605 |
| All valences at most three | 633 | 4,777 |
| Cubic interactions, degree two insertion | 4,485 | 53,260 |
| Cubic interactions, degree three insertion | 3,388 | 27,097 |
| Cubic interactions, degree four insertion | 817 | 4,526 |
| Cubic interactions, degree five insertion | 63 | 255 |
| Total eligible insertions | 8,753 | 85,138 |

The [third-order ten-dimensional convention](../../../taxonomy/10d-order-three/README.md#rooted-graphs-and-signs) permits a single insertion with all other valences at most three. The table precedes any theory-specific cancellation. In the cubic eight-dimensional supercharge on $\mathbb C^{4\vert1}$, the odd-diagonal identity kills cycles internal to the interactions. The resulting **63** trees match [all 63 previously integrated kernels](../../../taxonomy/8d-order-four/REPORT.md) by individual isomorphisms. The correspondence is stored in [counts.json](counts.json) in that archive's order. No cancellation among ordered Wick terms or among colors follows from an individual graph witness.

## Enumeration and completeness

For complex dimension $D=4,5$, four loops give $4D+1$ edges and $4D-2$ vertices. Admissibility in the [graph enumeration convention](../../atlas/graphs_enum.py) requires, for every set $S$ of at least two vertices, with $I(S)$ its internal edges,
$$
D(|S|-1)-1-(D-1)|I(S)|\ge0.
$$
There is equality for the full graph. The pair inequalities ensure simplicity. Deleting a vertex gives $(D-1)\deg(v)-D\ge0$, so the minimum valence is at least two. Splitting at a cut vertex would give two nonnegative left sides summing to $-1$. Thus deleting any vertex of degree $d$ leaves a connected graph of cycle rank $5-d$, and $d\le5$.

Suppress bivalent vertices, retaining all parallel chains. A loop at a single branch vertex would violate the cut-vertex condition. The remaining skeleton has $s$ vertices, $s+3$ edges and degrees from three to five, hence $2\le s\le6$. [enumerate_four.py](enumerate_four.py) lists nondecreasing degree sequences summing to $2s+6$. A row recursion generates all symmetric loopless multiplicity matrices with those degrees. It retains the lexicographically largest upper triangle under permutations preserving the degrees and requires connectivity before and after every vertex deletion. This gives **17** skeletons.

Each skeleton edge $e$ becomes a chain of positive length $\ell_e$. Deleting its interior when $\ell_e>1$ yields the inequality $D-\ell_e\ge0$. The total length fixes
$$
\sum_e(D-\ell_e)=D(s-1)-1 .
$$
For any set $Q$ of at least two branch vertices the exact remaining tests are
$$
\sum_{e\in I(Q)}(D-\ell_e)\le D(|Q|-1)-1 .
$$
Indeed, a whole internal chain contributes $\ell_e-1$ vertices and $\ell_e$ edges to the original test and thus changes its left side by $-(D-\ell_e)$. A partial chain has at most as many edges as added interior vertices, so it only increases that left side. With one branch vertex the starting value $-1$ increases by at least one. With none, every induced graph on at least two vertices is a forest, which satisfies the inequality. The pair tests exclude two direct edges. Conversely every retained subdivision satisfies all the original conditions.

Within parallel groups the lengths are sorted, then a lexicographic minimum is taken under skeleton automorphisms. Suppression recovers the skeleton and these lengths uniquely up to that action. The graph automorphism order is the length-preserving vertex group order times the factorials of multiplicities of equal lengths in each parallel group. Images of chain interiors are forced by their endpoints and the target chain, including the reversal when endpoints exchange places. Vertex orbits use both actions. The stabilizer order at a root is the graph order divided by its orbit size.

The terminal classification merges parallel edges and suppresses bivalent vertices. Reduction to two vertices gives the series–parallel case. The other simple terminals have minimum degree three and rank at most four. The four-vertex case is the tetrahedron. The five-vertex case has degrees $3,3,3,3,4$, giving the wheel. On six vertices the complement is two triangles or a hexagon.

| Terminal | Fourfold | Fourfold cubic | Fivefold | Fivefold cubic |
|---|---:|---:|---:|---:|
| Series–parallel | 317 | 24 | 1,626 | 217 |
| Tetrahedron | 622 | 108 | 3,579 | 975 |
| Wheel on five vertices | 358 | 0 | 1,815 | 0 |
| Triangular prism | 388 | 388 | 2,826 | 2,826 |
| Complete bipartite $K_{3,3}$ | 113 | 113 | 759 | 759 |

## Insertion data

Deleting the insertion and pruning all leaves leaves the cyclic part. Suppress bivalent paths here **retaining** loops and parallel edges. At cycle rank two there are two cubic vertices, giving three parallel paths or a loop at each end of a joining edge. At rank three there are four cubic vertices. Without loops these form a tetrahedron or a square with two opposite sides doubled. With one loop its base connects to a triangle with the opposite edge doubled. Only these cases occur.

| Root degree | Interaction cycles | Remaining type | Fourfold | Fivefold |
|---|---:|---|---:|---:|
| 2 | 3 | Tetrahedron | 3,156 | 35,588 |
| 2 | 3 | Doubled opposite sides | 1,275 | 16,484 |
| 2 | 3 | One self-loop after suppression | 54 | 1,188 |
| 3 | 2 | Three parallel paths | 3,156 | 24,855 |
| 3 | 2 | Two joined loops | 232 | 2,242 |
| 4 | 1 | Cycle | 817 | 4,526 |
| 5 | 0 | Tree | 63 | 255 |

There are $3(4D-3)-2(4D+1)+d=4D-11+d$ external outputs at ordinary cubic vertices. Exactly the ordinary bivalent vertices have these slots. Their momenta balance the insertion momentum, so the full source support is the union of the bivalent vertices and the root.

The function `rooted(D,g,vertex)` is the operation of moving the insertion to the last label and restoring sorted edge order with each edge oriented from lower label to higher. For vertex permutation $\pi$, edge permutation $\tau$ and direction multipliers $\epsilon_e$, the density sign is
$$
\operatorname{sgn}(\tau)^{D+1}
\left(\operatorname{sgn}(\pi)\prod_e\epsilon_e\right)^D .
$$
Each marked edge also transports its direction multiplier. The [orientation conventions](../../../../code/htk/CONVENTIONS.md) derive this sign by comparing grounded incidence determinants and the order of the time differentials. All **93,891** insertion orbits are checked by resolving the transported Kirchhoff system and comparing the signed cofactors.

## Necessary and sufficient support

Use the original reduced edge-by-vertex incidence $B$, positively oriented integral cycle matrix $C$ with four rows, ordered positive resistances $t_e$ and balanced vertex sources $\lambda$. With the last vertex omitted in the first equation the currents $y$ solve
$$
B^{\mathsf T}y=\lambda,\qquad C\operatorname{diag}(t)y=0.
$$
The matrix of the current forms, with component first and cycle second, is
$$
\Psi_{(i,a),e}=C_{ae}y_e^i,\qquad \Psi t=0 .
$$
A bivalent vertex with zero source has equal currents on both edges in the path direction and equal cycle columns in that direction. The corresponding columns of $\Psi$ coincide in any edge orientation. The difference of the two coordinate vectors is a second kernel vector independent of positive $t$. Every maximal minor vanishes, hence every current word multiplies a zero form.

Conversely [witness.py](witness.py) takes $t_e=2^e$ in zero-based sorted edge order. On an increasing support of size $m$, the first $m-1$ rows have entry $1+$ the first four bytes of the SHA-256 of the text `0/{D}/{m}/{i}/{j}`, read big-endian and reduced modulo $1009$. The indices $i,j$ start at zero. The last row is the negative sum of the others. Every other vertex carries exactly zero. The hash merely specifies small integers. Exact arithmetic modulo the prime $1000000007$ checks rank $D$ of these source rows, invertibility of the stacked equations, every individual current entry and the cofactor of $\Psi$ omitting the last edge. The latter two tests require **nonzero** residues. Reduction commutes with these operations because the denominator is invertible, so the same nonvanishings hold over the rationals.

| Tests | Fourfold | Fivefold |
|---|---:|---:|
| Minimum bivalent supports | 1,798 | 10,605 |
| Additional nonbivalent insertion representatives | 4,268 | 31,878 |
| Nonzero maximal minors | 6,066 | 42,483 |
| Nonzero individual currents | 412,488 | 4,460,715 |

Every larger support has an explicit witness as well. Start with the minimum support assignment and add a vector with every entry $1000000007$ at each extra vertex. Subtract their sum at the final bivalent vertex. The modular equations are unchanged and every desired source is nonzero. This proves sufficiency, and nonvanishing persists on a nonempty Zariski open set of balanced sources on every allowed support.

For the complete support census, bivalent vertices are mandatory and the $s$ branch vertices can be marked independently. [masks.py](masks.py) takes the smallest binary representative of each orbit under the length-preserving branch group and records the full stabilizer order, checking the sum of orbit sizes against $2^s$ on each graph. The resulting [support certificate](masks.json) distinguishes arbitrary source markings from distinguished cubic insertions.

| Total supported vertices | Fourfold | Fivefold |
|---|---:|---:|
| 8 | 633 | 0 |
| 9 | 4,205 | 0 |
| 10 | 12,785 | 0 |
| 11 | 20,183 | 0 |
| 12 | 18,194 | 4,777 |
| 13 | 8,577 | 31,623 |
| 14 | 1,798 | 91,464 |
| 15 | 0 | 138,904 |
| 16 | 0 | 119,544 |
| 17 | 0 | 54,207 |
| 18 | 0 | 10,605 |
| Total | 66,375 | 451,124 |

## From the determinant to integrated nonvanishing

Take any of the preceding rational witnesses. For each cycle column $C_e$ set $u_e=C_e^{\mathsf T}C_e$, positive since there are no bridges. With $U=\det(C\operatorname{diag}(t)C^{\mathsf T})$ define the polynomial in original currents
$$
P(y)=\det\begin{pmatrix}u\\\Psi\end{pmatrix}.
$$
By the radial cofactor identity the original density on $\sum_e t_e=1$ is $P(y)/(U^D\sum_e u_et_e)$. The maximal minor test implies $P(y)\ne0$ at the witness, after rescaling the times to the simplex. In the positive simplex orientation,
$$
\int P(y)\,\Omega_\Gamma=
\int_{\sum_e t_e=1,\ t_e>0}
\frac{P(y)^2}{U^D\sum_e u_et_e}\,dt_0\cdots dt_{4D-1}>0 .
$$
The integrand is strictly positive on an interior neighborhood. Absolute convergence holds term by term by the [original-current cube formula](../../holomorphic-cube-api/README.md). This establishes a nonzero integrated combination even when the density changes sign.

For a sharper length bound let $R$ be the dimension of the span of the symmetric squares $C_e C_e^{\mathsf T}$. These agree along each chain, so $R\le s+3\le9$. [certificate.py](certificate.py) computes their exact rank on each skeleton, which is invariant under change of cycle basis and subdivision. Write $y=y^0+C^{\mathsf T}X$ with $y^0$ the tree flow solving the fixed source equation, zero on cotree edges. With a fundamental cycle basis adjusted by the orientation sign, $X$ consists of the four cotree currents up to those signs. Split the determinant into columns of
$$
\begin{pmatrix}0\\\Psi(y^0)\end{pmatrix}
+
\begin{pmatrix}u\\\Psi(C^{\mathsf T}X)\end{pmatrix}.
$$
Each column of the second matrix is the image of $C_e C_e^{\mathsf T}$ under the same linear map taking its trace and its products with the columns of $X$. Selecting more than $R$ such columns gives zero. One selected column must supply its top entry, leaving degree at most $R-1$ in the cotree currents. Hence a monomial of length at most $R-1$ integrates nontrivially. The following bounds count graphs, with the same bound valid on all their allowed supports.

| $R-1$ | Fourfold | Fivefold |
|---|---:|---:|
| 4 | 3 | 5 |
| 5 | 50 | 149 |
| 6 | 413 | 2,011 |
| 7 | 831 | 4,855 |
| 8 | 501 | 3,585 |

For any **exact** length $L\ge R-1$, raise each term to length $L$ by multiplying by copies of the signed sum of currents at one bivalent vertex divided by its nonzero source in the chosen component. This is identically one by incidence. After expansion some length-$L$ monomial has nonzero integral. Only the four cotree edges and at most two further edges are needed. Moreover, for any prescribed original word $M(y)$ of length $k$, replacing $P$ in the integral by $M^2P$ still gives strict positivity by the simultaneous nonzero current tests. Thus a word extending $M$ exists at every length at least $2k+R-1$. These conclusions concern existence of integrated words, furnishing no assertion about a specified bare coefficient or a restriction to insertion edges.

## Replay and file format

Use Python 3.10 or newer. The pure enumeration and support orbits use the standard library. The determinant and archive replay additionally use python-flint and NetworkX with its VF2++ isomorphism routine.

```bash
python -B enumerate_four.py
python -B certificate.py
python -B masks.py
```

The latter two commands compare the recomputed results to the checked-in files. `--write` regenerates the corresponding receipts. See also the [independent Burnside and grounded-potential calculation](../../../../notes/reviews/2026-12-13-high-four.md).

The [compact catalogue](catalogue.json.gz) contains a shared skeleton table and zero-based lists for each dimension. A skeleton stores the branch count, the ordered endpoint pairs with multiplicities and the reduced terminal. Each graph row stores its skeleton index, chain-length digits, automorphism order, vertex-orbit string and deleted-root type digits. Starting at the branch count, assign consecutive interior labels along each chain in stored order from its lower to its higher endpoint. Sort all individual edges after orienting them by increasing vertex label. The orbit character at vertex $v$ is ASCII 65 plus the smallest label of that orbit. The type digits index the embedded type table in order of increasing eligible orbit representative.

```python
from certificate import load
from enumerate_four import rooted
from masks import masks

for graph in load(5):
    supports = list(masks(graph))
    for insertion in graph["roots"]:
        moved = rooted(5, graph, insertion["vertex"])
```

The [count receipt](counts.json) includes SHA-256 digests of the uncompressed catalogue and of each expanded graph, support cofactor and transported insertion stream. It includes reciprocal stabilizer sums and counts with all vertex labels free, insertion distinguished when present.
