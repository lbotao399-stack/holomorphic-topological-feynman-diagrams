# Four polynomial identities for the complete fourth-order equation

Use the [strict relative equation](../README.md#the-fourth-coefficient) with unit coupling. For an eleven-input candidate $C\in S^{11}_{35}$ write $Z=R_4-QC$. All the simultaneous cutoffs, the ten Ward equations and closure of this difference matter. Here is an exact criterion using only **five forms and seven vectors**. There is one polynomial family per row. The hard polarizations are all prescribed.

| Soft $X_2$ | Soft $F_1$ | Hard $X$ | Hard $F$ | Degree bound |
|---:|---:|---:|---:|---:|
| 0 | 4 | 7 | 1 | 16 |
| 1 | 3 | 6 | 2 | 15 |
| 2 | 2 | 5 | 3 | 14 |
| 3 | 1 | 4 | 4 | 14 |

**Theorem.** $QC=R_4$ on the full space if and only if $Z$ vanishes identically on these four families. This criterion also works on the [remaining equation](../rank-four/kernel.md) after the two subtractions there. The four families still have variable arguments. The rank certificates here compute the detecting maps, leaving the evaluation and boundary test of the physical right hand side open.

## The four tests

Take arbitrary minimum jets as in the [soft insertion proof](../soft/). Use eight hard covectors $p_0,\ldots,p_7$ with zero sum. Write $e^i=p_i$, $0\le i<5$, on the open where these form a basis. Denote its dual vectors by $e_i$. In each row of the table use the following eight rows in order, with vectors first and potentials last.
$$
 \begin{pmatrix}
 0&2&3&5&7\\
 6&0&4&3&1\\
 3&-2&0&4&5\\
 1&2&3&0&4\\
 2&5&7&8&0\\
 0&3&5&1&6\\
 1&11&17&2&13\\
 7&19&23&29&4
 \end{pmatrix}
$$
A potential row gives the covector $\alpha_i$ with those components in the covector basis. Use the wave $p_i\wedge\alpha_i$. A vector row gives $v_i$ with those components in the dual basis. Use $v_i$ for $i<5$ and
$$
 p_i(e_0)v_i-p_i(v_i)e_0
$$
for later vector rows. In all cases the vector is transverse.

There are two convenient ways to use the free arguments.

* Vary the full frame. One soft form may then be fixed to $z_1 dz_1\wedge dz_2$ as proved in [the first-jet test](../soft/#one-first-jet-detects-a-closed-defect-at-every-order).
* Fix the first five momenta to coordinate covectors, leaving the ten entries of $p_5,p_6$ free with $p_7=-\sum_{i=0}^6p_i$. Keep **all** soft arguments multilinear. Indeed a simultaneous scaling of hard momenta makes the first five have unit determinant, then an $SL_5$ transformation gives the coordinate frame. Under scaling each row and the homogeneous symbol change only by nonzero scalar factors. The degree bounds in the table are in these ten entries. With potential polarizations, the original degree is $(35+24+5)/2=32$. Four soft slots consume eight and the first five hard slots at least ten. Each projected hard vector after position four contributes one additional power. This gives $32-8-10+2,32-8-10+1,32-8-10,32-8-10$.

## Why a single polarization per row works

Proceed in order of increasing number of soft vectors. Every soft $F_1$ gives a linear vector under the test action of a constant form and vanishes by the cutoffs. Every soft $X_2$ gives a linear form, covered by the preceding row **once the preceding row is known to vanish on all hard inputs**. Thus the hard functional for the current row obeys homogeneous Ward equations. We prove vanishing for all its hard inputs of the appropriate parity. The [soft theorem](../soft/#four-leading-slots) then proves the assertion.

At any list in a dense open, permute the eight momenta and rebuild the tests in the new order, including their first five basis covectors. Each value follows from the same polynomial identity, up to the overall Koszul sign of bringing the slots back. The following calculation proves that these tests span the entire parity component of the quotient by the ten Ward actions. It makes no assumption of slot symmetry **at fixed momenta**.

## The Clifford space and its quotient

Work over a field of characteristic different from two. On a hard slot at covector $p$ put $W=\ker p$. The test module is $W\oplus W^*$ with vectors odd and potentials even. The [two blocks of the test action](../ward/#test-actions) of a constant form $f$ are
$$
 u\mapsto-\iota_u f\bmod p,\qquad
 \alpha\mapsto(f\wedge p\wedge\alpha)^\sharp .
$$
They depend only on the restriction to $W$. The anticommutator with the action of $g$ is the coefficient of $p\wedge f\wedge g$ in the volume. This is a split pairing on the six coordinates of $\Lambda^2 W^*$. In the code choose the first nonzero coordinate $p_k$ and index $j\ne k$ in increasing order. Use the basis of $W$ given by the original coordinate vectors $e_j-(p_j/p_k)e_k$. In this four-dimensional basis record the entries
$$
 (f_{01},f_{02},f_{03}),\qquad
 (-1)^k p_k (f_{23},f_{31},f_{12}).
$$
The pairing is now the cross pairing of the two triples. This calculation is in a fixed original frame even when the eight tests are constructed in a permuted frame.

The eight-slot space of Clifford generators is the orthogonal sum of eight such spaces, of dimension 48. The action has the tensor signs from preceding odd slots. The test module of dimension $8^8=2^{24}$ is the spin module. Indeed for a split space of dimension $2d$ the coordinate contractions and exterior multiplications on an exterior algebra on $d$ letters generate every matrix unit, by projecting on the vacuum and then using ordered words. Ordered words span the algebra in dimension at most $2^{2d}$, so the representation is the full matrix algebra. Here $d=24$.

The ten total operations span an isotropic space $T$ by momentum balance. Their independence follows already from restricting to the first five coordinate hyperplanes. Divide the spin module by the sum of their images. Taking the directions in $T$ as ten exterior multiplications shows that the result is the spin module for $T^\perp/T$, with $24-10=14$ exterior letters. Each parity has dimension $2^{13}=8192$. The [independent triangular calculation](../ward/#a-minimal-frame-at-fixed-hard-momenta) gives the same count.

In [spin.cpp](spin.cpp), row reduce $T$ with ten pivots among the first 24 columns, exchanging hyperbolic partners and permuting pairs as needed. For a vector orthogonal to $T$, clear these ten coordinates by subtracting the pivot rows. The ten paired coordinates are then determined by orthogonality, and do not contribute to pairings between two cleared vectors. Deleting the ten pairs therefore gives the split coordinates on $T^\perp/T$.

## Computing a projected column without building the spin module

Each nonzero product test has a 24-dimensional isotropic annihilator $L$. In a vector slot take the three-dimensional space $\Lambda^2\operatorname{Ann}(u)$, where the annihilator is in $W^*$. In a form slot take $\alpha\wedge W^*$. The action formulas give zero in each case. The direct sum is already maximal isotropic.

Keep tests where pairing $L$ with $T$ has rank ten. Then the image of the product in the quotient is nonzero. Indeed apply the ordered product of a basis of $T$, then apply ten dual generators in $L$ in reverse order. Commuting them through gives the initial test back, whereas the first product would kill any element of the sum of images. Its quotient annihilator is the projection of $L\cap T^\perp$, a 14-plane since $L\cap T=0$. The code calculates this intersection by eliminating the ten pairing columns before clearing the ten pivots of $T$.

Choose a single split frame for the reduced space for each hard form count. In coordinates $(x,y)$ for the two halves, optionally exchange the first pair and apply $(x,y)\mapsto(x+yS,y)$ with a fixed skew matrix $S$ from the code. Both are isometries. On the open where the first half of the projected annihilator is invertible it row reduces to $(1,M)$ with $M$ skew. Pick the exchange once at the first successful pairing and keep it unchanged, discarding tests outside the chart.

Represent the first half by contractions and the second by exterior multiplication. The common null line of these fourteen operators has the representative
$$
 \exp\left(-\sum_{i<j}M_{ij}\,e_i\wedge e_j\right)
$$
in the exterior algebra on the fourteen reduced letters. Here $e_i$ denotes an exterior generator in this paragraph only. Contraction gives minus multiplication by the corresponding row, and multiplying by the inverse exponential reduces the kernel equations to all contractions being zero. Thus the chart belongs to a single parity, possibly exchanged with the original grading by the frame. Up to a fixed sign $(-1)^{|J|/2}$ per coordinate, the even components are the principal Pfaffians on even subsets $J$. A common change of basis, these signs and a nonzero rescaling of each test do not change rank.

The code drops bit zero of an even subset to index exactly 8192 entries. It expands along the least remaining index $i$. If $j_1<\cdots<j_{2b-1}$ are the other indices, the recurrence is
$$
 \operatorname{Pf}(M_J)=\sum_{r=1}^{2b-1}(-1)^{r+1}M_{i j_r}
 \operatorname{Pf}(M_{J\setminus\{i,j_r\}}),\qquad
 \operatorname{Pf}(M_\varnothing)=1.
$$

## Exact minors

Use the first five coordinate covectors and
$$
 p_5=(3,7,11,17,31),\quad p_6=(5,13,23,43,67),\quad
 p_7=(-9,-21,-35,-61,-99).
$$
In zero-based lexicographic order of permutations take index $10007i\bmod 40320$ from $i=0$ up. Skip singular frames, zero tests, deficient pairings and singular graph projections. The [receipt](replay.log) is over the prime field of order 251.

| Hard forms | Exchange | Permutations tried | Columns | Rank |
|---:|---:|---:|---:|---:|
| 1 | 0 | 8372 | 8192 | 8192 |
| 2 | 1 | 8373 | 8192 | 8192 |
| 3 | 0 | 8378 | 8192 | 8192 |
| 4 | 1 | 8380 | 8192 | 8192 |

Only nonvanishing of a maximal minor is used. Equivalently, over this field the original tensors together with the ten images span the whole indicated parity. All those original spanning columns are rational at this specialization with denominators prime to 251. A nonvanishing maximal minor therefore lifts in characteristic zero and persists on a dense open. This reasoning requires no assertion that a deficient modular rank would be the characteristic-zero rank. The balanced injection in [the soft proof](../soft/#insertion-and-simultaneous-cutoffs) extends the identities to all hard momenta.

Run from this directory with Bash, GCC with C++17, Python 3 and CPU NumPy using ordinary IEEE binary32 matrix products, for instance OpenBLAS.

~~~sh
bash replay.sh 2>&1 | cmp - replay.log
~~~

The [elimination](rank.py) reduces to centered residues after blocks of at most 256 terms. Every partial dot product including an initial entry is bounded in magnitude by $256\cdot125^2+125=4\,000\,125<2^{22}$. All integer products and sums are represented exactly. In reducing modulo 251 the quotient has magnitude below $2^{14}$. The division error is at most $2^{-11}$, strictly below $1/502$, the minimum distance of an integer divided by 251 from a half-integer. Each nearest-integer reduction is therefore exact. Use ordinary single precision without reduced-precision accelerators. The script checks the pivot identity matrix in each block.

## Evaluating the equation

[rows.py](rows.py) constructs actual conserving inputs in the coordinate frame and assembles the left hand side on any supplied eleven-input polarized symbol. In Python use `waves = tests(a, soft, p5, p6)`, with $a=0,1,2,3$ as in the table. Supply four pairs of covector and vector or potential, with soft vectors first. A wave has fields `vector, p, v`. The last component is a vector when the flag is true and a potential otherwise. The last hard slot is always a form. Its momentum absorbs the four independent soft variables exactly. `boundary(waves, C)` computes the coefficient of $t_0^2t_1^2t_2^2t_3^2$ in $QC$. The callback receives the ordered tuple and returns a polynomial over the supplied ring. `defect(waves, R4, C)` returns the corresponding coefficient of $R_4-QC$ when supplied with both evaluators. Use the same scaling for both. Conversion to unscaled homogeneous polynomial fields multiplies both sides by $2^a$.

The [source fusion convention](../../third-order/uniqueness/brackets/jets.hpp) places the output of the ordered pair first. For momenta $p,q$ and polarizations $u,v$ the three cases are
$$
\begin{aligned}
 (X,X)&\longmapsto p(v)u-q(u)v,\\
 (X,F)&\longmapsto \big(v(u)q-q(u)v\big)\quad\text{as a potential},\\
 (F,F)&\longmapsto(p\wedge u\wedge q\wedge v)^\sharp .
\end{aligned}
$$
The fused momentum is $p+q$. For mixed slots the order is exchanged if necessary with no sign. The permutation sign counts the crossings of vector slots alone. There are $\binom72+7\cdot5=56$ terms evaluating $C_5$ and $\binom52=10$ evaluating $C_3$. Individual fusions can have lower soft powers, so recoil is retained until coefficient extraction. The [replay](rows.log) tests all 66 fusions and all 220 polarized Jacobi triples per family over the polynomial ring, testing the field strength in a form output. It does not supply an evaluator of the marked graph or the third primitive.

A finite interpolation option is the nonnegative integer simplex of total coordinate sum at most the degree bound in the first table, for the ten hard parameters. The binomial basis indexed by this simplex has a unit triangular evaluation matrix by componentwise order. This applies separately for every soft tensor entry. The [span checks](../soft/check.py) allow the soft tests to be taken from finite lists as well. No enumeration of that entire grid is used in the rank proof.
