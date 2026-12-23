# The two sides of the sourced comparison

Fix the gauge degree at fourteen on four spinors and the determinant exponent at nine. Use the [shifted bundle](bundle.md#the-bundle-of-formal-coefficients) with its evaluation on four Dirac factors. We need surjectivity on the possible degree-four transport classes and injectivity on the possible degree-five obstructions to that lifting. This includes all positive Taylor orders and the linear algebra.

## Which types are needed

Filter the transport complex by the total Lie weight $e$, counting a positive vector of Taylor order $l$ with weight $l-1$. Use the smallest weight first. On a fixed weight only brackets and the linear action remain. The coefficient has spatial type $\mu$ of size $45-e$. Write $h$ for the total number of vector fields. The split Lie algebra has positive ideal the fields of order at least two and linear subalgebra $\mathfrak{sl}_5$. Its cohomology with these passive coefficients is the relative answer tensored with the linear algebra cohomology. Indeed the linear-equivariant cochains on the ideal extend by zero on linear slots, and multiplication by the pulled-back linear cocycles realizes the entire second page. The linear algebra contributes just the exterior generators of degrees three and five in the range needed.

Use [passive degree four](passive.md), [degree five](fifth.md) and generation by quadratics in degree one. The scalar type is $(9^5)$ and the one-vector type is $(10,9,9,9,7)$. The [exact lists](source-types.log) give the following possibilities. The three minima in the last column apply to the last one, two and three rows of $\mu$, respectively.
$$
\begin{array}{c|r|rr|rrr}
 h&e&\text{types}&\text{multiplicity}&\mu_5&\mu_4+\mu_5&\mu_3+\mu_4+\mu_5\\\hline
 4&1&1&1&7&16&25\\
 4&4&55&90&1&10&19\\
 5&0&1&1&9&18&27\\
 5&2&5&5&5&14&23\\
 5&5&109&283&1&8&17\\
 5&6&14&19&0&8&16\\
 5&7&1&3&7&14&22
\end{array}
$$
These are multiplicities on the vector side. No multiplicity of gauge operators has been assumed.

## Evaluation

At each of the first 56 types the comparison cone in degree fourteen is zero by the [four-vector calculation](transport.md#the-two-row-comparisons), since $\mu$ dominates $(9,8,7,0,0)$ entrywise. At each of the other 130 types we claim the cone in degree thirteen is zero. In that calculation take $h=5$. For $s,r$ current counts set $q_c=2s+4r$. The excessive first row requires
$$
                    z+M\le 2-q_c,\qquad 18\le15+2M ,
$$
with $z$ the third singleton count and $M$ the longer-path count. Thus $q_c=0$, $M=2$. The two remaining momentum strips would require $\mu_3\le2+M=4$ whereas $\mu_3\ge6$. On the one-row correction to family $A$ the corresponding bound is $n+M\le1-q_c-j$, already impossible. Here $n$ counts the common middle singleton and $j$ is the nonnegative odd cochain degree. Family $B$ has negative excess and $C$ requires at least eighteen letters.

In the remaining family $A$ the excess before longer marks is $b-3-q_c$ with $b\le8$, so $q_c\le4$. Apply the [ordinary pure-column bounds](quadratic.md#finite-bounds) using the actual last rows of $\mu$ and upper bound fourteen on its first row. The paired lengths in the [seven-row calculation](vector.py) are bounded by sixteen. If a leading pair is retained this follows already from the first spatial row. When both are omitted the [negative-difference bound](tail.md#counts-and-ranks) applies. The [four tests per type](source-types.py) leave no term. They use the ordinary bounds and require no extension to negative binary weights.

The cone exact sequence proves that the shifted evaluation in degree fourteen is onto on the first list and injective on the second. It also proves surjectivity **in degree thirteen on the second list**. Signed permutations may be imposed on all these tests. At fixed Lie weight a replacement of the eliminated momentum using a vector momentum would need an earlier Lie weight. Use the orthogonal reflection in the exterior model in the comparison. The simultaneous positive chiral restriction identifies the physical sign with ordinary alternation there. Indeed even flips force all four chiralities equal, and the common reflection fixes the negative component from the positive one. This argument does not require identifying a choice of the phase of the negative component with that of an ungraded Dirac tensor.

## Sections and currents

The [gauge sequence](descent.md#the-section-of-the-gauge-cohomology-sheaf) at fourteen has the subspace $H^1(\mathcal H^{14})$ and quotient $H^0(\mathcal H^{15})$ with the canonical twist included. In the first group freeze the positive-derivative currents. With $n_+$ of these, remove their horizontal strips. The remaining boxes number $14-n_+$. The last three row bound in the table forces at least three positive currents on **both** lists. Thus at most eight letters are left for open words and constant currents. The [exact lattice comparison](lattice.md#dual-sections-and-the-exact-rank-test) applies even to the two higher Lie weights in degree five.

On the first list the section quotient has no torsion-free contribution. For the open spatial filtration the [free-section calculation](free-sections.md#application-to-the-vector-restrictions) requires at least nine open letters and thus at most three current strips. At two or fewer, the last three rows require at least nineteen boxes and only fifteen are available. At three the open degree is nine with three two-forms, giving at most $6+3=9$ boxes in the first two rows before their strips. Ten are required. This includes the contribution of linear degree three.

At a root of the line, the [torsion](root-torsion.md#permutation-sign) has $k_3$ perpendicular triples and $k_5$ perpendicular quintuples, with $k_3+k_5$ even and at least two, one symmetric momentum strip and the current factors. The identities and bounds with $n=s+r+1$ are
$$
\begin{aligned}
         1+3k_3+5k_5+2s+4r&=15,\\
 \sum_{\substack{n<i\le n+j\\\text{rows}}}\mu_i
           &\le(k_3+r)\min(3,j)+k_5 j+s,\qquad 1\le j\le5-n .
\end{aligned}
$$
On the first list the only possibilities are
$$
           (k_3,k_5,s,r)=(2,0,4,0),(2,0,2,1),(1,1,3,0).
$$
The second list allows also $(2,0,0,2)$. These are upper bounds before the stabilizer at one root.

Finally at gauge degree thirteen in the **second** list the [odd open-word estimate](lattice-high.md#odd-numbers-of-fields) gives zero for $H^1(\mathcal H^{13})$. The quotient $H^0(\mathcal H^{14})$ has no even-count torsion. At least ten open letters for a free section would leave at most two current strips, excluded since sixteen boxes are needed and at most fourteen available. By surjectivity, the actual gauge degree thirteen has no passive transport class in degree five. Filtering by Lie weight gives vanishing of that full transport group.

Run the [type check](source-types.py) with
~~~sh
python3 -IB source-types.py | cmp - source-types.log
~~~
