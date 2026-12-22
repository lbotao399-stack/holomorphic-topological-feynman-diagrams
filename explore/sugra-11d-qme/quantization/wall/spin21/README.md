# The joint colour calculation at twenty and twenty-one letters

Use the [eighth-order comparison](../minimal/) with the [metric multiples of the mixed tetrahedron removed](../first19/). At twenty letters take the bracket span on the remaining one-vector support, after the [five shear exclusions](../sixshear/). At twenty-one take the remaining scalar support, after the [three direct tests](../direct21/). These leave 52 and 36 ordinary letter types. On each of them the only evaluation kernel consists of the Lie substitutions of the two chosen relations. In particular this assertion is on the bracket span at twenty, where a test of every unbracketed product is unnecessary.

At twenty the discrepancy after choosing a lift can be taken in this span. In the image of evaluation split off an equivariant complement to the bracket image. Its component is transport closed, since the incoming gauge differential is a bracket. Lift this component by an equivariant section and the rest by brackets, as at [eighteen letters](../minimal/#relation-quotients-and-remaining-tests). At twenty-one the [first brackets](../first21/) remove everything starting on twenty slots. There is no starting term on twenty-one slots here. Thus it suffices at both lengths to consider relations starting on at most nineteen slots.

Write $L$ for free Lie on the ordinary letters, $M_\lambda=(S_\lambda L)_L$ for diagonal adjoint coinvariants and $C_r=M_{(r)}$. Restrict to skew matrices in dimension sixteen and average over reflection. Cyclic PBW puts the formal skew traces and their relations in
$$
 F=\operatorname{Sym}\left(\bigoplus_{r\ge2,\ r\ \mathrm{even}} C_r\right),
 \qquad K=\ker(F\longrightarrow\text{actual skew traces}).
$$
A metric is a factor $C_2$ of any letter length. A cyclic degree counts Lie slots, and a length counts all letters in them. For the two octics use the [diagonal lift](../kernel/#the-comparison-complex)
$$
 D=(\operatorname{Sym}^2(\operatorname{Sym}^8 L))_L,\qquad
 P=\ker(D\longrightarrow\operatorname{Sym}^2 C_8).
$$
Allow metric products of this lift when they occur. At each length the formal expansion of any actual evaluation relation is in $K$.

## Projection away from the metric

Let $\pi$ discard monomials with a metric. The [matching description](../kernel/#the-commuting-part-at-eighteen) counts $K_q$ by transposing the perfect matching shapes lost in dimension sixteen, then taking symmetric pairs. The transposed shapes are
$$
                (i,i,\gamma_1,\gamma_1,\ldots),
             \qquad i\ge17,\qquad i+|\gamma|=q .
$$
The [character calculation](check.py) uses their content on paired letters. All multiplicities below are on ordinary letter types, before gauge jets. For auxiliary lengths seventeen through nineteen use every subshape of the two original sets of 57 and 39 types, before the eight exclusions.

Let $M$ count the following subspace in $K\cap\ker\pi$, and put $k=K-M$ in characters. For $q=17,18$ take $M=0$. For $q=19$ use $K_{17}$ times one ordinary metric pair. The [prior tests](prior.cpp) give respectively $5,55,339$ independent projected copies of $K$ on 101 types, equal to all the predicted $k$ multiplicities. Thus these are the full kernels of projection through nineteen on the indicated types. Take complements in $K$ to these products. On each complement the projection is injective.

At $q=20,21$ multiply the complements at $q-2$ and $q-3$ by one metric of the corresponding length. At twenty-one include also $K_{17}$ times one length-four metric or two ordinary metric pairs. The products are independent. First take exactly one metric, separating its length, then exactly two. At each step the projected complement tensors freely with the specified metric space in $F$. All internal types needed are subshapes by branching. The length-two and length-three metric characters are the symmetric pair and alternating triple. At total length four the single metric gives $(2,2)$ and the two pairs give $(4)+(2,2)$. Thus the character added at length four is
$$
                s_{(4)}+2s_{(2,2)}=h_4+2(h_2^2-h_3h_1),
$$
where $h_i$ is the complete symmetric function. This proves $\dim\pi K\le k$ on each type. Equality at twenty and twenty-one follows from the joint ranks below.

## Joint ranks

In addition to $\pi K,D$ use the mixed tetrahedron $T=M_{(8,4,4)}$ and the five initial colours
$$
 H=C_{18}\oplus M_{(15,3)}\oplus M_{(13,5)}
             \oplus M_{(12,6)}\oplus M_{(11,5,2)} .
$$
Let $R=M_{(7,5,5)}$ and $W=M_{(12,6,1)}$ be the two relation sources. The [action bounds](../action/) and [additional tests](../colour21/) justify the character subtractions. For the auxiliary tests after removing one external metric, omit $T,H,R,W$. Indeed the mixed tetrahedron has no metric products in this model and $H$ with a metric would start on twenty slots.

There are three sets of columns, each killing every metric factor.

1. Test total cyclic degrees twenty and eighteen against $K$ and the leading part of $H$. All other terms vanish.
2. Test twenty, eighteen and sixteen against $K$ and the leading parts of $D,T$. Allow arbitrary contributions from $H$.
3. Use degree-fourteen functionals annihilating the symmetric fourteenth trace and the $(10,4)$ factor. The $(5,5,5)$ factor is absent on every type using this test, by the character calculation. Allow arbitrary contributions from $H,D,T$.

For a term starting on fifteen slots the top possible cyclic degree is fourteen, since skew cyclic degrees are even. Thus all unlisted bare terms vanish in these tests. The two octics have the same relative coefficients in all columns of set 2, and the very same $K$ rows are used in all three sets.

For clarity write $A,B,C$ for these sets of columns and indicate rows by subscripts. Put
$$
\begin{aligned}
 r_H&=\operatorname{rank}\binom{A_K}{A_H}
                  -\operatorname{rank}A_K,\\
 r_B&=\operatorname{rank}\begin{pmatrix}B_K\\ B_D\\ B_T\end{pmatrix}
               +\operatorname{rank}(B_K\ C_K)-\operatorname{rank}B_K.
\end{aligned}
$$
These differences are taken **in the prime field**. The whole matrix has rank at least $r_H+r_B$ there. Choose $H$ rows independent modulo $K$ on $A$, then $D,T$ rows independent modulo $K$ on $B$, then independent $K$ rows on $(B,C)$. Successive restriction of a dependence to these column sets makes all coefficients zero, regardless of the unspecified entries. The resulting lower bound for the whole matrix lifts to characteristic zero, as justified below.

The [fixed ranks](replay.log) attain $r_H=H-W$ and $r_B=k+D+T-P-R$ type by type. The table sums multiplicities over the tested types.

| Letters | Types | $K$ | $M$ | $k$ | $D$ | $P$ | $T$ | $R$ | $H$ | $W$ | $r_H$ | $r_B$ | From set 3 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|17|15|5|0|5|18|4|0|0|0|0|0|19|0|
|18|47|55|0|55|123|40|0|0|0|0|0|138|1|
|19|63|368|29|339|531|223|0|0|0|0|0|647|6|
|20|52|1830|237|1593|1823|865|59|1|131|12|119|2609|22|
|21|36|3340|807|2533|2319|1235|72|3|329|28|301|3686|101|

Consequently the nullity of the tested equality on $\pi K,D,T,H$ is at most
$$
             k+D+T+H-r_B-r_H=P+R+W .
$$
There are this many independent solutions. Changing the lift by $P$ is detected by the $D$ coefficient itself. The [seventeen-letter relation](../descend22/) has injective projection to $T$ and no $H$ component. The [nineteen-letter relation](../marked19/#ranks) has independent projections to the last three summands of $H$. Each is a genuine equality after restriction, with its corresponding element of $\pi K$. Hence all dimension bounds are equalities. Subtract the relation images and change the lift. The bare $D,T,H$ coefficients now vanish, and the formal relation is in exactly the metric subspace of $K$ described above.

## Restoring the metric factors

Take the part with exactly one cyclic metric, separating its letter length. On the remaining blocks the auxiliary calculation applies for internal lengths seventeen through nineteen. A term with no external metric left over from the first step has total cyclic degree at most fourteen, hence at most twelve after stripping a metric. It contributes to none of the three tests. A term with one external metric tensors the internal projection with the identity on that metric. A term with more external metrics cannot enter. The only ambiguity is therefore the lift $P$ in each internal degree, which can again be removed. On sixteen internal letters there is no $K$, and the [two-octic calculation](../sixteen/#products-and-two-row-projections) separates the five unbracketed types by $(8,8),(10,6)$. Below sixteen neither the two octics nor $K$ occur.

The only possible residual formal kernel is $K_{17}$ times two ordinary metric pairs at twenty-one. Strip exactly those two metric factors and use the internal seventeen-letter tests of set 2. The rank on $K_{17}$ alone is full. The two octics with two metrics were already excluded by the initial slot count. The other terms have at most fourteen internal cyclic slots after removing both metrics. Thus this kernel coefficient also vanishes. The remaining formal relation is zero in $F$, and the [lower projections](../products21/) separate every remaining summand. This proves the asserted evaluation kernel on the indicated supports.

## Columns and matrix entries

The [records](columns.txt) give the ordinary type, spin dimension, additional eight-dimensional spin rows, $k,T,D,P,R,H-W$, the five individual $H$ multiplicities, the three column counts and then those columns. In the [prior records](prior.txt) only the type, rank and columns are needed. Digits inside types and columns use base 36. Number the positions from zero down successive Young columns, use the row numbers as labels and alternate within each column. These give ordinary highest vectors.

In sets 1 and 2 and the prior records, read triples $r,f,m$ before the slash. The permutation after it distributes the Young positions to successive blocks of length $r+f$. For $f=0$ all entries are passive. Otherwise keep the first $f+m$ entries in their prescribed cyclic order, where $m=2,3$, and insert the passive entries in all orders. This is the [cyclic test](../spin19/#cyclic-functionals) with the choice of $m$ made per block. In a three-entry active cycle the alternating sign makes it possible to order entries from a single Young column once, dropping a common factorial.

Every passive entry acts as a scalar and must be a singleton in the Lie expansion. The block test therefore vanishes below cyclic degree $r$. For $m=2$ there would be no slot left for active entries at degree $r-2$. For $m=3$ there would be at most one, giving the trace of a single commutator. All blocks have $r\ge4$. In particular even a long metric block is annihilated. On an averaged trace of degree $r$ the factor is $2r$ for an entirely passive block and $2/(m-1)!$ for an active block, accounting for cyclic order and both orientations.

### Orthogonal kernel

Use the [signed matching rows](../virtual/#testing-that-the-linear-functional-descends) with
$$
        J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},
        \qquad\omega(t)=J\oplus tJ\oplus\cdots\oplus tJ.
$$
On each cycle take minus the trace of the ordered product of $Y_i\omega(t)$ for symmetric matrices $Y_i$. Use the same linear combination of coefficients through $t^{q-17}$ across an entire row. The highest Pfaffian test on every surviving paired-row type $\rho$ has order at least $q-\rho_1\ge q-16$. By polarization these rows are supported on the lost summands. All raw block lengths are at least four, so their [matching norms](../old18/#the-spin-tests) are common. The minus sign per cycle is essential when combining different signatures. The [calculation](spin.hpp) inserts passive entries recursively and retains the prescribed active order. The [column encoding](columns.hpp) stores active labels as digits from one to eight in base nine. Up to ten fit in 32 bits since $9^{10}=3486784401$.

### Eighteen slots

Use the [five Cartan tables](../cartan18/) at total degree eighteen. The [transpose](eighteen.hpp) sums all consecutive oriented merges on each active cycle, as in the [earlier calculation](../old18/#the-spin-tests). At each step use a separate skew label for a pair. Distribute the $q-18$ steps in all orders among active blocks, with exactly $f$ steps in each. Singleton coordinates are the first three basis labels, higher singleton labels zero. The remaining labels take arbitrary coordinates respecting skew symmetry. For the final blocks with coordinate counts $(i_b,j_b,l_b)$ and original row lengths $(i,j,l)$, the labelled coefficient is
$$
               \frac{\prod_b i_b!j_b!l_b!}{i!j!l!}
$$
times the Cartan coefficient, summed over all permutations of equal-length blocks. Indeed distribute the labelled entries of each original row into the indicated groups, then use averaged symmetric traces on those groups. For a fixed grouping the reciprocal of the number of row assignments gives precisely this factor. For instance the square of the trace of $X^2$ gives $2(2!)^2/4!=1/3$ on each of three pairings. Only the common original row factorials are suppressed in the calculation.

### Sixteen slots

The [calculation](octics.hpp) substitutes arbitrary Lie series for the initial row variables and takes length $q$. For a nonsingleton associative word the coefficient in a right-nested bracket series is obtained by peeling the first or last letter recursively, with a minus sign for the last. Enumerate the partitions of an active cycle into $m$ nonempty consecutive words, including every starting point. Each cyclic partition occurs $m$ times. Thus the net multiplier in addition to this sum is
$$
                         \frac{2}{m!}.
$$
Reading all active words in reverse changes only a common row sign $(-1)^{q-16}$. The two initial rows use the first two singleton coordinates followed by a linear change of these two coordinates. The three-row test uses the first three. All remaining singleton coordinates vanish.

Write $E_j(X)=[t^j]\prod_{i\in X}(a_it+b_i)$ for two coordinates on the entries of block $X$, and put $p_f=20160^2$. Use the [four octic formulas](../spin19/#relative-octic-coefficients) unchanged. The other three are
$$
\begin{aligned}
 (16)\quad &-\frac{p_f}{16}E_8(X),\\
 (12,4)\quad &\frac{p_f}{48\cdot28^2}E_6(X)E_2(Y),\\
 (4,4,4,4)\quad&
 \frac{105^2}{70^2}
 \sum_{\substack{I\subset\{1,2,3,4\}\\ |I|=2}}
 \prod_{i\in I}E_4(X_i)\prod_{i\notin I}E_0(X_i)
 +\frac{p_f}{256\cdot2520^2}\prod_{i=1}^4 E_2(X_i).
\end{aligned}
$$
In the Pfaffian product the elementary symmetric function gives power-sum partitions $(8),(6,2),(2,2,2,2)$, with each power sum half the vector trace. Including permutations of equal blocks gives $-1/16,1/48,1/256$. The row polarizations give $1,1/28,1/2520$ per row. The term with two pure blocks on each row uses $105/2$ twice, with two permutations on each row.

With $T$ present the four-block test is omitted. The only possible three-block signatures are $(8,4,4),(6,6,4)$. On these the mixed tetrahedron uses respectively
$$
 \det(X,Y,Z)^4 X_1^4,\qquad \det(X,Y,Z)^4 X_1^2Y_1^2
$$
with the same polarization of the original rows as at eighteen. The [relative coefficients](../cartan18/#mixed-tetrahedron-at-degree-sixteen) modulo $1009$ are $8\cdot578=588$ and $8\cdot725=755$. The common factor eight accounts for three vector traces. Each signature has one pair of equal blocks. Two blocks cannot carry the initial three-row weight.

### The degree-fourteen annihilators

A record of set 3 gives $f,u,v,t,h,b$ before the slash. The first block has $f$ excess letters and $u$ active slots at degree $r_1$. If $v>0$ the second has $q-14-f$ excess and $v$ active slots at degree $r_2$. Otherwise all excess is in the first block. After the active positions designate $t,h$ further passive entries on the respective blocks. The permutation allocates the first $q-14+u+v+t+h$ Young positions in this order within the blocks. Every unused position is in a column of height one, hence has label one. Fill all remaining places with this same label. For two active blocks use the ordered list
$$
 (10,4),\ (4,10),\ (8,6),\ (6,8),\ (6,4,4),\ (4,6,4),\ (4,4,6).
$$
For one active block prepend $(14)$ and omit the last entry.

Use the [degree-fourteen Cartan expansion](../cartan18/#two-initial-colours-at-degree-fourteen). For each ordered signature $r$, write $d(r,y)$ for the coefficient with $y_i$ entries on the second row in block $i$, after multiplying by $\prod_i(r_i-y_i)!y_i!$ and summing over block assignments. As at eighteen omit only the common original row factorials, here $14!$ or $10!4!$. Use the symmetric trace for $y=0$ and the octic pairing for $\sum_i y_i=4$.

For the pair of homogeneous row forms $X,Y$ the pairing is invariant under $Y\mapsto Y+cX$. Thus on the repeated label we may set the coordinates to $(1,0)$ by the shift and scaling. The conclusion extends to $X=0$ on that label by polynomiality. All remaining second-row entries are on the fixed active or designated slots of the first two blocks. For each distribution $j,4-j$ the sum of their assignments and the Lie substitution on the active words are independent of the signature. Indeed the active positions stay fixed and only the numbers of identical singleton entries filling the blocks change. The same argument with one coordinate applies to the symmetric trace. The omitted three-entry alternation factorials are also common.

Consequently all contributions from the two generators factor through six numbers per signature,
$$
 \left(\prod_{i\ \mathrm{wholly\ passive}}2r_i\right)
 \left(d(r,0),\
 \left(d(r,(j,4-j,0))\right)_{j=0}^4\right),
$$
with zero padding and a zero entry unless $j\le u+t,\ 4-j\le v+h$. The active multipliers are common. Reduce these six entries by the previous signatures in order, using the first nonzero coordinate as pivot. Index $b$, starting from zero, specifies a row reducing to zero. Apply its very same combination to the spin rows.

The [rational check](exact14.py) recomputes every coefficient by exact interpolation. For a doubled root $z$ put $x_z=z\cdot X,\ y_z=z\cdot Y$. Use the vector
$$
 b_j=\sum_{z\ \mathrm{doubled\ roots}} z\,x_z^{7-j}y_z^j .
$$
The two input polynomials before averaging over reflection are
$$
 \sum_{z\ \mathrm{doubled\ roots}}x_z^{14},
 \qquad
 \frac14\sum_{j=0}^4(-1)^j\binom4j (b_j,b_{4-j}) .
$$
The rational solutions in bases of sizes 15 and 117 reduce to the listed 23 coefficients after discarding metrics. Every pivot used in reduction is a unit modulo $1009$, and all 130 selected functionals on 39 types annihilate both generators over the rationals. Hence the [modular elimination](fourteen.hpp) uses reductions of exact annihilators.

## Direct polarization check

The [coefficient reader](entries.cpp) extracts the actual tables used for the three sets of columns. Independently expand each row on distinct labels. For a block containing $j$ of them from a given row, take the square-free coefficient in the $j$th power of their sum. Multiplication by one more linear factor selects each possible last label once. Multiply across the blocks, including all assignments of equal lengths, and suppress only the same common row denominators as above. For the Pfaffian square use Newton's recursion for the eighth elementary symmetric polynomial in the products of rotation coordinates. For the two three-block tetrahedron terms read the [full mixed table](../cartan18/mixed.txt), independently of the determinant formula. The [comparison](polarization.py) gives exact agreement modulo $1009$ at every key, including zeros. The nonzero counts are
$$
 (8+65)+(240+17)+(8+62+125+161+730)=1416
$$
in degrees fourteen, sixteen and eighteen. Run `bash polarization.sh | cmp - polarization.log`.

## Characteristic-zero lower bound

It remains to justify reduction of the unspecified lower entries in the joint matrix. The initial colour tensors use the Chevalley brackets and inverse invariant form, alternation and polarization. At $1009$ the forms are nondegenerate, and these operations, the restriction to the $D_8$ root subsystem and the reflection average use only units in denominators. A change from split to orthogonal unit coordinates can be made adjoining square roots of units. One can work in the corresponding local ring over $1009$.

There is an integral lift at this prime to formal orthogonal contractions. To see this directly, average the invariant tensor over a real orthogonal matrix of size sixteen, so its value is unchanged. Integrate its columns in reverse order, conditional on the earlier orthonormal columns. For a uniform unit column in their orthogonal complement of dimension $d$ the odd moments vanish and the moment of order $2r$ is
$$
 \frac{1}{d(d+2)\cdots(d+2r-2)}
 \sum_{\mathrm{pairings}}\ \prod_{\mathrm{pairs}} \Pi ,
$$
where $\Pi$ is the orthogonal projector onto that complement, with its two indices supplied by each pair. This follows by separating radius and direction in a standard Gaussian. Substituting the identity minus the projectors on the earlier columns does not increase the total number of column entries. Thus $d\le16,\ r\le21$ throughout. All denominators are units and the final expressions are pairings, hence skew trace products after skew projection. This argument is an identity of tensors over characteristic zero.

The [choice of lift at eighteen](../cartan18/#fixing-the-lift) can also be made over this local ring. The leading nine-metric term in the ninth exterior contraction has a coefficient made of powers of two and factorials through eighteen. Over an algebraic closure of the residue field every binary quadratic still splits. Ninth powers span by polarization, so the map eliminating nine metrics has a unit minor. The other shapes among the five have no nine-metric component. The Young projections and cyclic PBW symmetrizations also have unit denominators through twenty-one letters. This supplies simultaneous lifts of all measured and unmeasured entries. A nonzero minor of the combined matrix modulo $1009$ therefore proves the claimed lower bound over characteristic zero.

Run **bash replay.sh | cmp - replay.log** with Python 3, NumPy, python-flint and C++17. The [driver](replay.cpp) uses fixed integer choices throughout. The character bounds, exact annihilators, prior projections and all three parts of the joint test are checked independently of the saved output.
