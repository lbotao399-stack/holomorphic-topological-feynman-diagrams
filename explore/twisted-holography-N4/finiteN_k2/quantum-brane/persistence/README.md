# Where the rank-two quantum brane map is injective

We determine injectivity in every charge through level 24. This uses the [gauged quantum differential](../README.md) with the absolute boundary fans, the [one-flavour auxiliary calculation](../../determinant-sector/all_partitions.md), and the independent input that [every physical cocycle through this level lifts](../one-flavour/levels.md). The source here is the original relative trace and meson complex. Finite matrix identities are imposed in the target.

The kernel is large even in the charge and degree of the physical threshold. In particular, [two independent additions at order one](#two-ambiguities-of-the-prescribed-threshold-lift) preserve the entire physical answer **and** the leading brane chain. We also prove [persistence at every higher level](axes.md) for all ranks and positive flavour numbers.

## The exact charge criterion

Record the three odd-coordinate counts and the two holomorphic Taylor counts as $(w_1,w_2,w_3;p_1,p_2)$. The level is $2\sum_i w_i+3\sum_j p_j$. A quantum charge consists of all five-tuples with the same six sums $w_i+p_j$. Subtract $\min(p_1,p_2)$ from both jet counts and add it to each $w_i$ to select its canonical tuple. In the criterion below use **that tuple**, and put
$$
 n=w_1+w_2+w_3+p_1+p_2,\qquad p=p_1+p_2.
$$
Here $n$ is the largest possible word length before imposing relations. Each positive letter costs at least one count and unit-count letters are available. Shifting one step away from the canonical tuple lowers the available total by one.

**Theorem.** At physical rank two and one auxiliary flavour, in both the traceless and full matrix complexes, normalized integration induces a cohomology isomorphism through level 24 precisely on the following quantum charges.

* $n<8$.
* $n=8$ with $p\ge5$ or with a permutation of $(6,0,0;2,0)$, permuting the two sorts of indices separately.
* $n=9$ with $p=6$.

On every other charge through level 24 it is onto with a nonzero kernel. Thus **606 of 1,995** quantum charges are isomorphism cases and **1,389** fail injectivity. They group the 2,978 individual five-tuples in the physical computation. With at least two auxiliary flavours all are isomorphism cases by the [strict range](../onset.md).

The statements hold at every fixed numerical loop parameter over a characteristic-zero field. They also apply over the polynomial and formal power series rings, with lower bounds interpreted as ranks. Use $SU(2)$ for traceless letters and $U(2)$ for full matrices. The last two columns are certified **lower bounds** on the respective dimensions of the kernel on cohomology.

| Level | Quantum charges | Isomorphisms | Noninjective | $SU(2)$ | $U(2)$ |
|---:|---:|---:|---:|---:|---:|
| 0 through 15 | 408 | 408 | 0 | 0 | 0 |
| 16 | 99 | 54 | 45 | 126 | 126 |
| 17 | 108 | 36 | 72 | 378 | 378 |
| 18 | 133 | 28 | 105 | 1,376 | 1,754 |
| 19 | 144 | 12 | 132 | 3,276 | 4,662 |
| 20 | 174 | 6 | 168 | 5,586 | 11,604 |
| 21 | 188 | 22 | 166 | 16,332 | 33,826 |
| 22 | 222 | 12 | 210 | 30,444 | 73,698 |
| 23 | 240 | 6 | 234 | 64,386 | 184,914 |
| 24 | 279 | 22 | 257 | 144,483 | 416,037 |

In the five-tuple family $(4-j,4-j,4-j;j,j)$, $0\le j\le4$, the bounds are **3,708** and **12,251** respectively. In degree seven alone they are **2** and **664**. The proof below decides vanishing exactly, without computing all the dimensions of nonzero groups.

## Why the negative auxiliary row computes this test

Let $K$ be the kernel of normalized Berezin integration on **chains**. This is a complex because the gauged differential $D=q+\Delta+J_A F^A$ intertwines integration and the physical differential $q$. The determinant vacuum and trace generation give a surjection on chains. The cited lifting theorem gives a surjection on cohomology in every degree in this range. The long exact sequence therefore identifies $H(K,D)$ with the kernel **on cohomology**. This step is needed even after determining all the auxiliary rows.

Write $g$ for the auxiliary ghost number, the negative of the number of antifields, and $\ell$ for the actual word length. Use the grading
$$
 d=\ell+\left\lfloor(p_1+p_2)/2\right\rfloor+g
$$
on each tuple before canonicalization. The differential has degree one. In order $j$ the ordinary fan changes the three terms by $(1-j,j,0)$, and the correction by $(2-j,j,-1)$. The auxiliary differential raises $g$ by one.

Filter by increasing total odd-coordinate count and within each count by decreasing length. Both filtrations are finite. The initial differential is $\Delta$, the next at each fixed tuple is the classical split $Q_0$. The maps to the physical chains preserve the filtration indices and are onto separately in them. At the auxiliary step the degree-zero map is an isomorphism. All the cohomology of $K$ at this step consists of the following single row.
$$
 g=-3,\qquad I_{4\times2}\subset\mathbb Q[X_{ij}].
$$
Here $X_{ij}=\bar v_i v_j$ are the polarized endpoint variables, and the ideal is generated by the row and column translates of a squared four-row minor. Indeed the [one-flavour module theorem](../../determinant-sector/all_partitions.md#5-berezin-integration-the-complete-onset-and-representatives) puts this row first at eight letters. The next negative row needs fifteen, while $\ell\le12$.

For later use, $Q_0$ on this row is the ordinary free-trace split on the ideal up to an overall sign convention. To see this, replace the letter $v_i\bar v_i$ by the product $v_a\bar v_a v_b\bar v_b$. Relabel the old column $i$ by $a$ and row $i$ by $b$, then multiply by $X_{ab}$. This formula holds on endpoints as well as on traces. The auxiliary identification is equivariant in rows and columns and linear over the matrix polynomial ring. One may use a single large enough external space throughout. It therefore intertwines each such substitution before identifying repeated letters. A product of ordinary $X_{i,\sigma(i)}$ is read as traces along the cycles of $\sigma$. The actual letter parities enter by sorting the tokens with their graded signs. Equivalently put each letter label on an independent parameter of matching parity and put all parameters before all endpoint factors. The choice of this order fixes the same differential sign on the whole row. Taking signed permutation invariants is exact over the rationals.

## The extra involution

Transpose every physical letter with a minus sign and exchange the columns $\psi,u$ with the transposes of the rows $\bar\psi,\bar u$ respectively. Apply this as an even substitution on entries, so signs on reversing graded words come from the actual entry permutations.

This is an involution of the complex. The two terms of $\Delta$ exchange and the removed empty products and their actions are stable. The empty ordinary meson changes sign while the flavour character is unchanged. Integration transforms by the physical involution and the fixed sign from exchanging the two sets of odd endpoints. In particular $K$ is stable. The physical assignment $a\mapsto-a^{\mathsf T}$ is a Lie algebra automorphism preserving the trace pairing. The classical bracket, all nested commutators in the fans and the absolute ghost coefficient $F^A$ therefore transform covariantly. For the correction, the endpoint substitution sends $\bar u a\psi-\bar\psi a u$ to $\bar u(-a^{\mathsf T})\psi-\bar\psi(-a^{\mathsf T})u$. This gives invariance of the whole contracted expression, including the sign of the contact.

On the auxiliary row this operation acts by matrix transposition on $X_{ij}$ times $(-1)^\ell$, up to **one common sign**. Indeed after removing the physical minus signs the endpoint swap exchanges the row and column actions and intertwines multiplication by $X_{ij}$ with multiplication by $X_{ji}$. On the single irreducible generator in degree eight its ratio to ordinary transposition is scalar by Schur's lemma, and squares to one. Multiplication generates the entire ideal, so the scalar is the same in every degree. We sum estimates from both eigenspaces, making the choice of this sign immaterial.

For a partition $\lambda$ of $\ell$ let $\chi_\lambda$ be its symmetric group character. The multilinear row and column representation of the ideal is the sum of the tensor squares of the Specht representations with $\lambda_4\ge2$. A slot permutation $\sigma$ acts diagonally. Ordinary transposition interchanges the two tensor factors, using the symmetric invariant pairing. This can also be seen on the group algebra of matchings, where transposition inverts the permutation. Consequently the two eigenspace characters, in either common ordering, are
$$
 \frac12\sum_{\lambda_4\ge2}
 \left(\chi_\lambda(\sigma)^2
       \ \pm\ (-1)^\ell\chi_\lambda(\sigma^2)\right).
$$
The second term uses the trace of the swap followed by two copies of the same matrix.

## The finite index and its lower bounds

Give each Taylor letter $a$ the five-component monomial $x^{w(a)}$ and entry parity $e(a)$. For every cycle of length $s$ in $\sigma$ multiply the character just displayed by
$$
 \sum_a(-1)^{(s-1)e(a)}x^{s w(a)}.
$$
Only constant labels around a cycle contribute, and the sign is the sign of moving the odd entries. Average over $S_\ell$ and retain levels at most 24. This gives the full matrix auxiliary counts separately in both eigenspaces. The implementation groups cycle types and computes characters by rim-hook removal. It needs letters only through level ten since at least seven other letters occur.

The central scalar of every matrix letter splits off as an independent generator with zero differential. At the formal trace and meson level, substitute the centered letter plus its scalar times the identity, using $\operatorname{tr}1=2$. The inverse substitution takes the scalar to half the single-letter trace and subtracts it from the original letter. These changes preserve the empty relations and commute with evaluation. Every physical operation is built from commutators, so central inputs and central outputs decouple, including in $F^A$. The auxiliary operation acts only on endpoints. Thus $K$ splits as the tensor product of the central algebra and its centered part, at both the auxiliary and total steps. In particular the centered cohomology dimensions are computed in the relative complex with traceless letters, even though the input calculation used all matrices.

To pass to traceless counts divide by the character of the free graded-commutative algebra on these scalar letters. Each copy of each scalar has negative transpose eigenvalue. With $t$ marking length and $z^2=1$ encoding the two signs, its factor is $(1-zt x^{w(a)})^{-1}$ for an even letter and $1+zt x^{w(a)}$ for an odd letter. The replay multiplies back and verifies the original counts in both signs.

The entire differential is equivariant for $SL_3\times SL_2$ acting on the two sorts of Taylor coordinates. Indeed the classical split is superfield multiplication, the odd integrations and complementary monomials use the three-dimensional volume, and the [fan coefficients](../../threshold-quantum/qn.py) use paired two-dimensional alternating tensors and simultaneous displacement-derivative contractions. The constant ghost and endpoint operations carry no coordinate indices. At fixed counts the auxiliary character is a polynomial character in the two sets of variables.

For clarity, the following steps give the complete integer calculation.

1. At each length and sign multiply the weight character by $\prod_{i<j}(1-x_j/x_i)$ separately in each sort of variables, retaining dominant exponents. The Weyl character formula gives the highest-weight multiplicities.
2. Canonicalize the two partitions by the same shift as for charges. At fixed level, pairs of highest weights restrict to identical special linear types exactly when these canonical tuples agree. Indeed their entries can differ only by constant shifts in each factor, and the level forces opposite shifts. For each type sum its multiplicities with sign $(-1)^d$ using the unshifted grading of each term.
3. The absolute value of the resulting integer is a lower bound for its surviving multiplicity. All subsequent differentials change degree by one and preserve the two symmetries. Characteristic zero gives complete reducibility. This also works over the fraction field of the loop variable.
4. Restore weights with their multiplicities. For a canonical highest tuple $(a,b,c;h,0)$ enumerate $b\le i\le a$, $c\le j\le b$, $j\le l\le i$, $0\le u\le h$. The ordinary interlacing formula gives $(l,i+j-l,a+b+c-i-j;u,h-u)$. Canonicalize each result. The replay restores both the unsigned cochain counts and the signed Euler counts before using the absolute values.
5. Add the two eigenspace bounds in the centered complex. Multiply by the unsigned central algebra character to obtain lower bounds for the full complex. Canonicalization commutes with this multiplication after canonicalizing sums. For the degree-specific estimates, a central word of length $l$ and jet total $s$ adds $l+\lfloor((p\bmod 2)+s)/2\rfloor$ to degree on a term of jet total $p$.

For a lower bound in a single degree $j$, if the auxiliary row has multiplicities $m_i$ in a given type and sign, use $\max(0,m_j-m_{j-1}-m_{j+1})$. Every later page can remove a copy at $j$ only by also removing a copy in one of the adjacent degrees. These estimates are separate from the absolute Euler estimates.

## The remaining zero tests

In the [charge table](index.json) both signs together give nonzero auxiliary dimension on exactly 1,409 canonical tuples. The lower bounds are positive on 1,389. The difference consists precisely of the twenty tuples of the form
$$
 w_1+w_2+w_3=3,\qquad (p_1,p_2)=(6,0)\ \text{or}\ (0,6).
$$
Up to separate permutations the only nonzero auxiliary groups in each such family are as follows. The counts agree for full and traceless matrices.

| Canonical tuple | Length 8 | Length 9 | Nonzero minor of $Q_0$ |
|---|---:|---:|---:|
| $(3,0,0;6,0)$ | 1 | 1 | $-3$ |
| $(2,1,0;6,0)$ | 2 | 2 | $-6$ |
| $(1,1,1;6,0)$ | 4 | 4 | $-54$ |

Here are the specifications of the signed minors. Let $A,B,C$ be the scalar letters, and $d,g$ the first and second Taylor coefficients of the ghost on the first axis in this test. The only nonzero split on the five letters is $Q_0g=dd$. Use the Young sum with column antisymmetry on $0123$ and $4567$, and row symmetry on $04,15,26,37$. For each seed list of letters and permutation $p$ in the receipt, the wiring is $p$ composed with the column permutation composed with the row permutation, weighted by the column sign. This belongs to the indicated ideal by the Young symmetrizer for $(2,2,2,2)$. Read each permutation as a product of traces with the sign of the odd slots placed in cycle order. Sort cyclically and then sort the traces with their graded signs. Apply the split and read the ordinary free trace coefficients specified in the receipt. The matrices with the test traces along rows are
$$
 (-3),\qquad
 \begin{pmatrix}-3&3\\3&-1\end{pmatrix},\qquad
 \begin{pmatrix}
 -3&-3&3&0\\3&0&0&-6\\-3&0&1&2\\2&1&-3&0
 \end{pmatrix}.
$$
These are full matrix witnesses. They show full rank already before removing the scalar algebra, hence acyclicity also on the traceless direct summand. All shifted tuples in these families have zero auxiliary row. Thus the classical page is acyclic. Bounded filtration proves acyclicity over either coefficient ring and at numerical loop parameter. This completes the exact criterion.

## Two ambiguities of the prescribed threshold lift

Take the canonical tuple $(9,0,0;2,0)$ and traceless letters. In the two signs the auxiliary rows at lengths $9,10,11$ have dimensions $(0,20,11)$ and $(6,4,6)$. No other lengths or shifted tuples occur. For the six seeds in the `representatives` entry of the receipt, $x,y$ denote the first and second Taylor coefficients of $A$ along the first axis. Use the same Young construction, with an extra ninth point fixed by the Young permutations before applying the listed permutation. This amounts to multiplying by a matrix entry and relabeling. Set single-letter traces to zero to detect independence in the centered quotient. Indeed the central algebra multiples map into the span of products containing a single-letter trace under the auxiliary module identification, so this test descends.

The displayed six-by-six source minor is invertible, and the first four images have an invertible four-by-four minor. No further independent image can occur because the corresponding target sign has dimension four. Consequently two independent null vectors on these seeds are
$$
 (-3,-42,4,5,3,0),\qquad(-1,-18,2,2,0,1).
$$
The replay verifies cancellation on every tested free trace coefficient. Full rank of the target test on this sign ensures cancellation in the centered ideal itself.

The classes at length nine have no incoming differential. After $Q_0$ there is only one auxiliary row, so all higher length differentials vanish by degree. More explicitly choose a splitting of $\Delta$ on the chain kernel at each length, and a homotopy $h$ with $\Delta h+h\Delta=1$ on the contractible summand and zero on its chosen complement. Lift each null vector to a $\Delta$-cycle $v$ in the complement. Then
$$
 v-hQ_0v+hQ_0hQ_0v
$$
is closed. Indeed $Q_0v$ is auxiliary exact, the next residual has lower auxiliary ghost number where there is no cohomology, and length twelve is absent. This gives a finite prescription in the original chain space. The receipt records the leading auxiliary classes rather than a choice of all endpoint primitives.

Every positive fan and every ghost correction vanishes on these chains by the two zero odd-coordinate counts. Now act on the scalar direction and the first jet direction by the two special linear groups. These are highest-weight vectors with weights $(9,0,0;2,0)$. The weights are extreme already on cochains. In each independent copy take the coefficient with three occurrences of each odd direction and one of each jet direction. It is nonzero by the symmetric powers of degrees nine and two, and the two resulting classes are independent. Equivariance keeps every positive-order operation zero on these descendants. This argument also proves independence in the total quantum kernel, since an equivariant relation could be raised back to the original highest weights.

The descendants lie at $(3,3,3;1,1)$ and degree seven, with total ghost number $-3$ before the loop factor. Multiplication by one power of $\hbar$ gives ghost number $-5$, the ghost number of the [prescribed threshold lift](../one-flavour/prescribed.md). Each addition has zero Berezin image on chains. They therefore leave the leading brane chain fixed and preserve every physical coefficient. They need not respect an extra requirement of special linear invariance on the lift itself.

## Reproduction

Run the following command here.

~~~sh
python -B index.py | cmp - index.json
~~~

The [script](index.py) uses integer arithmetic and the repository letter algebra. In the [receipt](index.json) each `charges` record contains the canonical tuple in decreasing order in each sort, orbit size, then signed Euler integer, lower bound and auxiliary dimension first for traceless letters and then for full matrices. The level rows give level, number of charges, isomorphisms, noninjective cases and the two lower bounds. The separate threshold rows give degree and the two degree-specific bounds. None of these counts supplies a normalization of the bulk supercharge.
