# Two octics and the orthogonal kernel at seventeen letters

Consider the previous model, before adjoining $(8,4,4)$. Restrict to rotations in dimension sixteen and take the reflection-even part. Apart from two octics, each product uses at most one generator that can carry a reflection-odd part. Its reflection-even evaluation is a formal trace polynomial before substitution, hence the diagonal adjoint relations descend by cyclicity. For two octics use the formal lift **before** imposing independent-row adjoint relations.

## The independent rows

In the double-octic sector with one bracket the prequotient is
$$
 \operatorname{Sym}^7 V\otimes\operatorname{Sym}^8 V\otimes\Lambda^2 V .
$$
After the independent-row relations it becomes $S_{(7,1,1)}V\otimes\operatorname{Sym}^8 V$. By Pieri this has precisely the shapes
$$
 (16-b,b,1),\quad (15-b,b,1,1),\qquad 1\le b\le7,
$$
each once. In the prequotient these have multiplicity two and one, respectively.

Take the [top cyclic projections at sixteen](../sixteen/README.md#products-and-two-row-projections) to degrees $(10,6)$ and $(8,8)$, with the bracket in the ten-block for the first test. No other previous product has either of these signatures at total cyclic degree sixteen. Denote the letters by $X,Y,Z,W$. Use $b-1$ skew pairs $X,Y$ split between the rows, and fill remaining positions by $X$ after the following first column.

* For three rows alternate $X,Y,Z$ in the bracket pair and one marked position of the first or second row.
* For four rows alternate $X,Y,Z,W$ in the bracket pair and one marked position in each row.

These are highest columns of the indicated shapes. On the bracket block use the [cyclic hook test](../sixteen/README.md#the-new-three-rows) with $s=(1,2,3,0)$ and $\Gamma=X^*\wedge Y^*\wedge Z^*$. On the other block use $t=(1,5,7,1)$. The form $\Gamma$ is divisible by $s$. For four rows $W$ must belong to the other block, giving the difference of the two choices for the marked singleton in the three-letter alternation.

Write $T(p,q)$ for the test averaged over assignments of $p$ and $q$ original entries of the respective rows to the bracket block, zero on assignments missing the bracket. Omit the common orientation factor two from the first column. The two test values, up to a nonzero common factor on the first projection, are
$$
 T(5,5),\qquad 32400 T(8,0)+\frac{20160^2}{128}\,2 T(4,4).
$$
The two choices of the bracket block account for the last factor of two. The [calculation](octics.py) gives a nonzero test on every quotient shape. For $b=1,3,5,7$ in the three-row case the determinants before imposing the independent-row relations are
$$
 \frac{1549125}{2},\quad \frac{452709000}{49},\quad
 -\frac{3108929850}{49},\quad \frac{1136433434400}{49}.
$$

The kernel of actual evaluation of formal trace products at seventeen consists of one copy of each partition with exactly three odd rows and no other rows. This follows by the [signed matching argument](../sixteen/sixteen.md#two-octics-and-their-first-bracket). For the four nonzero determinants the prequotient relation has nonzero formal image and actual image zero. It therefore spans the sole kernel copy in each such shape. In an actual relation subtract that independent-row relation in the prequotient to make the formal relation zero. The determinants then force the adjusted double-octic component to vanish. For all other double-octic shapes formal evaluation is faithful, so the nonzero quotient test suffices.

## The four remaining shapes

It remains to check
$$
 (11,3,3),\quad (9,5,3),\quad (7,7,3),\quad (7,5,5).
$$
At each, the exceptional orthogonal relation has nonzero projection to $C_8 C_4 C_4$ with the bracket in $C_8$. The previous model has none. Indeed all its products of initial degree sixteen use a metric except two octics. The product with a $(5,5,5)$ factor and a metric also retains the metric. No double-octic prequotient shape has third row greater than one.

Here is the projection argument. In the space of perfect matchings of the $34$ vector indices use the orthonormal matching basis. After alternating the two indices per label, the kernel of rank-sixteen evaluation is the component of shape $(2^{17})$. Twist by sign on all vector slots. Matching tensors then become products of skew entries with the matching orientation sign. Projection to the transposed shape $(17,17)$ is detected by evaluation of these skew entries on a rank-two form. This follows by the Pfaffian highest vectors, since only two rows survive. Pair alternation becomes symmetrization. Equating the two spinors of each label, an edge cycle becomes the trace of the corresponding product of traceless two-by-two matrices, via $Y\mapsto YJ$ for a symmetric matrix $Y$ and the standard alternating form $J$. Indeed it holds for rank-one symmetric matrices by concatenating the skew entries, and then by linearity. All identifications here are up to nonzero constants depending only on the cycle lengths. Permutations of the labels are even on vector indices.

Take the adjoint of the desired cyclic projection. Raw cycles of lengths $(9,4,4)$ have constant norm in the matching pairing and distinct cycles modulo signed reversal and rotation are orthogonal, by their disjoint matching supports. Thus one can apply the dual projection by summing the raw trace words against the coefficient test. On each four-cycle take the symmetric test. On the nine-cycle take one bracket hook. In a word of nine entries the first correction to symmetrization is half the sum over ordered positions $i<j$ of the bracket in those slots, symmetrized with the remaining seven. This follows by comparing adjacent swaps and averaging. The hook then alternates three entries and symmetrizes the remaining six. Indeed for three fixed positions in increasing order the three choices of bracket pair give signs $+,-,+$.

On the two-by-two traceless matrices the alternating triple gives the volume form. The remaining six symmetric entries give the cube of the invariant metric, and each four-cycle gives its square. The first scalar is nonzero. Set the six entries to $H=\operatorname{diag}(1,-1)$ and take the three distinguished entries $H,E_{12},E_{21}$, where $E_{ij}$ is the matrix unit. Fix the distinguished $H$ by cyclicity. If $j$ of the six further $H$ entries lie between the two matrix units, the sign is $(-1)^j$ up to common orientation. The alternating difference of their two orders doubles the value, and
$$
 \sum_{\substack{0\le j\le6\\ \mathrm{intermediate\ entries}}}(7-j)(-1)^j=4.
$$
The four-cycle coefficient is nonzero already on $H^4$.

Consequently the image contains the product of the volume form with the three metric powers $3,2,2$ on disjoint symmetric slots. Restrict to three labels and write $g$ for their Gram matrix. The four required shapes after removing the volume column and halving the rows are $(5,1,1),(4,2,1),(3,3,1),(3,2,2)$. Each occurs in the span of translates of $g_{11}^3 g_{22}^2 g_{33}^2$. Indeed for $(r,s,t)$ the highest polynomial is
$$
 g_{11}^{r-s}(g_{11}g_{22}-g_{12}^2)^{s-t}\det(g)^t.
$$
Replace $g$ by $U^\top gU$ with all minors of $U$ real and nonzero. Its diagonal coefficient at $g_{11}^3g_{22}^2g_{33}^2$ is positive by Cauchy–Binet. One needs a choice of singletons, pairs and triples with counts $3,2,2$. After using $t$ triples, take respectively no pairs, the pair $12$, the two pairs $12,13$, or no pairs. The residual exponents are filled by singletons. Different monomials in the independent Gram entries are orthogonal for the induced unitary pairing on $\operatorname{Sym}^7(\operatorname{Sym}^2\mathbb C^3)$. This proves all four projections are nonzero. Multiplication by the volume restores the three odd rows. By adjointness this detects the orthogonal kernel in the claimed cyclic signature.

Run `python3 -IB octics.py | cmp - octics.log` for the [exact hook values](octics.log).
